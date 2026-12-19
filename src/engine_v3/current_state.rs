//! Per-shard incremental reducers for current-state counts.
//!
//! Implements the official v1 `ed0243b4` `CalibrationMode::Full` current-state
//! families as owner-local reference counts on the v3 shard:
//!
//! - S58 `{drug}_currently_on_drug` (post-rule, official `simulation.rs:5294-5301`):
//!   per living person, +1 for each drug whose `cur_use_drug` bit is set.
//!   Multiplicity: (person, drug) memberships.
//! - S60 `{bacteria}_currently_on_drug_{drug}` (post-rule, official
//!   `simulation.rs:5567-5574`): per living person, per above-`INFECTION_EPS`
//!   infection record (ALL modelled bacteria, not scope-limited), when the
//!   person is on any current drug, +1 for each current drug. Multiplicity:
//!   (person, bacterium, drug).
//! - S69 `{bacteria}_infected_and_on_any_drug` (pre-rule, official
//!   `simulation.rs:4517-4519`): per living person, per above-epsilon record
//!   (ALL bacteria), when the person is on any current drug, +1. Multiplicity:
//!   (person, bacterium). The pre-rule timing is realised by the
//!   begin-of-day freeze in `DailySummaryExchange`.
//! - B13 `currently_infected_and_on_drug_count` (post-rule, official
//!   `simulation.rs:5578-5580`): +1 per living person who has any above-epsilon
//!   infection in the general clinical reporting scope (official
//!   `simulation.rs:1133-1139` excludes only `helicobacter_pylori`) and is on
//!   any current drug. Multiplicity: distinct persons.
//! - B10 `total_with_resistance` (post-rule, official
//!   `simulation.rs:5526-5540`): +1 per living person who has any
//!   above-epsilon infection whose stored `BoundedResistanceU16` value is
//!   positive in any of the 62 drug lanes. All 42 bacteria participate;
//!   multiplicity is distinct persons.
//! - S81 `syndrome_<1..10>_infected` (post-rule, official
//!   `simulation.rs:5280-5288`): one membership per living person, assigned
//!   to the valid syndrome of their first above-epsilon infection in canonical
//!   ascending bacteria order. Invalid syndrome records are skipped.
//! - S83 `{bacteria}_syndrome_<1..10>_infected` (post-rule, official
//!   `simulation.rs:5291-5295`): one membership per above-epsilon
//!   (person, bacterium) record with a valid syndrome, across all bacteria.
//!
//! All seven stock families are maintained only by the transition hooks relevant
//! to their predicates: treatment start/stop/suspend, above-epsilon infection
//! activation/deactivation, and stored-resistance profile transitions.
//! No hook ever scans the population, the infection slab, or the treatment
//! store; each hook touches the person's own above-epsilon record list
//! (bounded per person) or the bits of one drug mask (at most the drug-mask
//! width). The v3 engine keeps at most one infection record per
//! (person, bacterium), so each membership above is a clean reference count.
//!
//! Timing contract: S58/S60/B13/B10 are official post-rule stocks, so they are
//! copied live into the publish slot at end of day. S69 is an official
//! pre-rule stock, so the publish slot takes its begin-of-day frozen row.
//! Death removes every membership: `kill_person` retires each infection
//! record first (firing `infection_deactivated` per record while the mask is
//! still set) and then suspends treatment (firing `treatment_mask_cleared`,
//! which by then only has the S58 per-drug memberships left to remove).

use crate::engine_v3::daily_summary::{
    DailyCurrentStateField, DailySummaryExchange, V1_OUTPUT_AGE_GROUP_COUNT,
    V1_OUTPUT_REGION_COUNT, V1_OUTPUT_SYNDROME_COUNT,
};

const AGE_6_DAYS: u32 = 6 * 365;
const AGE_15_DAYS: u32 = 15 * 365;
const AGE_50_DAYS: u32 = 50 * 365;
const AGE_80_DAYS: u32 = 80 * 365;

/// Per-person reducer state for the current-state families.
///
/// Only B13 needs per-person state: the count of above-epsilon records in the
/// general clinical reporting scope, so the distinct-person membership flips
/// exactly on 0->1 and 1->0 transitions. This mirrors
/// `active_clinical_infections_by_person` on the shard (same predicate:
/// `included_in_clinical_population_summary` AND level above `INFECTION_EPS`)
/// but is maintained at hook granularity so it stays exact during
/// `kill_person`, where the shard's clinical count is bulk-zeroed only after
/// every record has been retired. B10 needs the analogous count of
/// above-epsilon records with any drug lane STORED-positive for resistance
/// (official v1 `load_float(any_r) > 0.0` at simulation.rs:5532), again so
/// the distinct-person membership flips exactly on count boundaries.
pub(crate) struct CurrentStatePersonTracker {
    reportable_infections_by_person: Vec<u8>,
    resistant_infections_by_person: Vec<u8>,
    /// S81 primary syndrome id (0 means no qualifying record). Canonical
    /// bacteria identity is recomputed only at a qualifying transition, so
    /// the retained state remains one compact byte per person.
    primary_syndrome_by_person: Vec<u8>,
}

impl CurrentStatePersonTracker {
    pub(crate) fn new(people: usize) -> Self {
        Self {
            reportable_infections_by_person: vec![0u8; people],
            resistant_infections_by_person: vec![0u8; people],
            primary_syndrome_by_person: vec![0u8; people],
        }
    }

    /// B13 input: above-epsilon, reporting-scope infection records currently
    /// counted for `person`.
    #[inline]
    pub(crate) fn reportable_infections(&self, person: usize) -> u8 {
        self.reportable_infections_by_person[person]
    }

    /// B10 input: above-epsilon, stored-resistance-positive infection records
    /// currently counted for `person`.
    #[inline]
    pub(crate) fn resistant_infections(&self, person: usize) -> u8 {
        self.resistant_infections_by_person[person]
    }

    #[inline]
    pub(crate) fn primary_syndrome(&self, person: usize) -> u8 {
        self.primary_syndrome_by_person[person]
    }

    /// Test-only exact heap allocation owned by B10: one `u8` slot per
    /// person, with no person-by-bacterium or person-by-drug surface.
    #[cfg(test)]
    pub(crate) fn b10_resident_bytes(&self) -> usize {
        self.resistant_infections_by_person.capacity() * std::mem::size_of::<u8>()
    }

    /// Test-only exact heap allocation owned by S81: one `u8` slot/person.
    #[cfg(test)]
    pub(crate) fn s81_resident_bytes(&self) -> usize {
        self.primary_syndrome_by_person.capacity() * std::mem::size_of::<u8>()
    }

    /// Debug cross-check against the shard's clinical-scope count, which must
    /// agree person-by-person at every daily publication boundary.
    #[cfg(debug_assertions)]
    pub(crate) fn reportable_counts(&self) -> &[u8] {
        &self.reportable_infections_by_person
    }
}

#[inline]
fn adjust(
    exchange: &DailySummaryExchange,
    worker_id: usize,
    field: DailyCurrentStateField,
    offset: usize,
    increment: bool,
) {
    if increment {
        exchange.increment_current_state_stock(worker_id, field, offset);
    } else {
        exchange.decrement_current_state_stock(worker_id, field, offset);
    }
}

/// Exact B25/S89 age group for one non-negative age in days. These integer
/// boundaries are equivalent to official v1's `age as f64 / 365.0` half-open
/// ranges because every observed age is an integral day.
#[inline]
pub(crate) fn v1_output_age_group(age_days: u32) -> usize {
    let group = if age_days < AGE_6_DAYS {
        0
    } else if age_days < AGE_15_DAYS {
        1
    } else if age_days < AGE_50_DAYS {
        2
    } else if age_days < AGE_80_DAYS {
        3
    } else {
        4
    };
    debug_assert!(group < V1_OUTPUT_AGE_GROUP_COUNT);
    group
}

#[inline]
fn v1_output_region(region: u8) -> usize {
    let region = usize::from(region);
    assert!(
        region < V1_OUTPUT_REGION_COUNT,
        "v3 regional output hook received an unresolved region {region}"
    );
    region
}

#[inline]
fn adjust_region_drug_mask(
    exchange: &DailySummaryExchange,
    worker_id: usize,
    region: usize,
    mask: u64,
    drug_count: usize,
    increment: bool,
) {
    let mut remaining = mask;
    while remaining != 0 {
        let drug = remaining.trailing_zeros() as usize;
        remaining &= remaining - 1;
        debug_assert!(drug < drug_count);
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::OnDrugByRegionDrug,
            region * drug_count + drug,
            increment,
        );
    }
}

/// One-shot B25/S84/S85/S89 seed for one living person. The effective region
/// is already resolved by the caller. An unresolved `Home`/invalid sentinel
/// fails closed here rather than silently dropping an official membership.
pub(crate) fn seed_person_regional_demography(
    exchange: &DailySummaryExchange,
    worker_id: usize,
    region: u8,
    age_days: u32,
    hospitalized: bool,
) {
    if !exchange.tracks_current_state() {
        return;
    }
    let region = v1_output_region(region);
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::LivingByRegionAge,
        region * V1_OUTPUT_AGE_GROUP_COUNT + v1_output_age_group(age_days),
        true,
    );
    if hospitalized {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::HospitalizedByRegion,
            region,
            true,
        );
    }
}

/// A living person's age crossed one shared-scheduler boundary. Host-only
/// thresholds are no-ops here; only a real v1 output-bin change mutates stock.
pub(crate) fn regional_age_changed(
    exchange: &DailySummaryExchange,
    worker_id: usize,
    region: u8,
    previous_age_days: u32,
    current_age_days: u32,
) {
    if !exchange.tracks_current_state() {
        return;
    }
    let region = v1_output_region(region);
    let previous = v1_output_age_group(previous_age_days);
    let current = v1_output_age_group(current_age_days);
    if previous == current {
        return;
    }
    let base = region * V1_OUTPUT_AGE_GROUP_COUNT;
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::LivingByRegionAge,
        base + previous,
        false,
    );
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::LivingByRegionAge,
        base + current,
        true,
    );
}

/// One actual effective-current-region transition. This moves exactly the
/// person's regional age, current-course drug, and (if set) hospital
/// memberships; it is invoked only from TravelPopulation's true-transition
/// callback, never for its no-op departure candidates.
pub(crate) fn effective_region_changed(
    exchange: &DailySummaryExchange,
    worker_id: usize,
    previous_region: u8,
    current_region: u8,
    age_days: u32,
    hospitalized: bool,
    current_drug_mask: u64,
    drug_count: usize,
) {
    if !exchange.tracks_current_state() {
        return;
    }
    let previous_region = v1_output_region(previous_region);
    let current_region = v1_output_region(current_region);
    if previous_region == current_region {
        return;
    }
    let age_group = v1_output_age_group(age_days);
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::LivingByRegionAge,
        previous_region * V1_OUTPUT_AGE_GROUP_COUNT + age_group,
        false,
    );
    if hospitalized {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::HospitalizedByRegion,
            previous_region,
            false,
        );
    }
    adjust_region_drug_mask(
        exchange,
        worker_id,
        previous_region,
        current_drug_mask,
        drug_count,
        false,
    );
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::LivingByRegionAge,
        current_region * V1_OUTPUT_AGE_GROUP_COUNT + age_group,
        true,
    );
    if hospitalized {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::HospitalizedByRegion,
            current_region,
            true,
        );
    }
    adjust_region_drug_mask(
        exchange,
        worker_id,
        current_region,
        current_drug_mask,
        drug_count,
        true,
    );
}

/// One actual admission/discharge transition at the person's effective
/// current region.
pub(crate) fn hospital_status_changed(
    exchange: &DailySummaryExchange,
    worker_id: usize,
    region: u8,
    hospitalized: bool,
) {
    if !exchange.tracks_current_state() {
        return;
    }
    let region = v1_output_region(region);
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::HospitalizedByRegion,
        region,
        hospitalized,
    );
}

/// Remove one dying living person's B25/S84/S85/S89 memberships. S68 is
/// removed by `treatment_mask_cleared` from the same pre-suspend mask.
pub(crate) fn remove_person_regional_demography(
    exchange: &DailySummaryExchange,
    worker_id: usize,
    region: u8,
    age_days: u32,
    hospitalized: bool,
) {
    if !exchange.tracks_current_state() {
        return;
    }
    let region = v1_output_region(region);
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::LivingByRegionAge,
        region * V1_OUTPUT_AGE_GROUP_COUNT + v1_output_age_group(age_days),
        false,
    );
    if hospitalized {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::HospitalizedByRegion,
            region,
            false,
        );
    }
}

/// One-shot S58 seeding for one alive person's current mask (construction /
/// fixture re-seed). Infection-coupled memberships (S60/S69/B13/B10) are seeded
/// separately through `infection_activated`, so the two passes never overlap.
pub(crate) fn seed_person_current_mask(
    exchange: &DailySummaryExchange,
    worker_id: usize,
    mask: u64,
    region: u8,
    drug_count: usize,
) {
    if !exchange.tracks_current_state() {
        return;
    }
    let mut remaining = mask;
    while remaining != 0 {
        let drug = remaining.trailing_zeros() as usize;
        remaining &= remaining - 1;
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::OnDrugByDrug,
            drug,
            true,
        );
    }
    let region = v1_output_region(region);
    adjust_region_drug_mask(exchange, worker_id, region, mask, drug_count, true);
}

/// One drug bit turned current for `person` (official v1 treatment start /
/// restart / same-day switch target). `prior_mask` is the person's current
/// mask BEFORE the transition; `above_eps_records` yields the bacteria
/// indices of the person's above-epsilon infection records.
pub(crate) fn treatment_drug_started(
    exchange: &DailySummaryExchange,
    tracker: &CurrentStatePersonTracker,
    worker_id: usize,
    person: usize,
    drug: usize,
    prior_mask: u64,
    region: u8,
    drug_count: usize,
    above_eps_records: impl Iterator<Item = usize>,
) {
    if !exchange.tracks_current_state() {
        return;
    }
    // S58: the (person, drug) membership itself.
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::OnDrugByDrug,
        drug,
        true,
    );
    let region = v1_output_region(region);
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::OnDrugByRegionDrug,
        region * drug_count + drug,
        true,
    );
    let was_untreated = prior_mask == 0;
    for bacteria in above_eps_records {
        // S60: one (person, bacterium, drug) membership per above-eps record.
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedOnDrugByPair,
            bacteria * drug_count + drug,
            true,
        );
        if was_untreated {
            // S69: the person was not on any drug before, so every
            // above-eps (person, bacterium) pair enters the stock.
            adjust(
                exchange,
                worker_id,
                DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
                bacteria,
                true,
            );
        }
    }
    if was_untreated && tracker.reportable_infections(person) > 0 {
        // B13: the person had a reportable infection and was untreated; the
        // distinct-person membership starts with this first current drug.
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedAndOnDrugPeople,
            0,
            true,
        );
    }
}

/// One drug bit stopped being current for `person` (official v1 cessation /
/// toxicity / failure stop or same-day switch source). `remaining_mask` is the
/// person's current mask AFTER the transition.
pub(crate) fn treatment_drug_stopped(
    exchange: &DailySummaryExchange,
    tracker: &CurrentStatePersonTracker,
    worker_id: usize,
    person: usize,
    drug: usize,
    remaining_mask: u64,
    region: u8,
    drug_count: usize,
    above_eps_records: impl Iterator<Item = usize>,
) {
    if !exchange.tracks_current_state() {
        return;
    }
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::OnDrugByDrug,
        drug,
        false,
    );
    let region = v1_output_region(region);
    adjust(
        exchange,
        worker_id,
        DailyCurrentStateField::OnDrugByRegionDrug,
        region * drug_count + drug,
        false,
    );
    let now_untreated = remaining_mask == 0;
    for bacteria in above_eps_records {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedOnDrugByPair,
            bacteria * drug_count + drug,
            false,
        );
        if now_untreated {
            adjust(
                exchange,
                worker_id,
                DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
                bacteria,
                false,
            );
        }
    }
    if now_untreated && tracker.reportable_infections(person) > 0 {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedAndOnDrugPeople,
            0,
            false,
        );
    }
}

/// Every current bit of `cleared_mask` left the current-treatment stock at
/// once (official v1 death: `TreatmentExposureStore::suspend_person`
/// deactivates the person's courses without clearing the mask bits). At the
/// single call site (`kill_person`) the person's infection records have
/// already been retired, so `above_eps_records` is empty and only the S58
/// per-drug memberships remain; the general form is kept so the transition
/// stays exact if a future path clears a mask while records are active.
pub(crate) fn treatment_mask_cleared(
    exchange: &DailySummaryExchange,
    tracker: &CurrentStatePersonTracker,
    worker_id: usize,
    person: usize,
    cleared_mask: u64,
    region: u8,
    drug_count: usize,
    above_eps_records: impl Iterator<Item = usize>,
) {
    if !exchange.tracks_current_state() {
        return;
    }
    if cleared_mask == 0 {
        return;
    }
    let mut remaining = cleared_mask;
    while remaining != 0 {
        let drug = remaining.trailing_zeros() as usize;
        remaining &= remaining - 1;
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::OnDrugByDrug,
            drug,
            false,
        );
    }
    let region = v1_output_region(region);
    adjust_region_drug_mask(exchange, worker_id, region, cleared_mask, drug_count, false);
    for bacteria in above_eps_records {
        let mut mask = cleared_mask;
        while mask != 0 {
            let drug = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            adjust(
                exchange,
                worker_id,
                DailyCurrentStateField::InfectedOnDrugByPair,
                bacteria * drug_count + drug,
                false,
            );
        }
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
            bacteria,
            false,
        );
    }
    if tracker.reportable_infections(person) > 0 {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedAndOnDrugPeople,
            0,
            false,
        );
    }
}

/// One infection record entered above-epsilon membership for `person`
/// (acquisition, seeding, replacement, or an up-crossing of `INFECTION_EPS`).
/// `mask` is the person's current treatment mask.
pub(crate) fn infection_activated(
    exchange: &DailySummaryExchange,
    tracker: &mut CurrentStatePersonTracker,
    worker_id: usize,
    person: usize,
    bacteria: usize,
    syndrome: usize,
    in_reporting_scope: bool,
    stored_resistance_positive: bool,
    mask: u64,
    drug_count: usize,
) {
    if in_reporting_scope {
        let count = &mut tracker.reportable_infections_by_person[person];
        *count = count
            .checked_add(1)
            .expect("v3 current-state reportable infection count overflow");
        if mask != 0 && *count == 1 && exchange.tracks_current_state() {
            // B13: first reportable infection while treated.
            adjust(
                exchange,
                worker_id,
                DailyCurrentStateField::InfectedAndOnDrugPeople,
                0,
                true,
            );
        }
    }
    b10_record_resistance_status_changed(
        exchange,
        tracker,
        worker_id,
        person,
        false,
        stored_resistance_positive,
    );
    if !exchange.tracks_current_state() {
        return;
    }
    if (1..=V1_OUTPUT_SYNDROME_COUNT).contains(&syndrome) {
        // S83: every qualifying active record contributes once, independent
        // of reporting scope, symptoms, treatment, or bacterium identity.
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectionsByBacteriaSyndrome,
            bacteria * V1_OUTPUT_SYNDROME_COUNT + syndrome - 1,
            true,
        );
    }
    if mask != 0 {
        // S69: one (person, bacterium) membership while any drug is current.
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
            bacteria,
            true,
        );
        // S60: one (person, bacterium, drug) membership per current drug.
        let mut remaining = mask;
        while remaining != 0 {
            let drug = remaining.trailing_zeros() as usize;
            remaining &= remaining - 1;
            adjust(
                exchange,
                worker_id,
                DailyCurrentStateField::InfectedOnDrugByPair,
                bacteria * drug_count + drug,
                true,
            );
        }
    }
}

/// One infection record left above-epsilon membership for `person`
/// (clearance, death retirement, replacement, or a down-crossing of
/// `INFECTION_EPS`). Mirror of `infection_activated`.
pub(crate) fn infection_deactivated(
    exchange: &DailySummaryExchange,
    tracker: &mut CurrentStatePersonTracker,
    worker_id: usize,
    person: usize,
    bacteria: usize,
    syndrome: usize,
    in_reporting_scope: bool,
    stored_resistance_positive: bool,
    mask: u64,
    drug_count: usize,
) {
    if in_reporting_scope {
        let count = &mut tracker.reportable_infections_by_person[person];
        assert_ne!(
            *count, 0,
            "v3 current-state reportable infection count underflow"
        );
        *count -= 1;
        if mask != 0 && *count == 0 && exchange.tracks_current_state() {
            // B13: last reportable infection left while treated.
            adjust(
                exchange,
                worker_id,
                DailyCurrentStateField::InfectedAndOnDrugPeople,
                0,
                false,
            );
        }
    }
    b10_record_resistance_status_changed(
        exchange,
        tracker,
        worker_id,
        person,
        stored_resistance_positive,
        false,
    );
    if !exchange.tracks_current_state() {
        return;
    }
    if (1..=V1_OUTPUT_SYNDROME_COUNT).contains(&syndrome) {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectionsByBacteriaSyndrome,
            bacteria * V1_OUTPUT_SYNDROME_COUNT + syndrome - 1,
            false,
        );
    }
    if mask != 0 {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedOnAnyDrugByBacteria,
            bacteria,
            false,
        );
        let mut remaining = mask;
        while remaining != 0 {
            let drug = remaining.trailing_zeros() as usize;
            remaining &= remaining - 1;
            adjust(
                exchange,
                worker_id,
                DailyCurrentStateField::InfectedOnDrugByPair,
                bacteria * drug_count + drug,
                false,
            );
        }
    }
}

/// S81 distinct-person boundary update after the shard has recomputed the
/// person's canonical primary syndrome from authoritative infection links.
/// Both ids use 0 as the no-qualifying-record sentinel.
pub(crate) fn set_primary_syndrome(
    exchange: &DailySummaryExchange,
    tracker: &mut CurrentStatePersonTracker,
    worker_id: usize,
    person: usize,
    new_syndrome: u8,
) {
    assert!(usize::from(new_syndrome) <= V1_OUTPUT_SYNDROME_COUNT);
    let old_syndrome = tracker.primary_syndrome_by_person[person];
    if old_syndrome == new_syndrome {
        return;
    }
    if old_syndrome != 0 {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedPeopleBySyndrome,
            usize::from(old_syndrome - 1),
            false,
        );
    }
    if new_syndrome != 0 {
        adjust(
            exchange,
            worker_id,
            DailyCurrentStateField::InfectedPeopleBySyndrome,
            usize::from(new_syndrome - 1),
            true,
        );
    }
    tracker.primary_syndrome_by_person[person] = new_syndrome;
}

/// Update B10 (`total_with_resistance`) when a record changes its stored
/// resistance status for `person`. `old_status` and `new_status`
/// are the record's stored-positive state (`load_float(any_r) > 0.0` on any
/// drug lane, official v1 `ed0243b4` simulation.rs:5532) before and after the
/// event — an above-epsilon activation (`false -> true`), deactivation
/// (`true -> false`), or a resistance profile transition on an above-epsilon
/// record (either direction). The distinct-person scalar flips only on
/// 0->1 and 1->0 per-person count boundaries, so a person with several
/// resistant infections still contributes exactly one, and all 42 bacteria
/// participate (H. pylori included — B10 has no reporting-scope gate).
pub(crate) fn b10_record_resistance_status_changed(
    exchange: &DailySummaryExchange,
    tracker: &mut CurrentStatePersonTracker,
    worker_id: usize,
    person: usize,
    old_status: bool,
    new_status: bool,
) {
    if old_status == new_status {
        return;
    }
    if new_status {
        let count = &mut tracker.resistant_infections_by_person[person];
        *count = count
            .checked_add(1)
            .expect("v3 current-state resistant infection count overflow");
        if *count == 1 && exchange.tracks_current_state() {
            adjust(
                exchange,
                worker_id,
                DailyCurrentStateField::WithResistancePeople,
                0,
                true,
            );
        }
    } else {
        let count = &mut tracker.resistant_infections_by_person[person];
        assert_ne!(
            *count, 0,
            "v3 current-state resistant infection count underflow"
        );
        *count -= 1;
        if *count == 0 && exchange.tracks_current_state() {
            adjust(
                exchange,
                worker_id,
                DailyCurrentStateField::WithResistancePeople,
                0,
                false,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine_v3::daily_summary::{DailyCurrentStateSummaryLayout, DailySummaryLayout};

    const BACTERIA: usize = 3;
    const DRUGS: usize = 4;
    const PAIRS: usize = BACTERIA * DRUGS;
    // Bacterium 2 plays the `helicobacter_pylori` role: modelled, but outside
    // the general clinical reporting scope.
    const SCOPE: [bool; BACTERIA] = [true, true, false];

    fn exchange(worker_count: usize) -> DailySummaryExchange {
        DailySummaryExchange::new(
            worker_count,
            DailySummaryLayout::new(BACTERIA),
            false,
            false,
            false,
            false,
            false,
            false,
            DRUGS,
            true,
            true,
        )
    }

    /// Independent scan oracle recomputing the official v1 formulas from
    /// explicit per-person state after every transition.
    #[derive(Default)]
    struct OraclePerson {
        mask: u64,
        /// (bacteria) of each above-epsilon record; at most one per bacterium,
        /// matching the engine's (person, bacterium) record contract.
        above_eps: Vec<usize>,
        /// Above-epsilon records with at least one stored-u16-positive drug
        /// lane (the B10 predicate).
        resistant: Vec<usize>,
    }

    struct Oracle {
        people: Vec<OraclePerson>,
    }

    impl Oracle {
        fn on_drug_by_drug(&self) -> Vec<u64> {
            let mut out = vec![0u64; DRUGS];
            for person in &self.people {
                let mut mask = person.mask;
                while mask != 0 {
                    let drug = mask.trailing_zeros() as usize;
                    mask &= mask - 1;
                    out[drug] += 1;
                }
            }
            out
        }

        fn infected_on_drug_by_pair(&self) -> Vec<u64> {
            let mut out = vec![0u64; PAIRS];
            for person in &self.people {
                for &bacteria in &person.above_eps {
                    let mut mask = person.mask;
                    while mask != 0 {
                        let drug = mask.trailing_zeros() as usize;
                        mask &= mask - 1;
                        out[bacteria * DRUGS + drug] += 1;
                    }
                }
            }
            out
        }

        fn infected_on_any_drug_by_bacteria(&self) -> Vec<u64> {
            let mut out = vec![0u64; BACTERIA];
            for person in &self.people {
                if person.mask != 0 {
                    for &bacteria in &person.above_eps {
                        out[bacteria] += 1;
                    }
                }
            }
            out
        }

        fn infected_and_on_drug_people(&self) -> u64 {
            self.people
                .iter()
                .filter(|person| person.mask != 0 && person.above_eps.iter().any(|&b| SCOPE[b]))
                .count() as u64
        }

        fn with_resistance_people(&self) -> u64 {
            self.people
                .iter()
                .filter(|person| !person.resistant.is_empty())
                .count() as u64
        }
    }

    fn assert_live_matches_oracle(
        exchange: &DailySummaryExchange,
        worker_of: &[usize],
        oracle: &Oracle,
    ) {
        let mut s58 = vec![0u64; DRUGS];
        let mut s60 = vec![0u64; PAIRS];
        let mut s69 = vec![0u64; BACTERIA];
        let mut b13 = 0u64;
        let mut b10 = 0u64;
        let layout = DailyCurrentStateSummaryLayout::new(BACTERIA, DRUGS);
        for worker in 0..worker_of.iter().copied().max().map_or(0, |m| m + 1) {
            let row = exchange.current_state_live_row(worker);
            for (cell, &value) in row[layout.field_range(DailyCurrentStateField::OnDrugByDrug)]
                .iter()
                .enumerate()
            {
                s58[cell] += value;
            }
            for (cell, &value) in row
                [layout.field_range(DailyCurrentStateField::InfectedOnDrugByPair)]
            .iter()
            .enumerate()
            {
                s60[cell] += value;
            }
            for (cell, &value) in row
                [layout.field_range(DailyCurrentStateField::InfectedOnAnyDrugByBacteria)]
            .iter()
            .enumerate()
            {
                s69[cell] += value;
            }
            b13 += row[layout
                .field_range(DailyCurrentStateField::InfectedAndOnDrugPeople)
                .start];
            b10 += row[layout
                .field_range(DailyCurrentStateField::WithResistancePeople)
                .start];
        }
        assert_eq!(s58, oracle.on_drug_by_drug(), "S58 drift");
        assert_eq!(s60, oracle.infected_on_drug_by_pair(), "S60 drift");
        assert_eq!(s69, oracle.infected_on_any_drug_by_bacteria(), "S69 drift");
        assert_eq!(b13, oracle.infected_and_on_drug_people(), "B13 drift");
        assert_eq!(b10, oracle.with_resistance_people(), "B10 drift");
        let _ = worker_of;
    }

    /// Applies one oracle mutation plus the matching production hooks and then
    /// re-verifies the whole stock against the scan oracle (the bounded
    /// test-only scan comparison required after every transition).
    struct Driver {
        exchange: DailySummaryExchange,
        tracker: CurrentStatePersonTracker,
        oracle: Oracle,
        worker_of: Vec<usize>,
    }

    impl Driver {
        fn new(people: usize, worker_of: Vec<usize>) -> Self {
            let workers = worker_of.iter().copied().max().map_or(1, |m| m + 1);
            Self {
                exchange: exchange(workers),
                tracker: CurrentStatePersonTracker::new(people),
                oracle: Oracle {
                    people: (0..people).map(|_| OraclePerson::default()).collect(),
                },
                worker_of,
            }
        }

        fn records_of(&self, person: usize) -> impl Iterator<Item = usize> + '_ {
            self.oracle.people[person].above_eps.iter().copied()
        }

        fn check(&self) {
            assert_live_matches_oracle(&self.exchange, &self.worker_of, &self.oracle);
        }

        fn start(&mut self, person: usize, drug: usize) {
            let prior_mask = self.oracle.people[person].mask;
            assert_eq!(prior_mask & (1 << drug), 0, "test drives real starts only");
            self.oracle.people[person].mask |= 1 << drug;
            treatment_drug_started(
                &self.exchange,
                &self.tracker,
                self.worker_of[person],
                person,
                drug,
                prior_mask,
                0,
                DRUGS,
                self.records_of(person),
            );
            self.check();
        }

        fn stop(&mut self, person: usize, drug: usize) {
            assert_ne!(
                self.oracle.people[person].mask & (1 << drug),
                0,
                "test drives real stops only"
            );
            self.oracle.people[person].mask &= !(1 << drug);
            let remaining_mask = self.oracle.people[person].mask;
            treatment_drug_stopped(
                &self.exchange,
                &self.tracker,
                self.worker_of[person],
                person,
                drug,
                remaining_mask,
                0,
                DRUGS,
                self.records_of(person),
            );
            self.check();
        }

        fn activate(&mut self, person: usize, bacteria: usize) {
            self.activate_with_resistance(person, bacteria, false);
        }

        fn activate_with_resistance(
            &mut self,
            person: usize,
            bacteria: usize,
            stored_resistance_positive: bool,
        ) {
            assert!(!self.oracle.people[person].above_eps.contains(&bacteria));
            self.oracle.people[person].above_eps.push(bacteria);
            if stored_resistance_positive {
                self.oracle.people[person].resistant.push(bacteria);
            }
            infection_activated(
                &self.exchange,
                &mut self.tracker,
                self.worker_of[person],
                person,
                bacteria,
                0,
                SCOPE[bacteria],
                stored_resistance_positive,
                self.oracle.people[person].mask,
                DRUGS,
            );
            self.check();
        }

        fn deactivate(&mut self, person: usize, bacteria: usize) {
            let pos = self.oracle.people[person]
                .above_eps
                .iter()
                .position(|&b| b == bacteria)
                .expect("test deactivates active records only");
            self.oracle.people[person].above_eps.swap_remove(pos);
            let stored_resistance_positive = self.oracle.people[person]
                .resistant
                .iter()
                .position(|&b| b == bacteria)
                .map(|pos| {
                    self.oracle.people[person].resistant.swap_remove(pos);
                    true
                })
                .unwrap_or(false);
            infection_deactivated(
                &self.exchange,
                &mut self.tracker,
                self.worker_of[person],
                person,
                bacteria,
                0,
                SCOPE[bacteria],
                stored_resistance_positive,
                self.oracle.people[person].mask,
                DRUGS,
            );
            self.check();
        }

        fn set_stored_resistance(&mut self, person: usize, bacteria: usize, positive: bool) {
            assert!(self.oracle.people[person].above_eps.contains(&bacteria));
            let old = self.oracle.people[person].resistant.contains(&bacteria);
            assert_ne!(
                old, positive,
                "test drives real profile-status transitions only"
            );
            if positive {
                self.oracle.people[person].resistant.push(bacteria);
            } else {
                let pos = self.oracle.people[person]
                    .resistant
                    .iter()
                    .position(|&b| b == bacteria)
                    .expect("positive record must be present in the oracle");
                self.oracle.people[person].resistant.swap_remove(pos);
            }
            b10_record_resistance_status_changed(
                &self.exchange,
                &mut self.tracker,
                self.worker_of[person],
                person,
                old,
                positive,
            );
            self.check();
        }

        /// Official kill order: every record retires first (mask still set),
        /// then the treatment mask is cleared with an empty record set.
        fn kill(&mut self, person: usize) {
            while let Some(&bacteria) = self.oracle.people[person].above_eps.last() {
                self.deactivate(person, bacteria);
            }
            let mask = self.oracle.people[person].mask;
            self.oracle.people[person].mask = 0;
            treatment_mask_cleared(
                &self.exchange,
                &self.tracker,
                self.worker_of[person],
                person,
                mask,
                0,
                DRUGS,
                self.records_of(person),
            );
            self.check();
        }
    }

    #[test]
    fn single_person_stocks_match_scan_oracle_after_every_transition() {
        let mut driver = Driver::new(1, vec![0]);
        driver.start(0, 1);
        driver.activate(0, 0);
        driver.activate(0, 2); // non-scope bacterium: S60/S69 yes, B13 no
        driver.start(0, 3);
        // Same-day switch away from drug 1.
        driver.stop(0, 1);
        driver.start(0, 2);
        driver.deactivate(0, 0);
        driver.stop(0, 3);
        driver.stop(0, 2);
        driver.activate(0, 1);
        driver.kill(0);
        assert_eq!(driver.tracker.reportable_infections(0), 0);
    }

    #[test]
    fn multiple_infections_and_courses_never_double_count() {
        let mut driver = Driver::new(2, vec![0, 0]);
        // Person 0: two infections sharing one bacterium is impossible by
        // contract; use two different bacteria plus two drugs.
        driver.activate(0, 0);
        driver.activate(0, 1);
        driver.start(0, 0);
        driver.start(0, 1);
        // Person 1: same bacteria, one drug; pairs must stay separate.
        driver.activate(1, 0);
        driver.start(1, 0);
        // Stopping one of person 0's two drugs keeps S69/B13 untouched.
        driver.stop(0, 1);
        assert_eq!(driver.tracker.reportable_infections(0), 2);
        // Clearing one infection while still on a drug.
        driver.deactivate(0, 0);
        driver.stop(0, 0);
        driver.deactivate(0, 1);
        driver.kill(1);
        driver.kill(0);
    }

    #[test]
    fn non_scope_bacterium_counts_for_s60_s69_but_not_b13() {
        let mut driver = Driver::new(1, vec![0]);
        driver.activate(0, 2); // h_pylori analogue
        driver.start(0, 2);
        let row = driver.exchange.current_state_live_row(0);
        assert_eq!(row[2], 1, "S58 drug 2");
        assert_eq!(row[DRUGS + 2 * DRUGS + 2], 1, "S60 pair (2, 2)");
        assert_eq!(row[DRUGS + PAIRS + 2], 1, "S69 bacterium 2");
        assert_eq!(row[DRUGS + PAIRS + BACTERIA], 0, "B13 excludes non-scope");
        driver.kill(0);
    }

    #[test]
    fn b13_distinct_person_membership_flips_only_at_boundaries() {
        let mut driver = Driver::new(1, vec![0]);
        driver.start(0, 0);
        driver.activate(0, 0);
        assert_eq!(driver.tracker.reportable_infections(0), 1);
        // A second reportable infection must not double-count the person.
        driver.activate(0, 1);
        let row = driver.exchange.current_state_live_row(0);
        assert_eq!(row[DRUGS + PAIRS + BACTERIA], 1, "B13 counts persons once");
        driver.deactivate(0, 0);
        let row = driver.exchange.current_state_live_row(0);
        assert_eq!(
            row[DRUGS + PAIRS + BACTERIA],
            1,
            "B13 survives one clearing"
        );
        driver.deactivate(0, 1);
        let row = driver.exchange.current_state_live_row(0);
        assert_eq!(row[DRUGS + PAIRS + BACTERIA], 0, "B13 clears at zero");
        driver.kill(0);
    }

    #[test]
    fn owner_partitioned_stocks_reduce_to_same_totals() {
        // Same scenario on one worker vs split across two owners must give the
        // same reduced totals at commit.
        let scenario = |worker_of: Vec<usize>| {
            let mut driver = Driver::new(4, worker_of);
            driver.activate(0, 0);
            driver.start(0, 1);
            driver.activate(1, 1);
            driver.start(1, 1);
            driver.activate(2, 2);
            driver.start(2, 0);
            driver.start(3, 3);
            driver.stop(1, 1);
            driver.deactivate(0, 0);
            driver
        };
        let one = scenario(vec![0, 0, 0, 0]);
        let two = scenario(vec![0, 0, 1, 1]);
        let row1 = one.exchange.current_state_live_row(0);
        let row2a = two.exchange.current_state_live_row(0);
        let row2b = two.exchange.current_state_live_row(1);
        let merged: Vec<u64> = row2a.iter().zip(row2b.iter()).map(|(a, b)| a + b).collect();
        assert_eq!(row1, merged, "partition-invariant totals");
    }

    #[test]
    fn kill_removes_every_membership() {
        let mut driver = Driver::new(1, vec![0]);
        driver.activate(0, 0);
        driver.activate(0, 2);
        driver.start(0, 0);
        driver.start(0, 2);
        driver.kill(0);
        let row = driver.exchange.current_state_live_row(0);
        assert!(
            row.iter().all(|&value| value == 0),
            "a dead person contributes to no current-state stock"
        );
    }

    #[test]
    fn b10_is_distinct_person_all_bacteria_and_bidirectional() {
        let mut driver = Driver::new(2, vec![0, 1]);
        driver.activate_with_resistance(0, 2, true); // H. pylori analogue is included.
        driver.activate_with_resistance(0, 0, true); // same person remains one.
        driver.activate(1, 1);
        assert_eq!(driver.tracker.resistant_infections(0), 2);
        assert_eq!(driver.tracker.resistant_infections(1), 0);

        driver.set_stored_resistance(1, 1, true);
        driver.set_stored_resistance(0, 2, false);
        assert_eq!(driver.tracker.resistant_infections(0), 1);
        driver.deactivate(0, 0);
        assert_eq!(driver.tracker.resistant_infections(0), 0);
        driver.set_stored_resistance(1, 1, false);
        driver.kill(0);
        driver.kill(1);
    }

    #[test]
    fn regional_stocks_match_independent_scan_after_mixed_owner_local_transitions() {
        const REGIONAL_DRUGS: usize = 62;
        #[derive(Clone, Copy)]
        struct Person {
            alive: bool,
            region: u8,
            age: u32,
            hospitalized: bool,
            mask: u64,
        }

        let exchange = DailySummaryExchange::new(
            1,
            DailySummaryLayout::new(1),
            false,
            false,
            false,
            false,
            false,
            false,
            REGIONAL_DRUGS,
            true,
            true,
        );
        let tracker = CurrentStatePersonTracker::new(7);
        let all_drugs = (1u64 << REGIONAL_DRUGS) - 1;
        let mut people = [
            Person {
                alive: true,
                region: 0,
                age: 6 * 365 - 1,
                hospitalized: false,
                mask: all_drugs,
            },
            Person {
                alive: true,
                region: 1,
                age: 15 * 365 - 1,
                hospitalized: true,
                mask: all_drugs,
            },
            Person {
                alive: true,
                region: 2,
                age: 50 * 365 - 1,
                hospitalized: false,
                mask: all_drugs,
            },
            Person {
                alive: true,
                region: 3,
                age: 80 * 365 - 1,
                hospitalized: true,
                mask: all_drugs,
            },
            Person {
                alive: true,
                region: 4,
                age: 20 * 365,
                hospitalized: false,
                mask: all_drugs,
            },
            Person {
                alive: true,
                region: 5,
                age: 90 * 365,
                hospitalized: true,
                mask: all_drugs,
            },
            Person {
                alive: true,
                region: 0,
                age: 2 * 365,
                hospitalized: false,
                mask: 0,
            },
        ];
        for person in people {
            seed_person_current_mask(&exchange, 0, person.mask, person.region, REGIONAL_DRUGS);
            seed_person_regional_demography(
                &exchange,
                0,
                person.region,
                person.age,
                person.hospitalized,
            );
        }

        let assert_scan = |exchange: &DailySummaryExchange, people: &[Person]| {
            let mut regional_drugs = vec![0u64; V1_OUTPUT_REGION_COUNT * REGIONAL_DRUGS];
            let mut regional_ages = [0u64; V1_OUTPUT_REGION_COUNT * V1_OUTPUT_AGE_GROUP_COUNT];
            let mut regional_hospital = [0u64; V1_OUTPUT_REGION_COUNT];
            for person in people.iter().filter(|person| person.alive) {
                let region = usize::from(person.region);
                let age_group = v1_output_age_group(person.age);
                regional_ages[region * V1_OUTPUT_AGE_GROUP_COUNT + age_group] += 1;
                regional_hospital[region] += u64::from(person.hospitalized);
                let mut mask = person.mask;
                while mask != 0 {
                    let drug = mask.trailing_zeros() as usize;
                    mask &= mask - 1;
                    regional_drugs[region * REGIONAL_DRUGS + drug] += 1;
                }
            }
            let row = exchange.current_state_live_row(0);
            let layout = DailyCurrentStateSummaryLayout::new(1, REGIONAL_DRUGS);
            assert_eq!(
                &row[layout.field_range(DailyCurrentStateField::OnDrugByRegionDrug)],
                regional_drugs
            );
            assert_eq!(
                &row[layout.field_range(DailyCurrentStateField::LivingByRegionAge)],
                &regional_ages
            );
            assert_eq!(
                &row[layout.field_range(DailyCurrentStateField::HospitalizedByRegion)],
                &regional_hospital
            );
        };
        assert_scan(&exchange, &people);
        let layout = DailyCurrentStateSummaryLayout::new(1, REGIONAL_DRUGS);
        let initial = exchange.current_state_live_row(0);
        assert!(
            initial[layout.field_range(DailyCurrentStateField::OnDrugByRegionDrug)]
                .iter()
                .all(|&count| count == 1)
        );

        // Exact 6/15/50/80 boundaries; host-only scheduler thresholds would
        // leave the output bin unchanged and are no-ops in the same helper.
        for person in 0..4 {
            let previous = people[person].age;
            people[person].age += 1;
            regional_age_changed(
                &exchange,
                0,
                people[person].region,
                previous,
                people[person].age,
            );
            assert_scan(&exchange, &people);
        }
        regional_age_changed(&exchange, 0, people[4].region, 20 * 365, 20 * 365 + 1);
        assert_scan(&exchange, &people);

        // No-drug -> one -> multi -> one -> none on a real current-bit path.
        for drug in [0usize, 61] {
            let person = 6;
            let prior = people[person].mask;
            people[person].mask |= 1 << drug;
            treatment_drug_started(
                &exchange,
                &tracker,
                0,
                person,
                drug,
                prior,
                people[person].region,
                REGIONAL_DRUGS,
                std::iter::empty(),
            );
            assert_scan(&exchange, &people);
        }
        for drug in [0usize, 61] {
            let person = 6;
            people[person].mask &= !(1 << drug);
            treatment_drug_stopped(
                &exchange,
                &tracker,
                0,
                person,
                drug,
                people[person].mask,
                people[person].region,
                REGIONAL_DRUGS,
                std::iter::empty(),
            );
            assert_scan(&exchange, &people);
        }

        // True travel while treated moves all 62 bits and the age stock.
        let previous_region = people[0].region;
        people[0].region = 5;
        effective_region_changed(
            &exchange,
            0,
            previous_region,
            people[0].region,
            people[0].age,
            people[0].hospitalized,
            people[0].mask,
            REGIONAL_DRUGS,
        );
        assert_scan(&exchange, &people);

        // Legal regional movement of a hospitalized person moves S85 too;
        // explicit discharge/admission flip only the current region.
        let previous_region = people[3].region;
        people[3].region = 4;
        effective_region_changed(
            &exchange,
            0,
            previous_region,
            people[3].region,
            people[3].age,
            true,
            people[3].mask,
            REGIONAL_DRUGS,
        );
        assert_scan(&exchange, &people);
        people[3].hospitalized = false;
        hospital_status_changed(&exchange, 0, people[3].region, false);
        assert_scan(&exchange, &people);
        people[3].hospitalized = true;
        hospital_status_changed(&exchange, 0, people[3].region, true);
        assert_scan(&exchange, &people);

        // Death removes age/hospital and all current-course bits with no scan.
        let dead = 2;
        remove_person_regional_demography(
            &exchange,
            0,
            people[dead].region,
            people[dead].age,
            people[dead].hospitalized,
        );
        let cleared = people[dead].mask;
        people[dead].mask = 0;
        people[dead].alive = false;
        treatment_mask_cleared(
            &exchange,
            &tracker,
            0,
            dead,
            cleared,
            people[dead].region,
            REGIONAL_DRUGS,
            std::iter::empty(),
        );
        assert_scan(&exchange, &people);
    }

    #[test]
    fn regional_age_groups_use_exact_v1_day_boundaries() {
        for (boundary, below_group, at_group) in [
            (6 * 365, 0, 1),
            (15 * 365, 1, 2),
            (50 * 365, 2, 3),
            (80 * 365, 3, 4),
        ] {
            assert_eq!(v1_output_age_group(boundary - 1), below_group);
            assert_eq!(v1_output_age_group(boundary), at_group);
        }
    }

    #[test]
    fn disabled_current_state_skips_every_regional_transition_before_resolution_or_mask_walk() {
        let exchange = DailySummaryExchange::new(
            1,
            DailySummaryLayout::new(1),
            false,
            false,
            false,
            false,
            false,
            false,
            62,
            false,
            false,
        );
        assert!(!exchange.tracks_current_state());

        // The invalid sentinel proves each helper returns before resolving a
        // region; the full mask makes the expensive travel case explicit.
        seed_person_regional_demography(&exchange, 0, u8::MAX, 20 * 365, true);
        regional_age_changed(&exchange, 0, u8::MAX, 6 * 365 - 1, 6 * 365);
        effective_region_changed(
            &exchange,
            0,
            u8::MAX,
            u8::MAX,
            20 * 365,
            true,
            (1u64 << 62) - 1,
            62,
        );
        hospital_status_changed(&exchange, 0, u8::MAX, true);
        remove_person_regional_demography(&exchange, 0, u8::MAX, 20 * 365, true);
        assert!(exchange.current_state_live_row(0).is_empty());
    }

    #[test]
    fn b10_adds_exactly_one_byte_per_person() {
        for people in [0, 1, 17, 4_096] {
            let tracker = CurrentStatePersonTracker::new(people);
            assert_eq!(tracker.b10_resident_bytes(), people);
        }
    }

    #[test]
    fn s81_adds_exactly_one_byte_per_person() {
        for people in [0, 1, 17, 4_096] {
            let tracker = CurrentStatePersonTracker::new(people);
            assert_eq!(tracker.s81_resident_bytes(), people);
        }
    }
}
