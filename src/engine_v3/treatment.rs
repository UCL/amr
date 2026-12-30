pub(crate) mod empiric;
pub(crate) mod external;
#[cfg(test)]
use crate::config::parameter_store;
use crate::config::{ParameterStore, RegionParameters};
use crate::engine_v3::owner_arena::{ArenaSlice, OwnerArena, OwnerArenaLayout};
use crate::engine_v3::rng::splitmix64;
use crate::engine_v3::science::V3ScientificProgram;
use crate::rules::ParameterKeyCache;
use crate::simulation::population::{
    drug_class_for_drug, DrugClass, Region, BACTERIA_COUNT, BACTERIA_LIST, DRUG_SHORT_NAMES,
    INFECTION_EPS,
};
use std::cmp::Reverse;
#[cfg(feature = "prophylaxis-pool-telemetry")]
use std::collections::BTreeMap;
use std::collections::BinaryHeap;
#[cfg(feature = "prophylaxis-pool-telemetry")]
use std::fs::OpenOptions;
#[cfg(feature = "prophylaxis-pool-telemetry")]
use std::io::{self, BufWriter, Write};
#[cfg(feature = "prophylaxis-pool-telemetry")]
use std::path::Path;
#[cfg(any(
    feature = "r8-05-formulary-telemetry",
    feature = "r8-23-eligibility-telemetry"
))]
use std::sync::atomic::{AtomicU64, Ordering};
#[cfg(feature = "prophylaxis-pool-telemetry")]
use std::sync::{Mutex, OnceLock};

const SYNDROME_COUNT: usize = 11;
const ACTIVE_SYNDROME_COUNT: usize = SYNDROME_COUNT - 1;
const ACTIVE_SYNDROME_ORDER_BITS: usize = ACTIVE_SYNDROME_COUNT * 4;
const ACTIVE_SYNDROME_MASK_SHIFT: usize = ACTIVE_SYNDROME_ORDER_BITS;
const ACTIVE_SYNDROME_MASK: u16 = (1u16 << ACTIVE_SYNDROME_COUNT) - 1;
const _: () = assert!(BACTERIA_COUNT <= u8::MAX as usize);
const _: () = assert!(ACTIVE_SYNDROME_MASK_SHIFT + ACTIVE_SYNDROME_COUNT <= u64::BITS as usize);
const _: () = assert!(std::mem::size_of::<ActiveSyndromeSet>() == 8);

#[cfg(feature = "prophylaxis-pool-telemetry")]
const PROPHYLAXIS_TELEMETRY_DRUGS: [&str; 6] = [
    "trim_sulf",
    "azithromycin",
    "ciprofloxacin",
    "levofloxacin",
    "amoxicillin",
    "meropenem",
];
#[cfg(feature = "prophylaxis-pool-telemetry")]
const PROPHYLAXIS_EXCLUSION_UNAVAILABLE: u16 = 1 << 0;
#[cfg(feature = "prophylaxis-pool-telemetry")]
const PROPHYLAXIS_EXCLUSION_NOT_INTRODUCED: u16 = 1 << 1;
#[cfg(feature = "prophylaxis-pool-telemetry")]
const PROPHYLAXIS_EXCLUSION_DETECTED_RESISTANCE: u16 = 1 << 2;
#[cfg(feature = "prophylaxis-pool-telemetry")]
const PROPHYLAXIS_EXCLUSION_ALLERGY: u16 = 1 << 3;
#[cfg(feature = "prophylaxis-pool-telemetry")]
const PROPHYLAXIS_EXCLUSION_AGE: u16 = 1 << 4;
#[cfg(feature = "prophylaxis-pool-telemetry")]
const PROPHYLAXIS_EXCLUSION_RESERVE: u16 = 1 << 5;
#[cfg(feature = "prophylaxis-pool-telemetry")]
const PROPHYLAXIS_EXCLUSION_NONMEMBER: u16 = 1 << 6;
#[cfg(feature = "prophylaxis-pool-telemetry")]
const PROPHYLAXIS_EXCLUSION_FAILURE_CURRENT_RECENT: u16 = 1 << 7;

#[cfg(feature = "prophylaxis-pool-telemetry")]
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct ProphylaxisSelectionKey {
    day: u64,
    drug: u8,
    trigger: u8,
    targeted_precedence: bool,
    symptomatic: bool,
    immunodeficient: bool,
    candidate_admitted: bool,
    base_score_bits: u64,
    spectrum_factor_bits: u64,
    availability_bits: u64,
    availability_threshold_result: bool,
    final_score_bits: u64,
    selected: bool,
    exclusion_mask: u16,
}

#[cfg(feature = "prophylaxis-pool-telemetry")]
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct ProphylaxisCourseKey {
    day: u64,
    drug: u8,
    trigger: u8,
    requested_context: u8,
    outcome: u8,
    prior_current: bool,
    prior_context: u8,
    stored_context_after: u8,
}

#[cfg(feature = "prophylaxis-pool-telemetry")]
#[derive(Default)]
struct ProphylaxisPoolTelemetry {
    days: BTreeMap<u64, u64>,
    selection: BTreeMap<ProphylaxisSelectionKey, u64>,
    course: BTreeMap<ProphylaxisCourseKey, u64>,
    stock: BTreeMap<(u64, u8, u8), u64>,
    on_drug: BTreeMap<(u64, u8), u64>,
    person_priority_context: BTreeMap<(u64, u8), u64>,
}

#[cfg(feature = "prophylaxis-pool-telemetry")]
static PROPHYLAXIS_POOL_TELEMETRY: OnceLock<Mutex<ProphylaxisPoolTelemetry>> = OnceLock::new();

#[cfg(feature = "prophylaxis-pool-telemetry")]
fn prophylaxis_pool_telemetry() -> &'static Mutex<ProphylaxisPoolTelemetry> {
    PROPHYLAXIS_POOL_TELEMETRY.get_or_init(|| Mutex::new(ProphylaxisPoolTelemetry::default()))
}

#[cfg(feature = "prophylaxis-pool-telemetry")]
#[inline(always)]
fn prophylaxis_trigger_code(trigger: TreatmentSelectionTrigger) -> u8 {
    match trigger {
        TreatmentSelectionTrigger::Routine => 0,
        TreatmentSelectionTrigger::TreatmentFailure => 1,
        TreatmentSelectionTrigger::Restart { .. } => 2,
    }
}

#[cfg(feature = "prophylaxis-pool-telemetry")]
#[inline(always)]
pub(crate) fn treatment_context_code(context: TreatmentUseContext) -> u8 {
    match context {
        TreatmentUseContext::None => 0,
        TreatmentUseContext::Empiric => 1,
        TreatmentUseContext::Targeted => 2,
        TreatmentUseContext::Prophylaxis => 3,
        TreatmentUseContext::OtherActiveAsymptomaticModelledInfection => 4,
        TreatmentUseContext::OtherNoActiveModelledInfection => 5,
        TreatmentUseContext::Other => 6,
    }
}

#[cfg(feature = "prophylaxis-pool-telemetry")]
pub(crate) fn record_prophylaxis_course_action(
    day: u64,
    context: TreatmentSelectionContext,
    drug: usize,
    requested_context: TreatmentUseContext,
    outcome: TreatmentStartOutcome,
    prior_current: bool,
    prior_context: TreatmentUseContext,
    stored_context_after: TreatmentUseContext,
) {
    let key = ProphylaxisCourseKey {
        day,
        drug: drug as u8,
        trigger: prophylaxis_trigger_code(context.selection_trigger),
        requested_context: treatment_context_code(requested_context),
        outcome: match outcome {
            TreatmentStartOutcome::Started => 0,
            TreatmentStartOutcome::Refreshed => 1,
            TreatmentStartOutcome::AtCapacity => 2,
        },
        prior_current,
        prior_context: treatment_context_code(prior_context),
        stored_context_after: treatment_context_code(stored_context_after),
    };
    *prophylaxis_pool_telemetry()
        .lock()
        .expect("prophylaxis telemetry mutex poisoned")
        .course
        .entry(key)
        .or_default() += 1;
}

#[cfg(feature = "prophylaxis-pool-telemetry")]
pub(crate) fn record_prophylaxis_stock(
    day: u64,
    stock: &BTreeMap<(u8, u8), u64>,
    on_drug: &[u64],
    person_priority_context: &[u64; 7],
) {
    let mut telemetry = prophylaxis_pool_telemetry()
        .lock()
        .expect("prophylaxis telemetry mutex poisoned");
    *telemetry.days.entry(day).or_default() += 1;
    for (&(drug, context), &count) in stock {
        *telemetry.stock.entry((day, drug, context)).or_default() += count;
    }
    for (drug, &count) in on_drug.iter().enumerate() {
        if count != 0 {
            *telemetry.on_drug.entry((day, drug as u8)).or_default() += count;
        }
    }
    for (context, &count) in person_priority_context.iter().enumerate() {
        if count != 0 {
            *telemetry
                .person_priority_context
                .entry((day, context as u8))
                .or_default() += count;
        }
    }
}

#[cfg(feature = "prophylaxis-pool-telemetry")]
pub(crate) fn write_prophylaxis_pool_telemetry(path: &Path) -> io::Result<()> {
    let telemetry = prophylaxis_pool_telemetry()
        .lock()
        .expect("prophylaxis telemetry mutex poisoned");
    let file = OpenOptions::new().write(true).create_new(true).open(path)?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, "{{\"schema\":\"amr.prophylaxis-pool-telemetry.v1\",\"row\":\"header\",\"baseline_drug_context_joint\":\"unmeasured\",\"zero_cells\":\"omitted rows within declared dimensions are exact zero\",\"triggers\":[\"routine\",\"failure\",\"restart\"],\"contexts\":[\"none\",\"empiric\",\"targeted\",\"prophylaxis\",\"other_active_asymptomatic_modelled_infection\",\"other_no_active_modelled_infection\",\"other_unknown_legacy\"],\"outcomes\":[\"started\",\"refreshed\",\"at_capacity\"],\"selection_drugs\":[\"trim_sulf\",\"azithromycin\",\"ciprofloxacin\",\"levofloxacin\",\"amoxicillin\",\"meropenem\"],\"exclusion_bits\":{{\"unavailable\":1,\"not_introduced\":2,\"detected_resistance\":4,\"allergy\":8,\"age\":16,\"reserve\":32,\"nonmember\":64,\"failure_current_recent\":128}}}}")?;
    for (day, shard_observations) in &telemetry.days {
        writeln!(
            writer,
            "{{\"row\":\"day\",\"day\":{},\"shard_observations\":{}}}",
            day, shard_observations
        )?;
    }
    for (key, count) in &telemetry.selection {
        writeln!(writer, "{{\"row\":\"selection\",\"day\":{},\"drug\":\"{}\",\"trigger\":{},\"targeted_precedence\":{},\"symptomatic\":{},\"immunodeficient\":{},\"candidate_admitted\":{},\"base_score_bits\":{},\"spectrum_factor_bits\":{},\"availability_bits\":{},\"availability_threshold_result\":{},\"final_score_bits\":{},\"selected\":{},\"exclusion_mask\":{},\"count\":{}}}", key.day, DRUG_SHORT_NAMES[key.drug as usize], key.trigger, key.targeted_precedence, key.symptomatic, key.immunodeficient, key.candidate_admitted, key.base_score_bits, key.spectrum_factor_bits, key.availability_bits, key.availability_threshold_result, key.final_score_bits, key.selected, key.exclusion_mask, count)?;
    }
    for (key, count) in &telemetry.course {
        writeln!(writer, "{{\"row\":\"course_action\",\"day\":{},\"drug\":\"{}\",\"trigger\":{},\"requested_context\":{},\"outcome\":{},\"prior_current\":{},\"prior_context\":{},\"stored_context_after\":{},\"count\":{}}}", key.day, DRUG_SHORT_NAMES[key.drug as usize], key.trigger, key.requested_context, key.outcome, key.prior_current, key.prior_context, key.stored_context_after, count)?;
    }
    for (&(day, drug, context), count) in &telemetry.stock {
        let on_drug = telemetry.on_drug.get(&(day, drug)).copied().unwrap_or(0);
        writeln!(writer, "{{\"row\":\"stock\",\"day\":{},\"drug\":\"{}\",\"stored_context\":{},\"current_person_drug_records\":{},\"existing_on_drug_by_drug\":{}}}", day, DRUG_SHORT_NAMES[drug as usize], context, count, on_drug)?;
    }
    for (&(day, context), count) in &telemetry.person_priority_context {
        writeln!(
            writer,
            "{{\"row\":\"person_priority_context\",\"day\":{},\"context\":{},\"count\":{}}}",
            day, context, count
        )?;
    }
    writer.flush()?;
    writer.get_ref().sync_all()
}

#[cfg(feature = "r8-05-formulary-telemetry")]
pub(crate) const FORMULARY_STRATUM_COUNT: usize = 6;

#[cfg(feature = "r8-05-formulary-telemetry")]
struct FormularyTelemetryCounters {
    routine_exposures: [AtomicU64; FORMULARY_STRATUM_COUNT],
    accepted_draws: [AtomicU64; FORMULARY_STRATUM_COUNT],
    old_law_accepted_draws: [AtomicU64; FORMULARY_STRATUM_COUNT],
    selection_reached: [AtomicU64; FORMULARY_STRATUM_COUNT],
    no_viable_candidate: [AtomicU64; FORMULARY_STRATUM_COUNT],
    successful_course_actions: [AtomicU64; FORMULARY_STRATUM_COUNT],
    started_actions: [AtomicU64; FORMULARY_STRATUM_COUNT],
    refreshed_actions: [AtomicU64; FORMULARY_STRATUM_COUNT],
    at_capacity: [AtomicU64; FORMULARY_STRATUM_COUNT],
    forced_action_suppressed: [AtomicU64; FORMULARY_STRATUM_COUNT],
}

#[cfg(feature = "r8-05-formulary-telemetry")]
impl FormularyTelemetryCounters {
    const fn new() -> Self {
        Self {
            routine_exposures: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
            accepted_draws: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
            old_law_accepted_draws: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
            selection_reached: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
            no_viable_candidate: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
            successful_course_actions: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
            started_actions: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
            refreshed_actions: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
            at_capacity: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
            forced_action_suppressed: [const { AtomicU64::new(0) }; FORMULARY_STRATUM_COUNT],
        }
    }
}

#[cfg(feature = "r8-05-formulary-telemetry")]
static FORMULARY_TELEMETRY: FormularyTelemetryCounters = FormularyTelemetryCounters::new();

#[cfg(feature = "r8-05-formulary-telemetry")]
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct FormularyTelemetrySnapshot {
    pub routine_exposures: [u64; FORMULARY_STRATUM_COUNT],
    pub accepted_draws: [u64; FORMULARY_STRATUM_COUNT],
    pub old_law_accepted_draws: [u64; FORMULARY_STRATUM_COUNT],
    pub selection_reached: [u64; FORMULARY_STRATUM_COUNT],
    pub no_viable_candidate: [u64; FORMULARY_STRATUM_COUNT],
    pub successful_course_actions: [u64; FORMULARY_STRATUM_COUNT],
    pub started_actions: [u64; FORMULARY_STRATUM_COUNT],
    pub refreshed_actions: [u64; FORMULARY_STRATUM_COUNT],
    pub at_capacity: [u64; FORMULARY_STRATUM_COUNT],
    pub forced_action_suppressed: [u64; FORMULARY_STRATUM_COUNT],
}

#[cfg(feature = "r8-05-formulary-telemetry")]
#[inline(always)]
pub(crate) fn formulary_stratum(available_drug_count: usize) -> usize {
    available_drug_count.min(FORMULARY_STRATUM_COUNT - 1)
}

#[cfg(feature = "r8-05-formulary-telemetry")]
#[inline]
fn add_formulary_counter(
    counters: &[AtomicU64; FORMULARY_STRATUM_COUNT],
    stratum: usize,
    value: u64,
) {
    if value != 0 {
        counters[stratum].fetch_add(value, Ordering::Relaxed);
    }
}

#[cfg(feature = "r8-05-formulary-telemetry")]
pub(crate) fn record_formulary_selection_reached(available_drug_count: usize) {
    add_formulary_counter(
        &FORMULARY_TELEMETRY.selection_reached,
        formulary_stratum(available_drug_count),
        1,
    );
}

#[cfg(feature = "r8-05-formulary-telemetry")]
pub(crate) fn record_formulary_no_viable_candidate(available_drug_count: usize) {
    add_formulary_counter(
        &FORMULARY_TELEMETRY.no_viable_candidate,
        formulary_stratum(available_drug_count),
        1,
    );
}

#[cfg(feature = "r8-05-formulary-telemetry")]
pub(crate) fn record_formulary_forced_action_suppressed(available_drug_count: usize) {
    add_formulary_counter(
        &FORMULARY_TELEMETRY.forced_action_suppressed,
        formulary_stratum(available_drug_count),
        1,
    );
}

#[cfg(feature = "r8-05-formulary-telemetry")]
pub(crate) fn record_formulary_course_action(
    available_drug_count: usize,
    outcome: TreatmentStartOutcome,
) {
    let stratum = formulary_stratum(available_drug_count);
    match outcome {
        TreatmentStartOutcome::Started => {
            add_formulary_counter(&FORMULARY_TELEMETRY.started_actions, stratum, 1);
            add_formulary_counter(&FORMULARY_TELEMETRY.successful_course_actions, stratum, 1);
        }
        TreatmentStartOutcome::Refreshed => {
            add_formulary_counter(&FORMULARY_TELEMETRY.refreshed_actions, stratum, 1);
            add_formulary_counter(&FORMULARY_TELEMETRY.successful_course_actions, stratum, 1);
        }
        TreatmentStartOutcome::AtCapacity => {
            add_formulary_counter(&FORMULARY_TELEMETRY.at_capacity, stratum, 1);
        }
    }
}

#[cfg(feature = "r8-05-formulary-telemetry")]
pub(crate) fn formulary_telemetry_snapshot() -> Option<FormularyTelemetrySnapshot> {
    let load = |values: &[AtomicU64; FORMULARY_STRATUM_COUNT]| {
        std::array::from_fn(|index| values[index].load(Ordering::Relaxed))
    };
    Some(FormularyTelemetrySnapshot {
        routine_exposures: load(&FORMULARY_TELEMETRY.routine_exposures),
        accepted_draws: load(&FORMULARY_TELEMETRY.accepted_draws),
        old_law_accepted_draws: load(&FORMULARY_TELEMETRY.old_law_accepted_draws),
        selection_reached: load(&FORMULARY_TELEMETRY.selection_reached),
        no_viable_candidate: load(&FORMULARY_TELEMETRY.no_viable_candidate),
        successful_course_actions: load(&FORMULARY_TELEMETRY.successful_course_actions),
        started_actions: load(&FORMULARY_TELEMETRY.started_actions),
        refreshed_actions: load(&FORMULARY_TELEMETRY.refreshed_actions),
        at_capacity: load(&FORMULARY_TELEMETRY.at_capacity),
        forced_action_suppressed: load(&FORMULARY_TELEMETRY.forced_action_suppressed),
    })
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
const UTI_TELEMETRY_TRIGGER_COUNT: usize = 3;
#[cfg(feature = "r8-23-eligibility-telemetry")]
const UTI_TELEMETRY_MODE_COUNT: usize = 2;
#[cfg(feature = "r8-23-eligibility-telemetry")]
const UTI_TELEMETRY_SEPSIS_COUNT: usize = 2;
#[cfg(feature = "r8-23-eligibility-telemetry")]
const UTI_TELEMETRY_DRUG_COUNT: usize = 2;
#[cfg(feature = "r8-23-eligibility-telemetry")]
const UTI_TELEMETRY_SYNDROME_COUNT: usize = 1 << ACTIVE_SYNDROME_COUNT;
#[cfg(feature = "r8-23-eligibility-telemetry")]
const UTI_TELEMETRY_EVENT_CELL_COUNT: usize = UTI_TELEMETRY_TRIGGER_COUNT
    * UTI_TELEMETRY_MODE_COUNT
    * UTI_TELEMETRY_SEPSIS_COUNT
    * UTI_TELEMETRY_SYNDROME_COUNT;
#[cfg(feature = "r8-23-eligibility-telemetry")]
const UTI_TELEMETRY_CELL_COUNT: usize = UTI_TELEMETRY_EVENT_CELL_COUNT * UTI_TELEMETRY_DRUG_COUNT;
#[cfg(feature = "r8-23-eligibility-telemetry")]
const UTI_TELEMETRY_SELECTED_CELL_COUNT: usize =
    UTI_TELEMETRY_EVENT_CELL_COUNT * DRUG_SHORT_NAMES.len();

#[cfg(feature = "r8-23-eligibility-telemetry")]
struct UtiEligibilityTelemetryCounters {
    opportunities: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    old_candidate_admitted: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    new_candidate_admitted: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    blocked_candidates: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    selections: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    other_drug_selections: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    successful_starts: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    successful_refreshes: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    replacement_actions: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    no_candidate_outcomes: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    at_capacity: [AtomicU64; UTI_TELEMETRY_CELL_COUNT],
    selection_event_opportunities: [AtomicU64; UTI_TELEMETRY_EVENT_CELL_COUNT],
    selection_event_no_candidate: [AtomicU64; UTI_TELEMETRY_EVENT_CELL_COUNT],
    selected_drug_selections: [AtomicU64; UTI_TELEMETRY_SELECTED_CELL_COUNT],
    selected_drug_starts: [AtomicU64; UTI_TELEMETRY_SELECTED_CELL_COUNT],
    selected_drug_refreshes: [AtomicU64; UTI_TELEMETRY_SELECTED_CELL_COUNT],
    selected_drug_at_capacity: [AtomicU64; UTI_TELEMETRY_SELECTED_CELL_COUNT],
    selected_drug_replacements: [AtomicU64; UTI_TELEMETRY_SELECTED_CELL_COUNT],
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
impl UtiEligibilityTelemetryCounters {
    const fn new() -> Self {
        Self {
            opportunities: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            old_candidate_admitted: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            new_candidate_admitted: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            blocked_candidates: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            selections: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            other_drug_selections: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            successful_starts: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            successful_refreshes: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            replacement_actions: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            no_candidate_outcomes: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            at_capacity: [const { AtomicU64::new(0) }; UTI_TELEMETRY_CELL_COUNT],
            selection_event_opportunities: [const { AtomicU64::new(0) };
                UTI_TELEMETRY_EVENT_CELL_COUNT],
            selection_event_no_candidate: [const { AtomicU64::new(0) };
                UTI_TELEMETRY_EVENT_CELL_COUNT],
            selected_drug_selections: [const { AtomicU64::new(0) };
                UTI_TELEMETRY_SELECTED_CELL_COUNT],
            selected_drug_starts: [const { AtomicU64::new(0) }; UTI_TELEMETRY_SELECTED_CELL_COUNT],
            selected_drug_refreshes: [const { AtomicU64::new(0) };
                UTI_TELEMETRY_SELECTED_CELL_COUNT],
            selected_drug_at_capacity: [const { AtomicU64::new(0) };
                UTI_TELEMETRY_SELECTED_CELL_COUNT],
            selected_drug_replacements: [const { AtomicU64::new(0) };
                UTI_TELEMETRY_SELECTED_CELL_COUNT],
        }
    }
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
static UTI_ELIGIBILITY_TELEMETRY: UtiEligibilityTelemetryCounters =
    UtiEligibilityTelemetryCounters::new();

#[cfg(feature = "r8-23-eligibility-telemetry")]
#[inline(always)]
fn uti_telemetry_trigger(trigger: TreatmentSelectionTrigger) -> usize {
    match trigger {
        TreatmentSelectionTrigger::Routine => 0,
        TreatmentSelectionTrigger::TreatmentFailure => 1,
        TreatmentSelectionTrigger::Restart { .. } => 2,
    }
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
#[inline(always)]
fn uti_telemetry_drug_lane(drug: usize) -> Option<usize> {
    match DRUG_SHORT_NAMES.get(drug).copied() {
        Some("nitrofurantoin") => Some(0),
        Some("fosfomycin") => Some(1),
        _ => None,
    }
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
#[inline(always)]
fn uti_telemetry_cell(context: TreatmentSelectionContext, drug_lane: usize) -> usize {
    uti_telemetry_event_cell(context) * UTI_TELEMETRY_DRUG_COUNT + drug_lane
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
#[inline(always)]
fn uti_telemetry_event_cell(context: TreatmentSelectionContext) -> usize {
    let trigger = uti_telemetry_trigger(context.selection_trigger);
    let mode = usize::from(context.identified_bacteria_mask != 0);
    let sepsis = usize::from(context.has_sepsis);
    (((trigger * UTI_TELEMETRY_MODE_COUNT + mode) * UTI_TELEMETRY_SEPSIS_COUNT + sepsis)
        * UTI_TELEMETRY_SYNDROME_COUNT)
        + context.active_syndromes.mask() as usize
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
#[inline]
fn add_uti_counter(counters: &[AtomicU64; UTI_TELEMETRY_CELL_COUNT], cell: usize) {
    counters[cell].fetch_add(1, Ordering::Relaxed);
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
#[inline]
fn add_uti_event_counter(counters: &[AtomicU64; UTI_TELEMETRY_EVENT_CELL_COUNT], cell: usize) {
    counters[cell].fetch_add(1, Ordering::Relaxed);
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
#[inline]
fn add_uti_selected_counter(
    counters: &[AtomicU64; UTI_TELEMETRY_SELECTED_CELL_COUNT],
    cell: usize,
) {
    counters[cell].fetch_add(1, Ordering::Relaxed);
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
fn record_uti_selection(
    context: TreatmentSelectionContext,
    old_mask: u64,
    new_mask: u64,
    choice: Option<TreatmentChoice>,
) {
    for drug in 0..DRUG_SHORT_NAMES.len() {
        let Some(drug_lane) = uti_telemetry_drug_lane(drug) else {
            continue;
        };
        let cell = uti_telemetry_cell(context, drug_lane);
        let bit = drug_bit(drug);
        add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.opportunities, cell);
        if old_mask & bit != 0 {
            add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.old_candidate_admitted, cell);
        }
        if new_mask & bit != 0 {
            add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.new_candidate_admitted, cell);
        }
        if old_mask & bit != 0 && new_mask & bit == 0 {
            add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.blocked_candidates, cell);
        }
        match choice {
            Some(selected) if selected.drug as usize == drug => {
                add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.selections, cell)
            }
            Some(_) => add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.other_drug_selections, cell),
            None => add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.no_candidate_outcomes, cell),
        }
    }
    let event_cell = uti_telemetry_event_cell(context);
    add_uti_event_counter(
        &UTI_ELIGIBILITY_TELEMETRY.selection_event_opportunities,
        event_cell,
    );
    match choice {
        Some(selected) => {
            let selected_cell = event_cell * DRUG_SHORT_NAMES.len() + selected.drug as usize;
            add_uti_selected_counter(
                &UTI_ELIGIBILITY_TELEMETRY.selected_drug_selections,
                selected_cell,
            );
        }
        None => add_uti_event_counter(
            &UTI_ELIGIBILITY_TELEMETRY.selection_event_no_candidate,
            event_cell,
        ),
    }
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
pub(crate) fn record_uti_course_action(
    context: TreatmentSelectionContext,
    drug: usize,
    outcome: TreatmentStartOutcome,
) {
    let event_cell = uti_telemetry_event_cell(context);
    let selected_cell = event_cell * DRUG_SHORT_NAMES.len() + drug;
    match outcome {
        TreatmentStartOutcome::Started => {
            add_uti_selected_counter(
                &UTI_ELIGIBILITY_TELEMETRY.selected_drug_starts,
                selected_cell,
            );
            if !matches!(
                context.selection_trigger,
                TreatmentSelectionTrigger::Routine
            ) {
                add_uti_selected_counter(
                    &UTI_ELIGIBILITY_TELEMETRY.selected_drug_replacements,
                    selected_cell,
                );
            }
        }
        TreatmentStartOutcome::Refreshed => add_uti_selected_counter(
            &UTI_ELIGIBILITY_TELEMETRY.selected_drug_refreshes,
            selected_cell,
        ),
        TreatmentStartOutcome::AtCapacity => add_uti_selected_counter(
            &UTI_ELIGIBILITY_TELEMETRY.selected_drug_at_capacity,
            selected_cell,
        ),
    }
    let Some(drug_lane) = uti_telemetry_drug_lane(drug) else {
        return;
    };
    let cell = uti_telemetry_cell(context, drug_lane);
    match outcome {
        TreatmentStartOutcome::Started => {
            add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.successful_starts, cell);
            if !matches!(
                context.selection_trigger,
                TreatmentSelectionTrigger::Routine
            ) {
                add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.replacement_actions, cell);
            }
        }
        TreatmentStartOutcome::Refreshed => {
            add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.successful_refreshes, cell)
        }
        TreatmentStartOutcome::AtCapacity => {
            add_uti_counter(&UTI_ELIGIBILITY_TELEMETRY.at_capacity, cell)
        }
    }
}

#[cfg(feature = "r8-23-eligibility-telemetry")]
pub(crate) fn uti_eligibility_telemetry_json() -> String {
    let triggers = ["routine", "failure", "restart"];
    let modes = ["empiric", "targeted"];
    let drugs = ["nitrofurantoin", "fosfomycin"];
    let active_law = "new";
    let mut output = format!(
        "{{\"schema\":\"amr.r8-23-eligibility-telemetry.v2\",\"active_law\":\"{active_law}\",\"units\":{{\"local_candidate_cells\":\"local-drug candidate-lane observations; opportunities and whole-selection outcomes are duplicated once for each of the two local-drug lanes\",\"selection_event_cells\":\"unique selection-event counts\",\"selected_drug_cells\":\"actual selected-course event counts\"}},\"local_candidate_cells\":["
    );
    let mut first = true;
    for trigger in 0..UTI_TELEMETRY_TRIGGER_COUNT {
        for mode in 0..UTI_TELEMETRY_MODE_COUNT {
            for sepsis in 0..UTI_TELEMETRY_SEPSIS_COUNT {
                for drug in 0..UTI_TELEMETRY_DRUG_COUNT {
                    for syndrome_mask in 0..UTI_TELEMETRY_SYNDROME_COUNT {
                        let event_cell = (((trigger * UTI_TELEMETRY_MODE_COUNT + mode)
                            * UTI_TELEMETRY_SEPSIS_COUNT
                            + sepsis)
                            * UTI_TELEMETRY_SYNDROME_COUNT)
                            + syndrome_mask;
                        let cell = event_cell * UTI_TELEMETRY_DRUG_COUNT + drug;
                        let load = |values: &[AtomicU64; UTI_TELEMETRY_CELL_COUNT]| {
                            values[cell].load(Ordering::Relaxed)
                        };
                        let opportunities = load(&UTI_ELIGIBILITY_TELEMETRY.opportunities);
                        if !first {
                            output.push(',');
                        }
                        first = false;
                        output.push_str(&format!(
                            "{{\"trigger\":\"{}\",\"mode\":\"{}\",\"sepsis\":{},\"drug\":\"{}\",\"syndrome_mask\":{},\"opportunities\":{},\"old_candidate_admitted\":{},\"new_candidate_admitted\":{},\"blocked_candidates\":{},\"selections\":{},\"other_drug_selections\":{},\"successful_starts\":{},\"successful_refreshes\":{},\"replacement_actions\":{},\"no_candidate_outcomes\":{},\"at_capacity\":{}}}",
                            triggers[trigger],
                            modes[mode],
                            sepsis != 0,
                            drugs[drug],
                            syndrome_mask,
                            opportunities,
                            load(&UTI_ELIGIBILITY_TELEMETRY.old_candidate_admitted),
                            load(&UTI_ELIGIBILITY_TELEMETRY.new_candidate_admitted),
                            load(&UTI_ELIGIBILITY_TELEMETRY.blocked_candidates),
                            load(&UTI_ELIGIBILITY_TELEMETRY.selections),
                            load(&UTI_ELIGIBILITY_TELEMETRY.other_drug_selections),
                            load(&UTI_ELIGIBILITY_TELEMETRY.successful_starts),
                            load(&UTI_ELIGIBILITY_TELEMETRY.successful_refreshes),
                            load(&UTI_ELIGIBILITY_TELEMETRY.replacement_actions),
                            load(&UTI_ELIGIBILITY_TELEMETRY.no_candidate_outcomes),
                            load(&UTI_ELIGIBILITY_TELEMETRY.at_capacity),
                        ));
                    }
                }
            }
        }
    }
    output.push_str("],\"selection_event_cells\":[");
    first = true;
    for trigger in 0..UTI_TELEMETRY_TRIGGER_COUNT {
        for mode in 0..UTI_TELEMETRY_MODE_COUNT {
            for sepsis in 0..UTI_TELEMETRY_SEPSIS_COUNT {
                for syndrome_mask in 0..UTI_TELEMETRY_SYNDROME_COUNT {
                    let cell = (((trigger * UTI_TELEMETRY_MODE_COUNT + mode)
                        * UTI_TELEMETRY_SEPSIS_COUNT
                        + sepsis)
                        * UTI_TELEMETRY_SYNDROME_COUNT)
                        + syndrome_mask;
                    if !first {
                        output.push(',');
                    }
                    first = false;
                    output.push_str(&format!(
                        "{{\"trigger\":\"{}\",\"mode\":\"{}\",\"sepsis\":{},\"syndrome_mask\":{},\"opportunities\":{},\"no_candidate_outcomes\":{}}}",
                        triggers[trigger],
                        modes[mode],
                        sepsis != 0,
                        syndrome_mask,
                        UTI_ELIGIBILITY_TELEMETRY.selection_event_opportunities[cell]
                            .load(Ordering::Relaxed),
                        UTI_ELIGIBILITY_TELEMETRY.selection_event_no_candidate[cell]
                            .load(Ordering::Relaxed),
                    ));
                }
            }
        }
    }
    output.push_str("],\"selected_drug_cells\":[");
    first = true;
    for event_cell in 0..UTI_TELEMETRY_EVENT_CELL_COUNT {
        let syndrome_mask = event_cell % UTI_TELEMETRY_SYNDROME_COUNT;
        let mut remainder = event_cell / UTI_TELEMETRY_SYNDROME_COUNT;
        let sepsis = remainder % UTI_TELEMETRY_SEPSIS_COUNT;
        remainder /= UTI_TELEMETRY_SEPSIS_COUNT;
        let mode = remainder % UTI_TELEMETRY_MODE_COUNT;
        let trigger = remainder / UTI_TELEMETRY_MODE_COUNT;
        for drug in 0..DRUG_SHORT_NAMES.len() {
            let cell = event_cell * DRUG_SHORT_NAMES.len() + drug;
            let selections =
                UTI_ELIGIBILITY_TELEMETRY.selected_drug_selections[cell].load(Ordering::Relaxed);
            if selections == 0 {
                continue;
            }
            if !first {
                output.push(',');
            }
            first = false;
            output.push_str(&format!(
                "{{\"trigger\":\"{}\",\"mode\":\"{}\",\"sepsis\":{},\"syndrome_mask\":{},\"drug_index\":{},\"drug\":\"{}\",\"selections\":{},\"successful_starts\":{},\"successful_refreshes\":{},\"replacement_actions\":{},\"at_capacity\":{}}}",
                triggers[trigger],
                modes[mode],
                sepsis != 0,
                syndrome_mask,
                drug,
                DRUG_SHORT_NAMES[drug],
                selections,
                UTI_ELIGIBILITY_TELEMETRY.selected_drug_starts[cell].load(Ordering::Relaxed),
                UTI_ELIGIBILITY_TELEMETRY.selected_drug_refreshes[cell]
                    .load(Ordering::Relaxed),
                UTI_ELIGIBILITY_TELEMETRY.selected_drug_replacements[cell]
                    .load(Ordering::Relaxed),
                UTI_ELIGIBILITY_TELEMETRY.selected_drug_at_capacity[cell]
                    .load(Ordering::Relaxed),
            ));
        }
    }
    output.push_str("]}");
    output
}

/// Transient unique active-symptomatic syndromes in official bacteria order.
///
/// The low forty bits hold up to ten four-bit production syndrome IDs,
/// zero-terminated. Bits 40..=49 hold a presence mask whose bit zero denotes
/// syndrome 1. The remaining bits are reserved zero. This value is rebuilt
/// from authoritative infection records only when treatment needs it; there
/// is no resident per-person syndrome cache to overflow or invalidate.
#[repr(transparent)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct ActiveSyndromeSet(u64);

impl ActiveSyndromeSet {
    #[inline(always)]
    pub(crate) fn mask(self) -> u16 {
        ((self.0 >> ACTIVE_SYNDROME_MASK_SHIFT) as u16) & ACTIVE_SYNDROME_MASK
    }

    #[inline(always)]
    pub(crate) fn contains(self, syndrome: usize) -> bool {
        (1..SYNDROME_COUNT).contains(&syndrome) && self.mask() & (1u16 << (syndrome - 1)) != 0
    }

    #[inline(always)]
    pub(crate) fn is_only(self, syndrome: usize) -> bool {
        (1..SYNDROME_COUNT).contains(&syndrome) && self.mask() == 1u16 << (syndrome - 1)
    }

    #[inline(always)]
    pub(crate) fn is_empty(self) -> bool {
        self.mask() == 0
    }

    #[inline(always)]
    pub(crate) fn len(self) -> usize {
        self.mask().count_ones() as usize
    }

    #[inline]
    pub(crate) fn ordered(self) -> impl Iterator<Item = usize> {
        (0..ACTIVE_SYNDROME_COUNT)
            .map(move |position| ((self.0 >> (position * 4)) & 0xF) as usize)
            .take_while(|&syndrome| syndrome != 0)
    }

    #[cfg(test)]
    fn numeric(mask: u16) -> Self {
        assert_eq!(mask & !ACTIVE_SYNDROME_MASK, 0);
        let mut accumulator = ActiveSyndromeAccumulator::default();
        for syndrome_index in 0..ACTIVE_SYNDROME_COUNT {
            if mask & (1u16 << syndrome_index) != 0 {
                accumulator.observe(
                    syndrome_index,
                    INFECTION_EPS + 1.0,
                    true,
                    syndrome_index + 1,
                );
            }
        }
        accumulator.finish()
    }

    #[cfg(test)]
    #[inline(always)]
    pub(crate) fn raw_word(self) -> u64 {
        self.0
    }
}

/// Stack-only collector for the authoritative treatment syndrome projection.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ActiveSyndromeAccumulator {
    first_bacteria_by_syndrome: [u8; ACTIVE_SYNDROME_COUNT],
    mask: u16,
}

impl Default for ActiveSyndromeAccumulator {
    fn default() -> Self {
        Self {
            first_bacteria_by_syndrome: [u8::MAX; ACTIVE_SYNDROME_COUNT],
            mask: 0,
        }
    }
}

impl ActiveSyndromeAccumulator {
    /// Observe one physical infection record. Only a strictly above-EPS,
    /// symptomatic record with a production syndrome ID 1..=10 is visible.
    /// Syndrome zero is the official background sentinel and is ignored.
    #[inline(always)]
    pub(crate) fn observe(
        &mut self,
        bacteria: usize,
        level: f64,
        symptomatic: bool,
        syndrome: usize,
    ) {
        if !(level > INFECTION_EPS) || !symptomatic || !(1..SYNDROME_COUNT).contains(&syndrome) {
            return;
        }
        assert!(
            bacteria < BACTERIA_COUNT,
            "infection bacteria index {bacteria} exceeds the model domain"
        );
        let syndrome_index = syndrome - 1;
        self.mask |= 1u16 << syndrome_index;
        self.first_bacteria_by_syndrome[syndrome_index] = self.first_bacteria_by_syndrome
            [syndrome_index]
            .min(bacteria.try_into().expect("bacteria index fits in u8"));
    }

    #[inline]
    pub(crate) fn finish(mut self) -> ActiveSyndromeSet {
        let mut word = u64::from(self.mask) << ACTIVE_SYNDROME_MASK_SHIFT;
        let mut emitted = 0usize;
        while emitted < self.mask.count_ones() as usize {
            let (syndrome_index, _) = self
                .first_bacteria_by_syndrome
                .iter()
                .copied()
                .enumerate()
                .filter(|(_, bacteria)| *bacteria != u8::MAX)
                .min_by_key(|&(syndrome_index, bacteria)| (bacteria, syndrome_index))
                .expect("present syndrome requires a first bacteria");
            word |= ((syndrome_index + 1) as u64) << (emitted * 4);
            self.first_bacteria_by_syndrome[syndrome_index] = u8::MAX;
            emitted += 1;
        }
        let set = ActiveSyndromeSet(word);
        assert_eq!(set.len(), emitted);
        assert_eq!(set.ordered().count(), emitted);
        set
    }
}

pub(crate) const MAX_CURRENT_DRUGS: u32 = 3;
const NO_RECORD: u32 = u32::MAX;
const NO_POSITION: u32 = u32::MAX;
const NO_DAY: u32 = u32::MAX;
const NO_STRATUM: u32 = u32::MAX;
const TREATMENT_AVAILABILITY_REGION_COUNT: usize = RegionParameters::REGION_COUNT;
const ACTIVITY_SNAPSHOT_LOCATOR_START_MASK: u32 = 0x00FF_FFFF;
const ACTIVITY_SNAPSHOT_LOCATOR_LENGTH_SHIFT: u32 = 24;
const ACTIVITY_SNAPSHOT_LOCATOR_FALLBACK: u32 = u32::MAX;

const FLAG_SYMPTOMATIC: u32 = 1 << 0;
const FLAG_IDENTIFIED: u32 = 1 << 1;
const FLAG_SEPSIS: u32 = 1 << 2;
const FLAG_HOSPITALIZED: u32 = 1 << 3;
const FLAG_IMMUNODEFICIENT: u32 = 1 << 4;
const FLAG_NONSEVERE_COMMUNITY: u32 = 1 << 5;
const CONTEXT_FLAG_SPACE: usize = 1 << 6;
// Reserved for unlisted or deliberately negligible syndrome choices.
const EMPIRIC_FALLBACK_SCORE: f64 = 0.01;
const CONTEXT_KEY_SPACE: usize = RegionParameters::REGION_COUNT
    * TREATMENT_AVAILABILITY_REGION_COUNT
    * (SYNDROME_COUNT + 1)
    * (MAX_CURRENT_DRUGS as usize + 1)
    * CONTEXT_FLAG_SPACE;
const GUIDELINE_ERA_COUNT: usize = 6;

const AGE_RESTRICTION_NONE: u8 = 0;
const AGE_RESTRICTION_TETRACYCLINE_UNDER_8: u8 = 1;
const AGE_RESTRICTION_PROPHYLAXIS_FQ_UNDER_18: u8 = 2;
const SYNDROME_RESTRICTION_NONE: u8 = 0;
const SYNDROME_RESTRICTION_UTI_LOCAL: u8 = 1;
const SYNDROME_RESTRICTION_GI_LOCAL: u8 = 2;
const SYNDROME_RESTRICTION_TOPICAL_ONLY: u8 = 3;
const SYNDROME_RESTRICTION_FUSIDIC_ACID: u8 = 4;

const REGION_ORDER: [Region; RegionParameters::REGION_COUNT] = [
    Region::NorthAmerica,
    Region::SouthAmerica,
    Region::Africa,
    Region::Asia,
    Region::Europe,
    Region::Oceania,
    Region::Home,
];

#[derive(Debug, Clone, Copy)]
enum DrugAvailabilityTimeline {
    Standard,
    Colistin,
    EarlyRamp { introduction_year: f64 },
}

#[inline]
pub(crate) fn treatment_availability_region(region_current: u8, region_living: u8) -> u8 {
    if (region_current as usize) < TREATMENT_AVAILABILITY_REGION_COUNT - 1 {
        region_current
    } else if (region_living as usize) < TREATMENT_AVAILABILITY_REGION_COUNT {
        region_living
    } else {
        Region::NorthAmerica as u8
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct TreatmentInitiationContext {
    pub region_living: u8,
    pub availability_region: u8,
    pub symptomatic_infection_present: bool,
    pub nonsevere_community: bool,
    pub has_identified_symptomatic_infection: bool,
    pub has_sepsis: bool,
    pub hospitalized: bool,
    pub immunodeficient: bool,
    pub current_drug_count: u8,
    /// Zero means no multiplier above one. Class 1 is the unreachable legacy
    /// syndrome-zero row; classes 2..=11 encode production syndromes 1..=10.
    pub dominant_syndrome_class: u8,
}

impl TreatmentInitiationContext {
    #[inline]
    fn key(self) -> u32 {
        let region_living = self
            .region_living
            .min((RegionParameters::REGION_COUNT - 1) as u8) as u32;
        let availability_region =
            self.availability_region
                .min((TREATMENT_AVAILABILITY_REGION_COUNT - 1) as u8) as u32;
        let syndrome = self.dominant_syndrome_class.min(SYNDROME_COUNT as u8) as u32;
        let current = self.current_drug_count.min(MAX_CURRENT_DRUGS as u8) as u32;
        let flags = u32::from(self.symptomatic_infection_present) * FLAG_SYMPTOMATIC
            | u32::from(self.has_identified_symptomatic_infection) * FLAG_IDENTIFIED
            | u32::from(self.has_sepsis) * FLAG_SEPSIS
            | u32::from(self.hospitalized) * FLAG_HOSPITALIZED
            | u32::from(self.immunodeficient) * FLAG_IMMUNODEFICIENT
            | u32::from(self.nonsevere_community) * FLAG_NONSEVERE_COMMUNITY;
        let key = ((((flags * (MAX_CURRENT_DRUGS + 1) + current) * (SYNDROME_COUNT as u32 + 1)
            + syndrome)
            * RegionParameters::REGION_COUNT as u32
            + region_living)
            * TREATMENT_AVAILABILITY_REGION_COUNT as u32)
            + availability_region;
        debug_assert!((key as usize) < CONTEXT_KEY_SPACE);
        key
    }

    #[inline]
    fn from_key(mut key: u32) -> Self {
        let availability_region = key % TREATMENT_AVAILABILITY_REGION_COUNT as u32;
        key /= TREATMENT_AVAILABILITY_REGION_COUNT as u32;
        let region_living = key % RegionParameters::REGION_COUNT as u32;
        key /= RegionParameters::REGION_COUNT as u32;
        let dominant_syndrome_class = key % (SYNDROME_COUNT as u32 + 1);
        key /= SYNDROME_COUNT as u32 + 1;
        let current_drug_count = key % (MAX_CURRENT_DRUGS + 1);
        let flags = key / (MAX_CURRENT_DRUGS + 1);
        Self {
            region_living: region_living as u8,
            availability_region: availability_region as u8,
            dominant_syndrome_class: dominant_syndrome_class as u8,
            current_drug_count: current_drug_count as u8,
            symptomatic_infection_present: flags & FLAG_SYMPTOMATIC != 0,
            nonsevere_community: flags & FLAG_NONSEVERE_COMMUNITY != 0,
            has_identified_symptomatic_infection: flags & FLAG_IDENTIFIED != 0,
            has_sepsis: flags & FLAG_SEPSIS != 0,
            hospitalized: flags & FLAG_HOSPITALIZED != 0,
            immunodeficient: flags & FLAG_IMMUNODEFICIENT != 0,
        }
    }
}

pub(crate) struct TreatmentProgram {
    pub(crate) external: external::ExternalProgram,
    drug_initial_level: Vec<f64>,
    drug_decay_factor_per_day: Vec<f64>,
    drug_introduction_day: Vec<u32>,
    drug_regional_availability: Vec<[f64; TREATMENT_AVAILABILITY_REGION_COUNT]>,
    drug_availability_timeline: Vec<DrugAvailabilityTimeline>,
    empiric_cessation_probability: f64,
    random_cessation_probability_if_no_active_infection: f64,
    bacteria_cessation_probability: Vec<f64>,
    bacteria_treatment_recognition_day: Vec<i32>,
    cessation_multiplier_by_region: [f64; RegionParameters::REGION_COUNT],
    antibiotic_initiation_base_log_odds: f64,
    antibiotic_initiation_log_odds_symptomatic: f64,
    antibiotic_initiation_log_odds_sepsis: f64,
    antibiotic_initiation_log_odds_hospitalized: f64,
    antibiotic_initiation_log_odds_test_identified: f64,
    antibiotic_initiation_log_odds_already_on_drug: f64,
    antibiotic_initiation_log_odds_immunodeficiency: f64,
    antibiotic_initiation_log_odds_no_indication: f64,
    antibiotic_initiation_log_odds_by_region: [f64; RegionParameters::REGION_COUNT],
    syndrome_initiation_multiplier: [f64; SYNDROME_COUNT],
    nonsevere_community_odds: f64,
    nonsevere_parenteral_score: f64,
    severe_uti_local_score: [f64; 2],
    pub(crate) recovered_ast_stop_probability: f64,
    drug_initiation_rate_multiplier: f64,
    drug_selection_temperature: f64,
    minimal_potency_threshold: f64,
    effective_targeted_potency_threshold: f64,
    double_dose_probability: f64,
    opat_admission_probability: f64,
    syndrome_empiric_score: Vec<f64>,
    syndrome_empiric_score_era_offsets: Vec<u32>,
    syndrome_empiric_score_era_cutoff_years: Vec<f64>,
    syndrome_empiric_score_era_values: Vec<f64>,
    pair_initiation_multiplier: Vec<f64>,
    pair_initiation_multiplier_era_offsets: Vec<u32>,
    pair_initiation_multiplier_era_cutoff_years: Vec<f64>,
    pair_initiation_multiplier_era_values: Vec<f64>,
    pair_clinical_preference: Vec<f64>,
    targeted_guideline_multiplier: Vec<f64>,
    targeted_first_second_line: Vec<u8>,
    drug_double_dose_multiplier: Vec<f64>,
    drug_toxicity_hazard_per_unit: Vec<f64>,
    drug_toxicity_decay_factor_per_day: Vec<f64>,
    uniform_toxicity_decay_factor_per_day: Option<f64>,
    drug_microbiome_disruption_log_odds: Vec<f64>,
    drug_flags: Vec<u32>,
    #[cfg(test)]
    drug_age_restriction: Vec<u8>,
    #[cfg(test)]
    drug_syndrome_restriction: Vec<u8>,
    prescribable_drug_mask: u64,
    penicillin_allergy_mask: u64,
    reserve_drug_mask: u64,
    prophylaxis_drug_mask: u64,
    drug_age_restriction_masks: [u64; 3],
    drug_syndrome_restriction_masks: [u64; 5],
    drug_spectrum_breadth: Vec<f64>,
    drug_prophylaxis_score: Vec<f64>,
    bacteria_flags: Vec<u16>,
    bacteria_treatment_failure_no_second_line_probability: Vec<f64>,
    reserve_drug_score_penalty: f64,
    toxicity_age_multiplier: [f64; 4],
    toxicity_immunosuppressed_multiplier: f64,
    toxicity_hospital_multiplier: f64,
    toxicity_discontinuation_threshold: f64,
    toxicity_discontinuation_avoidance_days: i32,
    microbiome_disruption_decay_factor_per_day: f64,
    regional_resistance_thresholds: [f64; 3],
    regional_resistance_penalties: [f64; 3],
    targeted_narrow_spectrum_bonus: f64,
    targeted_broad_spectrum_penalty: f64,
    targeted_ineffective_penalty: f64,
    empiric_broad_spectrum_bonus: f64,
    empiric_ineffective_penalty: f64,
    drug_failure_memory_days: i32,
    treatment_failure_enabled: bool,
    treatment_failure_assessment_day: i32,
    treatment_failure_threshold: f64,
    restart_window_enabled: bool,
    restart_window_days: i32,
    restart_bacteria_level_threshold: f64,
    restart_window_probability: f64,
    drug_evaluation_days: i32,
    tb_bacteria: Option<u8>,
    helicobacter_pylori_bacteria: Option<u8>,
    slow_clearance_probability: f64,
    slow_clearance_multiplier: f64,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct TreatmentSelectionContext {
    pub age_days: u32,
    pub symptomatic_infection_present: bool,
    pub nonsevere_community: bool,
    pub severe_uti: bool,
    pub has_sepsis: bool,
    pub hospitalized: bool,
    pub immunodeficient: bool,
    pub perceived_penicillin_allergy: bool,
    pub active_syndromes: ActiveSyndromeSet,
    pub identified_bacteria_mask: u64,
    pub identified_ast_results_ready: bool,
    pub regional_surveillance_bacteria_mask: u64,
    pub detected_resistance_drug_mask: u64,
    pub recent_failure_bacteria_mask: u64,
    pub any_recent_treatment_failure: bool,
    pub toxicity_avoid_drug_mask: u64,
    /// BL-08a-(b): the trigger this selection runs under.
    pub selection_trigger: TreatmentSelectionTrigger,
    /// BL-08a-(b): extra candidate exclusions applied only under the
    /// `TreatmentFailure` trigger (the failing current-regimen mask OR the
    /// `drug_failure_memory_days` recently-used mask). Zero on every other
    /// trigger; the routine surface is bit-identical to before.
    pub trigger_exclusion_mask: u64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct TreatmentChoice {
    pub drug: u8,
    pub score: f64,
}

/// BL-08a-(b): the trigger under which a `choose_drug` selection runs.
/// `Routine` is the ordinary daily initiation path; `TreatmentFailure` is
/// the forced switch at a declared treatment failure; `Restart` is the
/// forced restart-fallback selection, which may carry the previously
/// stopped preferred drug. The trigger only keys candidate exclusions and
/// the restart preferred-drug rule: the information staging, the full gate
/// set and the scoring surface are the ordinary one on every path.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum TreatmentSelectionTrigger {
    Routine,
    TreatmentFailure,
    Restart { preferred_drug: Option<u8> },
}

#[inline]
fn recognition_day_from_year(year: f64) -> i32 {
    assert!(
        year.is_finite(),
        "bacterial treatment recognition year must be finite"
    );
    (((year - 1930.0) * 365.0).ceil()).clamp(0.0, i32::MAX as f64) as i32
}

impl TreatmentProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.f64_slice("drug.initial_level[drug]", &self.drug_initial_level);
        identity.f64_slice(
            "drug.decay_factor_per_day[drug]",
            &self.drug_decay_factor_per_day,
        );
        identity.u32_slice("drug.introduction_day[drug]", &self.drug_introduction_day);
        let regional_availability = self
            .drug_regional_availability
            .iter()
            .flat_map(|row| row.iter().copied())
            .collect::<Vec<_>>();
        identity.f64_slice(
            "drug.regional_availability[drug,treatment_region]",
            &regional_availability,
        );
        let timeline_kind = self
            .drug_availability_timeline
            .iter()
            .map(|timeline| match timeline {
                DrugAvailabilityTimeline::Standard => "standard",
                DrugAvailabilityTimeline::Colistin => "colistin",
                DrugAvailabilityTimeline::EarlyRamp { .. } => "early_ramp",
            })
            .collect::<Vec<_>>();
        let timeline_introduction_year = self
            .drug_availability_timeline
            .iter()
            .map(|timeline| match timeline {
                DrugAvailabilityTimeline::EarlyRamp { introduction_year } => {
                    Some(*introduction_year)
                }
                DrugAvailabilityTimeline::Standard | DrugAvailabilityTimeline::Colistin => None,
            })
            .collect::<Vec<_>>();
        identity.strings("drug.availability_timeline_kind[drug]", &timeline_kind);
        identity.optional_f64_slice(
            "drug.availability_timeline_introduction_year[drug]",
            &timeline_introduction_year,
        );
        identity.f64(
            "cessation.empiric_probability",
            self.empiric_cessation_probability,
        );
        identity.f64(
            "cessation.random_probability_without_active_infection",
            self.random_cessation_probability_if_no_active_infection,
        );
        identity.f64_slice(
            "cessation.probability[bacteria]",
            &self.bacteria_cessation_probability,
        );
        identity.i32_slice(
            "treatment.recognition_day[bacteria]",
            &self.bacteria_treatment_recognition_day,
        );
        identity.f64_slice(
            "cessation.region_multiplier[region]",
            &self.cessation_multiplier_by_region,
        );
        identity.f64(
            "initiation.base_log_odds",
            self.antibiotic_initiation_base_log_odds,
        );
        identity.f64(
            "initiation.symptomatic_log_odds",
            self.antibiotic_initiation_log_odds_symptomatic,
        );
        identity.f64(
            "initiation.sepsis_log_odds",
            self.antibiotic_initiation_log_odds_sepsis,
        );
        identity.f64(
            "initiation.hospitalized_log_odds",
            self.antibiotic_initiation_log_odds_hospitalized,
        );
        identity.f64(
            "initiation.test_identified_log_odds",
            self.antibiotic_initiation_log_odds_test_identified,
        );
        identity.f64(
            "initiation.already_on_drug_log_odds",
            self.antibiotic_initiation_log_odds_already_on_drug,
        );
        identity.f64(
            "initiation.immunodeficient_log_odds",
            self.antibiotic_initiation_log_odds_immunodeficiency,
        );
        identity.f64(
            "initiation.no_indication_log_odds",
            self.antibiotic_initiation_log_odds_no_indication,
        );
        identity.f64_slice(
            "initiation.region_log_odds[region]",
            &self.antibiotic_initiation_log_odds_by_region,
        );
        identity.f64_slice(
            "initiation.syndrome_multiplier[syndrome]",
            &self.syndrome_initiation_multiplier,
        );
        identity.f64(
            "initiation.rate_multiplier",
            self.drug_initiation_rate_multiplier,
        );
        identity.u32("selection.sepsis_route_failure_rules", 1);
        identity.f64(
            "initiation.nonsevere_community_odds",
            self.nonsevere_community_odds,
        );
        identity.f64(
            "selection.nonsevere_parenteral_score",
            self.nonsevere_parenteral_score,
        );
        identity.f64_slice(
            "selection.severe_uti_local_score",
            &self.severe_uti_local_score,
        );
        identity.f64(
            "cessation.recovered_ast_stop_probability",
            self.recovered_ast_stop_probability,
        );
        identity.f64("selection.empiric_fallback_score", EMPIRIC_FALLBACK_SCORE);
        identity.f64("selection.temperature", self.drug_selection_temperature);
        identity.f64(
            "selection.minimum_potency_threshold",
            self.minimal_potency_threshold,
        );
        identity.f64(
            "selection.targeted_potency_threshold",
            self.effective_targeted_potency_threshold,
        );
        identity.f64(
            "selection.double_dose_probability",
            self.double_dose_probability,
        );
        identity.f64(
            "selection.opat_admission_probability",
            self.opat_admission_probability,
        );
        identity.f64_slice(
            "selection.syndrome_empiric_score[syndrome,drug]",
            &self.syndrome_empiric_score,
        );
        identity.u32_slice(
            "selection.syndrome_empiric_score_era.offsets[syndrome,drug]",
            &self.syndrome_empiric_score_era_offsets,
        );
        identity.f64_slice(
            "selection.syndrome_empiric_score_era.cutoff_year[entry]",
            &self.syndrome_empiric_score_era_cutoff_years,
        );
        identity.f64_slice(
            "selection.syndrome_empiric_score_era.value[entry]",
            &self.syndrome_empiric_score_era_values,
        );
        identity.f64_slice(
            "selection.pair_initiation_multiplier[bacteria,drug]",
            &self.pair_initiation_multiplier,
        );
        identity.u32_slice(
            "selection.pair_initiation_multiplier_era.offsets[bacteria,drug]",
            &self.pair_initiation_multiplier_era_offsets,
        );
        identity.f64_slice(
            "selection.pair_initiation_multiplier_era.cutoff_year[entry]",
            &self.pair_initiation_multiplier_era_cutoff_years,
        );
        identity.f64_slice(
            "selection.pair_initiation_multiplier_era.value[entry]",
            &self.pair_initiation_multiplier_era_values,
        );
        identity.f64_slice(
            "selection.pair_clinical_preference[bacteria,drug]",
            &self.pair_clinical_preference,
        );
        identity.f64_slice(
            "selection.targeted_guideline_multiplier[syndrome,bacteria,drug]",
            &self.targeted_guideline_multiplier,
        );
        identity.u8_slice(
            "selection.targeted_line[syndrome,bacteria,drug]",
            &self.targeted_first_second_line,
        );
        identity.f64_slice(
            "drug.double_dose_multiplier[drug]",
            &self.drug_double_dose_multiplier,
        );
        identity.f64_slice(
            "toxicity.hazard_per_unit[drug]",
            &self.drug_toxicity_hazard_per_unit,
        );
        identity.f64_slice(
            "toxicity.decay_factor_per_day[drug]",
            &self.drug_toxicity_decay_factor_per_day,
        );
        identity.optional_f64(
            "toxicity.uniform_decay_factor_per_day",
            self.uniform_toxicity_decay_factor_per_day,
        );
        identity.f64_slice(
            "microbiome.disruption_log_odds[drug]",
            &self.drug_microbiome_disruption_log_odds,
        );
        identity.u32_slice("drug.flags[drug]", &self.drug_flags);
        identity.u64("drug.mask_prescribable", self.prescribable_drug_mask);
        identity.u64("drug.mask_penicillin", self.penicillin_allergy_mask);
        identity.u64("drug.mask_reserve", self.reserve_drug_mask);
        identity.u64("drug.mask_prophylaxis", self.prophylaxis_drug_mask);
        identity.u64_slice(
            "drug.age_restriction_mask[age_class]",
            &self.drug_age_restriction_masks,
        );
        identity.u64_slice(
            "drug.syndrome_restriction_mask[restriction_class]",
            &self.drug_syndrome_restriction_masks,
        );
        identity.f64_slice("drug.spectrum_breadth[drug]", &self.drug_spectrum_breadth);
        identity.f64_slice("drug.prophylaxis_score[drug]", &self.drug_prophylaxis_score);
        identity.u16_slice("bacteria.flags[bacteria]", &self.bacteria_flags);
        identity.f64_slice(
            "failure.no_second_line_probability[bacteria]",
            &self.bacteria_treatment_failure_no_second_line_probability,
        );
        identity.f64(
            "selection.reserve_drug_score_penalty",
            self.reserve_drug_score_penalty,
        );
        identity.f64_slice(
            "toxicity.age_multiplier[age_bucket]",
            &self.toxicity_age_multiplier,
        );
        identity.f64(
            "toxicity.immunodeficient_multiplier",
            self.toxicity_immunosuppressed_multiplier,
        );
        identity.f64(
            "toxicity.hospital_multiplier",
            self.toxicity_hospital_multiplier,
        );
        identity.f64(
            "toxicity.discontinuation_threshold",
            self.toxicity_discontinuation_threshold,
        );
        identity.i32(
            "toxicity.discontinuation_avoidance_days",
            self.toxicity_discontinuation_avoidance_days,
        );
        identity.f64(
            "microbiome.disruption_decay_factor_per_day",
            self.microbiome_disruption_decay_factor_per_day,
        );
        identity.u32("selection.empiric_weighting_and_reserve_rule", 1);
        identity.u64("selection.empiric_update_days", empiric::PERIOD);
        identity.u64(
            "selection.empiric_min_presentations",
            empiric::MIN_PRESENTATIONS,
        );
        identity.f64_slice(
            "selection.regional_resistance_threshold[band]",
            &self.regional_resistance_thresholds,
        );
        identity.f64_slice(
            "selection.regional_resistance_penalty[band]",
            &self.regional_resistance_penalties,
        );
        identity.f64(
            "selection.targeted_narrow_spectrum_bonus",
            self.targeted_narrow_spectrum_bonus,
        );
        identity.f64(
            "selection.targeted_broad_spectrum_penalty",
            self.targeted_broad_spectrum_penalty,
        );
        identity.f64(
            "selection.targeted_ineffective_penalty",
            self.targeted_ineffective_penalty,
        );
        identity.f64(
            "selection.empiric_broad_spectrum_bonus",
            self.empiric_broad_spectrum_bonus,
        );
        identity.f64(
            "selection.empiric_ineffective_penalty",
            self.empiric_ineffective_penalty,
        );
        identity.i32("failure.memory_days", self.drug_failure_memory_days);
        identity.bool("failure.enabled", self.treatment_failure_enabled);
        identity.i32(
            "failure.assessment_day",
            self.treatment_failure_assessment_day,
        );
        identity.f64("failure.threshold", self.treatment_failure_threshold);
        identity.bool("restart.enabled", self.restart_window_enabled);
        identity.i32("restart.window_days", self.restart_window_days);
        identity.f64(
            "restart.bacteria_level_threshold",
            self.restart_bacteria_level_threshold,
        );
        identity.f64("restart.probability", self.restart_window_probability);
        identity.i32("evaluation.days", self.drug_evaluation_days);
        identity.optional_u8("special.tb_bacteria_index", self.tb_bacteria);
        identity.optional_u8(
            "special.helicobacter_pylori_bacteria_index",
            self.helicobacter_pylori_bacteria,
        );
        identity.f64(
            "clearance.slow_probability",
            self.slow_clearance_probability,
        );
        identity.f64("clearance.slow_multiplier", self.slow_clearance_multiplier);
        self.external.identity(&mut identity);
        identity.finish("treatment")
    }

    #[cfg(test)]
    pub(crate) fn from_default_store() -> Self {
        Self::from_store(parameter_store())
    }

    pub(crate) fn from_store(store: &ParameterStore) -> Self {
        assert!(DRUG_SHORT_NAMES.len() <= 64);
        assert!(BACTERIA_LIST.len() <= 64);
        let parameter_cache = ParameterKeyCache::from_store(store);
        let pair_count = BACTERIA_LIST.len() * DRUG_SHORT_NAMES.len();
        let drug_initial_level = (0..DRUG_SHORT_NAMES.len())
            .map(|drug| store.drug.initial_level(drug))
            .collect();
        let drug_decay_factor_per_day = (0..DRUG_SHORT_NAMES.len())
            .map(|drug| current_v1_fast_decay_factor(store.drug.half_life_days(drug)))
            .collect();
        let drug_toxicity_hazard_per_unit = (0..DRUG_SHORT_NAMES.len())
            .map(|drug| store.drug.toxicity_death_hazard_per_unit_level(drug))
            .collect();
        let drug_toxicity_decay_factor_per_day: Vec<f64> = (0..DRUG_SHORT_NAMES.len())
            .map(|drug| {
                current_v1_fast_decay_factor(store.drug.toxicity_reservoir_half_life_days(drug))
            })
            .collect();
        let uniform_toxicity_decay_factor_per_day = drug_toxicity_decay_factor_per_day
            .first()
            .copied()
            .filter(|first| {
                drug_toxicity_decay_factor_per_day
                    .iter()
                    .all(|factor| factor.to_bits() == first.to_bits())
            });
        let drug_microbiome_disruption_log_odds = (0..DRUG_SHORT_NAMES.len())
            .map(|drug| {
                store.drug.microbiome_disruption_log_odds(drug)
                    * super::cdi::disruption_weight(DRUG_SHORT_NAMES[drug])
            })
            .collect();
        let drug_introduction_day = DRUG_SHORT_NAMES
            .iter()
            .map(|drug| {
                store
                    .required_drug_introduction_day(drug)
                    .min(u32::MAX as usize) as u32
            })
            .collect();
        let drug_regional_availability = DRUG_SHORT_NAMES
            .iter()
            .map(|&drug| {
                std::array::from_fn(|region| {
                    store.drug_availability(
                        drug,
                        REGION_ORDER[region].as_str(),
                        Some(REGION_ORDER[region].as_str()),
                    )
                })
            })
            .collect();
        let drug_availability_timeline = DRUG_SHORT_NAMES
            .iter()
            .map(|&drug| match drug {
                "colistin" => DrugAvailabilityTimeline::Colistin,
                "sulfanilamide" => DrugAvailabilityTimeline::EarlyRamp {
                    introduction_year: 1937.0,
                },
                "penicillin_g" => DrugAvailabilityTimeline::EarlyRamp {
                    introduction_year: 1942.0,
                },
                _ => DrugAvailabilityTimeline::Standard,
            })
            .collect();
        let bacteria_cessation_probability = (0..BACTERIA_LIST.len())
            .map(|bacteria| store.bacteria.drug_cessation_probability[bacteria])
            .collect();
        let bacteria_treatment_failure_no_second_line_probability = (0..BACTERIA_LIST.len())
            .map(|bacteria| store.bacteria.treatment_failure_no_second_line_probability[bacteria])
            .collect();
        let bacteria_treatment_recognition_day = (0..BACTERIA_LIST.len())
            .map(|bacteria| {
                store
                    .bacteria
                    .treatment_recognition_year(bacteria)
                    .map(recognition_day_from_year)
                    .unwrap_or(-1)
            })
            .collect();
        let syndrome_drug_count = SYNDROME_COUNT * DRUG_SHORT_NAMES.len();
        let mut syndrome_empiric_score = Vec::with_capacity(syndrome_drug_count);
        let mut syndrome_empiric_score_era_offsets = Vec::with_capacity(syndrome_drug_count + 1);
        let mut syndrome_empiric_score_era_cutoff_years = Vec::new();
        let mut syndrome_empiric_score_era_values = Vec::new();
        for syndrome in 0..SYNDROME_COUNT {
            for drug in 0..DRUG_SHORT_NAMES.len() {
                syndrome_empiric_score_era_offsets.push(
                    syndrome_empiric_score_era_values
                        .len()
                        .try_into()
                        .expect("syndrome empiric era schedule exceeds u32"),
                );
                syndrome_empiric_score.push(store.syndrome.empiric_drug_score(syndrome, drug));
                for &(cutoff_year, value) in store
                    .syndrome
                    .empiric_drug_score_era_overrides(syndrome, drug)
                {
                    syndrome_empiric_score_era_cutoff_years.push(cutoff_year);
                    syndrome_empiric_score_era_values.push(value);
                }
            }
        }
        syndrome_empiric_score_era_offsets.push(
            syndrome_empiric_score_era_values
                .len()
                .try_into()
                .expect("syndrome empiric era schedule exceeds u32"),
        );
        let mut pair_initiation_multiplier = Vec::with_capacity(pair_count);
        let mut pair_initiation_multiplier_era_offsets = Vec::with_capacity(pair_count + 1);
        let mut pair_initiation_multiplier_era_cutoff_years = Vec::new();
        let mut pair_initiation_multiplier_era_values = Vec::new();
        let mut pair_clinical_preference = Vec::with_capacity(pair_count);
        let mut targeted_first_second_line = Vec::with_capacity(pair_count);
        for (bacteria, &bacteria_name) in BACTERIA_LIST.iter().enumerate() {
            for (drug, &drug_name) in DRUG_SHORT_NAMES.iter().enumerate() {
                pair_initiation_multiplier_era_offsets.push(
                    pair_initiation_multiplier_era_values
                        .len()
                        .try_into()
                        .expect("pair initiation era schedule exceeds u32"),
                );
                pair_initiation_multiplier
                    .push(store.drug_bacteria.initiation_multiplier(bacteria, drug));
                for &(cutoff_year, value) in store
                    .drug_bacteria
                    .initiation_multiplier_era_overrides(bacteria, drug)
                {
                    pair_initiation_multiplier_era_cutoff_years.push(cutoff_year);
                    pair_initiation_multiplier_era_values.push(value);
                }
                pair_clinical_preference
                    .push(parameter_cache.clinical_preference_multiplier(bacteria, drug));
                targeted_first_second_line.push(u8::from(is_targeted_first_second_line_drug(
                    bacteria_name,
                    drug_name,
                )));
            }
        }
        pair_initiation_multiplier_era_offsets.push(
            pair_initiation_multiplier_era_values
                .len()
                .try_into()
                .expect("pair initiation era schedule exceeds u32"),
        );
        let mut targeted_guideline_multiplier =
            Vec::with_capacity(GUIDELINE_ERA_COUNT * pair_count);
        for era in 0..GUIDELINE_ERA_COUNT {
            for &bacteria_name in BACTERIA_LIST.iter() {
                for &drug_name in DRUG_SHORT_NAMES.iter() {
                    targeted_guideline_multiplier.push(targeted_guideline_multiplier_for_era(
                        era,
                        bacteria_name,
                        drug_name,
                    ));
                }
            }
        }
        let drug_double_dose_multiplier = (0..DRUG_SHORT_NAMES.len())
            .map(|drug| store.drug.double_dose_multiplier(drug))
            .collect();
        let drug_flags: Vec<u32> = DRUG_SHORT_NAMES
            .iter()
            .map(|&drug| compile_drug_flags(drug))
            .collect();
        let drug_age_restriction: Vec<u8> = DRUG_SHORT_NAMES
            .iter()
            .map(|&drug| drug_age_restriction_code(drug))
            .collect();
        let drug_syndrome_restriction: Vec<u8> = DRUG_SHORT_NAMES
            .iter()
            .map(|&drug| drug_syndrome_restriction_code(drug))
            .collect();
        let drug_spectrum_breadth = (0..DRUG_SHORT_NAMES.len())
            .map(|drug| store.drug.spectrum_breadth(drug))
            .collect();
        let drug_prophylaxis_score: Vec<f64> = DRUG_SHORT_NAMES
            .iter()
            .map(|&drug| prophylaxis_score_for_drug(drug))
            .collect();
        let bacteria_flags = BACTERIA_LIST
            .iter()
            .map(|&bacteria| compile_bacteria_flags(bacteria))
            .collect();
        let all_drug_mask = if DRUG_SHORT_NAMES.len() == u64::BITS as usize {
            u64::MAX
        } else {
            (1u64 << DRUG_SHORT_NAMES.len()) - 1
        };
        let mut penicillin_allergy_mask = 0u64;
        let mut reserve_drug_mask = 0u64;
        let mut prophylaxis_drug_mask = 0u64;
        let mut drug_age_restriction_masks = [0u64; 3];
        let mut drug_syndrome_restriction_masks = [0u64; 5];
        for drug in 0..DRUG_SHORT_NAMES.len() {
            let bit = drug_bit(drug);
            // Allergy excludes all penicillins, including flucloxacillin, and
            // the four penicillin combinations. Regional scoring is separate.
            if matches!(
                drug_class_for_drug(drug),
                DrugClass::Penicillins
                    | DrugClass::BliCombinations
                    | DrugClass::BliAntiPseudomonal
                    | DrugClass::BliSulbactam
            ) {
                penicillin_allergy_mask |= bit;
            }
            if drug_flags[drug] & DRUG_RESERVE != 0 {
                reserve_drug_mask |= bit;
            }
            if drug_prophylaxis_score[drug].is_finite() && drug_prophylaxis_score[drug] > 0.0 {
                prophylaxis_drug_mask |= bit;
            }
            let age_restriction = drug_age_restriction[drug] as usize;
            if age_restriction < drug_age_restriction_masks.len() {
                drug_age_restriction_masks[age_restriction] |= bit;
            }
            let syndrome_restriction = drug_syndrome_restriction[drug] as usize;
            if syndrome_restriction < drug_syndrome_restriction_masks.len() {
                drug_syndrome_restriction_masks[syndrome_restriction] |= bit;
            }
        }
        // Preserve all catalogue indices, including inactive topical-only
        // products. No ordinary, restart or failure candidate can use them.
        let prescribable_drug_mask = all_drug_mask
            & !drug_syndrome_restriction_masks[SYNDROME_RESTRICTION_TOPICAL_ONLY as usize];
        Self {
            drug_initial_level,
            drug_decay_factor_per_day,
            external: external::ExternalProgram::new(store),
            drug_introduction_day,
            drug_regional_availability,
            drug_availability_timeline,
            empiric_cessation_probability: store.globals.random_drug_cessation_probability,
            random_cessation_probability_if_no_active_infection: store
                .globals
                .random_drug_cessation_probability_if_no_active_infection,
            bacteria_cessation_probability,
            bacteria_treatment_recognition_day,
            cessation_multiplier_by_region: REGION_ORDER
                .map(|region| store.region.cessation_multiplier(region)),
            antibiotic_initiation_base_log_odds: store.globals.antibiotic_initiation_base_log_odds,
            antibiotic_initiation_log_odds_symptomatic: store
                .globals
                .antibiotic_initiation_log_odds_symptomatic_infection,
            antibiotic_initiation_log_odds_sepsis: store
                .globals
                .antibiotic_initiation_log_odds_sepsis,
            antibiotic_initiation_log_odds_hospitalized: store
                .globals
                .antibiotic_initiation_log_odds_hospitalized,
            antibiotic_initiation_log_odds_test_identified: store
                .globals
                .antibiotic_initiation_log_odds_test_identified,
            antibiotic_initiation_log_odds_already_on_drug: store
                .globals
                .antibiotic_initiation_log_odds_already_on_drug,
            antibiotic_initiation_log_odds_immunodeficiency: store
                .globals
                .antibiotic_initiation_log_odds_immunodeficiency,
            antibiotic_initiation_log_odds_no_indication: store
                .globals
                .antibiotic_initiation_log_odds_no_indication,
            antibiotic_initiation_log_odds_by_region: REGION_ORDER
                .map(|region| store.region.antibiotic_initiation_log_odds(region)),
            syndrome_initiation_multiplier: std::array::from_fn(|syndrome| {
                store.syndrome.initiation_multiplier(syndrome)
            }),
            nonsevere_community_odds: store
                .required_numeric("antibiotic_initiation_multiplier_nonsevere_community"),
            nonsevere_parenteral_score: store
                .required_numeric("drug_selection_multiplier_parenteral_nonsevere_community"),
            severe_uti_local_score: [
                store.required_numeric("drug_selection_multiplier_local_uti_severe_community"),
                store.required_numeric("drug_selection_multiplier_local_uti_severe_inpatient"),
            ],
            recovered_ast_stop_probability: store
                .required_numeric("recovered_ast_stop_probability"),
            drug_initiation_rate_multiplier: 1.0,
            drug_selection_temperature: store.globals.drug_selection_temperature,
            minimal_potency_threshold: store.globals.minimal_potency_threshold_for_drug_selection,
            effective_targeted_potency_threshold: store
                .globals
                .effective_potency_threshold_for_targeted_therapy,
            double_dose_probability: store
                .globals
                .double_dose_probability_if_identified_infection,
            opat_admission_probability: store.required_numeric("opat_admission_probability"),
            syndrome_empiric_score,
            syndrome_empiric_score_era_offsets,
            syndrome_empiric_score_era_cutoff_years,
            syndrome_empiric_score_era_values,
            pair_initiation_multiplier,
            pair_initiation_multiplier_era_offsets,
            pair_initiation_multiplier_era_cutoff_years,
            pair_initiation_multiplier_era_values,
            pair_clinical_preference,
            targeted_guideline_multiplier,
            targeted_first_second_line,
            drug_double_dose_multiplier,
            drug_toxicity_hazard_per_unit,
            drug_toxicity_decay_factor_per_day,
            uniform_toxicity_decay_factor_per_day,
            drug_microbiome_disruption_log_odds,
            drug_flags,
            #[cfg(test)]
            drug_age_restriction,
            #[cfg(test)]
            drug_syndrome_restriction,
            prescribable_drug_mask,
            penicillin_allergy_mask,
            reserve_drug_mask,
            prophylaxis_drug_mask,
            drug_age_restriction_masks,
            drug_syndrome_restriction_masks,
            drug_spectrum_breadth,
            drug_prophylaxis_score,
            bacteria_flags,
            bacteria_treatment_failure_no_second_line_probability,
            reserve_drug_score_penalty: store.globals.reserve_drug_score_penalty,
            toxicity_age_multiplier: [
                store.globals.toxicity_age_multiplier_infant,
                store.globals.toxicity_age_multiplier_child,
                store.globals.toxicity_age_multiplier_adult,
                store.globals.toxicity_age_multiplier_elderly,
            ],
            toxicity_immunosuppressed_multiplier: store
                .globals
                .toxicity_immunosuppressed_multiplier,
            toxicity_hospital_multiplier: store.globals.toxicity_hospital_multiplier,
            toxicity_discontinuation_threshold: store.globals.toxicity_discontinuation_threshold,
            toxicity_discontinuation_avoidance_days: store
                .globals
                .toxicity_discontinuation_avoidance_days,
            microbiome_disruption_decay_factor_per_day: current_v1_fast_decay_factor(
                store.globals.antibiotic_disruption_decay_half_life_days,
            ),
            regional_resistance_thresholds: [
                store.globals.regional_resistance_threshold_very_high,
                store.globals.regional_resistance_threshold_high,
                store.globals.regional_resistance_threshold_moderate,
            ],
            regional_resistance_penalties: [
                store.globals.regional_resistance_penalty_very_high,
                store.globals.regional_resistance_penalty_high,
                store.globals.regional_resistance_penalty_moderate,
            ],
            targeted_narrow_spectrum_bonus: store.globals.targeted_therapy_narrow_spectrum_bonus,
            targeted_broad_spectrum_penalty: store.globals.targeted_therapy_broad_spectrum_penalty,
            targeted_ineffective_penalty: store.globals.targeted_therapy_ineffective_drug_penalty,
            empiric_broad_spectrum_bonus: store.globals.empiric_therapy_broad_spectrum_bonus,
            empiric_ineffective_penalty: store.globals.empiric_therapy_ineffective_penalty,
            drug_failure_memory_days: store.globals.drug_failure_memory_days,
            treatment_failure_enabled: store.globals.treatment_failure_enabled,
            treatment_failure_assessment_day: store.globals.treatment_failure_assessment_day,
            treatment_failure_threshold: store.globals.treatment_failure_threshold,
            restart_window_enabled: store.globals.restart_window_enabled,
            restart_window_days: store.globals.restart_window_days,
            restart_bacteria_level_threshold: store.globals.restart_bacteria_level_threshold,
            restart_window_probability: store.globals.restart_window_probability,
            drug_evaluation_days: store.globals.drug_evaluation_days_post_infection,
            tb_bacteria: BACTERIA_LIST
                .iter()
                .position(|&bacteria| bacteria == "mdr_mycobacterium_tuberculosis")
                .map(|bacteria| bacteria as u8),
            helicobacter_pylori_bacteria: BACTERIA_LIST
                .iter()
                .position(|&bacteria| bacteria == "helicobacter_pylori")
                .map(|bacteria| bacteria as u8),
            slow_clearance_probability: store.globals.drug_activity_slow_clearance_probability,
            slow_clearance_multiplier: store.globals.drug_activity_slow_clearance_multiplier,
        }
    }

    #[inline]
    pub(crate) fn drug_count(&self) -> usize {
        self.drug_initial_level.len()
    }

    #[inline]
    pub(crate) fn initial_levels(&self) -> &[f64] {
        &self.drug_initial_level
    }

    #[inline]
    pub(crate) fn toxicity_hazard_per_unit(&self, drug: usize) -> f64 {
        self.drug_toxicity_hazard_per_unit[drug]
    }

    #[inline]
    pub(crate) fn toxicity_decay_factor(&self, drug: usize) -> f64 {
        self.drug_toxicity_decay_factor_per_day[drug]
    }

    #[inline]
    pub(crate) fn uniform_toxicity_decay_factor(&self) -> Option<f64> {
        self.uniform_toxicity_decay_factor_per_day
    }

    #[inline]
    pub(crate) fn microbiome_disruption_input(&self, drug: usize) -> f64 {
        self.drug_microbiome_disruption_log_odds[drug]
    }

    #[inline]
    pub(crate) fn microbiome_disruption_decay_factor(&self) -> f64 {
        self.microbiome_disruption_decay_factor_per_day
    }

    #[inline]
    pub(crate) fn toxicity_death_risk(
        &self,
        hazard: f64,
        age_days: u32,
        immunodeficient: bool,
        hospitalized: bool,
    ) -> f64 {
        let age_multiplier = if age_days < 365 {
            self.toxicity_age_multiplier[0]
        } else if age_days < 18 * 365 {
            self.toxicity_age_multiplier[1]
        } else if age_days < 65 * 365 {
            self.toxicity_age_multiplier[2]
        } else {
            self.toxicity_age_multiplier[3]
        };
        let mut risk = hazard * age_multiplier;
        if immunodeficient {
            risk *= self.toxicity_immunosuppressed_multiplier;
        }
        if hospitalized {
            risk *= self.toxicity_hospital_multiplier;
        }
        risk.clamp(0.0, 1.0)
    }

    pub(crate) fn maximum_toxicity_vulnerability_multiplier(&self) -> f64 {
        let age = self
            .toxicity_age_multiplier
            .into_iter()
            .filter(|value| value.is_finite())
            .fold(0.0_f64, f64::max);
        age * self.toxicity_immunosuppressed_multiplier.max(1.0).max(0.0)
            * self.toxicity_hospital_multiplier.max(1.0).max(0.0)
    }

    #[inline]
    pub(crate) fn toxicity_discontinuation_threshold(&self) -> f64 {
        self.toxicity_discontinuation_threshold
    }

    #[inline]
    pub(crate) fn toxicity_discontinuation_avoidance_days(&self) -> i32 {
        self.toxicity_discontinuation_avoidance_days
    }

    #[inline(always)]
    pub(crate) fn prescribable(&self, drug: usize) -> bool {
        self.prescribable_drug_mask & drug_bit(drug) != 0
    }

    #[inline(always)]
    pub(crate) fn drug_availability(
        &self,
        drug: usize,
        timestep: u64,
        availability_region: u8,
    ) -> f64 {
        if !self.prescribable(drug) || u64::from(self.drug_introduction_day[drug]) > timestep {
            return 0.0;
        }
        let region =
            usize::from(availability_region.min((TREATMENT_AVAILABILITY_REGION_COUNT - 1) as u8));
        let base = self.drug_regional_availability[drug][region];
        match self.drug_availability_timeline[drug] {
            DrugAvailabilityTimeline::Standard => base,
            DrugAvailabilityTimeline::Colistin => {
                let simulation_year = 1930.0 + timestep as f64 / 365.0;
                if simulation_year < 1952.0 {
                    0.0
                } else if simulation_year < 1970.0 {
                    base
                } else if simulation_year < 1995.0 {
                    base * 0.05
                } else {
                    base
                }
            }
            DrugAvailabilityTimeline::EarlyRamp { introduction_year } => {
                let simulation_year = 1930.0 + timestep as f64 / 365.0;
                let ramp_years = match region {
                    0 | 4 => 6.0,
                    2 => 18.0,
                    _ => 10.0,
                };
                let ramp = if simulation_year <= introduction_year {
                    0.0
                } else {
                    ((simulation_year - introduction_year) / ramp_years).min(1.0)
                };
                base * ramp
            }
        }
    }

    #[inline(always)]
    pub(crate) fn drug_available(
        &self,
        drug: usize,
        timestep: u64,
        availability_region: u8,
    ) -> bool {
        self.drug_availability(drug, timestep, availability_region) >= 0.01
    }

    #[inline]
    pub(crate) fn available_drug_mask(&self, timestep: u64, availability_region: u8) -> u64 {
        let mut mask = 0u64;
        for drug in 0..self.drug_count() {
            mask |= drug_bit(drug)
                * u64::from(self.drug_available(drug, timestep, availability_region));
        }
        mask
    }

    #[inline]
    pub(crate) fn available_drug_masks(
        &self,
        timestep: u64,
    ) -> [u64; TREATMENT_AVAILABILITY_REGION_COUNT] {
        std::array::from_fn(|region| self.available_drug_mask(timestep, region as u8))
    }

    #[cfg(test)]
    #[inline]
    pub(crate) fn available_drug_count(&self, timestep: u64, availability_region: u8) -> usize {
        self.available_drug_mask(timestep, availability_region)
            .count_ones() as usize
    }

    #[inline]
    pub(crate) fn dominant_syndrome_class(&self, active_syndromes: ActiveSyndromeSet) -> u8 {
        let mut best_class = 0u8;
        let mut best_multiplier = 1.0f64;
        for syndrome in active_syndromes.ordered() {
            let multiplier = self.syndrome_initiation_multiplier[syndrome];
            if multiplier > best_multiplier {
                best_multiplier = multiplier;
                best_class = syndrome as u8 + 1;
            }
        }
        best_class
    }

    #[inline(always)]
    pub(crate) fn initiation_probability(
        &self,
        context: TreatmentInitiationContext,
        available_drug_count: usize,
    ) -> f64 {
        if context.current_drug_count >= MAX_CURRENT_DRUGS as u8 || available_drug_count == 0 {
            return 0.0;
        }
        let mut log_odds = self.antibiotic_initiation_base_log_odds;
        // Access is checked separately. Knowing the source can guide drug
        // choice but must not make the same sepsis more urgent.
        if context.has_sepsis {
            log_odds += self.antibiotic_initiation_log_odds_sepsis;
        } else if context.symptomatic_infection_present {
            log_odds += self.antibiotic_initiation_log_odds_symptomatic;
            if context.nonsevere_community {
                if self.nonsevere_community_odds == 0.0 {
                    return 0.0;
                }
                log_odds += self.nonsevere_community_odds.ln();
            }
        }
        if context.hospitalized {
            log_odds += self.antibiotic_initiation_log_odds_hospitalized;
        }
        if context.has_identified_symptomatic_infection {
            log_odds += self.antibiotic_initiation_log_odds_test_identified;
        }
        if context.current_drug_count != 0 {
            log_odds += self.antibiotic_initiation_log_odds_already_on_drug;
        }
        if context.immunodeficient {
            log_odds += self.antibiotic_initiation_log_odds_immunodeficiency;
        }
        if !context.symptomatic_infection_present && !context.has_sepsis && !context.immunodeficient
        {
            log_odds += self.antibiotic_initiation_log_odds_no_indication;
        }
        if !context.has_sepsis && context.dominant_syndrome_class != 0 {
            let syndrome = context.dominant_syndrome_class as usize - 1;
            let multiplier = self.syndrome_initiation_multiplier[syndrome];
            if multiplier > 0.0 && multiplier != 1.0 {
                log_odds += multiplier.ln();
            }
        }
        log_odds += self.antibiotic_initiation_log_odds_by_region[context
            .region_living
            .min((RegionParameters::REGION_COUNT - 1) as u8)
            as usize];
        if self.drug_initiation_rate_multiplier > 0.0 && self.drug_initiation_rate_multiplier != 1.0
        {
            log_odds += self.drug_initiation_rate_multiplier.ln();
        }
        logistic(log_odds)
    }

    #[inline(always)]
    #[cfg(feature = "r8-05-formulary-telemetry")]
    fn old_formulary_law_initiation_probability(
        &self,
        context: TreatmentInitiationContext,
        available_drug_count: usize,
    ) -> f64 {
        let probability = self.initiation_probability(context, available_drug_count);
        if available_drug_count == 0 || available_drug_count >= 5 || probability <= 0.0 {
            return probability;
        }
        let odds_multiplier = 5.0 / available_drug_count as f64;
        probability * odds_multiplier / (1.0 - probability + probability * odds_multiplier)
    }

    #[inline]
    pub(crate) fn no_infection_cessation_probability(&self) -> f64 {
        self.random_cessation_probability_if_no_active_infection
            .clamp(0.0, 0.99)
    }

    #[inline]
    pub(crate) fn infection_cessation_probability(
        &self,
        identified: Option<usize>,
        region_current: usize,
        syndrome: usize,
    ) -> f64 {
        let syndrome_duration_multiplier = match syndrome {
            4 => 0.5,
            5 => 0.8,
            6 => 0.3,
            8 => 0.5,
            9 => 0.15,
            _ => 1.0,
        };
        let base = identified.map_or(self.empiric_cessation_probability, |b| {
            self.bacteria_cessation_probability[b]
        });
        (base
            * self.cessation_multiplier_by_region
                [region_current.min(RegionParameters::REGION_COUNT - 1)]
            * syndrome_duration_multiplier)
            .min(0.99)
    }

    #[inline]
    pub(crate) fn bacteria_recognized(&self, bacteria: usize, timestep: u64) -> bool {
        let day = self.bacteria_treatment_recognition_day[bacteria];
        day < 0 || timestep >= day as u64
    }

    pub(crate) fn choose_drug<F>(
        &self,
        causes: &empiric::Causes,
        science: &V3ScientificProgram,
        context: TreatmentSelectionContext,
        timestep: u64,
        available_drug_mask: u64,
        availability_region: u8,
        draw: u64,
        scores: &mut Vec<(u8, f64)>,
        weights: &mut Vec<f64>,
        mut regional_resistance_prevalence: F,
    ) -> Option<TreatmentChoice>
    where
        F: FnMut(usize, usize) -> f64,
    {
        scores.clear();
        weights.clear();
        let inverse_temperature = 1.0 / self.drug_selection_temperature.max(0.001);
        let mut total = 0.0f64;
        let actual_candidate_mask = self.selection_candidate_mask(context, available_drug_mask);
        #[cfg(feature = "r8-23-eligibility-telemetry")]
        let new_candidate_mask = self.selection_candidate_mask_with_uti_override(
            context,
            available_drug_mask,
            Some(!context.has_sepsis && context.active_syndromes.is_only(1)),
        );
        #[cfg(feature = "r8-23-eligibility-telemetry")]
        let old_candidate_mask = self.selection_candidate_mask_with_uti_override(
            context,
            available_drug_mask,
            Some(
                !context.has_sepsis
                    && !context.active_syndromes.contains(4)
                    && context.active_syndromes.contains(1),
            ),
        );
        let mut candidate_mask = actual_candidate_mask;
        // Run the escalation check once for the whole selection, after
        // patient, formulary and failure exclusions, on every trigger.
        if context.identified_bacteria_mask == 0
            && candidate_mask & self.reserve_drug_mask != 0
            && !severe_hospital_gram_negative_context(context)
            && (!context.any_recent_treatment_failure
                || !self.ordinary_options_compromised(
                    causes,
                    context,
                    timestep,
                    candidate_mask,
                    availability_region,
                    &mut regional_resistance_prevalence,
                ))
        {
            candidate_mask &= !self.reserve_drug_mask;
        }
        while candidate_mask != 0 {
            let drug = candidate_mask.trailing_zeros() as usize;
            candidate_mask &= candidate_mask - 1;
            if let Some(base_score) = self.drug_selection_score(
                causes,
                science,
                context,
                timestep,
                drug,
                &mut regional_resistance_prevalence,
            ) {
                let score =
                    base_score * self.drug_availability(drug, timestep, availability_region);
                if !(score > 0.0 && score.is_finite()) {
                    continue;
                }
                scores.push((drug as u8, score));
                let weight = score.powf(inverse_temperature);
                weights.push(weight);
                if weight.is_finite() && weight > 0.0 {
                    total += weight;
                }
            }
        }
        if scores.is_empty() {
            #[cfg(feature = "prophylaxis-pool-telemetry")]
            self.record_prophylaxis_selection(
                context,
                timestep,
                available_drug_mask,
                availability_region,
                actual_candidate_mask,
                scores,
                None,
            );
            #[cfg(feature = "r8-23-eligibility-telemetry")]
            record_uti_selection(context, old_candidate_mask, new_candidate_mask, None);
            return None;
        }
        if total <= 0.0 {
            #[cfg(feature = "prophylaxis-pool-telemetry")]
            self.record_prophylaxis_selection(
                context,
                timestep,
                available_drug_mask,
                availability_region,
                actual_candidate_mask,
                scores,
                None,
            );
            #[cfg(feature = "r8-23-eligibility-telemetry")]
            record_uti_selection(context, old_candidate_mask, new_candidate_mask, None);
            return None;
        }
        // BL-08a-(b): under the Restart trigger the previously-stopped
        // preferred drug is honoured ONLY if it survives the ordinary
        // scoring surface (it appears in the scored candidate list); the
        // ordinary weighted draw decides otherwise. There is no separate
        // availability-plus-true-potency gate and no hidden-organism
        // scoring on this path.
        if let TreatmentSelectionTrigger::Restart {
            preferred_drug: Some(preferred),
        } = context.selection_trigger
        {
            if let Some(&(drug, score)) = scores.iter().find(|&&(drug, _)| drug == preferred) {
                let choice = TreatmentChoice { drug, score };
                #[cfg(feature = "prophylaxis-pool-telemetry")]
                self.record_prophylaxis_selection(
                    context,
                    timestep,
                    available_drug_mask,
                    availability_region,
                    actual_candidate_mask,
                    scores,
                    Some(choice),
                );
                #[cfg(feature = "r8-23-eligibility-telemetry")]
                record_uti_selection(
                    context,
                    old_candidate_mask,
                    new_candidate_mask,
                    Some(choice),
                );
                return Some(choice);
            }
        }
        let mut target = unit_f64(draw) * total;
        for (&(drug, score), &weight) in scores.iter().zip(weights.iter()) {
            if !weight.is_finite() || weight <= 0.0 {
                continue;
            }
            if target < weight {
                let choice = TreatmentChoice { drug, score };
                #[cfg(feature = "prophylaxis-pool-telemetry")]
                self.record_prophylaxis_selection(
                    context,
                    timestep,
                    available_drug_mask,
                    availability_region,
                    actual_candidate_mask,
                    scores,
                    Some(choice),
                );
                #[cfg(feature = "r8-23-eligibility-telemetry")]
                record_uti_selection(
                    context,
                    old_candidate_mask,
                    new_candidate_mask,
                    Some(choice),
                );
                return Some(choice);
            }
            target -= weight;
        }
        let &(drug, score) = scores.last().unwrap();
        let choice = TreatmentChoice { drug, score };
        #[cfg(feature = "prophylaxis-pool-telemetry")]
        self.record_prophylaxis_selection(
            context,
            timestep,
            available_drug_mask,
            availability_region,
            actual_candidate_mask,
            scores,
            Some(choice),
        );
        #[cfg(feature = "r8-23-eligibility-telemetry")]
        record_uti_selection(
            context,
            old_candidate_mask,
            new_candidate_mask,
            Some(choice),
        );
        Some(choice)
    }

    #[cfg(feature = "prophylaxis-pool-telemetry")]
    fn record_prophylaxis_selection(
        &self,
        context: TreatmentSelectionContext,
        timestep: u64,
        available_drug_mask: u64,
        availability_region: u8,
        actual_candidate_mask: u64,
        scores: &[(u8, f64)],
        choice: Option<TreatmentChoice>,
    ) {
        if context.has_sepsis || context.symptomatic_infection_present || !context.immunodeficient {
            return;
        }
        let mut telemetry = prophylaxis_pool_telemetry()
            .lock()
            .expect("prophylaxis telemetry mutex poisoned");
        for monitored in PROPHYLAXIS_TELEMETRY_DRUGS {
            let drug = DRUG_SHORT_NAMES
                .iter()
                .position(|&name| name == monitored)
                .expect("prophylaxis telemetry drug must be modeled");
            let bit = drug_bit(drug);
            let available = available_drug_mask & bit != 0;
            let introduced = u64::from(self.drug_introduction_day[drug]) <= timestep;
            let base_score = self.drug_prophylaxis_score[drug];
            let spectrum = self.drug_spectrum_breadth[drug];
            let spectrum_factor = if spectrum >= 4.0 {
                0.1
            } else if spectrum <= 3.5 {
                1.25
            } else {
                1.0
            };
            let availability = self.drug_availability(drug, timestep, availability_region);
            let final_score = scores
                .iter()
                .find_map(|&(candidate, score)| (candidate as usize == drug).then_some(score))
                .unwrap_or(0.0);
            let mut exclusion_mask = 0u16;
            if !available {
                exclusion_mask |= PROPHYLAXIS_EXCLUSION_UNAVAILABLE;
            }
            if !introduced {
                exclusion_mask |= PROPHYLAXIS_EXCLUSION_NOT_INTRODUCED;
            }
            if context.detected_resistance_drug_mask & bit != 0 {
                exclusion_mask |= PROPHYLAXIS_EXCLUSION_DETECTED_RESISTANCE;
            }
            if context.perceived_penicillin_allergy && self.penicillin_allergy_mask & bit != 0 {
                exclusion_mask |= PROPHYLAXIS_EXCLUSION_ALLERGY;
            }
            if context.age_days < 6_570
                && self.drug_age_restriction_masks[AGE_RESTRICTION_PROPHYLAXIS_FQ_UNDER_18 as usize]
                    & bit
                    != 0
            {
                exclusion_mask |= PROPHYLAXIS_EXCLUSION_AGE;
            }
            if self.reserve_drug_mask & bit != 0 {
                exclusion_mask |= PROPHYLAXIS_EXCLUSION_RESERVE;
            }
            if !(base_score > 0.0 && base_score.is_finite()) {
                exclusion_mask |= PROPHYLAXIS_EXCLUSION_NONMEMBER;
            }
            if matches!(
                context.selection_trigger,
                TreatmentSelectionTrigger::TreatmentFailure
            ) && context.trigger_exclusion_mask & bit != 0
            {
                exclusion_mask |= PROPHYLAXIS_EXCLUSION_FAILURE_CURRENT_RECENT;
            }
            let key = ProphylaxisSelectionKey {
                day: timestep,
                drug: drug as u8,
                trigger: prophylaxis_trigger_code(context.selection_trigger),
                targeted_precedence: context.identified_bacteria_mask != 0,
                symptomatic: context.symptomatic_infection_present,
                immunodeficient: context.immunodeficient,
                candidate_admitted: actual_candidate_mask & bit != 0,
                base_score_bits: base_score.to_bits(),
                spectrum_factor_bits: f64::to_bits(spectrum_factor),
                availability_bits: availability.to_bits(),
                availability_threshold_result: available,
                final_score_bits: final_score.to_bits(),
                selected: choice.is_some_and(|selected| selected.drug as usize == drug),
                exclusion_mask,
            };
            *telemetry.selection.entry(key).or_default() += 1;
        }
    }

    #[inline]
    fn selection_candidate_mask(
        &self,
        context: TreatmentSelectionContext,
        available_drug_mask: u64,
    ) -> u64 {
        self.selection_candidate_mask_with_uti_override(context, available_drug_mask, None)
    }

    #[inline]
    fn selection_candidate_mask_with_uti_override(
        &self,
        context: TreatmentSelectionContext,
        available_drug_mask: u64,
        uti_local_override: Option<bool>,
    ) -> u64 {
        let targeted = context.identified_bacteria_mask != 0;
        let prophylaxis = !context.has_sepsis
            && !context.symptomatic_infection_present
            && context.immunodeficient;
        let empiric = !targeted;
        let mut mask = available_drug_mask & self.prescribable_drug_mask;

        // Apply the temporary exclusion before scoring, including the restart
        // shortcut which otherwise prefers any positive score.
        mask &= !(context.detected_resistance_drug_mask | context.toxicity_avoid_drug_mask);
        if context.perceived_penicillin_allergy {
            mask &= !self.penicillin_allergy_mask;
        }
        if context.age_days < 2_920 {
            mask &= !self.drug_age_restriction_masks[AGE_RESTRICTION_TETRACYCLINE_UNDER_8 as usize];
        }
        if prophylaxis && context.age_days < 6_570 {
            mask &=
                !self.drug_age_restriction_masks[AGE_RESTRICTION_PROPHYLAXIS_FQ_UNDER_18 as usize];
        }

        let uti_local_allowed = uti_local_override.unwrap_or_else(|| uti_local_allowed(context));
        if !uti_local_allowed {
            mask &= !self.drug_syndrome_restriction_masks[SYNDROME_RESTRICTION_UTI_LOCAL as usize];
        }
        let gi_local_allowed = !context.has_sepsis
            && !context.active_syndromes.contains(4)
            && context.active_syndromes.is_only(7);
        if !gi_local_allowed {
            mask &= !self.drug_syndrome_restriction_masks[SYNDROME_RESTRICTION_GI_LOCAL as usize];
        }
        let fusidic_acid_allowed = !context.has_sepsis
            && if empiric {
                context.active_syndromes.is_only(2)
            } else {
                (context.active_syndromes.is_only(2)
                    && all_identified_have_flag(
                        context.identified_bacteria_mask,
                        &self.bacteria_flags,
                        BACTERIA_FUSIDIC_SKIN,
                    ))
                    || (context.active_syndromes.is_only(9)
                        && all_identified_have_flag(
                            context.identified_bacteria_mask,
                            &self.bacteria_flags,
                            BACTERIA_FUSIDIC_BONE,
                        ))
            };
        if !fusidic_acid_allowed {
            mask &=
                !self.drug_syndrome_restriction_masks[SYNDROME_RESTRICTION_FUSIDIC_ACID as usize];
        }

        if empiric && prophylaxis {
            mask &= self.prophylaxis_drug_mask & !self.reserve_drug_mask;
        } else if empiric
            && !context.any_recent_treatment_failure
            && !severe_hospital_gram_negative_context(context)
        {
            mask &= !self.reserve_drug_mask;
        }
        // BL-08a-(b): a forced failure switch excludes the failing current
        // regimen and the `drug_failure_memory_days` recently-used set from
        // the ordinary candidate set. The exclusions apply ONLY under the
        // TreatmentFailure trigger; the routine and restart surfaces are
        // unchanged.
        if matches!(
            context.selection_trigger,
            TreatmentSelectionTrigger::TreatmentFailure
        ) {
            mask &= !context.trigger_exclusion_mask;
        }
        mask
    }

    // Use the usual empirical preference and access before applying any
    // regional penalty. Reserve agents never contribute to this comparison.
    fn ordinary_options_compromised(
        &self,
        causes: &empiric::Causes,
        context: TreatmentSelectionContext,
        timestep: u64,
        candidates: u64,
        region: u8,
        prevalence: &mut impl FnMut(usize, usize) -> f64,
    ) -> bool {
        let mut ordinary = candidates & !self.reserve_drug_mask;
        let threshold = self.regional_resistance_thresholds[1];
        let mut excess = 0.0;
        let mut has_alternative = false;
        while ordinary != 0 {
            let drug = ordinary.trailing_zeros() as usize;
            ordinary &= ordinary - 1;
            // Reserve eligibility still uses the strong (>1) ordinary options.
            let (signal, base) = self.empiric_template(context, drug, timestep, 1.0);
            if !signal {
                continue;
            }
            let weight = base * self.drug_availability(drug, timestep, region);
            if weight > 0.0 {
                let resistance = causes.pressure(
                    context.active_syndromes,
                    context.has_sepsis,
                    context.regional_surveillance_bacteria_mask,
                    drug,
                    prevalence,
                );
                has_alternative = true;
                excess += weight * (resistance - threshold);
            }
        }
        // Equivalent to comparing the weighted mean with the high threshold.
        // An empty set supplies no regional evidence to justify escalation.
        has_alternative && excess >= 0.0
    }

    #[inline]
    fn empiric_template(
        &self,
        context: TreatmentSelectionContext,
        drug: usize,
        timestep: u64,
        threshold: f64,
    ) -> (bool, f64) {
        if context.active_syndromes.is_empty() {
            // Sepsis without a visible source uses the systemic template.
            let site = if context.has_sepsis { 4 } else { 0 };
            let score = self.syndrome_empiric_score_at_timestep(site, drug, timestep);
            (score > threshold, score)
        } else {
            self.active_syndrome_empiric_multiplier(
                context.active_syndromes,
                drug,
                timestep,
                threshold,
            )
        }
    }

    fn drug_selection_score<F>(
        &self,
        causes: &empiric::Causes,
        science: &V3ScientificProgram,
        context: TreatmentSelectionContext,
        timestep: u64,
        drug: usize,
        regional_resistance_prevalence: &mut F,
    ) -> Option<f64>
    where
        F: FnMut(usize, usize) -> f64,
    {
        let drug_flags = self.drug_flags[drug];
        let targeted = context.identified_bacteria_mask != 0;
        let prophylaxis = !context.has_sepsis
            && !context.symptomatic_infection_present
            && context.immunodeficient;
        let empiric = !targeted;

        let known_cdi = context.identified_bacteria_mask & super::cdi::BIT != 0;
        if drug == super::cdi::FID && !known_cdi {
            return None;
        }
        let reserve = drug_flags & DRUG_RESERVE != 0 && !(known_cdi && drug == super::cdi::FID);
        let spectrum = self.drug_spectrum_breadth[drug];
        let mut score = 1.0f64;
        let mut empiric_signal = false;
        if empiric {
            if prophylaxis {
                let prophylaxis_score = self.drug_prophylaxis_score[drug];
                empiric_signal = true;
                score *= prophylaxis_score;
            } else {
                let (syndrome_signal, syndrome_multiplier) = self.empiric_template(
                    context,
                    drug,
                    timestep,
                    if context.has_sepsis || !context.active_syndromes.is_empty() {
                        EMPIRIC_FALLBACK_SCORE
                    } else {
                        // Background prescribing uses the separate syndrome-zero template.
                        1.0
                    },
                );
                empiric_signal = syndrome_signal;
                score *= syndrome_multiplier;
            }
        }

        if targeted {
            let mut identified = context.identified_bacteria_mask;
            let mut meaningful = false;
            let mut good = false;
            let mut max_potency = 0.0f64;
            let mut max_initiation_multiplier: Option<f64> = None;
            while identified != 0 {
                let bacteria = identified.trailing_zeros() as usize;
                identified &= identified - 1;
                if !self.bacteria_recognized(bacteria, timestep) {
                    continue;
                }
                let pair = bacteria * self.drug_count() + drug;
                let potency = science.pair_potency()[science.pair_index(bacteria, drug)];
                max_potency = max_potency.max(potency);
                meaningful |= potency >= self.minimal_potency_threshold;
                good |= potency > self.effective_targeted_potency_threshold;
                let initiation_multiplier =
                    self.pair_initiation_multiplier_at_timestep(pair, timestep);
                max_initiation_multiplier = Some(match max_initiation_multiplier {
                    Some(current_maximum) => current_maximum.max(initiation_multiplier),
                    None => initiation_multiplier,
                });
            }
            if !meaningful && (context.symptomatic_infection_present || context.has_sepsis) {
                return None;
            }
            // The original targeted reserve rule accepts a recent
            // failure from ANY currently active bacterium; it does not
            // require intersection with the identified-bacterium mask. The
            // context mask is already active-gated at the source.
            let failure_documented = context.recent_failure_bacteria_mask != 0;
            if reserve && !failure_documented {
                score *= if severe_hospital_gram_negative_context(context) {
                    0.65
                } else {
                    0.02
                };
            }
            score *= if max_potency >= 0.5 {
                4.0
            } else if max_potency >= 0.3 {
                2.5
            } else if max_potency >= 0.15 {
                1.5
            } else if max_potency >= self.minimal_potency_threshold {
                1.1
            } else {
                1.0
            };
            score *= max_initiation_multiplier.unwrap_or(1.0);
            let era = targeted_guideline_era(timestep);
            let mut any_first_line = false;
            let mut identified = context.identified_bacteria_mask;
            while identified != 0 {
                let bacteria = identified.trailing_zeros() as usize;
                identified &= identified - 1;
                let pair = bacteria * self.drug_count() + drug;
                score *= self.targeted_guideline_multiplier[era * science.pair_count() + pair];
                score *= self.targeted_pathogen_adjustment(context, bacteria, drug, timestep);
                any_first_line |= self.targeted_first_second_line[pair] != 0;
            }
            if (context.symptomatic_infection_present || context.has_sepsis) && !any_first_line {
                score *= 0.15;
            }
            if good {
                if spectrum <= 2.5 {
                    score *= self.targeted_narrow_spectrum_bonus;
                } else if spectrum >= 4.0 {
                    score *= self.targeted_broad_spectrum_penalty;
                }
            } else {
                score *= self.targeted_ineffective_penalty;
            }
        } else if prophylaxis {
            if spectrum >= 4.0 {
                score *= 0.1;
            } else if spectrum <= 3.5 {
                score *= 1.25;
            }
        } else {
            if reserve && severe_hospital_gram_negative_context(context) {
                score *= 0.5;
            }
            if empiric_signal {
                if spectrum >= 3.5 {
                    score *= self.empiric_broad_spectrum_bonus;
                } else if spectrum <= 2.0 {
                    score *= 1.2;
                }
            } else {
                score *= self.empiric_ineffective_penalty;
            }
        }

        score *= self.regional_resistance_penalty(
            causes,
            context,
            drug,
            targeted,
            regional_resistance_prevalence,
        );
        if reserve {
            score *= self.reserve_drug_score_penalty;
        }
        score *= self.shared_stewardship_adjustment(context, drug, targeted, empiric);
        // Severity is visible at the decision. It does not establish an upper UTI.
        // Keep the existing exclusions and leave identified treatment unchanged.
        if empiric
            && context.severe_uti
            && uti_local_allowed(context)
            && matches!(DRUG_SHORT_NAMES[drug], "nitrofurantoin" | "fosfomycin")
        {
            score *= self.severe_uti_local_score[context.hospitalized as usize];
        }
        if context.nonsevere_community
            && self.requires_parenteral_placement(drug, context.nonsevere_community)
            && !super::cdi::oral_choice(context.identified_bacteria_mask, drug)
        {
            score *= self.nonsevere_parenteral_score;
        }
        (score > 0.0 && score.is_finite()).then_some(score)
    }

    #[inline]
    fn syndrome_empiric_score_at_timestep(
        &self,
        syndrome: usize,
        drug: usize,
        timestep: u64,
    ) -> f64 {
        let flat = syndrome * self.drug_count() + drug;
        era_schedule_value(
            self.syndrome_empiric_score[flat],
            &self.syndrome_empiric_score_era_offsets,
            &self.syndrome_empiric_score_era_cutoff_years,
            &self.syndrome_empiric_score_era_values,
            flat,
            timestep,
        )
    }

    #[inline]
    fn pair_initiation_multiplier_at_timestep(&self, pair: usize, timestep: u64) -> f64 {
        era_schedule_value(
            self.pair_initiation_multiplier[pair],
            &self.pair_initiation_multiplier_era_offsets,
            &self.pair_initiation_multiplier_era_cutoff_years,
            &self.pair_initiation_multiplier_era_values,
            pair,
            timestep,
        )
    }

    #[inline]
    fn active_syndrome_empiric_multiplier(
        &self,
        active_syndromes: ActiveSyndromeSet,
        drug: usize,
        timestep: u64,
        threshold: f64,
    ) -> (bool, f64) {
        let mut signal = false;
        let mut multiplier = 1.0;
        for syndrome in active_syndromes.ordered() {
            let score = self.syndrome_empiric_score_at_timestep(syndrome, drug, timestep);
            signal |= score > threshold;
            multiplier *= score;
        }
        (signal, multiplier)
    }

    #[cfg(test)]
    fn drug_allowed(
        &self,
        context: TreatmentSelectionContext,
        drug: usize,
        targeted: bool,
        empiric: bool,
        prophylaxis: bool,
    ) -> bool {
        match self.drug_age_restriction[drug] {
            AGE_RESTRICTION_TETRACYCLINE_UNDER_8 if context.age_days < 2_920 => return false,
            AGE_RESTRICTION_PROPHYLAXIS_FQ_UNDER_18 if prophylaxis && context.age_days < 6_570 => {
                return false;
            }
            _ => {}
        }
        match self.drug_syndrome_restriction[drug] {
            SYNDROME_RESTRICTION_UTI_LOCAL => uti_local_allowed(context),
            SYNDROME_RESTRICTION_GI_LOCAL => {
                !context.has_sepsis
                    && !context.active_syndromes.contains(4)
                    && context.active_syndromes.is_only(7)
            }
            SYNDROME_RESTRICTION_TOPICAL_ONLY => false,
            SYNDROME_RESTRICTION_FUSIDIC_ACID => {
                if context.has_sepsis {
                    return false;
                }
                if empiric {
                    context.active_syndromes.is_only(2)
                } else if targeted {
                    (context.active_syndromes.is_only(2)
                        && all_identified_have_flag(
                            context.identified_bacteria_mask,
                            &self.bacteria_flags,
                            BACTERIA_FUSIDIC_SKIN,
                        ))
                        || (context.active_syndromes.is_only(9)
                            && all_identified_have_flag(
                                context.identified_bacteria_mask,
                                &self.bacteria_flags,
                                BACTERIA_FUSIDIC_BONE,
                            ))
                } else {
                    false
                }
            }
            _ => true,
        }
    }

    fn targeted_pathogen_adjustment(
        &self,
        _context: TreatmentSelectionContext,
        bacteria: usize,
        drug: usize,
        timestep: u64,
    ) -> f64 {
        let drug_flags = self.drug_flags[drug];
        let bacteria_flags = self.bacteria_flags[bacteria];
        let mut multiplier = 1.0f64;
        if drug_flags & DRUG_COLISTIN != 0 {
            multiplier *= 0.00000001;
        }
        if drug_flags & DRUG_NARROW_PENICILLIN != 0
            && bacteria_flags & BACTERIA_NARROW_PENICILLIN_TARGET != 0
        {
            multiplier *= 15.0;
        }
        if drug_flags & DRUG_CARBAPENEM != 0 {
            let indicated = bacteria_flags & BACTERIA_CARBAPENEM_ALWAYS != 0
                || (timestep >= 6_575 && bacteria_flags & BACTERIA_CARBAPENEM_LATE != 0);
            if !indicated {
                multiplier *= 0.12;
            }
        }
        multiplier
    }

    fn regional_resistance_penalty<F>(
        &self,
        causes: &empiric::Causes,
        context: TreatmentSelectionContext,
        drug: usize,
        targeted: bool,
        prevalence: &mut F,
    ) -> f64
    where
        F: FnMut(usize, usize) -> f64,
    {
        if !targeted {
            return self.resistance_penalty_for_prevalence(causes.pressure(
                context.active_syndromes,
                context.has_sepsis,
                context.regional_surveillance_bacteria_mask,
                drug,
                prevalence,
            ));
        }
        let drug_flags = self.drug_flags[drug];
        // A complete identified AST panel replaces regional surveillance:
        // every positively resistant candidate was already removed upstream.
        if targeted && context.identified_ast_results_ready {
            return 1.0;
        }
        if targeted
            && drug_flags & DRUG_REGIONAL_PENICILLIN != 0
            && any_identified_have_flag(
                context.identified_bacteria_mask,
                &self.bacteria_flags,
                BACTERIA_PENICILLIN_OVERRIDE,
            )
        {
            return 1.0;
        }
        let reduce_bl_bli = targeted
            && drug_flags & DRUG_BL_BLI != 0
            && any_identified_have_flag(
                context.identified_bacteria_mask,
                &self.bacteria_flags,
                BACTERIA_BL_BLI,
            );
        let mut bacteria_mask = context.regional_surveillance_bacteria_mask;
        let mut penalty = 1.0f64;
        while bacteria_mask != 0 {
            let bacteria = bacteria_mask.trailing_zeros() as usize;
            bacteria_mask &= bacteria_mask - 1;
            let value = prevalence(bacteria, drug);
            let mut candidate = self.resistance_penalty_for_prevalence(value);
            if reduce_bl_bli && candidate < 1.0 {
                candidate = candidate.sqrt().max(0.5);
            }
            penalty = penalty.min(candidate);
        }
        penalty
    }

    #[inline]
    fn resistance_penalty_for_prevalence(&self, value: f64) -> f64 {
        if value >= self.regional_resistance_thresholds[0] {
            self.regional_resistance_penalties[0]
        } else if value >= self.regional_resistance_thresholds[1] {
            self.regional_resistance_penalties[1]
        } else if value >= self.regional_resistance_thresholds[2] {
            self.regional_resistance_penalties[2]
        } else {
            1.0
        }
    }

    fn shared_stewardship_adjustment(
        &self,
        context: TreatmentSelectionContext,
        drug: usize,
        targeted: bool,
        empiric: bool,
    ) -> f64 {
        let flags = self.drug_flags[drug];
        let mut multiplier = 1.0f64;
        if flags & DRUG_AMINOGLYCOSIDE != 0 {
            let severe = context.has_sepsis
                || [4, 5, 6, 10]
                    .into_iter()
                    .any(|syndrome| context.active_syndromes.contains(syndrome));
            if !severe {
                multiplier *= 0.04;
            }
            if targeted
                && flags & DRUG_TOBRAMYCIN != 0
                && any_identified_have_flag(
                    context.identified_bacteria_mask,
                    &self.bacteria_flags,
                    BACTERIA_PSEUDOMONAS,
                )
            {
                multiplier *= 2.0;
            }
        }
        if flags & DRUG_RIFAMPICIN != 0
            && self.tb_bacteria.map_or(true, |tb| {
                context.identified_bacteria_mask & (1u64 << tb) == 0
            })
        {
            multiplier *= 0.01;
        }
        if flags & DRUG_CHLORAMPHENICOL != 0 {
            multiplier *= 0.02;
        }
        if flags & DRUG_METRONIDAZOLE != 0 && empiric {
            let anaerobe_syndrome = context.active_syndromes.contains(5);
            let identified_anaerobe = any_identified_have_flag(
                context.identified_bacteria_mask,
                &self.bacteria_flags,
                BACTERIA_ANAEROBE,
            );
            if !anaerobe_syndrome && !identified_anaerobe {
                multiplier *= 0.15;
            }
        }
        if flags & DRUG_GLYCOPEPTIDE != 0 && empiric {
            let gram_positive = [2, 4, 6, 9, 10]
                .into_iter()
                .any(|syndrome| context.active_syndromes.contains(syndrome));
            if !gram_positive {
                multiplier *= 0.05;
            }
            if !context.has_sepsis && !context.hospitalized {
                multiplier *= 0.2;
            }
        }
        multiplier
    }

    #[inline]
    pub(crate) fn initial_level_for_start(&self, drug: usize, identified: bool, draw: u64) -> f64 {
        let mut level = self.drug_initial_level[drug];
        if identified && unit_f64(draw) < self.double_dose_probability {
            level *= self.drug_double_dose_multiplier[drug];
        }
        level
    }

    #[inline]
    pub(crate) fn requires_parenteral_placement(
        &self,
        drug: usize,
        nonsevere_community: bool,
    ) -> bool {
        // One identity, with the oral formulation for uncomplicated community use.
        self.drug_flags[drug] & (DRUG_REQUIRES_HOSPITAL | DRUG_OPAT) != 0
            && !(nonsevere_community && DRUG_SHORT_NAMES[drug] == "cefuroxime")
    }

    #[inline]
    pub(crate) fn requires_hospital_management(&self, drug: usize) -> bool {
        self.drug_flags[drug] & DRUG_REQUIRES_HOSPITAL != 0
    }

    #[inline]
    pub(crate) fn opat_admission(&self, drug: usize, draw: u64) -> bool {
        self.drug_flags[drug] & DRUG_OPAT != 0
            && unit_f64(draw) < self.opat_admission_probability.clamp(0.0, 1.0)
    }

    #[inline]
    // Includes systemic fusidic acid, whose prescribing indications are
    // restricted even though the route is systemic.
    pub(crate) fn excluded_in_sepsis_or_bloodstream(&self, drug: usize) -> bool {
        self.drug_syndrome_restriction_masks[1..]
            .iter()
            .any(|mask| mask & drug_bit(drug) != 0)
    }

    #[inline]
    pub(crate) fn minimal_potency_threshold(&self) -> f64 {
        self.minimal_potency_threshold
    }

    #[inline]
    pub(crate) fn drug_failure_memory_days(&self) -> i32 {
        self.drug_failure_memory_days
    }

    #[inline]
    pub(crate) fn treatment_failure_enabled(&self) -> bool {
        self.treatment_failure_enabled
    }

    pub(crate) fn treatment_failure_assessment_day(&self, bacteria: usize, syndrome: u8) -> i32 {
        let mut day = self.treatment_failure_assessment_day.max(1);
        if matches!(syndrome, 3 | 4 | 5 | 6) {
            day = day.min(3).max(2);
        }
        if self.tb_bacteria == Some(bacteria as u8) {
            day = day.max(10);
        } else if self.helicobacter_pylori_bacteria == Some(bacteria as u8) || syndrome == 9 {
            day = day.max(6);
        }
        day
    }

    #[inline]
    pub(crate) fn treatment_failed(&self, initial_level: f64, current_level: f64) -> bool {
        current_level >= initial_level * self.treatment_failure_threshold
    }

    #[inline]
    pub(crate) fn no_second_line(&self, bacteria: usize, draw: u64) -> bool {
        unit_f64(draw)
            < self.bacteria_treatment_failure_no_second_line_probability[bacteria].clamp(0.0, 1.0)
    }

    #[inline]
    pub(crate) fn restart_window_enabled(&self) -> bool {
        self.restart_window_enabled
    }

    #[inline]
    pub(crate) fn restart_window_days(&self) -> i32 {
        self.restart_window_days
    }

    #[inline]
    pub(crate) fn restart_triggered(&self, current_level: f64, cessation_level: f64) -> bool {
        current_level > 0.1
            && (current_level >= cessation_level * self.restart_bacteria_level_threshold
                || current_level > 2.0)
    }

    #[inline]
    pub(crate) fn restart_returned(&self, draw: u64) -> bool {
        unit_f64(draw) < self.restart_window_probability.clamp(0.0, 1.0)
    }

    #[inline]
    pub(crate) fn drug_evaluation_days(&self) -> i32 {
        self.drug_evaluation_days
    }

    #[inline]
    pub(crate) fn response_multiplier(&self, standard: f64, draw: u64) -> f64 {
        if unit_f64(draw) < self.slow_clearance_probability {
            self.slow_clearance_multiplier
        } else {
            standard
        }
    }
}

/// Course-start treatment context retained until the current course stops.
/// Exact current-v1 `AntibioticUseContext` ordering is not exposed; this
/// compact enum is an internal semantic type used by B12/B20/B21.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub(crate) enum TreatmentUseContext {
    None,
    Empiric,
    Targeted,
    Prophylaxis,
    // Prophylaxis telemetry maps this unknown context to code 6. Keep its enum byte at 4.
    #[cfg(feature = "prophylaxis-pool-telemetry")]
    Other = 4,
    OtherNoActiveModelledInfection = 5,
    OtherActiveAsymptomaticModelledInfection,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct TreatmentExposure {
    pub record: u32,
    pub person: u32,
    pub drug: u8,
    pub level: f64,
    pub current_start_day: u32,
    pub last_start_day: u32,
    pub context: TreatmentUseContext,
}

impl TreatmentExposure {
    #[inline]
    pub(crate) fn is_current(self) -> bool {
        self.current_start_day != NO_DAY
    }
}

#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct TreatmentActivityExposure {
    pub level: f64,
    pub drug: u64,
}

const _: [(); 16] = [(); std::mem::size_of::<TreatmentActivityExposure>()];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum TreatmentStartOutcome {
    Started,
    Refreshed,
    AtCapacity,
}

/// Worker-owned sparse person-drug state.
///
/// Records remain linked to a person after a level reaches zero because the
/// original model retains per-drug treatment history. Only current or nonzero
/// records live in `active_records`, so daily decay and activity never visit
/// cold history.
pub(crate) struct TreatmentExposureStore {
    external: external::ExternalCourses,
    depot_days: std::collections::HashMap<u32, u32>,
    // Sparse oral vancomycin courses. The boolean records concurrent IV use.
    oral_vancomycin: std::collections::HashMap<usize, bool>,
    head_by_person: ArenaSlice<u32>,
    active_head_by_person: ArenaSlice<u32>,
    current_mask_by_person: ArenaSlice<u64>,
    active_mask_by_person: ArenaSlice<u64>,
    active_generation_by_person: ArenaSlice<u32>,
    active_position_by_person: ArenaSlice<u32>,
    activity_snapshot_locator_by_person: ArenaSlice<u32>,
    active_people: Vec<u32>,
    activity_snapshot_offsets: Vec<u32>,
    activity_snapshot_exposures: Vec<TreatmentActivityExposure>,
    activity_snapshot_dirty: bool,
    activity_snapshot_native_compatible: bool,
    suspended_by_person: ArenaSlice<u8>,
    current_position_by_person: ArenaSlice<u32>,
    current_people: Vec<u32>,
    current_people_with_multiple_drugs: usize,
    record_person: Vec<u32>,
    record_drug: Vec<u8>,
    record_level: Vec<f64>,
    record_current_start_day: Vec<u32>,
    record_last_start_day: Vec<u32>,
    /// Output-only course-start context. Absent outside a retained-output
    /// run so B12/B20/B21 add no resident state to output-disabled execution.
    record_context: Option<Vec<TreatmentUseContext>>,
    record_toxicity_reservoir: Vec<f64>,
    record_toxicity_anchor_day: Vec<u32>,
    record_toxicity_stop_day: Vec<u32>,
    record_next: Vec<u32>,
    record_active_person_next: Vec<u32>,
    record_active_person_previous: Vec<u32>,
    record_active_position: Vec<u32>,
    record_occupied: Vec<u8>,
    active_records: Vec<u32>,
    toxicity_avoid_mask_by_person: Vec<u64>,
    toxicity_avoid_expirations: BinaryHeap<Reverse<(u32, u32)>>,
    toxicity_avoidance_day: u32,
    toxicity_avoidance_days: Option<u32>,
    person_toxicity_total: ArenaSlice<f64>,
    person_toxicity_anchor_day: ArenaSlice<u32>,
    person_toxicity_hazard_snapshot: ArenaSlice<f64>,
    person_toxicity_snapshot_day: ArenaSlice<u32>,
    _person_arena: OwnerArena,
}

impl TreatmentExposureStore {
    pub(crate) fn new(people: usize) -> Self {
        let mut layout = OwnerArenaLayout::new();
        let head_by_person_offset = layout.add::<u32>(people);
        let active_head_by_person_offset = layout.add::<u32>(people);
        let current_mask_by_person_offset = layout.add::<u64>(people);
        let active_mask_by_person_offset = layout.add::<u64>(people);
        let active_generation_by_person_offset = layout.add::<u32>(people);
        let active_position_by_person_offset = layout.add::<u32>(people);
        let activity_snapshot_locator_by_person_offset = layout.add::<u32>(people);
        let suspended_by_person_offset = layout.add::<u8>(people);
        let current_position_by_person_offset = layout.add::<u32>(people);
        let person_toxicity_total_offset = layout.add::<f64>(people);
        let person_toxicity_anchor_day_offset = layout.add::<u32>(people);
        let person_toxicity_hazard_snapshot_offset = layout.add::<f64>(people);
        let person_toxicity_snapshot_day_offset = layout.add::<u32>(people);
        let person_arena = OwnerArena::new(layout.bytes());

        let mut head_by_person =
            unsafe { person_arena.slice::<u32>(head_by_person_offset, people) };
        let mut active_head_by_person =
            unsafe { person_arena.slice::<u32>(active_head_by_person_offset, people) };
        let current_mask_by_person =
            unsafe { person_arena.slice::<u64>(current_mask_by_person_offset, people) };
        let active_mask_by_person =
            unsafe { person_arena.slice::<u64>(active_mask_by_person_offset, people) };
        let active_generation_by_person =
            unsafe { person_arena.slice::<u32>(active_generation_by_person_offset, people) };
        let mut active_position_by_person =
            unsafe { person_arena.slice::<u32>(active_position_by_person_offset, people) };
        let activity_snapshot_locator_by_person = unsafe {
            person_arena.slice::<u32>(activity_snapshot_locator_by_person_offset, people)
        };
        let suspended_by_person =
            unsafe { person_arena.slice::<u8>(suspended_by_person_offset, people) };
        let mut current_position_by_person =
            unsafe { person_arena.slice::<u32>(current_position_by_person_offset, people) };
        let person_toxicity_total =
            unsafe { person_arena.slice::<f64>(person_toxicity_total_offset, people) };
        let mut person_toxicity_anchor_day =
            unsafe { person_arena.slice::<u32>(person_toxicity_anchor_day_offset, people) };
        let person_toxicity_hazard_snapshot =
            unsafe { person_arena.slice::<f64>(person_toxicity_hazard_snapshot_offset, people) };
        let mut person_toxicity_snapshot_day =
            unsafe { person_arena.slice::<u32>(person_toxicity_snapshot_day_offset, people) };

        head_by_person.fill(NO_RECORD);
        active_head_by_person.fill(NO_RECORD);
        active_position_by_person.fill(NO_POSITION);
        current_position_by_person.fill(NO_POSITION);
        person_toxicity_anchor_day.fill(NO_DAY);
        person_toxicity_snapshot_day.fill(NO_DAY);

        Self {
            external: external::ExternalCourses::default(),
            depot_days: Default::default(),
            oral_vancomycin: Default::default(),
            head_by_person,
            active_head_by_person,
            current_mask_by_person,
            active_mask_by_person,
            active_generation_by_person,
            active_position_by_person,
            activity_snapshot_locator_by_person,
            active_people: Vec::new(),
            activity_snapshot_offsets: vec![0],
            activity_snapshot_exposures: Vec::new(),
            activity_snapshot_dirty: true,
            activity_snapshot_native_compatible: true,
            suspended_by_person,
            current_position_by_person,
            current_people: Vec::new(),
            current_people_with_multiple_drugs: 0,
            record_person: Vec::new(),
            record_drug: Vec::new(),
            record_level: Vec::new(),
            record_current_start_day: Vec::new(),
            record_last_start_day: Vec::new(),
            record_context: None,
            record_toxicity_reservoir: Vec::new(),
            record_toxicity_anchor_day: Vec::new(),
            record_toxicity_stop_day: Vec::new(),
            record_next: Vec::new(),
            record_active_person_next: Vec::new(),
            record_active_person_previous: Vec::new(),
            record_active_position: Vec::new(),
            record_occupied: Vec::new(),
            active_records: Vec::new(),
            toxicity_avoid_mask_by_person: Vec::new(),
            toxicity_avoid_expirations: BinaryHeap::new(),
            toxicity_avoidance_day: NO_DAY,
            toxicity_avoidance_days: None,
            person_toxicity_total,
            person_toxicity_anchor_day,
            person_toxicity_hazard_snapshot,
            person_toxicity_snapshot_day,
            _person_arena: person_arena,
        }
    }

    #[inline]
    pub(crate) fn people(&self) -> usize {
        self.head_by_person.len()
    }

    #[inline]
    pub(crate) fn current_count(&self, person: usize) -> u8 {
        self.current_mask_by_person[person].count_ones() as u8
    }

    #[inline]
    pub(crate) fn current_mask(&self, person: usize) -> u64 {
        self.current_mask_by_person[person]
    }

    pub(crate) fn recently_used_mask(&self, person: usize, day: u64, memory_days: i32) -> u64 {
        if memory_days <= 0 {
            return 0;
        }
        let day = simulation_day(day);
        let mut mask = 0u64;
        let mut record = self.head_by_person[person];
        while record != NO_RECORD {
            let idx = record as usize;
            let start_day = self.record_last_start_day[idx];
            if start_day != NO_DAY && day >= start_day && day - start_day < memory_days as u32 {
                mask |= drug_bit(self.record_drug[idx] as usize);
            }
            record = self.record_next[idx];
        }
        mask
    }

    pub(crate) fn drug_used_since(&self, person: usize, start_day: u32) -> bool {
        self.records_for_person(person).any(|exposure| {
            exposure.last_start_day != NO_DAY && exposure.last_start_day >= start_day
        })
    }

    #[inline]
    pub(crate) fn on_any_current_drug(&self, person: usize) -> bool {
        self.current_mask_by_person[person] != 0
    }

    #[inline]
    pub(crate) fn has_current_drug(&self, person: usize, drug: usize) -> bool {
        self.current_mask_by_person[person] & drug_bit(drug) != 0
    }

    #[inline]
    pub(crate) fn active_record_count(&self) -> usize {
        self.active_records.len()
    }

    pub(crate) fn enable_context_tracking(&mut self) {
        assert!(
            self.record_context.is_none(),
            "v3 treatment output context tracking already enabled"
        );
        self.record_context = Some(vec![TreatmentUseContext::None; self.record_person.len()]);
    }

    pub(crate) fn disable_context_tracking(&mut self) -> usize {
        self.record_context.take().map_or(0, |contexts| {
            contexts.capacity() * std::mem::size_of::<TreatmentUseContext>()
        })
    }

    #[inline]
    pub(crate) fn context_tracking_enabled(&self) -> bool {
        self.record_context.is_some()
    }

    #[inline]
    pub(crate) fn current_people_count(&self) -> usize {
        self.current_people.len()
    }

    #[inline]
    pub(crate) fn current_people_with_multiple_drugs(&self) -> usize {
        self.current_people_with_multiple_drugs
    }

    #[inline]
    #[cfg(test)]
    pub(crate) fn history_record_count(&self) -> usize {
        self.record_occupied
            .iter()
            .map(|&value| value as usize)
            .sum()
    }

    pub(crate) fn start(
        &mut self,
        person: usize,
        drug: usize,
        day: u32,
        level: f64,
    ) -> TreatmentStartOutcome {
        self.start_with_context(person, drug, day, level, TreatmentUseContext::None)
    }

    pub(crate) fn start_with_context(
        &mut self,
        person: usize,
        drug: usize,
        day: u32,
        level: f64,
        context: TreatmentUseContext,
    ) -> TreatmentStartOutcome {
        assert!(person < self.people(), "v3 treatment person out of range");
        assert_eq!(
            self.suspended_by_person[person], 0,
            "v3 treatment started for suspended person"
        );
        assert!(
            drug < 64,
            "v3 treatment drug mask supports at most 64 drugs"
        );
        let bit = drug_bit(drug);
        let ordinary = self.ordinary_mask(person);
        if ordinary & bit != 0 {
            return TreatmentStartOutcome::Refreshed;
        }
        if ordinary.count_ones() >= MAX_CURRENT_DRUGS {
            return TreatmentStartOutcome::AtCapacity;
        }
        if self.has_current_drug(person, drug) {
            self.join_ordinary(person, drug, day, context);
            return TreatmentStartOutcome::Started;
        }
        self.start_physical(person, drug, day, level, context)
    }

    fn start_physical(
        &mut self,
        person: usize,
        drug: usize,
        day: u32,
        level: f64,
        context: TreatmentUseContext,
    ) -> TreatmentStartOutcome {
        let bit = drug_bit(drug);
        let previous_count = self.current_mask(person).count_ones();
        self.activity_snapshot_dirty = true;
        let record = self
            .find_record(person, drug)
            .unwrap_or_else(|| self.allocate_record(person, drug));
        let idx = record as usize;
        self.depot_days.remove(&record);
        self.record_level[idx] = level.max(0.0);
        self.record_current_start_day[idx] = day;
        self.record_last_start_day[idx] = day;
        if let Some(contexts) = self.record_context.as_mut() {
            contexts[idx] = context;
        }
        self.current_mask_by_person[person] |= bit;
        if previous_count == 1 {
            self.current_people_with_multiple_drugs += 1;
        }
        if self.current_mask_by_person[person] == bit {
            self.activate_current_person(person);
        }
        self.activate_record(record);
        TreatmentStartOutcome::Started
    }

    /// End ordinary prescribing. A shared exposure remains biologically active.
    pub(crate) fn stop(&mut self, person: usize, drug: usize) -> Option<TreatmentExposure> {
        if self.ordinary_mask(person) & drug_bit(drug) == 0 {
            return None;
        }
        if self.retain_external(person, drug) {
            return self.find_record(person, drug).map(|r| self.exposure(r));
        }
        self.stop_physical(person, drug)
    }

    fn stop_physical(&mut self, person: usize, drug: usize) -> Option<TreatmentExposure> {
        if !self.has_current_drug(person, drug) {
            return None;
        }
        let record = self.find_record(person, drug)?;
        self.activity_snapshot_dirty = true;
        let idx = record as usize;
        let exposure = self.exposure(record);
        // An oral course ending cannot leave a systemic vancomycin tail.
        if drug == super::cdi::VAN && self.oral_vancomycin.remove(&person) == Some(false) {
            self.record_level[idx] = 0.;
        }
        let previous_count = self.current_mask_by_person[person].count_ones();
        self.record_current_start_day[idx] = NO_DAY;
        if let Some(contexts) = self.record_context.as_mut() {
            contexts[idx] = TreatmentUseContext::None;
        }
        self.current_mask_by_person[person] &= !drug_bit(drug);
        if previous_count == 2 {
            self.current_people_with_multiple_drugs -= 1;
        }
        if self.current_mask_by_person[person] == 0 {
            self.deactivate_current_person(person);
        }
        if self.record_level[idx] < INFECTION_EPS {
            self.record_level[idx] = 0.0;
            self.deactivate_record(record);
        }
        Some(exposure)
    }

    pub(crate) fn begin_oral(&mut self, p: usize, shared: bool) {
        self.oral_vancomycin.entry(p).or_insert(shared);
    }
    pub(crate) fn has_oral(&self, p: usize) -> bool {
        self.oral_vancomycin.contains_key(&p)
    }
    pub(crate) fn oral_only(&self, p: usize) -> bool {
        self.oral_vancomycin.get(&p) == Some(&false)
    }
    pub(crate) fn join_iv(&mut self, p: usize) -> bool {
        self.oral_vancomycin
            .get_mut(&p)
            .is_some_and(|iv| !std::mem::replace(iv, true))
    }
    pub(crate) fn release_iv(&mut self, p: usize) {
        if let Some(iv) = self.oral_vancomycin.get_mut(&p) {
            *iv = false;
        }
    }
    pub(crate) fn release_shared_oral(&mut self, p: usize) -> bool {
        if self.oral_vancomycin.get(&p) == Some(&true) {
            self.oral_vancomycin.remove(&p);
            true
        } else {
            false
        }
    }
    // The GI drugs can act on CDI without granting systemic treatment or
    // systemic prophylaxis. Prevention uses the organism, before site sampling.
    #[inline]
    pub(crate) fn reaches_infection(&self, p: usize, b: usize, d: usize) -> bool {
        match d {
            super::cdi::VAN if b == super::cdi::CDI => self.has_oral(p),
            super::cdi::VAN => !self.oral_only(p),
            super::cdi::FID => b == super::cdi::CDI,
            _ => true,
        }
    }
    pub(crate) fn mark_depot(&mut self, p: usize, d: usize) {
        let r = self
            .find_record(p, d)
            .expect("depot dose requires a course");
        self.depot_days.insert(r, super::sti::DEPOT_DAYS - 1);
    }

    /// Applies the original phase ordering: all tracked levels decay, current
    /// courses refill to the configured initial level, and exhausted traces
    /// leave the active frontier while their history remains.
    pub(crate) fn decay_and_refill(&mut self, program: &TreatmentProgram) {
        self.activity_snapshot_dirty = true;
        let mut position = 0usize;
        while position < self.active_records.len() {
            let record = self.active_records[position];
            let idx = record as usize;
            let drug = self.record_drug[idx] as usize;
            let mut decay = program.drug_decay_factor_per_day[drug];
            if !self.depot_days.is_empty() && DRUG_SHORT_NAMES[drug] == "penicillin_g" {
                if let Some(left) = self.depot_days.get_mut(&record) {
                    decay = super::sti::DEPOT_DAILY_DECAY;
                    *left -= 1;
                    if *left == 0 {
                        self.depot_days.remove(&record);
                    }
                }
            }
            let decayed = self.record_level[idx] * decay;
            if self.record_current_start_day[idx] != NO_DAY {
                self.record_level[idx] = program.drug_initial_level[drug];
                position += 1;
            } else if decayed < INFECTION_EPS {
                self.record_level[idx] = 0.0;
                self.deactivate_record_at(position);
            } else {
                self.record_level[idx] = decayed;
                position += 1;
            }
        }
    }

    #[inline]
    pub(crate) fn records_for_person(&self, person: usize) -> TreatmentPersonRecords<'_> {
        TreatmentPersonRecords {
            store: self,
            next: self.head_by_person[person],
        }
    }

    #[inline]
    pub(crate) fn active_records_for_person(
        &self,
        person: usize,
    ) -> TreatmentActivePersonRecords<'_> {
        TreatmentActivePersonRecords {
            store: self,
            next: self.active_head_by_person[person],
        }
    }

    pub(crate) fn rebuild_activity_snapshot(&mut self) {
        self.activity_snapshot_offsets.clear();
        self.activity_snapshot_exposures.clear();
        self.activity_snapshot_native_compatible = true;
        self.activity_snapshot_offsets
            .reserve(self.active_people.len().saturating_add(1));
        self.activity_snapshot_exposures
            .reserve(self.active_records.len());
        self.activity_snapshot_offsets.push(0);

        for position in 0..self.active_people.len() {
            let person = self.active_people[position] as usize;
            let start = self.activity_snapshot_exposures.len();
            let mut record = self.active_head_by_person[person];
            while record != NO_RECORD {
                let idx = record as usize;
                self.activity_snapshot_exposures
                    .push(TreatmentActivityExposure {
                        level: self.record_level[idx],
                        drug: self.record_drug[idx] as u64,
                    });
                record = self.record_active_person_next[idx];
            }
            let end = self.activity_snapshot_exposures.len();
            let locator = encode_activity_snapshot_locator(start, end);
            self.activity_snapshot_native_compatible &=
                locator != ACTIVITY_SNAPSHOT_LOCATOR_FALLBACK;
            self.activity_snapshot_locator_by_person[person] = locator;
            self.activity_snapshot_offsets.push(
                end.try_into()
                    .expect("v3 treatment activity snapshot exceeds u32"),
            );
        }

        debug_assert_eq!(
            self.activity_snapshot_exposures.len(),
            self.active_records.len()
        );
        self.activity_snapshot_dirty = false;
    }

    /// Whether the activity snapshot reflects every treatment mutation so far.
    #[inline]
    pub(crate) fn activity_snapshot_is_current(&self) -> bool {
        !self.activity_snapshot_dirty
    }

    #[inline]
    pub(crate) fn activity_snapshot_locators(&self) -> &[u32] {
        debug_assert!(!self.activity_snapshot_dirty);
        self.activity_snapshot_locator_by_person.as_ref()
    }

    #[inline]
    pub(crate) fn activity_snapshot_exposures(&self) -> &[TreatmentActivityExposure] {
        debug_assert!(!self.activity_snapshot_dirty);
        self.activity_snapshot_exposures.as_slice()
    }

    #[inline]
    pub(crate) fn activity_snapshot_native_compatible(&self) -> bool {
        debug_assert!(!self.activity_snapshot_dirty);
        self.activity_snapshot_native_compatible
    }

    #[inline]
    pub(crate) fn current_masks(&self) -> &[u64] {
        self.current_mask_by_person.as_ref()
    }

    #[inline(always)]
    pub(crate) fn activity_exposures_for_person(
        &self,
        person: usize,
    ) -> &[TreatmentActivityExposure] {
        debug_assert!(
            !self.activity_snapshot_dirty,
            "v3 treatment activity snapshot read after mutation"
        );
        debug_assert!(person < self.people());
        // SAFETY: treatment readers always use shard-local people, and snapshot construction
        // initializes every active person's locator before the read-only phase begins.
        let locator = unsafe {
            *self
                .activity_snapshot_locator_by_person
                .get_unchecked(person)
        };
        if locator == 0 {
            return &[];
        }
        if locator == ACTIVITY_SNAPSHOT_LOCATOR_FALLBACK {
            return self.activity_exposures_for_person_fallback(person);
        }
        let start = (locator & ACTIVITY_SNAPSHOT_LOCATOR_START_MASK) as usize;
        let end = start + (locator >> ACTIVITY_SNAPSHOT_LOCATOR_LENGTH_SHIFT) as usize;
        debug_assert!(end <= self.activity_snapshot_exposures.len());
        // SAFETY: the locator is compiled from this immutable exposure plane and remains valid
        // until the next mutation/rebuild phase.
        unsafe { self.activity_snapshot_exposures.get_unchecked(start..end) }
    }

    #[cold]
    #[inline(never)]
    fn activity_exposures_for_person_fallback(
        &self,
        person: usize,
    ) -> &[TreatmentActivityExposure] {
        let position = self.active_position_by_person[person];
        debug_assert_ne!(position, NO_POSITION);
        let position = position as usize;
        let start = self.activity_snapshot_offsets[position] as usize;
        let end = self.activity_snapshot_offsets[position + 1] as usize;
        &self.activity_snapshot_exposures[start..end]
    }

    /// Whether some snapshot exposure of `person` is above `threshold`. While
    /// the snapshot is current, exactly the people
    /// `activity_people_over_level(threshold)` yields pass this test.
    #[inline(always)]
    pub(crate) fn activity_over_level(&self, person: usize, threshold: f64) -> bool {
        exposures_over_level(self.activity_exposures_for_person(person), threshold)
    }

    /// The snapshot's active people with an exposure above `threshold`, in
    /// active order. Valid only while the snapshot is current: a stale one no
    /// longer lines up with the active positions it is walked by.
    pub(crate) fn activity_people_over_level(
        &self,
        threshold: f64,
    ) -> impl Iterator<Item = u32> + '_ {
        debug_assert!(!self.activity_snapshot_dirty);
        self.active_people
            .iter()
            .copied()
            .enumerate()
            .filter_map(move |(position, person)| {
                let start = self.activity_snapshot_offsets[position] as usize;
                let end = self.activity_snapshot_offsets[position + 1] as usize;
                exposures_over_level(&self.activity_snapshot_exposures[start..end], threshold)
                    .then_some(person)
            })
    }

    #[inline]
    pub(crate) fn active_records(&self) -> impl Iterator<Item = TreatmentExposure> + '_ {
        self.active_records
            .iter()
            .copied()
            .map(|record| self.exposure(record))
    }

    #[inline]
    pub(crate) fn current_people(&self) -> &[u32] {
        &self.current_people
    }

    #[inline]
    pub(crate) fn active_mask(&self, person: usize) -> u64 {
        self.active_mask_by_person[person]
    }

    #[inline]
    pub(crate) fn active_people(&self) -> &[u32] {
        &self.active_people
    }

    #[inline]
    pub(crate) fn active_generation(&self, person: usize) -> u32 {
        self.active_generation_by_person[person]
    }

    /// Look-ahead for the `active_generation` read that stamps a new carriage
    /// pair's resistance context. A hint never faults and changes no
    /// architectural state; the address is formed without creating a reference.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn prefetch_active_generation(&self, person: usize) {
        debug_assert!(person < self.active_generation_by_person.len());
        #[cfg(target_arch = "x86_64")]
        // SAFETY: prefetch is a hint that performs no architectural access, and
        // `wrapping_add` forms the address without an in-bounds claim.
        unsafe {
            use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};

            _mm_prefetch(
                self.active_generation_by_person
                    .as_ptr()
                    .wrapping_add(person)
                    .cast(),
                _MM_HINT_T0,
            );
        }

        #[cfg(not(target_arch = "x86_64"))]
        let _ = person;
    }

    pub(crate) fn suspend_person(&mut self, person: usize) {
        self.forget_external(person);
        self.oral_vancomycin.remove(&person);
        if self.suspended_by_person[person] != 0 {
            return;
        }
        self.activity_snapshot_dirty = true;
        self.suspended_by_person[person] = 1;
        if self.current_position_by_person[person] != NO_POSITION
            && self.current_mask_by_person[person].count_ones() >= 2
        {
            self.current_people_with_multiple_drugs -= 1;
        }
        self.deactivate_current_person(person);
        let mut record = self.head_by_person[person];
        while record != NO_RECORD {
            let next = self.record_next[record as usize];
            self.deactivate_record(record);
            record = next;
        }
    }

    pub(crate) fn apply_toxicity_inputs<F, G>(
        &mut self,
        day: u64,
        program: &TreatmentProgram,
        mut add_disruption: F,
        mut note_toxicity_input: G,
    ) -> u64
    where
        F: FnMut(usize, f64),
        G: FnMut(usize),
    {
        let day = simulation_day(day);
        let uniform_decay = program.uniform_toxicity_decay_factor();
        let mut inputs = 0u64;
        for position in 0..self.active_records.len() {
            let record = self.active_records[position];
            let idx = record as usize;
            let person = self.record_person[idx] as usize;
            let drug = self.record_drug[idx] as usize;
            let level = self.record_level[idx];
            self.materialize_record_toxicity(record, day, program);
            if level > 0.0
                && drug != super::cdi::FID
                && !(drug == super::cdi::VAN && self.oral_only(person))
            {
                let input = level * program.toxicity_hazard_per_unit(drug);
                if input > 0.0 {
                    self.record_toxicity_reservoir[idx] += input;
                    if let Some(decay) = uniform_decay {
                        self.materialize_person_toxicity(person, day, decay);
                        self.person_toxicity_total[person] += input;
                    }
                    note_toxicity_input(person);
                    inputs += 1;
                }
            }
            if level > 0.1 {
                let mut amount = program.microbiome_disruption_input(drug);
                if drug == super::cdi::VAN && self.has_oral(person) {
                    let oral = amount * super::cdi::ORAL_WEIGHT
                        / super::cdi::disruption_weight("vancomycin");
                    amount = if self.oral_only(person) {
                        oral
                    } else {
                        oral + amount
                    };
                }
                add_disruption(person, amount);
            }
        }
        inputs
    }

    pub(crate) fn toxicity_hazard_at(
        &self,
        person: usize,
        day: u64,
        program: &TreatmentProgram,
    ) -> f64 {
        let day = simulation_day(day);
        if let Some(decay) = program.uniform_toxicity_decay_factor() {
            let anchor = self.person_toxicity_anchor_day[person];
            if anchor == NO_DAY {
                return 0.0;
            }
            debug_assert!(day >= anchor, "v3 toxicity time moved backwards");
            return self.person_toxicity_total[person]
                * decay_power(decay, day.saturating_sub(anchor));
        }

        let mut total = 0.0;
        let mut record = self.head_by_person[person];
        while record != NO_RECORD {
            let idx = record as usize;
            let anchor = self.record_toxicity_anchor_day[idx];
            if anchor != NO_DAY {
                debug_assert!(day >= anchor, "v3 toxicity time moved backwards");
                total += self.record_toxicity_reservoir[idx]
                    * decay_power(
                        program.toxicity_decay_factor(self.record_drug[idx] as usize),
                        day.saturating_sub(anchor),
                    );
            }
            record = self.record_next[idx];
        }
        total
    }

    pub(crate) fn snapshot_toxicity_hazard(&mut self, person: usize, day: u64, hazard: f64) {
        self.person_toxicity_hazard_snapshot[person] = hazard;
        self.person_toxicity_snapshot_day[person] = simulation_day(day);
    }

    pub(crate) fn toxicity_hazard_for_mortality(
        &self,
        person: usize,
        day: u64,
        program: &TreatmentProgram,
    ) -> f64 {
        if self.person_toxicity_snapshot_day[person] == simulation_day(day) {
            self.person_toxicity_hazard_snapshot[person]
        } else {
            self.toxicity_hazard_at(person, day, program)
        }
    }

    pub(crate) fn worst_current_toxicity(
        &mut self,
        person: usize,
        day: u64,
        program: &TreatmentProgram,
    ) -> Option<(u8, f64)> {
        let day = simulation_day(day);
        let mut worst = None;
        let mut record = self.head_by_person[person];
        while record != NO_RECORD {
            let idx = record as usize;
            let next = self.record_next[idx];
            if self.record_current_start_day[idx] != NO_DAY {
                self.materialize_record_toxicity(record, day, program);
                let drug = self.record_drug[idx];
                let reservoir = self.record_toxicity_reservoir[idx];
                if reservoir > 0.0
                    && !(drug as usize == super::cdi::VAN && self.oral_only(person))
                    && worst.is_none_or(|(worst_drug, worst_reservoir)| {
                        reservoir > worst_reservoir
                            || (reservoir == worst_reservoir && drug < worst_drug)
                    })
                {
                    worst = Some((drug, reservoir));
                }
            }
            record = next;
        }
        worst
    }

    pub(crate) fn stop_for_toxicity(
        &mut self,
        person: usize,
        drug: usize,
        day: u64,
        program: &TreatmentProgram,
    ) -> Option<TreatmentExposure> {
        let day = simulation_day(day);
        let record = self.find_record(person, drug)?;
        let avoidance_days = program.toxicity_discontinuation_avoidance_days();
        self.advance_toxicity_avoidance(day as u64, avoidance_days);
        self.materialize_record_toxicity(record, day, program);
        let reservoir = self.record_toxicity_reservoir[record as usize];
        if let Some(decay) = program.uniform_toxicity_decay_factor() {
            self.materialize_person_toxicity(person, day, decay);
            self.person_toxicity_total[person] =
                (self.person_toxicity_total[person] - reservoir).max(0.0);
        }
        self.record_toxicity_reservoir[record as usize] = 0.0;
        self.record_toxicity_anchor_day[record as usize] = day;
        self.record_toxicity_stop_day[record as usize] = day;
        if avoidance_days > 0 {
            if self.toxicity_avoid_mask_by_person.is_empty() {
                self.toxicity_avoid_mask_by_person.resize(self.people(), 0);
            }
            self.toxicity_avoid_mask_by_person[person] |= drug_bit(drug);
            if let Some(expiration_day) = day.checked_add(avoidance_days as u32) {
                self.toxicity_avoid_expirations
                    .push(Reverse((expiration_day, record)));
            }
        }
        self.cancel_external(person, drug);
        self.stop_physical(person, drug)
    }

    pub(crate) fn advance_toxicity_avoidance(&mut self, day: u64, days: i32) {
        let day = simulation_day(day);
        let days = days.max(0) as u32;
        if let Some(configured_days) = self.toxicity_avoidance_days {
            assert_eq!(
                configured_days, days,
                "v3 toxicity avoidance duration changed during a run"
            );
        } else {
            self.toxicity_avoidance_days = Some(days);
        }
        if self.toxicity_avoidance_day != NO_DAY {
            assert!(
                day >= self.toxicity_avoidance_day,
                "v3 toxicity avoidance time moved backwards"
            );
        }
        while let Some(&Reverse((expiration_day, record))) = self.toxicity_avoid_expirations.peek()
        {
            if expiration_day > day {
                break;
            }
            self.toxicity_avoid_expirations.pop();
            let idx = record as usize;
            let stop_day = self.record_toxicity_stop_day[idx];
            if stop_day != NO_DAY && stop_day.checked_add(days) == Some(expiration_day) {
                let person = self.record_person[idx] as usize;
                self.toxicity_avoid_mask_by_person[person] &=
                    !drug_bit(self.record_drug[idx] as usize);
            }
        }
        self.toxicity_avoidance_day = day;
    }

    #[inline(always)]
    pub(crate) fn toxicity_avoid_mask(&self, person: usize) -> u64 {
        if self.toxicity_avoid_mask_by_person.is_empty() {
            0
        } else {
            self.toxicity_avoid_mask_by_person[person]
        }
    }

    #[inline]
    fn exposure(&self, record: u32) -> TreatmentExposure {
        let idx = record as usize;
        TreatmentExposure {
            record,
            person: self.record_person[idx],
            drug: self.record_drug[idx],
            level: self.record_level[idx],
            current_start_day: self.record_current_start_day[idx],
            last_start_day: self.record_last_start_day[idx],
            context: self
                .record_context
                .as_ref()
                .map_or(TreatmentUseContext::None, |contexts| contexts[idx]),
        }
    }

    fn find_record(&self, person: usize, drug: usize) -> Option<u32> {
        let mut record = self.head_by_person[person];
        while record != NO_RECORD {
            let idx = record as usize;
            if self.record_drug[idx] as usize == drug {
                return Some(record);
            }
            record = self.record_next[idx];
        }
        None
    }

    fn allocate_record(&mut self, person: usize, drug: usize) -> u32 {
        let record = next_record_id(self.record_person.len());
        self.record_person.push(0);
        self.record_drug.push(0);
        self.record_level.push(0.0);
        self.record_current_start_day.push(NO_DAY);
        self.record_last_start_day.push(NO_DAY);
        if let Some(contexts) = self.record_context.as_mut() {
            contexts.push(TreatmentUseContext::None);
        }
        self.record_toxicity_reservoir.push(0.0);
        self.record_toxicity_anchor_day.push(NO_DAY);
        self.record_toxicity_stop_day.push(NO_DAY);
        self.record_next.push(NO_RECORD);
        self.record_active_person_next.push(NO_RECORD);
        self.record_active_person_previous.push(NO_RECORD);
        self.record_active_position.push(NO_POSITION);
        self.record_occupied.push(0);
        let idx = record as usize;
        debug_assert_eq!(self.record_occupied[idx], 0);
        self.record_person[idx] = person as u32;
        self.record_drug[idx] = drug as u8;
        self.record_level[idx] = 0.0;
        self.record_current_start_day[idx] = NO_DAY;
        self.record_last_start_day[idx] = NO_DAY;
        if let Some(contexts) = self.record_context.as_mut() {
            contexts[idx] = TreatmentUseContext::None;
        }
        self.record_toxicity_reservoir[idx] = 0.0;
        self.record_toxicity_anchor_day[idx] = NO_DAY;
        self.record_toxicity_stop_day[idx] = NO_DAY;
        self.record_next[idx] = self.head_by_person[person];
        self.record_active_person_next[idx] = NO_RECORD;
        self.record_active_person_previous[idx] = NO_RECORD;
        self.record_active_position[idx] = NO_POSITION;
        self.record_occupied[idx] = 1;
        self.head_by_person[person] = record;
        record
    }

    fn activate_record(&mut self, record: u32) {
        let idx = record as usize;
        if self.record_active_position[idx] != NO_POSITION {
            return;
        }
        self.activity_snapshot_dirty = true;
        self.link_active_person_record(record);
        self.record_active_position[idx] = self
            .active_records
            .len()
            .try_into()
            .expect("v3 active treatment frontier exceeds u32");
        self.active_records.push(record);
        let person = self.record_person[idx] as usize;
        let bit = drug_bit(self.record_drug[idx] as usize);
        debug_assert_eq!(self.active_mask_by_person[person] & bit, 0);
        if self.active_mask_by_person[person] == 0 {
            self.activate_active_person(person);
        }
        self.active_mask_by_person[person] |= bit;
        self.active_generation_by_person[person] =
            self.active_generation_by_person[person].wrapping_add(1);
    }

    fn link_active_person_record(&mut self, record: u32) {
        let idx = record as usize;
        let person = self.record_person[idx] as usize;
        let mut previous = NO_RECORD;
        let mut next = self.active_head_by_person[person];
        while next != NO_RECORD && next > record {
            previous = next;
            next = self.record_active_person_next[next as usize];
        }
        debug_assert_ne!(next, record);
        self.record_active_person_previous[idx] = previous;
        self.record_active_person_next[idx] = next;
        if previous == NO_RECORD {
            self.active_head_by_person[person] = record;
        } else {
            self.record_active_person_next[previous as usize] = record;
        }
        if next != NO_RECORD {
            self.record_active_person_previous[next as usize] = record;
        }
    }

    fn unlink_active_person_record(&mut self, record: u32) {
        let idx = record as usize;
        let person = self.record_person[idx] as usize;
        let previous = self.record_active_person_previous[idx];
        let next = self.record_active_person_next[idx];
        if previous == NO_RECORD {
            debug_assert_eq!(self.active_head_by_person[person], record);
            self.active_head_by_person[person] = next;
        } else {
            self.record_active_person_next[previous as usize] = next;
        }
        if next != NO_RECORD {
            self.record_active_person_previous[next as usize] = previous;
        }
        self.record_active_person_previous[idx] = NO_RECORD;
        self.record_active_person_next[idx] = NO_RECORD;
    }

    fn activate_current_person(&mut self, person: usize) {
        debug_assert_eq!(self.current_position_by_person[person], NO_POSITION);
        self.current_position_by_person[person] = self
            .current_people
            .len()
            .try_into()
            .expect("v3 current treatment people exceed u32");
        self.current_people.push(person as u32);
    }

    fn deactivate_current_person(&mut self, person: usize) {
        let position = self.current_position_by_person[person];
        if position == NO_POSITION {
            return;
        }
        let position = position as usize;
        self.current_people.swap_remove(position);
        self.current_position_by_person[person] = NO_POSITION;
        if position < self.current_people.len() {
            let moved = self.current_people[position] as usize;
            self.current_position_by_person[moved] = position as u32;
        }
    }

    fn activate_active_person(&mut self, person: usize) {
        debug_assert_eq!(self.active_position_by_person[person], NO_POSITION);
        debug_assert_eq!(self.activity_snapshot_locator_by_person[person], 0);
        self.active_position_by_person[person] = self
            .active_people
            .len()
            .try_into()
            .expect("v3 active treatment people exceed u32");
        self.active_people.push(person as u32);
    }

    fn deactivate_active_person(&mut self, person: usize) {
        let position = self.active_position_by_person[person];
        assert_ne!(position, NO_POSITION);
        let position = position as usize;
        self.active_people.swap_remove(position);
        self.active_position_by_person[person] = NO_POSITION;
        self.activity_snapshot_locator_by_person[person] = 0;
        if position < self.active_people.len() {
            let moved = self.active_people[position] as usize;
            self.active_position_by_person[moved] = position as u32;
        }
    }

    fn materialize_record_toxicity(&mut self, record: u32, day: u32, program: &TreatmentProgram) {
        let idx = record as usize;
        let anchor = self.record_toxicity_anchor_day[idx];
        if anchor != NO_DAY {
            debug_assert!(day >= anchor, "v3 toxicity time moved backwards");
            self.record_toxicity_reservoir[idx] *= decay_power(
                program.toxicity_decay_factor(self.record_drug[idx] as usize),
                day.saturating_sub(anchor),
            );
        }
        self.record_toxicity_anchor_day[idx] = day;
    }

    fn materialize_person_toxicity(&mut self, person: usize, day: u32, decay: f64) {
        let anchor = self.person_toxicity_anchor_day[person];
        if anchor != NO_DAY {
            debug_assert!(day >= anchor, "v3 toxicity time moved backwards");
            self.person_toxicity_total[person] *= decay_power(decay, day.saturating_sub(anchor));
        }
        self.person_toxicity_anchor_day[person] = day;
    }

    fn deactivate_record(&mut self, record: u32) {
        let position = self.record_active_position[record as usize];
        if position != NO_POSITION {
            self.deactivate_record_at(position as usize);
        }
    }

    fn deactivate_record_at(&mut self, position: usize) {
        if !self.depot_days.is_empty() {
            self.depot_days.remove(&self.active_records[position]);
        }
        self.activity_snapshot_dirty = true;
        let removed = self.active_records.swap_remove(position);
        let removed_idx = removed as usize;
        self.unlink_active_person_record(removed);
        self.record_active_position[removed_idx] = NO_POSITION;
        let person = self.record_person[removed_idx] as usize;
        let bit = drug_bit(self.record_drug[removed_idx] as usize);
        debug_assert_ne!(self.active_mask_by_person[person] & bit, 0);
        self.active_mask_by_person[person] &= !bit;
        if self.active_mask_by_person[person] == 0 {
            self.deactivate_active_person(person);
        }
        self.active_generation_by_person[person] =
            self.active_generation_by_person[person].wrapping_add(1);
        if position < self.active_records.len() {
            let moved = self.active_records[position];
            self.record_active_position[moved as usize] = position as u32;
        }
    }

    pub(crate) fn assert_invariants(&self) {
        let mut reachable = vec![0u8; self.record_person.len()];
        let mut expected_masks = vec![0u64; self.people()];
        let mut expected_active_masks = vec![0u64; self.people()];
        for person in 0..self.people() {
            let mut record = self.head_by_person[person];
            let mut active_record = self.active_head_by_person[person];
            let mut active_previous = NO_RECORD;
            let mut seen_drugs = 0u64;
            while record != NO_RECORD {
                let idx = record as usize;
                assert_eq!(self.record_occupied[idx], 1);
                assert_eq!(self.record_person[idx] as usize, person);
                assert_eq!(reachable[idx], 0);
                reachable[idx] = 1;
                let bit = drug_bit(self.record_drug[idx] as usize);
                assert_eq!(seen_drugs & bit, 0);
                seen_drugs |= bit;
                if self.record_current_start_day[idx] != NO_DAY {
                    expected_masks[person] |= bit;
                }
                let should_be_active = self.suspended_by_person[person] == 0
                    && (self.record_current_start_day[idx] != NO_DAY
                        || self.record_level[idx] >= INFECTION_EPS);
                if should_be_active {
                    expected_active_masks[person] |= bit;
                    assert_eq!(active_record, record);
                    assert_eq!(self.record_active_person_previous[idx], active_previous);
                    active_previous = record;
                    active_record = self.record_active_person_next[idx];
                } else {
                    assert_eq!(self.record_active_person_previous[idx], NO_RECORD);
                    assert_eq!(self.record_active_person_next[idx], NO_RECORD);
                }
                assert_eq!(
                    self.record_active_position[idx] != NO_POSITION,
                    should_be_active
                );
                record = self.record_next[idx];
            }
            assert_eq!(active_record, NO_RECORD);
            assert!(self.ordinary_mask(person).count_ones() <= MAX_CURRENT_DRUGS);
            assert_eq!(
                expected_masks[person],
                self.ordinary_mask(person)
                    | self
                        .external_masks(person)
                        .into_iter()
                        .fold(0, |a, b| a | b)
            );
        }
        assert_eq!(
            expected_masks.as_slice(),
            self.current_mask_by_person.as_ref()
        );
        assert_eq!(
            expected_active_masks.as_slice(),
            self.active_mask_by_person.as_ref()
        );
        if self.toxicity_avoid_mask_by_person.is_empty() {
            assert!(self.toxicity_avoid_expirations.is_empty());
        } else {
            assert_eq!(self.toxicity_avoid_mask_by_person.len(), self.people());
            let day = self.toxicity_avoidance_day;
            let days = self
                .toxicity_avoidance_days
                .expect("v3 toxicity avoidance mask missing duration");
            let mut expected_toxicity_avoid_masks = vec![0u64; self.people()];
            for idx in 0..self.record_person.len() {
                let stop_day = self.record_toxicity_stop_day[idx];
                if stop_day != NO_DAY && day >= stop_day && day - stop_day < days {
                    expected_toxicity_avoid_masks[self.record_person[idx] as usize] |=
                        drug_bit(self.record_drug[idx] as usize);
                }
            }
            assert_eq!(
                expected_toxicity_avoid_masks,
                self.toxicity_avoid_mask_by_person
            );
        }
        let mut expected_active_people = vec![0u8; self.people()];
        for (position, &person) in self.active_people.iter().enumerate() {
            let person = person as usize;
            assert_ne!(self.active_mask_by_person[person], 0);
            assert_eq!(self.active_position_by_person[person] as usize, position);
            assert_eq!(expected_active_people[person], 0);
            expected_active_people[person] = 1;
        }
        for (person, &mask) in self.active_mask_by_person.iter().enumerate() {
            assert_eq!(expected_active_people[person], u8::from(mask != 0));
            assert_eq!(
                self.active_position_by_person[person] != NO_POSITION,
                mask != 0
            );
        }
        let mut expected_current_people = vec![0u8; self.people()];
        for (position, &person) in self.current_people.iter().enumerate() {
            let person = person as usize;
            assert_eq!(self.suspended_by_person[person], 0);
            assert_ne!(self.current_mask_by_person[person], 0);
            assert_eq!(self.current_position_by_person[person] as usize, position);
            assert_eq!(expected_current_people[person], 0);
            expected_current_people[person] = 1;
        }
        for (person, &mask) in self.current_mask_by_person.iter().enumerate() {
            assert_eq!(
                expected_current_people[person],
                u8::from(mask != 0 && self.suspended_by_person[person] == 0)
            );
        }
        let expected_multiple = self
            .current_mask_by_person
            .iter()
            .zip(self.suspended_by_person.iter())
            .filter(|&(mask, suspended)| mask.count_ones() >= 2 && *suspended == 0)
            .count();
        assert_eq!(self.current_people_with_multiple_drugs, expected_multiple);
        for (record, &occupied) in self.record_occupied.iter().enumerate() {
            assert_eq!(reachable[record], occupied);
        }
        for (position, &record) in self.active_records.iter().enumerate() {
            assert_eq!(
                self.record_active_position[record as usize] as usize,
                position
            );
        }
        if !self.activity_snapshot_dirty {
            assert_eq!(
                self.activity_snapshot_offsets.len(),
                self.active_people.len() + 1
            );
            assert_eq!(
                self.activity_snapshot_exposures.len(),
                self.active_records.len()
            );
            for (position, &person) in self.active_people.iter().enumerate() {
                let start = self.activity_snapshot_offsets[position] as usize;
                let end = self.activity_snapshot_offsets[position + 1] as usize;
                let locator = self.activity_snapshot_locator_by_person[person as usize];
                if locator != ACTIVITY_SNAPSHOT_LOCATOR_FALLBACK {
                    assert_eq!(
                        (locator & ACTIVITY_SNAPSHOT_LOCATOR_START_MASK) as usize,
                        start
                    );
                    assert_eq!(
                        (locator >> ACTIVITY_SNAPSHOT_LOCATOR_LENGTH_SHIFT) as usize,
                        end - start
                    );
                }
                let mut record = self.active_head_by_person[person as usize];
                for exposure in &self.activity_snapshot_exposures[start..end] {
                    assert_ne!(record, NO_RECORD);
                    let idx = record as usize;
                    assert_eq!(exposure.level, self.record_level[idx]);
                    assert_eq!(exposure.drug as u8, self.record_drug[idx]);
                    record = self.record_active_person_next[idx];
                }
                assert_eq!(record, NO_RECORD);
            }
            for (person, &locator) in self.activity_snapshot_locator_by_person.iter().enumerate() {
                assert_eq!(locator != 0, self.active_mask_by_person[person] != 0);
            }
        }
    }
}

/// The one comparison behind every activity-over-level predicate.
#[inline(always)]
fn exposures_over_level(exposures: &[TreatmentActivityExposure], threshold: f64) -> bool {
    exposures.iter().any(|exposure| exposure.level > threshold)
}

#[inline]
fn encode_activity_snapshot_locator(start: usize, end: usize) -> u32 {
    debug_assert!(end > start);
    let length = end - start;
    if start <= ACTIVITY_SNAPSHOT_LOCATOR_START_MASK as usize && length < u8::MAX as usize {
        ((length as u32) << ACTIVITY_SNAPSHOT_LOCATOR_LENGTH_SHIFT) | start as u32
    } else {
        ACTIVITY_SNAPSHOT_LOCATOR_FALLBACK
    }
}

/// `NO_RECORD` ends every record list, so it can never be a record's own ID.
fn next_record_id(records: usize) -> u32 {
    assert!(
        records < NO_RECORD as usize,
        "one worker has used all {records} treatment record IDs. Use more workers."
    );
    records as u32
}

pub(crate) struct TreatmentPersonRecords<'a> {
    store: &'a TreatmentExposureStore,
    next: u32,
}

impl Iterator for TreatmentPersonRecords<'_> {
    type Item = TreatmentExposure;

    fn next(&mut self) -> Option<Self::Item> {
        if self.next == NO_RECORD {
            return None;
        }
        let record = self.next;
        self.next = self.store.record_next[record as usize];
        Some(self.store.exposure(record))
    }
}

pub(crate) struct TreatmentActivePersonRecords<'a> {
    store: &'a TreatmentExposureStore,
    next: u32,
}

impl Iterator for TreatmentActivePersonRecords<'_> {
    type Item = TreatmentExposure;

    #[inline(always)]
    fn next(&mut self) -> Option<Self::Item> {
        if self.next == NO_RECORD {
            return None;
        }
        let record = self.next;
        self.next = self.store.record_active_person_next[record as usize];
        Some(self.store.exposure(record))
    }
}

struct TreatmentInitiationStratum {
    key: u32,
    people: Vec<u32>,
}

#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct TreatmentCandidateGenerationReport {
    pub strata_visited: u64,
    pub eligible_people: u64,
    pub candidates: u64,
}

/// Maintains exact-equal initiation hazards in O(1)-updatable strata. A day
/// samples geometric gaps inside each stratum, which is distributionally the
/// same as one independent Bernoulli trial per member without visiting every
/// failure.
pub(crate) struct TreatmentInitiationIndex {
    global_start: usize,
    key_by_person: Vec<u32>,
    position_by_person: Vec<u32>,
    active_by_person: Vec<u8>,
    stratum_by_key: Vec<u32>,
    strata: Vec<TreatmentInitiationStratum>,
}

impl TreatmentInitiationIndex {
    pub(crate) fn new(global_start: usize, contexts: &[TreatmentInitiationContext]) -> Self {
        let mut index = Self {
            global_start,
            key_by_person: vec![0; contexts.len()],
            position_by_person: vec![NO_POSITION; contexts.len()],
            active_by_person: vec![1; contexts.len()],
            stratum_by_key: vec![NO_STRATUM; CONTEXT_KEY_SPACE],
            strata: Vec::new(),
        };
        for (person, &context) in contexts.iter().enumerate() {
            let key = context.key();
            index.key_by_person[person] = key;
            index.add(person, key);
        }
        index
    }

    pub(crate) fn update_context(
        &mut self,
        person: usize,
        context: TreatmentInitiationContext,
    ) -> bool {
        let next_key = context.key();
        let current_key = self.key_by_person[person];
        if current_key == next_key {
            return false;
        }
        if self.active_by_person[person] != 0 {
            self.remove(person, current_key);
        }
        self.key_by_person[person] = next_key;
        if self.active_by_person[person] != 0 {
            self.add(person, next_key);
        }
        true
    }

    pub(crate) fn remove_person(&mut self, person: usize) {
        if self.active_by_person[person] == 0 {
            return;
        }
        self.remove(person, self.key_by_person[person]);
        self.active_by_person[person] = 0;
    }

    pub(crate) fn activate_person(&mut self, person: usize, context: TreatmentInitiationContext) {
        debug_assert_eq!(self.active_by_person[person], 0);
        let key = context.key();
        self.key_by_person[person] = key;
        self.active_by_person[person] = 1;
        self.add(person, key);
    }

    pub(crate) fn generate_candidates(
        &self,
        program: &TreatmentProgram,
        timestep: u64,
        seed: u64,
        available_drug_masks: &[u64; TREATMENT_AVAILABILITY_REGION_COUNT],
        candidates: &mut Vec<u32>,
    ) -> TreatmentCandidateGenerationReport {
        candidates.clear();
        #[cfg(not(feature = "r8-05-formulary-telemetry"))]
        if available_drug_masks.iter().all(|&mask| mask == 0) {
            return TreatmentCandidateGenerationReport::default();
        }
        let mut report = TreatmentCandidateGenerationReport::default();
        for stratum in &self.strata {
            if stratum.people.is_empty() {
                continue;
            }
            let context = TreatmentInitiationContext::from_key(stratum.key);
            if context.current_drug_count >= MAX_CURRENT_DRUGS as u8 {
                continue;
            }
            let available_drugs =
                available_drug_masks[context.availability_region as usize].count_ones() as usize;
            #[cfg(feature = "r8-05-formulary-telemetry")]
            let telemetry_stratum = formulary_stratum(available_drugs);
            #[cfg(feature = "r8-05-formulary-telemetry")]
            {
                add_formulary_counter(
                    &FORMULARY_TELEMETRY.routine_exposures,
                    telemetry_stratum,
                    stratum.people.len() as u64,
                );
            }
            let probability = program.initiation_probability(context, available_drugs);
            if probability <= 0.0 {
                continue;
            }
            report.strata_visited += 1;
            report.eligible_people += stratum.people.len() as u64;
            #[cfg(feature = "r8-05-formulary-telemetry")]
            let candidates_before = candidates.len();
            let mut draw = splitmix64(
                seed ^ timestep.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ (self.global_start as u64).rotate_left(23)
                    ^ (stratum.key as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ 0xA409_3822_299F_31D0,
            );
            #[cfg(feature = "r8-05-formulary-telemetry")]
            let first_draw = draw;
            let mut position = geometric_failures(draw, probability);
            while position < stratum.people.len() {
                candidates.push(stratum.people[position]);
                draw = splitmix64(draw);
                position = position
                    .saturating_add(1)
                    .saturating_add(geometric_failures(draw, probability));
            }
            #[cfg(feature = "r8-05-formulary-telemetry")]
            {
                add_formulary_counter(
                    &FORMULARY_TELEMETRY.accepted_draws,
                    telemetry_stratum,
                    (candidates.len() - candidates_before) as u64,
                );
                let old_probability =
                    program.old_formulary_law_initiation_probability(context, available_drugs);
                let mut old_position = geometric_failures(first_draw, old_probability);
                let mut old_accepted = 0u64;
                let mut old_draw = first_draw;
                while old_position < stratum.people.len() {
                    old_accepted += 1;
                    old_draw = splitmix64(old_draw);
                    old_position = old_position
                        .saturating_add(1)
                        .saturating_add(geometric_failures(old_draw, old_probability));
                }
                add_formulary_counter(
                    &FORMULARY_TELEMETRY.old_law_accepted_draws,
                    telemetry_stratum,
                    old_accepted,
                );
            }
        }
        report.candidates = candidates.len() as u64;
        report
    }

    fn add(&mut self, person: usize, key: u32) {
        let stratum = self.stratum_for_key(key);
        self.position_by_person[person] = self.strata[stratum]
            .people
            .len()
            .try_into()
            .expect("v3 treatment stratum exceeds u32");
        self.strata[stratum].people.push(person as u32);
    }

    fn remove(&mut self, person: usize, key: u32) {
        let stratum = self.stratum_by_key[key as usize] as usize;
        let position = self.position_by_person[person] as usize;
        self.strata[stratum].people.swap_remove(position);
        if position < self.strata[stratum].people.len() {
            let moved = self.strata[stratum].people[position] as usize;
            self.position_by_person[moved] = position as u32;
        }
        self.position_by_person[person] = NO_POSITION;
    }

    fn stratum_for_key(&mut self, key: u32) -> usize {
        let existing = self.stratum_by_key[key as usize];
        if existing != NO_STRATUM {
            return existing as usize;
        }
        let stratum: u32 = self
            .strata
            .len()
            .try_into()
            .expect("v3 treatment stratum index overflow");
        self.strata.push(TreatmentInitiationStratum {
            key,
            people: Vec::new(),
        });
        self.stratum_by_key[key as usize] = stratum;
        stratum as usize
    }

    pub(crate) fn assert_invariants(&self) {
        let mut seen = vec![0u8; self.key_by_person.len()];
        for (stratum_idx, stratum) in self.strata.iter().enumerate() {
            assert_eq!(
                self.stratum_by_key[stratum.key as usize] as usize,
                stratum_idx
            );
            for (position, &person_u32) in stratum.people.iter().enumerate() {
                let person = person_u32 as usize;
                assert_eq!(self.active_by_person[person], 1);
                assert_eq!(self.key_by_person[person], stratum.key);
                assert_eq!(self.position_by_person[person] as usize, position);
                assert_eq!(seen[person], 0);
                seen[person] = 1;
            }
        }
        for (person, value) in seen.into_iter().enumerate() {
            assert_eq!(value, self.active_by_person[person]);
        }
    }
}

#[inline(always)]
fn drug_bit(drug: usize) -> u64 {
    1u64 << drug
}

fn any_identified_have_flag(mask: u64, flags: &[u16], flag: u16) -> bool {
    let mut mask = mask;
    while mask != 0 {
        let bacteria = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        if flags[bacteria] & flag != 0 {
            return true;
        }
    }
    false
}

fn all_identified_have_flag(mask: u64, flags: &[u16], flag: u16) -> bool {
    if mask == 0 {
        return false;
    }
    let mut mask = mask;
    while mask != 0 {
        let bacteria = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        if flags[bacteria] & flag == 0 {
            return false;
        }
    }
    true
}

#[inline]
fn severe_hospital_context(context: TreatmentSelectionContext) -> bool {
    context.hospitalized
        && (context.has_sepsis
            || [3, 4, 5, 6, 10]
                .into_iter()
                .any(|syndrome| context.active_syndromes.contains(syndrome)))
}

#[inline]
fn severe_hospital_gram_negative_context(context: TreatmentSelectionContext) -> bool {
    if !severe_hospital_context(context) {
        return false;
    }
    if context.identified_bacteria_mask == 0 {
        return true;
    }

    let mut identified = context.identified_bacteria_mask;
    while identified != 0 {
        let bacteria = identified.trailing_zeros() as usize;
        identified &= identified - 1;
        if matches!(
            BACTERIA_LIST[bacteria],
            "escherichia_coli"
                | "klebsiella_pneumoniae"
                | "enterobacter_spp."
                | "enterobacter_cloacae"
                | "citrobacter_spp."
                | "serratia_spp."
                | "morganella_spp."
                | "proteus_spp."
                | "pseudomonas_aeruginosa"
                | "acinetobacter_baumannii"
                | "burkholderia_cepacia_complex"
        ) {
            return true;
        }
    }
    false
}

#[inline]
fn era_schedule_value(
    base: f64,
    offsets: &[u32],
    cutoff_years: &[f64],
    values: &[f64],
    flat_index: usize,
    timestep: u64,
) -> f64 {
    let start = offsets[flat_index] as usize;
    let end = offsets[flat_index + 1] as usize;
    if start == end {
        return base;
    }
    let simulation_year = 1930.0 + timestep as f64 / 365.0;
    for entry in start..end {
        if simulation_year < cutoff_years[entry] {
            return values[entry];
        }
    }
    base
}

#[inline(always)]
fn logistic(log_odds: f64) -> f64 {
    if log_odds >= 0.0 {
        1.0 / (1.0 + (-log_odds).exp())
    } else {
        let odds = log_odds.exp();
        odds / (1.0 + odds)
    }
}

#[cfg(test)]
#[inline(always)]
fn decay_factor(half_life_days: f64) -> f64 {
    if half_life_days <= 0.0 || !half_life_days.is_finite() {
        0.0
    } else {
        (-std::f64::consts::LN_2 / half_life_days).exp()
    }
}

#[inline(always)]
fn current_v1_fast_decay_factor(half_life_days: f64) -> f64 {
    if half_life_days <= 0.0 || !half_life_days.is_finite() {
        0.0
    } else {
        // Current v1's decay laws narrow the exponent to f32 for fast_math
        // and widen the approximate result afterwards.
        fast_math::exp((-std::f64::consts::LN_2 / half_life_days) as f32) as f64
    }
}

#[inline(always)]
fn decay_power(factor: f64, days: u32) -> f64 {
    match days {
        0 => 1.0,
        1 => factor,
        _ => factor.powi(days.min(i32::MAX as u32) as i32),
    }
}

#[inline(always)]
fn simulation_day(day: u64) -> u32 {
    day.try_into().expect("v3 treatment day exceeds u32")
}

#[inline(always)]
fn open_unit_f64(draw: u64) -> f64 {
    (((draw >> 11) + 1) as f64) * (1.0 / (((1u64 << 53) + 1) as f64))
}

#[inline(always)]
fn unit_f64(draw: u64) -> f64 {
    ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

#[inline(always)]
fn geometric_failures(draw: u64, probability: f64) -> usize {
    if probability <= 0.0 {
        return usize::MAX;
    }
    if probability >= 1.0 {
        return 0;
    }
    (open_unit_f64(draw).ln() / (-probability).ln_1p())
        .floor()
        .max(0.0)
        .min(usize::MAX as f64) as usize
}

// Historical nine-drug exception to the regional prescribing penalty.
const DRUG_REGIONAL_PENICILLIN: u32 = 1 << 0;
const DRUG_REQUIRES_HOSPITAL: u32 = 1 << 1;
const DRUG_OPAT: u32 = 1 << 2;
const DRUG_RESERVE: u32 = 1 << 3;
const DRUG_BL_BLI: u32 = 1 << 4;
const DRUG_AMINOGLYCOSIDE: u32 = 1 << 5;
const DRUG_TOBRAMYCIN: u32 = 1 << 6;
const DRUG_RIFAMPICIN: u32 = 1 << 7;
const DRUG_CHLORAMPHENICOL: u32 = 1 << 8;
const DRUG_METRONIDAZOLE: u32 = 1 << 9;
const DRUG_GLYCOPEPTIDE: u32 = 1 << 10;
const DRUG_COLISTIN: u32 = 1 << 11;
const DRUG_NARROW_PENICILLIN: u32 = 1 << 12;
const DRUG_CARBAPENEM: u32 = 1 << 13;

const BACTERIA_PENICILLIN_OVERRIDE: u16 = 1 << 0;
const BACTERIA_BL_BLI: u16 = 1 << 1;
const BACTERIA_PSEUDOMONAS: u16 = 1 << 2;
const BACTERIA_ANAEROBE: u16 = 1 << 3;
const BACTERIA_FUSIDIC_SKIN: u16 = 1 << 5;
const BACTERIA_FUSIDIC_BONE: u16 = 1 << 6;
const BACTERIA_NARROW_PENICILLIN_TARGET: u16 = 1 << 7;
const BACTERIA_CARBAPENEM_ALWAYS: u16 = 1 << 8;
const BACTERIA_CARBAPENEM_LATE: u16 = 1 << 9;

fn compile_drug_flags(drug: &str) -> u32 {
    let mut flags = 0u32;
    flags |= u32::from(matches!(
        drug,
        "penicillin_g"
            | "ampicillin"
            | "amoxicillin"
            | "piperacillin"
            | "ticarcillin"
            | "amoxicillin_clavulanate"
            | "ampicillin_sulbactam"
            | "piperacillin_tazobactam"
            | "ticarcillin_clavulanate"
    )) * DRUG_REGIONAL_PENICILLIN;
    flags |= u32::from(matches!(
        drug,
        "piperacillin_tazobactam"
            | "ampicillin_sulbactam"
            | "ticarcillin_clavulanate"
            | "ceftazidime"
            | "ceftolozane_tazobactam"
            | "cefiderocol"
            | "meropenem"
            | "meropenem_vaborbactam"
            | "imipenem_c"
            | "aztreonam"
            | "aztreonam_avibactam"
            | "ceftazidime_avibactam"
            | "tobramycin"
            | "amikacin"
            | "tigecycline"
            | "teicoplanin"
            | "daptomycin"
            | "quinu_dalfo"
            | "colistin"
            | "linezolid"
            | "tedizolid"
    )) * DRUG_REQUIRES_HOSPITAL;
    flags |= u32::from(matches!(
        drug,
        "ceftriaxone"
            | "cefazolin"
            | "cefuroxime"
            | "cefepime"
            | "ceftaroline"
            | "ertapenem"
            | "vancomycin"
            | "dalbavancin"
    )) * DRUG_OPAT;
    flags |= u32::from(matches!(
        drug,
        "meropenem"
            | "meropenem_vaborbactam"
            | "imipenem_c"
            | "ertapenem"
            | "colistin"
            | "linezolid"
            | "tedizolid"
            | "dalbavancin"
            | "teicoplanin"
            | "quinu_dalfo"
            | "daptomycin"
            | "ceftolozane_tazobactam"
            | "cefiderocol"
            | "ceftazidime_avibactam"
            | "aztreonam_avibactam"
            | "fidaxomicin"
            | "tigecycline"
    )) * DRUG_RESERVE;
    flags |= u32::from(matches!(
        drug,
        "amoxicillin_clavulanate"
            | "ampicillin_sulbactam"
            | "piperacillin_tazobactam"
            | "ticarcillin_clavulanate"
    )) * DRUG_BL_BLI;
    flags |=
        u32::from(matches!(drug, "gentamicin" | "tobramycin" | "amikacin")) * DRUG_AMINOGLYCOSIDE;
    flags |= u32::from(drug == "tobramycin") * DRUG_TOBRAMYCIN;
    flags |= u32::from(drug == "rifampicin") * DRUG_RIFAMPICIN;
    flags |= u32::from(drug == "chloramphenicol") * DRUG_CHLORAMPHENICOL;
    flags |= u32::from(drug == "metronidazole") * DRUG_METRONIDAZOLE;
    flags |=
        u32::from(matches!(drug, "vancomycin" | "teicoplanin" | "dalbavancin")) * DRUG_GLYCOPEPTIDE;
    flags |= u32::from(drug == "colistin") * DRUG_COLISTIN;
    flags |= u32::from(matches!(
        drug,
        "penicillin_g" | "ampicillin" | "amoxicillin"
    )) * DRUG_NARROW_PENICILLIN;
    flags |= u32::from(matches!(
        drug,
        "meropenem" | "meropenem_vaborbactam" | "imipenem_c" | "ertapenem"
    )) * DRUG_CARBAPENEM;
    flags
}

fn compile_bacteria_flags(bacteria: &str) -> u16 {
    let mut flags = 0u16;
    flags |= u16::from(matches!(
        bacteria,
        "streptococcus_pneumoniae"
            | "streptococcus_pyogenes"
            | "streptococcus_agalactiae"
            | "treponema_pallidum"
            | "neisseria_meningitidis"
    )) * BACTERIA_PENICILLIN_OVERRIDE;
    flags |= u16::from(matches!(
        bacteria,
        "escherichia_coli" | "klebsiella_pneumoniae"
    )) * BACTERIA_BL_BLI;
    flags |= u16::from(bacteria == "pseudomonas_aeruginosa") * BACTERIA_PSEUDOMONAS;
    flags |= u16::from(matches!(
        bacteria,
        "bacteroides_fragilis" | "clostridioides_difficile"
    )) * BACTERIA_ANAEROBE;
    flags |= u16::from(matches!(
        bacteria,
        "staphylococcus_aureus" | "streptococcus_pyogenes"
    )) * BACTERIA_FUSIDIC_SKIN;
    flags |= u16::from(matches!(
        bacteria,
        "staphylococcus_aureus" | "staphylococcus_epidermidis"
    )) * BACTERIA_FUSIDIC_BONE;
    flags |= u16::from(matches!(
        bacteria,
        "streptococcus_pneumoniae"
            | "streptococcus_pyogenes"
            | "streptococcus_agalactiae"
            | "enterococcus_faecalis"
            | "treponema_pallidum"
            | "neisseria_meningitidis"
    )) * BACTERIA_NARROW_PENICILLIN_TARGET;
    flags |= u16::from(matches!(
        bacteria,
        "pseudomonas_aeruginosa" | "acinetobacter_baumannii" | "stenotrophomonas_maltophilia"
    )) * BACTERIA_CARBAPENEM_ALWAYS;
    flags |= u16::from(matches!(
        bacteria,
        "klebsiella_pneumoniae"
            | "enterobacter_spp."
            | "enterobacter_cloacae"
            | "serratia_spp."
            | "escherichia_coli"
    )) * BACTERIA_CARBAPENEM_LATE;
    flags
}

fn prophylaxis_score_for_drug(drug: &str) -> f64 {
    match drug {
        "trim_sulf" => 0.45,
        "azithromycin" => 1.0,
        "ciprofloxacin" => 1.2,
        "levofloxacin" => 0.9,
        // Aggregate oral penicillin/beta-lactam proxy because penicillin V is
        // not represented as a separate modeled drug. This is a relative
        // selection score, not a prescribing probability.
        "amoxicillin" => 0.1,
        _ => 0.0,
    }
}

fn drug_age_restriction_code(drug: &str) -> u8 {
    match drug {
        "tetracycline" | "doxycycline" | "minocycline" => AGE_RESTRICTION_TETRACYCLINE_UNDER_8,
        "ciprofloxacin" | "levofloxacin" => AGE_RESTRICTION_PROPHYLAXIS_FQ_UNDER_18,
        _ => AGE_RESTRICTION_NONE,
    }
}

fn drug_syndrome_restriction_code(drug: &str) -> u8 {
    match drug {
        "nitrofurantoin" | "fosfomycin" => SYNDROME_RESTRICTION_UTI_LOCAL,
        "furazolidone" => SYNDROME_RESTRICTION_GI_LOCAL,
        "retapamulin" => SYNDROME_RESTRICTION_TOPICAL_ONLY,
        "fusidic_a" => SYNDROME_RESTRICTION_FUSIDIC_ACID,
        _ => SYNDROME_RESTRICTION_NONE,
    }
}

#[inline(always)]
fn uti_local_allowed(context: TreatmentSelectionContext) -> bool {
    !context.has_sepsis && context.active_syndromes.is_only(1)
}

#[inline]
fn targeted_guideline_era(timestep: u64) -> usize {
    if timestep < 7_300 {
        0
    } else if timestep < 10_950 {
        1
    } else if timestep < 14_600 {
        2
    } else if timestep < 16_425 {
        3
    } else if timestep < 18_250 {
        4
    } else {
        5
    }
}

fn targeted_guideline_multiplier_for_era(era: usize, bacteria: &str, drug: &str) -> f64 {
    match (bacteria, drug) {
        // Regional availability still applies. Retain restricted access to
        // fidaxomicin without stacking the non-CDI reserve penalties.
        ("clostridioides_difficile", "fidaxomicin") => 0.5,
        // These preferences operate only after identification. Regional access,
        // allergy, age, historical introductions and reported AST still apply.
        ("treponema_pallidum", "penicillin_g") => 40.0,
        ("treponema_pallidum", "doxycycline") => 4.0,
        ("chlamydia_trachomatis", "doxycycline") => 15.0,
        ("chlamydia_trachomatis", "azithromycin") => 8.0,
        ("mycoplasma_genitalium", "doxycycline" | "moxifloxacin" | "azithromycin") => 6.0,
        ("neisseria_gonorrhoeae", "ceftriaxone") => 10.0,
        ("streptococcus_agalactiae", "penicillin_g" | "ampicillin") => 25.0,
        ("streptococcus_agalactiae", "cefazolin" | "cephalexin" | "ceftriaxone") => 10.0,
        ("streptococcus_agalactiae", "vancomycin" | "clindamycin") => 5.0,
        ("streptococcus_agalactiae", "tetracycline") => 0.1,
        ("pseudomonas_aeruginosa", "piperacillin_tazobactam") => 12.0,
        ("pseudomonas_aeruginosa", "ceftazidime" | "cefepime") => 10.0,
        ("pseudomonas_aeruginosa", "meropenem") => 6.0,
        ("pseudomonas_aeruginosa", "imipenem_c") => 5.0,
        ("pseudomonas_aeruginosa", "ciprofloxacin" | "tobramycin") => 7.0,
        ("pseudomonas_aeruginosa", "colistin") => 4.0,
        (
            "pseudomonas_aeruginosa",
            "penicillin_g" | "ampicillin" | "amoxicillin" | "cephalexin" | "ceftriaxone"
            | "vancomycin",
        ) => 0.0,
        ("staphylococcus_aureus", "penicillin_g") => {
            if era == 0 {
                25.0
            } else {
                2.5
            }
        }
        ("staphylococcus_aureus", "flucloxacillin") => 4.0,
        ("staphylococcus_aureus", "amoxicillin_clavulanate" | "ampicillin_sulbactam") => {
            if era < 2 {
                350.0
            } else {
                100.0
            }
        }
        ("staphylococcus_aureus", "vancomycin") => {
            if era == 0 {
                1.5
            } else {
                18.0
            }
        }
        ("staphylococcus_aureus", "linezolid" | "tedizolid") => {
            if era >= 2 {
                12.0
            } else {
                0.5
            }
        }
        ("staphylococcus_aureus", "clindamycin") => 5.0,
        ("staphylococcus_epidermidis", "vancomycin") => 14.0,
        ("staphylococcus_epidermidis", "linezolid" | "tedizolid") => 10.0,
        ("staphylococcus_epidermidis", "quinu_dalfo") => 6.0,
        ("staphylococcus_epidermidis", "trim_sulf") => 4.0,
        (
            "staphylococcus_epidermidis",
            "penicillin_g" | "ampicillin" | "amoxicillin" | "cephalexin" | "cefazolin"
            | "ceftriaxone",
        ) => 0.05,
        ("stenotrophomonas_maltophilia", "trim_sulf") => 14.0,
        ("stenotrophomonas_maltophilia", "minocycline" | "doxycycline") => 10.0,
        ("stenotrophomonas_maltophilia", "levofloxacin" | "ciprofloxacin") => 6.0,
        (
            "stenotrophomonas_maltophilia",
            "piperacillin_tazobactam"
            | "ceftazidime"
            | "meropenem"
            | "imipenem_c"
            | "gentamicin"
            | "tobramycin"
            | "amikacin",
        ) => 0.05,
        ("streptococcus_pneumoniae", "penicillin_g") => 100.0,
        ("streptococcus_pneumoniae", "ampicillin") => 110.0,
        ("streptococcus_pneumoniae", "amoxicillin") => 120.0,
        ("streptococcus_pneumoniae", "amoxicillin_clavulanate" | "ampicillin_sulbactam") => 12.0,
        ("streptococcus_pneumoniae", "ceftriaxone") => 6.0,
        ("streptococcus_pneumoniae", "azithromycin" | "clarithromycin") => 6.0,
        (
            "streptococcus_pneumoniae",
            "meropenem"
            | "meropenem_vaborbactam"
            | "imipenem_c"
            | "colistin"
            | "linezolid"
            | "tedizolid",
        ) => 0.15,
        ("streptococcus_pyogenes", "penicillin_g") => 150.0,
        ("streptococcus_pyogenes", "ampicillin" | "amoxicillin") => 130.0,
        ("streptococcus_pyogenes", "amoxicillin_clavulanate") => 120.0,
        (
            "streptococcus_pyogenes",
            "meropenem"
            | "meropenem_vaborbactam"
            | "imipenem_c"
            | "colistin"
            | "linezolid"
            | "tedizolid",
        ) => 0.1,
        ("haemophilus_influenzae", "amoxicillin_clavulanate") => 300.0,
        ("haemophilus_influenzae", "ampicillin_sulbactam") => 280.0,
        ("haemophilus_influenzae", "amoxicillin") => 50.0,
        ("haemophilus_influenzae", "ceftriaxone" | "cefuroxime") => 6.0,
        (
            "haemophilus_influenzae",
            "meropenem" | "meropenem_vaborbactam" | "imipenem_c" | "colistin",
        ) => 0.25,
        ("neisseria_meningitidis", "penicillin_g" | "ampicillin") => 18.0,
        ("neisseria_meningitidis", "ceftriaxone" | "cefepime") => 10.0,
        (
            "neisseria_meningitidis",
            "meropenem" | "meropenem_vaborbactam" | "imipenem_c" | "colistin" | "linezolid",
        ) => 0.2,
        ("escherichia_coli", "ciprofloxacin") => 7.0,
        ("escherichia_coli", "nitrofurantoin") => 3.5,
        ("escherichia_coli", "trim_sulf") => 3.0,
        ("escherichia_coli", "ceftriaxone") => 9.0,
        ("escherichia_coli", "amoxicillin_clavulanate") => 50.0,
        ("escherichia_coli", "ampicillin_sulbactam") => 140.0,
        ("escherichia_coli", "ampicillin") => {
            if era == 0 {
                15.0
            } else {
                4.0
            }
        }
        ("escherichia_coli", "meropenem" | "imipenem_c") => {
            if era >= 3 {
                6.0
            } else {
                0.3
            }
        }
        ("klebsiella_pneumoniae", "ceftriaxone") => {
            if era < 2 {
                10.0
            } else {
                6.0
            }
        }
        ("klebsiella_pneumoniae", "meropenem" | "imipenem_c") => {
            if era >= 2 {
                12.0
            } else {
                4.0
            }
        }
        ("klebsiella_pneumoniae", "ciprofloxacin") => 4.5,
        ("klebsiella_pneumoniae", "piperacillin_tazobactam") => 150.0,
        ("klebsiella_pneumoniae", "amoxicillin_clavulanate") => 120.0,
        ("enterococcus_faecalis", "ampicillin") => 20.0,
        ("enterococcus_faecalis", "vancomycin") => {
            if era >= 2 {
                12.0
            } else {
                5.0
            }
        }
        ("enterococcus_faecalis", "linezolid") => {
            if era >= 3 {
                10.0
            } else {
                2.0
            }
        }
        ("enterococcus_faecium", "ampicillin") => 4.0,
        ("enterococcus_faecium", "vancomycin") => {
            if era >= 2 {
                15.0
            } else {
                8.0
            }
        }
        ("enterococcus_faecium", "linezolid") => {
            if era >= 3 {
                12.0
            } else {
                3.0
            }
        }
        ("enterococcus_faecium", "quinu_dalfo") => {
            if era >= 4 {
                10.0
            } else {
                1.0
            }
        }
        ("acinetobacter_baumannii", "meropenem" | "imipenem_c") => {
            if era < 5 {
                12.0
            } else {
                6.0
            }
        }
        ("acinetobacter_baumannii", "colistin") => {
            if era >= 3 {
                10.0
            } else {
                5.0
            }
        }
        ("acinetobacter_baumannii", "ampicillin_sulbactam") => 12.0,
        (
            "salmonella_enterica_serovar_typhi"
            | "salmonella_enterica_serovar_paratyphi_a"
            | "invasive_non-typhoidal_salmonella_spp.",
            "ciprofloxacin" | "ofloxacin" | "levofloxacin",
        ) => 15.0,
        (
            "salmonella_enterica_serovar_typhi"
            | "salmonella_enterica_serovar_paratyphi_a"
            | "invasive_non-typhoidal_salmonella_spp.",
            "ceftriaxone",
        ) => 14.0,
        (
            "salmonella_enterica_serovar_typhi"
            | "salmonella_enterica_serovar_paratyphi_a"
            | "invasive_non-typhoidal_salmonella_spp.",
            "azithromycin",
        ) => 12.0,
        (
            "salmonella_enterica_serovar_typhi"
            | "salmonella_enterica_serovar_paratyphi_a"
            | "invasive_non-typhoidal_salmonella_spp.",
            "trim_sulf" | "ampicillin" | "amoxicillin",
        ) => 8.0,
        (
            "salmonella_enterica_serovar_typhi"
            | "salmonella_enterica_serovar_paratyphi_a"
            | "invasive_non-typhoidal_salmonella_spp.",
            "metronidazole" | "gentamicin" | "tobramycin" | "amikacin" | "cefazolin" | "cephalexin",
        ) => 0.05,
        ("proteus_spp.", "ampicillin" | "amoxicillin" | "penicillin_g") => 15.0,
        ("proteus_spp.", "ceftriaxone" | "cefepime") => 10.0,
        ("proteus_spp.", "nitrofurantoin" | "doxycycline" | "minocycline" | "tetracycline") => 0.1,
        (
            "enterobacter_spp."
            | "enterobacter_cloacae"
            | "serratia_spp."
            | "citrobacter_spp."
            | "morganella_spp."
            | "proteus_spp.",
            "gentamicin" | "tobramycin" | "amikacin",
        ) => 0.05,
        (
            "neisseria_gonorrhoeae",
            "vancomycin" | "teicoplanin" | "dalbavancin" | "linezolid" | "tedizolid" | "daptomycin"
            | "quinu_dalfo" | "retapamulin" | "fusidic_a" | "fidaxomicin" | "meropenem"
            | "imipenem_c" | "ertapenem",
        ) => 0.0,
        ("mdr_mycobacterium_tuberculosis", "levofloxacin" | "moxifloxacin") => 30.0,
        ("mdr_mycobacterium_tuberculosis", "linezolid") => 25.0,
        ("mdr_mycobacterium_tuberculosis", "ciprofloxacin" | "ofloxacin") => 8.0,
        ("mdr_mycobacterium_tuberculosis", "amikacin") => 10.0,
        ("mdr_mycobacterium_tuberculosis", "gentamicin" | "tobramycin") => 0.05,
        ("mdr_mycobacterium_tuberculosis", "rifampicin") => 0.01,
        (
            "mdr_mycobacterium_tuberculosis",
            "erythromycin"
            | "azithromycin"
            | "clarithromycin"
            | "clindamycin"
            | "tetracycline"
            | "doxycycline"
            | "minocycline"
            | "trim_sulf"
            | "chloramphenicol"
            | "nitrofurantoin"
            | "fosfomycin"
            | "metronidazole"
            | "fidaxomicin"
            | "furazolidone"
            | "retapamulin"
            | "fusidic_a"
            | "vancomycin"
            | "teicoplanin"
            | "dalbavancin"
            | "daptomycin"
            | "quinu_dalfo"
            | "colistin"
            | "aztreonam_avibactam"
            | "penicillin_g"
            | "ampicillin"
            | "amoxicillin"
            | "piperacillin"
            | "ticarcillin"
            | "cephalexin"
            | "cefazolin"
            | "cefuroxime"
            | "ceftriaxone"
            | "ceftazidime"
            | "cefepime"
            | "ceftaroline"
            | "cefiderocol"
            | "amoxicillin_clavulanate"
            | "ampicillin_sulbactam"
            | "piperacillin_tazobactam"
            | "ticarcillin_clavulanate"
            | "ceftazidime_avibactam"
            | "ceftolozane_tazobactam"
            | "flucloxacillin"
            | "cefixime",
        ) => 0.0,
        _ => 1.0,
    }
}

fn is_targeted_first_second_line_drug(bacteria: &str, drug: &str) -> bool {
    match bacteria {
        "clostridioides_difficile" => {
            matches!(drug, "vancomycin" | "metronidazole" | "fidaxomicin")
        }
        "treponema_pallidum" => matches!(drug, "penicillin_g" | "doxycycline"),
        "chlamydia_trachomatis" => matches!(drug, "doxycycline" | "azithromycin"),
        "mycoplasma_genitalium" => matches!(drug, "doxycycline" | "moxifloxacin" | "azithromycin"),
        "pseudomonas_aeruginosa" => matches!(
            drug,
            "piperacillin_tazobactam"
                | "meropenem"
                | "imipenem_c"
                | "ceftazidime"
                | "cefepime"
                | "ciprofloxacin"
                | "tobramycin"
        ),
        "staphylococcus_aureus" => matches!(
            drug,
            "penicillin_g"
                | "amoxicillin_clavulanate"
                | "ampicillin_sulbactam"
                | "vancomycin"
                | "linezolid"
                | "tedizolid"
                | "clindamycin"
                | "rifampicin"
        ),
        "staphylococcus_epidermidis" => matches!(
            drug,
            "vancomycin" | "linezolid" | "tedizolid" | "quinu_dalfo" | "trim_sulf"
        ),
        "stenotrophomonas_maltophilia" => matches!(
            drug,
            "trim_sulf" | "minocycline" | "doxycycline" | "levofloxacin" | "ciprofloxacin"
        ),
        "streptococcus_pneumoniae" => matches!(
            drug,
            "penicillin_g"
                | "ampicillin"
                | "amoxicillin"
                | "amoxicillin_clavulanate"
                | "ceftriaxone"
                | "cefuroxime"
                | "azithromycin"
                | "clarithromycin"
        ),
        "streptococcus_pyogenes" => matches!(
            drug,
            "penicillin_g"
                | "ampicillin"
                | "amoxicillin"
                | "amoxicillin_clavulanate"
                | "clindamycin"
                | "azithromycin"
        ),
        "haemophilus_influenzae" => matches!(
            drug,
            "amoxicillin"
                | "ampicillin"
                | "amoxicillin_clavulanate"
                | "ampicillin_sulbactam"
                | "cefuroxime"
                | "ceftriaxone"
        ),
        "neisseria_meningitidis" => {
            matches!(
                drug,
                "penicillin_g" | "ampicillin" | "ceftriaxone" | "cefepime"
            )
        }
        "escherichia_coli" => matches!(
            drug,
            "ciprofloxacin"
                | "nitrofurantoin"
                | "fosfomycin"
                | "amoxicillin_clavulanate"
                | "ampicillin_sulbactam"
                | "trim_sulf"
                | "ceftriaxone"
                | "ampicillin"
                | "cefuroxime"
                | "gentamicin"
                | "amikacin"
        ),
        "klebsiella_pneumoniae" => matches!(
            drug,
            "ceftriaxone"
                | "ceftazidime"
                | "cefepime"
                | "piperacillin_tazobactam"
                | "amoxicillin_clavulanate"
                | "ciprofloxacin"
                | "gentamicin"
                | "amikacin"
                | "meropenem"
                | "imipenem_c"
                | "ertapenem"
        ),
        "enterococcus_faecalis" => {
            matches!(
                drug,
                "ampicillin" | "vancomycin" | "linezolid" | "tedizolid"
            )
        }
        "enterococcus_faecium" => matches!(
            drug,
            "vancomycin" | "linezolid" | "tedizolid" | "quinu_dalfo"
        ),
        "acinetobacter_baumannii" => matches!(
            drug,
            "meropenem"
                | "imipenem_c"
                | "colistin"
                | "ampicillin_sulbactam"
                | "minocycline"
                | "rifampicin"
        ),
        "enterobacter_spp."
        | "enterobacter_cloacae"
        | "citrobacter_spp."
        | "serratia_spp."
        | "morganella_spp." => matches!(
            drug,
            "cefepime"
                | "ceftriaxone"
                | "meropenem"
                | "ertapenem"
                | "ciprofloxacin"
                | "levofloxacin"
        ),
        "proteus_spp." => matches!(
            drug,
            "ampicillin" | "amoxicillin" | "ceftriaxone" | "ciprofloxacin" | "trim_sulf"
        ),
        "mdr_mycobacterium_tuberculosis" => matches!(
            drug,
            "levofloxacin"
                | "moxifloxacin"
                | "linezolid"
                | "ciprofloxacin"
                | "ofloxacin"
                | "amikacin"
        ),
        "neisseria_gonorrhoeae" => matches!(
            drug,
            "ceftriaxone"
                | "cefixime"
                | "azithromycin"
                | "doxycycline"
                | "tetracycline"
                | "ciprofloxacin"
                | "ofloxacin"
                | "penicillin_g"
                | "amoxicillin"
                | "gentamicin"
                | "trim_sulf"
                | "chloramphenicol"
                | "sulfanilamide"
        ),
        "shigella_spp." => matches!(
            drug,
            "ciprofloxacin"
                | "ofloxacin"
                | "levofloxacin"
                | "azithromycin"
                | "ceftriaxone"
                | "ampicillin"
                | "trim_sulf"
                | "tetracycline"
                | "doxycycline"
                | "chloramphenicol"
                | "nalidixic_acid"
                | "sulfanilamide"
                | "gentamicin"
                | "pivmecillinam"
        ),
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn context() -> TreatmentInitiationContext {
        TreatmentInitiationContext {
            region_living: 2,
            availability_region: 2,
            symptomatic_infection_present: true,
            nonsevere_community: false,
            has_identified_symptomatic_infection: false,
            has_sepsis: false,
            hospitalized: false,
            immunodeficient: false,
            current_drug_count: 0,
            dominant_syndrome_class: 0,
        }
    }

    fn assert_close(actual: f64, expected: f64, relative_tolerance: f64) {
        let scale = expected.abs().max(1.0);
        assert!(
            (actual - expected).abs() <= relative_tolerance * scale,
            "actual={actual:.17e} expected={expected:.17e}"
        );
    }

    #[test]
    fn initiation_probability_is_independent_of_nonempty_raw_formulary_count() {
        let program = TreatmentProgram::from_default_store();
        // A nonempty formulary does not change the log odds. Septic
        // inpatient in Africa: -5.5 + 9.0 + 0.7 - 0.9 = 3.3.
        let cases = [
            (context(), -0.2f64, "ordinary symptomatic Africa"),
            (
                TreatmentInitiationContext {
                    has_sepsis: true,
                    hospitalized: true,
                    ..context()
                },
                3.3f64,
                "septic hospitalized Africa",
            ),
            (
                TreatmentInitiationContext {
                    symptomatic_infection_present: false,
                    immunodeficient: true,
                    current_drug_count: 1,
                    region_living: 5,
                    availability_region: 5,
                    ..context()
                },
                -5.12f64,
                "immunodeficient treated Oceania",
            ),
        ];
        for (candidate_context, expected_log_odds, label) in cases {
            assert_eq!(program.initiation_probability(candidate_context, 0), 0.0);
            let expected = 1.0 / (1.0 + (-expected_log_odds).exp());
            for count in [1usize, 2, 3, 4, 5, 17] {
                let actual = program.initiation_probability(candidate_context, count);
                assert!(
                    (actual - expected).abs() <= 1.0e-15,
                    "{label}: nonempty formulary count {count} probability {actual:.17e} differs from independently derived {expected:.17e}"
                );
            }
        }

        let at_capacity = TreatmentInitiationContext {
            current_drug_count: MAX_CURRENT_DRUGS as u8,
            ..context()
        };
        for count in [0usize, 1, 2, 3, 4, 5, 17] {
            assert_eq!(program.initiation_probability(at_capacity, count), 0.0);
        }
    }

    #[test]
    fn sparse_and_five_drug_formularies_produce_the_same_routine_draws() {
        let program = TreatmentProgram::from_default_store();
        let contexts = vec![context(); 16_384];
        let index = TreatmentInitiationIndex::new(17, &contexts);
        let sparse = [1u64; TREATMENT_AVAILABILITY_REGION_COUNT];
        let five = [0b1_1111u64; TREATMENT_AVAILABILITY_REGION_COUNT];
        let seed = 0x7A05_2026_0927_0001;
        let mut sparse_candidates = Vec::new();
        let mut five_candidates = Vec::new();
        let sparse_report =
            index.generate_candidates(&program, 2_577, seed, &sparse, &mut sparse_candidates);
        let five_report =
            index.generate_candidates(&program, 2_577, seed, &five, &mut five_candidates);
        assert_eq!(sparse_report.candidates, five_report.candidates);
        assert_eq!(sparse_candidates, five_candidates);
    }

    #[test]
    fn nonempty_raw_formulary_can_reach_selection_with_no_viable_candidate() {
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "amoxicillin")
            .unwrap();
        let available = drug_bit(drug);
        let blocked = TreatmentSelectionContext {
            detected_resistance_drug_mask: available,
            ..selection_context()
        };
        let mut scores = Vec::new();
        let mut weights = Vec::new();
        assert!(program.initiation_probability(context(), 1) > 0.0);
        assert!(program
            .choose_drug(
                &Default::default(),
                &science,
                blocked,
                35_039,
                available,
                context().availability_region,
                0x7A05_2026_0927_0002,
                &mut scores,
                &mut weights,
                |_bacteria, _drug| 0.0,
            )
            .is_none());
        assert!(scores.is_empty());
    }

    fn selection_context() -> TreatmentSelectionContext {
        TreatmentSelectionContext {
            age_days: 30 * 365,
            nonsevere_community: false,
            severe_uti: false,
            symptomatic_infection_present: true,
            has_sepsis: false,
            hospitalized: false,
            immunodeficient: false,
            perceived_penicillin_allergy: false,
            active_syndromes: ActiveSyndromeSet::default(),
            identified_bacteria_mask: 0,
            identified_ast_results_ready: false,
            regional_surveillance_bacteria_mask: 0,
            detected_resistance_drug_mask: 0,
            recent_failure_bacteria_mask: 0,
            any_recent_treatment_failure: false,
            toxicity_avoid_drug_mask: 0,
            selection_trigger: TreatmentSelectionTrigger::Routine,
            trigger_exclusion_mask: 0,
        }
    }

    fn set_pair_initiation_multiplier_for_all_eras(
        program: &mut TreatmentProgram,
        bacteria: usize,
        drug: usize,
        value: f64,
    ) {
        let pair = bacteria * program.drug_count() + drug;
        program.pair_initiation_multiplier[pair] = value;
        let start = program.pair_initiation_multiplier_era_offsets[pair] as usize;
        let end = program.pair_initiation_multiplier_era_offsets[pair + 1] as usize;
        program.pair_initiation_multiplier_era_values[start..end].fill(value);
    }

    #[test]
    fn initiation_context_mixed_radix_key_is_bijective() {
        let mut seen = vec![false; CONTEXT_KEY_SPACE];
        for flags in 0..CONTEXT_FLAG_SPACE as u32 {
            for current_drug_count in 0..=MAX_CURRENT_DRUGS as u8 {
                for dominant_syndrome_class in 0..=SYNDROME_COUNT as u8 {
                    for region_living in 0..RegionParameters::REGION_COUNT as u8 {
                        for availability_region in 0..TREATMENT_AVAILABILITY_REGION_COUNT as u8 {
                            let value = TreatmentInitiationContext {
                                region_living,
                                availability_region,
                                symptomatic_infection_present: flags & FLAG_SYMPTOMATIC != 0,
                                nonsevere_community: flags & FLAG_NONSEVERE_COMMUNITY != 0,
                                has_identified_symptomatic_infection: flags & FLAG_IDENTIFIED != 0,
                                has_sepsis: flags & FLAG_SEPSIS != 0,
                                hospitalized: flags & FLAG_HOSPITALIZED != 0,
                                immunodeficient: flags & FLAG_IMMUNODEFICIENT != 0,
                                current_drug_count,
                                dominant_syndrome_class,
                            };
                            let key = value.key() as usize;
                            assert!(!seen[key], "duplicate treatment context key {key}");
                            seen[key] = true;
                            assert_eq!(TreatmentInitiationContext::from_key(key as u32), value);
                        }
                    }
                }
            }
        }
        assert!(seen.into_iter().all(|value| value));
    }

    #[test]
    fn regional_time_aware_availability_matches_official_function() {
        let program = TreatmentProgram::from_default_store();
        let mut timesteps = vec![
            0u64, 2_554, 2_555, 2_556, 4_379, 4_380, 8_029, 8_030, 14_599, 14_600, 23_724, 23_725,
            35_039,
        ];
        for &introduction_day in &program.drug_introduction_day {
            let day = u64::from(introduction_day);
            timesteps.push(day.saturating_sub(1));
            timesteps.push(day);
            timesteps.push(day.saturating_add(1));
        }
        timesteps.sort_unstable();
        timesteps.dedup();

        for region_current in 0..RegionParameters::REGION_COUNT {
            for region_living in 0..RegionParameters::REGION_COUNT {
                let availability_region =
                    treatment_availability_region(region_current as u8, region_living as u8);
                for &timestep in &timesteps {
                    for (drug, &drug_name) in DRUG_SHORT_NAMES.iter().enumerate() {
                        let introduced = u64::from(program.drug_introduction_day[drug]) <= timestep;
                        let expected = if introduced && drug_name != "retapamulin" {
                            crate::config::get_drug_availability_time_aware(
                                drug_name,
                                REGION_ORDER[region_current].as_str(),
                                Some(REGION_ORDER[region_living].as_str()),
                                timestep as usize,
                            )
                        } else {
                            0.0
                        };
                        let actual = program.drug_availability(drug, timestep, availability_region);
                        assert_close(actual, expected, 1.0e-15);
                        assert_eq!(
                            program.drug_available(drug, timestep, availability_region),
                            expected >= 0.01,
                            "drug={drug_name} current={} living={} timestep={timestep}",
                            REGION_ORDER[region_current],
                            REGION_ORDER[region_living],
                        );
                    }
                }
            }
        }
        assert_eq!(
            treatment_availability_region(Region::Home as u8, Region::Europe as u8),
            Region::Europe as u8
        );
        assert_eq!(
            treatment_availability_region(Region::Home as u8, Region::Home as u8),
            Region::Home as u8
        );
    }

    #[test]
    fn compiled_selection_era_schedules_match_official_parameter_oracles() {
        let store = parameter_store();
        let program = TreatmentProgram::from_store(store);
        let mut timesteps = vec![0u64, 25_550, u32::MAX as u64];
        for &cutoff_year in program
            .syndrome_empiric_score_era_cutoff_years
            .iter()
            .chain(program.pair_initiation_multiplier_era_cutoff_years.iter())
        {
            let boundary = ((cutoff_year - 1930.0) * 365.0).ceil().max(0.0) as u64;
            timesteps.push(boundary.saturating_sub(1));
            timesteps.push(boundary);
            timesteps.push(boundary.saturating_add(1));
        }
        timesteps.sort_unstable();
        timesteps.dedup();

        for timestep in timesteps {
            let year = 1930.0 + timestep as f64 / 365.0;
            for syndrome in 0..SYNDROME_COUNT {
                for drug in 0..DRUG_SHORT_NAMES.len() {
                    assert_eq!(
                        program
                            .syndrome_empiric_score_at_timestep(syndrome, drug, timestep)
                            .to_bits(),
                        store
                            .syndrome
                            .empiric_drug_score_at_year(syndrome, drug, year)
                            .to_bits(),
                        "syndrome={syndrome} drug={drug} timestep={timestep}"
                    );
                }
            }
            for bacteria in 0..BACTERIA_LIST.len() {
                for drug in 0..DRUG_SHORT_NAMES.len() {
                    let pair = bacteria * DRUG_SHORT_NAMES.len() + drug;
                    assert_eq!(
                        program
                            .pair_initiation_multiplier_at_timestep(pair, timestep)
                            .to_bits(),
                        store
                            .drug_bacteria
                            .initiation_multiplier_at_year(bacteria, drug, year)
                            .to_bits(),
                        "bacteria={bacteria} drug={drug} timestep={timestep}"
                    );
                }
            }
        }

        let gonorrhoea = BACTERIA_LIST
            .iter()
            .position(|&name| name == "neisseria_gonorrhoeae")
            .unwrap();
        let ciprofloxacin = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "ciprofloxacin")
            .unwrap();
        let pair = gonorrhoea * DRUG_SHORT_NAMES.len() + ciprofloxacin;
        assert_eq!(
            program.pair_initiation_multiplier_at_timestep(pair, 25_550),
            120.0
        );
        assert_eq!(
            program.syndrome_empiric_score_at_timestep(8, ciprofloxacin, 25_550),
            200.0
        );
    }

    #[test]
    fn targeted_initiation_multiplier_uses_maximum_without_neutral_floor() {
        let mut program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let escherichia_coli = BACTERIA_LIST
            .iter()
            .position(|&name| name == "escherichia_coli")
            .unwrap();
        let neisseria_gonorrhoeae = BACTERIA_LIST
            .iter()
            .position(|&name| name == "neisseria_gonorrhoeae")
            .unwrap();
        let trim_sulf = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "trim_sulf")
            .unwrap();
        let timestep = 95 * 365;
        let pair = |bacteria| bacteria * program.drug_count() + trim_sulf;
        assert_eq!(
            program.pair_initiation_multiplier_at_timestep(pair(neisseria_gonorrhoeae), timestep,),
            0.04
        );
        assert_eq!(
            program.pair_initiation_multiplier_at_timestep(pair(escherichia_coli), timestep),
            0.06
        );

        let bacteria_mask = (1u64 << escherichia_coli) | (1u64 << neisseria_gonorrhoeae);
        let context = TreatmentSelectionContext {
            identified_bacteria_mask: bacteria_mask,
            regional_surveillance_bacteria_mask: bacteria_mask,
            ..selection_context()
        };
        let score = |program: &TreatmentProgram| {
            let mut regional_prevalence = |_bacteria: usize, _drug: usize| 0.0;
            program
                .drug_selection_score(
                    &Default::default(),
                    &science,
                    context,
                    timestep,
                    trim_sulf,
                    &mut regional_prevalence,
                )
                .unwrap()
        };

        let reduced_score = score(&program);
        set_pair_initiation_multiplier_for_all_eras(
            &mut program,
            neisseria_gonorrhoeae,
            trim_sulf,
            1.0,
        );
        set_pair_initiation_multiplier_for_all_eras(&mut program, escherichia_coli, trim_sulf, 1.0);
        let neutral_score = score(&program);
        assert_close(reduced_score / neutral_score, 0.06, 1.0e-12);
    }

    #[test]
    fn targeted_initiation_multiplier_can_reduce_score_to_zero() {
        let mut program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let bacteria = BACTERIA_LIST
            .iter()
            .position(|&name| name == "escherichia_coli")
            .unwrap();
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "nalidixic_acid")
            .unwrap();
        let timestep = 95 * 365;
        let pair = bacteria * program.drug_count() + drug;
        assert_eq!(
            program.pair_initiation_multiplier_at_timestep(pair, timestep),
            0.0
        );
        let context = TreatmentSelectionContext {
            identified_bacteria_mask: 1u64 << bacteria,
            regional_surveillance_bacteria_mask: 1u64 << bacteria,
            ..selection_context()
        };
        let score = |program: &TreatmentProgram| {
            let mut regional_prevalence = |_bacteria: usize, _drug: usize| 0.0;
            program.drug_selection_score(
                &Default::default(),
                &science,
                context,
                timestep,
                drug,
                &mut regional_prevalence,
            )
        };

        assert!(score(&program).is_none());
        set_pair_initiation_multiplier_for_all_eras(&mut program, bacteria, drug, 1.0);
        assert!(score(&program).is_some());
    }

    #[test]
    fn targeted_initiation_multiplier_is_neutral_without_a_recognized_bacterium() {
        let mut program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let bacteria = BACTERIA_LIST
            .iter()
            .position(|&name| name == "escherichia_coli")
            .unwrap();
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "trim_sulf")
            .unwrap();
        let timestep = 95 * 365;
        program.bacteria_treatment_recognition_day[bacteria] = i32::MAX;
        let context = TreatmentSelectionContext {
            symptomatic_infection_present: false,
            identified_bacteria_mask: 1u64 << bacteria,
            regional_surveillance_bacteria_mask: 1u64 << bacteria,
            ..selection_context()
        };
        let score = |program: &TreatmentProgram| {
            let mut regional_prevalence = |_bacteria: usize, _drug: usize| 0.0;
            program
                .drug_selection_score(
                    &Default::default(),
                    &science,
                    context,
                    timestep,
                    drug,
                    &mut regional_prevalence,
                )
                .unwrap()
        };

        set_pair_initiation_multiplier_for_all_eras(&mut program, bacteria, drug, 0.0);
        let zero_configured = score(&program);
        set_pair_initiation_multiplier_for_all_eras(&mut program, bacteria, drug, 1.0);
        let neutral_configured = score(&program);
        assert_eq!(zero_configured.to_bits(), neutral_configured.to_bits());
    }

    #[test]
    fn prophylaxis_scores_and_compiled_mask_match_adopted_five_member_law() {
        let expected = [
            ("trim_sulf", 0.45f64),
            ("azithromycin", 1.0),
            ("ciprofloxacin", 1.2),
            ("levofloxacin", 0.9),
            ("amoxicillin", 0.1),
        ];
        let expected_mask = expected.iter().fold(0u64, |mask, &(name, score)| {
            assert_eq!(prophylaxis_score_for_drug(name).to_bits(), score.to_bits());
            let drug = DRUG_SHORT_NAMES
                .iter()
                .position(|&candidate| candidate == name)
                .unwrap();
            mask | drug_bit(drug)
        });
        let program = TreatmentProgram::from_default_store();
        assert_eq!(program.prophylaxis_drug_mask, expected_mask);
        for (drug, &name) in DRUG_SHORT_NAMES.iter().enumerate() {
            let expected_score = expected
                .iter()
                .find_map(|&(candidate, score)| (candidate == name).then_some(score))
                .unwrap_or(0.0);
            assert_eq!(
                program.drug_prophylaxis_score[drug].to_bits(),
                expected_score.to_bits()
            );
        }
        assert_eq!(
            prophylaxis_score_for_drug("meropenem").to_bits(),
            0.0f64.to_bits()
        );
    }

    #[test]
    fn allergy_excludes_all_ten_penicillins_without_changing_regional_scoring() {
        let program = TreatmentProgram::from_default_store();
        let context = selection_context();
        let allergy = TreatmentSelectionContext {
            perceived_penicillin_allergy: true,
            ..context
        };
        let usual = program.selection_candidate_mask(context, program.prescribable_drug_mask);
        let restricted = program.selection_candidate_mask(allergy, program.prescribable_drug_mask);
        let excluded = [
            "penicillin_g",
            "ampicillin",
            "amoxicillin",
            "piperacillin",
            "ticarcillin",
            "flucloxacillin",
            "amoxicillin_clavulanate",
            "ampicillin_sulbactam",
            "piperacillin_tazobactam",
            "ticarcillin_clavulanate",
        ];
        for (drug, name) in DRUG_SHORT_NAMES.iter().enumerate() {
            let bit = drug_bit(drug);
            assert_eq!(
                program.penicillin_allergy_mask & bit != 0,
                excluded.contains(name),
                "{name}"
            );
            assert_eq!(
                program.drug_flags[drug] & DRUG_REGIONAL_PENICILLIN != 0,
                excluded.contains(name) && *name != "flucloxacillin",
                "{name}"
            );
            if *name == "flucloxacillin" {
                assert_ne!(usual & bit, 0);
            }
        }
        assert_eq!(restricted, usual & !program.penicillin_allergy_mask);
    }

    #[test]
    fn adopted_prophylaxis_pool_preserves_guards_scores_and_trigger_semantics() {
        let mut program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let drug = |name: &str| {
            DRUG_SHORT_NAMES
                .iter()
                .position(|&candidate| candidate == name)
                .unwrap()
        };
        let amoxicillin = drug("amoxicillin");
        let ciprofloxacin = drug("ciprofloxacin");
        let levofloxacin = drug("levofloxacin");
        let meropenem = drug("meropenem");
        let region = Region::Europe as u8;
        let day = 35_039u64;
        let universe = program.prescribable_drug_mask;
        let prophylaxis = TreatmentSelectionContext {
            symptomatic_infection_present: false,
            immunodeficient: true,
            ..selection_context()
        };

        let adult_mask = program.selection_candidate_mask(prophylaxis, universe);
        assert_ne!(adult_mask & drug_bit(amoxicillin), 0);
        assert_eq!(adult_mask & drug_bit(meropenem), 0);

        let allergy = TreatmentSelectionContext {
            perceived_penicillin_allergy: true,
            ..prophylaxis
        };
        assert_eq!(
            program.selection_candidate_mask(allergy, universe) & drug_bit(amoxicillin),
            0
        );

        let child = TreatmentSelectionContext {
            age_days: 12 * 365,
            ..prophylaxis
        };
        let child_mask = program.selection_candidate_mask(child, universe);
        assert_ne!(child_mask & drug_bit(amoxicillin), 0);
        assert_eq!(child_mask & drug_bit(ciprofloxacin), 0);
        assert_eq!(child_mask & drug_bit(levofloxacin), 0);

        let introduction_day = 10_000u32;
        program.drug_introduction_day[amoxicillin] = introduction_day;
        program.drug_availability_timeline[amoxicillin] = DrugAvailabilityTimeline::Standard;
        program.drug_regional_availability[amoxicillin][region as usize] = 0.009;
        assert!(!program.drug_available(amoxicillin, u64::from(introduction_day) - 1, region));
        assert!(!program.drug_available(amoxicillin, u64::from(introduction_day), region));
        program.drug_regional_availability[amoxicillin][region as usize] = 0.01;
        assert!(program.drug_available(amoxicillin, u64::from(introduction_day), region));

        program.drug_regional_availability[amoxicillin][region as usize] = 0.4;
        let mut no_resistance = |_bacteria: usize, _drug: usize| 0.0;
        let pre_availability_score = program
            .drug_selection_score(
                &Default::default(),
                &science,
                prophylaxis,
                day,
                amoxicillin,
                &mut no_resistance,
            )
            .unwrap();
        assert_eq!(pre_availability_score.to_bits(), 0.125f64.to_bits());

        let triggers = [
            TreatmentSelectionTrigger::Routine,
            TreatmentSelectionTrigger::TreatmentFailure,
            TreatmentSelectionTrigger::Restart {
                preferred_drug: Some(amoxicillin as u8),
            },
        ];
        let only_amoxicillin = drug_bit(amoxicillin);
        let mut scores = Vec::new();
        let mut weights = Vec::new();
        for trigger in triggers {
            let context = TreatmentSelectionContext {
                selection_trigger: trigger,
                trigger_exclusion_mask: 0,
                ..prophylaxis
            };
            let choice = program
                .choose_drug(
                    &Default::default(),
                    &science,
                    context,
                    day,
                    only_amoxicillin,
                    region,
                    0xA11C_E202_6092_8001,
                    &mut scores,
                    &mut weights,
                    |_bacteria, _drug| 0.0,
                )
                .expect("amoxicillin must be reachable for every prophylaxis trigger");
            assert_eq!(choice.drug as usize, amoxicillin);
            assert_eq!(choice.score.to_bits(), (0.125f64 * 0.4).to_bits());
        }
        let excluded_failure = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::TreatmentFailure,
            trigger_exclusion_mask: only_amoxicillin,
            ..prophylaxis
        };
        assert!(program
            .choose_drug(
                &Default::default(),
                &science,
                excluded_failure,
                day,
                only_amoxicillin,
                region,
                0,
                &mut scores,
                &mut weights,
                |_bacteria, _drug| 0.0,
            )
            .is_none());

        let symptomatic = selection_context();
        let symptomatic_mask = program.selection_candidate_mask(symptomatic, universe);
        let targeted_bacterium = 0usize;
        let targeted = TreatmentSelectionContext {
            identified_bacteria_mask: 1u64 << targeted_bacterium,
            identified_ast_results_ready: true,
            ..symptomatic
        };
        let targeted_mask = program.selection_candidate_mask(targeted, universe);
        program.prophylaxis_drug_mask &= !drug_bit(amoxicillin);
        program.drug_prophylaxis_score[amoxicillin] = 0.0;
        assert_eq!(
            program.selection_candidate_mask(symptomatic, universe),
            symptomatic_mask
        );
        assert_eq!(
            program.selection_candidate_mask(targeted, universe),
            targeted_mask
        );
    }

    #[test]
    fn ready_identified_ast_suppresses_regional_resistance_penalty() {
        let program = TreatmentProgram::from_default_store();
        let bacteria = BACTERIA_LIST
            .iter()
            .position(|&name| name == "escherichia_coli")
            .unwrap();
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "ciprofloxacin")
            .unwrap();
        let pending = TreatmentSelectionContext {
            identified_bacteria_mask: 1u64 << bacteria,
            regional_surveillance_bacteria_mask: 1u64 << bacteria,
            ..selection_context()
        };

        let mut pending_calls = 0usize;
        let mut pending_prevalence = |_bacteria, _drug| {
            pending_calls += 1;
            1.0
        };
        let pending_penalty = program.regional_resistance_penalty(
            &Default::default(),
            pending,
            drug,
            true,
            &mut pending_prevalence,
        );
        assert_eq!(pending_calls, 1);
        assert_eq!(pending_penalty, program.regional_resistance_penalties[0]);

        let ready = TreatmentSelectionContext {
            identified_ast_results_ready: true,
            ..pending
        };
        let mut forbidden_prevalence =
            |_bacteria, _drug| panic!("ready AST must bypass regional prevalence");
        let ready_penalty = program.regional_resistance_penalty(
            &Default::default(),
            ready,
            drug,
            true,
            &mut forbidden_prevalence,
        );
        assert_eq!(ready_penalty, 1.0);
    }

    fn cause_mix(site: u8, counts: &[(usize, usize)]) -> empiric::Surveillance {
        let mut surveillance = empiric::Surveillance::default();
        let exchange = empiric::Exchange::default();
        for &(bacterium, n) in counts {
            for _ in 0..n {
                surveillance.counts.record(0, false, site, bacterium);
            }
        }
        exchange.submit(&mut surveillance.counts);
        surveillance.refresh(&exchange);
        surveillance
    }

    #[test]
    fn empiric_regional_penalty_weights_symptomatic_causes_before_applying_bands() {
        let program = TreatmentProgram::from_default_store();
        let common = 5; // E. coli
        let rare = 6;
        let context = TreatmentSelectionContext {
            active_syndromes: ActiveSyndromeSet::numeric(1),
            regional_surveillance_bacteria_mask: (1 << common) | (1 << rare),
            ..selection_context()
        };
        let mix = cause_mix(1, &[(common, 99), (rare, 1)]);
        let causes = mix.causes(0, false);
        let penalty = |a, b| {
            program.regional_resistance_penalty(causes, context, 0, false, &mut |organism, _| {
                if organism == common {
                    a
                } else if organism == rare {
                    b
                } else {
                    panic!("unrelated organism")
                }
            })
        };
        assert_eq!(penalty(0.0, 1.0), 1.0);
        assert_eq!(penalty(0.2, 1.0), program.regional_resistance_penalties[2]);
        assert_eq!(penalty(0.5, 0.0), program.regional_resistance_penalties[1]);
        assert_eq!(penalty(1.0, 0.0), program.regional_resistance_penalties[0]);
        let identified = TreatmentSelectionContext {
            identified_bacteria_mask: 1 << rare,
            regional_surveillance_bacteria_mask: 1 << rare,
            ..context
        };
        assert_eq!(
            program.regional_resistance_penalty(causes, identified, 0, true, &mut |organism, _| {
                assert_eq!(organism, rare);
                1.0
            }),
            program.regional_resistance_penalties[0]
        );
        let unrelated = TreatmentSelectionContext {
            regional_surveillance_bacteria_mask: 1 << common,
            ..context
        };
        assert_eq!(
            program.regional_resistance_penalty(causes, unrelated, 0, false, &mut |organism, _| {
                assert_eq!(organism, common);
                0.0
            }),
            1.0
        );
    }

    #[test]
    fn severe_hospital_gram_negative_target_uses_reserve_exception_multiplier() {
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let bacteria = BACTERIA_LIST
            .iter()
            .position(|&name| name == "escherichia_coli")
            .unwrap();
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "meropenem")
            .unwrap();
        let ordinary = TreatmentSelectionContext {
            hospitalized: true,
            identified_bacteria_mask: 1u64 << bacteria,
            regional_surveillance_bacteria_mask: 1u64 << bacteria,
            ..selection_context()
        };
        let severe = TreatmentSelectionContext {
            has_sepsis: true,
            ..ordinary
        };
        let score = |context| {
            let mut prevalence = |_bacteria, _drug| 0.0;
            program
                .drug_selection_score(
                    &Default::default(),
                    &science,
                    context,
                    35_039,
                    drug,
                    &mut prevalence,
                )
                .unwrap()
        };

        let ordinary_score = score(ordinary);
        let severe_score = score(severe);
        assert_close(severe_score / ordinary_score, 0.65 / 0.02, 1.0e-12);
    }

    #[test]
    fn carbapenem_stewardship_uses_official_late_indication_boundary() {
        let program = TreatmentProgram::from_default_store();
        let context = selection_context();
        let bacteria = |name| {
            BACTERIA_LIST
                .iter()
                .position(|&candidate| candidate == name)
                .unwrap()
        };
        let drugs = [
            "meropenem",
            "meropenem_vaborbactam",
            "imipenem_c",
            "ertapenem",
        ];
        let always_indicated = [
            "pseudomonas_aeruginosa",
            "acinetobacter_baumannii",
            "stenotrophomonas_maltophilia",
        ];
        let late_indicated = [
            "klebsiella_pneumoniae",
            "enterobacter_spp.",
            "enterobacter_cloacae",
            "serratia_spp.",
            "escherichia_coli",
        ];
        let unrelated = bacteria("staphylococcus_aureus");

        for drug_name in drugs {
            let drug = DRUG_SHORT_NAMES
                .iter()
                .position(|&candidate| candidate == drug_name)
                .unwrap();
            for bacteria_name in always_indicated {
                assert_eq!(
                    program.targeted_pathogen_adjustment(
                        context,
                        bacteria(bacteria_name),
                        drug,
                        0,
                    ),
                    1.0,
                    "{drug_name} must remain indicated for {bacteria_name} before the late boundary"
                );
            }
            for bacteria_name in late_indicated {
                assert_eq!(
                    program.targeted_pathogen_adjustment(
                        context,
                        bacteria(bacteria_name),
                        drug,
                        6_574,
                    ),
                    0.12,
                    "{drug_name} must remain restricted for {bacteria_name} immediately before the boundary"
                );
                assert_eq!(
                    program.targeted_pathogen_adjustment(
                        context,
                        bacteria(bacteria_name),
                        drug,
                        6_575,
                    ),
                    1.0,
                    "{drug_name} must become indicated for {bacteria_name} at the official boundary"
                );
            }
            assert_eq!(
                program.targeted_pathogen_adjustment(context, unrelated, drug, 6_575),
                0.12,
                "the boundary must not remove the restriction for unrelated bacteria"
            );
        }
    }

    #[test]
    fn empiric_reserve_requires_compromised_ordinary_options_or_severe_hospital() {
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let ordinary = DRUG_SHORT_NAMES
            .iter()
            .position(|&d| d == "ceftriaxone")
            .unwrap();
        let reserve = DRUG_SHORT_NAMES
            .iter()
            .position(|&d| d == "meropenem")
            .unwrap();
        let common = 5;
        let rare = 6;
        let mix = cause_mix(4, &[(common, 99), (rare, 1)]);
        let untreated = TreatmentSelectionContext {
            active_syndromes: ActiveSyndromeSet::numeric(1 << 3),
            regional_surveillance_bacteria_mask: (1 << common) | (1 << rare),
            ..selection_context()
        };
        let failed = TreatmentSelectionContext {
            recent_failure_bacteria_mask: 1 << common,
            any_recent_treatment_failure: true,
            ..untreated
        };
        let candidate = |ctx, common_r, rare_r, reserve_r| {
            let mut scores = Vec::new();
            program.choose_drug(
                mix.causes(0, false),
                &science,
                ctx,
                35_039,
                drug_bit(ordinary) | drug_bit(reserve),
                0,
                0,
                &mut scores,
                &mut vec![],
                |b, drug| {
                    if drug == reserve {
                        reserve_r
                    } else if b == common {
                        common_r
                    } else {
                        rare_r
                    }
                },
            );
            scores
                .into_iter()
                .find(|(d, _)| *d as usize == reserve)
                .map(|(_, v)| v)
        };
        assert!(candidate(untreated, 1., 1., 0.).is_none());
        assert!(
            candidate(failed, 0., 0., 1.).is_none(),
            "resistance to the reserve agent cannot open its own gate"
        );
        assert!(
            candidate(failed, 0., 1., 0.).is_none(),
            "a rare cause cannot drive escalation"
        );
        let score = candidate(failed, 0.6, 0., 0.).unwrap();
        assert_close(
            candidate(failed, 0.6, 0., 1.).unwrap() / score,
            program.regional_resistance_penalties[0],
            1e-12,
        );
        let severe = TreatmentSelectionContext {
            hospitalized: true,
            ..untreated
        };
        assert_close(candidate(severe, 0., 0., 0.).unwrap() / score, 0.5, 1e-12);
        let severe_failed = TreatmentSelectionContext {
            hospitalized: true,
            ..failed
        };
        assert_close(
            candidate(severe_failed, 0.6, 0., 0.).unwrap() / score,
            0.5,
            1e-12,
        );
    }

    #[test]
    fn initiation_choice_score_includes_continuous_regional_availability() {
        let mut program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "sulfanilamide")
            .unwrap();
        let timestep = 3_400u64;
        let availability_region = Region::Africa as u8;
        program.syndrome_empiric_score[drug] = 2.0;
        let context = TreatmentSelectionContext {
            age_days: 30 * 365,
            nonsevere_community: false,
            severe_uti: false,
            symptomatic_infection_present: false,
            has_sepsis: false,
            hospitalized: false,
            immunodeficient: false,
            perceived_penicillin_allergy: false,
            active_syndromes: ActiveSyndromeSet::default(),
            identified_bacteria_mask: 0,
            identified_ast_results_ready: false,
            regional_surveillance_bacteria_mask: 0,
            detected_resistance_drug_mask: 0,
            recent_failure_bacteria_mask: 0,
            any_recent_treatment_failure: false,
            toxicity_avoid_drug_mask: 0,
            selection_trigger: TreatmentSelectionTrigger::Routine,
            trigger_exclusion_mask: 0,
        };
        let mut regional_prevalence = |_bacteria: usize, _drug: usize| 0.0;
        let base_score = program
            .drug_selection_score(
                &Default::default(),
                &science,
                context,
                timestep,
                drug,
                &mut regional_prevalence,
            )
            .unwrap();
        let availability = program.drug_availability(drug, timestep, availability_region);
        assert!((0.01..1.0).contains(&availability));

        let mut scores = Vec::new();
        let mut weights = Vec::new();
        let choice = program
            .choose_drug(
                &Default::default(),
                &science,
                context,
                timestep,
                drug_bit(drug),
                availability_region,
                0,
                &mut scores,
                &mut weights,
                |_bacteria, _drug| 0.0,
            )
            .unwrap();
        assert_eq!(choice.drug as usize, drug);
        assert_close(choice.score, base_score * availability, 1.0e-15);
    }

    #[test]
    fn routine_and_failure_switch_scores_ignore_pair_clinical_preference() {
        // BL-08a-(b): the failure switch now runs the ORDINARY selection
        // surface under a forced trigger, so the switch-only
        // `pair_clinical_preference` cache influences no selection at all -
        // routine or forced. This replaces the superseded two-surface test
        // `ordinary_targeted_score_ignores_failure_switch_clinical_preference`,
        // whose premise (a separate switch surface) no longer exists.
        let mut program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let bacteria = BACTERIA_LIST
            .iter()
            .position(|&name| name == "escherichia_coli")
            .unwrap();
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "ceftriaxone")
            .unwrap();
        let pair = bacteria * program.drug_count() + drug;
        let mut routine = selection_context();
        routine.identified_bacteria_mask = 1u64 << bacteria;
        routine.regional_surveillance_bacteria_mask = 1u64 << bacteria;
        let failure_switch = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::TreatmentFailure,
            trigger_exclusion_mask: 0,
            ..routine
        };
        let timestep = 35_039u64;

        program.pair_clinical_preference[pair] = 1.0;
        let mut regional_prevalence = |_bacteria: usize, _drug: usize| 0.0;
        let routine_baseline = program
            .drug_selection_score(
                &Default::default(),
                &science,
                routine,
                timestep,
                drug,
                &mut regional_prevalence,
            )
            .unwrap();
        let switch_baseline = program
            .drug_selection_score(
                &Default::default(),
                &science,
                failure_switch,
                timestep,
                drug,
                &mut regional_prevalence,
            )
            .unwrap();

        program.pair_clinical_preference[pair] = 97.0;
        let mut regional_prevalence = |_bacteria: usize, _drug: usize| 0.0;
        let routine_changed = program
            .drug_selection_score(
                &Default::default(),
                &science,
                routine,
                timestep,
                drug,
                &mut regional_prevalence,
            )
            .unwrap();
        let switch_changed = program
            .drug_selection_score(
                &Default::default(),
                &science,
                failure_switch,
                timestep,
                drug,
                &mut regional_prevalence,
            )
            .unwrap();

        assert_eq!(routine_changed.to_bits(), routine_baseline.to_bits());
        assert_eq!(switch_changed.to_bits(), switch_baseline.to_bits());
        assert_eq!(switch_baseline.to_bits(), routine_baseline.to_bits());
    }

    #[test]
    fn failure_switch_trigger_exclusions_apply_only_to_the_forced_surface() {
        // BL-08a-(b) rule: the forced failure switch excludes the failing
        // current regimen and the drug_failure_memory_days recently-used set
        // from the ORDINARY candidate mask; the routine surface is untouched
        // by those exclusions (they are keyed on the trigger, never on the
        // mask field alone).
        let program = TreatmentProgram::from_default_store();
        let drug_a = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "amoxicillin")
            .unwrap();
        let drug_b = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "ciprofloxacin")
            .unwrap();
        let exclusions = drug_bit(drug_a) | drug_bit(drug_b);
        let failure_switch = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::TreatmentFailure,
            trigger_exclusion_mask: exclusions,
            ..selection_context()
        };
        let universe = program.prescribable_drug_mask;
        let routine_mask = program.selection_candidate_mask(selection_context(), universe);
        let switch_mask = program.selection_candidate_mask(failure_switch, universe);
        assert_eq!(
            switch_mask & !routine_mask,
            0,
            "a trigger can only remove candidates"
        );
        assert_eq!(routine_mask & !switch_mask, exclusions & routine_mask);
        let routine_with_mask = TreatmentSelectionContext {
            trigger_exclusion_mask: exclusions,
            ..selection_context()
        };
        assert_eq!(
            program.selection_candidate_mask(routine_with_mask, universe),
            routine_mask,
            "the routine surface ignores trigger exclusions entirely"
        );
    }

    #[test]
    fn failure_switch_scores_do_not_stage_hidden_information() {
        // BL-08a-(b) information boundary: an unidentified failure switch is
        // empiric in information state. The forced trigger must not change
        // information staging: for an unidentified (empiric) context the
        // candidate mask and every candidate score are bit-identical to the
        // routine surface's, so the switch consumes no hidden true-organism
        // potency or preference that the routine path does not.
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let plausible_uti_organism = BACTERIA_LIST
            .iter()
            .position(|&name| name == "escherichia_coli")
            .unwrap();
        let uti = ActiveSyndromeSet::numeric(1u16);
        let mut context = selection_context();
        context.active_syndromes = uti;
        context.regional_surveillance_bacteria_mask = 1u64 << plausible_uti_organism;
        assert_eq!(context.identified_bacteria_mask, 0);
        let forced = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::TreatmentFailure,
            trigger_exclusion_mask: 0,
            ..context
        };
        let universe = program.prescribable_drug_mask;
        let routine_mask = program.selection_candidate_mask(context, universe);
        let forced_mask = program.selection_candidate_mask(forced, universe);
        assert_eq!(forced_mask, routine_mask);
        let timestep = 35_039u64;
        let mut scored = 0usize;
        for drug in 0..program.drug_count() {
            if routine_mask & drug_bit(drug) == 0 {
                continue;
            }
            let mut routine_prevalence = |_bacteria: usize, _drug: usize| 0.0;
            let routine_score = program.drug_selection_score(
                &Default::default(),
                &science,
                context,
                timestep,
                drug,
                &mut routine_prevalence,
            );
            let mut forced_prevalence = |_bacteria: usize, _drug: usize| 0.0;
            let forced_score = program.drug_selection_score(
                &Default::default(),
                &science,
                forced,
                timestep,
                drug,
                &mut forced_prevalence,
            );
            assert_eq!(
                routine_score.map(f64::to_bits),
                forced_score.map(f64::to_bits),
                "drug {drug} staged differently under the forced trigger"
            );
            if routine_score.is_some() {
                scored += 1;
            }
        }
        assert!(scored > 0, "the fixture must score at least one candidate");
    }

    #[test]
    fn forced_switch_and_restart_use_only_eligible_signalled_ordinary_options() {
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let drug = |name: &str| DRUG_SHORT_NAMES.iter().position(|&d| d == name).unwrap();
        let reserve = drug("meropenem");
        let local = drug("nitrofurantoin");
        let weak = drug("amoxicillin");
        let b = 5;
        let mix = cause_mix(1, &[(b, 50)]);
        let failed = TreatmentSelectionContext {
            active_syndromes: ActiveSyndromeSet::numeric(1),
            regional_surveillance_bacteria_mask: 1 << b,
            recent_failure_bacteria_mask: 1 << b,
            any_recent_treatment_failure: true,
            ..selection_context()
        };
        let universe = drug_bit(reserve) | drug_bit(local) | drug_bit(weak);
        let eligible = |ctx, local_r, other_r| {
            let mut scores = Vec::new();
            program.choose_drug(
                mix.causes(0, false),
                &science,
                ctx,
                35_039,
                universe,
                0,
                0,
                &mut scores,
                &mut vec![],
                |_, d| if d == local { local_r } else { other_r },
            );
            scores.iter().any(|&(d, _)| d as usize == reserve)
        };
        for trigger in [
            TreatmentSelectionTrigger::Routine,
            TreatmentSelectionTrigger::TreatmentFailure,
            TreatmentSelectionTrigger::Restart {
                preferred_drug: Some(reserve as u8),
            },
        ] {
            let ctx = TreatmentSelectionContext {
                selection_trigger: trigger,
                ..failed
            };
            assert!(!eligible(ctx, 0., 1.));
            assert!(eligible(ctx, 0.7, 0.));
            assert!(!eligible(
                TreatmentSelectionContext {
                    any_recent_treatment_failure: false,
                    recent_failure_bacteria_mask: 0,
                    ..ctx
                },
                1.,
                1.
            ));
            assert!(!eligible(
                TreatmentSelectionContext {
                    toxicity_avoid_drug_mask: drug_bit(reserve),
                    ..ctx
                },
                1.,
                1.
            ));
        }
        let switch = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::TreatmentFailure,
            trigger_exclusion_mask: drug_bit(local),
            ..failed
        };
        assert!(
            !eligible(switch, 1., 0.),
            "excluded treatment contributes no evidence"
        );
        assert!(!eligible(
            TreatmentSelectionContext {
                trigger_exclusion_mask: universe & !drug_bit(reserve),
                ..switch
            },
            1.,
            1.
        ));
        let threshold = program.regional_resistance_thresholds[1];
        assert!(eligible(failed, threshold, threshold));
        assert!(!eligible(failed, threshold - 0.001, threshold - 0.001));
    }

    #[test]
    fn sepsis_bypasses_both_prophylaxis_and_the_no_indication_penalty() {
        let program = TreatmentProgram::from_default_store();
        let mut start = context();
        start.symptomatic_infection_present = false;
        start.has_sepsis = true;
        let expected = program.antibiotic_initiation_base_log_odds
            + program.antibiotic_initiation_log_odds_sepsis
            + program.antibiotic_initiation_log_odds_by_region[start.region_living as usize];
        assert_close(
            program.initiation_probability(start, 5),
            logistic(expected),
            1e-12,
        );
        let mut selection = selection_context();
        selection.has_sepsis = true;
        selection.symptomatic_infection_present = false;
        selection.immunodeficient = true;
        let pool = program.selection_candidate_mask(selection, program.prescribable_drug_mask);
        assert_ne!(pool & !program.prophylaxis_drug_mask, 0);
        let mut ordinary = selection;
        ordinary.has_sepsis = false;
        assert_eq!(
            program.selection_candidate_mask(ordinary, program.prescribable_drug_mask)
                & !program.prophylaxis_drug_mask,
            0
        );
    }

    #[test]
    fn toxicity_cannot_be_bypassed_by_restart_or_empiric_selection() {
        let program = TreatmentProgram::from_default_store();
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&n| n == "amoxicillin")
            .unwrap();
        let bit = drug_bit(drug);
        for identified in [0, 1] {
            for trigger in [
                TreatmentSelectionTrigger::Routine,
                TreatmentSelectionTrigger::TreatmentFailure,
                TreatmentSelectionTrigger::Restart {
                    preferred_drug: Some(drug as u8),
                },
            ] {
                let mut ctx = selection_context();
                ctx.identified_bacteria_mask = identified;
                ctx.selection_trigger = trigger;
                assert_ne!(program.selection_candidate_mask(ctx, bit), 0);
                ctx.toxicity_avoid_drug_mask = bit;
                assert_eq!(program.selection_candidate_mask(ctx, bit), 0);
            }
        }
    }

    #[test]
    fn restart_trigger_prefers_stopped_drug_only_when_it_survives_scores() {
        // BL-08a-(b) rule: the restart fallback runs the ordinary surface.
        // The previously-stopped drug is selected ONLY if it survives the
        // ordinary scored candidate list; otherwise the ordinary weighted
        // draw decides, exactly as a routine start would.
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let uti = ActiveSyndromeSet::numeric(1u16);
        let preferred = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "nitrofurantoin")
            .unwrap();
        let reserve_drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "meropenem")
            .unwrap();
        let mut context = selection_context();
        context.active_syndromes = uti;
        let restart_preferred = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::Restart {
                preferred_drug: Some(preferred as u8),
            },
            trigger_exclusion_mask: 0,
            ..context
        };
        let mut scores = Vec::new();
        let mut weights = Vec::new();
        let universe = program.prescribable_drug_mask;
        let mask = program.selection_candidate_mask(restart_preferred, universe);
        assert_ne!(mask & drug_bit(preferred), 0);
        let mut plain_prevalence = |_bacteria: usize, _drug: usize| 0.0;
        assert!(program
            .drug_selection_score(
                &Default::default(),
                &science,
                restart_preferred,
                35_039,
                preferred,
                &mut plain_prevalence
            )
            .is_some());
        for draw in [0u64, 1, 0x0123_4567_89AB_CDEF, u64::MAX] {
            let choice = program
                .choose_drug(
                    &Default::default(),
                    &science,
                    restart_preferred,
                    35_039,
                    universe,
                    Region::NorthAmerica as u8,
                    draw,
                    &mut scores,
                    &mut weights,
                    |_bacteria, _drug| 0.0,
                )
                .expect("the ordinary surface must offer a UTI candidate");
            assert_eq!(choice.drug as usize, preferred);
        }
        let restart_reserve = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::Restart {
                preferred_drug: Some(reserve_drug as u8),
            },
            trigger_exclusion_mask: 0,
            ..context
        };
        let routine_no_preferred = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::Restart {
                preferred_drug: None,
            },
            ..context
        };
        assert_eq!(
            program.selection_candidate_mask(restart_reserve, universe) & drug_bit(reserve_drug),
            0
        );
        for draw in [0u64, 7, 0x0123_4567_89AB_CDEF] {
            let reserve_choice = program
                .choose_drug(
                    &Default::default(),
                    &science,
                    restart_reserve,
                    35_039,
                    universe,
                    Region::NorthAmerica as u8,
                    draw,
                    &mut scores,
                    &mut weights,
                    |_bacteria, _drug| 0.0,
                )
                .expect("a non-reserve UTI candidate must exist");
            assert_ne!(reserve_choice.drug as usize, reserve_drug);
            let plain_choice = program
                .choose_drug(
                    &Default::default(),
                    &science,
                    routine_no_preferred,
                    35_039,
                    universe,
                    Region::NorthAmerica as u8,
                    draw,
                    &mut scores,
                    &mut weights,
                    |_bacteria, _drug| 0.0,
                )
                .expect("a non-reserve UTI candidate must exist");
            assert_eq!(reserve_choice.drug, plain_choice.drug);
            assert_eq!(reserve_choice.score.to_bits(), plain_choice.score.to_bits());
        }
    }

    #[test]
    fn failure_switch_never_selects_regionally_unavailable_drug() {
        // BL-08a-(b) replacement of the superseded simplified-rescue
        // availability test: the forced failure switch runs through
        // `choose_drug`, whose candidate mask is intersected with the
        // region's available mask, so a drug that is not available in the
        // person's availability region can never be switched to - on the
        // old surface this held through `drug_available`; on the ordinary
        // surface it holds through the availability mask and the
        // availability score multiplier.
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "teicoplanin")
            .unwrap();
        let timestep = 35_039u64;
        assert!(program.drug_available(drug, timestep, Region::NorthAmerica as u8));
        assert!(!program.drug_available(drug, timestep, Region::Africa as u8));
        let failure_switch = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::TreatmentFailure,
            trigger_exclusion_mask: 0,
            ..selection_context()
        };
        let north_america_available =
            program.available_drug_masks(timestep)[Region::NorthAmerica as usize];
        let africa_available = program.available_drug_masks(timestep)[Region::Africa as usize];
        assert!(north_america_available & drug_bit(drug) != 0);
        assert_eq!(africa_available & drug_bit(drug), 0);
        assert_eq!(
            program.selection_candidate_mask(failure_switch, africa_available) & drug_bit(drug),
            0
        );
        let mut scores = Vec::new();
        let mut weights = Vec::new();
        for draw in [0u64, 1, 0x9E37_79B9_7F4A_7C15, u64::MAX] {
            let african_choice = program
                .choose_drug(
                    &Default::default(),
                    &science,
                    failure_switch,
                    timestep,
                    africa_available,
                    Region::Africa as u8,
                    draw,
                    &mut scores,
                    &mut weights,
                    |_bacteria, _drug| 0.0,
                )
                .map(|choice| choice.drug as usize);
            assert_ne!(african_choice, Some(drug));
        }
    }

    #[test]
    fn recognition_year_uses_official_365_day_calendar() {
        assert_eq!(recognition_day_from_year(1929.0), 0);
        assert_eq!(recognition_day_from_year(1930.0), 0);
        assert_eq!(recognition_day_from_year(1940.0), 3_650);
        assert_eq!(recognition_day_from_year(1940.5), 3_833);
    }

    #[test]
    fn active_syndrome_projection_filters_boundaries_and_deduplicates_full_domain() {
        let mut excluded = ActiveSyndromeAccumulator::default();
        excluded.observe(0, INFECTION_EPS, true, 1);
        excluded.observe(1, f64::from_bits(INFECTION_EPS.to_bits() + 1), false, 2);
        excluded.observe(2, f64::from_bits(INFECTION_EPS.to_bits() + 1), true, 0);
        excluded.observe(3, f64::NAN, true, 3);
        assert!(
            excluded.finish().is_empty(),
            "exact EPS, NaN, asymptomatic records, and syndrome zero are invisible"
        );

        let mut duplicates = ActiveSyndromeAccumulator::default();
        for bacteria in (0..BACTERIA_COUNT).rev() {
            duplicates.observe(
                bacteria,
                f64::from_bits(INFECTION_EPS.to_bits() + 1),
                true,
                4,
            );
        }
        let set = duplicates.finish();
        assert!(set.is_only(4));
        assert_eq!(set.len(), 1);
        assert_eq!(set.ordered().collect::<Vec<_>>(), vec![4]);
        assert_eq!(
            set.raw_word() >> (ACTIVE_SYNDROME_MASK_SHIFT + ACTIVE_SYNDROME_COUNT),
            0,
            "reserved high bits must remain zero"
        );
    }

    #[test]
    fn active_syndrome_order_preserves_first_bacterium_float_order() {
        let successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
        let mut accumulator = ActiveSyndromeAccumulator::default();
        // Deliberately observe in reverse linked-list order. Final order is
        // still the first qualifying BACTERIA_LIST position: 4, 9, 2.
        accumulator.observe(7, successor, true, 2);
        accumulator.observe(2, successor, true, 9);
        accumulator.observe(0, successor, true, 4);
        accumulator.observe(8, successor, true, 4);
        let active_syndromes = accumulator.finish();
        assert_eq!(
            active_syndromes.ordered().collect::<Vec<_>>(),
            vec![4, 9, 2]
        );
        assert!(active_syndromes.contains(2));
        assert!(active_syndromes.contains(4));
        assert!(active_syndromes.contains(9));
        assert_eq!(active_syndromes.len(), 3);

        let mut program = TreatmentProgram::from_default_store();
        let drug = 0usize;
        let stride = program.drug_count();
        let first = 0.339_980_150_676_902_8f64;
        let second = 15.198_159_466_029_548f64;
        let third = 1.004_720_193_750_818_3f64;
        program.syndrome_empiric_score[4 * stride + drug] = first;
        program.syndrome_empiric_score[9 * stride + drug] = second;
        program.syndrome_empiric_score[2 * stride + drug] = third;
        let (signal, actual) = program.active_syndrome_empiric_multiplier(
            active_syndromes,
            drug,
            u32::MAX as u64,
            1.0,
        );
        assert!(signal, "scores above one are empiric signals");
        let official_order = (first * second) * third;
        let numeric_id_order = (third * first) * second;
        assert_eq!(official_order.to_bits(), 0x4014_C40E_A5F6_A7C0);
        assert_eq!(numeric_id_order.to_bits(), 0x4014_C40E_A5F6_A7BF);
        assert_eq!(actual.to_bits(), official_order.to_bits());
        assert_ne!(
            actual.to_bits(),
            numeric_id_order.to_bits(),
            "the guard must distinguish first-bacterium order from numeric syndrome order"
        );
    }

    #[test]
    fn active_syndrome_projection_ignores_out_of_domain_id() {
        let mut accumulator = ActiveSyndromeAccumulator::default();
        accumulator.observe(0, INFECTION_EPS + 1.0, true, SYNDROME_COUNT);
        accumulator.observe(0, INFECTION_EPS + 1.0, true, usize::MAX);
        assert!(accumulator.finish().is_empty());
    }

    #[test]
    fn sepsis_urgency_is_independent_of_symptom_and_site_information() {
        let program = TreatmentProgram::from_default_store();
        let sepsis = TreatmentInitiationContext {
            has_sepsis: true,
            symptomatic_infection_present: false,
            ..context()
        };
        let p = program.initiation_probability(sepsis, 2);
        assert_close(p, logistic(2.6), 1e-14);
        for site in 1..=10 {
            let symptomatic = TreatmentInitiationContext {
                symptomatic_infection_present: true,
                dominant_syndrome_class: site + 1,
                ..sepsis
            };
            assert_eq!(program.initiation_probability(symptomatic, 2), p);
        }
        let urgent = TreatmentInitiationContext {
            dominant_syndrome_class: 8,
            ..context()
        };
        let mild = TreatmentInitiationContext {
            nonsevere_community: true,
            ..urgent
        };
        let odds = |c| {
            let p = program.initiation_probability(c, 3);
            p / (1.0 - p)
        };
        assert_close(odds(mild) / odds(urgent), 0.1, 1e-14);
        assert_ne!(mild.key(), urgent.key());
    }

    #[test]
    fn severe_uti_changes_only_the_empirical_local_drug_weights() {
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let index = |name| DRUG_SHORT_NAMES.iter().position(|&n| n == name).unwrap();
        let score = |ctx, d| {
            program.drug_selection_score(
                &Default::default(),
                &science,
                ctx,
                35039,
                d,
                &mut |_, _| 0.0,
            )
        };
        for hospitalized in [false, true] {
            let base = TreatmentSelectionContext {
                active_syndromes: ActiveSyndromeSet::numeric(1),
                symptomatic_infection_present: true,
                hospitalized,
                has_sepsis: false,
                identified_bacteria_mask: 0,
                ..selection_context()
            };
            let severe = TreatmentSelectionContext {
                severe_uti: true,
                ..base
            };
            for name in ["nitrofurantoin", "fosfomycin"] {
                let d = index(name);
                assert_eq!(
                    score(severe, d),
                    Some(
                        score(base, d).unwrap()
                            * program.severe_uti_local_score[hospitalized as usize]
                    )
                );
                let targeted = TreatmentSelectionContext {
                    identified_bacteria_mask: 1,
                    ..base
                };
                assert_eq!(
                    score(targeted, d),
                    score(
                        TreatmentSelectionContext {
                            severe_uti: true,
                            ..targeted
                        },
                        d
                    )
                );
                assert!(!uti_local_allowed(TreatmentSelectionContext {
                    has_sepsis: true,
                    ..severe
                }));
            }
            assert_eq!(
                score(base, index("ceftriaxone")),
                score(severe, index("ceftriaxone"))
            );
        }
    }

    #[test]
    fn community_score_reduction_and_oral_cefuroxime_share_the_placement_rule() {
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let ctx = TreatmentSelectionContext {
            active_syndromes: ActiveSyndromeSet::numeric(1 << 6),
            ..selection_context()
        };
        let mild = TreatmentSelectionContext {
            nonsevere_community: true,
            ..ctx
        };
        let drug = |s: &str| DRUG_SHORT_NAMES.iter().position(|&name| name == s).unwrap();
        let score = |c, d| {
            program
                .drug_selection_score(
                    &Default::default(),
                    &science,
                    c,
                    35039,
                    drug(d),
                    &mut |_, _| 0.0,
                )
                .unwrap()
        };
        assert!(!program.requires_parenteral_placement(drug("cefuroxime"), true));
        assert!(program.requires_parenteral_placement(drug("cefuroxime"), false));
        assert_eq!(score(mild, "cefuroxime"), score(ctx, "cefuroxime"));
        for name in ["cefepime", "ampicillin_sulbactam"] {
            assert!(program.requires_parenteral_placement(drug(name), true));
            assert_close(score(mild, name) / score(ctx, name), 0.2, 1e-14);
        }
        for name in ["azithromycin", "ciprofloxacin"] {
            assert!(score(mild, name) > 0.5);
        }
        assert!(score(mild, "sulfanilamide") < 0.001);
    }

    #[test]
    fn clinical_signal_and_reserve_shortlist_have_independent_cutoffs() {
        let mut program = TreatmentProgram::from_default_store();
        let context = TreatmentSelectionContext {
            active_syndromes: ActiveSyndromeSet::numeric(1 << 6),
            ..selection_context()
        };
        let drug = 0;
        let pair = 7 * program.drug_count() + drug;
        for score in [0.0, 0.01, 0.7, 1.0, 1.001, 3.0] {
            program.syndrome_empiric_score[pair] = score;
            assert_eq!(
                program.empiric_template(context, drug, 35039, EMPIRIC_FALLBACK_SCORE),
                (score > 0.01, score)
            );
            assert_eq!(
                program.empiric_template(context, drug, 35039, 1.0),
                (score > 1.0, score)
            );
        }
    }

    #[test]
    fn dominant_syndrome_class_maps_production_ids_and_round_trips_class_eleven() {
        let mut program = TreatmentProgram::from_default_store();
        program.syndrome_initiation_multiplier.fill(1.0);
        assert_eq!(
            program.dominant_syndrome_class(ActiveSyndromeSet::default()),
            0
        );

        program.syndrome_initiation_multiplier[1] = 2.0;
        let syndrome_one = ActiveSyndromeSet::numeric(1 << 0);
        assert_eq!(program.dominant_syndrome_class(syndrome_one), 2);

        program.syndrome_initiation_multiplier[10] = 3.0;
        let syndrome_ten = ActiveSyndromeSet::numeric(1 << 9);
        assert_eq!(program.dominant_syndrome_class(syndrome_ten), 11);

        let mut mapped = context();
        mapped.dominant_syndrome_class = 11;
        let round_trip = TreatmentInitiationContext::from_key(mapped.key());
        assert_eq!(round_trip, mapped);

        let mut baseline = mapped;
        baseline.dominant_syndrome_class = 0;
        let baseline_probability = program.initiation_probability(baseline, 5);
        let mapped_probability = program.initiation_probability(round_trip, 5);
        let expected =
            baseline_probability * 3.0 / (1.0 - baseline_probability + baseline_probability * 3.0);
        assert_close(mapped_probability, expected, 1.0e-12);
    }

    fn dense_selection_candidate(
        program: &TreatmentProgram,
        context: TreatmentSelectionContext,
        timestep: u64,
        availability_region: u8,
        drug: usize,
    ) -> bool {
        if !program.drug_available(drug, timestep, availability_region)
            || (context.perceived_penicillin_allergy
                && program.penicillin_allergy_mask & drug_bit(drug) != 0)
            || (context.detected_resistance_drug_mask | context.toxicity_avoid_drug_mask)
                & drug_bit(drug)
                != 0
        {
            return false;
        }
        let targeted = context.identified_bacteria_mask != 0;
        let prophylaxis = !context.has_sepsis
            && !context.symptomatic_infection_present
            && context.immunodeficient;
        let empiric = !targeted;
        if !program.drug_allowed(context, drug, targeted, empiric, prophylaxis) {
            return false;
        }
        let reserve = program.drug_flags[drug] & DRUG_RESERVE != 0;
        if empiric && prophylaxis {
            let prophylaxis_score = program.drug_prophylaxis_score[drug];
            !reserve && prophylaxis_score.is_finite() && prophylaxis_score > 0.0
        } else {
            !(empiric
                && reserve
                && !context.any_recent_treatment_failure
                && !severe_hospital_gram_negative_context(context))
        }
    }

    #[test]
    fn uti_local_eligibility_matches_independent_exhaustive_truth_table() {
        let program = TreatmentProgram::from_default_store();
        let local_drugs = ["nitrofurantoin", "fosfomycin"].map(|name| {
            DRUG_SHORT_NAMES
                .iter()
                .position(|&candidate| candidate == name)
                .unwrap()
        });
        let e_coli = BACTERIA_LIST
            .iter()
            .position(|&name| name == "escherichia_coli")
            .unwrap();
        let triggers = [
            TreatmentSelectionTrigger::Routine,
            TreatmentSelectionTrigger::TreatmentFailure,
            TreatmentSelectionTrigger::Restart {
                preferred_drug: Some(local_drugs[0] as u8),
            },
        ];

        for syndrome_mask in 0..=ACTIVE_SYNDROME_MASK {
            let active_syndromes = ActiveSyndromeSet::numeric(syndrome_mask);
            let expected = syndrome_mask == 1;
            for has_sepsis in [false, true] {
                for identified in [false, true] {
                    for selection_trigger in triggers {
                        let context = TreatmentSelectionContext {
                            active_syndromes,
                            symptomatic_infection_present: syndrome_mask != 0,
                            nonsevere_community: false,
                            severe_uti: false,
                            has_sepsis,
                            identified_bacteria_mask: if identified { 1u64 << e_coli } else { 0 },
                            regional_surveillance_bacteria_mask: 1u64 << e_coli,
                            selection_trigger,
                            ..selection_context()
                        };
                        let frontier = program
                            .selection_candidate_mask(context, program.prescribable_drug_mask);
                        for &drug in &local_drugs {
                            assert_eq!(
                                frontier & drug_bit(drug) != 0,
                                expected && !has_sepsis,
                                "mask={syndrome_mask:010b} sepsis={has_sepsis} identified={identified} trigger={selection_trigger:?} drug={}",
                                DRUG_SHORT_NAMES[drug]
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn mixed_syndrome_restart_preference_cannot_bypass_uti_local_gate() {
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let nitrofurantoin = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "nitrofurantoin")
            .unwrap();
        let context = TreatmentSelectionContext {
            active_syndromes: ActiveSyndromeSet::numeric((1 << 0) | (1 << 1)),
            selection_trigger: TreatmentSelectionTrigger::Restart {
                preferred_drug: Some(nitrofurantoin as u8),
            },
            ..selection_context()
        };
        let mut scores = Vec::new();
        let mut weights = Vec::new();
        assert!(program
            .choose_drug(
                &Default::default(),
                &science,
                context,
                u32::MAX as u64,
                drug_bit(nitrofurantoin),
                0,
                0x0823_0000_0000_0001,
                &mut scores,
                &mut weights,
                |_bacteria, _drug| 0.0,
            )
            .is_none());
        assert!(scores.is_empty());
    }

    #[test]
    fn uti_local_shared_selector_covers_modes_triggers_and_both_drugs() {
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let e_coli = BACTERIA_LIST
            .iter()
            .position(|&name| name == "escherichia_coli")
            .unwrap();
        let local_drugs = ["nitrofurantoin", "fosfomycin"].map(|name| {
            DRUG_SHORT_NAMES
                .iter()
                .position(|&candidate| candidate == name)
                .unwrap()
        });
        for identified in [false, true] {
            for selection_trigger in [
                TreatmentSelectionTrigger::Routine,
                TreatmentSelectionTrigger::TreatmentFailure,
                TreatmentSelectionTrigger::Restart {
                    preferred_drug: Some(local_drugs[0] as u8),
                },
            ] {
                for &drug in &local_drugs {
                    for (syndrome_mask, expected) in [(1u16, true), (3u16, false)] {
                        let context = TreatmentSelectionContext {
                            active_syndromes: ActiveSyndromeSet::numeric(syndrome_mask),
                            identified_bacteria_mask: if identified { 1u64 << e_coli } else { 0 },
                            regional_surveillance_bacteria_mask: 1u64 << e_coli,
                            selection_trigger,
                            ..selection_context()
                        };
                        let mut scores = Vec::new();
                        let mut weights = Vec::new();
                        let choice = program.choose_drug(
                            &Default::default(),
                            &science,
                            context,
                            u32::MAX as u64,
                            drug_bit(drug),
                            0,
                            0x0823_0000_0000_0003,
                            &mut scores,
                            &mut weights,
                            |_bacteria, _drug| 0.0,
                        );
                        assert_eq!(
                            choice.map(|selected| selected.drug as usize),
                            expected.then_some(drug),
                            "identified={identified} trigger={selection_trigger:?} drug={} syndrome_mask={syndrome_mask:010b}",
                            DRUG_SHORT_NAMES[drug]
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn topical_slot_never_enters_the_formulary_or_the_selection_pool() {
        let program = TreatmentProgram::from_default_store();
        let science = V3ScientificProgram::from_default_store();
        let topical = 45;
        assert_eq!(DRUG_SHORT_NAMES[topical], "retapamulin");
        assert_eq!(DRUG_SHORT_NAMES[46], "fusidic_a");
        assert_eq!(program.prescribable_drug_mask.count_ones(), 61);
        for (idx, name) in DRUG_SHORT_NAMES.iter().enumerate() {
            assert_eq!(program.prescribable(idx), *name != "retapamulin");
        }
        for day in [0, 28_404, 28_405, 35_039, u32::MAX as u64] {
            for mask in program.available_drug_masks(day) {
                assert_eq!(mask & drug_bit(topical), 0);
            }
        }
        let staph = BACTERIA_LIST
            .iter()
            .position(|&name| name == "staphylococcus_aureus")
            .unwrap();
        for identified in [0, 1u64 << staph] {
            for trigger in [
                TreatmentSelectionTrigger::Routine,
                TreatmentSelectionTrigger::TreatmentFailure,
                TreatmentSelectionTrigger::Restart {
                    preferred_drug: Some(topical as u8),
                },
            ] {
                let skin = TreatmentSelectionContext {
                    active_syndromes: ActiveSyndromeSet::numeric(1 << 1),
                    identified_bacteria_mask: identified,
                    selection_trigger: trigger,
                    ..selection_context()
                };
                // Even a caller supplying an unfiltered list cannot restore it.
                assert_eq!(program.selection_candidate_mask(skin, drug_bit(topical)), 0);
                assert!(program
                    .choose_drug(
                        &Default::default(),
                        &science,
                        skin,
                        35_039,
                        drug_bit(topical),
                        0,
                        0,
                        &mut Vec::new(),
                        &mut Vec::new(),
                        |_, _| 0.
                    )
                    .is_none());
                assert_ne!(program.selection_candidate_mask(skin, drug_bit(46)), 0);
                let choose = |context| {
                    program
                        .choose_drug(
                            &Default::default(),
                            &science,
                            context,
                            35_039,
                            drug_bit(topical) | drug_bit(46),
                            0,
                            0,
                            &mut Vec::new(),
                            &mut Vec::new(),
                            |_, _| 0.,
                        )
                        .map(|choice| choice.drug)
                };
                assert_eq!(choose(skin), Some(46));
                let bone = TreatmentSelectionContext {
                    active_syndromes: ActiveSyndromeSet::numeric(1 << 8),
                    ..skin
                };
                assert_eq!(choose(bone), (identified != 0).then_some(46));
                let septic = TreatmentSelectionContext {
                    has_sepsis: true,
                    ..skin
                };
                assert_eq!(program.selection_candidate_mask(septic, drug_bit(46)), 0);
            }
        }
    }

    #[test]
    fn adjacent_niche_agent_boundaries_remain_unchanged() {
        let program = TreatmentProgram::from_default_store();
        let drug = |name| {
            DRUG_SHORT_NAMES
                .iter()
                .position(|&candidate| candidate == name)
                .unwrap()
        };
        let furazolidone = drug("furazolidone");
        let fusidic = drug("fusidic_a");
        for (syndrome, allowed) in [(7, furazolidone), (2, fusidic)] {
            let context = TreatmentSelectionContext {
                active_syndromes: ActiveSyndromeSet::numeric(1 << (syndrome - 1)),
                ..selection_context()
            };
            let frontier = program.selection_candidate_mask(context, drug_bit(allowed));
            assert_ne!(
                frontier & drug_bit(allowed),
                0,
                "{} pure syndrome {syndrome}",
                DRUG_SHORT_NAMES[allowed]
            );

            let mixed = TreatmentSelectionContext {
                active_syndromes: ActiveSyndromeSet::numeric(
                    (1 << (syndrome - 1)) | (1 << ((syndrome % ACTIVE_SYNDROME_COUNT) + 1 - 1)),
                ),
                ..context
            };
            assert_eq!(
                program.selection_candidate_mask(mixed, drug_bit(allowed)) & drug_bit(allowed),
                0,
                "{} mixed-syndrome exclusion",
                DRUG_SHORT_NAMES[allowed]
            );
        }
    }

    #[test]
    fn selection_candidate_frontier_matches_dense_rejections() {
        let program = TreatmentProgram::from_default_store();
        let bacteria_mask = if BACTERIA_LIST.len() == u64::BITS as usize {
            u64::MAX
        } else {
            (1u64 << BACTERIA_LIST.len()) - 1
        };
        for sample in 0..2_048u64 {
            let a = splitmix64(sample ^ 0xA076_1D64_78BD_642F);
            let b = splitmix64(a ^ 0xE703_7ED1_A0B4_28DB);
            let c = splitmix64(b ^ 0x8EBC_6AF0_9C88_C6E3);
            let recent_failure_bacteria_mask = c & bacteria_mask;
            let active_syndromes = ActiveSyndromeSet::numeric((b as u16) & ACTIVE_SYNDROME_MASK);
            let context = TreatmentSelectionContext {
                age_days: (a as u32) % 40_000,
                symptomatic_infection_present: !active_syndromes.is_empty(),
                nonsevere_community: false,
                severe_uti: false,
                has_sepsis: a & 2 != 0,
                hospitalized: a & 4 != 0,
                immunodeficient: a & 8 != 0,
                perceived_penicillin_allergy: a & 16 != 0,
                active_syndromes,
                identified_bacteria_mask: if a & 32 != 0 { c & bacteria_mask } else { 0 },
                identified_ast_results_ready: false,
                regional_surveillance_bacteria_mask: c & bacteria_mask,
                detected_resistance_drug_mask: b & program.prescribable_drug_mask,
                recent_failure_bacteria_mask,
                any_recent_treatment_failure: recent_failure_bacteria_mask != 0,
                toxicity_avoid_drug_mask: a & program.prescribable_drug_mask,
                selection_trigger: TreatmentSelectionTrigger::Routine,
                trigger_exclusion_mask: 0,
            };
            let availability_region = (sample as u8) % TREATMENT_AVAILABILITY_REGION_COUNT as u8;
            for timestep in [0, 3_650, 14_610, 25_550, u32::MAX as u64] {
                let frontier = program.selection_candidate_mask(
                    context,
                    program.available_drug_mask(timestep, availability_region),
                );
                for drug in 0..program.drug_count() {
                    assert_eq!(
                        frontier & drug_bit(drug) != 0,
                        dense_selection_candidate(
                            &program,
                            context,
                            timestep,
                            availability_region,
                            drug,
                        ),
                        "sample={sample} timestep={timestep} drug={drug}"
                    );
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "used all 4294967295 treatment record IDs")]
    fn a_record_never_takes_the_list_end_marker_as_its_id() {
        assert_eq!(next_record_id(NO_RECORD as usize - 1), NO_RECORD - 1);
        next_record_id(NO_RECORD as usize);
    }

    #[test]
    fn sparse_exposure_store_preserves_current_trace_and_history_states() {
        let program = TreatmentProgram::from_default_store();
        let mut store = TreatmentExposureStore::new(4);
        let drug = 3;
        assert_eq!(
            store.start(1, drug, 10, program.initial_levels()[drug] * 2.0),
            TreatmentStartOutcome::Started
        );
        assert!(store.has_current_drug(1, drug));
        assert_eq!(store.current_count(1), 1);
        assert_eq!(store.active_record_count(), 1);
        let stopped = store.stop(1, drug).expect("current treatment should stop");
        assert!(stopped.is_current());
        assert!(!store.has_current_drug(1, drug));
        assert_eq!(store.history_record_count(), 1);

        let mut previous = stopped.level;
        while store.active_record_count() != 0 {
            store.decay_and_refill(&program);
            let exposure = store.records_for_person(1).next().unwrap();
            assert!(exposure.level <= previous);
            previous = exposure.level;
        }
        assert_eq!(store.records_for_person(1).next().unwrap().level, 0.0);
        assert_eq!(
            store.start(1, drug, 40_000, program.initial_levels()[drug]),
            TreatmentStartOutcome::Started
        );
        assert_eq!(store.history_record_count(), 1);
        store.assert_invariants();
    }

    #[test]
    fn course_context_state_exists_only_during_retained_output_runs() {
        let mut store = TreatmentExposureStore::new(2);
        store.start_with_context(0, 0, 1, 1.0, TreatmentUseContext::Targeted);
        assert!(!store.context_tracking_enabled());
        assert_eq!(
            store.records_for_person(0).next().unwrap().context,
            TreatmentUseContext::None
        );

        store.enable_context_tracking();
        assert_eq!(store.record_context.as_ref().unwrap().len(), 1);
        store.start_with_context(1, 1, 2, 1.0, TreatmentUseContext::Empiric);
        assert_eq!(
            store.records_for_person(1).next().unwrap().context,
            TreatmentUseContext::Empiric
        );
        assert!(store.disable_context_tracking() >= 2);
        assert!(!store.context_tracking_enabled());
        assert_eq!(
            store.records_for_person(1).next().unwrap().context,
            TreatmentUseContext::None
        );
    }

    #[test]
    fn sparse_exposure_store_enforces_three_current_drug_cap() {
        let mut store = TreatmentExposureStore::new(1);
        for drug in 0..3 {
            assert_eq!(store.start(0, drug, 1, 1.0), TreatmentStartOutcome::Started);
        }
        assert_eq!(store.start(0, 3, 1, 1.0), TreatmentStartOutcome::AtCapacity);
        assert_eq!(store.current_count(0), 3);
        assert_eq!(store.stop(0, 1).unwrap().drug, 1);
        assert_eq!(store.start(0, 3, 2, 1.0), TreatmentStartOutcome::Started);
        store.assert_invariants();
    }

    #[test]
    fn active_person_records_match_hot_history_records_in_history_order() {
        let mut store = TreatmentExposureStore::new(1);
        let assert_active_order = |store: &TreatmentExposureStore| {
            let expected = store
                .records_for_person(0)
                .filter(|exposure| exposure.is_current() || exposure.level >= INFECTION_EPS)
                .map(|exposure| exposure.record)
                .collect::<Vec<_>>();
            let actual = store
                .active_records_for_person(0)
                .map(|exposure| exposure.record)
                .collect::<Vec<_>>();
            assert_eq!(actual, expected);
        };

        store.start(0, 0, 1, 0.0);
        store.stop(0, 0).unwrap();
        assert_active_order(&store);
        store.start(0, 1, 2, 1.0);
        store.start(0, 2, 2, 1.0);
        assert_active_order(&store);
        store.start(0, 0, 3, 1.0);
        assert_active_order(&store);
        store.stop(0, 1).unwrap();
        store.start(0, 1, 4, 0.0);
        store.stop(0, 1).unwrap();
        assert_active_order(&store);
        store.assert_invariants();
        store.suspend_person(0);
        assert_eq!(store.active_records_for_person(0).count(), 0);
        store.assert_invariants();
    }

    #[test]
    fn activity_snapshot_matches_sparse_active_order_across_frontier_changes() {
        let mut store = TreatmentExposureStore::new(3);
        let assert_snapshot = |store: &TreatmentExposureStore| {
            for person in 0..store.people() {
                let expected = store
                    .active_records_for_person(person)
                    .map(|exposure| (exposure.drug, exposure.level))
                    .collect::<Vec<_>>();
                let actual = store
                    .activity_exposures_for_person(person)
                    .iter()
                    .map(|exposure| (exposure.drug as u8, exposure.level))
                    .collect::<Vec<_>>();
                assert_eq!(actual, expected);
            }
        };

        store.start(0, 2, 1, 0.75);
        store.start(0, 1, 1, 1.25);
        store.start(1, 3, 1, 0.5);
        store.start(2, 4, 1, 1.5);
        store.stop(0, 2).unwrap();
        store.rebuild_activity_snapshot();
        assert_snapshot(&store);
        store.assert_invariants();
        let direct = store.activity_exposures_for_person(0).to_vec();
        store.activity_snapshot_locator_by_person[0] = ACTIVITY_SNAPSHOT_LOCATOR_FALLBACK;
        assert_eq!(store.activity_exposures_for_person(0), direct);

        store.start(0, 1, 2, 0.4);
        store.suspend_person(1);
        store.rebuild_activity_snapshot();
        assert_snapshot(&store);
        store.assert_invariants();
    }

    #[test]
    fn toxicity_decay_factors_match_current_v1_fast_math() {
        let store = parameter_store();
        let program = TreatmentProgram::from_store(store);
        let mut precise_f64_differences = 0usize;
        for drug in 0..DRUG_SHORT_NAMES.len() {
            let half_life = store.drug.toxicity_reservoir_half_life_days(drug);
            let expected = if half_life <= 0.0 || !half_life.is_finite() {
                0.0
            } else {
                fast_math::exp((-std::f64::consts::LN_2 / half_life) as f32) as f64
            };
            let actual = program.toxicity_decay_factor(drug);
            assert_eq!(
                actual.to_bits(),
                expected.to_bits(),
                "current-v1 toxicity decay mismatch for {}",
                DRUG_SHORT_NAMES[drug]
            );
            precise_f64_differences +=
                usize::from(actual.to_bits() != decay_factor(half_life).to_bits());
        }
        assert!(
            precise_f64_differences > 0,
            "the preceding precise-f64 decay surface must differ on the default current-v1 deck"
        );
    }

    #[test]
    fn drug_concentration_decay_matches_governed_v1_fast_math() {
        let store = parameter_store();
        let program = TreatmentProgram::from_store(store);
        let governed_fast_ln_two = fast_math::log2(2.0f32) as f64 * std::f64::consts::LN_2;
        let mut differing_factors = 0usize;
        let mut threshold_witness = None;

        for drug in 0..DRUG_SHORT_NAMES.len() {
            let half_life = store.drug.half_life_days(drug);
            assert!(
                half_life.is_finite() && half_life > 0.0,
                "the configured drug half-life must be finite and positive for {}",
                DRUG_SHORT_NAMES[drug]
            );
            let governed_v1 = fast_math::exp((-(governed_fast_ln_two / half_life)) as f32) as f64;
            let candidate_v3 = program.drug_decay_factor_per_day[drug];
            let precise_f64 = decay_factor(half_life);
            assert_eq!(
                candidate_v3.to_bits(),
                governed_v1.to_bits(),
                "candidate v3 must match the governed v1 decay factor for {}",
                DRUG_SHORT_NAMES[drug]
            );

            if governed_v1.to_bits() != precise_f64.to_bits() {
                differing_factors += 1;
                if threshold_witness.is_none() {
                    let midpoint = (governed_v1 + precise_f64) * 0.5;
                    let previous = INFECTION_EPS / midpoint;
                    let governed_next = previous * governed_v1;
                    let candidate_next = previous * candidate_v3;
                    let precise_next = previous * precise_f64;
                    let governed_projected = if governed_next < INFECTION_EPS {
                        0.0
                    } else {
                        governed_next
                    };
                    let candidate_projected = if candidate_next < INFECTION_EPS {
                        0.0
                    } else {
                        candidate_next
                    };
                    let precise_projected = if precise_next < INFECTION_EPS {
                        0.0
                    } else {
                        precise_next
                    };
                    if (governed_projected == 0.0) != (precise_projected == 0.0) {
                        assert_eq!(candidate_next.to_bits(), governed_next.to_bits());
                        assert_eq!(candidate_projected.to_bits(), governed_projected.to_bits());
                        threshold_witness = Some((
                            drug,
                            half_life,
                            governed_v1,
                            precise_f64,
                            previous,
                            governed_next,
                            precise_next,
                        ));
                    }
                }
            }
        }

        assert!(
            differing_factors > 0,
            "the oracle must discriminate the source laws"
        );
        let (drug, half_life, governed, precise, previous, governed_next, precise_next) =
            threshold_witness.expect("one configured half-life must cross the strict threshold");
        eprintln!(
            "drug={} half_life={half_life:.17e} governed_v1={governed:.17e} precise_f64={precise:.17e} previous={previous:.17e} governed_next={governed_next:.17e} precise_next={precise_next:.17e} differing_factors={differing_factors}",
            DRUG_SHORT_NAMES[drug]
        );

        let governed_projected = if governed_next < INFECTION_EPS {
            0.0
        } else {
            governed_next
        };
        let mut exposure_store = TreatmentExposureStore::new(1);
        let _ = exposure_store.start(0, drug, 0, previous);
        assert!(exposure_store.stop(0, drug).is_some());
        exposure_store.decay_and_refill(&program);
        assert_eq!(
            exposure_store.record_level[0].to_bits(),
            governed_projected.to_bits(),
            "the direct production recurrence must follow the governed v1 source law"
        );
        assert_eq!(
            exposure_store.active_records.is_empty(),
            governed_projected == 0.0,
            "the direct production recurrence must take the governed v1 threshold branch"
        );
    }

    #[test]
    fn microbiome_disruption_decay_matches_governed_v1_fast_math() {
        let store = parameter_store();
        let program = TreatmentProgram::from_store(store);
        let half_life = store.globals.antibiotic_disruption_decay_half_life_days;
        let governed_v1 = if half_life <= 0.0 || !half_life.is_finite() {
            0.0
        } else {
            fast_math::exp((-std::f64::consts::LN_2 / half_life) as f32) as f64
        };
        let candidate_v3 = program.microbiome_disruption_decay_factor();
        let precise_f64 = decay_factor(half_life);

        assert_eq!(
            candidate_v3.to_bits(),
            governed_v1.to_bits(),
            "candidate v3 must match the governed-v1 fast-math source law"
        );
        assert_ne!(
            candidate_v3.to_bits(),
            precise_f64.to_bits(),
            "the oracle must reject the preceding precise-f64 mutation"
        );

        let previous = 3.25f64;
        let daily_input = 0.75f64;
        let governed_next = previous * governed_v1 + daily_input;
        let candidate_next = previous * candidate_v3 + daily_input;
        let precise_next = previous * precise_f64 + daily_input;
        assert_eq!(
            candidate_next.to_bits(),
            governed_next.to_bits(),
            "same-prestate candidate recurrence must match governed v1"
        );
        assert_ne!(
            candidate_next.to_bits(),
            precise_next.to_bits(),
            "same-prestate oracle must reject the precise-f64 recurrence"
        );
        eprintln!(
            "half_life={half_life:.17e} governed_v1={governed_v1:.17e} precise_f64={precise_f64:.17e} governed_next={governed_next:.17e} precise_next={precise_next:.17e}"
        );
    }

    #[test]
    fn lazy_toxicity_matches_dense_daily_recurrence_and_preserves_stop_day_risk() {
        let program = TreatmentProgram::from_default_store();
        let drug = program
            .drug_toxicity_hazard_per_unit
            .iter()
            .position(|&hazard| hazard > 0.0)
            .expect("default treatment policy should include a toxic drug");
        let hazard_per_unit = program.toxicity_hazard_per_unit(drug);
        let decay = program.toxicity_decay_factor(drug);
        let mut store = TreatmentExposureStore::new(1);
        assert_eq!(
            store.start(0, drug, 100, program.initial_levels()[drug]),
            TreatmentStartOutcome::Started
        );

        let mut dense_reservoir = 0.0f64;
        for day in 100..=124u64 {
            if day > 100 {
                if day == 106 {
                    assert!(store.stop(0, drug).is_some());
                }
                store.decay_and_refill(&program);
                if day == 112 {
                    assert_eq!(
                        store.start(0, drug, day as u32, program.initial_levels()[drug]),
                        TreatmentStartOutcome::Started
                    );
                }
            }
            let level = store
                .records_for_person(0)
                .find(|exposure| exposure.drug as usize == drug)
                .unwrap()
                .level;
            dense_reservoir = dense_reservoir * decay + level * hazard_per_unit;
            store.apply_toxicity_inputs(day, &program, |_person, _amount| {}, |_person| {});
            let actual = store.toxicity_hazard_at(0, day, &program);
            assert_close(actual, dense_reservoir, 2.0e-15);

            if day == 120 {
                store.snapshot_toxicity_hazard(0, day, actual);
                let stopped = store
                    .stop_for_toxicity(0, drug, day, &program)
                    .expect("current toxic treatment should stop");
                assert_eq!(stopped.drug as usize, drug);
                assert_eq!(
                    store
                        .toxicity_hazard_for_mortality(0, day, &program)
                        .to_bits(),
                    actual.to_bits()
                );
                assert_ne!(store.toxicity_avoid_mask(0) & drug_bit(drug), 0);
                dense_reservoir = 0.0;
            }
        }
        store.assert_invariants();
    }

    #[test]
    fn toxicity_avoidance_mask_expires_exactly_and_ignores_stale_events() {
        let mut program = TreatmentProgram::from_default_store();
        program.toxicity_discontinuation_avoidance_days = 3;
        let drug = program
            .drug_toxicity_hazard_per_unit
            .iter()
            .position(|&hazard| hazard > 0.0)
            .expect("default program should contain a toxic drug");
        let bit = drug_bit(drug);
        let mut store = TreatmentExposureStore::new(1);

        store.start(0, drug, 10, program.initial_levels()[drug]);
        store
            .stop_for_toxicity(0, drug, 10, &program)
            .expect("first toxic treatment should stop");
        assert_eq!(store.toxicity_avoid_mask(0) & bit, bit);
        store.advance_toxicity_avoidance(12, 3);
        assert_eq!(store.toxicity_avoid_mask(0) & bit, bit);

        store.start(0, drug, 12, program.initial_levels()[drug]);
        store
            .stop_for_toxicity(0, drug, 12, &program)
            .expect("restarted toxic treatment should stop");
        store.advance_toxicity_avoidance(13, 3);
        assert_eq!(store.toxicity_avoid_mask(0) & bit, bit);
        store.advance_toxicity_avoidance(15, 3);
        assert_eq!(store.toxicity_avoid_mask(0) & bit, 0);
        store.assert_invariants();
    }

    #[test]
    fn toxicity_avoidance_mask_matches_history_scan_across_event_stream() {
        let mut program = TreatmentProgram::from_default_store();
        program.toxicity_discontinuation_avoidance_days = 7;
        let days = program.toxicity_discontinuation_avoidance_days();
        let drug_count = program.initial_levels().len().min(8);
        let mut store = TreatmentExposureStore::new(16);

        for day in 0..96u64 {
            store.advance_toxicity_avoidance(day, days);
            for person in 0..store.people() {
                let drug = (day as usize * 3 + person * 5) % drug_count;
                if (day as usize + person * 11) % 13 == 0 {
                    if !store.has_current_drug(person, drug) {
                        store.start(person, drug, day as u32, program.initial_levels()[drug]);
                    }
                    store
                        .stop_for_toxicity(person, drug, day, &program)
                        .expect("scheduled toxic treatment should stop");
                }
            }

            for person in 0..store.people() {
                let mut oracle = 0u64;
                let mut record = store.head_by_person[person];
                while record != NO_RECORD {
                    let idx = record as usize;
                    let stop_day = store.record_toxicity_stop_day[idx];
                    if stop_day != NO_DAY
                        && day as u32 >= stop_day
                        && day as u32 - stop_day < days as u32
                    {
                        oracle |= drug_bit(store.record_drug[idx] as usize);
                    }
                    record = store.record_next[idx];
                }
                assert_eq!(store.toxicity_avoid_mask(person), oracle);
            }
        }
        store.assert_invariants();
    }

    #[test]
    fn nonuniform_toxicity_decay_falls_back_to_exact_sparse_sum() {
        let mut program = TreatmentProgram::from_default_store();
        let toxic_drugs = program
            .drug_toxicity_hazard_per_unit
            .iter()
            .enumerate()
            .filter_map(|(drug, &hazard)| (hazard > 0.0).then_some(drug))
            .take(2)
            .collect::<Vec<_>>();
        assert_eq!(toxic_drugs.len(), 2);
        program.drug_toxicity_decay_factor_per_day[toxic_drugs[0]] = 0.25;
        program.drug_toxicity_decay_factor_per_day[toxic_drugs[1]] = 0.75;
        program.uniform_toxicity_decay_factor_per_day = None;
        assert_eq!(program.uniform_toxicity_decay_factor(), None);

        let mut store = TreatmentExposureStore::new(1);
        let mut dense = [0.0f64; 2];
        for &drug in &toxic_drugs {
            assert_eq!(
                store.start(0, drug, 10, program.initial_levels()[drug]),
                TreatmentStartOutcome::Started
            );
        }
        for day in 10..30u64 {
            if day > 10 {
                store.decay_and_refill(&program);
            }
            for (index, &drug) in toxic_drugs.iter().enumerate() {
                let level = store
                    .records_for_person(0)
                    .find(|exposure| exposure.drug as usize == drug)
                    .unwrap()
                    .level;
                dense[index] = dense[index] * program.toxicity_decay_factor(drug)
                    + level * program.toxicity_hazard_per_unit(drug);
            }
            store.apply_toxicity_inputs(day, &program, |_person, _amount| {}, |_person| {});
            assert_close(
                store.toxicity_hazard_at(0, day, &program),
                dense.iter().sum(),
                2.0e-15,
            );
        }
    }

    #[test]
    fn initiation_index_updates_membership_without_duplicate_people() {
        let contexts = vec![context(); 1_024];
        let mut index = TreatmentInitiationIndex::new(3_000, &contexts);
        for person in (0..contexts.len()).step_by(7) {
            let mut changed = contexts[person];
            changed.has_sepsis = true;
            changed.hospitalized = true;
            changed.current_drug_count = 2;
            assert!(index.update_context(person, changed));
            assert!(!index.update_context(person, changed));
        }
        index.assert_invariants();
    }

    #[test]
    fn geometric_strata_match_independent_bernoulli_moments() {
        let program = TreatmentProgram::from_default_store();
        let timestep = u64::from(
            *program
                .drug_introduction_day
                .iter()
                .filter(|&&day| day != u32::MAX)
                .max()
                .unwrap(),
        );
        let contexts = vec![context(); 8_192];
        let index = TreatmentInitiationIndex::new(0, &contexts);
        let available_drug_masks = program.available_drug_masks(timestep);
        let probability = program.initiation_probability(
            context(),
            program.available_drug_count(timestep, context().availability_region),
        );
        let repetitions = 2_000u64;
        let mut events = Vec::new();
        let mut total = 0u64;
        for repetition in 0..repetitions {
            let report = index.generate_candidates(
                &program,
                timestep,
                repetition.wrapping_mul(0x9E37_79B9_7F4A_7C15),
                &available_drug_masks,
                &mut events,
            );
            total += report.candidates;
        }
        let expected = contexts.len() as f64 * repetitions as f64 * probability;
        let variance = expected * (1.0 - probability);
        let error = (total as f64 - expected).abs();
        assert!(
            error < 6.0 * variance.sqrt() + 1.0,
            "geometric candidate count {total} differs from expected {expected}"
        );
    }
}
