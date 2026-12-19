//! Sparse retained-output episode history for current-v1 B20-B22.
//!
//! This module owns observation state only. It is constructed only for a run
//! that retains daily output, consumes no RNG, and never feeds model state.

use crate::engine_v3::daily_summary::{DailyClinicalEpisodeCount, DailyClinicalEpisodePatch};
use crate::engine_v3::treatment::{TreatmentExposureStore, TreatmentUseContext};

const RETAINED_ORIGIN: u8 = 1 << 0;
const HOSPITAL_ENTRY: u8 = 1 << 1;
const EFFECTIVE_RECORDED: u8 = 1 << 1;

const DIAGNOSTIC_IDENTIFIED: u8 = 1 << 0;
const DIAGNOSTIC_RESISTANCE_READY: u8 = 1 << 1;
const DIAGNOSTIC_TARGETED_STARTED: u8 = 1 << 2;
const DIAGNOSTIC_EFFECTIVE_TARGETED: u8 = 1 << 3;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(C)]
struct DiagnosticEpisode {
    entry_day: u32,
    person: u32,
    bacteria: u8,
    recorded_stages: u8,
    flags: u8,
    reserved: u8,
}

const _: [(); 12] = [(); std::mem::size_of::<DiagnosticEpisode>()];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(C)]
struct SepsisEpisode {
    onset_day: u32,
    person: u32,
    bacteria: u8,
    flags: u8,
    reserved: [u8; 2],
}

const _: [(); 12] = [(); std::mem::size_of::<SepsisEpisode>()];

pub(crate) struct ClinicalEpisodeOutputTracker {
    diagnostic: Vec<DiagnosticEpisode>,
    sepsis: Vec<SepsisEpisode>,
    patches: Vec<DailyClinicalEpisodePatch>,
    next_patch_compaction_at: usize,
    diagnostic_len_high_water: usize,
    sepsis_len_high_water: usize,
    patch_len_high_water: usize,
    horizon_censored: u64,
}

const PATCH_COMPACTION_FLOOR: usize = 4_096;

impl Default for ClinicalEpisodeOutputTracker {
    fn default() -> Self {
        Self {
            diagnostic: Vec::new(),
            sepsis: Vec::new(),
            patches: Vec::new(),
            next_patch_compaction_at: PATCH_COMPACTION_FLOOR,
            diagnostic_len_high_water: 0,
            sepsis_len_high_water: 0,
            patch_len_high_water: 0,
            horizon_censored: 0,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub(crate) struct ClinicalEpisodeOutputReport {
    pub(crate) patches: Vec<DailyClinicalEpisodePatch>,
    pub(crate) diagnostic_len_high_water: usize,
    pub(crate) sepsis_len_high_water: usize,
    pub(crate) patch_len_high_water: usize,
    pub(crate) diagnostic_capacity_bytes: usize,
    pub(crate) sepsis_capacity_bytes: usize,
    pub(crate) patch_capacity_bytes: usize,
    pub(crate) treatment_context_capacity_bytes: usize,
    pub(crate) activity_snapshot_capacity_bytes: usize,
    pub(crate) horizon_censored: u64,
}

impl ClinicalEpisodeOutputTracker {
    #[inline]
    fn push_patch(&mut self, epoch: u32, field: DailyClinicalEpisodeCount) {
        self.patches.push(DailyClinicalEpisodePatch {
            epoch,
            field,
            reserved: [0; 3],
            count: 1,
        });
        self.patch_len_high_water = self.patch_len_high_water.max(self.patches.len());
        if self.patches.len() >= self.next_patch_compaction_at {
            self.compact_patches();
        }
    }

    fn compact_patches(&mut self) {
        self.patches
            .sort_unstable_by_key(|patch| (patch.epoch, patch.field));
        let mut write = 0usize;
        for read in 0..self.patches.len() {
            let patch = self.patches[read];
            if write != 0
                && self.patches[write - 1].epoch == patch.epoch
                && self.patches[write - 1].field == patch.field
            {
                self.patches[write - 1].count = self.patches[write - 1]
                    .count
                    .checked_add(patch.count)
                    .expect("clinical episode patch count overflowed");
            } else {
                self.patches[write] = patch;
                write += 1;
            }
        }
        self.patches.truncate(write);
        self.next_patch_compaction_at = self
            .patches
            .len()
            .saturating_mul(2)
            .max(PATCH_COMPACTION_FLOOR);
    }

    #[inline]
    fn diagnostic_position(&self, person: u32, bacteria: u8) -> Result<usize, usize> {
        self.diagnostic
            .binary_search_by_key(&(person, bacteria), |episode| {
                (episode.person, episode.bacteria)
            })
    }

    #[inline]
    pub(crate) fn diagnostic_is_open(&self, person: usize, bacteria: usize) -> bool {
        let person: u32 = person
            .try_into()
            .expect("diagnostic episode person exceeds u32");
        let bacteria: u8 = bacteria
            .try_into()
            .expect("diagnostic episode bacteria exceeds u8");
        self.diagnostic_position(person, bacteria).is_ok()
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn observe_diagnostic(
        &mut self,
        day: u32,
        origin_retained: bool,
        person: usize,
        bacteria: usize,
        hospitalized: bool,
        eligible: bool,
        identified: bool,
        resistance_ready: bool,
        targeted_started_today: bool,
        effective_targeted: bool,
        active_now: bool,
    ) {
        let person: u32 = person
            .try_into()
            .expect("diagnostic episode person exceeds u32");
        let bacteria: u8 = bacteria
            .try_into()
            .expect("diagnostic episode bacteria exceeds u8");
        let mut position = self.diagnostic_position(person, bacteria).ok();
        if position.is_none() && eligible {
            let insertion = self
                .diagnostic_position(person, bacteria)
                .expect_err("missing diagnostic episode must have an insertion point");
            self.diagnostic.insert(
                insertion,
                DiagnosticEpisode {
                    entry_day: day,
                    person,
                    bacteria,
                    recorded_stages: 0,
                    flags: u8::from(origin_retained) * RETAINED_ORIGIN
                        | u8::from(hospitalized) * HOSPITAL_ENTRY,
                    reserved: 0,
                },
            );
            self.diagnostic_len_high_water =
                self.diagnostic_len_high_water.max(self.diagnostic.len());
            position = Some(insertion);
            self.record_diagnostic_stage(insertion, 0, 0);
        }

        let Some(position) = position else {
            return;
        };
        if identified {
            self.record_diagnostic_stage(position, 1, DIAGNOSTIC_IDENTIFIED);
        }
        if resistance_ready
            && self.diagnostic[position].recorded_stages & DIAGNOSTIC_IDENTIFIED != 0
        {
            self.record_diagnostic_stage(position, 2, DIAGNOSTIC_RESISTANCE_READY);
        }
        if targeted_started_today
            && self.diagnostic[position].recorded_stages & DIAGNOSTIC_IDENTIFIED != 0
        {
            self.record_diagnostic_stage(position, 3, DIAGNOSTIC_TARGETED_STARTED);
        }
        if effective_targeted
            && self.diagnostic[position].recorded_stages
                & (DIAGNOSTIC_IDENTIFIED | DIAGNOSTIC_TARGETED_STARTED)
                == DIAGNOSTIC_IDENTIFIED | DIAGNOSTIC_TARGETED_STARTED
        {
            // B20: the effective-targeted stage requires this episode's
            // recorded identification and targeted-start bits; an unrelated
            // already-effective person-wide course synthesizes nothing.
            self.record_diagnostic_stage(position, 4, DIAGNOSTIC_EFFECTIVE_TARGETED);
        }
        if !active_now {
            self.diagnostic.remove(position);
        }
    }

    fn record_diagnostic_stage(&mut self, position: usize, stage: usize, bit: u8) {
        if bit != 0 && self.diagnostic[position].recorded_stages & bit != 0 {
            return;
        }
        if bit != 0 {
            self.diagnostic[position].recorded_stages |= bit;
        }
        let episode = self.diagnostic[position];
        if episode.flags & RETAINED_ORIGIN == 0 {
            return;
        }
        const OVERALL: [DailyClinicalEpisodeCount; 5] = [
            DailyClinicalEpisodeCount::DiagnosticEligible,
            DailyClinicalEpisodeCount::DiagnosticBacterialIdentification,
            DailyClinicalEpisodeCount::DiagnosticResistanceTesting,
            DailyClinicalEpisodeCount::DiagnosticTargetedTreatment,
            DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatment,
        ];
        const COMMUNITY: [DailyClinicalEpisodeCount; 5] = [
            DailyClinicalEpisodeCount::DiagnosticEligibleCommunity,
            DailyClinicalEpisodeCount::DiagnosticBacterialIdentificationCommunity,
            DailyClinicalEpisodeCount::DiagnosticResistanceTestingCommunity,
            DailyClinicalEpisodeCount::DiagnosticTargetedTreatmentCommunity,
            DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatmentCommunity,
        ];
        const HOSPITAL: [DailyClinicalEpisodeCount; 5] = [
            DailyClinicalEpisodeCount::DiagnosticEligibleHospital,
            DailyClinicalEpisodeCount::DiagnosticBacterialIdentificationHospital,
            DailyClinicalEpisodeCount::DiagnosticResistanceTestingHospital,
            DailyClinicalEpisodeCount::DiagnosticTargetedTreatmentHospital,
            DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatmentHospital,
        ];
        self.push_patch(episode.entry_day, OVERALL[stage]);
        let setting = if episode.flags & HOSPITAL_ENTRY != 0 {
            HOSPITAL[stage]
        } else {
            COMMUNITY[stage]
        };
        self.push_patch(episode.entry_day, setting);
    }

    pub(crate) fn close_diagnostic_for_person(&mut self, person: usize) {
        let person: u32 = person
            .try_into()
            .expect("diagnostic episode person exceeds u32");
        let start = self
            .diagnostic
            .partition_point(|episode| episode.person < person);
        let end = self
            .diagnostic
            .partition_point(|episode| episode.person <= person);
        self.diagnostic.drain(start..end);
    }

    pub(crate) fn start_sepsis(
        &mut self,
        day: u32,
        origin_retained: bool,
        person: usize,
        bacteria: usize,
        onset_field: DailyClinicalEpisodeCount,
        effective_at_onset: bool,
    ) {
        let person_u32: u32 = person
            .try_into()
            .expect("sepsis episode person exceeds u32");
        let bacteria_u8: u8 = bacteria
            .try_into()
            .expect("sepsis episode bacteria exceeds u8");
        let insertion = match self
            .sepsis
            .binary_search_by_key(&(person_u32, bacteria_u8), |episode| {
                (episode.person, episode.bacteria)
            }) {
            Ok(_) => return,
            Err(insertion) => insertion,
        };
        self.sepsis.insert(
            insertion,
            SepsisEpisode {
                onset_day: day,
                person: person_u32,
                bacteria: bacteria_u8,
                flags: u8::from(origin_retained) * RETAINED_ORIGIN,
                reserved: [0; 2],
            },
        );
        self.sepsis_len_high_water = self.sepsis_len_high_water.max(self.sepsis.len());
        if origin_retained {
            self.push_patch(day, onset_field);
        }
        if effective_at_onset {
            self.record_effective(insertion, day, true);
        }
    }

    pub(crate) fn observe_effective<F>(&mut self, day: u32, mut is_effective: F)
    where
        F: FnMut(usize, usize) -> bool,
    {
        for position in 0..self.sepsis.len() {
            if self.sepsis[position].flags & EFFECTIVE_RECORDED == 0
                && is_effective(
                    self.sepsis[position].person as usize,
                    self.sepsis[position].bacteria as usize,
                )
            {
                self.record_effective(position, day, false);
            }
        }
    }

    pub(crate) fn observe_effective_for_person<F>(
        &mut self,
        day: u32,
        person: usize,
        mut is_effective: F,
    ) where
        F: FnMut(usize) -> bool,
    {
        let person: u32 = person
            .try_into()
            .expect("sepsis episode person exceeds u32");
        let start = self
            .sepsis
            .partition_point(|episode| episode.person < person);
        let end = self
            .sepsis
            .partition_point(|episode| episode.person <= person);
        for position in start..end {
            if self.sepsis[position].flags & EFFECTIVE_RECORDED == 0
                && is_effective(self.sepsis[position].bacteria as usize)
            {
                self.record_effective(position, day, false);
            }
        }
    }

    fn record_effective(&mut self, position: usize, day: u32, effective_at_onset: bool) {
        if self.sepsis[position].flags & EFFECTIVE_RECORDED != 0 {
            return;
        }
        self.sepsis[position].flags |= EFFECTIVE_RECORDED;
        let episode = self.sepsis[position];
        if episode.flags & RETAINED_ORIGIN == 0 {
            return;
        }
        let delay = day.saturating_sub(episode.onset_day);
        let field = if delay == 0 {
            if effective_at_onset {
                DailyClinicalEpisodeCount::SepsisEffectiveOnOrBeforeOnset
            } else {
                DailyClinicalEpisodeCount::SepsisEffectiveLaterSameDay
            }
        } else if delay == 1 {
            DailyClinicalEpisodeCount::SepsisEffectiveOneDay
        } else if delay <= 3 {
            DailyClinicalEpisodeCount::SepsisEffectiveTwoToThreeDays
        } else {
            DailyClinicalEpisodeCount::SepsisEffectiveFourPlusDays
        };
        self.push_patch(episode.onset_day, field);
    }

    pub(crate) fn close_recovered<F>(&mut self, mut still_septic: F)
    where
        F: FnMut(usize, usize) -> bool,
    {
        let mut position = 0usize;
        while position < self.sepsis.len() {
            let episode = self.sepsis[position];
            if still_septic(episode.person as usize, episode.bacteria as usize) {
                position += 1;
            } else {
                self.record_terminal(
                    position,
                    DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeRecovery,
                );
                self.sepsis.remove(position);
            }
        }
    }

    pub(crate) fn close_person_death(&mut self, person: usize) {
        self.close_diagnostic_for_person(person);
        let person: u32 = person
            .try_into()
            .expect("sepsis episode person exceeds u32");
        let position = self
            .sepsis
            .partition_point(|episode| episode.person < person);
        let mut end = self
            .sepsis
            .partition_point(|episode| episode.person <= person);
        while position < end {
            self.record_terminal(
                position,
                DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeDeath,
            );
            self.sepsis.remove(position);
            end -= 1;
        }
    }

    fn record_terminal(&mut self, position: usize, outcome: DailyClinicalEpisodeCount) {
        let episode = self.sepsis[position];
        if episode.flags & (RETAINED_ORIGIN | EFFECTIVE_RECORDED) != RETAINED_ORIGIN {
            return;
        }
        self.push_patch(
            episode.onset_day,
            DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeTerminal,
        );
        self.push_patch(episode.onset_day, outcome);
    }

    pub(crate) fn finish_horizon(mut self) -> ClinicalEpisodeOutputReport {
        while !self.sepsis.is_empty() {
            let position = self.sepsis.len() - 1;
            if self.sepsis[position].flags & EFFECTIVE_RECORDED == 0 {
                self.horizon_censored += 1;
            }
            self.record_terminal(
                position,
                DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeCensoring,
            );
            self.sepsis.pop();
        }
        self.diagnostic.clear();
        self.compact_patches();
        ClinicalEpisodeOutputReport {
            diagnostic_len_high_water: self.diagnostic_len_high_water,
            sepsis_len_high_water: self.sepsis_len_high_water,
            patch_len_high_water: self.patch_len_high_water,
            diagnostic_capacity_bytes: self.diagnostic.capacity()
                * std::mem::size_of::<DiagnosticEpisode>(),
            sepsis_capacity_bytes: self.sepsis.capacity() * std::mem::size_of::<SepsisEpisode>(),
            patch_capacity_bytes: self.patches.capacity()
                * std::mem::size_of::<DailyClinicalEpisodePatch>(),
            treatment_context_capacity_bytes: 0,
            activity_snapshot_capacity_bytes: 0,
            horizon_censored: self.horizon_censored,
            patches: self.patches,
        }
    }
}

/// Exact v1 onset classifier over active current courses. Effectiveness is
/// the best activity across all current courses, while context priority is
/// targeted, empiric, other/prophylaxis, then unknown/legacy.
pub(crate) fn sepsis_onset_field(
    treatments: &TreatmentExposureStore,
    person: usize,
    best_activity: f64,
) -> DailyClinicalEpisodeCount {
    let mut saw_active = false;
    let mut saw_targeted = false;
    let mut saw_empiric = false;
    let mut saw_other = false;
    let mut saw_unknown = false;
    for exposure in treatments.records_for_person(person) {
        if !exposure.is_current() {
            continue;
        }
        saw_active = true;
        match exposure.context {
            TreatmentUseContext::Targeted => saw_targeted = true,
            TreatmentUseContext::Empiric => saw_empiric = true,
            TreatmentUseContext::Prophylaxis
            | TreatmentUseContext::OtherNoActiveModelledInfection
            | TreatmentUseContext::OtherActiveAsymptomaticModelledInfection => saw_other = true,
            #[cfg(feature = "prophylaxis-pool-telemetry")]
            TreatmentUseContext::Other => saw_unknown = true,
            TreatmentUseContext::None => saw_unknown = true,
        }
    }
    if !saw_active {
        DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic
    } else if saw_targeted {
        if best_activity >= 0.5 {
            DailyClinicalEpisodeCount::SepsisOnsetTargetedEffective
        } else {
            DailyClinicalEpisodeCount::SepsisOnsetTargetedNotEffective
        }
    } else if saw_empiric {
        if best_activity >= 0.5 {
            DailyClinicalEpisodeCount::SepsisOnsetEmpiricEffective
        } else {
            DailyClinicalEpisodeCount::SepsisOnsetEmpiricNotEffective
        }
    } else if saw_other {
        DailyClinicalEpisodeCount::SepsisOnsetOtherOrProphylaxisOnly
    } else if saw_unknown {
        DailyClinicalEpisodeCount::SepsisOnsetUnknownLegacy
    } else {
        DailyClinicalEpisodeCount::SepsisOnsetUnknownLegacy
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn count(patches: &[DailyClinicalEpisodePatch], field: DailyClinicalEpisodeCount) -> u64 {
        patches
            .iter()
            .filter(|patch| patch.field == field)
            .map(|patch| patch.count)
            .sum()
    }

    #[test]
    fn diagnostic_effective_never_synthesizes_stages_for_unidentified_episode() {
        // A reopened eligible episode with an unrelated already-effective
        // targeted course records only the eligible stage.
        let mut tracker = ClinicalEpisodeOutputTracker::default();
        tracker.observe_diagnostic(20, true, 7, 4, true, true, false, false, false, true, true);
        let report = tracker.finish_horizon();
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::DiagnosticEligible
            ),
            1
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::DiagnosticBacterialIdentification
            ),
            0
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::DiagnosticTargetedTreatment
            ),
            0
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatment
            ),
            0
        );
    }

    #[test]
    fn diagnostic_effective_records_after_identified_and_targeted_start() {
        // An identified episode with a same-day targeted start and an
        // effective course records every stage except AST exactly once.
        let mut tracker = ClinicalEpisodeOutputTracker::default();
        tracker.observe_diagnostic(20, true, 7, 4, true, true, true, false, true, true, true);
        let report = tracker.finish_horizon();
        for field in [
            DailyClinicalEpisodeCount::DiagnosticEligible,
            DailyClinicalEpisodeCount::DiagnosticBacterialIdentification,
            DailyClinicalEpisodeCount::DiagnosticTargetedTreatment,
            DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatment,
        ] {
            assert_eq!(count(&report.patches, field), 1);
        }
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::DiagnosticResistanceTesting
            ),
            0
        );
    }

    #[test]
    fn diagnostic_stages_backpatch_once_with_frozen_setting() {
        let mut tracker = ClinicalEpisodeOutputTracker::default();
        tracker.observe_diagnostic(9, true, 9, 3, true, false, true, true, true, true, true);
        assert!(!tracker.diagnostic_is_open(9, 3));
        tracker.observe_diagnostic(
            10, true, 1, 2, false, true, false, false, false, false, true,
        );
        tracker.observe_diagnostic(11, true, 1, 2, true, false, true, true, false, false, true);
        tracker.observe_diagnostic(12, true, 1, 2, true, false, true, true, false, true, true);
        tracker.observe_diagnostic(13, true, 1, 2, true, false, true, true, true, true, false);
        let report = tracker.finish_horizon();
        assert_eq!(report.patches.len(), 10);
        assert!(report.patches.iter().all(|patch| patch.epoch == 10));
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatment
            ),
            1
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatmentCommunity
            ),
            1
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatmentHospital
            ),
            0
        );
    }

    #[test]
    fn effective_delay_buckets_and_terminal_outcomes_are_exact() {
        let mut tracker = ClinicalEpisodeOutputTracker::default();
        tracker.start_sepsis(
            19,
            true,
            99,
            0,
            DailyClinicalEpisodeCount::SepsisOnsetTargetedEffective,
            true,
        );
        let report = tracker.finish_horizon();
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisEffectiveOnOrBeforeOnset
            ),
            1
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeTerminal
            ),
            0
        );

        let expected = [
            DailyClinicalEpisodeCount::SepsisEffectiveLaterSameDay,
            DailyClinicalEpisodeCount::SepsisEffectiveOneDay,
            DailyClinicalEpisodeCount::SepsisEffectiveTwoToThreeDays,
            DailyClinicalEpisodeCount::SepsisEffectiveTwoToThreeDays,
            DailyClinicalEpisodeCount::SepsisEffectiveFourPlusDays,
        ];
        for (delay, expected) in expected.into_iter().enumerate() {
            let mut tracker = ClinicalEpisodeOutputTracker::default();
            tracker.start_sepsis(
                20,
                true,
                delay,
                0,
                DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic,
                false,
            );
            tracker.observe_effective(20 + delay as u32, |_, _| true);
            let report = tracker.finish_horizon();
            assert_eq!(count(&report.patches, expected), 1);
            assert_eq!(
                count(
                    &report.patches,
                    DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeTerminal
                ),
                0
            );
        }

        let mut tracker = ClinicalEpisodeOutputTracker::default();
        tracker.start_sepsis(
            30,
            true,
            1,
            0,
            DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic,
            false,
        );
        tracker.close_recovered(|_, _| false);
        tracker.start_sepsis(
            31,
            true,
            2,
            0,
            DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic,
            false,
        );
        tracker.close_person_death(2);
        tracker.start_sepsis(
            32,
            true,
            3,
            0,
            DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic,
            false,
        );
        let report = tracker.finish_horizon();
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeRecovery
            ),
            1
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeDeath
            ),
            1
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeCensoring
            ),
            1
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisNoEffectiveUnknown
            ),
            0
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisEffectiveUnknownOrCensored
            ),
            0
        );
    }

    #[test]
    fn death_scoped_effective_observation_is_bacteria_specific_for_one_person() {
        let mut tracker = ClinicalEpisodeOutputTracker::default();
        for bacteria in [0, 1] {
            tracker.start_sepsis(
                40,
                true,
                1,
                bacteria,
                DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic,
                false,
            );
        }
        tracker.observe_effective_for_person(40, 1, |bacteria| bacteria == 0);
        tracker.close_person_death(1);
        let report = tracker.finish_horizon();
        assert_eq!(report.sepsis_len_high_water, 2);
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic
            ),
            2
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisEffectiveLaterSameDay
            ),
            1
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeDeath
            ),
            1
        );
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeTerminal
            ),
            1
        );
    }

    #[test]
    fn unretained_origin_tracks_identity_without_output() {
        let mut tracker = ClinicalEpisodeOutputTracker::default();
        tracker.start_sepsis(
            5,
            false,
            0,
            0,
            DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic,
            false,
        );
        tracker.start_sepsis(
            6,
            true,
            0,
            0,
            DailyClinicalEpisodeCount::SepsisOnsetTargetedEffective,
            true,
        );
        let report = tracker.finish_horizon();
        assert!(report.patches.is_empty());
        assert_eq!(report.sepsis_len_high_water, 1);
    }

    #[test]
    fn sepsis_onset_classifier_uses_current_course_priority_and_legacy_fallback() {
        let mut store = TreatmentExposureStore::new(1);
        assert_eq!(
            sepsis_onset_field(&store, 0, 1.0),
            DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic
        );

        store.enable_context_tracking();
        store.start_with_context(0, 0, 1, 1.0, TreatmentUseContext::Prophylaxis);
        assert_eq!(
            sepsis_onset_field(&store, 0, 0.0),
            DailyClinicalEpisodeCount::SepsisOnsetOtherOrProphylaxisOnly
        );
        store.start_with_context(0, 1, 1, 1.0, TreatmentUseContext::Empiric);
        assert_eq!(
            sepsis_onset_field(&store, 0, 0.49),
            DailyClinicalEpisodeCount::SepsisOnsetEmpiricNotEffective
        );
        assert_eq!(
            sepsis_onset_field(&store, 0, 0.5),
            DailyClinicalEpisodeCount::SepsisOnsetEmpiricEffective
        );
        store.start_with_context(0, 2, 1, 1.0, TreatmentUseContext::Targeted);
        assert_eq!(
            sepsis_onset_field(&store, 0, 0.49),
            DailyClinicalEpisodeCount::SepsisOnsetTargetedNotEffective
        );
        assert_eq!(
            sepsis_onset_field(&store, 0, 0.5),
            DailyClinicalEpisodeCount::SepsisOnsetTargetedEffective
        );

        let mut legacy = TreatmentExposureStore::new(1);
        legacy.enable_context_tracking();
        legacy.start(0, 0, 1, 1.0);
        assert_eq!(
            sepsis_onset_field(&legacy, 0, 1.0),
            DailyClinicalEpisodeCount::SepsisOnsetUnknownLegacy
        );
    }

    #[test]
    fn patch_journal_periodically_coalesces_event_multiplicity() {
        let mut tracker = ClinicalEpisodeOutputTracker::default();
        for _ in 0..5_000 {
            tracker.push_patch(9, DailyClinicalEpisodeCount::DiagnosticEligible);
        }
        let report = tracker.finish_horizon();
        assert_eq!(report.patch_len_high_water, PATCH_COMPACTION_FLOOR);
        assert_eq!(report.patches.len(), 1);
        assert_eq!(
            count(
                &report.patches,
                DailyClinicalEpisodeCount::DiagnosticEligible
            ),
            5_000
        );
    }
}
