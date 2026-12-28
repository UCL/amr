//! Antibiotic exposure from treatment outside the 40 explicit infections.
//! Only starts and scheduled stops change physical drug membership.
//! The worker's established drug store owns decay, activity and toxicity.
use super::*;
use crate::engine_v3::treatment::external::KINDS;

pub(super) const STARTS: usize = 0;
const ON_TREATMENT: usize = 3;
pub(super) const TOXICITY_STOPS: usize = 6;
pub(super) const TOXICITY_DEATHS: usize = 9;
pub(super) const EXTERNAL_ONLY: usize = 12;
const BOTH: usize = 13;
const ORDINARY: usize = 14;
const NO_RIF: usize = 15;
const NO_RIF_HP: usize = 16;
pub(super) const SERIOUS_EXCESS: usize = 17;
pub(super) const RECOVERIES: usize = 18;
const COMPONENTS: usize = 24;
const EXCLUSIVE: usize = 37;
const HP_ONLY_LEVO: usize = 49;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn external_drugs_are_not_ordinary_indications_or_bed_requirements() {
        let (mut shard, program) = super::super::tests::external_fixture();
        let drugs = shard.treatment_program.external.drugs;
        let day = 34000;
        let linezolid = drugs[10];
        assert!(shard.care_program.discharge_blocking_drug(linezolid));
        shard.daily_summary.begin_day(true);
        for (k, i) in [(0, 5), (2, 5), (2, 10)] {
            let d = drugs[i];
            let before = shard.treatments.current_mask(0);
            if shard.treatments.begin_external(0, k, d, day, 90, 1.0) {
                shard.current_state_drug_started(0, d, before);
            }
        }
        assert_eq!(shard.treatments.current_count(0), 2);
        assert_eq!(shard.treatment_initiation_context(0).current_drug_count, 0);
        assert_eq!(shard.prescribing_indications(0, day as u64, 1), Some(0));
        shard.note_treatment_state_change(0);
        assert_eq!(shard.discharge_blocking_drugs_by_person[0], 0);
        assert_eq!(shard.progress_treatment_cessation(day as u64 + 2, 33).0, 0);
        shard.record_external_stocks();
        shard.finish_current_treatment_outputs(day as u64);
        let x = shard.daily_summary.external_counts_mut();
        assert_eq!(&x[3..6], &[1, 0, 1]);
        assert_eq!(&x[12..17], &[1, 0, 0, 1, 1]);
        assert_eq!(x[HP_ONLY_LEVO], 0);
        assert_eq!(x[EXCLUSIVE + 5], 1);
        assert_eq!(x[COMPONENTS + 7], 1);
        shard.expire_external_treatments(day as u64 + 90);
        assert_eq!(shard.treatments.current_mask(0), 0);
        assert_eq!(program.bacteria_count(), 42);
    }
}

impl GenotypeShard {
    pub(super) fn expire_external_treatments(&mut self, day: u64) {
        while let Some((person, drug)) = self.treatments.expire_external(day) {
            self.current_state_drug_stopped(person, drug);
        }
    }

    pub(super) fn initiate_external_treatments(&mut self, day: u64, seed: u64) {
        let program = Arc::clone(&self.treatment_program);
        let ext = &program.external;
        if !ext.enabled {
            return;
        }
        let year = 1930 + day / 365;
        let delta = self.age_delta_at(day);
        let salt = seed
            ^ day.wrapping_mul(0x7F4A_7C15_A13E_C9B1)
            ^ (self.global_start as u64).rotate_left(31);
        for k in 0..KINDS.len() {
            let stream = splitmix64(
                salt ^ 0xDA12_63C1_B5F4_DA75 ^ (k as u64).wrapping_mul(0xA076_1D64_78BD_642F),
            );
            ext.proposals(k, year, self.people, stream, |p, envelope, draw| {
                if self.alive_by_person[p] == 0 || !self.treatments.external_allowed(p, k) {
                    return;
                }
                let region = self.region_living_by_person[p] as usize;
                if region >= 6 {
                    return;
                }
                let age = age_at_delta(self.age_days_at_anchor_by_person[p], delta);
                if unit_f64(draw) >= ext.daily_rate(k, region, age, year) / envelope {
                    return;
                }
                let parts = ext.components(
                    k,
                    region,
                    day,
                    self.perceived_penicillin_allergy_by_person[p] != 0,
                    splitmix64(draw),
                );
                // Empirical start rates already reflect access. Respect calendar
                // introductions and active toxicity avoidance, never partial starts.
                if parts.iter().any(|&(drug, _)| {
                    day < u64::from(self.program.drug_introduction_day()[drug])
                        || self.treatments.toxicity_avoid_mask(p) & (1u64 << drug) != 0
                }) {
                    return;
                }
                for (drug, days) in parts {
                    let before = self.treatments.current_mask(p);
                    if self.treatments.begin_external(
                        p,
                        k,
                        drug,
                        day as u32,
                        days,
                        program.initial_levels()[drug],
                    ) {
                        self.current_state_drug_started(p, drug, before);
                    }
                }
                self.daily_summary.add_external(STARTS + k, 1);
            });
        }
    }

    /// Person counts and drug-days use the same surviving end-of-day population
    /// as the all-drug stock. Attribution may overlap, physical counts cannot.
    pub(super) fn record_external_stocks(&mut self) {
        let fields = self.daily_summary.external_counts_mut();
        let drug = &self.treatment_program.external.drugs;
        let rif = 1u64 << drug[6];
        let levo = 1u64 << drug[5];
        let mut only_rif_or_hp = 0;
        let mut only_rif = 0;
        let people = self.treatments.current_people_count() as u64;
        for (p, masks, exclusive) in self.treatments.external_people() {
            let all = self.treatments.current_mask(p);
            let ordinary = all & !exclusive;
            fields[if ordinary == 0 { EXTERNAL_ONLY } else { BOTH }] += 1;
            only_rif_or_hp += u64::from((ordinary | masks[2]) & !rif == 0);
            only_rif += u64::from(all == rif);
            for (k, mask) in masks.into_iter().enumerate() {
                fields[ON_TREATMENT + k] += u64::from(mask != 0);
            }
            for (n, &d) in drug.iter().enumerate() {
                let bit = 1u64 << d;
                fields[EXCLUSIVE + n] += u64::from(exclusive & bit != 0);
                if n <= 5 {
                    fields[COMPONENTS + n] += u64::from(masks[0] & bit != 0);
                }
                if n == 6 {
                    fields[COMPONENTS + 6] += u64::from(masks[1] & bit != 0);
                }
                if n == 5 || n >= 7 {
                    let j = if n == 5 { 7 } else { n + 1 };
                    fields[COMPONENTS + j] += u64::from(masks[2] & bit != 0);
                }
            }
            fields[HP_ONLY_LEVO] += u64::from(masks[0] & !masks[2] & exclusive & levo != 0);
        }
        fields[ORDINARY] = people - fields[EXTERNAL_ONLY];
        // Rifampicin may also be prescribed for an ordinary infection.
        for &p in self.treatments.current_people() {
            let p = p as usize;
            if self.treatments.current_mask(p) == rif && self.treatments.external_masks(p) == [0; 3]
            {
                only_rif += 1;
                only_rif_or_hp += 1;
            }
        }
        fields[NO_RIF] = people - only_rif;
        fields[NO_RIF_HP] = people - only_rif_or_hp;
    }
}
