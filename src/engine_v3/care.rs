#[cfg(test)]
use crate::config::parameter_store;
use crate::config::{ParameterStore, RegionParameters};
use crate::engine_v3::demography::age_at_delta;
use crate::simulation::population::{Region, DRUG_SHORT_NAMES};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

const CLINICAL_FLAG_COUNT: usize = 8;
const ADMISSION_GROUP_COUNT: usize = RegionParameters::REGION_COUNT * CLINICAL_FLAG_COUNT;
const NO_POSITION: u32 = u32::MAX;
const NO_DAY: u32 = u32::MAX;

const FLAG_SEPSIS: u8 = 1 << 0;
const FLAG_SEVERE_SYMPTOMS: u8 = 1 << 1;
const FLAG_SERIOUS_RESISTANCE: u8 = 1 << 2;

const REGION_ORDER: [Region; RegionParameters::REGION_COUNT] = [
    Region::NorthAmerica,
    Region::SouthAmerica,
    Region::Africa,
    Region::Asia,
    Region::Europe,
    Region::Oceania,
    Region::Home,
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct CareAdmissionContext {
    pub region_living: u8,
    pub has_sepsis: bool,
    pub has_severe_symptomatic_infection: bool,
    pub has_serious_resistance: bool,
}

impl CareAdmissionContext {
    #[inline]
    fn group_index(self) -> usize {
        let mut flags = 0u8;
        flags |= u8::from(self.has_sepsis) * FLAG_SEPSIS;
        flags |= u8::from(self.has_severe_symptomatic_infection) * FLAG_SEVERE_SYMPTOMS;
        flags |= u8::from(self.has_serious_resistance) * FLAG_SERIOUS_RESISTANCE;
        self.region_living
            .min((RegionParameters::REGION_COUNT - 1) as u8) as usize
            * CLINICAL_FLAG_COUNT
            + flags as usize
    }

    #[inline]
    fn from_group(group: usize) -> Self {
        let flags = (group % CLINICAL_FLAG_COUNT) as u8;
        Self {
            region_living: (group / CLINICAL_FLAG_COUNT) as u8,
            has_sepsis: flags & FLAG_SEPSIS != 0,
            has_severe_symptomatic_infection: flags & FLAG_SEVERE_SYMPTOMS != 0,
            has_serious_resistance: flags & FLAG_SERIOUS_RESISTANCE != 0,
        }
    }
}

pub(crate) struct CareProgram {
    hospitalization_base_log_odds: f64,
    hospitalization_age_log_odds_per_year: f64,
    hospitalization_sepsis_log_odds: f64,
    hospitalization_symptomatic_log_odds: f64,
    hospitalization_serious_resistance_log_odds: f64,
    hospitalization_symptomatic_level_threshold: f64,
    hospitalization_region_log_odds: [f64; RegionParameters::REGION_COUNT],
    serious_illness_baseline_probability: f64,
    serious_illness_infection_probability: f64,
    pub(crate) serious_illness_duration_days: u32,
    hospital_recovery_rate_per_day: f64,
    hospital_max_days: u32,
    prevent_discharge_with_sepsis: bool,
    discharge_blocking_drug: Vec<u8>,
}

impl CareProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.f64(
            "admission.base_log_odds",
            self.hospitalization_base_log_odds,
        );
        identity.f64(
            "admission.age_log_odds_per_year",
            self.hospitalization_age_log_odds_per_year,
        );
        identity.f64(
            "admission.sepsis_log_odds",
            self.hospitalization_sepsis_log_odds,
        );
        identity.f64(
            "admission.symptomatic_log_odds",
            self.hospitalization_symptomatic_log_odds,
        );
        identity.f64(
            "admission.serious_resistance_log_odds",
            self.hospitalization_serious_resistance_log_odds,
        );
        identity.f64(
            "admission.symptomatic_level_threshold",
            self.hospitalization_symptomatic_level_threshold,
        );
        identity.f64_slice(
            "admission.region_log_odds[region]",
            &self.hospitalization_region_log_odds,
        );
        identity.f64(
            "admission.serious_illness_baseline_probability",
            self.serious_illness_baseline_probability,
        );
        identity.f64(
            "admission.serious_illness_infection_probability",
            self.serious_illness_infection_probability,
        );
        identity.u32(
            "admission.serious_illness_duration_days",
            self.serious_illness_duration_days,
        );
        identity.f64(
            "discharge.recovery_rate_per_day",
            self.hospital_recovery_rate_per_day,
        );
        identity.u32("discharge.maximum_days", self.hospital_max_days);
        identity.bool(
            "discharge.prevent_with_sepsis",
            self.prevent_discharge_with_sepsis,
        );
        identity.u8_slice(
            "discharge.blocking_drug[drug]",
            &self.discharge_blocking_drug,
        );
        identity.finish("supportive_care")
    }

    #[cfg(test)]
    pub(crate) fn from_default_store() -> Self {
        Self::from_store(parameter_store())
    }

    pub(crate) fn from_store(store: &ParameterStore) -> Self {
        Self {
            hospitalization_base_log_odds: store.globals.hospitalization_base_log_odds,
            hospitalization_age_log_odds_per_year: store
                .globals
                .hospitalization_log_odds_per_age_year,
            hospitalization_sepsis_log_odds: store.globals.hospitalization_log_odds_sepsis,
            hospitalization_symptomatic_log_odds: store
                .globals
                .hospitalization_log_odds_symptomatic_infection,
            hospitalization_serious_resistance_log_odds: store
                .globals
                .hospitalization_log_odds_serious_resistance_test_positive,
            hospitalization_symptomatic_level_threshold: store
                .globals
                .hospitalization_symptomatic_infection_level_threshold,
            hospitalization_region_log_odds: REGION_ORDER
                .map(|region| store.region.hospitalization_log_odds(region)),
            serious_illness_baseline_probability: store
                .required_numeric("serious_illness_baseline_admission_probability"),
            serious_illness_infection_probability: store
                .required_numeric("serious_illness_infection_admission_probability"),
            serious_illness_duration_days: store.required_numeric("serious_illness_duration_days")
                as u32,
            hospital_recovery_rate_per_day: store.globals.hospital_recovery_rate_per_day,
            hospital_max_days: store.globals.hospital_max_days.max(0.0) as u32,
            prevent_discharge_with_sepsis: store.globals.hospital_prevent_discharge_with_sepsis
                > 0.5,
            discharge_blocking_drug: DRUG_SHORT_NAMES
                .iter()
                .map(|&drug| u8::from(requires_hospital_management(drug)))
                .collect(),
        }
    }

    #[inline(always)]
    pub(crate) fn admission_probability(
        &self,
        age_days: u32,
        context: CareAdmissionContext,
    ) -> f64 {
        let mut log_odds = self.hospitalization_base_log_odds
            + (age_days as f64 / 365.0) * self.hospitalization_age_log_odds_per_year;
        if context.has_sepsis {
            log_odds += self.hospitalization_sepsis_log_odds;
        }
        if context.has_severe_symptomatic_infection {
            log_odds += self.hospitalization_symptomatic_log_odds;
        }
        if context.has_serious_resistance {
            log_odds += self.hospitalization_serious_resistance_log_odds;
        }
        log_odds += self
            .hospitalization_region_log_odds
            .get(context.region_living as usize)
            .copied()
            .unwrap_or(0.0);
        current_v1_logistic(log_odds)
    }

    /// Conditional on an accepted ordinary admission, marginalise over the
    /// unobserved reason. The age/region baseline is contained in the full
    /// admission probability. Only the excess is attributed to infection.
    fn serious_illness_probability(
        &self,
        age_days: u32,
        region_living: u8,
        admission_probability: f64,
    ) -> f64 {
        let baseline = self.admission_probability(
            age_days,
            CareAdmissionContext {
                region_living,
                has_sepsis: false,
                has_severe_symptomatic_infection: false,
                has_serious_resistance: false,
            },
        );
        let baseline_share = (baseline / admission_probability).min(1.0);
        baseline_share * self.serious_illness_baseline_probability
            + (1.0 - baseline_share) * self.serious_illness_infection_probability
    }

    #[inline]
    pub(crate) fn age_probability_increases(&self) -> bool {
        self.hospitalization_age_log_odds_per_year >= 0.0
    }

    #[inline]
    pub(crate) fn severe_symptom_level_threshold(&self) -> f64 {
        self.hospitalization_symptomatic_level_threshold
    }

    #[inline]
    pub(crate) fn discharge_blocking_drug(&self, drug_idx: usize) -> bool {
        self.discharge_blocking_drug[drug_idx] != 0
    }

    #[inline]
    pub(crate) fn discharge_allowed(
        &self,
        needs_inpatient_care: bool,
        sepsis_infections: u8,
        blocking_drugs: u8,
    ) -> bool {
        !needs_inpatient_care
            && blocking_drugs == 0
            && (!self.prevent_discharge_with_sepsis || sepsis_infections == 0)
    }
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct HospitalAdmissionEvent {
    pub person: u32,
    pub serious_illness: bool,
}

#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct HospitalAdmissionGenerationReport {
    pub groups_visited: u64,
    pub envelope_candidates: u64,
    pub admissions: u64,
}

pub(crate) struct CarePopulation {
    global_start: usize,
    age_probability_increases: bool,
    context_group_by_person: Vec<u8>,
    group_position_by_person: Vec<u32>,
    admission_groups: [Vec<u32>; ADMISSION_GROUP_COUNT],
    age_extreme_at_anchor: [i32; ADMISSION_GROUP_COUNT],
    age_extreme_valid: [bool; ADMISSION_GROUP_COUNT],
    alive_by_person: Vec<u8>,
    hospitalized_by_person: Vec<u8>,
    hospitalized_people: Vec<u32>,
    hospital_position_by_person: Vec<u32>,
    initial_hospital_days: Vec<u32>,
    admission_day_by_person: Vec<u32>,
    discharge_eligible_by_person: Vec<u8>,
    discharge_generation_by_person: Vec<u32>,
    discharge_due_day_by_person: Vec<u32>,
    discharge_heap: BinaryHeap<Reverse<(u32, u32, u32)>>,
    timeline_initialized: bool,
}

impl CarePopulation {
    pub(crate) fn new(
        global_start: usize,
        contexts: &[CareAdmissionContext],
        age_days_at_anchor: &[i32],
        alive: &[u8],
        hospitalized: &[bool],
        initial_hospital_days: &[u32],
        program: &CareProgram,
    ) -> Self {
        assert_eq!(contexts.len(), age_days_at_anchor.len());
        assert_eq!(contexts.len(), alive.len());
        assert_eq!(contexts.len(), hospitalized.len());
        assert_eq!(contexts.len(), initial_hospital_days.len());
        let people = contexts.len();
        let mut population = Self {
            global_start,
            age_probability_increases: program.age_probability_increases(),
            context_group_by_person: contexts
                .iter()
                .map(|context| context.group_index() as u8)
                .collect(),
            group_position_by_person: vec![NO_POSITION; people],
            admission_groups: std::array::from_fn(|_| Vec::new()),
            age_extreme_at_anchor: [0; ADMISSION_GROUP_COUNT],
            age_extreme_valid: [false; ADMISSION_GROUP_COUNT],
            alive_by_person: alive.to_vec(),
            hospitalized_by_person: hospitalized
                .iter()
                .zip(alive)
                .map(|(&value, &is_alive)| u8::from(value && is_alive != 0))
                .collect(),
            hospitalized_people: Vec::new(),
            hospital_position_by_person: vec![NO_POSITION; people],
            initial_hospital_days: initial_hospital_days.to_vec(),
            admission_day_by_person: vec![NO_DAY; people],
            discharge_eligible_by_person: vec![0; people],
            discharge_generation_by_person: vec![0; people],
            discharge_due_day_by_person: vec![NO_DAY; people],
            discharge_heap: BinaryHeap::new(),
            timeline_initialized: false,
        };

        for person in 0..people {
            if alive[person] == 0 {
                continue;
            }
            if hospitalized[person] {
                population.add_hospitalized(person);
            } else {
                population.add_to_admission_group(person, age_days_at_anchor[person]);
            }
        }
        population
    }

    pub(crate) fn initialize_timeline<F>(
        &mut self,
        timestep: u64,
        seed: u64,
        program: &CareProgram,
        mut discharge_allowed: F,
    ) where
        F: FnMut(usize) -> bool,
    {
        if self.timeline_initialized {
            return;
        }
        self.timeline_initialized = true;
        let day = timestep.min(u32::MAX as u64) as u32;
        let hospitalized = self.hospitalized_people.clone();
        for person_u32 in hospitalized {
            let person = person_u32 as usize;
            self.admission_day_by_person[person] =
                day.saturating_sub(self.initial_hospital_days[person]);
            self.set_discharge_eligibility(person, discharge_allowed(person), day, seed, program);
        }
        self.initial_hospital_days = Vec::new();
    }

    pub(crate) fn generate_admissions(
        &self,
        program: &CareProgram,
        timestep: u64,
        age_delta: u32,
        age_days_at_anchor: &[i32],
        seed: u64,
        events: &mut Vec<HospitalAdmissionEvent>,
    ) -> HospitalAdmissionGenerationReport {
        events.clear();
        let mut report = HospitalAdmissionGenerationReport::default();
        for group in 0..ADMISSION_GROUP_COUNT {
            let members = &self.admission_groups[group];
            if members.is_empty() {
                continue;
            }
            let context = CareAdmissionContext::from_group(group);
            let envelope_age = age_at_delta(self.age_extreme_at_anchor[group], age_delta);
            let envelope_probability = program.admission_probability(envelope_age, context);
            if envelope_probability <= 0.0 {
                continue;
            }
            report.groups_visited += 1;
            let stream = splitmix64(
                seed ^ timestep.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ (self.global_start as u64).rotate_left(23)
                    ^ (group as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ 0x243F_6A88_85A3_08D3,
            );
            let mut draw = splitmix64(stream);
            let mut position = geometric_failures(draw, envelope_probability);
            while position < members.len() {
                report.envelope_candidates += 1;
                let person = members[position] as usize;
                let exact_age = age_at_delta(age_days_at_anchor[person], age_delta);
                let probability = program.admission_probability(exact_age, context);
                debug_assert!(probability <= envelope_probability + 16.0 * f64::EPSILON);
                let event_draw = splitmix64(
                    seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                        ^ ((self.global_start + person) as u64).wrapping_mul(0xA076_1D64_78BD_642F)
                        ^ 0x1319_8A2E_0370_7344,
                );
                if unit_f64(event_draw) < (probability / envelope_probability).clamp(0.0, 1.0) {
                    // Separate stream, so changing the mixture never changes admission draws.
                    let illness_draw = splitmix64(
                        seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                            ^ ((self.global_start + person) as u64)
                                .wrapping_mul(0xA076_1D64_78BD_642F)
                            ^ 0x91CC_A829_54D1_BE23,
                    );
                    events.push(HospitalAdmissionEvent {
                        person: person as u32,
                        serious_illness: unit_f64(illness_draw)
                            < program.serious_illness_probability(
                                exact_age,
                                context.region_living,
                                probability,
                            ),
                    });
                }
                draw = splitmix64(draw);
                position = position
                    .saturating_add(1)
                    .saturating_add(geometric_failures(draw, envelope_probability));
            }
        }
        report.admissions = events.len() as u64;
        report
    }

    pub(crate) fn update_context(
        &mut self,
        person: usize,
        context: CareAdmissionContext,
        age_days_at_anchor: i32,
    ) {
        let next_group = context.group_index();
        let current_group = self.context_group_by_person[person] as usize;
        if current_group == next_group {
            return;
        }
        if self.alive_by_person[person] != 0 && self.hospitalized_by_person[person] == 0 {
            self.remove_from_admission_group(person);
        }
        self.context_group_by_person[person] = next_group as u8;
        if self.alive_by_person[person] != 0 && self.hospitalized_by_person[person] == 0 {
            self.add_to_admission_group(person, age_days_at_anchor);
        }
    }

    pub(crate) fn admit(&mut self, person: usize, timestep: u64) -> bool {
        if self.alive_by_person[person] == 0 || self.hospitalized_by_person[person] != 0 {
            return false;
        }
        self.remove_from_admission_group(person);
        self.hospitalized_by_person[person] = 1;
        self.add_hospitalized(person);
        self.admission_day_by_person[person] = timestep.min(u32::MAX as u64) as u32;
        self.invalidate_discharge(person);
        true
    }

    pub(crate) fn discharge(&mut self, person: usize, age_days_at_anchor: i32) -> bool {
        if self.alive_by_person[person] == 0 || self.hospitalized_by_person[person] == 0 {
            return false;
        }
        self.remove_hospitalized(person);
        self.hospitalized_by_person[person] = 0;
        self.admission_day_by_person[person] = NO_DAY;
        self.invalidate_discharge(person);
        self.discharge_eligible_by_person[person] = 0;
        self.add_to_admission_group(person, age_days_at_anchor);
        true
    }

    pub(crate) fn set_discharge_eligibility(
        &mut self,
        person: usize,
        eligible: bool,
        first_trial_day: u32,
        seed: u64,
        program: &CareProgram,
    ) {
        if self.alive_by_person[person] == 0 {
            return;
        }
        let eligible_u8 = u8::from(eligible);
        if self.discharge_eligible_by_person[person] == eligible_u8
            && (!eligible || self.discharge_due_day_by_person[person] != NO_DAY)
        {
            return;
        }
        self.invalidate_discharge(person);
        self.discharge_eligible_by_person[person] = eligible_u8;
        if !eligible || self.hospitalized_by_person[person] == 0 {
            return;
        }

        let admission_day = self.admission_day_by_person[person];
        let forced_day = admission_day
            .saturating_add(program.hospital_max_days)
            .max(first_trial_day);
        let generation = self.discharge_generation_by_person[person];
        let draw = splitmix64(
            seed ^ (self.global_start + person) as u64
                ^ (first_trial_day as u64).rotate_left(17)
                ^ (generation as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ 0x3C6E_F372_FE94_F82B,
        );
        let stochastic_day = if program.hospital_recovery_rate_per_day <= 0.0 {
            NO_DAY
        } else if program.hospital_recovery_rate_per_day >= 1.0 {
            first_trial_day
        } else {
            first_trial_day.saturating_add(
                geometric_failures(draw, program.hospital_recovery_rate_per_day)
                    .min(u32::MAX as usize) as u32,
            )
        };
        let due_day = forced_day.min(stochastic_day);
        if due_day != NO_DAY {
            self.discharge_due_day_by_person[person] = due_day;
            self.discharge_heap
                .push(Reverse((due_day, person as u32, generation)));
        }
    }

    pub(crate) fn take_due_discharges(&mut self, timestep: u64, due: &mut Vec<u32>) {
        due.clear();
        let day = timestep.min(u32::MAX as u64) as u32;
        while let Some(Reverse((due_day, person_u32, generation))) =
            self.discharge_heap.peek().copied()
        {
            if due_day > day {
                break;
            }
            self.discharge_heap.pop();
            let person = person_u32 as usize;
            if self.discharge_generation_by_person[person] != generation
                || self.discharge_due_day_by_person[person] != due_day
                || self.alive_by_person[person] == 0
                || self.hospitalized_by_person[person] == 0
                || self.discharge_eligible_by_person[person] == 0
            {
                continue;
            }
            self.discharge_due_day_by_person[person] = NO_DAY;
            due.push(person_u32);
        }
    }

    #[inline]
    pub(crate) fn is_hospitalized(&self, person: usize) -> bool {
        self.hospitalized_by_person[person] != 0
    }

    #[inline]
    pub(crate) fn hospitalized_count(&self) -> usize {
        self.hospitalized_people.len()
    }

    #[inline]
    pub(crate) fn hospitalized_people(&self) -> &[u32] {
        &self.hospitalized_people
    }

    /// The matched CurrentDemography constructor deliberately defers every
    /// run-calendar decision until the first explicit run configuration is
    /// supplied. Verify that no hidden timeline state escaped that boundary.
    pub(crate) fn assert_pristine_current_demography(&self, age_days_at_anchor: &[i32]) {
        assert!(!self.timeline_initialized);
        assert_eq!(self.initial_hospital_days.len(), self.alive_by_person.len());
        assert!(self.initial_hospital_days.iter().all(|&days| days == 0));
        assert!(self
            .admission_day_by_person
            .iter()
            .all(|&day| day == NO_DAY));
        assert!(self
            .discharge_eligible_by_person
            .iter()
            .all(|&value| value == 0));
        assert!(self
            .discharge_generation_by_person
            .iter()
            .all(|&value| value == 0));
        assert!(self
            .discharge_due_day_by_person
            .iter()
            .all(|&day| day == NO_DAY));
        assert!(self.discharge_heap.is_empty());
        self.assert_invariants(age_days_at_anchor);
    }

    pub(crate) fn remove_person(&mut self, person: usize) {
        if self.alive_by_person[person] == 0 {
            return;
        }
        if self.hospitalized_by_person[person] != 0 {
            self.remove_hospitalized(person);
        } else {
            self.remove_from_admission_group(person);
        }
        self.alive_by_person[person] = 0;
        self.hospitalized_by_person[person] = 0;
        self.admission_day_by_person[person] = NO_DAY;
        self.discharge_eligible_by_person[person] = 0;
        self.invalidate_discharge(person);
    }

    pub(crate) fn activate_person(
        &mut self,
        person: usize,
        hospitalized: bool,
        age_days_at_anchor: i32,
        timestep: u64,
    ) {
        debug_assert_eq!(self.alive_by_person[person], 0);
        self.alive_by_person[person] = 1;
        self.hospitalized_by_person[person] = u8::from(hospitalized);
        self.admission_day_by_person[person] = if hospitalized {
            timestep.min(u32::MAX as u64) as u32
        } else {
            NO_DAY
        };
        self.discharge_eligible_by_person[person] = 0;
        self.invalidate_discharge(person);
        if hospitalized {
            self.add_hospitalized(person);
        } else {
            self.add_to_admission_group(person, age_days_at_anchor);
        }
    }

    pub(crate) fn assert_invariants(&self, age_days_at_anchor: &[i32]) {
        let people = self.context_group_by_person.len();
        assert_eq!(people, age_days_at_anchor.len());
        let mut seen = vec![0u8; people];
        for group in 0..ADMISSION_GROUP_COUNT {
            for (position, &person_u32) in self.admission_groups[group].iter().enumerate() {
                let person = person_u32 as usize;
                assert_eq!(self.alive_by_person[person], 1);
                assert_eq!(self.hospitalized_by_person[person], 0);
                assert_eq!(self.context_group_by_person[person] as usize, group);
                assert_eq!(self.group_position_by_person[person] as usize, position);
                assert_eq!(seen[person], 0);
                seen[person] = 1;
                if self.age_probability_increases {
                    assert!(age_days_at_anchor[person] <= self.age_extreme_at_anchor[group]);
                } else {
                    assert!(age_days_at_anchor[person] >= self.age_extreme_at_anchor[group]);
                }
            }
            assert_eq!(
                self.age_extreme_valid[group],
                !self.admission_groups[group].is_empty()
            );
        }
        for (position, &person_u32) in self.hospitalized_people.iter().enumerate() {
            let person = person_u32 as usize;
            assert_eq!(self.alive_by_person[person], 1);
            assert_eq!(self.hospitalized_by_person[person], 1);
            assert_eq!(self.hospital_position_by_person[person] as usize, position);
            assert_eq!(self.group_position_by_person[person], NO_POSITION);
            assert_eq!(seen[person], 0);
            seen[person] = 1;
        }
        for (person, count) in seen.into_iter().enumerate() {
            assert_eq!(count, self.alive_by_person[person]);
        }
    }

    fn add_to_admission_group(&mut self, person: usize, age_days_at_anchor: i32) {
        let group = self.context_group_by_person[person] as usize;
        self.group_position_by_person[person] = self.admission_groups[group]
            .len()
            .try_into()
            .expect("v3 care admission group exceeds u32");
        self.admission_groups[group].push(person as u32);
        if !self.age_extreme_valid[group] {
            self.age_extreme_at_anchor[group] = age_days_at_anchor;
            self.age_extreme_valid[group] = true;
        } else if self.age_probability_increases {
            self.age_extreme_at_anchor[group] =
                self.age_extreme_at_anchor[group].max(age_days_at_anchor);
        } else {
            self.age_extreme_at_anchor[group] =
                self.age_extreme_at_anchor[group].min(age_days_at_anchor);
        }
    }

    fn remove_from_admission_group(&mut self, person: usize) {
        let group = self.context_group_by_person[person] as usize;
        let position = self.group_position_by_person[person] as usize;
        debug_assert!(position < self.admission_groups[group].len());
        self.admission_groups[group].swap_remove(position);
        if position < self.admission_groups[group].len() {
            let moved = self.admission_groups[group][position] as usize;
            self.group_position_by_person[moved] = position as u32;
        }
        self.group_position_by_person[person] = NO_POSITION;
        if self.admission_groups[group].is_empty() {
            self.age_extreme_valid[group] = false;
        }
    }

    fn add_hospitalized(&mut self, person: usize) {
        self.hospital_position_by_person[person] = self
            .hospitalized_people
            .len()
            .try_into()
            .expect("v3 hospitalized frontier exceeds u32");
        self.hospitalized_people.push(person as u32);
    }

    fn remove_hospitalized(&mut self, person: usize) {
        let position = self.hospital_position_by_person[person] as usize;
        self.hospitalized_people.swap_remove(position);
        if position < self.hospitalized_people.len() {
            let moved = self.hospitalized_people[position] as usize;
            self.hospital_position_by_person[moved] = position as u32;
        }
        self.hospital_position_by_person[person] = NO_POSITION;
    }

    fn invalidate_discharge(&mut self, person: usize) {
        self.discharge_generation_by_person[person] =
            self.discharge_generation_by_person[person].wrapping_add(1);
        self.discharge_due_day_by_person[person] = NO_DAY;
    }

    #[cfg(test)]
    pub(crate) fn admission_day_for_test(&self, person: usize) -> u32 {
        self.admission_day_by_person[person]
    }
}

#[inline(always)]
fn current_v1_logistic(log_odds: f64) -> f64 {
    // Official current v1 (`ed0243b4`, `rules/mod.rs`) evaluates
    // `1 / (1 + (-log_odds).fast_exp())`; `FastMath::fast_exp` casts its
    // f64 input to f32 before calling `fast_math::exp`, then widens the
    // result to f64. Keep that probability surface exact here. The sparse
    // admission sampler may differ mechanically, but its Bernoulli law must
    // consume the same probability.
    1.0 / (1.0 + fast_math::exp((-log_odds) as f32) as f64)
}

#[inline(always)]
fn unit_f64(draw: u64) -> f64 {
    ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

#[inline(always)]
fn open_unit_f64(draw: u64) -> f64 {
    (((draw >> 11) + 1) as f64) * (1.0 / (((1u64 << 53) + 1) as f64))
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

fn requires_hospital_management(drug_name: &str) -> bool {
    matches!(
        drug_name,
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
    )
}

#[inline(always)]
fn splitmix64(mut value: u64) -> u64 {
    value = value.wrapping_add(0x9E37_79B9_7F4A_7C15);
    value = (value ^ (value >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    value ^ (value >> 31)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn serious_illness_mix_conditions_on_the_ordinary_admission_probability() {
        let mut program = CareProgram::from_default_store();
        program.serious_illness_baseline_probability = 0.8;
        program.serious_illness_infection_probability = 0.1;
        let age = 365 * 65;
        let context = CareAdmissionContext::from_group(0);
        let base = program.admission_probability(age, context);
        assert_eq!(program.serious_illness_probability(age, 0, base), 0.8);
        assert_eq!(program.serious_illness_probability(age, 0, base / 2.0), 0.8);
        assert!((program.serious_illness_probability(age, 0, base * 2.0) - 0.45).abs() < 1e-12);
    }

    #[test]
    fn admission_formula_matches_current_v1_fast_math_surface() {
        let program = CareProgram::from_default_store();
        for age_days in [0, 28, 365, 30 * 365, 80 * 365, 120 * 365] {
            for region in 0..RegionParameters::REGION_COUNT {
                for flags in 0..CLINICAL_FLAG_COUNT {
                    let context =
                        CareAdmissionContext::from_group(region * CLINICAL_FLAG_COUNT + flags);
                    let mut log_odds = program.hospitalization_base_log_odds
                        + age_days as f64 / 365.0 * program.hospitalization_age_log_odds_per_year
                        + program.hospitalization_region_log_odds[region];
                    if context.has_sepsis {
                        log_odds += program.hospitalization_sepsis_log_odds;
                    }
                    if context.has_severe_symptomatic_infection {
                        log_odds += program.hospitalization_symptomatic_log_odds;
                    }
                    if context.has_serious_resistance {
                        log_odds += program.hospitalization_serious_resistance_log_odds;
                    }
                    let expected = 1.0 / (1.0 + fast_math::exp((-log_odds) as f32) as f64);
                    let actual = program.admission_probability(age_days, context);
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_bits(),
                        "current-v1 admission probability diverges at age {age_days}, region {region}, flags {flags}"
                    );
                }
            }
        }
    }

    #[test]
    fn admission_probability_f64_exp_is_a_non_v1_surface() {
        let program = CareProgram::from_default_store();
        let mut differing_cells = 0usize;
        for age_days in [0, 28, 365, 30 * 365, 80 * 365, 120 * 365] {
            for region in 0..RegionParameters::REGION_COUNT {
                for flags in 0..CLINICAL_FLAG_COUNT {
                    let context =
                        CareAdmissionContext::from_group(region * CLINICAL_FLAG_COUNT + flags);
                    let mut log_odds = program.hospitalization_base_log_odds
                        + age_days as f64 / 365.0 * program.hospitalization_age_log_odds_per_year
                        + program.hospitalization_region_log_odds[region];
                    if context.has_sepsis {
                        log_odds += program.hospitalization_sepsis_log_odds;
                    }
                    if context.has_severe_symptomatic_infection {
                        log_odds += program.hospitalization_symptomatic_log_odds;
                    }
                    if context.has_serious_resistance {
                        log_odds += program.hospitalization_serious_resistance_log_odds;
                    }
                    let precise = 1.0 / (1.0 + (-log_odds).exp());
                    differing_cells += usize::from(
                        program.admission_probability(age_days, context).to_bits()
                            != precise.to_bits(),
                    );
                }
            }
        }
        assert!(
            differing_cells > 0,
            "the prior f64-exp implementation must differ from current v1 on this fixture"
        );
    }

    #[test]
    fn geometric_failure_sampler_has_expected_mean() {
        for probability in [0.0001, 0.01, 0.28, 0.9] {
            let samples = 400_000u64;
            let observed = (0..samples)
                .map(|sample| geometric_failures(splitmix64(sample), probability) as f64)
                .sum::<f64>()
                / samples as f64;
            let expected = (1.0 - probability) / probability;
            let variance = (1.0 - probability) / (probability * probability);
            let tolerance = 6.0 * (variance / samples as f64).sqrt();
            assert!((observed - expected).abs() <= tolerance);
        }
    }

    #[test]
    fn sparse_admission_generator_preserves_heterogeneous_bernoulli_mean() {
        let program = CareProgram::from_default_store();
        let people = 50_000usize;
        let contexts = vec![
            CareAdmissionContext {
                region_living: 4,
                has_sepsis: false,
                has_severe_symptomatic_infection: false,
                has_serious_resistance: false,
            };
            people
        ];
        let ages = (0..people)
            .map(|person| ((person * 37) % (100 * 365)) as i32)
            .collect::<Vec<_>>();
        let alive = vec![1u8; people];
        let hospitalized = vec![false; people];
        let hospital_days = vec![0; people];
        let population = CarePopulation::new(
            0,
            &contexts,
            &ages,
            &alive,
            &hospitalized,
            &hospital_days,
            &program,
        );
        population.assert_invariants(&ages);

        let expected_per_day = ages
            .iter()
            .map(|&age| program.admission_probability(age as u32, contexts[0]))
            .sum::<f64>();
        let variance_per_day = ages
            .iter()
            .map(|&age| {
                let probability = program.admission_probability(age as u32, contexts[0]);
                probability * (1.0 - probability)
            })
            .sum::<f64>();
        let days = 500u64;
        let mut events = Vec::new();
        let observed = (0..days)
            .map(|day| {
                population
                    .generate_admissions(
                        &program,
                        day,
                        0,
                        &ages,
                        splitmix64(day ^ 0xA17E_5EED_D15E_A5E5),
                        &mut events,
                    )
                    .admissions
            })
            .sum::<u64>() as f64;
        let expected = expected_per_day * days as f64;
        let tolerance = 6.0 * (variance_per_day * days as f64).sqrt();
        assert!((observed - expected).abs() <= tolerance);
    }

    #[test]
    fn admission_membership_and_scheduled_discharge_remain_bijective() {
        let program = CareProgram::from_default_store();
        let people = 50_000usize;
        let contexts = (0..people)
            .map(|person| CareAdmissionContext {
                region_living: (person % RegionParameters::REGION_COUNT) as u8,
                has_sepsis: false,
                has_severe_symptomatic_infection: false,
                has_serious_resistance: false,
            })
            .collect::<Vec<_>>();
        let ages = (0..people)
            .map(|person| ((person * 19) % (100 * 365)) as i32)
            .collect::<Vec<_>>();
        let alive = vec![1u8; people];
        let hospitalized = vec![true; people];
        let hospital_days = vec![0; people];
        let mut population = CarePopulation::new(
            10_000,
            &contexts,
            &ages,
            &alive,
            &hospitalized,
            &hospital_days,
            &program,
        );
        population.initialize_timeline(100, 0x5EED, &program, |_| true);
        population.assert_invariants(&ages);

        let mut due = Vec::new();
        population.take_due_discharges(100, &mut due);
        let first_day = due.len() as f64;
        let expected = people as f64 * program.hospital_recovery_rate_per_day;
        let variance = people as f64
            * program.hospital_recovery_rate_per_day
            * (1.0 - program.hospital_recovery_rate_per_day);
        assert!((first_day - expected).abs() <= 6.0 * variance.sqrt());
        for person in due.iter().copied() {
            assert!(population.discharge(person as usize, ages[person as usize]));
        }

        for day in 101..=100 + program.hospital_max_days {
            population.take_due_discharges(day as u64, &mut due);
            for person in due.iter().copied() {
                assert!(population.discharge(person as usize, ages[person as usize]));
            }
        }
        assert_eq!(population.hospitalized_count(), 0);
        population.assert_invariants(&ages);

        let person = 17usize;
        population.update_context(
            person,
            CareAdmissionContext {
                region_living: 2,
                has_sepsis: true,
                has_severe_symptomatic_infection: true,
                has_serious_resistance: false,
            },
            ages[person],
        );
        assert!(population.admit(person, 200));
        assert!(population.is_hospitalized(person));
        assert!(population.discharge(person, ages[person]));
        population.assert_invariants(&ages);
    }
}
