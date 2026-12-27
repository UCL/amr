#[cfg(test)]
use crate::config::parameter_store;
use crate::config::{ParameterStore, RegionParameters};
use crate::engine_v3::demography::age_at_delta;
use crate::engine_v3::rng::splitmix64;
use crate::simulation::population::{Region, BACTERIA_LIST};
use std::collections::{HashMap, VecDeque};

const AGE_BAND_DAYS: u32 = 5 * 365;
const AGE_BAND_COUNT: usize = 25;
const REGION_COUNT: usize = RegionParameters::REGION_COUNT;
const CONTEXT_VARIANTS: usize = 8;
const GROUP_COUNT: usize = AGE_BAND_COUNT * REGION_COUNT * CONTEXT_VARIANTS;
const NO_POSITION: u32 = u32::MAX;
const NO_DAY: u32 = u32::MAX;
const TOXICITY_TIER_COUNT: usize = 64;

const REGION_ORDER: [Region; REGION_COUNT] = [
    Region::NorthAmerica,
    Region::SouthAmerica,
    Region::Africa,
    Region::Asia,
    Region::Europe,
    Region::Oceania,
    Region::Home,
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct BackgroundMortalityContext {
    pub region: u8,
    pub male: bool,
    pub immunodeficient: bool,
    pub hospitalized: bool,
}

impl BackgroundMortalityContext {
    #[inline]
    fn variant(self) -> usize {
        usize::from(self.male)
            | (usize::from(self.immunodeficient) << 1)
            | (usize::from(self.hospitalized) << 2)
    }

    #[inline]
    fn from_variant(region: usize, variant: usize) -> Self {
        Self {
            region: region as u8,
            male: variant & 1 != 0,
            immunodeficient: variant & 2 != 0,
            hospitalized: variant & 4 != 0,
        }
    }
}

pub(crate) struct MortalityProgram {
    background_baseline_log_odds: f64,
    baseline_1930_multiplier: f64,
    baseline_2035_multiplier: f64,
    improvement_half_life_years: f64,
    age_linear_log_odds: f64,
    age_quadratic_log_odds: f64,
    background_region_log_odds: [f64; REGION_COUNT],
    background_sex_log_odds: [f64; 2],
    background_immunodeficient_log_odds: f64,
    background_hospitalized_log_odds: f64,
    pub(crate) serious_illness_excess_death_probability: f64,
    infection_base_log_odds: f64,
    infection_level_log_odds: f64,
    infection_age_log_odds: [f64; 4],
    infection_immunodeficient_log_odds: f64,
    infection_hospitalized_log_odds: f64,
    infection_minimum_level: f64,
    infection_bacteria_log_odds: Vec<f64>,
    infection_syndrome_log_odds: [f64; 11],
    sepsis_base_log_odds: f64,
    sepsis_age_log_odds: [f64; 4],
    sepsis_immunodeficient_log_odds: f64,
    sepsis_level_log_odds: f64,
    sepsis_duration_log_odds: f64,
    sepsis_early_phase_log_odds: f64,
    sepsis_early_phase_days: f64,
    sepsis_not_under_care_log_odds: f64,
    sepsis_region_multiplier: [f64; REGION_COUNT],
    sepsis_bacteria_override: Vec<f64>,
}

impl MortalityProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.f64(
            "background.baseline_log_odds",
            self.background_baseline_log_odds,
        );
        identity.f64(
            "background.baseline_1930_multiplier",
            self.baseline_1930_multiplier,
        );
        identity.f64(
            "background.baseline_2035_multiplier",
            self.baseline_2035_multiplier,
        );
        identity.f64(
            "background.improvement_half_life_years",
            self.improvement_half_life_years,
        );
        identity.f64("background.age_linear_log_odds", self.age_linear_log_odds);
        identity.f64(
            "background.age_quadratic_log_odds",
            self.age_quadratic_log_odds,
        );
        identity.f64_slice(
            "background.region_log_odds[region]",
            &self.background_region_log_odds,
        );
        identity.f64_slice(
            "background.sex_log_odds[sex]",
            &self.background_sex_log_odds,
        );
        identity.f64(
            "background.immunodeficient_log_odds",
            self.background_immunodeficient_log_odds,
        );
        identity.f64(
            "background.hospitalized_log_odds",
            self.background_hospitalized_log_odds,
        );
        identity.f64(
            "background.serious_illness_excess_death_probability",
            self.serious_illness_excess_death_probability,
        );
        identity.f64("infection.base_log_odds", self.infection_base_log_odds);
        identity.f64("infection.level_log_odds", self.infection_level_log_odds);
        identity.f64_slice(
            "infection.age_log_odds[age_bucket]",
            &self.infection_age_log_odds,
        );
        identity.f64(
            "infection.immunodeficient_log_odds",
            self.infection_immunodeficient_log_odds,
        );
        identity.f64(
            "infection.hospitalized_log_odds",
            self.infection_hospitalized_log_odds,
        );
        identity.f64("infection.minimum_level", self.infection_minimum_level);
        identity.f64_slice(
            "infection.bacteria_log_odds[bacteria]",
            &self.infection_bacteria_log_odds,
        );
        identity.f64_slice(
            "infection.syndrome_log_odds[syndrome]",
            &self.infection_syndrome_log_odds,
        );
        identity.f64("sepsis.base_log_odds", self.sepsis_base_log_odds);
        identity.f64_slice("sepsis.age_log_odds[age_bucket]", &self.sepsis_age_log_odds);
        identity.f64(
            "sepsis.immunodeficient_log_odds",
            self.sepsis_immunodeficient_log_odds,
        );
        identity.f64("sepsis.level_log_odds", self.sepsis_level_log_odds);
        identity.f64("sepsis.duration_log_odds", self.sepsis_duration_log_odds);
        identity.f64(
            "sepsis.early_phase_log_odds",
            self.sepsis_early_phase_log_odds,
        );
        identity.f64("sepsis.early_phase_days", self.sepsis_early_phase_days);
        identity.f64(
            "sepsis.not_under_care_log_odds",
            self.sepsis_not_under_care_log_odds,
        );
        identity.f64_slice(
            "sepsis.region_multiplier[region]",
            &self.sepsis_region_multiplier,
        );
        identity.f64_slice(
            "sepsis.bacteria_log_odds_override[bacteria]",
            &self.sepsis_bacteria_override,
        );
        identity.finish("mortality")
    }

    #[cfg(test)]
    pub(crate) fn from_default_store() -> Self {
        Self::from_store(parameter_store())
    }

    pub(crate) fn from_store(store: &ParameterStore) -> Self {
        Self {
            background_baseline_log_odds: store.globals.background_mortality_baseline_log_odds,
            baseline_1930_multiplier: store.globals.mortality_baseline_1930_multiplier,
            baseline_2035_multiplier: store.globals.mortality_baseline_2035_multiplier,
            improvement_half_life_years: store.globals.mortality_improvement_half_life_years,
            age_linear_log_odds: store.globals.log_odds_mortality_per_year_of_age,
            age_quadratic_log_odds: store.globals.log_odds_mortality_per_year_of_age_squared,
            background_region_log_odds: REGION_ORDER
                .map(|region| store.region.mortality_log_odds(region)),
            background_sex_log_odds: [
                store.sex.mortality_log_odds("female"),
                store.sex.mortality_log_odds("male"),
            ],
            background_immunodeficient_log_odds: store.globals.log_odds_mortality_immunosuppressed,
            background_hospitalized_log_odds: store.globals.log_odds_mortality_hospitalized,
            serious_illness_excess_death_probability: store
                .required_numeric("serious_illness_excess_death_probability_per_day"),
            infection_base_log_odds: store.globals.infection_non_sepsis_base_log_odds,
            infection_level_log_odds: store.globals.infection_non_sepsis_log_odds_per_level,
            infection_age_log_odds: [
                store.globals.infection_non_sepsis_log_odds_age_infant,
                store.globals.infection_non_sepsis_log_odds_age_child,
                store.globals.infection_non_sepsis_log_odds_age_adult,
                store.globals.infection_non_sepsis_log_odds_age_elderly,
            ],
            infection_immunodeficient_log_odds: store
                .globals
                .infection_non_sepsis_log_odds_immunosuppressed,
            infection_hospitalized_log_odds: store
                .globals
                .infection_non_sepsis_log_odds_in_hospital,
            infection_minimum_level: store.globals.infection_non_sepsis_minimum_bacteria_level,
            infection_bacteria_log_odds: (0..BACTERIA_LIST.len())
                .map(|bacteria| {
                    store
                        .bacteria
                        .infection_non_sepsis_mortality_log_odds(bacteria)
                })
                .collect(),
            infection_syndrome_log_odds: std::array::from_fn(|syndrome| {
                store.syndrome.non_sepsis_mortality_log_odds(syndrome)
            }),
            sepsis_base_log_odds: store.globals.sepsis_death_base_log_odds,
            sepsis_age_log_odds: [
                store.globals.sepsis_death_log_odds_age_infant,
                store.globals.sepsis_death_log_odds_age_child,
                store.globals.sepsis_death_log_odds_age_adult,
                store.globals.sepsis_death_log_odds_age_elderly,
            ],
            sepsis_immunodeficient_log_odds: store.globals.sepsis_death_log_odds_immunosuppressed,
            sepsis_level_log_odds: store.globals.sepsis_death_log_odds_bacteria_level,
            sepsis_duration_log_odds: store.globals.sepsis_death_log_odds_duration,
            sepsis_early_phase_log_odds: store.globals.sepsis_death_log_odds_early_phase,
            sepsis_early_phase_days: store.globals.sepsis_death_early_phase_days,
            sepsis_not_under_care_log_odds: store.globals.sepsis_death_log_odds_not_under_care,
            sepsis_region_multiplier: REGION_ORDER
                .map(|region| store.region.sepsis_mortality_multiplier(region)),
            sepsis_bacteria_override: (0..BACTERIA_LIST.len())
                .map(|bacteria| store.bacteria.sepsis_death_log_odds_override(bacteria))
                .collect(),
        }
    }

    pub(crate) fn background_probability(
        &self,
        day: u64,
        age_days: u32,
        context: BackgroundMortalityContext,
    ) -> f64 {
        current_v1_logistic(self.background_log_odds(day, age_days as f64 / 365.0, context))
            .min(1.0)
    }

    pub(crate) fn background_envelope_probability(
        &self,
        day: u64,
        minimum_age_days: u32,
        maximum_age_days: u32,
        context: BackgroundMortalityContext,
    ) -> f64 {
        let minimum = minimum_age_days as f64 / 365.0;
        let maximum = maximum_age_days as f64 / 365.0;
        let mut maximum_log_odds = self
            .background_log_odds(day, minimum, context)
            .max(self.background_log_odds(day, maximum, context));
        if minimum < 80.0 && maximum > 80.0 {
            maximum_log_odds = maximum_log_odds.max(self.background_log_odds(day, 80.0, context));
        }
        if self.age_quadratic_log_odds < 0.0 {
            let vertex = 80.0 - self.age_linear_log_odds / (2.0 * self.age_quadratic_log_odds);
            if vertex >= minimum.max(80.0) && vertex <= maximum {
                maximum_log_odds =
                    maximum_log_odds.max(self.background_log_odds(day, vertex, context));
            }
        }
        current_v1_logistic(maximum_log_odds).min(1.0)
    }

    pub(crate) fn infection_non_sepsis_probability(
        &self,
        bacteria: usize,
        syndrome: usize,
        level: f64,
        age_days: u32,
        immunodeficient: bool,
        hospitalized: bool,
    ) -> f64 {
        if level <= self.infection_minimum_level {
            return 0.0;
        }
        // Preserve current v1's statement order as well as its f32
        // fast-math logistic surface. Reassociating these additions changes
        // representable probability witnesses even when every input is the
        // same.
        let mut log_odds = self.infection_base_log_odds;
        log_odds += self.infection_bacteria_log_odds[bacteria];
        log_odds += self.infection_syndrome_log_odds[syndrome.min(10)];
        log_odds += self.infection_level_log_odds * level;
        if hospitalized {
            log_odds += self.infection_hospitalized_log_odds;
        }
        log_odds += self.infection_age_log_odds[age_bucket(age_days)];
        if immunodeficient {
            log_odds += self.infection_immunodeficient_log_odds;
        }
        current_v1_logistic(log_odds).clamp(0.0, 1.0)
    }

    /// Exact configured strict boundary used by both the non-sepsis
    /// mortality route and S98 contributor attribution.
    #[inline]
    pub(crate) fn infection_non_sepsis_minimum_level(&self) -> f64 {
        self.infection_minimum_level
    }

    /// Lower the non-sepsis threshold in tests to isolate the outer
    /// INFECTION_EPS mortality gate from the default 0.5 threshold.
    #[cfg(test)]
    pub(crate) fn set_infection_minimum_level_for_test(&mut self, level: f64) {
        self.infection_minimum_level = level;
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn sepsis_probability(
        &self,
        age_days: u32,
        region: usize,
        immunodeficient: bool,
        under_care: bool,
        max_level: f64,
        max_duration_days: u16,
        max_bacteria_override: f64,
    ) -> f64 {
        let mut log_odds = self.sepsis_base_log_odds;
        log_odds += self.sepsis_age_log_odds[age_bucket(age_days)];
        log_odds += current_v1_fast_ln(self.sepsis_region_multiplier[region.min(REGION_COUNT - 1)]);
        if immunodeficient {
            log_odds += self.sepsis_immunodeficient_log_odds;
        }
        log_odds += max_level * self.sepsis_level_log_odds;
        let duration = f64::from(max_duration_days);
        if duration <= self.sepsis_early_phase_days {
            let fraction = 1.0 - duration / self.sepsis_early_phase_days;
            log_odds += self.sepsis_early_phase_log_odds * fraction;
        } else {
            log_odds += (duration - self.sepsis_early_phase_days) * self.sepsis_duration_log_odds;
        }
        if !under_care {
            log_odds += self.sepsis_not_under_care_log_odds;
        }
        if max_bacteria_override.is_finite() {
            log_odds += max_bacteria_override;
        }
        current_v1_logistic(log_odds)
    }

    #[inline]
    pub(crate) fn sepsis_bacteria_override(&self, bacteria: usize) -> f64 {
        self.sepsis_bacteria_override[bacteria]
    }

    fn background_log_odds(
        &self,
        day: u64,
        age_years: f64,
        context: BackgroundMortalityContext,
    ) -> f64 {
        let mut log_odds = self.background_baseline_log_odds;
        log_odds += current_v1_fast_ln(self.time_multiplier(day));
        log_odds += age_years * self.age_linear_log_odds;
        if age_years > 80.0 {
            log_odds += (age_years - 80.0).powi(2) * self.age_quadratic_log_odds;
        }
        log_odds +=
            self.background_region_log_odds[context.region.min((REGION_COUNT - 1) as u8) as usize];
        log_odds += self.background_sex_log_odds[usize::from(context.male)];
        if context.immunodeficient {
            log_odds += self.background_immunodeficient_log_odds;
        }
        if context.hospitalized {
            log_odds += self.background_hospitalized_log_odds;
        }
        log_odds
    }

    fn time_multiplier(&self, day: u64) -> f64 {
        let end_year = 2035.0 - 1930.0;
        if self.improvement_half_life_years <= 0.0 {
            return self.baseline_2035_multiplier;
        }
        let years = (day as f64 / 365.0).clamp(0.0, end_year);
        let rate = current_v1_fast_ln(2.0) / self.improvement_half_life_years;
        let end_decay = current_v1_fast_exp(-rate * end_year);
        let current_decay = current_v1_fast_exp(-rate * years);
        let normalized = if (1.0 - end_decay).abs() > f64::EPSILON {
            (current_decay - end_decay) / (1.0 - end_decay)
        } else {
            0.0
        };
        self.baseline_interpolate(normalized)
    }

    #[inline]
    fn baseline_interpolate(&self, normalized: f64) -> f64 {
        self.baseline_2035_multiplier
            + (self.baseline_1930_multiplier - self.baseline_2035_multiplier) * normalized
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct BackgroundCandidateReport {
    pub groups_visited: u64,
    pub envelope_candidates: u64,
    pub candidates: u64,
    pub age_transitions: u64,
}

pub(crate) struct AcuteMortalityAccumulator {
    touched_by_person: Vec<u8>,
    touched_people: Vec<u32>,
    non_sepsis_survival: Vec<f64>,
    septic_infections: Vec<u8>,
    max_septic_level: Vec<f64>,
    max_sepsis_duration: Vec<u16>,
    max_sepsis_bacteria_override: Vec<f64>,
}

pub(crate) struct ToxicityMortalityIndex {
    global_start: usize,
    tier_by_person: Vec<u8>,
    position_by_person: Vec<u32>,
    active_by_person: Vec<u8>,
    tiers: [Vec<u32>; TOXICITY_TIER_COUNT],
}

impl ToxicityMortalityIndex {
    pub(crate) fn new(global_start: usize, people: usize) -> Self {
        Self {
            global_start,
            tier_by_person: vec![0; people],
            position_by_person: vec![NO_POSITION; people],
            active_by_person: vec![0; people],
            tiers: std::array::from_fn(|_| Vec::new()),
        }
    }

    pub(crate) fn observe_hazard(&mut self, person: usize, hazard: f64) {
        if hazard.is_nan() || hazard <= 0.0 {
            return;
        }
        let tier = toxicity_tier(hazard);
        if self.active_by_person[person] == 0 {
            self.active_by_person[person] = 1;
            self.add(person, tier);
        } else if tier > self.tier_by_person[person] as usize {
            self.remove(person);
            self.add(person, tier);
        }
    }

    pub(crate) fn retier_exact(&mut self, person: usize, hazard: f64) {
        if self.active_by_person[person] == 0 {
            return;
        }
        if hazard.is_nan() || hazard <= 0.0 {
            self.remove(person);
            self.active_by_person[person] = 0;
            return;
        }
        let tier = toxicity_tier(hazard);
        if tier != self.tier_by_person[person] as usize {
            self.remove(person);
            self.add(person, tier);
        }
    }

    pub(crate) fn remove_person(&mut self, person: usize) {
        if self.active_by_person[person] == 0 {
            return;
        }
        self.remove(person);
        self.active_by_person[person] = 0;
    }

    pub(crate) fn generate_envelope_candidates(
        &self,
        day: u64,
        seed: u64,
        maximum_vulnerability_multiplier: f64,
        candidates: &mut Vec<u32>,
    ) -> u64 {
        candidates.clear();
        let mut groups = 0u64;
        for (tier, members) in self.tiers.iter().enumerate() {
            if members.is_empty() {
                continue;
            }
            let probability = toxicity_envelope_probability(tier, maximum_vulnerability_multiplier);
            if probability <= 0.0 {
                continue;
            }
            groups += 1;
            let mut draw = splitmix64(
                seed ^ day.wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ (self.global_start as u64).rotate_left(17)
                    ^ (tier as u64).wrapping_mul(0x94D0_49BB_1331_11EB),
            );
            let mut position = geometric_failures(draw, probability);
            while position < members.len() {
                candidates.push(members[position]);
                draw = splitmix64(draw);
                position = position
                    .saturating_add(1)
                    .saturating_add(geometric_failures(draw, probability));
            }
        }
        groups
    }

    #[inline]
    pub(crate) fn envelope_probability(
        &self,
        person: usize,
        maximum_vulnerability_multiplier: f64,
    ) -> f64 {
        toxicity_envelope_probability(
            self.tier_by_person[person] as usize,
            maximum_vulnerability_multiplier,
        )
    }

    fn add(&mut self, person: usize, tier: usize) {
        self.tier_by_person[person] = tier as u8;
        self.position_by_person[person] = self.tiers[tier]
            .len()
            .try_into()
            .expect("v3 toxicity mortality tier exceeds u32");
        self.tiers[tier].push(person as u32);
    }

    fn remove(&mut self, person: usize) {
        let tier = self.tier_by_person[person] as usize;
        let position = self.position_by_person[person] as usize;
        self.tiers[tier].swap_remove(position);
        self.position_by_person[person] = NO_POSITION;
        if position < self.tiers[tier].len() {
            let moved = self.tiers[tier][position] as usize;
            self.position_by_person[moved] = position as u32;
        }
    }

    pub(crate) fn assert_pristine(&self) {
        assert!(self.active_by_person.iter().all(|&active| active == 0));
        assert!(self
            .position_by_person
            .iter()
            .all(|&position| position == NO_POSITION));
        assert!(self.tiers.iter().all(Vec::is_empty));
    }

    #[cfg(any(test, debug_assertions))]
    pub(crate) fn assert_invariants(&self) {
        let mut seen = vec![false; self.active_by_person.len()];
        for (tier, members) in self.tiers.iter().enumerate() {
            for (position, &person) in members.iter().enumerate() {
                let person = person as usize;
                assert_eq!(self.active_by_person[person], 1);
                assert_eq!(self.tier_by_person[person] as usize, tier);
                assert_eq!(self.position_by_person[person] as usize, position);
                assert!(!seen[person]);
                seen[person] = true;
            }
        }
        for (person, &active) in self.active_by_person.iter().enumerate() {
            assert_eq!(seen[person], active != 0);
        }
    }
}

impl AcuteMortalityAccumulator {
    pub(crate) fn new(people: usize) -> Self {
        Self {
            touched_by_person: vec![0; people],
            touched_people: Vec::new(),
            non_sepsis_survival: vec![1.0; people],
            septic_infections: vec![0; people],
            max_septic_level: vec![0.0; people],
            max_sepsis_duration: vec![0; people],
            max_sepsis_bacteria_override: vec![f64::NEG_INFINITY; people],
        }
    }

    pub(crate) fn begin_day(&mut self) {
        for &person_u32 in &self.touched_people {
            let person = person_u32 as usize;
            self.touched_by_person[person] = 0;
            self.non_sepsis_survival[person] = 1.0;
            self.septic_infections[person] = 0;
            self.max_septic_level[person] = 0.0;
            self.max_sepsis_duration[person] = 0;
            self.max_sepsis_bacteria_override[person] = f64::NEG_INFINITY;
        }
        self.touched_people.clear();
    }

    pub(crate) fn observe_non_sepsis(&mut self, person: usize, death_probability: f64) {
        self.touch(person);
        self.non_sepsis_survival[person] *= 1.0 - death_probability.clamp(0.0, 1.0);
    }

    pub(crate) fn observe_sepsis(
        &mut self,
        person: usize,
        level: f64,
        duration: u16,
        bacteria_override: f64,
    ) {
        self.touch(person);
        self.septic_infections[person] = self.septic_infections[person].saturating_add(1);
        self.max_septic_level[person] = self.max_septic_level[person].max(level);
        self.max_sepsis_duration[person] = self.max_sepsis_duration[person].max(duration);
        self.max_sepsis_bacteria_override[person] =
            self.max_sepsis_bacteria_override[person].max(bacteria_override);
    }

    #[inline]
    pub(crate) fn touched_people(&self) -> &[u32] {
        &self.touched_people
    }

    pub(crate) fn assert_pristine(&self) {
        assert!(self.touched_people.is_empty());
        assert!(self.touched_by_person.iter().all(|&value| value == 0));
        assert!(self.non_sepsis_survival.iter().all(|&value| value == 1.0));
        assert!(self.septic_infections.iter().all(|&value| value == 0));
        assert!(self.max_septic_level.iter().all(|&value| value == 0.0));
        assert!(self.max_sepsis_duration.iter().all(|&value| value == 0));
        assert!(self
            .max_sepsis_bacteria_override
            .iter()
            .all(|&value| value == f64::NEG_INFINITY));
    }

    #[inline]
    pub(crate) fn infection_non_sepsis_risk(&self, person: usize) -> f64 {
        1.0 - self.non_sepsis_survival[person].clamp(0.0, 1.0)
    }

    #[inline]
    pub(crate) fn has_sepsis(&self, person: usize) -> bool {
        self.septic_infections[person] != 0
    }

    #[inline]
    pub(crate) fn max_septic_level(&self, person: usize) -> f64 {
        self.max_septic_level[person]
    }

    #[inline]
    pub(crate) fn max_sepsis_duration(&self, person: usize) -> u16 {
        self.max_sepsis_duration[person]
    }

    #[inline]
    pub(crate) fn max_sepsis_bacteria_override(&self, person: usize) -> f64 {
        self.max_sepsis_bacteria_override[person]
    }

    fn touch(&mut self, person: usize) {
        if self.touched_by_person[person] != 0 {
            return;
        }
        self.touched_by_person[person] = 1;
        self.touched_people.push(person as u32);
    }
}

/// A single exclusive expiry day per affected person. Fixed duration keeps
/// the queue ordered. Never iterate the hash table to assign random draws.
#[derive(Default)]
pub(crate) struct SeriousIllness {
    until: HashMap<u32, u64>,
    episodes: VecDeque<(u32, u64)>,
}

impl SeriousIllness {
    pub(crate) fn start(&mut self, person: u32, day: u64, duration: u32) {
        if duration == 0 || self.until.contains_key(&person) {
            return;
        }
        let end = day + u64::from(duration);
        self.until.insert(person, end);
        self.episodes.push_back((person, end));
    }

    pub(crate) fn expire(&mut self, day: u64) {
        while let Some(&(person, end)) = self.episodes.front() {
            if end > day {
                break;
            }
            self.episodes.pop_front();
            if self.until.get(&person) == Some(&end) {
                self.until.remove(&person);
            }
        }
    }

    pub(crate) fn remove_person(&mut self, person: u32) {
        self.until.remove(&person);
    }

    pub(crate) fn contains(&self, person: u32) -> bool {
        self.until.contains_key(&person)
    }

    pub(crate) fn len(&self) -> usize {
        self.until.len()
    }

    pub(crate) fn people(&self) -> impl Iterator<Item = u32> + '_ {
        self.until.keys().copied()
    }

    #[cfg(test)]
    pub(crate) fn scheduled_episodes(&self) -> impl Iterator<Item = (u32, u64)> + '_ {
        self.episodes.iter().copied()
    }

    /// Sample the independent excess risk only among recent episodes. A
    /// death removes membership immediately, leaving a harmless queue entry
    /// until expiry. Combining these candidates with ordinary background
    /// deaths gives p + (1 - p) * excess without changing the age envelopes.
    pub(crate) fn death_candidates(&self, mut draw: u64, excess: f64, out: &mut Vec<u32>) {
        out.clear();
        if self.until.is_empty() || excess == 0.0 {
            return;
        }
        let mut i = geometric_failures(draw, excess);
        while i < self.episodes.len() {
            let (person, end) = self.episodes[i];
            if self.until.get(&person) == Some(&end) {
                out.push(person);
            }
            draw = splitmix64(draw);
            i = i
                .saturating_add(1)
                .saturating_add(geometric_failures(draw, excess));
        }
    }
}

pub(crate) struct MortalityPopulation {
    global_start: usize,
    age_days_at_anchor: Vec<i32>,
    context_by_person: Vec<BackgroundMortalityContext>,
    group_by_person: Vec<u16>,
    position_by_person: Vec<u32>,
    alive: Vec<u8>,
    groups: Vec<Vec<u32>>,
    age_transition_due_day: Vec<u32>,
    age_transition_wheel: Vec<Vec<u32>>,
    timeline_anchor_day: Option<u32>,
}

impl MortalityPopulation {
    pub(crate) fn new(
        global_start: usize,
        age_days_at_anchor: Vec<i32>,
        contexts: Vec<BackgroundMortalityContext>,
        alive: &[u8],
    ) -> Self {
        assert_eq!(age_days_at_anchor.len(), contexts.len());
        assert_eq!(age_days_at_anchor.len(), alive.len());
        let people = contexts.len();
        let mut population = Self {
            global_start,
            age_days_at_anchor,
            context_by_person: contexts,
            group_by_person: vec![0; people],
            position_by_person: vec![NO_POSITION; people],
            alive: alive.to_vec(),
            groups: (0..GROUP_COUNT).map(|_| Vec::new()).collect(),
            age_transition_due_day: vec![NO_DAY; people],
            age_transition_wheel: (0..AGE_BAND_DAYS as usize).map(|_| Vec::new()).collect(),
            timeline_anchor_day: None,
        };
        for person in 0..people {
            if alive[person] != 0 {
                population.add(person, population.age_days_at_anchor[person].max(0) as u32);
            }
        }
        population
    }

    pub(crate) fn initialize_timeline(&mut self, day: u64) {
        if self.timeline_anchor_day.is_some() {
            return;
        }
        let day: u32 = day.try_into().expect("v3 mortality day exceeds u32");
        self.timeline_anchor_day = Some(day);
        for person in 0..self.alive.len() {
            if self.alive[person] != 0 {
                self.schedule_initial_age_transition(
                    person,
                    day,
                    self.age_days_at_anchor[person].max(0) as u32,
                );
            }
        }
    }

    pub(crate) fn process_age_transitions(&mut self, day: u64) -> u64 {
        let day: u32 = day.try_into().expect("v3 mortality day exceeds u32");
        let anchor = self.timeline_anchor_day.unwrap_or(day);
        let age_delta = day.saturating_sub(anchor).saturating_add(1);
        let bucket = day as usize % self.age_transition_wheel.len();
        let mut due = std::mem::take(&mut self.age_transition_wheel[bucket]);
        let mut transitions = 0u64;
        for person_u32 in due.drain(..) {
            let person = person_u32 as usize;
            if self.alive[person] == 0 || self.age_transition_due_day[person] != day {
                continue;
            }
            let age = age_at_delta(self.age_days_at_anchor[person], age_delta);
            self.remove(person);
            self.add(person, age);
            self.schedule_next_age_transition(person, day, age);
            transitions += 1;
        }
        transitions
    }

    pub(crate) fn update_context(
        &mut self,
        person: usize,
        context: BackgroundMortalityContext,
        age_days: u32,
    ) {
        if self.context_by_person[person] == context {
            return;
        }
        if self.alive[person] != 0 {
            self.remove(person);
        }
        self.context_by_person[person] = context;
        if self.alive[person] != 0 {
            self.add(person, age_days);
        }
    }

    pub(crate) fn remove_person(&mut self, person: usize) {
        if self.alive[person] == 0 {
            return;
        }
        self.remove(person);
        self.alive[person] = 0;
        self.age_transition_due_day[person] = NO_DAY;
    }

    pub(crate) fn activate_person(&mut self, person: usize, day: u64, age_days: u32) {
        debug_assert_eq!(self.alive[person], 0);
        self.alive[person] = 1;
        self.add(person, age_days);
        if self.timeline_anchor_day.is_some() {
            self.schedule_next_age_transition(
                person,
                day.try_into().expect("v3 mortality day exceeds u32"),
                age_days,
            );
        }
    }

    pub(crate) fn generate_background_candidates(
        &mut self,
        program: &MortalityProgram,
        day: u64,
        seed: u64,
        candidates: &mut Vec<u32>,
    ) -> BackgroundCandidateReport {
        candidates.clear();
        let age_transitions = self.process_age_transitions(day);
        let anchor = self.timeline_anchor_day.unwrap_or(day as u32);
        let age_delta = (day as u32).saturating_sub(anchor).saturating_add(1);
        let mut report = BackgroundCandidateReport {
            age_transitions,
            ..BackgroundCandidateReport::default()
        };
        for (group, members) in self.groups.iter().enumerate() {
            if members.is_empty() {
                continue;
            }
            let (age_band, context) = decode_group(group);
            let minimum_age = age_band as u32 * AGE_BAND_DAYS;
            let maximum_age = if age_band + 1 == AGE_BAND_COUNT {
                u32::MAX
            } else {
                minimum_age.saturating_add(AGE_BAND_DAYS - 1)
            };
            let envelope =
                program.background_envelope_probability(day, minimum_age, maximum_age, context);
            if envelope <= 0.0 {
                continue;
            }
            report.groups_visited += 1;
            let mut draw = splitmix64(
                seed ^ day.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ (self.global_start as u64).rotate_left(23)
                    ^ (group as u64).wrapping_mul(0xD1B5_4A32_D192_ED03),
            );
            let mut position = geometric_failures(draw, envelope);
            while position < members.len() {
                report.envelope_candidates += 1;
                let person = members[position] as usize;
                let age = age_at_delta(self.age_days_at_anchor[person], age_delta);
                let exact = program.background_probability(day, age, context);
                debug_assert!(exact <= envelope + 32.0 * f64::EPSILON);
                let event_draw = splitmix64(
                    seed ^ day.wrapping_mul(0x94D0_49BB_1331_11EB)
                        ^ ((self.global_start + person) as u64).wrapping_mul(0xA076_1D64_78BD_642F),
                );
                if unit_f64(event_draw) < (exact / envelope).clamp(0.0, 1.0) {
                    candidates.push(person as u32);
                }
                draw = splitmix64(draw);
                position = position
                    .saturating_add(1)
                    .saturating_add(geometric_failures(draw, envelope));
            }
        }
        report.candidates = candidates.len() as u64;
        report
    }

    fn add(&mut self, person: usize, age_days: u32) {
        let group = group_index(age_days, self.context_by_person[person]);
        self.group_by_person[person] = group as u16;
        self.position_by_person[person] = self.groups[group]
            .len()
            .try_into()
            .expect("v3 mortality group exceeds u32");
        self.groups[group].push(person as u32);
    }

    fn remove(&mut self, person: usize) {
        let group = self.group_by_person[person] as usize;
        let position = self.position_by_person[person] as usize;
        self.groups[group].swap_remove(position);
        self.position_by_person[person] = NO_POSITION;
        if position < self.groups[group].len() {
            let moved = self.groups[group][position] as usize;
            self.position_by_person[moved] = position as u32;
        }
    }

    fn schedule_next_age_transition(&mut self, person: usize, day: u32, age_days: u32) {
        let days = AGE_BAND_DAYS - age_days % AGE_BAND_DAYS;
        let due = day
            .checked_add(days)
            .expect("v3 mortality age transition day overflow");
        self.age_transition_due_day[person] = due;
        let bucket = due as usize % self.age_transition_wheel.len();
        self.age_transition_wheel[bucket].push(person as u32);
    }

    fn schedule_initial_age_transition(&mut self, person: usize, first_day: u32, age_days: u32) {
        let days = AGE_BAND_DAYS - age_days % AGE_BAND_DAYS;
        let due = first_day
            .checked_add(days.saturating_sub(1))
            .expect("v3 mortality initial age transition day overflow");
        self.age_transition_due_day[person] = due;
        let bucket = due as usize % self.age_transition_wheel.len();
        self.age_transition_wheel[bucket].push(person as u32);
    }

    pub(crate) fn assert_pristine(&self) {
        assert!(self.timeline_anchor_day.is_none());
        assert!(self.age_transition_due_day.iter().all(|&day| day == NO_DAY));
        assert!(self.age_transition_wheel.iter().all(Vec::is_empty));
        self.assert_invariants();
    }

    pub(crate) fn assert_invariants(&self) {
        let mut seen = vec![false; self.alive.len()];
        for (group, members) in self.groups.iter().enumerate() {
            for (position, &person) in members.iter().enumerate() {
                let person = person as usize;
                assert_ne!(self.alive[person], 0);
                assert!(!seen[person]);
                assert_eq!(self.group_by_person[person] as usize, group);
                assert_eq!(self.position_by_person[person] as usize, position);
                seen[person] = true;
            }
        }
        for (person, &alive) in self.alive.iter().enumerate() {
            assert_eq!(seen[person], alive != 0);
        }
    }
}

#[inline]
fn group_index(age_days: u32, context: BackgroundMortalityContext) -> usize {
    let age_band = (age_days / AGE_BAND_DAYS).min((AGE_BAND_COUNT - 1) as u32) as usize;
    (age_band * REGION_COUNT + context.region.min((REGION_COUNT - 1) as u8) as usize)
        * CONTEXT_VARIANTS
        + context.variant()
}

#[inline]
fn decode_group(group: usize) -> (usize, BackgroundMortalityContext) {
    let variant = group % CONTEXT_VARIANTS;
    let region_age = group / CONTEXT_VARIANTS;
    let region = region_age % REGION_COUNT;
    let age_band = region_age / REGION_COUNT;
    (
        age_band,
        BackgroundMortalityContext::from_variant(region, variant),
    )
}

#[inline]
fn age_bucket(age_days: u32) -> usize {
    if age_days < 365 {
        0
    } else if age_days < 18 * 365 {
        1
    } else if age_days < 65 * 365 {
        2
    } else {
        3
    }
}

#[inline]
fn toxicity_tier(hazard: f64) -> usize {
    debug_assert!(hazard > 0.0 && !hazard.is_nan());
    const MIN_TIER_UPPER: f64 = f64::from_bits((960u64) << 52); // 2^-63
    if hazard <= MIN_TIER_UPPER {
        return 0;
    }
    if hazard >= 0.5 {
        return TOXICITY_TIER_COUNT - 1;
    }
    let exponent = ((hazard.to_bits() >> 52) & 0x7ff) as i32 - 1023;
    (exponent + 64) as usize
}

#[inline]
fn toxicity_tier_upper_bound(tier: usize) -> f64 {
    debug_assert!(tier < TOXICITY_TIER_COUNT);
    if tier + 1 == TOXICITY_TIER_COUNT {
        return f64::INFINITY;
    }
    let exponent = tier as i32 - 63;
    f64::from_bits(((1023 + exponent) as u64) << 52)
}

#[inline]
fn toxicity_envelope_probability(tier: usize, maximum_vulnerability_multiplier: f64) -> f64 {
    if maximum_vulnerability_multiplier <= 0.0 || maximum_vulnerability_multiplier.is_nan() {
        return 0.0;
    }
    let upper = toxicity_tier_upper_bound(tier);
    if upper.is_infinite() {
        1.0
    } else {
        (upper * maximum_vulnerability_multiplier).clamp(0.0, 1.0)
    }
}

#[inline]
fn current_v1_logistic(log_odds: f64) -> f64 {
    1.0 / (1.0 + current_v1_fast_exp(-log_odds))
}

#[inline(always)]
fn current_v1_fast_exp(value: f64) -> f64 {
    // Current v1's local `FastMath` trait narrows to f32 for the approximate
    // operation and widens the result back to f64.
    fast_math::exp(value as f32) as f64
}

#[inline(always)]
fn current_v1_fast_ln(value: f64) -> f64 {
    fast_math::log2(value as f32) as f64 * std::f64::consts::LN_2
}

#[inline]
fn unit_f64(draw: u64) -> f64 {
    ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

#[inline]
fn open_unit_f64(draw: u64) -> f64 {
    (((draw >> 11) + 1) as f64) * (1.0 / (((1u64 << 53) + 1) as f64))
}

#[inline]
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn serious_illness_has_an_exclusive_expiry_and_no_refresh_or_stale_deaths() {
        let mut illness = SeriousIllness::default();
        let mut candidates = Vec::new();
        illness.start(0, 10, 0);
        assert_eq!(illness.len(), 0);
        illness.start(0, 10, 30);
        illness.start(1, 11, 30);
        illness.start(0, 15, 30);
        illness.remove_person(1);
        illness.expire(39);
        illness.death_candidates(123, 0.0, &mut candidates);
        assert!(candidates.is_empty());
        illness.death_candidates(123, 1.0, &mut candidates);
        assert_eq!(candidates, [0]);
        illness.expire(40);
        assert_eq!(illness.len(), 0);
        illness.start(0, 40, 30);
        illness.expire(41);
        assert!(illness.contains(0));
        illness.expire(70);
        assert!(illness.episodes.is_empty());
    }

    #[inline]
    fn official_v1_exp(value: f64) -> f64 {
        fast_math::exp(value as f32) as f64
    }

    #[inline]
    fn official_v1_ln(value: f64) -> f64 {
        fast_math::log2(value as f32) as f64 * std::f64::consts::LN_2
    }

    #[inline]
    fn official_v1_logistic(log_odds: f64) -> f64 {
        1.0 / (1.0 + official_v1_exp(-log_odds))
    }

    fn official_v1_time_multiplier(program: &MortalityProgram, day: u64) -> f64 {
        let end_years_since_1930 = 2035.0 - 1930.0;
        if program.improvement_half_life_years <= 0.0 {
            return program.baseline_2035_multiplier;
        }
        let years_since_1930 = day as f64 / 365.0;
        let clamped_years = years_since_1930.clamp(0.0, end_years_since_1930);
        let decay_rate = official_v1_ln(2.0) / program.improvement_half_life_years;
        let end_decay = official_v1_exp(-decay_rate * end_years_since_1930);
        let current_decay = official_v1_exp(-decay_rate * clamped_years);
        let normalized_decay = if (1.0 - end_decay).abs() > f64::EPSILON {
            (current_decay - end_decay) / (1.0 - end_decay)
        } else {
            0.0
        };
        program.baseline_2035_multiplier
            + (program.baseline_1930_multiplier - program.baseline_2035_multiplier)
                * normalized_decay
    }

    #[test]
    fn mortality_probabilities_match_current_v1_fast_math_and_operation_order() {
        let program = MortalityProgram::from_default_store();
        let contexts = [
            BackgroundMortalityContext {
                region: 0,
                male: false,
                immunodeficient: false,
                hospitalized: false,
            },
            BackgroundMortalityContext {
                region: 2,
                male: true,
                immunodeficient: true,
                hospitalized: true,
            },
            BackgroundMortalityContext {
                region: (REGION_COUNT - 1) as u8,
                male: false,
                immunodeficient: true,
                hospitalized: false,
            },
        ];
        for day in [0, 25_550, 38_325, 60_000] {
            for age_days in [0, 364, 365, 18 * 365, 65 * 365, 80 * 365, 120 * 365] {
                for context in contexts {
                    let age_years = age_days as f64 / 365.0;
                    let mut log_odds = program.background_baseline_log_odds;
                    log_odds += official_v1_ln(official_v1_time_multiplier(&program, day));
                    log_odds += age_years * program.age_linear_log_odds;
                    if age_years > 80.0 {
                        log_odds += (age_years - 80.0).powi(2) * program.age_quadratic_log_odds;
                    }
                    log_odds += program.background_region_log_odds[context.region as usize];
                    log_odds += program.background_sex_log_odds[usize::from(context.male)];
                    if context.immunodeficient {
                        log_odds += program.background_immunodeficient_log_odds;
                    }
                    if context.hospitalized {
                        log_odds += program.background_hospitalized_log_odds;
                    }
                    let expected = official_v1_logistic(log_odds).min(1.0);
                    assert_eq!(
                        program.background_probability(day, age_days, context).to_bits(),
                        expected.to_bits(),
                        "background mortality mismatch at day={day}, age={age_days}, context={context:?}"
                    );
                }
            }
        }

        let levels = [
            f64::from_bits(program.infection_minimum_level.to_bits() + 1),
            0.75,
            4.0,
        ];
        for bacteria in [0, BACTERIA_LIST.len() - 1] {
            for syndrome in [0, 10] {
                for level in levels {
                    for age_days in [0, 365, 18 * 365, 65 * 365] {
                        for (immunodeficient, hospitalized) in
                            [(false, false), (true, false), (false, true), (true, true)]
                        {
                            let mut log_odds = program.infection_base_log_odds;
                            log_odds += program.infection_bacteria_log_odds[bacteria];
                            log_odds += program.infection_syndrome_log_odds[syndrome];
                            log_odds += program.infection_level_log_odds * level;
                            if hospitalized {
                                log_odds += program.infection_hospitalized_log_odds;
                            }
                            log_odds += program.infection_age_log_odds[age_bucket(age_days)];
                            if immunodeficient {
                                log_odds += program.infection_immunodeficient_log_odds;
                            }
                            let expected = official_v1_logistic(log_odds).clamp(0.0, 1.0);
                            assert_eq!(
                                program
                                    .infection_non_sepsis_probability(
                                        bacteria,
                                        syndrome,
                                        level,
                                        age_days,
                                        immunodeficient,
                                        hospitalized,
                                    )
                                    .to_bits(),
                                expected.to_bits(),
                                "non-sepsis mortality mismatch at bacteria={bacteria}, syndrome={syndrome}, level={level}, age={age_days}, immune={immunodeficient}, hospital={hospitalized}"
                            );
                        }
                    }
                }
            }
        }

        let early = program.sepsis_early_phase_days.max(0.0) as u16;
        for age_days in [0, 365, 18 * 365, 65 * 365] {
            for region in [0, REGION_COUNT - 1] {
                for (immunodeficient, under_care) in
                    [(false, false), (true, false), (false, true), (true, true)]
                {
                    for duration in [0, early, early.saturating_add(1), 40] {
                        let max_level = 3.25;
                        let max_override = program.sepsis_bacteria_override[0];
                        let mut log_odds = program.sepsis_base_log_odds;
                        log_odds += program.sepsis_age_log_odds[age_bucket(age_days)];
                        log_odds += official_v1_ln(program.sepsis_region_multiplier[region]);
                        if immunodeficient {
                            log_odds += program.sepsis_immunodeficient_log_odds;
                        }
                        log_odds += max_level * program.sepsis_level_log_odds;
                        let duration_f64 = f64::from(duration);
                        if duration_f64 <= program.sepsis_early_phase_days {
                            let fraction = 1.0 - duration_f64 / program.sepsis_early_phase_days;
                            log_odds += program.sepsis_early_phase_log_odds * fraction;
                        } else {
                            log_odds += (duration_f64 - program.sepsis_early_phase_days)
                                * program.sepsis_duration_log_odds;
                        }
                        if !under_care {
                            log_odds += program.sepsis_not_under_care_log_odds;
                        }
                        if max_override.is_finite() {
                            log_odds += max_override;
                        }
                        let expected = official_v1_logistic(log_odds);
                        assert_eq!(
                            program
                                .sepsis_probability(
                                    age_days,
                                    region,
                                    immunodeficient,
                                    under_care,
                                    max_level,
                                    duration,
                                    max_override,
                                )
                                .to_bits(),
                            expected.to_bits(),
                            "sepsis mortality mismatch at age={age_days}, region={region}, immune={immunodeficient}, care={under_care}, duration={duration}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn precise_f64_exp_is_a_non_v1_mortality_surface() {
        let program = MortalityProgram::from_default_store();
        let mut differing_cells = 0usize;
        for day in [0, 25_550, 38_325] {
            for age_days in [0, 365, 30 * 365, 80 * 365, 120 * 365] {
                for context in [
                    BackgroundMortalityContext {
                        region: 0,
                        male: false,
                        immunodeficient: false,
                        hospitalized: false,
                    },
                    BackgroundMortalityContext {
                        region: 4,
                        male: true,
                        immunodeficient: true,
                        hospitalized: true,
                    },
                ] {
                    let log_odds =
                        program.background_log_odds(day, age_days as f64 / 365.0, context);
                    let precise = if log_odds >= 0.0 {
                        1.0 / (1.0 + (-log_odds).exp())
                    } else {
                        let odds = log_odds.exp();
                        odds / (1.0 + odds)
                    };
                    differing_cells += usize::from(
                        program
                            .background_probability(day, age_days, context)
                            .to_bits()
                            != precise.to_bits(),
                    );
                }
            }
        }
        assert!(
            differing_cells > 0,
            "the preceding precise-f64 implementation must differ on this current-v1 fixture"
        );
    }

    #[test]
    fn background_envelope_bounds_every_exact_age_in_band() {
        let program = MortalityProgram::from_default_store();
        for context in [
            BackgroundMortalityContext {
                region: 0,
                male: false,
                immunodeficient: false,
                hospitalized: false,
            },
            BackgroundMortalityContext {
                region: 2,
                male: true,
                immunodeficient: true,
                hospitalized: true,
            },
        ] {
            for band in 0..AGE_BAND_COUNT {
                let start = band as u32 * AGE_BAND_DAYS;
                let end = start + AGE_BAND_DAYS - 1;
                let envelope = program.background_envelope_probability(25_550, start, end, context);
                for age in (start..=end).step_by(17) {
                    assert!(
                        program.background_probability(25_550, age, context)
                            <= envelope + 32.0 * f64::EPSILON
                    );
                }
            }
        }
    }

    #[test]
    fn mortality_population_age_transitions_and_context_moves_stay_bijective() {
        let people = 50_000usize;
        let ages = (0..people)
            .map(|person| ((person as u32 * 37) % (100 * 365)) as i32)
            .collect::<Vec<_>>();
        let alive = vec![1u8; people];
        let contexts = (0..people)
            .map(|person| BackgroundMortalityContext {
                region: (person % REGION_COUNT) as u8,
                male: person & 1 != 0,
                immunodeficient: person % 19 == 0,
                hospitalized: person % 47 == 0,
            })
            .collect::<Vec<_>>();
        let mut population = MortalityPopulation::new(100_000, ages, contexts, &alive);
        population.initialize_timeline(25_550);
        for day in 25_550..27_500u64 {
            population.process_age_transitions(day);
            if day % 31 == 0 {
                let person = day as usize % people;
                let mut context = population.context_by_person[person];
                context.hospitalized = !context.hospitalized;
                let age = age_at_delta(
                    population.age_days_at_anchor[person],
                    day as u32 - population.timeline_anchor_day.unwrap() + 1,
                );
                population.update_context(person, context, age);
            }
        }
        for person in (0..people).step_by(101) {
            population.remove_person(person);
        }
        population.assert_invariants();
    }

    #[test]
    fn toxicity_tiers_always_bound_the_exact_hazard() {
        let minimum = toxicity_tier_upper_bound(0);
        for hazard in [
            f64::MIN_POSITIVE,
            minimum,
            f64::from_bits(minimum.to_bits() + 1),
            1.0e-15,
            1.0e-10,
            0.25,
            0.499_999_999,
            0.5,
            1.0,
            100.0,
            f64::INFINITY,
        ] {
            let tier = toxicity_tier(hazard);
            assert!(hazard <= toxicity_tier_upper_bound(tier));
        }
    }

    #[test]
    fn toxicity_index_moves_up_lazily_and_retires_zero_hazard() {
        let mut index = ToxicityMortalityIndex::new(100, 8);
        index.observe_hazard(3, 1.0e-12);
        let original_tier = index.tier_by_person[3];
        index.observe_hazard(3, 1.0e-15);
        assert_eq!(index.tier_by_person[3], original_tier);
        index.observe_hazard(3, 1.0e-6);
        assert!(index.tier_by_person[3] > original_tier);
        index.retier_exact(3, 1.0e-15);
        assert!(index.tier_by_person[3] < original_tier);
        index.retier_exact(3, 0.0);
        assert_eq!(index.active_by_person[3], 0);
        index.assert_invariants();
    }
}
