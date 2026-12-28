#[cfg(test)]
use crate::config::parameter_store;
use crate::config::{ParameterStore, RegionParameters};
use crate::engine_v3::state::AlignedColumn;
use crate::simulation::population::{Region, BACTERIA_LIST};

const SEPSIS_AGE_BUCKETS: usize = 4;
const SYNDROME_COUNT: usize = 11;
const REGION_ORDER: [Region; RegionParameters::REGION_COUNT] = [
    Region::NorthAmerica,
    Region::SouthAmerica,
    Region::Africa,
    Region::Asia,
    Region::Europe,
    Region::Oceania,
    Region::Home,
];
const SEPSIS_AGE_SAMPLE_DAYS: [u32; SEPSIS_AGE_BUCKETS] = [0, 365, 30 * 365, 80 * 365];

#[derive(Debug, Clone, Copy)]
pub(crate) struct SepsisOnsetContext {
    pub age_days: u32,
    pub region: usize,
    pub syndrome: usize,
    pub immunodeficient: bool,
    pub hospitalized: bool,
    pub under_care: bool,
    pub active_infections: u8,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct SepsisRecoveryContext {
    pub age_days: u32,
    pub region: usize,
    pub immunodeficient: bool,
    pub hospitalized: bool,
}

/// Immutable, full-precision clinical progression parameters.
///
/// The hot runtime owns only dynamic state. All string lookup and scientific
/// parameter interpretation is completed once before worker threads start.
pub(crate) struct ClinicalProgressionProgram {
    bacteria_count: usize,
    symptom_base_log_odds: AlignedColumn<f64>,
    symptom_threshold_level: AlignedColumn<f64>,
    symptom_delay_days: AlignedColumn<i32>,
    symptom_level_log_odds: AlignedColumn<f64>,
    sepsis_baseline_log_odds: AlignedColumn<f64>,
    sepsis_level_log_odds: AlignedColumn<f64>,
    sepsis_duration_log_odds: AlignedColumn<f64>,
    sepsis_age_log_odds: AlignedColumn<f64>,
    sepsis_syndrome_log_odds: [f64; SYNDROME_COUNT],
    sepsis_onset_region_log_odds: [f64; RegionParameters::REGION_COUNT],
    sepsis_onset_immunodeficient_log_odds: f64,
    sepsis_onset_hospitalized_log_odds: f64,
    sepsis_onset_not_under_care_log_odds: f64,
    helicobacter_pylori_bacteria_idx: Option<usize>,
    sepsis_minimum_duration_days: i32,
    sepsis_recovery_base_log_odds: f64,
    sepsis_recovery_level_log_odds: f64,
    sepsis_recovery_hospitalized_log_odds: f64,
    sepsis_recovery_age_log_odds: [f64; SEPSIS_AGE_BUCKETS],
    sepsis_recovery_immunodeficient_log_odds: f64,
    sepsis_recovery_region_log_odds: [f64; RegionParameters::REGION_COUNT],
}

impl ClinicalProgressionProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.usize("dimension.bacteria", self.bacteria_count);
        identity.f64_slice(
            "symptom.base_log_odds[bacteria]",
            self.symptom_base_log_odds.as_slice(),
        );
        identity.f64_slice(
            "symptom.threshold_level[bacteria]",
            self.symptom_threshold_level.as_slice(),
        );
        identity.i32_slice(
            "symptom.delay_days[bacteria]",
            self.symptom_delay_days.as_slice(),
        );
        identity.f64_slice(
            "symptom.level_log_odds[bacteria]",
            self.symptom_level_log_odds.as_slice(),
        );
        identity.f64_slice(
            "sepsis.onset_baseline_log_odds[bacteria]",
            self.sepsis_baseline_log_odds.as_slice(),
        );
        identity.f64_slice(
            "sepsis.onset_level_log_odds[bacteria]",
            self.sepsis_level_log_odds.as_slice(),
        );
        identity.f64_slice(
            "sepsis.onset_duration_log_odds[bacteria]",
            self.sepsis_duration_log_odds.as_slice(),
        );
        identity.f64_slice(
            "sepsis.onset_age_log_odds[bacteria,age_bucket]",
            self.sepsis_age_log_odds.as_slice(),
        );
        identity.f64_slice(
            "sepsis.onset_syndrome_log_odds[syndrome]",
            &self.sepsis_syndrome_log_odds,
        );
        identity.f64_slice(
            "sepsis.onset_region_log_odds[region]",
            &self.sepsis_onset_region_log_odds,
        );
        identity.f64(
            "sepsis.onset_immunodeficient_log_odds",
            self.sepsis_onset_immunodeficient_log_odds,
        );
        identity.f64(
            "sepsis.onset_hospitalized_log_odds",
            self.sepsis_onset_hospitalized_log_odds,
        );
        identity.f64(
            "sepsis.onset_not_under_care_log_odds",
            self.sepsis_onset_not_under_care_log_odds,
        );
        identity.optional_usize(
            "special.helicobacter_pylori_bacteria_index",
            self.helicobacter_pylori_bacteria_idx,
        );
        identity.i32(
            "sepsis.minimum_duration_days",
            self.sepsis_minimum_duration_days,
        );
        identity.f64(
            "sepsis.recovery_base_log_odds",
            self.sepsis_recovery_base_log_odds,
        );
        identity.f64(
            "sepsis.recovery_level_log_odds",
            self.sepsis_recovery_level_log_odds,
        );
        identity.f64(
            "sepsis.recovery_hospitalized_log_odds",
            self.sepsis_recovery_hospitalized_log_odds,
        );
        identity.f64_slice(
            "sepsis.recovery_age_log_odds[age_bucket]",
            &self.sepsis_recovery_age_log_odds,
        );
        identity.f64(
            "sepsis.recovery_immunodeficient_log_odds",
            self.sepsis_recovery_immunodeficient_log_odds,
        );
        identity.f64_slice(
            "sepsis.recovery_region_log_odds[region]",
            &self.sepsis_recovery_region_log_odds,
        );
        super::genotype_epoch::course::identify(&mut identity);
        super::sti::identify(&mut identity);
        super::bone_joint::identify(&mut identity);
        super::cdi::identify(&mut identity);
        identity.finish("clinical_progression")
    }

    #[cfg(test)]
    pub(crate) fn from_default_store() -> Self {
        Self::from_store(parameter_store())
    }

    pub(crate) fn from_store(store: &ParameterStore) -> Self {
        let bacteria_count = BACTERIA_LIST.len();
        let mut symptom_base_log_odds = AlignedColumn::filled(bacteria_count, 0.0);
        let mut symptom_threshold_level = AlignedColumn::filled(bacteria_count, 0.0);
        let mut symptom_delay_days = AlignedColumn::filled(bacteria_count, 0);
        let mut symptom_level_log_odds = AlignedColumn::filled(bacteria_count, 0.0);
        let mut sepsis_baseline_log_odds = AlignedColumn::filled(bacteria_count, 0.0);
        let mut sepsis_level_log_odds = AlignedColumn::filled(bacteria_count, 0.0);
        let mut sepsis_duration_log_odds = AlignedColumn::filled(bacteria_count, 0.0);
        let mut sepsis_age_log_odds =
            AlignedColumn::filled(bacteria_count * SEPSIS_AGE_BUCKETS, 0.0);

        for bacteria_idx in 0..bacteria_count {
            symptom_base_log_odds.as_mut_slice()[bacteria_idx] =
                store.bacteria.symptom_onset_base_log_odds(bacteria_idx);
            symptom_threshold_level.as_mut_slice()[bacteria_idx] =
                store.bacteria.symptom_onset_threshold_level(bacteria_idx);
            symptom_delay_days.as_mut_slice()[bacteria_idx] =
                store.bacteria.symptom_onset_delay_days(bacteria_idx) as i32;
            symptom_level_log_odds.as_mut_slice()[bacteria_idx] = store
                .bacteria
                .symptom_onset_log_odds_per_level_unit(bacteria_idx);
            sepsis_baseline_log_odds.as_mut_slice()[bacteria_idx] =
                store.bacteria.sepsis_baseline_log_odds(bacteria_idx);
            sepsis_level_log_odds.as_mut_slice()[bacteria_idx] =
                store.bacteria.sepsis_log_odds_infection_level(bacteria_idx);
            sepsis_duration_log_odds.as_mut_slice()[bacteria_idx] = store
                .bacteria
                .sepsis_log_odds_infection_duration(bacteria_idx);
            for (age_bucket, age_days) in SEPSIS_AGE_SAMPLE_DAYS.iter().copied().enumerate() {
                sepsis_age_log_odds.as_mut_slice()
                    [bacteria_idx * SEPSIS_AGE_BUCKETS + age_bucket] = store
                    .age_dependent_bacteria_sepsis_risk_log_odds(
                        BACTERIA_LIST[bacteria_idx],
                        age_days,
                    );
            }
        }

        let sepsis_syndrome_log_odds =
            std::array::from_fn(|syndrome_idx| store.syndrome.sepsis_log_odds(syndrome_idx));
        let sepsis_recovery_region_log_odds =
            REGION_ORDER.map(|region| store.region.sepsis_recovery_log_odds(region));

        Self {
            bacteria_count,
            symptom_base_log_odds,
            symptom_threshold_level,
            symptom_delay_days,
            symptom_level_log_odds,
            sepsis_baseline_log_odds,
            sepsis_level_log_odds,
            sepsis_duration_log_odds,
            sepsis_age_log_odds,
            sepsis_syndrome_log_odds,
            sepsis_onset_region_log_odds: [
                store.globals.log_odds_sepsis_onset_region_north_america,
                store.globals.log_odds_sepsis_onset_region_south_america,
                store.globals.log_odds_sepsis_onset_region_africa,
                store.globals.log_odds_sepsis_onset_region_asia,
                store.globals.log_odds_sepsis_onset_region_europe,
                store.globals.log_odds_sepsis_onset_region_oceania,
                0.0,
            ],
            sepsis_onset_immunodeficient_log_odds: store
                .globals
                .log_odds_sepsis_onset_immunosuppressed,
            sepsis_onset_hospitalized_log_odds: store.globals.log_odds_sepsis_onset_hospitalized,
            sepsis_onset_not_under_care_log_odds: store
                .globals
                .log_odds_sepsis_onset_not_under_care,
            helicobacter_pylori_bacteria_idx: BACTERIA_LIST
                .iter()
                .position(|&bacteria| bacteria == "helicobacter_pylori"),
            sepsis_minimum_duration_days: store.globals.sepsis_minimum_duration_days,
            sepsis_recovery_base_log_odds: store.globals.sepsis_recovery_base_log_odds_per_day,
            sepsis_recovery_level_log_odds: store.globals.sepsis_recovery_log_odds_bacteria_level,
            sepsis_recovery_hospitalized_log_odds: store
                .globals
                .sepsis_recovery_log_odds_in_hospital,
            sepsis_recovery_age_log_odds: [
                store.globals.sepsis_recovery_log_odds_age_infant,
                store.globals.sepsis_recovery_log_odds_age_child,
                store.globals.sepsis_recovery_log_odds_age_adult,
                store.globals.sepsis_recovery_log_odds_age_elderly,
            ],
            sepsis_recovery_immunodeficient_log_odds: store
                .globals
                .sepsis_recovery_log_odds_immunosuppressed,
            sepsis_recovery_region_log_odds,
        }
    }

    #[inline(always)]
    pub(crate) fn onset_threshold(&self, bacteria_idx: usize) -> f64 {
        self.symptom_threshold_level.as_slice()[bacteria_idx]
    }

    #[inline(always)]
    pub(crate) fn symptom_onset_probability(
        &self,
        bacteria_idx: usize,
        level: f64,
        infection_duration_days: u16,
    ) -> f64 {
        debug_assert!(bacteria_idx < self.bacteria_count);
        if i32::from(infection_duration_days) < self.symptom_delay_days.as_slice()[bacteria_idx]
            || level < self.symptom_threshold_level.as_slice()[bacteria_idx]
        {
            return 0.0;
        }

        let level_above_threshold = level - self.symptom_threshold_level.as_slice()[bacteria_idx];
        // Current v1 evaluates this expression in f64, then narrows only the
        // exponent input through its local f32 fast-math implementation.
        let log_odds = self.symptom_base_log_odds.as_slice()[bacteria_idx]
            + level_above_threshold * self.symptom_level_log_odds.as_slice()[bacteria_idx];
        current_v1_logistic(log_odds)
    }

    #[inline(always)]
    pub(crate) fn sepsis_onset_probability(
        &self,
        bacteria_idx: usize,
        level: f64,
        infection_duration_days: u16,
        context: SepsisOnsetContext,
    ) -> f64 {
        debug_assert!(bacteria_idx < self.bacteria_count);
        if self.helicobacter_pylori_bacteria_idx == Some(bacteria_idx)
            && context.active_infections <= 1
        {
            return 0.0;
        }

        let age_log_odds = self.sepsis_age_log_odds.as_slice()
            [bacteria_idx * SEPSIS_AGE_BUCKETS + sepsis_onset_age_bucket(context.age_days)];
        let syndrome_log_odds = if context.syndrome == 0 {
            0.0
        } else {
            self.sepsis_syndrome_log_odds
                .get(context.syndrome)
                .copied()
                .unwrap_or(0.0)
        };
        let region_log_odds = self
            .sepsis_onset_region_log_odds
            .get(context.region)
            .copied()
            .unwrap_or(0.0);
        let immunodeficiency_log_odds = if context.immunodeficient {
            self.sepsis_onset_immunodeficient_log_odds
        } else {
            0.0
        };
        let hospitalization_log_odds = if context.hospitalized {
            self.sepsis_onset_hospitalized_log_odds
        } else {
            0.0
        };
        let not_under_care_log_odds = if context.under_care {
            0.0
        } else {
            self.sepsis_onset_not_under_care_log_odds
        };
        // Preserve current-v1's left-to-right expression evaluation before
        // applying its f32 fast-math sigmoid surface.
        let log_odds = self.sepsis_baseline_log_odds.as_slice()[bacteria_idx]
            + level * self.sepsis_level_log_odds.as_slice()[bacteria_idx]
            + f64::from(infection_duration_days)
                * self.sepsis_duration_log_odds.as_slice()[bacteria_idx]
            + age_log_odds
            + syndrome_log_odds
            + region_log_odds
            + immunodeficiency_log_odds
            + hospitalization_log_odds
            + not_under_care_log_odds;
        current_v1_logistic(log_odds)
    }

    #[inline(always)]
    pub(crate) fn sepsis_recovery_probability(
        &self,
        level: f64,
        context: SepsisRecoveryContext,
    ) -> f64 {
        // Current-v1 builds this value in statements, with hospital before
        // age. Keep that exact operation order because intermediate f64
        // rounding is part of the accepted numerical surface.
        let mut log_odds = self.sepsis_recovery_base_log_odds;
        log_odds += level * self.sepsis_recovery_level_log_odds;
        if context.hospitalized {
            log_odds += self.sepsis_recovery_hospitalized_log_odds;
        }
        log_odds += self.sepsis_recovery_age_log_odds[sepsis_recovery_age_bucket(context.age_days)];
        if context.immunodeficient {
            log_odds += self.sepsis_recovery_immunodeficient_log_odds;
        }
        log_odds += self
            .sepsis_recovery_region_log_odds
            .get(context.region)
            .copied()
            .unwrap_or(0.0);
        current_v1_logistic(log_odds)
    }

    #[inline]
    pub(crate) fn sepsis_minimum_duration_days(&self) -> i32 {
        self.sepsis_minimum_duration_days
    }
}

#[inline(always)]
fn current_v1_logistic(log_odds: f64) -> f64 {
    // Current v1's local `FastMath` trait narrows the exponent to f32 and
    // widens the approximate result before the surrounding f64 arithmetic.
    1.0 / (1.0 + fast_math::exp((-log_odds) as f32) as f64)
}

#[inline(always)]
fn sepsis_onset_age_bucket(age_days: u32) -> usize {
    if age_days <= 28 {
        0
    } else if age_days <= 365 * 18 {
        1
    } else if age_days <= 365 * 65 {
        2
    } else {
        3
    }
}

#[inline(always)]
fn sepsis_recovery_age_bucket(age_days: u32) -> usize {
    if age_days < 365 {
        0
    } else if age_days < 365 * 18 {
        1
    } else if age_days < 365 * 65 {
        2
    } else {
        3
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[inline]
    fn official_current_v1_logistic(log_odds: f64) -> f64 {
        1.0 / (1.0 + fast_math::exp((-log_odds) as f32) as f64)
    }

    #[inline]
    fn previous_precise_f64_logistic(log_odds: f64) -> f64 {
        if log_odds >= 0.0 {
            1.0 / (1.0 + (-log_odds).exp())
        } else {
            let odds = log_odds.exp();
            odds / (1.0 + odds)
        }
    }

    #[test]
    fn symptom_probability_matches_current_v1_fast_math_formula_and_gates() {
        let program = ClinicalProgressionProgram::from_default_store();
        let mut observed_precise_f64_difference = false;
        for bacteria_idx in 0..program.bacteria_count {
            let source = &parameter_store().bacteria;
            assert_eq!(
                program.symptom_base_log_odds.as_slice()[bacteria_idx].to_bits(),
                source.symptom_onset_base_log_odds(bacteria_idx).to_bits()
            );
            let threshold = program.symptom_threshold_level.as_slice()[bacteria_idx];
            let delay = program.symptom_delay_days.as_slice()[bacteria_idx].max(0) as u16;
            assert_eq!(
                program.symptom_onset_probability(bacteria_idx, threshold - 1.0e-9, delay),
                0.0
            );
            if delay > 0 {
                assert_eq!(
                    program.symptom_onset_probability(bacteria_idx, threshold + 1.0, delay - 1),
                    0.0
                );
            }
            assert_eq!(
                program
                    .symptom_onset_probability(bacteria_idx, threshold, delay)
                    .to_bits(),
                official_current_v1_logistic(
                    program.symptom_base_log_odds.as_slice()[bacteria_idx]
                )
                .to_bits(),
                "the current-v1 delay and level gates are inclusive"
            );
            let level = threshold + 0.75;
            let expected_level_above_threshold = level - threshold;
            let expected_log_odds = program.symptom_base_log_odds.as_slice()[bacteria_idx]
                + expected_level_above_threshold
                    * program.symptom_level_log_odds.as_slice()[bacteria_idx];
            let expected = official_current_v1_logistic(expected_log_odds);
            let actual = program.symptom_onset_probability(bacteria_idx, level, delay);
            assert_eq!(actual.to_bits(), expected.to_bits());
            let precise = previous_precise_f64_logistic(expected_log_odds);
            observed_precise_f64_difference |= actual.to_bits() != precise.to_bits();
        }
        assert!(
            observed_precise_f64_difference,
            "the fixture must distinguish current-v1 f32 fast math from precise f64 exp"
        );
    }

    #[test]
    fn sepsis_probabilities_match_current_v1_fast_math_and_operation_order() {
        let program = ClinicalProgressionProgram::from_default_store();
        let bacteria_idx = 0;
        let level = 2.75;
        let duration = 9;
        let context = SepsisOnsetContext {
            age_days: 72 * 365,
            region: 3,
            syndrome: 5,
            immunodeficient: true,
            hospitalized: true,
            under_care: false,
            active_infections: 2,
        };
        let expected_log_odds = program.sepsis_baseline_log_odds.as_slice()[bacteria_idx]
            + level * program.sepsis_level_log_odds.as_slice()[bacteria_idx]
            + f64::from(duration) * program.sepsis_duration_log_odds.as_slice()[bacteria_idx]
            + program.sepsis_age_log_odds.as_slice()[bacteria_idx * SEPSIS_AGE_BUCKETS + 3]
            + program.sepsis_syndrome_log_odds[context.syndrome]
            + program.sepsis_onset_region_log_odds[context.region]
            + program.sepsis_onset_immunodeficient_log_odds
            + program.sepsis_onset_hospitalized_log_odds
            + program.sepsis_onset_not_under_care_log_odds;
        let expected = official_current_v1_logistic(expected_log_odds);
        let actual = program.sepsis_onset_probability(bacteria_idx, level, duration, context);
        assert_eq!(actual.to_bits(), expected.to_bits());

        let recovery_context = SepsisRecoveryContext {
            age_days: context.age_days,
            region: context.region,
            immunodeficient: context.immunodeficient,
            hospitalized: context.hospitalized,
        };
        let mut expected_recovery_log_odds = program.sepsis_recovery_base_log_odds;
        expected_recovery_log_odds += level * program.sepsis_recovery_level_log_odds;
        expected_recovery_log_odds += program.sepsis_recovery_hospitalized_log_odds;
        expected_recovery_log_odds += program.sepsis_recovery_age_log_odds[3];
        expected_recovery_log_odds += program.sepsis_recovery_immunodeficient_log_odds;
        expected_recovery_log_odds += program.sepsis_recovery_region_log_odds[context.region];
        let expected_recovery = official_current_v1_logistic(expected_recovery_log_odds);
        let actual_recovery = program.sepsis_recovery_probability(level, recovery_context);
        assert_eq!(actual_recovery.to_bits(), expected_recovery.to_bits());
    }

    #[test]
    fn precise_f64_exp_is_a_non_v1_sepsis_surface() {
        let program = ClinicalProgressionProgram::from_default_store();
        let bacteria_idx = 0;
        let level = 2.75;
        let duration = 9;
        let context = SepsisOnsetContext {
            age_days: 72 * 365,
            region: 3,
            syndrome: 5,
            immunodeficient: true,
            hospitalized: true,
            under_care: false,
            active_infections: 2,
        };
        let log_odds = program.sepsis_baseline_log_odds.as_slice()[bacteria_idx]
            + level * program.sepsis_level_log_odds.as_slice()[bacteria_idx]
            + f64::from(duration) * program.sepsis_duration_log_odds.as_slice()[bacteria_idx]
            + program.sepsis_age_log_odds.as_slice()[bacteria_idx * SEPSIS_AGE_BUCKETS + 3]
            + program.sepsis_syndrome_log_odds[context.syndrome]
            + program.sepsis_onset_region_log_odds[context.region]
            + program.sepsis_onset_immunodeficient_log_odds
            + program.sepsis_onset_hospitalized_log_odds
            + program.sepsis_onset_not_under_care_log_odds;
        let precise = 1.0 / (1.0 + (-log_odds).exp());
        assert_ne!(
            program
                .sepsis_onset_probability(bacteria_idx, level, duration, context)
                .to_bits(),
            precise.to_bits()
        );
    }

    #[test]
    fn isolated_helicobacter_infection_cannot_trigger_sepsis() {
        let program = ClinicalProgressionProgram::from_default_store();
        let bacteria_idx = program
            .helicobacter_pylori_bacteria_idx
            .expect("H. pylori should exist in the scientific bacteria list");
        let context = SepsisOnsetContext {
            age_days: 40 * 365,
            region: 0,
            syndrome: 7,
            immunodeficient: false,
            hospitalized: false,
            under_care: false,
            active_infections: 1,
        };
        assert_eq!(
            program.sepsis_onset_probability(bacteria_idx, 5.0, 10_000, context),
            0.0
        );
    }

    #[test]
    fn governed_v1_symptom_onset_base_log_odds_matches_production_consumers() {
        // Exact governed-v1 values in BACTERIA_LIST order. EQ-01 P2 (decision
        // D1) governs by the original team's current settings at upstream
        // 775ab76, adopted as a whole; bacteria without an explicit key share
        // the -1.73 default (upstream src/config.rs:2261-2266). Against the
        // superseded frozen 27 July ed0243b4 snapshot the only change in this
        // family is helicobacter_pylori -5.3 -> -2.0 (upstream
        // src/config.rs:6821): daily symptom-onset base logistic(-5.3) ~ 0.5%
        // becomes logistic(-2.0) ~ 12%, the original team's current value.
        const GOVERNED_SYMPTOM_ONSET_BASE_LOG_ODDS: [f64; 42] = [
            -1.73, // acinetobacter_baumannii
            -1.73, // citrobacter_spp.
            -1.73, // enterobacter_spp.
            -1.73, // enterococcus_faecalis
            -1.73, // enterococcus_faecium
            -1.73, // escherichia_coli
            -1.73, // klebsiella_pneumoniae
            -1.73, // morganella_spp.
            -1.73, // proteus_spp.
            -1.73, // serratia_spp.
            0.2,   // p_stuartii
            -1.4,  // pseudomonas_aeruginosa
            -0.6,  // stenotrophomonas_maltophilia
            0.4,   // staphylococcus_aureus
            -1.4,  // staphylococcus_epidermidis
            1.4,   // streptococcus_pneumoniae
            -0.4,  // salmonella_enterica_serovar_typhi
            -0.4,  // salmonella_enterica_serovar_paratyphi_a
            -1.73, // invasive_non-typhoidal_salmonella_spp.
            0.4,   // shigella_spp.
            -1.1,  // neisseria_gonorrhoeae
            0.85,  // streptococcus_pyogenes
            -1.73, // streptococcus_agalactiae
            -1.73, // haemophilus_influenzae
            -3.5,  // chlamydia_trachomatis
            -2.0,  // mycoplasma_genitalium
            0.0,   // vibrio_cholerae
            -1.1,  // neisseria_meningitidis
            -1.73, // listeria_monocytogenes
            -1.73, // clostridioides_difficile
            -0.2,  // bacteroides_fragilis
            0.0,   // campylobacter_jejuni
            -1.73, // enterobacter_cloacae
            -1.73, // yersinia_enterocolitica
            -2.9,  // moraxella_catarrhalis
            -2.4,  // treponema_pallidum
            -0.6,  // bordetella_pertussis
            -2.0,  // helicobacter_pylori
            -6.9,  // mdr_mycobacterium_tuberculosis
            -1.73, // mycoplasma_pneumoniae
            -1.73, // legionella_pneumophila
            -1.73, // burkholderia_cepacia_complex
        ];

        let store = crate::config::reference_inputs_for_test();
        let program = ClinicalProgressionProgram::from_store(store);
        assert_eq!(
            BACTERIA_LIST.len(),
            GOVERNED_SYMPTOM_ONSET_BASE_LOG_ODDS.len()
        );
        assert_eq!(
            program.bacteria_count,
            GOVERNED_SYMPTOM_ONSET_BASE_LOG_ODDS.len()
        );

        for (bacteria, &expected) in GOVERNED_SYMPTOM_ONSET_BASE_LOG_ODDS.iter().enumerate() {
            assert_eq!(
                store
                    .bacteria
                    .symptom_onset_base_log_odds(bacteria)
                    .to_bits(),
                expected.to_bits(),
                "parameter-store symptom-onset base log-odds differs from governed v1 for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                program.symptom_base_log_odds.as_slice()[bacteria].to_bits(),
                expected.to_bits(),
                "compiled clinical symptom-onset base log-odds differs from governed v1 for {}",
                BACTERIA_LIST[bacteria]
            );
            let threshold = program.symptom_threshold_level.as_slice()[bacteria];
            let delay = program.symptom_delay_days.as_slice()[bacteria].max(0) as u16;
            assert_eq!(
                program
                    .symptom_onset_probability(bacteria, threshold, delay)
                    .to_bits(),
                official_current_v1_logistic(expected).to_bits(),
                "production symptom-onset probability at threshold differs from governed v1 for {}",
                BACTERIA_LIST[bacteria]
            );
        }
    }

    // ------------------------------------------------------------------
    // S50 same-prestate oracle layer T4: the gonorrhoeae symptom gate that
    // feeds bacterial identification. Shared claim boundary in the T-group
    // header of `engine_v3/testing.rs`: behavior-layer conformance to
    // pinned governed-v1 semantics only; no equivalence, model-output, or
    // empirical-binary claim; v1 RNG keying/order stays unpinned (D17
    // pending). The first failing cell name is the discriminator entry.
    // ------------------------------------------------------------------

    #[test]
    fn oracle_t4_gonorrhoeae_symptom_gate_frozen_bits() {
        let program =
            ClinicalProgressionProgram::from_store(crate::config::reference_inputs_for_test());
        let ng = BACTERIA_LIST
            .iter()
            .position(|&b| b == "neisseria_gonorrhoeae")
            .expect("gonorrhoeae is on the canonical roster");
        // Store-value self-assertions: the literals these cells read. The
        // gonorrhoeae base log-odds override is -1.1; threshold, delay, and
        // per-level slope hold the loop defaults (no gonorrhoeae overrides).
        assert_eq!(
            program.symptom_base_log_odds.as_slice()[ng].to_bits(),
            (-1.1f64).to_bits(),
            "T4.store base log odds"
        );
        assert_eq!(
            program.symptom_threshold_level.as_slice()[ng].to_bits(),
            0.5f64.to_bits(),
            "T4.store threshold level"
        );
        assert_eq!(
            program.symptom_delay_days.as_slice()[ng],
            1,
            "T4.store delay days"
        );
        assert_eq!(
            program.symptom_level_log_odds.as_slice()[ng].to_bits(),
            0.5f64.to_bits(),
            "T4.store level slope default"
        );

        // Gate cells: below the configured delay, and below the threshold,
        // the probability is exactly 0.0.
        for &level in &[0.4f64, 0.5, 0.6, 1.0, 1.5, 2.5] {
            assert_eq!(
                program.symptom_onset_probability(ng, level, 0),
                0.0,
                "T4.gate delay level {level}"
            );
        }
        assert_eq!(
            program.symptom_onset_probability(ng, 0.4, 1),
            0.0,
            "T4.gate below threshold"
        );
        assert_eq!(
            program.symptom_onset_probability(ng, 0.5 - 1.0e-9, 1),
            0.0,
            "T4.gate threshold strict"
        );

        // Above-gate cells: frozen f64 bits of the governed fast-math
        // logistic at log-odds -1.1 + (level - 0.5) * 0.5, cross-checked by
        // independent in-test composition from the literals above.
        let cells: &[(f64, u64)] = &[
            (0.5, 4_598_157_666_999_794_382),
            (0.6, 4_598_339_366_761_090_046),
            (1.0, 4_599_072_239_786_352_816),
            (1.5, 4_600_051_470_615_039_092),
            (2.5, 4_602_235_144_282_497_548),
        ];
        for &(level, want_bits) in cells {
            let expected_log_odds = -1.1f64 + (level - 0.5) * 0.5;
            let actual = program.symptom_onset_probability(ng, level, 1);
            assert_eq!(actual.to_bits(), want_bits, "T4.frozen level {level}");
            assert_eq!(
                actual.to_bits(),
                official_current_v1_logistic(expected_log_odds).to_bits(),
                "T4.composed level {level}"
            );
        }
    }
}
