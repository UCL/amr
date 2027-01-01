#[cfg(test)]
use crate::config::parameter_store;
use crate::config::{ParameterStore, RegionParameters};
use crate::engine_v3::rng::splitmix64;
use crate::simulation::population::{Region, BACTERIA_LIST, DRUG_SHORT_NAMES, INFECTION_EPS};

const NO_MARKER_DRUG: u8 = u8::MAX;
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
pub(crate) struct TestingContext {
    pub region: usize,
    pub hospitalized: bool,
    pub immunodeficient: bool,
    pub has_sepsis: bool,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct DailyTestingRates {
    bacterial_base: f64,
    resistance_base: f64,
    pub bacterial_available: bool,
    pub resistance_available: bool,
}

/// Immutable testing parameters and compact diagnostic interpretation.
///
/// Temporal adoption is evaluated once per owner and day. Per-infection work
/// then consists only of state gates, context multipliers, and event draws.
pub(crate) struct TestingProgram {
    bacteria_count: usize,
    drug_count: usize,
    test_delay_days: i32,
    resistance_result_delay_days: i32,
    bacterial_available_from_day: i32,
    resistance_available_from_day: i32,
    test_error_probability: f64,
    test_error_value: f64,
    bacterial_base_rate: f64,
    bacterial_initial_adoption: f64,
    bacterial_max_temporal_multiplier: f64,
    bacterial_hospital_multiplier: f64,
    resistance_base_rate: f64,
    resistance_initial_adoption: f64,
    resistance_max_temporal_multiplier: f64,
    resistance_hospital_multiplier: f64,
    immunodeficient_multiplier: f64,
    sepsis_multiplier: f64,
    bacteria_available_from_day: Vec<i32>,
    region_multiplier: [f64; RegionParameters::REGION_COUNT],
    serious_marker_drug_by_bacteria: Vec<u8>,
}

impl TestingProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.u32("ast.specimen_and_late_review_rules", 1);
        identity.usize("dimension.bacteria", self.bacteria_count);
        identity.usize("dimension.drug", self.drug_count);
        identity.i32("delay.bacterial_result_days", self.test_delay_days);
        identity.i32(
            "delay.resistance_result_days",
            self.resistance_result_delay_days,
        );
        identity.i32(
            "availability.bacterial_global_day",
            self.bacterial_available_from_day,
        );
        identity.i32(
            "availability.resistance_global_day",
            self.resistance_available_from_day,
        );
        identity.f64("error.probability", self.test_error_probability);
        identity.f64("error.resistance_value", self.test_error_value);
        identity.f64("rate.bacterial_base", self.bacterial_base_rate);
        identity.f64(
            "rate.bacterial_initial_adoption",
            self.bacterial_initial_adoption,
        );
        identity.f64(
            "rate.bacterial_max_temporal_multiplier",
            self.bacterial_max_temporal_multiplier,
        );
        identity.f64(
            "rate.bacterial_hospital_multiplier",
            self.bacterial_hospital_multiplier,
        );
        identity.f64("rate.resistance_base", self.resistance_base_rate);
        identity.f64(
            "rate.resistance_initial_adoption",
            self.resistance_initial_adoption,
        );
        identity.f64(
            "rate.resistance_max_temporal_multiplier",
            self.resistance_max_temporal_multiplier,
        );
        identity.f64(
            "rate.resistance_hospital_multiplier",
            self.resistance_hospital_multiplier,
        );
        identity.f64(
            "rate.immunodeficient_multiplier",
            self.immunodeficient_multiplier,
        );
        identity.f64("rate.sepsis_multiplier", self.sepsis_multiplier);
        identity.i32_slice(
            "availability.bacterial_day[bacteria]",
            &self.bacteria_available_from_day,
        );
        identity.f64_slice("rate.region_multiplier[region]", &self.region_multiplier);
        identity.u8_slice(
            "interpretation.serious_marker_drug[bacteria]",
            &self.serious_marker_drug_by_bacteria,
        );
        identity.finish("diagnostic_testing")
    }

    #[cfg(test)]
    pub(crate) fn from_default_store() -> Self {
        Self::from_store(parameter_store())
    }

    pub(crate) fn from_store(store: &ParameterStore) -> Self {
        assert!(
            DRUG_SHORT_NAMES.len() <= u64::BITS as usize,
            "compact v3 diagnostic error masks require at most 64 drugs"
        );
        assert!(
            DRUG_SHORT_NAMES.len() < NO_MARKER_DRUG as usize,
            "v3 diagnostic marker index overflow"
        );

        let bacteria_available_from_day = BACTERIA_LIST
            .iter()
            .map(|&bacteria| {
                let key = format!(
                    "{}_test_availability_year",
                    bacteria.to_lowercase().replace(' ', "_")
                );
                store
                    .optional_numeric_declared(
                        &key,
                        "optional_calendar_year_to_diagnostic_availability_day",
                    )
                    .map(|year| ((year - 1930.0) * 365.25) as i32)
                    .unwrap_or(-1)
            })
            .collect();
        let serious_marker_drug_by_bacteria = BACTERIA_LIST
            .iter()
            .map(|&bacteria| {
                serious_resistance_marker_drug(bacteria)
                    .and_then(|marker| DRUG_SHORT_NAMES.iter().position(|&drug| drug == marker))
                    .map(|drug| drug as u8)
                    .unwrap_or(NO_MARKER_DRUG)
            })
            .collect();

        Self {
            bacteria_count: BACTERIA_LIST.len(),
            drug_count: DRUG_SHORT_NAMES.len(),
            test_delay_days: store.required_numeric("test_delay_days") as i32,
            resistance_result_delay_days: store
                .required_numeric("resistance_test_result_delay_days")
                as i32,
            bacterial_available_from_day: store
                .required_numeric("bacterial_testing_available_from_day")
                as i32,
            resistance_available_from_day: store
                .required_numeric("resistance_testing_available_from_day")
                as i32,
            test_error_probability: store
                .required_numeric("test_r_error_probability")
                .clamp(0.0, 1.0),
            test_error_value: store.required_numeric("test_r_error_value"),
            bacterial_base_rate: store.required_numeric("bacterial_testing_base_rate_per_day"),
            bacterial_initial_adoption: store
                .required_numeric("bacterial_testing_initial_adoption_rate"),
            bacterial_max_temporal_multiplier: store
                .required_numeric("bacterial_testing_max_temporal_multiplier"),
            bacterial_hospital_multiplier: store
                .required_numeric("bacterial_testing_hospital_multiplier"),
            resistance_base_rate: store.required_numeric("resistance_testing_base_rate_per_day"),
            resistance_initial_adoption: store
                .required_numeric("resistance_testing_initial_adoption_rate"),
            resistance_max_temporal_multiplier: store
                .required_numeric("resistance_testing_max_temporal_multiplier"),
            resistance_hospital_multiplier: store
                .required_numeric("resistance_testing_hospital_multiplier"),
            immunodeficient_multiplier: store
                .required_numeric("testing_immunosuppressed_multiplier"),
            sepsis_multiplier: store.required_numeric("testing_sepsis_multiplier"),
            bacteria_available_from_day,
            region_multiplier: REGION_ORDER.map(|region| store.region.testing_multiplier(region)),
            serious_marker_drug_by_bacteria,
        }
    }

    #[inline]
    pub(crate) fn daily_rates(&self, timestep: u64) -> DailyTestingRates {
        let day = timestep as i32;
        DailyTestingRates {
            bacterial_base: temporal_testing_base(
                day,
                self.bacterial_available_from_day,
                self.bacterial_base_rate,
                self.bacterial_initial_adoption,
                self.bacterial_max_temporal_multiplier,
                40.0,
            ),
            resistance_base: temporal_testing_base(
                day,
                self.resistance_available_from_day,
                self.resistance_base_rate,
                self.resistance_initial_adoption,
                self.resistance_max_temporal_multiplier,
                50.0,
            ),
            bacterial_available: day >= self.bacterial_available_from_day,
            resistance_available: day >= self.resistance_available_from_day,
        }
    }

    #[inline]
    pub(crate) fn identification_eligible(
        &self,
        bacteria_idx: usize,
        timestep: u64,
        infection_duration_days: u16,
        rates: DailyTestingRates,
    ) -> bool {
        debug_assert!(bacteria_idx < self.bacteria_count);
        if !rates.bacterial_available {
            return false;
        }
        let day = timestep as i64;
        let last_infected_day = day - i64::from(infection_duration_days);
        // A reconstructed start on day zero is valid. Only negative dates indicate a missing start.
        last_infected_day >= 0
            && day >= last_infected_day + i64::from(self.test_delay_days)
            && (self.bacteria_available_from_day[bacteria_idx] < 0
                || day >= i64::from(self.bacteria_available_from_day[bacteria_idx]))
    }

    #[inline]
    pub(crate) fn scheduled_result_day(&self, initiated_day: u32) -> u64 {
        u64::from(initiated_day) + self.resistance_result_delay_days.max(0) as u64
    }

    #[inline]
    pub(crate) fn result_due(&self, initiated_day: u32, timestep: u64) -> bool {
        timestep >= self.scheduled_result_day(initiated_day)
    }

    #[inline]
    pub(crate) fn bacterial_probability(
        &self,
        rates: DailyTestingRates,
        context: TestingContext,
    ) -> f64 {
        self.context_probability(
            rates.bacterial_base,
            self.bacterial_hospital_multiplier,
            context,
        )
    }

    #[inline]
    pub(crate) fn resistance_probability(
        &self,
        rates: DailyTestingRates,
        context: TestingContext,
    ) -> f64 {
        self.context_probability(
            rates.resistance_base,
            self.resistance_hospital_multiplier,
            context,
        )
    }

    #[inline]
    fn context_probability(
        &self,
        temporal_base: f64,
        hospital_multiplier: f64,
        context: TestingContext,
    ) -> f64 {
        let hospital_access = if context.hospitalized {
            hospital_multiplier
        } else {
            1.0
        };
        let region = context.region.min(self.region_multiplier.len() - 1);
        let immunodeficiency = if context.immunodeficient {
            self.immunodeficient_multiplier
        } else {
            1.0
        };
        let sepsis = if context.has_sepsis {
            self.sepsis_multiplier
        } else {
            1.0
        };
        (temporal_base
            * hospital_access
            * self.region_multiplier[region]
            * immunodeficiency
            * sepsis)
            .min(1.0)
    }

    pub(crate) fn result_error_mask(
        &self,
        seed: u64,
        timestep: u64,
        global_person: usize,
        bacteria_idx: usize,
    ) -> u64 {
        let base = seed
            ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
            ^ (global_person as u64).wrapping_mul(0xA076_1D64_78BD_642F)
            ^ (bacteria_idx as u64).wrapping_mul(0xE703_7ED1_A0B4_28DB)
            ^ 0x8EBC_6AF0_9C88_C6E3;
        let mut mask = 0u64;
        for drug_idx in 0..self.drug_count {
            let draw = splitmix64(base ^ (drug_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            if unit_f64(draw) < self.test_error_probability {
                mask |= 1u64 << drug_idx;
            }
        }
        mask
    }

    #[inline]
    pub(crate) fn result_value(&self, any_resistance: f64, error: bool) -> f64 {
        if !error {
            any_resistance
        } else if any_resistance < INFECTION_EPS {
            self.test_error_value
        } else {
            0.0
        }
    }

    pub(crate) fn result_has_positive(&self, profile: &[f64], error_mask: u64) -> bool {
        debug_assert_eq!(profile.len(), self.drug_count);
        profile.iter().enumerate().any(|(drug_idx, &value)| {
            self.result_value(value, error_mask & (1u64 << drug_idx) != 0) > 0.0
        })
    }

    pub(crate) fn result_has_serious_resistance(
        &self,
        bacteria_idx: usize,
        profile: &[f64],
        error_mask: u64,
    ) -> bool {
        let marker = self.serious_marker_drug_by_bacteria[bacteria_idx];
        marker != NO_MARKER_DRUG
            && self.result_value(profile[marker as usize], error_mask & (1u64 << marker) != 0)
                > INFECTION_EPS
    }

    /// Current-v1 acquisition-output marker identity. `None` is the exact
    /// B17 marker-ineligible predicate; callers apply the acquisition-time
    /// stored-value threshold independently of diagnostic-result errors.
    #[inline]
    pub(crate) fn serious_marker_drug_index(&self, bacteria_idx: usize) -> Option<usize> {
        let marker = self.serious_marker_drug_by_bacteria[bacteria_idx];
        (marker != NO_MARKER_DRUG).then_some(marker as usize)
    }
}

#[inline]
fn temporal_testing_base(
    timestep: i32,
    available_day: i32,
    base_rate: f64,
    initial_adoption: f64,
    max_temporal_multiplier: f64,
    adoption_years: f64,
) -> f64 {
    // Official v1 `ed0243b4` (rules/mod.rs `calculate_testing_probability`):
    // the year offset is cast after subtraction with no clamp, and the
    // sigmoid uses the f32 fast-math exponential in the exact cast order
    // `fast_math::exp(exponent as f32) as f64`.
    let years_since_availability = (timestep - available_day) as f64 / 365.0;
    let midpoint = adoption_years / 2.0;
    let steepness = 6.0 / adoption_years;
    let exponent = -steepness * (years_since_availability - midpoint);
    let sigmoid = 1.0 / (1.0 + fast_math::exp(exponent as f32) as f64);
    base_rate.clamp(0.0, 1.0)
        * (initial_adoption + (max_temporal_multiplier - initial_adoption) * sigmoid)
}

#[inline]
fn unit_f64(draw: u64) -> f64 {
    ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

fn serious_resistance_marker_drug(bacteria: &str) -> Option<&'static str> {
    match bacteria {
        "escherichia_coli"
        | "klebsiella_pneumoniae"
        | "enterobacter_cloacae"
        | "enterobacter_spp."
        | "citrobacter_spp."
        | "serratia_spp."
        | "morganella_spp."
        | "proteus_spp."
        | "p_stuartii"
        | "acinetobacter_baumannii"
        | "pseudomonas_aeruginosa"
        | "burkholderia_cepacia_complex"
        | "bacteroides_fragilis" => Some("meropenem"),
        "stenotrophomonas_maltophilia" => Some("trim_sulf"),
        "staphylococcus_aureus" | "staphylococcus_epidermidis" => Some("flucloxacillin"),
        "enterococcus_faecium" | "enterococcus_faecalis" | "clostridioides_difficile" => {
            Some("vancomycin")
        }
        "streptococcus_pneumoniae" | "streptococcus_agalactiae" | "treponema_pallidum" => {
            Some("penicillin_g")
        }
        "streptococcus_pyogenes" => Some("erythromycin"),
        "haemophilus_influenzae" => Some("amoxicillin_clavulanate"),
        "moraxella_catarrhalis"
        | "mycoplasma_pneumoniae"
        | "legionella_pneumophila"
        | "bordetella_pertussis"
        | "vibrio_cholerae"
        | "chlamydia_trachomatis"
        | "mycoplasma_genitalium" => Some("azithromycin"),
        "campylobacter_jejuni"
        | "salmonella_enterica_serovar_typhi"
        | "salmonella_enterica_serovar_paratyphi_a"
        | "shigella_spp."
        | "yersinia_enterocolitica" => Some("ciprofloxacin"),
        "invasive_non-typhoidal_salmonella_spp."
        | "neisseria_gonorrhoeae"
        | "neisseria_meningitidis" => Some("ceftriaxone"),
        "listeria_monocytogenes" => Some("ampicillin"),
        "helicobacter_pylori" => Some("clarithromycin"),
        // MDR-TB is excluded from this classification because rifampicin
        // resistance is part of the definition of MDR-TB (upstream 95c9a516);
        // the `None` / NO_MARKER_DRUG fallback is the intended path.
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reference_testing_program() -> TestingProgram {
        TestingProgram::from_store(crate::config::reference_inputs_for_test())
    }

    #[test]
    fn compiled_testing_controls_match_configured_inputs() {
        let program = TestingProgram::from_default_store();
        let store = parameter_store();
        for (value, key) in [
            (program.test_delay_days, "test_delay_days"),
            (
                program.resistance_result_delay_days,
                "resistance_test_result_delay_days",
            ),
            (
                program.bacterial_available_from_day,
                "bacterial_testing_available_from_day",
            ),
            (
                program.resistance_available_from_day,
                "resistance_testing_available_from_day",
            ),
        ] {
            assert_eq!(value, store.required_numeric(key) as i32, "{key}");
        }
        for (value, key) in [
            (
                program.bacterial_base_rate,
                "bacterial_testing_base_rate_per_day",
            ),
            (
                program.resistance_base_rate,
                "resistance_testing_base_rate_per_day",
            ),
            (
                program.bacterial_initial_adoption,
                "bacterial_testing_initial_adoption_rate",
            ),
            (
                program.resistance_initial_adoption,
                "resistance_testing_initial_adoption_rate",
            ),
            (
                program.bacterial_max_temporal_multiplier,
                "bacterial_testing_max_temporal_multiplier",
            ),
            (
                program.resistance_max_temporal_multiplier,
                "resistance_testing_max_temporal_multiplier",
            ),
            (
                program.bacterial_hospital_multiplier,
                "bacterial_testing_hospital_multiplier",
            ),
            (
                program.resistance_hospital_multiplier,
                "resistance_testing_hospital_multiplier",
            ),
            (
                program.immunodeficient_multiplier,
                "testing_immunosuppressed_multiplier",
            ),
            (program.sepsis_multiplier, "testing_sepsis_multiplier"),
        ] {
            assert_eq!(
                value.to_bits(),
                store.required_numeric(key).to_bits(),
                "{key}"
            );
        }
        for (index, region) in REGION_ORDER.into_iter().enumerate() {
            assert_eq!(
                program.region_multiplier[index].to_bits(),
                store.region.testing_multiplier(region).to_bits()
            );
        }
    }

    fn ed0243_sigmoid(day: i32, available: i32, adoption_years: f64) -> f64 {
        let years_since_availability = (day - available) as f64 / 365.0;
        let midpoint = adoption_years / 2.0;
        let steepness = 6.0 / adoption_years;
        let exponent = -steepness * (years_since_availability - midpoint);
        1.0 / (1.0 + fast_math::exp(exponent as f32) as f64)
    }

    #[test]
    fn testing_probability_matches_ed0243_fast_math() {
        // Bit-exact across the whole year domain of both adoption curves:
        // the temporal base is exactly the v1 fast-math composition.
        for &day in &[
            -20_000i32, -1, 0, 5_477, 5_478, 7_300, 9_130, 9_131, 14_600, 25_550, 35_040, 54_750,
            73_000, 146_000,
        ] {
            for &(available, adoption_years) in &[(5_478i32, 40.0f64), (9_131i32, 50.0f64)] {
                for &(base_rate, initial, max_mult) in
                    &[(0.15f64, 0.1f64, 1.0f64), (0.95, 0.05, 1.0)]
                {
                    let sigmoid = ed0243_sigmoid(day, available, adoption_years);
                    let want =
                        base_rate.clamp(0.0, 1.0) * (initial + (max_mult - initial) * sigmoid);
                    let actual = temporal_testing_base(
                        day,
                        available,
                        base_rate,
                        initial,
                        max_mult,
                        adoption_years,
                    );
                    assert_eq!(
                        actual.to_bits(),
                        want.to_bits(),
                        "temporal base diverges at day {day} (available {available}, adoption {adoption_years}, base {base_rate})"
                    );
                }
            }
        }
        // End-to-end through the program: daily rates then context
        // multipliers reproduce the same v1 composition exactly.
        let program = reference_testing_program();
        let day = 25_550u64;
        let rates = program.daily_rates(day);
        let context = TestingContext {
            region: 0,
            hospitalized: false,
            immunodeficient: false,
            has_sepsis: false,
        };
        let region_multiplier = program.region_multiplier[context.region];
        let bacterial_sigmoid = ed0243_sigmoid(day as i32, 5_478, 40.0);
        let want = (0.15f64.clamp(0.0, 1.0)
            * (0.1 + (1.0 - 0.1) * bacterial_sigmoid)
            * 1.0
            * region_multiplier
            * 1.0
            * 1.0)
            .min(1.0);
        assert_eq!(
            program.bacterial_probability(rates, context).to_bits(),
            want.to_bits(),
            "program bacterial probability diverges from the v1 composition"
        );
        let resistance_sigmoid = ed0243_sigmoid(day as i32, 9_131, 50.0);
        let want = (0.95f64.clamp(0.0, 1.0)
            * (0.05 + (1.0 - 0.05) * resistance_sigmoid)
            * 1.0
            * region_multiplier
            * 1.0
            * 1.0)
            .min(1.0);
        assert_eq!(
            program.resistance_probability(rates, context).to_bits(),
            want.to_bits(),
            "program resistance probability diverges from the v1 composition"
        );
    }

    #[test]
    fn testing_probability_f64_exp_differs_from_fast_math() {
        // Non-vacuous witness: a hypothetical f64 `.exp()` implementation
        // would produce different bits somewhere in this domain.
        let mut witnessed = 0usize;
        for &day in &[-1_000i32, 0, 5_478, 9_131, 14_600, 25_550, 35_040, 54_750] {
            for &(available, adoption_years) in &[(5_478i32, 40.0f64), (9_131i32, 50.0f64)] {
                let years_since_availability = (day - available) as f64 / 365.0;
                let midpoint = adoption_years / 2.0;
                let steepness = 6.0 / adoption_years;
                let exponent = -steepness * (years_since_availability - midpoint);
                let fast_bits = (1.0 / (1.0 + fast_math::exp(exponent as f32) as f64)).to_bits();
                let f64_bits = (1.0 / (1.0 + exponent.exp())).to_bits();
                if fast_bits != f64_bits {
                    witnessed += 1;
                }
            }
        }
        assert!(
            witnessed > 0,
            "the f64-exp variant must diverge from the v1 fast-math surface somewhere"
        );
    }

    #[test]
    fn testing_probability_matches_ed0243_frozen_cells() {
        // Bit-frozen cells of the official v1 `ed0243b4` fast-math surface:
        // (day, available_day, base_rate, initial_adoption,
        // max_temporal_multiplier, adoption_years, expected f64 bits). These
        // pin the exact `fast_math::exp(exponent as f32) as f64` composition,
        // including the unclamped cast-after-subtraction year offset.
        let cells: &[(i32, i32, f64, f64, f64, f64, u64)] = &[
            (0, 5_478, 0.15, 0.1, 1.0, 40.0, 4580183321270429930),
            (0, 5_478, 0.95, 0.05, 1.0, 40.0, 4587683649537199850),
            (5_478, 5_478, 0.15, 0.1, 1.0, 40.0, 4581828265211788517),
            (5_478, 5_478, 0.95, 0.05, 1.0, 40.0, 4591175023630675277),
            (12_778, 5_478, 0.15, 0.1, 1.0, 40.0, 4590604981363167681),
            (12_778, 5_478, 0.95, 0.05, 1.0, 40.0, 4602649297092410080),
            (25_550, 5_478, 0.15, 0.1, 1.0, 40.0, 4594546926312293114),
            (25_550, 5_478, 0.95, 0.05, 1.0, 40.0, 4606689585296899004),
            (35_040, 5_478, 0.15, 0.1, 1.0, 40.0, 4594571821871108888),
            (35_040, 5_478, 0.95, 0.05, 1.0, 40.0, 4606731193152142033),
            (0, 9_131, 0.15, 0.1, 1.0, 50.0, 4579992270422980024),
            (0, 9_131, 0.95, 0.05, 1.0, 50.0, 4587326742404640449),
            (9_131, 9_131, 0.15, 0.1, 1.0, 50.0, 4581828265211788517),
            (9_131, 9_131, 0.95, 0.05, 1.0, 50.0, 4591175023630675277),
            (18_262, 9_131, 0.15, 0.1, 1.0, 50.0, 4590617988640286471),
            (18_262, 9_131, 0.95, 0.05, 1.0, 50.0, 4602671036106483615),
            (25_550, 9_131, 0.15, 0.1, 1.0, 50.0, 4594166757019922916),
            (25_550, 9_131, 0.95, 0.05, 1.0, 50.0, 4606054209766595107),
            (35_040, 9_131, 0.15, 0.1, 1.0, 50.0, 4594552886390015221),
            (35_040, 9_131, 0.95, 0.05, 1.0, 50.0, 4606699546352721598),
        ];
        for &(day, available, base, initial, max_mult, adoption, want_bits) in cells {
            let actual = temporal_testing_base(day, available, base, initial, max_mult, adoption);
            assert_eq!(
                actual.to_bits(),
                want_bits,
                "frozen cell diverges at day {day} (available {available}, base {base}, adoption {adoption})"
            );
        }
    }

    #[test]
    fn result_errors_preserve_current_test_semantics() {
        let program = TestingProgram::from_default_store();
        assert_eq!(program.result_value(0.0, false), 0.0);
        assert_eq!(program.result_value(0.8, false), 0.8);
        assert_eq!(program.result_value(0.0, true), program.test_error_value);
        assert_eq!(program.result_value(0.8, true), 0.0);
        assert_eq!(
            program.result_error_mask(7, 25_550, 123, 4),
            program.result_error_mask(7, 25_550, 123, 4)
        );
    }

    #[test]
    fn identification_eligibility_accepts_day_zero_and_rejects_missing_starts() {
        let mut program = TestingProgram::from_default_store();
        program.test_delay_days = 7;
        program.bacteria_available_from_day = vec![-1; program.bacteria_count];
        let rates = DailyTestingRates {
            bacterial_base: 0.1,
            resistance_base: 0.1,
            bacterial_available: true,
            resistance_available: true,
        };
        // Reconstructed start -1 (missing) is rejected even with the delay met.
        assert!(!program.identification_eligible(0, 100, 101, rates));
        // Reconstructed start 0 is a valid infection day: eligible exactly at
        // the configured delay...
        assert!(program.identification_eligible(0, 7, 7, rates));
        // ... but not one day earlier.
        assert!(!program.identification_eligible(0, 6, 6, rates));
        // A start on day 1 shifts eligibility by the same amount.
        assert!(program.identification_eligible(0, 8, 7, rates));
        assert!(!program.identification_eligible(0, 7, 6, rates));
        // Availability gates still dominate.
        let unavailable = DailyTestingRates {
            bacterial_available: false,
            ..rates
        };
        assert!(!program.identification_eligible(0, 7, 7, unavailable));
        program.bacteria_available_from_day[0] = 10_000;
        assert!(!program.identification_eligible(0, 7, 7, rates));
    }

    // ------------------------------------------------------------------
    // S50 same-prestate oracle, layers T1/T2/T3/T6 (T4 lives in
    // clinical.rs, T5 in genotype_epoch.rs).
    //
    // CLAIM BOUNDARY: these cells pin v3 testing/identification behavior
    // (eligibility predicate, temporal adoption base, context composition,
    // and the Bernoulli event law on the production draw derivation)
    // against expectations composed independently from the reference
    // literals and the pinned governed-v1 fast-math surfaces. They prove
    // no equivalence, model-output, or empirical-binary claim, and they
    // cannot pin v1 RNG keying or consumption order: D17 daily-order
    // parity remains pending. A failing assertion message names its cell;
    // the first failing cell is the discriminator log entry.
    // ------------------------------------------------------------------

    #[test]
    fn oracle_t1_identification_eligibility_reference_cells() {
        let program = reference_testing_program();
        let ng = BACTERIA_LIST
            .iter()
            .position(|&b| b == "neisseria_gonorrhoeae")
            .expect("gonorrhoeae is on the canonical roster");
        // Store-value self-assertions: the literals these cells read.
        assert_eq!(program.test_delay_days, 3, "T1.store test_delay_days");
        assert_eq!(
            program.bacterial_available_from_day, 5_478,
            "T1.store bacterial availability day"
        );
        assert_eq!(
            program.bacteria_available_from_day[ng], -1,
            "T1.store gonorrhoeae has no per-bacterium availability override"
        );

        // Global availability boundary flags.
        assert!(
            !program.daily_rates(5_477).bacterial_available,
            "T1.avail 5477"
        );
        assert!(
            program.daily_rates(5_478).bacterial_available,
            "T1.avail 5478"
        );

        // Delay is strict: one day short of the configured delay is
        // ineligible, the exact delay is eligible.
        let rates = program.daily_rates(5_478);
        assert!(
            !program.identification_eligible(ng, 5_478, 2, rates),
            "T1.delay minus one"
        );
        assert!(
            program.identification_eligible(ng, 5_478, 3, rates),
            "T1.delay exact"
        );
        assert!(
            program.identification_eligible(ng, 5_478, 4, rates),
            "T1.delay plus one"
        );
        // The availability gate dominates the delay gate.
        let off = program.daily_rates(5_477);
        assert!(
            !program.identification_eligible(ng, 5_477, 100, off),
            "T1.avail dominates"
        );
        // A reconstructed missing start (duration beyond the day) is rejected.
        assert!(
            !program.identification_eligible(ng, 25_550, 25_551, program.daily_rates(25_550)),
            "T1.missing start"
        );
        assert!(
            program.identification_eligible(ng, 25_550, 3, program.daily_rates(25_550)),
            "T1.mature day"
        );
    }

    #[test]
    fn oracle_t2_daily_rates_temporal_base_named_days() {
        let program = reference_testing_program();
        // Store-value self-assertions (the literals the expectations consume).
        assert_eq!(
            program.bacterial_base_rate.to_bits(),
            0.15f64.to_bits(),
            "T2.store bacterial base rate"
        );
        assert_eq!(
            program.bacterial_initial_adoption.to_bits(),
            0.1f64.to_bits(),
            "T2.store bacterial initial adoption"
        );
        assert_eq!(
            program.bacterial_max_temporal_multiplier.to_bits(),
            1.0f64.to_bits(),
            "T2.store bacterial max temporal multiplier"
        );
        assert_eq!(
            program.resistance_base_rate.to_bits(),
            0.95f64.to_bits(),
            "T2.store resistance base rate"
        );
        assert_eq!(
            program.resistance_initial_adoption.to_bits(),
            0.05f64.to_bits(),
            "T2.store resistance initial adoption"
        );
        assert_eq!(
            program.resistance_max_temporal_multiplier.to_bits(),
            1.0f64.to_bits(),
            "T2.store resistance max temporal multiplier"
        );
        assert_eq!(
            program.resistance_available_from_day, 9_131,
            "T2.store resistance availability day"
        );
        assert_eq!(
            program.resistance_result_delay_days, 2,
            "T2.store resistance result delay days"
        );

        // Named-day cells through the production entry `daily_rates`, with
        // expectations composed independently from the literals above plus
        // the pinned governed-v1 fast-math sigmoid. Extends, never replaces,
        // the frozen direct `temporal_testing_base` cells above.
        for &day in &[0u64, 5_478, 12_778, 25_550, 35_040] {
            let rates = program.daily_rates(day);
            let bacterial_sigmoid = ed0243_sigmoid(day as i32, 5_478, 40.0);
            let want_bacterial = 0.15f64.clamp(0.0, 1.0) * (0.1 + (1.0 - 0.1) * bacterial_sigmoid);
            assert_eq!(
                rates.bacterial_base.to_bits(),
                want_bacterial.to_bits(),
                "T2.bacterial base day {day}"
            );
            let resistance_sigmoid = ed0243_sigmoid(day as i32, 9_131, 50.0);
            let want_resistance =
                0.95f64.clamp(0.0, 1.0) * (0.05 + (1.0 - 0.05) * resistance_sigmoid);
            assert_eq!(
                rates.resistance_base.to_bits(),
                want_resistance.to_bits(),
                "T2.resistance base day {day}"
            );
        }
        assert!(
            !program.daily_rates(9_130).resistance_available,
            "T2.resistance avail 9130"
        );
        assert!(
            program.daily_rates(9_131).resistance_available,
            "T2.resistance avail 9131"
        );
    }

    #[test]
    fn oracle_t3_bacterial_probability_context_corner_composition() {
        let program = reference_testing_program();
        // Store-value self-assertions (the literals the expectations consume).
        assert_eq!(
            program.bacterial_hospital_multiplier.to_bits(),
            8.0f64.to_bits(),
            "T3.store hospital multiplier"
        );
        assert_eq!(
            program.immunodeficient_multiplier.to_bits(),
            2.5f64.to_bits(),
            "T3.store immunodeficient multiplier"
        );
        assert_eq!(
            program.sepsis_multiplier.to_bits(),
            4.0f64.to_bits(),
            "T3.store sepsis multiplier"
        );
        // REGION_ORDER: NorthAmerica, SouthAmerica, Africa, Asia, Europe,
        // Oceania (Home is outside this oracle's six-region scope).
        let region_literals = [1.1f64, 0.6, 0.3, 0.7, 1.2, 0.8];
        for (region, &literal) in region_literals.iter().enumerate() {
            assert_eq!(
                program.region_multiplier[region].to_bits(),
                literal.to_bits(),
                "T3.store region multiplier {region}"
            );
        }

        let day = 25_550u64;
        let rates = program.daily_rates(day);
        let bacterial_sigmoid = ed0243_sigmoid(day as i32, 5_478, 40.0);
        let temporal_base = 0.15f64.clamp(0.0, 1.0) * (0.1 + (1.0 - 0.1) * bacterial_sigmoid);
        for region in 0..6usize {
            for hospitalized in [false, true] {
                for immunodeficient in [false, true] {
                    for has_sepsis in [false, true] {
                        let context = TestingContext {
                            region,
                            hospitalized,
                            immunodeficient,
                            has_sepsis,
                        };
                        let hospital_access = if hospitalized { 8.0f64 } else { 1.0 };
                        let immunodeficiency = if immunodeficient { 2.5f64 } else { 1.0 };
                        let sepsis = if has_sepsis { 4.0f64 } else { 1.0 };
                        // Production association order: base * hospital *
                        // region * immunodeficient * sepsis, terminal min.
                        let expected = (temporal_base
                            * hospital_access
                            * region_literals[region]
                            * immunodeficiency
                            * sepsis)
                            .min(1.0);
                        assert_eq!(
                            program.bacterial_probability(rates, context).to_bits(),
                            expected.to_bits(),
                            "T3.composition region {region} h {hospitalized} i {immunodeficient} s {has_sepsis}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn oracle_t6_identification_bernoulli_event_law() {
        let program = reference_testing_program();
        let ng = BACTERIA_LIST
            .iter()
            .position(|&b| b == "neisseria_gonorrhoeae")
            .expect("gonorrhoeae is on the canonical roster");
        let seed = 0x0000_C0FF_EE00_0001u64;
        let timestep = 25_550u64;
        // Exact production draw derivation from the identification route in
        // `genotype_epoch.rs`: seed ^ t*k1 ^ person*k2 ^ bacteria*k3 ^ k4,
        // then unit_f64 of the splitmix64 output. This pins the v3 event
        // law and threshold orientation; it does not pin v1 keying.
        let draw_for = |person: usize| {
            splitmix64(
                seed ^ timestep.wrapping_mul(0x243F_6A88_85A3_08D3)
                    ^ (person as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ (ng as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ 0x1319_8A2E_0370_7344,
            )
        };
        // Degenerate laws over the pinned ladder: p = 0 never fires and
        // p = 1 always fires (the unit grid excludes 1).
        for person in 0..64usize {
            let u = unit_f64(draw_for(person));
            assert!(u < 1.0, "T6.grid below one person {person}");
            assert!(!(u < 0.0), "T6.zero probability person {person}");
        }
        // Strict-threshold boundary on one pinned draw: fires iff p > u.
        let u = unit_f64(draw_for(7));
        assert!(u > 0.0, "T6.boundary draw is interior");
        assert!(!(u < u), "T6.boundary equal does not fire");
        assert!(
            u < f64::from_bits(u.to_bits() + 1),
            "T6.boundary next-up fires"
        );
        // Deterministic moment cell on the same ladder (6-sigma bound, the
        // syndrome.rs counter-sampling moment precedent).
        let rates = program.daily_rates(timestep);
        let context = TestingContext {
            region: 0,
            hospitalized: false,
            immunodeficient: false,
            has_sepsis: false,
        };
        let p = program.bacterial_probability(rates, context);
        assert!(p > 0.0 && p < 1.0, "T6.moment probability is interior");
        let trials = 4096usize;
        let fires = (0..trials)
            .filter(|&person| unit_f64(draw_for(person)) < p)
            .count();
        let mean = fires as f64 / trials as f64;
        let sigma = (p * (1.0 - p) / trials as f64).sqrt();
        assert!(
            (mean - p).abs() <= 6.0 * sigma + 1.0 / trials as f64,
            "T6.moment mean {mean} versus p {p}"
        );
    }

    #[test]
    fn mdr_tb_rifampicin_resistance_is_not_a_serious_resistance_marker() {
        // Mirrors the upstream test added by 95c9a516: MDR-TB is excluded
        // from this classification because rifampicin resistance is part of
        // the definition of MDR-TB. A record with rifampicin stored
        // resistance and a reported positive result is not marker-eligible,
        // not serious-positive, and cannot set the completed-AST serious
        // flag; the raw stored and reported values themselves are intact.
        let program = TestingProgram::from_default_store();
        let mdr_tb = BACTERIA_LIST
            .iter()
            .position(|&b| b == "mdr_mycobacterium_tuberculosis")
            .expect("MDR-TB is on the canonical roster");
        let rifampicin = DRUG_SHORT_NAMES
            .iter()
            .position(|&d| d == "rifampicin")
            .expect("rifampicin is on the canonical drug roster");
        assert_eq!(program.serious_marker_drug_index(mdr_tb), None);
        let mut profile = vec![0.0; program.drug_count];
        profile[rifampicin] = 1.0;
        assert!(program.result_has_positive(&profile, 0));
        assert!(!program.result_has_serious_resistance(mdr_tb, &profile, 0));
        assert!(!program.result_has_serious_resistance(mdr_tb, &profile, 1u64 << rifampicin));
        assert_eq!(program.result_value(profile[rifampicin], false), 1.0);
    }

    #[test]
    fn eligible_organism_serious_marker_controls_remain() {
        let program = TestingProgram::from_default_store();
        let e_coli = BACTERIA_LIST
            .iter()
            .position(|&b| b == "escherichia_coli")
            .expect("E. coli is on the canonical roster");
        let meropenem = DRUG_SHORT_NAMES
            .iter()
            .position(|&d| d == "meropenem")
            .expect("meropenem is on the canonical drug roster");
        assert_eq!(program.serious_marker_drug_index(e_coli), Some(meropenem));
        let mut profile = vec![0.0; program.drug_count];
        assert!(!program.result_has_serious_resistance(e_coli, &profile, 0));
        profile[meropenem] = 1.0;
        assert!(program.result_has_serious_resistance(e_coli, &profile, 0));
    }
}
