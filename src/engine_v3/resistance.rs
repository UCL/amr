#[cfg(test)]
use crate::config::parameter_store;
use crate::config::{
    ParameterStore, RUN_PATHWAY_HGT_MULTIPLIER_KEY, RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY,
    RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY,
};
use crate::engine_v3::hgt_sampler::{HgtGeometricSampler, NO_HGT_GEOMETRIC_TABLE};
use crate::engine_v3::rng::splitmix64;
use crate::engine_v3::science::V3ScientificProgram;
use crate::simulation::population::{
    carriage_compartment_mask, mechanism_is_hgt_transferable, CarriageCompartment,
    ResistanceMechanism, BACTERIA_LIST, DRUG_SHORT_NAMES,
};
const EMERGENCE_LEVEL_FLOOR: f64 = 0.0001;
const EMERGENCE_DRUG_PEAK: f64 = 0.5;
const EMERGENCE_DRUG_SIGMA: f64 = 0.2;
const EMERGENCE_DRUG_BASELINE: f64 = 0.01;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ResistanceExposure {
    pub drug: u8,
    pub level: f64,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct ResistanceTransition {
    pub any_mask: u64,
    pub majority_mask: u64,
    pub evaluations: u64,
    pub changes: u64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct HgtEnvelopePath {
    pub donor_bacteria: u8,
    pub mechanism: u8,
    pub recipient_bacteria: u8,
    pub probability: f64,
    pub inverse_log_failure: f64,
    pub baseline_probability: f64,
    pub baseline_inverse_log_failure: f64,
    pub hospital_correction_probability: f64,
    pub hospital_correction_inverse_log_failure: f64,
    pub antibiotic_correction_probability: f64,
    pub hospital_antibiotic_correction_probability: f64,
    pub antibiotic_correction_max_probability: f64,
    pub antibiotic_correction_max_inverse_log_failure: f64,
    pub hospital_envelope_probability: f64,
    pub antibiotic_envelope_probability: f64,
    pub hospital_antibiotic_envelope_probability: f64,
    pub baseline_geometric_table: u16,
    pub hospital_correction_geometric_table: u16,
    pub antibiotic_correction_max_geometric_table: u16,
}

/// Consecutive paths read the same frozen index plane. Store their boundaries
/// once, without reordering paths or reseeding any stream.
#[derive(Debug, Clone, Copy)]
pub(crate) struct HgtDonorGroup {
    pub donor: u8,
    pub mechanism: u8,
    pub end: usize,
}

/// The first draw needs only these eight bytes per path. Load the full
/// envelope after at least one stream selects a donor ordinal.
#[derive(Debug, Clone, Copy)]
pub(crate) struct HgtDispatchPath {
    pub recipient: u8,
    certain: u8,
    tables: [u16; 3],
}

impl HgtDispatchPath {
    fn new(path: &HgtEnvelopePath) -> Self {
        Self {
            recipient: path.recipient_bacteria,
            certain: u8::from(path.baseline_probability >= 1.0)
                | (u8::from(path.hospital_correction_probability >= 1.0) << 1)
                | (u8::from(path.antibiotic_correction_max_probability >= 1.0) << 2),
            tables: [
                path.baseline_geometric_table,
                path.hospital_correction_geometric_table,
                path.antibiotic_correction_max_geometric_table,
            ],
        }
    }

    #[inline(always)]
    pub(crate) fn first_positions(
        self,
        program: &ResistanceDynamicsProgram,
        streams: [u64; 3],
        count: usize,
    ) -> [usize; 3] {
        std::array::from_fn(|i| {
            let table = self.tables[i];
            if table != NO_HGT_GEOMETRIC_TABLE {
                program
                    .hgt_geometric_sampler
                    .table_gap(table, streams[i], count)
            } else if self.certain & (1 << i) != 0 {
                0
            } else {
                count
            }
        })
    }
}

/// Immutable resistance pathway program shared by all owner workers.
///
/// Drug/mechanism relationships are compiled into masks once. Runtime work is
/// proportional to live resistance candidates and active drugs, rather than
/// the full bacteria x drug x mechanism parameter surface.
#[derive(Debug, Clone)]
pub(crate) struct ResistanceDynamicsProgram {
    bacteria_count: usize,
    drug_count: usize,
    mechanism_count: usize,
    known_mechanism_mask: u64,
    applicable_mechanisms_by_pair: Vec<u64>,
    applicable_drugs_by_bacteria_mechanism: Vec<u64>,
    relevant_drugs_by_bacteria: Vec<u64>,
    host_eligible_mask_by_bacteria: Vec<u64>,
    de_novo_mask_by_bacteria: Vec<u64>,
    hgt_recipient_mask_by_bacteria: Vec<u64>,
    emergence_rate_by_bacteria_mechanism: Vec<f64>,
    microbiome_emergence_probability_by_mechanism: Vec<f64>,
    reversion_rate_by_mechanism: Vec<f64>,
    community_reversion_multiplier_by_bacteria: Vec<f64>,
    carriage_compartment_mask: Vec<u32>,
    hgt_probability_by_pair: Vec<f64>,
    hgt_envelope_paths: Vec<HgtEnvelopePath>,
    hgt_donor_groups: Vec<HgtDonorGroup>,
    hgt_dispatch_paths: Vec<HgtDispatchPath>,
    hgt_geometric_sampler: HgtGeometricSampler,
    infection_de_novo_multiplier: f64,
    reversion_multiplier: f64,
    hgt_multiplier: f64,
    counterfactual_resistance_multiplier: f64,
    majority_evolution_probability: f64,
    bacteria_level_multiplier: f64,
    multi_drug_penalty_threshold: usize,
    single_drug_inhibition: f64,
    partial_cross_inhibition: f64,
    compartment_transfer_probability: f64,
    minimal_potency_threshold: f64,
    hgt_hospital_multiplier: f64,
    hgt_antibiotic_pressure_multiplier: f64,
    hgt_coinfection_multiplier: f64,
    hgt_microbiome_only_penalty: f64,
    hgt_gut_multiplier: f64,
    hgt_minority_donor_multiplier: f64,
    // BL-03R (CAP-RES-01, intended-rule provenance r3): thresholds of the
    // revised zero-site/low-exposure selection rule. These are rule-structure
    // parameters with author-specified defaults, compiled from the typed
    // parameter store this program is built from (upstream tip `775ab76`,
    // src/config.rs:462-480, where the same three keys are loaded as
    // GlobalScalars): they define the semantics of the rule and are NOT
    // calibration parameters to retune. The typed reader floors the
    // half-saturation at `f64::EPSILON` and both activity thresholds at zero
    // (`GlobalScalars::from_map`).
    /// Half-saturation `H` of the continuous low-exposure gate `x/(x+H)`
    /// (`resistance_emergence_low_exposure_half_saturation`).
    emergence_low_exposure_half_saturation: f64,
    /// Inclusive minimum site-effective activity `potency * x * (1 - normalized
    /// any_r)` for a drug to count as a protective combination component
    /// (`resistance_combination_minimum_site_effective_activity`, typed value;
    /// the MDR-TB bonus rule keeps the raw value of the same key).
    protective_combination_minimum_site_effective_activity: f64,
    /// Inclusive minimum infection-site pressure `potency * x` for the selection
    /// gates (minority-to-majority promotion, reversion blocking, and the
    /// mechanismless-resistance cleanup gate of the rule)
    /// (`resistance_local_selection_minimum_site_activity`).
    local_selection_minimum_site_activity: f64,
    /// EQ-01 P3 G2: the original model's MDR-TB multidrug bonus rule
    /// (`MdrTbMultidrugBonusRule`). `None` only if the canonical roster had
    /// no MDR-TB bacterium.
    mdr_tb_multidrug_bonus: Option<MdrTbMultidrugBonusRule>,
    /// EQ-01 P3 G1: probability that a drug-assisted infection resolution
    /// also clears the same person's carriage of that bacterium
    /// (`microbiome_clearance_probability_on_drug_treatment`; upstream
    /// `775ab76` `src/rules/mod.rs:1899-1902`, `:6582-6593`).
    drug_assisted_carriage_clearance_probability: f64,
}

impl ResistanceDynamicsProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.usize("dimension.bacteria", self.bacteria_count);
        identity.usize("dimension.drug", self.drug_count);
        identity.usize("dimension.mechanism", self.mechanism_count);
        identity.u64("mechanism.known_mask", self.known_mechanism_mask);
        identity.u64_slice(
            "mechanism.applicable_mask[bacteria,drug]",
            &self.applicable_mechanisms_by_pair,
        );
        identity.u64_slice(
            "drug.applicable_mask[bacteria,mechanism]",
            &self.applicable_drugs_by_bacteria_mechanism,
        );
        identity.u64_slice(
            "drug.relevant_mask[bacteria]",
            &self.relevant_drugs_by_bacteria,
        );
        identity.u64_slice(
            "mechanism.host_eligible_mask[bacteria]",
            &self.host_eligible_mask_by_bacteria,
        );
        identity.u64_slice(
            "mechanism.de_novo_mask[bacteria]",
            &self.de_novo_mask_by_bacteria,
        );
        identity.u64_slice(
            "mechanism.hgt_recipient_mask[bacteria]",
            &self.hgt_recipient_mask_by_bacteria,
        );
        identity.f64_slice(
            "emergence.rate[bacteria,mechanism]",
            &self.emergence_rate_by_bacteria_mechanism,
        );
        identity.f64_slice(
            "emergence.microbiome_probability[bacteria,mechanism]",
            &self.microbiome_emergence_probability_by_mechanism,
        );
        identity.f64_slice(
            "reversion.rate[mechanism]",
            &self.reversion_rate_by_mechanism,
        );
        identity.f64_slice(
            "reversion.community_multiplier[bacteria]",
            &self.community_reversion_multiplier_by_bacteria,
        );
        identity.u32_slice(
            "carriage.compartment_mask[bacteria]",
            &self.carriage_compartment_mask,
        );
        identity.f64_slice(
            "hgt.base_probability[donor_bacteria,recipient_bacteria]",
            &self.hgt_probability_by_pair,
        );
        identity.f64(
            "emergence.infection_de_novo_multiplier",
            self.infection_de_novo_multiplier,
        );
        identity.f64("reversion.multiplier", self.reversion_multiplier);
        identity.f64("hgt.multiplier", self.hgt_multiplier);
        identity.f64(
            "counterfactual.resistance_multiplier",
            self.counterfactual_resistance_multiplier,
        );
        identity.f64(
            "emergence.majority_probability",
            self.majority_evolution_probability,
        );
        identity.f64(
            "emergence.bacteria_level_multiplier",
            self.bacteria_level_multiplier,
        );
        identity.usize(
            "emergence.multi_drug_penalty_threshold",
            self.multi_drug_penalty_threshold,
        );
        identity.f64(
            "emergence.single_drug_inhibition",
            self.single_drug_inhibition,
        );
        identity.f64(
            "emergence.partial_cross_inhibition",
            self.partial_cross_inhibition,
        );
        identity.f64(
            "transfer.compartment_probability",
            self.compartment_transfer_probability,
        );
        identity.f64(
            "drug.minimum_potency_threshold",
            self.minimal_potency_threshold,
        );
        identity.f64("hgt.hospital_multiplier", self.hgt_hospital_multiplier);
        identity.f64(
            "hgt.antibiotic_pressure_multiplier",
            self.hgt_antibiotic_pressure_multiplier,
        );
        identity.f64(
            "hgt.coinfection_multiplier",
            self.hgt_coinfection_multiplier,
        );
        identity.f64(
            "hgt.microbiome_only_penalty",
            self.hgt_microbiome_only_penalty,
        );
        identity.f64("hgt.gut_multiplier", self.hgt_gut_multiplier);
        identity.f64(
            "hgt.minority_donor_multiplier",
            self.hgt_minority_donor_multiplier,
        );
        // Compile the BL-03R thresholds from this program's store to include
        // them in its scientific identity.
        identity.f64(
            "emergence.low_exposure_half_saturation",
            self.emergence_low_exposure_half_saturation,
        );
        identity.f64(
            "emergence.protective_combination_minimum_site_effective_activity",
            self.protective_combination_minimum_site_effective_activity,
        );
        identity.f64(
            "selection.local_minimum_site_activity",
            self.local_selection_minimum_site_activity,
        );
        // EQ-01 P3 G2/G1: the original model's drug-effect rules are part of
        // the compiled scientific identity.
        identity.optional_usize(
            "mdr_tb_bonus.bacteria",
            self.mdr_tb_multidrug_bonus.map(|rule| rule.bacteria),
        );
        if let Some(rule) = self.mdr_tb_multidrug_bonus {
            identity.usize(
                "mdr_tb_bonus.minimum_qualifying_drugs",
                rule.minimum_qualifying_drugs,
            );
            identity.f64("mdr_tb_bonus.synergy_multiplier", rule.synergy_multiplier);
            identity.f64(
                "mdr_tb_bonus.background_effectiveness",
                rule.background_effectiveness,
            );
            identity.f64(
                "mdr_tb_bonus.component_activity_threshold",
                rule.component_activity_threshold,
            );
        }
        identity.f64(
            "carriage.drug_assisted_clearance_probability",
            self.drug_assisted_carriage_clearance_probability,
        );
        identity.finish("resistance_dynamics")
    }

    #[cfg(test)]
    pub(crate) fn from_default_store(science: &V3ScientificProgram) -> Self {
        Self::from_store(parameter_store(), science, 1.0)
    }

    pub(crate) fn from_store(
        store: &ParameterStore,
        science: &V3ScientificProgram,
        counterfactual_resistance_multiplier: f64,
    ) -> Self {
        let bacteria_count = science.bacteria_count();
        let drug_count = science.drug_count();
        let mechanism_count = science.mechanism_count();
        assert_eq!(bacteria_count, BACTERIA_LIST.len());
        assert_eq!(drug_count, DRUG_SHORT_NAMES.len());
        assert!(mechanism_count <= u64::BITS as usize);

        let known_mechanism_mask = ResistanceMechanism::all()
            .iter()
            .enumerate()
            .fold(0u64, |mask, (idx, _)| mask | (1u64 << idx));
        let hgt_transferable_mask = ResistanceMechanism::all()
            .iter()
            .enumerate()
            .filter(|(_, mechanism)| mechanism_is_hgt_transferable(**mechanism))
            .fold(0u64, |mask, (idx, _)| mask | (1u64 << idx));

        let mut applicable_mechanisms_by_pair = vec![0u64; bacteria_count * drug_count];
        let mut applicable_drugs_by_bacteria_mechanism =
            vec![0u64; bacteria_count * mechanism_count];
        for bacteria in 0..bacteria_count {
            for drug in 0..drug_count {
                let mut mechanism_mask = 0u64;
                for mechanism in 0..mechanism_count {
                    if science.mechanism_applies(mechanism, bacteria, drug) {
                        mechanism_mask |= 1u64 << mechanism;
                        applicable_drugs_by_bacteria_mechanism
                            [bacteria * mechanism_count + mechanism] |= 1u64 << drug;
                    }
                }
                applicable_mechanisms_by_pair[bacteria * drug_count + drug] = mechanism_mask;
            }
        }

        let minimal_potency_threshold = store.globals.minimal_potency_threshold_for_drug_selection;
        let relevant_drugs_by_bacteria = Self::compile_relevant_drugs_by_bacteria(
            science.pair_potency(),
            bacteria_count,
            drug_count,
            minimal_potency_threshold,
        );
        let emergence_rate_by_bacteria_mechanism: Vec<f64> = (0..bacteria_count)
            .flat_map(|bacteria| {
                (0..mechanism_count).map(move |mechanism| {
                    store.bacteria_mechanism_emergence.rate(bacteria, mechanism)
                })
            })
            .collect();
        let reversion_rate_by_mechanism = (0..mechanism_count)
            .map(|mechanism| store.resistance_mechanism.reversion_rate(mechanism))
            .collect();
        let carriage_compartment_masks =
            (0..bacteria_count).map(carriage_compartment_mask).collect();
        let hgt_probability_by_pair = (0..bacteria_count)
            .flat_map(|donor| {
                (0..bacteria_count).map(move |recipient| store.hgt.probability(donor, recipient))
            })
            .collect();
        let host_eligible_mask_by_bacteria: Vec<u64> = (0..bacteria_count)
            .map(|bacteria| science.host_eligible_mechanism_mask(bacteria))
            .collect();
        let de_novo_mask_by_bacteria: Vec<u64> = (0..bacteria_count)
            .map(|bacteria| science.de_novo_mechanism_mask(bacteria))
            .collect();
        // Exact per-bacterium HGT recipient eligibility: host-eligible AND HGT-transferable,
        // compiled once in the scientific program from BacteriaMechanismStatuses.
        let hgt_recipient_mask_by_bacteria: Vec<u64> = (0..bacteria_count)
            .map(|bacteria| science.hgt_recipient_mechanism_mask(bacteria))
            .collect();
        let tb_bacteria_idx = BACTERIA_LIST
            .iter()
            .position(|&bacteria| bacteria == "mdr_mycobacterium_tuberculosis");
        let hgt_multiplier = store.required_numeric(RUN_PATHWAY_HGT_MULTIPLIER_KEY);
        let hospital_envelope_multiplier = store.globals.hgt_hospital_multiplier.max(1.0);
        let antibiotic_envelope_multiplier =
            store.globals.hgt_antibiotic_pressure_multiplier.max(1.0);
        let local_context_envelope_multiplier = store
            .globals
            .hgt_coinfection_multiplier
            .max(store.globals.hgt_microbiome_only_penalty)
            .max(1.0)
            * store.globals.hgt_gut_compartment_multiplier.max(1.0)
            * store.globals.hgt_minority_donor_multiplier.max(1.0);
        let inverse_log_failure = |probability: f64| {
            if probability <= 0.0 || probability >= 1.0 {
                0.0
            } else {
                1.0 / (-probability).ln_1p()
            }
        };
        let correction_probability = |base: f64, target: f64| {
            if target <= base || base >= 1.0 {
                0.0
            } else {
                ((target - base) / (1.0 - base)).clamp(0.0, 1.0)
            }
        };
        let mut hgt_envelope_paths = Vec::new();
        for donor in 0..bacteria_count {
            if tb_bacteria_idx == Some(donor) {
                continue;
            }
            for mechanism in 0..mechanism_count {
                let bit = 1u64 << mechanism;
                if hgt_transferable_mask & bit == 0 {
                    continue;
                }
                // Official 54513895 (src/rules/mod.rs:6760) also gates the donor's
                // own host eligibility: a transferable mechanism excluded from the
                // donor host must not have a live donor path. This also makes
                // donor-ineligible presence unrepresentable in the HgtDonorIndex,
                // whose planes are derived from these paths.
                if host_eligible_mask_by_bacteria[donor] & bit == 0 {
                    continue;
                }
                for recipient in 0..bacteria_count {
                    if donor == recipient
                        || tb_bacteria_idx == Some(recipient)
                        || hgt_recipient_mask_by_bacteria[recipient] & bit == 0
                    {
                        continue;
                    }
                    let base_probability = store.hgt.probability(donor, recipient)
                        * hgt_multiplier
                        * counterfactual_resistance_multiplier
                        * local_context_envelope_multiplier;
                    let baseline_probability = base_probability.clamp(0.0, 1.0);
                    let hospital_envelope_probability =
                        (base_probability * hospital_envelope_multiplier).clamp(0.0, 1.0);
                    let antibiotic_envelope_probability =
                        (base_probability * antibiotic_envelope_multiplier).clamp(0.0, 1.0);
                    let hospital_antibiotic_envelope_probability = (base_probability
                        * hospital_envelope_multiplier
                        * antibiotic_envelope_multiplier)
                        .clamp(0.0, 1.0);
                    let probability = hospital_antibiotic_envelope_probability;
                    let hospital_correction_probability =
                        correction_probability(baseline_probability, hospital_envelope_probability);
                    let antibiotic_correction_probability = correction_probability(
                        baseline_probability,
                        antibiotic_envelope_probability,
                    );
                    let hospital_antibiotic_correction_probability = correction_probability(
                        hospital_envelope_probability,
                        hospital_antibiotic_envelope_probability,
                    );
                    let antibiotic_correction_max_probability = antibiotic_correction_probability
                        .max(hospital_antibiotic_correction_probability);
                    if probability > 0.0 {
                        hgt_envelope_paths.push(HgtEnvelopePath {
                            donor_bacteria: donor as u8,
                            mechanism: mechanism as u8,
                            recipient_bacteria: recipient as u8,
                            probability,
                            inverse_log_failure: inverse_log_failure(probability),
                            baseline_probability,
                            baseline_inverse_log_failure: inverse_log_failure(baseline_probability),
                            hospital_correction_probability,
                            hospital_correction_inverse_log_failure: inverse_log_failure(
                                hospital_correction_probability,
                            ),
                            antibiotic_correction_probability,
                            hospital_antibiotic_correction_probability,
                            antibiotic_correction_max_probability,
                            antibiotic_correction_max_inverse_log_failure: inverse_log_failure(
                                antibiotic_correction_max_probability,
                            ),
                            hospital_envelope_probability,
                            antibiotic_envelope_probability,
                            hospital_antibiotic_envelope_probability,
                            baseline_geometric_table: NO_HGT_GEOMETRIC_TABLE,
                            hospital_correction_geometric_table: NO_HGT_GEOMETRIC_TABLE,
                            antibiotic_correction_max_geometric_table: NO_HGT_GEOMETRIC_TABLE,
                        });
                    }
                }
            }
        }

        let majority_evolution_probability = store
            .required_numeric("majority_r_evolution_rate_per_day_when_drug_present")
            .clamp(0.0, 1.0);
        let microbiome_emergence_probability_by_mechanism = emergence_rate_by_bacteria_mechanism
            .iter()
            .map(|&rate| (rate * counterfactual_resistance_multiplier).clamp(0.0, 1.0))
            .collect();
        // EQ-01 P3 G2/G1: the v3 engine reads the original model's drug-effect
        // parameters here (they were previously loaded only into the legacy
        // `ParameterKeyCache`, which no v3 engine path consumes).
        let mdr_tb_multidrug_bonus =
            tb_bacteria_idx.map(|bacteria| MdrTbMultidrugBonusRule::from_store(store, bacteria));
        let drug_assisted_carriage_clearance_probability =
            store.required_numeric(DRUG_ASSISTED_CARRIAGE_CLEARANCE_PROBABILITY_KEY);
        // Upstream draws `rng.gen_bool(p)`, which panics unless p is in
        // [0, 1]; v3 fails closed at construction instead of at first use.
        assert!(
            (0.0..=1.0).contains(&drug_assisted_carriage_clearance_probability),
            "{DRUG_ASSISTED_CARRIAGE_CLEARANCE_PROBABILITY_KEY} must be a probability in [0, 1], got {drug_assisted_carriage_clearance_probability}"
        );

        Self {
            bacteria_count,
            drug_count,
            mechanism_count,
            known_mechanism_mask,
            applicable_mechanisms_by_pair,
            applicable_drugs_by_bacteria_mechanism,
            relevant_drugs_by_bacteria,
            host_eligible_mask_by_bacteria,
            de_novo_mask_by_bacteria,
            hgt_recipient_mask_by_bacteria,
            emergence_rate_by_bacteria_mechanism,
            microbiome_emergence_probability_by_mechanism,
            reversion_rate_by_mechanism,
            community_reversion_multiplier_by_bacteria: store
                .bacteria
                .community_mechanism_reversion_multiplier
                .clone(),
            carriage_compartment_mask: carriage_compartment_masks,
            hgt_probability_by_pair,
            hgt_envelope_paths,
            hgt_donor_groups: Vec::new(),
            hgt_dispatch_paths: Vec::new(),
            hgt_geometric_sampler: HgtGeometricSampler::default(),
            infection_de_novo_multiplier: store
                .required_numeric(RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY),
            reversion_multiplier: store.required_numeric(RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY),
            hgt_multiplier,
            counterfactual_resistance_multiplier,
            majority_evolution_probability,
            bacteria_level_multiplier: store.globals.resistance_emergence_bacteria_level_multiplier,
            multi_drug_penalty_threshold: store
                .globals
                .multi_drug_penalty_threshold_num_drugs
                .max(0.0) as usize,
            single_drug_inhibition: store.globals.resistance_development_inhibition_single_drug,
            partial_cross_inhibition: store
                .globals
                .resistance_development_inhibition_partial_cross,
            compartment_transfer_probability: store
                .globals
                .microbiome_resistance_transfer_probability_per_day,
            minimal_potency_threshold,
            hgt_hospital_multiplier: store.globals.hgt_hospital_multiplier,
            hgt_antibiotic_pressure_multiplier: store.globals.hgt_antibiotic_pressure_multiplier,
            hgt_coinfection_multiplier: store.globals.hgt_coinfection_multiplier,
            hgt_microbiome_only_penalty: store.globals.hgt_microbiome_only_penalty,
            hgt_gut_multiplier: store.globals.hgt_gut_compartment_multiplier,
            hgt_minority_donor_multiplier: store.globals.hgt_minority_donor_multiplier,
            // BL-03R thresholds from this program's store (typed values, with
            // the typed reader's floors already applied).
            emergence_low_exposure_half_saturation: store
                .globals
                .resistance_emergence_low_exposure_half_saturation,
            protective_combination_minimum_site_effective_activity: store
                .globals
                .resistance_combination_minimum_site_effective_activity,
            local_selection_minimum_site_activity: store
                .globals
                .resistance_local_selection_minimum_site_activity,
            mdr_tb_multidrug_bonus,
            drug_assisted_carriage_clearance_probability,
        }
    }

    /// Compiles the per-bacterium set of non-negligible-potency drugs.
    /// Retained compiled surface (still pinned by the compilation identity
    /// tests); since BL-03R the multi-drug emergence penalty counts protective
    /// combination components by site-effective activity and no longer
    /// consumes this potency-threshold mask.
    fn compile_relevant_drugs_by_bacteria(
        pair_potency: &[f64],
        bacteria_count: usize,
        drug_count: usize,
        minimal_potency_threshold: f64,
    ) -> Vec<u64> {
        (0..bacteria_count)
            .map(|bacteria| {
                (0..drug_count).fold(0u64, |mask, drug| {
                    mask | (u64::from(
                        pair_potency[bacteria * drug_count + drug] >= minimal_potency_threshold,
                    ) << drug)
                })
            })
            .collect()
    }

    #[inline]
    pub(crate) fn applicable_mechanisms(&self, bacteria: usize, drug: usize) -> u64 {
        self.applicable_mechanisms_by_pair[bacteria * self.drug_count + drug]
    }

    pub(crate) fn infection_transition(
        &self,
        science: &V3ScientificProgram,
        initial_drug_levels: &[f64],
        bacteria: usize,
        current_any_mask: u64,
        current_majority_mask: u64,
        bacteria_level: f64,
        syndrome: usize,
        exposures: &[ResistanceExposure],
        any_r_by_drug: &[f64],
        event_seed: u64,
    ) -> ResistanceTransition {
        let active_drugs = active_drug_mask(exposures);
        // BL-03R revised-rule site context (E2/E3): the protective
        // combination components and the site-pressure selecting drugs of
        // this record under today's exposures and stored resistance, gated by
        // this program's compiled thresholds.
        let protective_drugs = self.protective_site_active_drug_mask(
            science,
            bacteria,
            syndrome,
            initial_drug_levels,
            exposures
                .iter()
                .map(|exposure| (exposure.drug as usize, exposure.level)),
            any_r_by_drug,
        );
        let site_pressure_drugs = site_pressure_drug_mask(
            self,
            science,
            bacteria,
            syndrome,
            initial_drug_levels,
            exposures
                .iter()
                .map(|exposure| (exposure.drug as usize, exposure.level)),
        );
        // A drug counts as a protective combination component only when its
        // site-effective activity reaches the inclusive rule threshold; the
        // retired raw-active potency-relevant counting no longer feeds the
        // penalty.
        let active_relevant_count = protective_drugs.count_ones() as usize;
        let mut any_mask = current_any_mask;
        let mut majority_mask = current_majority_mask & current_any_mask;
        let mut evaluations = 0u64;
        let mut changes = 0u64;

        if active_drugs != 0 && bacteria_level > EMERGENCE_LEVEL_FLOOR {
            let level_factor = bacteria_level_factor(
                bacteria_level,
                science.bacteria_max_level()[bacteria],
                self.bacteria_level_multiplier,
            );
            let mut candidates = self.known_mechanism_mask
                & !any_mask
                & self.mechanisms_selected_by(bacteria, active_drugs)
                & self.host_eligible_mask_by_bacteria[bacteria]
                & self.de_novo_mask_by_bacteria[bacteria];
            while candidates != 0 {
                let mechanism = candidates.trailing_zeros() as usize;
                let bit = 1u64 << mechanism;
                candidates &= !bit;
                let applicable_active = self.applicable_drugs_by_bacteria_mechanism
                    [bacteria * self.mechanism_count + mechanism]
                    & active_drugs;
                let mut max_drug_factor = 0.0f64;
                for exposure in exposures {
                    let drug = exposure.drug as usize;
                    if exposure.level <= 0.0 || applicable_active & (1u64 << drug) == 0 {
                        continue;
                    }
                    let penetration =
                        science.syndrome_drug_penetration()[syndrome * self.drug_count + drug];
                    max_drug_factor = max_drug_factor.max(self.emergence_drug_factor(
                        exposure.level,
                        initial_drug_levels[drug],
                        penetration,
                    ));
                }
                let affected_count = (applicable_active & protective_drugs).count_ones() as usize;
                let penalty = if active_relevant_count >= self.multi_drug_penalty_threshold
                    && affected_count < active_relevant_count
                {
                    if affected_count <= 1 {
                        self.single_drug_inhibition
                    } else {
                        self.partial_cross_inhibition
                    }
                } else {
                    1.0
                };
                let probability = self.emergence_rate_by_bacteria_mechanism
                    [bacteria * self.mechanism_count + mechanism]
                    * self.infection_de_novo_multiplier
                    * self.counterfactual_resistance_multiplier
                    * (1.0 + level_factor)
                    * max_drug_factor
                    * penalty;
                evaluations += 1;
                if bernoulli(
                    event_seed ^ 0x4528_21E6_38D0_1377 ^ mechanism as u64,
                    probability,
                ) {
                    any_mask |= bit;
                    changes += 1;
                }
            }
        }

        // Revised rule (BL-03R E3): minority-to-majority promotion requires
        // an applicable drug whose infection-site pressure meets the
        // selection gate; a zero-penetration or sub-gate drug does not
        // promote.
        let mut promotion_candidates =
            any_mask & !majority_mask & self.mechanisms_selected_by(bacteria, site_pressure_drugs);
        while promotion_candidates != 0 {
            let mechanism = promotion_candidates.trailing_zeros() as usize;
            let bit = 1u64 << mechanism;
            promotion_candidates &= !bit;
            evaluations += 1;
            if bernoulli(
                event_seed ^ 0xBE54_66CF_34E9_0C6C ^ mechanism as u64,
                self.majority_evolution_probability,
            ) {
                majority_mask |= bit;
                changes += 1;
            }
        }

        ResistanceTransition {
            any_mask,
            majority_mask,
            evaluations,
            changes,
        }
    }

    /// Applies official-v1 D18 majority fitness-cost reversion.
    ///
    /// This is deliberately separate from the D16 infection transition above:
    /// fresh and reacquired infections defer D16 resistance activity until the
    /// next day, but official v1 still visits their resident majority masks at
    /// D18 before HGT and the next D01 profile observation.
    ///
    /// BL-03R (revised rule E3): the caller supplies the site-pressure drug
    /// mask (`site_pressure_drug_mask` with this program); a majority
    /// mechanism is shielded from reversion only while one of its applicable
    /// drugs keeps `potency * x` at or above the compiled local-selection
    /// threshold (adopted value 0.05) at the infection site. Raw positive
    /// level alone no longer blocks fitness-cost reversion.
    pub(crate) fn infection_reversion_transition(
        &self,
        bacteria: usize,
        current_any_mask: u64,
        current_majority_mask: u64,
        site_pressure_drugs: u64,
        hospitalized: bool,
        event_seed: u64,
    ) -> ResistanceTransition {
        let any_mask = current_any_mask;
        let mut majority_mask = current_majority_mask & current_any_mask;
        let selected_mechanisms = self.mechanisms_selected_by(bacteria, site_pressure_drugs);
        let community_multiplier = if hospitalized {
            1.0
        } else {
            self.community_reversion_multiplier_by_bacteria[bacteria]
        };
        let mut evaluations = 0u64;
        let mut changes = 0u64;
        let mut reversion_candidates = majority_mask & !selected_mechanisms;
        while reversion_candidates != 0 {
            let mechanism = reversion_candidates.trailing_zeros() as usize;
            let bit = 1u64 << mechanism;
            reversion_candidates &= !bit;
            evaluations += 1;
            let probability = self.reversion_rate_by_mechanism[mechanism]
                * self.reversion_multiplier
                * community_multiplier;
            if bernoulli(
                event_seed ^ 0xC0AC_29B7_C97C_50DD ^ mechanism as u64,
                probability,
            ) {
                majority_mask &= !bit;
                changes += 1;
            }
        }

        ResistanceTransition {
            any_mask,
            majority_mask,
            evaluations,
            changes,
        }
    }

    #[cfg(test)]
    pub(crate) fn force_single_infection_reversion_for_test(&mut self, mechanism: usize) {
        assert!(mechanism < self.mechanism_count);
        self.reversion_rate_by_mechanism.fill(0.0);
        self.reversion_rate_by_mechanism[mechanism] = 1.0;
        self.reversion_multiplier = 1.0;
        self.community_reversion_multiplier_by_bacteria.fill(1.0);
    }

    #[inline]
    pub(crate) fn compartment_transfer_probability(&self) -> f64 {
        self.compartment_transfer_probability
    }

    /// EQ-01 P3 G1: probability that a drug-assisted infection resolution
    /// also clears the person's carriage of the same bacterium.
    #[inline]
    pub(crate) fn drug_assisted_carriage_clearance_probability(&self) -> f64 {
        self.drug_assisted_carriage_clearance_probability
    }

    /// EQ-01 P3 G2: the compiled MDR-TB multidrug bonus rule, if any.
    #[cfg(test)]
    pub(crate) fn mdr_tb_multidrug_bonus_rule(&self) -> Option<&MdrTbMultidrugBonusRule> {
        self.mdr_tb_multidrug_bonus.as_ref()
    }

    /// EQ-01 P3 G2: the number of exposures that individually qualify as
    /// MDR-TB bonus components for one MDR-TB infection. Upstream counts every
    /// drug (`src/rules/mod.rs:6468-6482`); a drug without a positive level
    /// can never qualify (`mdr_tb_component_qualifies`), so counting the
    /// positive-level exposures is the same count. Potency, penetration at the
    /// infection's actual syndrome, the configured initial level, the
    /// infection's current resistance profile and the configured maximum
    /// resistance level are the same quantities the protective-combination
    /// rule (`infection_site_effective_activity`) consumes.
    pub(crate) fn mdr_tb_qualifying_component_count(
        &self,
        science: &V3ScientificProgram,
        initial_drug_levels: &[f64],
        syndrome: usize,
        exposures: &[ResistanceExposure],
        any_r_by_drug: &[f64],
    ) -> usize {
        let Some(rule) = self.mdr_tb_multidrug_bonus.as_ref() else {
            return 0;
        };
        let drug_count = science.drug_count();
        exposures
            .iter()
            .filter(|exposure| {
                let drug = exposure.drug as usize;
                mdr_tb_component_qualifies(
                    science.pair_potency()[science.pair_index(rule.bacteria, drug)],
                    exposure.level,
                    initial_drug_levels[drug],
                    science.syndrome_drug_penetration()[syndrome * drug_count + drug],
                    any_r_by_drug[drug],
                    science.max_resistance_level(),
                    rule.component_activity_threshold,
                )
            })
            .count()
    }

    /// EQ-01 P3 G2: the original model's MDR-TB multidrug bonus for one
    /// infection-day (upstream `775ab76` `src/rules/mod.rs:6454-6505`).
    /// Returns `Some(explicit * (multiplier - 1) + background * era_factor)`
    /// for an MDR-TB infection with at least the configured number of
    /// individually qualifying drugs, and `None` otherwise. The caller adds it
    /// to the explicit drug effect only, so the level step scales
    /// `(explicit + bonus)` by the response multiplier and `min(level, 1)`
    /// exactly as upstream does (`:6507-6521`).
    #[inline]
    pub(crate) fn mdr_tb_multidrug_bonus(
        &self,
        science: &V3ScientificProgram,
        initial_drug_levels: &[f64],
        bacteria: usize,
        syndrome: usize,
        exposures: &[ResistanceExposure],
        any_r_by_drug: &[f64],
        explicit_drug_effect: f64,
        timestep: u64,
    ) -> Option<f64> {
        let rule = self.mdr_tb_multidrug_bonus.as_ref()?;
        if bacteria != rule.bacteria {
            return None;
        }
        if self.mdr_tb_qualifying_component_count(
            science,
            initial_drug_levels,
            syndrome,
            exposures,
            any_r_by_drug,
        ) < rule.minimum_qualifying_drugs
        {
            return None;
        }
        let background_effectiveness =
            rule.background_effectiveness * mdr_tb_background_era_factor(timestep);
        Some((explicit_drug_effect * (rule.synergy_multiplier - 1.0)) + background_effectiveness)
    }

    #[cfg(test)]
    pub(crate) fn set_drug_assisted_carriage_clearance_probability_for_test(
        &mut self,
        probability: f64,
    ) {
        assert!((0.0..=1.0).contains(&probability));
        self.drug_assisted_carriage_clearance_probability = probability;
    }

    #[cfg(test)]
    pub(crate) fn disable_infection_de_novo_emergence_for_test(&mut self) {
        self.infection_de_novo_multiplier = 0.0;
    }

    #[cfg(test)]
    pub(crate) fn set_mdr_tb_minimum_qualifying_drugs_for_test(&mut self, minimum: usize) {
        self.mdr_tb_multidrug_bonus
            .as_mut()
            .expect("the compiled program has an MDR-TB bonus rule")
            .minimum_qualifying_drugs = minimum;
    }

    pub(crate) fn schedule_microbiome_transition_on_or_after(
        &self,
        bacteria: usize,
        mechanism_mask: u64,
        active_drugs: u64,
        hospitalized: bool,
        first_day: u64,
        event_seed: u64,
    ) -> u32 {
        let probability = self.microbiome_transition_any_probability(
            bacteria,
            mechanism_mask,
            active_drugs,
            hospitalized,
        );
        if probability <= 0.0 {
            return u32::MAX;
        }
        let trials = geometric_trials(event_seed, probability);
        // The scheduler must respect both ends of the day range.
        // "on or after" never returns a scheduled day earlier than
        // `first_day`, and an out-of-domain sampled day is never pulled
        // earlier into a drained bucket. A genuinely sampled same-day event
        // (trials == 1) stays legal. If the sampled event day is outside the
        // representable schedulable domain, the explicit unscheduled sentinel
        // is returned instead of clamping backward; both sibling
        // microbiome-clearance
        // schedulers use the same rule (microbiome_lifecycle.rs), and both
        // wheel `schedule`/`schedule_versioned` install no entry for the
        // sentinel, so callers keep their version/state advance with no
        // hidden event. No seed/stream formula changes.
        let event_day = first_day.saturating_add(trials.saturating_sub(1));
        if event_day < u32::MAX as u64 {
            event_day as u32
        } else {
            u32::MAX
        }
    }

    pub(crate) fn scheduled_microbiome_transition(
        &self,
        bacteria: usize,
        mechanism_mask: u64,
        active_drugs: u64,
        hospitalized: bool,
        event_seed: u64,
    ) -> ResistanceTransition {
        let community_multiplier = if hospitalized {
            1.0
        } else {
            self.community_reversion_multiplier_by_bacteria[bacteria]
        };
        let selected_mechanisms = self.mechanisms_selected_by(bacteria, active_drugs);
        let mut reversion_candidates = mechanism_mask & !selected_mechanisms;
        let mut emergence_candidates = self.known_mechanism_mask
            & !mechanism_mask
            & selected_mechanisms
            & self.host_eligible_mask_by_bacteria[bacteria]
            & self.de_novo_mask_by_bacteria[bacteria];
        let any_probability = self.microbiome_transition_any_probability(
            bacteria,
            mechanism_mask,
            active_drugs,
            hospitalized,
        );
        if any_probability <= 0.0 {
            return ResistanceTransition {
                any_mask: mechanism_mask,
                majority_mask: 0,
                evaluations: 0,
                changes: 0,
            };
        }

        let target = unit_f64(splitmix64(event_seed)) * any_probability;
        let mut survival = 1.0f64;
        let mut cumulative = 0.0f64;
        let mut found_first = false;
        let mut next_mask = mechanism_mask;
        let mut evaluations = 0u64;
        let mut changes = 0u64;
        let mut ordinal = 0u64;

        while reversion_candidates != 0 {
            let mechanism = reversion_candidates.trailing_zeros() as usize;
            let bit = 1u64 << mechanism;
            reversion_candidates &= !bit;
            let probability = (self.reversion_rate_by_mechanism[mechanism]
                * self.reversion_multiplier
                * community_multiplier)
                .clamp(0.0, 1.0);
            evaluations += 1;
            if found_first {
                if bernoulli(event_seed ^ 0x1319_8A2E_0370_7344 ^ ordinal, probability) {
                    next_mask &= !bit;
                    changes += 1;
                }
            } else {
                cumulative += survival * probability;
                survival *= 1.0 - probability;
                if target < cumulative {
                    next_mask &= !bit;
                    changes += 1;
                    found_first = true;
                }
            }
            ordinal += 1;
        }

        while emergence_candidates != 0 {
            let mechanism = emergence_candidates.trailing_zeros() as usize;
            let bit = 1u64 << mechanism;
            emergence_candidates &= !bit;
            let probability = self.microbiome_emergence_probability(bacteria, mechanism);
            evaluations += 1;
            if found_first {
                if bernoulli(event_seed ^ 0x243F_6A88_85A3_08D3 ^ ordinal, probability) {
                    next_mask |= bit;
                    changes += 1;
                }
            } else {
                cumulative += survival * probability;
                survival *= 1.0 - probability;
                if target < cumulative {
                    next_mask |= bit;
                    changes += 1;
                    found_first = true;
                }
            }
            ordinal += 1;
        }

        ResistanceTransition {
            any_mask: next_mask,
            majority_mask: 0,
            evaluations,
            changes,
        }
    }

    fn microbiome_transition_any_probability(
        &self,
        bacteria: usize,
        mechanism_mask: u64,
        active_drugs: u64,
        hospitalized: bool,
    ) -> f64 {
        let selected_mechanisms = self.mechanisms_selected_by(bacteria, active_drugs);
        let community_multiplier = if hospitalized {
            1.0
        } else {
            self.community_reversion_multiplier_by_bacteria[bacteria]
        };
        let mut survival = 1.0f64;
        let mut any_probability = 0.0f64;
        let mut reversion_candidates = mechanism_mask & !selected_mechanisms;
        while reversion_candidates != 0 {
            let mechanism = reversion_candidates.trailing_zeros() as usize;
            reversion_candidates &= reversion_candidates - 1;
            let probability = (self.reversion_rate_by_mechanism[mechanism]
                * self.reversion_multiplier
                * community_multiplier)
                .clamp(0.0, 1.0);
            any_probability += survival * probability;
            survival *= 1.0 - probability;
        }

        let mut emergence_candidates = self.known_mechanism_mask
            & !mechanism_mask
            & selected_mechanisms
            & self.host_eligible_mask_by_bacteria[bacteria]
            & self.de_novo_mask_by_bacteria[bacteria];
        while emergence_candidates != 0 {
            let mechanism = emergence_candidates.trailing_zeros() as usize;
            emergence_candidates &= emergence_candidates - 1;
            let probability = self.microbiome_emergence_probability(bacteria, mechanism);
            any_probability += survival * probability;
            survival *= 1.0 - probability;
        }
        any_probability
    }

    #[inline]
    pub(crate) fn hgt_probability(&self, donor: usize, recipient: usize) -> f64 {
        self.hgt_probability_by_pair[donor * self.bacteria_count + recipient]
    }

    pub(crate) fn prepare_hgt_geometric_sampler(&mut self, maximum_failures: usize) {
        let probabilities: Vec<f64> = self
            .hgt_envelope_paths
            .iter()
            .flat_map(|path| {
                [
                    path.baseline_probability,
                    path.hospital_correction_probability,
                    path.antibiotic_correction_max_probability,
                ]
            })
            .filter(|&probability| probability > 0.0)
            .collect();
        self.hgt_geometric_sampler = HgtGeometricSampler::compile(probabilities, maximum_failures);
        self.hgt_donor_groups.clear();
        self.hgt_dispatch_paths.clear();
        for path in &mut self.hgt_envelope_paths {
            path.baseline_geometric_table =
                hgt_table_id(&self.hgt_geometric_sampler, path.baseline_probability);
            path.hospital_correction_geometric_table = hgt_table_id(
                &self.hgt_geometric_sampler,
                path.hospital_correction_probability,
            );
            path.antibiotic_correction_max_geometric_table = hgt_table_id(
                &self.hgt_geometric_sampler,
                path.antibiotic_correction_max_probability,
            );
            self.hgt_dispatch_paths.push(HgtDispatchPath::new(path));
            let end = self.hgt_dispatch_paths.len();
            match self.hgt_donor_groups.last_mut() {
                Some(group)
                    if group.donor == path.donor_bacteria && group.mechanism == path.mechanism =>
                {
                    group.end = end;
                }
                _ => self.hgt_donor_groups.push(HgtDonorGroup {
                    donor: path.donor_bacteria,
                    mechanism: path.mechanism,
                    end,
                }),
            }
        }
    }

    #[inline]
    pub(crate) fn hgt_dispatch(&self) -> (&[HgtDonorGroup], &[HgtDispatchPath]) {
        // An uncompiled program must fail here, not run a phase without paths.
        assert_eq!(
            self.hgt_dispatch_paths.len(),
            self.hgt_envelope_paths.len(),
            "v3 HGT dispatch was not compiled"
        );
        (&self.hgt_donor_groups, &self.hgt_dispatch_paths)
    }

    #[inline(always)]
    pub(crate) fn hgt_geometric_failures_bounded(
        &self,
        table_id: u16,
        probability: f64,
        draw: u64,
        maximum_failures: usize,
    ) -> usize {
        self.hgt_geometric_sampler
            .failures_bounded(table_id, probability, draw, maximum_failures)
    }

    #[inline]
    pub(crate) fn hgt_envelope_paths(&self) -> &[HgtEnvelopePath] {
        &self.hgt_envelope_paths
    }

    #[inline]
    pub(crate) fn hgt_mechanism_probability(
        &self,
        donor: usize,
        recipient: usize,
        donor_has_majority: bool,
        hospitalized: bool,
        antibiotic_pressure: bool,
        donor_has_infection: bool,
        recipient_has_infection: bool,
        shared_compartment: u32,
    ) -> f64 {
        let mut probability = self.hgt_probability(donor, recipient)
            * self.hgt_multiplier
            * self.counterfactual_resistance_multiplier;
        if hospitalized {
            probability *= self.hgt_hospital_multiplier;
        }
        if antibiotic_pressure {
            probability *= self.hgt_antibiotic_pressure_multiplier;
        }
        if donor_has_infection && recipient_has_infection {
            probability *= self.hgt_coinfection_multiplier;
        } else if !donor_has_infection && !recipient_has_infection {
            probability *= self.hgt_microbiome_only_penalty;
        }
        if shared_compartment & CarriageCompartment::Gut.bit() != 0 {
            probability *= self.hgt_gut_multiplier;
        }
        if !donor_has_majority {
            probability *= self.hgt_minority_donor_multiplier;
        }
        probability.clamp(0.0, 1.0)
    }

    #[inline]
    pub(crate) fn presence_compartment_mask(
        &self,
        bacteria: usize,
        has_microbiome: bool,
        infection_syndrome: Option<usize>,
    ) -> u32 {
        let base = self.carriage_compartment_mask[bacteria];
        let mut mask = u32::from(has_microbiome) * base;
        if let Some(syndrome) = infection_syndrome {
            let syndrome_mask = syndrome_compartment_mask(syndrome);
            if syndrome_mask == 0 {
                mask |= base;
            } else {
                mask |= syndrome_mask;
                if syndrome_mask & CarriageCompartment::Systemic.bit() != 0 {
                    mask |= base;
                }
            }
        }
        mask
    }

    #[inline]
    fn mechanisms_selected_by(&self, bacteria: usize, mut drugs: u64) -> u64 {
        let mut mechanisms = 0u64;
        while drugs != 0 {
            let drug = drugs.trailing_zeros() as usize;
            drugs &= drugs - 1;
            mechanisms |= self.applicable_mechanisms(bacteria, drug);
        }
        mechanisms
    }

    #[inline(always)]
    fn microbiome_emergence_probability(&self, bacteria: usize, mechanism: usize) -> f64 {
        let index = bacteria * self.mechanism_count + mechanism;
        self.microbiome_emergence_probability_by_mechanism[index]
    }

    /// The exact
    /// any-transition daily probability 1 - prod(1 - p_m) over the reversion
    /// and emergence candidate sets for the given context. Test-only.
    #[cfg(test)]
    pub(crate) fn microbiome_transition_any_probability_for_test(
        &self,
        bacteria: usize,
        mechanism_mask: u64,
        active_drugs: u64,
        hospitalized: bool,
    ) -> f64 {
        self.microbiome_transition_any_probability(
            bacteria,
            mechanism_mask,
            active_drugs,
            hospitalized,
        )
    }
}

#[inline]
fn hgt_table_id(sampler: &HgtGeometricSampler, probability: f64) -> u16 {
    if probability <= 0.0 || probability >= 1.0 {
        NO_HGT_GEOMETRIC_TABLE
    } else {
        sampler.table_id(probability)
    }
}

#[inline]
fn active_drug_mask(exposures: &[ResistanceExposure]) -> u64 {
    exposures.iter().fold(0u64, |mask, exposure| {
        mask | (u64::from(exposure.level > 0.0) << exposure.drug)
    })
}

/// Infection-site intrinsic selection activity (revised rule, E3): the
/// drug's site pressure `(potency * x).max(0.0)` at the standardized site
/// level `x`. The selection gates compare this against the program's compiled
/// `resistance_local_selection_minimum_site_activity` (inclusive).
#[inline]
pub(crate) fn infection_site_intrinsic_activity(
    science: &V3ScientificProgram,
    bacteria: usize,
    drug: usize,
    syndrome: usize,
    level: f64,
    initial_level: f64,
) -> f64 {
    let penetration = science.syndrome_drug_penetration()[syndrome * science.drug_count() + drug];
    let standardized_site_level = standardized_site_exposure(level, initial_level, penetration);
    (science.pair_potency()[science.pair_index(bacteria, drug)] * standardized_site_level).max(0.0)
}

/// Normalized pre-existing resistance for the protective counting rule
/// (E2): `any_r / max_resistance_level` clamped to `[0, 1]`, or zero when
/// the store maximum resistance level is not above epsilon.
#[inline]
fn normalized_site_resistance(any_r: f64, max_resistance_level: f64) -> f64 {
    if max_resistance_level > f64::EPSILON {
        (any_r / max_resistance_level).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

/// Site-effective activity (revised rule, E2): the drug's remaining site
/// activity after pre-existing resistance,
/// `potency * x * (1 - normalized any_r)`.
#[inline]
fn infection_site_effective_activity(
    science: &V3ScientificProgram,
    bacteria: usize,
    drug: usize,
    syndrome: usize,
    level: f64,
    initial_level: f64,
    any_r: f64,
) -> f64 {
    let penetration = science.syndrome_drug_penetration()[syndrome * science.drug_count() + drug];
    let standardized_site_level = standardized_site_exposure(level, initial_level, penetration);
    science.pair_potency()[science.pair_index(bacteria, drug)]
        * standardized_site_level
        * (1.0 - normalized_site_resistance(any_r, science.max_resistance_level()))
}

impl ResistanceDynamicsProgram {
    /// Protective combination-component predicate (revised rule, E2): a drug
    /// counts protectively only when its site-effective activity reaches the
    /// compiled rule-structure threshold (adopted value 0.15, inclusive).
    #[inline]
    fn is_protective_site_active_drug(&self, site_effective_activity: f64) -> bool {
        site_effective_activity >= self.protective_combination_minimum_site_effective_activity
    }

    /// Local site-selection pressure predicate (revised rule, E3): inclusive
    /// comparison of the infection-site pressure against the compiled
    /// rule-structure threshold (adopted value 0.05).
    #[inline]
    fn has_local_site_selection_pressure(&self, site_intrinsic_activity: f64) -> bool {
        site_intrinsic_activity >= self.local_selection_minimum_site_activity
    }

    /// Protective combination-component drug mask (revised rule, E2): the
    /// drugs whose site-effective activity after pre-existing resistance
    /// reaches the inclusive compiled threshold. Consumed by the multi-drug
    /// emergence penalty counting in the D16 transition.
    fn protective_site_active_drug_mask<I>(
        &self,
        science: &V3ScientificProgram,
        bacteria: usize,
        syndrome: usize,
        initial_drug_levels: &[f64],
        exposures: I,
        any_r_by_drug: &[f64],
    ) -> u64
    where
        I: IntoIterator<Item = (usize, f64)>,
    {
        exposures.into_iter().fold(0u64, |mask, (drug, level)| {
            mask | u64::from(self.is_protective_site_active_drug(
                infection_site_effective_activity(
                    science,
                    bacteria,
                    drug,
                    syndrome,
                    level,
                    initial_drug_levels[drug],
                    any_r_by_drug[drug],
                ),
            )) << drug
        })
    }
}

/// Production site-pressure drug mask (revised rule, E3): the drugs of one
/// `(bacteria, syndrome, initial levels, exposures)` context whose
/// infection-site pressure meets the selection gate of `resistance` (its
/// compiled local-selection threshold). Shared by the D16 transition and the
/// D18 reversion-blocking caller, so the gate has exactly one definition.
pub(crate) fn site_pressure_drug_mask<I>(
    resistance: &ResistanceDynamicsProgram,
    science: &V3ScientificProgram,
    bacteria: usize,
    syndrome: usize,
    initial_drug_levels: &[f64],
    exposures: I,
) -> u64
where
    I: IntoIterator<Item = (usize, f64)>,
{
    exposures
        .into_iter()
        .filter(|&(_drug, level)| level > 0.0)
        .fold(0u64, |mask, (drug, level)| {
            mask | u64::from(resistance.has_local_site_selection_pressure(
                infection_site_intrinsic_activity(
                    science,
                    bacteria,
                    drug,
                    syndrome,
                    level,
                    initial_drug_levels[drug],
                ),
            )) << drug
        })
}

// ---------------------------------------------------------------------------
// EQ-01 P3 G2: the original model's MDR-TB multidrug bonus.
//
// Upstream `775ab76` (`src/rules/mod.rs:6454-6505`), during the
// infection-level update of an MDR-TB infection, counts the drugs that
// individually qualify (`mdr_tb_component_qualifies`, `:2198-2237`) and, when
// that count reaches `mdr_mycobacterium_tuberculosis_multi_drug_synergy_threshold`,
// adds `explicit_activity * (multiplier - 1) + background * era_factor` to
// the explicit drug activity before the response and `min(level, 1)` scaling
// (`:6507-6521`). Parameters are read at `:1887-1898` and `:6461-6467`. The
// applied-activity outputs exclude the bonus (they are emitted from the
// explicit per-drug activity, `:6441-6452`), and carriage clearance never
// receives it.
// ---------------------------------------------------------------------------

const MDR_TB_BACTERIA_NAME: &str = "mdr_mycobacterium_tuberculosis";
pub(crate) const MDR_TB_SYNERGY_THRESHOLD_KEY: &str =
    "mdr_mycobacterium_tuberculosis_multi_drug_synergy_threshold";
pub(crate) const MDR_TB_SYNERGY_MULTIPLIER_KEY: &str =
    "mdr_mycobacterium_tuberculosis_multi_drug_synergy_multiplier";
pub(crate) const MDR_TB_BACKGROUND_EFFECTIVENESS_KEY: &str =
    "mdr_mycobacterium_tuberculosis_background_drug_effectiveness";
pub(crate) const COMBINATION_MINIMUM_SITE_EFFECTIVE_ACTIVITY_KEY: &str =
    "resistance_combination_minimum_site_effective_activity";
pub(crate) const DRUG_ASSISTED_CARRIAGE_CLEARANCE_PROBABILITY_KEY: &str =
    "microbiome_clearance_probability_on_drug_treatment";

/// Compiled parameters of the original model's MDR-TB multidrug bonus.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct MdrTbMultidrugBonusRule {
    /// Name-resolved index of `mdr_mycobacterium_tuberculosis`.
    bacteria: usize,
    /// Configured minimum count of individually qualifying drugs, truncated
    /// exactly like upstream's `as usize` (`src/rules/mod.rs:1887-1890`).
    minimum_qualifying_drugs: usize,
    /// Multiplier applied to the explicit drug activity once the count is met.
    synergy_multiplier: f64,
    /// Additive activity for unmodelled treatment components, before the
    /// era scaling.
    background_effectiveness: f64,
    /// Raw `resistance_combination_minimum_site_effective_activity`, the same
    /// threshold the protective-combination rule uses (both are compiled from
    /// the program's own store). Upstream reads the raw key so the typed
    /// reader's nonnegative clamp cannot conceal an invalid value
    /// (`src/rules/mod.rs:6459-6467`): a negative raw threshold makes every
    /// component fail to qualify, and v3 preserves that.
    component_activity_threshold: f64,
}

impl MdrTbMultidrugBonusRule {
    fn from_store(store: &ParameterStore, bacteria: usize) -> Self {
        assert_eq!(BACTERIA_LIST[bacteria], MDR_TB_BACTERIA_NAME);
        let minimum_qualifying_drugs = store.required_numeric(MDR_TB_SYNERGY_THRESHOLD_KEY);
        let synergy_multiplier = store.required_numeric(MDR_TB_SYNERGY_MULTIPLIER_KEY);
        let background_effectiveness = store.required_numeric(MDR_TB_BACKGROUND_EFFECTIVENESS_KEY);
        let component_activity_threshold = store
            .optional_numeric_declared(
                COMBINATION_MINIMUM_SITE_EFFECTIVE_ACTIVITY_KEY,
                "unclamped_mdr_tb_component_activity_threshold",
            )
            .unwrap_or(
                store
                    .globals
                    .resistance_combination_minimum_site_effective_activity,
            );
        // Fail closed on values upstream would turn into a meaningless rule
        // (a NaN or infinite term, or a negative count silently cast to zero).
        assert!(
            minimum_qualifying_drugs.is_finite() && minimum_qualifying_drugs >= 0.0,
            "{MDR_TB_SYNERGY_THRESHOLD_KEY} must be a finite nonnegative count, got {minimum_qualifying_drugs}"
        );
        assert!(
            synergy_multiplier.is_finite(),
            "{MDR_TB_SYNERGY_MULTIPLIER_KEY} must be finite, got {synergy_multiplier}"
        );
        assert!(
            background_effectiveness.is_finite(),
            "{MDR_TB_BACKGROUND_EFFECTIVENESS_KEY} must be finite, got {background_effectiveness}"
        );
        assert!(
            component_activity_threshold.is_finite(),
            "{COMBINATION_MINIMUM_SITE_EFFECTIVE_ACTIVITY_KEY} must be finite, got {component_activity_threshold}"
        );
        Self {
            bacteria,
            minimum_qualifying_drugs: minimum_qualifying_drugs as usize,
            synergy_multiplier,
            background_effectiveness,
            component_activity_threshold,
        }
    }

    #[cfg(test)]
    pub(crate) fn bacteria(&self) -> usize {
        self.bacteria
    }

    #[cfg(test)]
    pub(crate) fn minimum_qualifying_drugs(&self) -> usize {
        self.minimum_qualifying_drugs
    }

    #[cfg(test)]
    pub(crate) fn synergy_multiplier(&self) -> f64 {
        self.synergy_multiplier
    }

    #[cfg(test)]
    pub(crate) fn background_effectiveness(&self) -> f64 {
        self.background_effectiveness
    }

    #[cfg(test)]
    pub(crate) fn component_activity_threshold(&self) -> f64 {
        self.component_activity_threshold
    }
}

/// Upstream era scaling of the MDR-TB background term
/// (`src/rules/mod.rs:6492-6498`): the calendar year is
/// `1930 + day / 365` (365, not 365.25); the term is multiplied by 0.01
/// before 1944, by 0.3 before 1966 and left unscaled from 1966.
#[inline]
pub(crate) fn mdr_tb_background_era_factor(timestep: u64) -> f64 {
    let simulation_year = 1930.0 + (timestep as f64 / 365.0);
    if simulation_year < 1944.0 {
        0.01
    } else if simulation_year < 1966.0 {
        0.3
    } else {
        1.0
    }
}

/// Upstream `mdr_tb_component_qualifies` (`src/rules/mod.rs:2198-2237`),
/// reproduced exactly: every input must be finite; potency, current level,
/// initial level, penetration and the maximum resistance level must be
/// positive and the threshold nonnegative, all checked before the exposure
/// and resistance clamps; the site-effective activity
/// `potency * x * (1 - clamp(any_r / max_resistance_level, 0, 1))`, with
/// `x = clamp(level * penetration / initial_level, 0, 10)`, must be finite,
/// strictly positive and at least the threshold (inclusive). For a positive
/// maximum resistance level above `f64::EPSILON` the activity equals
/// `infection_site_effective_activity`.
#[inline]
pub(crate) fn mdr_tb_component_qualifies(
    potency: f64,
    current_level: f64,
    initial_level: f64,
    penetration: f64,
    any_r: f64,
    max_resistance_level: f64,
    activity_threshold: f64,
) -> bool {
    if [
        potency,
        current_level,
        initial_level,
        penetration,
        any_r,
        max_resistance_level,
        activity_threshold,
    ]
    .iter()
    .any(|value| !value.is_finite())
        || potency <= 0.0
        || current_level <= 0.0
        || initial_level <= 0.0
        || penetration <= 0.0
        || max_resistance_level <= 0.0
        || activity_threshold < 0.0
    {
        return false;
    }
    let exposure = standardized_site_exposure(current_level, initial_level, penetration);
    let normalized_any_r = (any_r / max_resistance_level).clamp(0.0, 1.0);
    let site_effective_activity = potency * exposure * (1.0 - normalized_any_r);
    site_effective_activity.is_finite()
        && site_effective_activity > 0.0
        && site_effective_activity >= activity_threshold
}

#[inline]
fn bacteria_level_factor(level: f64, max_level: f64, multiplier: f64) -> f64 {
    let log_range = max_level.log10() - EMERGENCE_LEVEL_FLOOR.log10();
    if log_range <= 0.0 {
        return 0.0;
    }
    ((level.max(EMERGENCE_LEVEL_FLOOR).log10() - EMERGENCE_LEVEL_FLOOR.log10()) / log_range)
        .clamp(0.0, 1.0)
        * multiplier
}

/// Normalized effective site exposure `x` (revised rule, zero-guard
/// retained): exactly zero unless the raw level, the normalization level and
/// the syndrome penetration are all positive; otherwise
/// `(level * penetration / initial_level).clamp(0.0, 10.0)`. A drug that does
/// not reach the infection site (zero penetration, no raw level, or no
/// normalization level) has exactly zero site exposure.
#[inline]
fn standardized_site_exposure(level: f64, initial_level: f64, penetration: f64) -> f64 {
    if level <= 0.0 || initial_level <= 0.0 || penetration <= 0.0 {
        return 0.0;
    }
    (level * penetration / initial_level).clamp(0.0, 10.0)
}

/// Unmodified Gaussian selection window in normalized effective site
/// exposure: `0.01 + 0.99 * exp(-(x - 0.5)^2 / (2 * 0.2^2))` clamped to
/// `[0, 1]`.
#[inline]
fn gaussian_selection_window(normalized: f64) -> f64 {
    let exponent = -((normalized - EMERGENCE_DRUG_PEAK).powi(2))
        / (2.0 * EMERGENCE_DRUG_SIGMA * EMERGENCE_DRUG_SIGMA);
    (EMERGENCE_DRUG_BASELINE + (1.0 - EMERGENCE_DRUG_BASELINE) * exponent.exp()).clamp(0.0, 1.0)
}

impl ResistanceDynamicsProgram {
    /// Revised-rule drug-exposure selection factor (BL-03R E1, provenance
    /// r3), with this program's compiled half-saturation `H`. Exactly zero
    /// site exposure has exactly zero selection (zero-guard). For strictly
    /// positive normalized site exposure `x`, the factor is the Gaussian
    /// selection window multiplied by the continuous low-exposure gate
    /// `x/(x+H)`, normalised by the gate's value at the peak `0.5` and
    /// clamped to `[0, 1]`:
    ///
    /// * `F(x) -> 0` continuously as `x -> 0+`: sub-gate exposure selects
    ///   continuously less, with no discontinuous distant-exposure floor;
    /// * `F(0.5) = 1.0` exactly (the normalised gate is exactly one there);
    /// * `F(x) = G(x)` (identity with the unmodified Gaussian window) for
    ///   every `x >= 0.5`, because the clamped normalised gate saturates at
    ///   one there.
    ///
    /// Divergence from the unmodified window is confined to `0 < x < 0.5`;
    /// the revised and superseded rules coincide at exactly zero site
    /// exposure and everywhere `x >= 0.5`.
    #[inline]
    fn emergence_drug_factor(&self, level: f64, initial_level: f64, penetration: f64) -> f64 {
        let normalized = standardized_site_exposure(level, initial_level, penetration);
        if normalized <= 0.0 {
            return 0.0;
        }
        let selection_window = gaussian_selection_window(normalized);
        let half_saturation = self.emergence_low_exposure_half_saturation;
        // Normalisation keeps the configured peak at exactly 1.0. The clamp
        // saturates at one for every x >= 0.5, preserving the original rule
        // throughout that interval.
        let peak_gate = EMERGENCE_DRUG_PEAK / (EMERGENCE_DRUG_PEAK + half_saturation);
        let low_exposure_gate = normalized / (normalized + half_saturation);
        let normalised_gate = (low_exposure_gate / peak_gate).clamp(0.0, 1.0);
        (selection_window * normalised_gate).clamp(0.0, 1.0)
    }
}

#[inline]
fn geometric_trials(seed: u64, probability: f64) -> u64 {
    let probability = probability.clamp(0.0, 1.0);
    if probability >= 1.0 {
        return 1;
    }
    if probability <= 0.0 {
        return u64::MAX;
    }
    let draw = unit_f64(splitmix64(seed));
    let failures = (-draw).ln_1p() / (-probability).ln_1p();
    (failures.floor() as u64).saturating_add(1)
}

#[inline]
fn bernoulli(seed: u64, probability: f64) -> bool {
    let probability = probability.clamp(0.0, 1.0);
    probability > 0.0 && unit_f64(splitmix64(seed)) < probability
}

#[inline]
fn unit_f64(draw: u64) -> f64 {
    (draw >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
}

#[inline]
fn syndrome_compartment_mask(syndrome: usize) -> u32 {
    match syndrome {
        1 | 8 => CarriageCompartment::Genitourinary.bit(),
        2 | 9 => CarriageCompartment::SkinSoftTissue.bit(),
        3 => CarriageCompartment::Respiratory.bit(),
        4 | 6 | 10 => CarriageCompartment::Systemic.bit(),
        5 | 7 => CarriageCompartment::Gut.bit(),
        _ => 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::reference_inputs_for_test;

    // The pinned boundary and positive-path cases require the original settings.
    fn reference_programs() -> (V3ScientificProgram, ResistanceDynamicsProgram) {
        let store = reference_inputs_for_test();
        let science = V3ScientificProgram::from_parameter_store(store);
        let program = ResistanceDynamicsProgram::from_store(store, &science, 1.0);
        (science, program)
    }

    #[test]
    fn hgt_dispatch_distinguishes_zero_and_certain_streams_on_recompile() {
        let (_, mut program) = reference_programs();
        assert!(
            !program.hgt_envelope_paths.is_empty(),
            "reference requires an HGT path"
        );
        program.hgt_envelope_paths.truncate(1);
        for certain in 0..3 {
            let mut p = [0.0; 3];
            p[certain] = 1.0;
            let path = &mut program.hgt_envelope_paths[0];
            path.baseline_probability = p[0];
            path.hospital_correction_probability = p[1];
            path.antibiotic_correction_max_probability = p[2];
            program.prepare_hgt_geometric_sampler(8);
            let (groups, paths) = program.hgt_dispatch();
            assert_eq!(groups.len(), 1);
            assert_eq!(groups[0].end, 1);
            assert_eq!(paths.len(), 1);
            let mut expected = [8; 3];
            expected[certain] = 0;
            for draw in [0, u64::MAX] {
                assert_eq!(paths[0].first_positions(&program, [draw; 3], 8), expected);
            }
        }
    }

    #[test]
    fn compiled_masks_match_scientific_program() {
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        for bacteria in 0..science.bacteria_count() {
            for drug in 0..science.drug_count() {
                let expected = (0..science.mechanism_count()).fold(0u64, |mask, mechanism| {
                    mask | (u64::from(science.mechanism_applies(mechanism, bacteria, drug))
                        << mechanism)
                });
                assert_eq!(program.applicable_mechanisms(bacteria, drug), expected);
            }
        }
    }

    #[test]
    fn compiled_status_masks_match_scientific_program() {
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        for bacteria in 0..science.bacteria_count() {
            assert_eq!(
                program.host_eligible_mask_by_bacteria[bacteria],
                science.host_eligible_mechanism_mask(bacteria),
                "host_eligible mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                program.de_novo_mask_by_bacteria[bacteria],
                science.de_novo_mechanism_mask(bacteria),
                "de_novo mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                program.hgt_recipient_mask_by_bacteria[bacteria],
                science.hgt_recipient_mechanism_mask(bacteria),
                "hgt_recipient mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
        }
    }

    #[test]
    fn governed_v1_community_reversion_law_matches_compiled_same_prestate_probability() {
        // EQ-01 P2 (decision D1): the governing original is the original team's
        // current settings at upstream 775ab76, adopted as a whole. Its community
        // mechanism-reversion multipliers are the global 0.1 (upstream
        // src/config.rs:3467) with explicit A. baumannii 3.0, S. maltophilia 3.0,
        // E. faecium 1.5 and N. gonorrhoeae 0.01 (upstream src/config.rs:7623-7627).
        // The earlier 27 July `ed0243b4` snapshot used global 1.0 and 200 for
        // the first three. Keep those values here to distinguish the snapshots.
        let (_, program) = reference_programs();
        let governed_multiplier = |name: &str| match name {
            "acinetobacter_baumannii" | "stenotrophomonas_maltophilia" => 3.0_f64,
            "enterococcus_faecium" => 1.5_f64,
            "neisseria_gonorrhoeae" => 0.01_f64,
            _ => 0.1_f64,
        };
        let superseded_snapshot_multiplier = |name: &str| match name {
            "acinetobacter_baumannii" | "stenotrophomonas_maltophilia" | "enterococcus_faecium" => {
                200.0_f64
            }
            "neisseria_gonorrhoeae" => 0.01_f64,
            _ => 1.0_f64,
        };

        for (bacteria, &name) in BACTERIA_LIST.iter().enumerate() {
            let expected = governed_multiplier(name);
            assert_eq!(
                program.community_reversion_multiplier_by_bacteria[bacteria].to_bits(),
                expected.to_bits(),
                "governed-v1 community reversion multiplier mismatch for {name}"
            );
        }

        assert_eq!(program.mechanism_count, 46);
        let mut changed_cells = 0_usize;
        let mut decreased_cells = 0_usize;
        for (bacteria, &name) in BACTERIA_LIST.iter().enumerate() {
            let governed = governed_multiplier(name);
            let superseded = superseded_snapshot_multiplier(name);
            for mechanism in 0..program.mechanism_count {
                let base_probability =
                    program.reversion_rate_by_mechanism[mechanism] * program.reversion_multiplier;
                let expected_probability = (base_probability * governed).clamp(0.0, 1.0);
                let superseded_probability = (base_probability * superseded).clamp(0.0, 1.0);
                let actual_probability = program.microbiome_transition_any_probability(
                    bacteria,
                    1_u64 << mechanism,
                    0,
                    false,
                );
                assert_eq!(
                    actual_probability.to_bits(),
                    expected_probability.to_bits(),
                    "same-prestate governed-v1 reversion probability mismatch for {name} x mechanism {mechanism}"
                );
                if expected_probability.to_bits() != superseded_probability.to_bits() {
                    changed_cells += 1;
                    if expected_probability < superseded_probability {
                        decreased_cells += 1;
                    }
                }
            }
        }
        assert_eq!(BACTERIA_LIST.len() * program.mechanism_count, 1_932);
        assert_eq!(changed_cells, 1_886);
        assert_eq!(decreased_cells, changed_cells);
    }

    #[test]
    fn hgt_recipient_masks_match_exact_host_eligibility() {
        use crate::simulation::population::{bacteria_group_mask, mechanism_allowed_group_mask};

        let (science, program) = reference_programs();
        let bacteria_index = |name: &str| {
            BACTERIA_LIST
                .iter()
                .position(|&bacteria| bacteria == name)
                .expect(name)
        };
        let mechanism_index = |mechanism: ResistanceMechanism| {
            ResistanceMechanism::all()
                .iter()
                .position(|&candidate| candidate == mechanism)
                .expect("mechanism should exist")
        };
        let helicobacter_pylori = bacteria_index("helicobacter_pylori");
        let chlamydia_trachomatis = bacteria_index("chlamydia_trachomatis");
        let haemophilus_influenzae = bacteria_index("haemophilus_influenzae");
        let penicillinase = mechanism_index(penicillinase_mechanism());

        // Negative: H. pylori cannot receive ErmB/Cfr/TetM even though the broad
        // bacterial group masks used by the retired derivation include it.
        for mechanism in [
            ResistanceMechanism::TargetSiteErmB,
            ResistanceMechanism::TargetSiteCfr,
            ResistanceMechanism::ProtectionTetM,
        ] {
            let mechanism_idx = mechanism_index(mechanism);
            assert_ne!(
                mechanism_allowed_group_mask(mechanism) & bacteria_group_mask(helicobacter_pylori),
                0,
                "group masks must still allow {mechanism:?} in H. pylori for this test to be load-bearing"
            );
            assert!(!science.mechanism_allows_hgt_receipt(mechanism_idx, helicobacter_pylori));
            assert!(
                !program
                    .hgt_envelope_paths()
                    .iter()
                    .any(
                        |path| path.recipient_bacteria as usize == helicobacter_pylori
                            && path.mechanism as usize == mechanism_idx
                    ),
                "no HGT envelope path may target helicobacter_pylori x {mechanism:?}"
            );
        }

        // Negative: C. trachomatis cannot receive the gram-negative penicillinase
        // even though its group mask (Fastidious) includes it.
        assert_ne!(
            mechanism_allowed_group_mask(penicillinase_mechanism())
                & bacteria_group_mask(chlamydia_trachomatis),
            0,
            "group masks must still allow the penicillinase in C. trachomatis for this test to be load-bearing"
        );
        assert!(!science.mechanism_allows_hgt_receipt(penicillinase, chlamydia_trachomatis));
        assert!(
            !program
                .hgt_envelope_paths()
                .iter()
                .any(
                    |path| path.recipient_bacteria as usize == chlamydia_trachomatis
                        && path.mechanism as usize == penicillinase
                ),
            "no HGT envelope path may target chlamydia_trachomatis x penicillinase"
        );

        // Positive: H. influenzae is host-eligible and the mechanism is transferable.
        assert!(mechanism_is_hgt_transferable(penicillinase_mechanism()));
        assert!(science.mechanism_host_is_eligible(penicillinase, haemophilus_influenzae));
        assert!(science.mechanism_allows_hgt_receipt(penicillinase, haemophilus_influenzae));
        assert!(
            program
                .hgt_envelope_paths()
                .iter()
                .any(
                    |path| path.recipient_bacteria as usize == haemophilus_influenzae
                        && path.mechanism as usize == penicillinase
                ),
            "an HGT envelope path must target haemophilus_influenzae x penicillinase"
        );

        // Every compiled envelope path must be consistent with the canonical masks.
        for path in program.hgt_envelope_paths() {
            let recipient = path.recipient_bacteria as usize;
            let mechanism = path.mechanism as usize;
            assert!(
                science.mechanism_allows_hgt_receipt(mechanism, recipient),
                "envelope path violates the canonical recipient mask: {} x mechanism {mechanism}",
                BACTERIA_LIST[recipient]
            );
        }
    }

    fn penicillinase_mechanism() -> ResistanceMechanism {
        ResistanceMechanism::EnzymeNarrowSpectrumGramNegativePenicillinase
    }

    #[test]
    fn relevant_drug_compilation_counts_only_non_negligible_potency() {
        let just_below = 0.15 - f64::EPSILON;
        let just_above = 0.15 + f64::EPSILON;
        let potency = [0.10, just_below, 0.15, just_above, 0.9, 0.0];
        let masks =
            ResistanceDynamicsProgram::compile_relevant_drugs_by_bacteria(&potency, 1, 6, 0.15);
        assert_eq!(masks.len(), 1);
        assert_eq!(
            masks[0],
            (1 << 2) | (1 << 3) | (1 << 4),
            "potency 0.10, just-below-0.15 and 0.0 must not count; exactly-0.15 and above must count"
        );
    }

    #[test]
    fn compiled_relevant_drugs_match_potency_threshold_on_default_store() {
        let store = parameter_store();
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        let threshold = store.globals.minimal_potency_threshold_for_drug_selection;
        let mut sub_threshold_positive_pairs = 0usize;
        for bacteria in 0..science.bacteria_count() {
            let mut expected = 0u64;
            for drug in 0..science.drug_count() {
                let potency = science.pair_potency()[science.pair_index(bacteria, drug)];
                if potency >= threshold {
                    expected |= 1u64 << drug;
                }
                if potency > 0.0 && potency < threshold {
                    sub_threshold_positive_pairs += 1;
                }
            }
            assert_eq!(
                program.relevant_drugs_by_bacteria[bacteria], expected,
                "relevant-drug mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
        }
        assert!(
            sub_threshold_positive_pairs > 0,
            "the default store must contain 0 < potency < threshold pairs, otherwise the retired potency > 0 rule is indistinguishable"
        );
    }

    /// BL-03R rule-derived fixture discovery: scans the reference store for a
    /// `(bacteria, syndrome, drug0, drug1)` context in which mechanism 0 is
    /// known, host-eligible and de-novo allowed, both drugs penetrate the
    /// syndrome, and each drug's rule unit activity `potency * penetration`
    /// (initial level fixed at 1.0) is at least 0.2, so exposure levels can
    /// place each drug on either side of the protective threshold 0.15 with
    /// standardized site level x <= 10. No hardcoded store values.
    fn protective_penalty_context(
        science: &V3ScientificProgram,
        template: &ResistanceDynamicsProgram,
    ) -> (usize, usize, usize, usize) {
        let syndrome_count = science.syndrome_drug_penetration().len() / science.drug_count();
        for bacteria in 0..science.bacteria_count() {
            if template.known_mechanism_mask & 1 == 0
                || template.host_eligible_mask_by_bacteria[bacteria] & 1 == 0
                || template.de_novo_mask_by_bacteria[bacteria] & 1 == 0
            {
                continue;
            }
            for syndrome in 0..syndrome_count {
                for drug0 in 0..science.drug_count() {
                    if rule_unit_activity(science, bacteria, syndrome, drug0) < 0.2 {
                        continue;
                    }
                    for drug1 in 0..science.drug_count() {
                        if drug1 == drug0
                            || rule_unit_activity(science, bacteria, syndrome, drug1) < 0.2
                        {
                            continue;
                        }
                        return (bacteria, syndrome, drug0, drug1);
                    }
                }
            }
        }
        panic!("no two-drug penetrating >= 0.2 unit-activity context found");
    }

    /// Rule formula with the fixture's fixed initial level 1.0:
    /// `unit_activity = potency * pen`.
    fn rule_unit_activity(
        science: &V3ScientificProgram,
        bacteria: usize,
        syndrome: usize,
        drug: usize,
    ) -> f64 {
        let potency = science.pair_potency()[science.pair_index(bacteria, drug)];
        let penetration =
            science.syndrome_drug_penetration()[syndrome * science.drug_count() + drug];
        potency * penetration
    }

    /// Exposure level reaching `target_activity` under the rule formula
    /// (initial level 1.0): `level = target / (potency * pen)`.
    fn rule_level_for_activity(
        science: &V3ScientificProgram,
        bacteria: usize,
        syndrome: usize,
        drug: usize,
        target_activity: f64,
    ) -> f64 {
        target_activity / rule_unit_activity(science, bacteria, syndrome, drug)
    }

    /// Builds the decisive multi-drug-penalty scenario: mechanism 0 applies
    /// only to `drug0` and emerges with an overwhelming rate, so any non-unit
    /// penalty is the only thing that can block emergence.
    fn penalty_probe_program(
        science: &V3ScientificProgram,
        bacteria: usize,
        drug0: usize,
        drug1: usize,
    ) -> ResistanceDynamicsProgram {
        penalty_probe_program_from(
            ResistanceDynamicsProgram::from_store(reference_inputs_for_test(), science, 1.0),
            science,
            bacteria,
            drug0,
            drug1,
        )
    }

    /// `penalty_probe_program` built on an already compiled program (for
    /// example one compiled from a non-default store).
    fn penalty_probe_program_from(
        mut program: ResistanceDynamicsProgram,
        science: &V3ScientificProgram,
        bacteria: usize,
        drug0: usize,
        drug1: usize,
    ) -> ResistanceDynamicsProgram {
        let drug_count = science.drug_count();
        let mechanism_count = science.mechanism_count();
        for drug in 0..drug_count {
            program.applicable_mechanisms_by_pair[bacteria * drug_count + drug] =
                u64::from(drug == drug0);
        }
        program.applicable_drugs_by_bacteria_mechanism[bacteria * mechanism_count] = 1u64 << drug0;
        program.relevant_drugs_by_bacteria[bacteria] = (1u64 << drug0) | (1u64 << drug1);
        program.emergence_rate_by_bacteria_mechanism[bacteria * mechanism_count] = 1.0e9;
        program.multi_drug_penalty_threshold = 2;
        program.single_drug_inhibition = 0.0;
        program.partial_cross_inhibition = 0.0;
        program.infection_de_novo_multiplier = 1.0;
        program.counterfactual_resistance_multiplier = 1.0;
        program.majority_evolution_probability = 0.0;
        assert!(drug_count >= 2 && mechanism_count >= 1);
        program
    }

    fn penalty_probe_transition(
        program: &ResistanceDynamicsProgram,
        science: &V3ScientificProgram,
        bacteria: usize,
        syndrome: usize,
        drug0: usize,
        drug1: usize,
        second_drug_level: f64,
        second_drug_any_r: f64,
    ) -> ResistanceTransition {
        let drug_count = science.drug_count();
        let mut any_r = vec![0.0; drug_count];
        any_r[drug1] = second_drug_any_r;
        program.infection_transition(
            science,
            &vec![1.0; drug_count],
            bacteria,
            0,
            0,
            1.0,
            syndrome,
            &[
                ResistanceExposure {
                    drug: drug0 as u8,
                    // Rule-derived level: drug 0 sits well inside the
                    // protective window (site-effective activity 0.6).
                    level: rule_level_for_activity(science, bacteria, syndrome, drug0, 0.6),
                },
                ResistanceExposure {
                    drug: drug1 as u8,
                    level: second_drug_level,
                },
            ],
            &any_r,
            0xA17E_5EED,
        )
    }

    #[test]
    fn multi_drug_penalty_ignores_drugs_below_protective_site_activity() {
        let (science, template) = reference_programs();
        let (bacteria, syndrome, drug0, drug1) = protective_penalty_context(&science, &template);
        // Rule-derived levels: drug 1 sits below the inclusive 0.15
        // site-effective-activity threshold (0.075), so it is not a
        // protective combination component and must not create a
        // combination-therapy penalty; emergence through drug 0 is certain.
        let program = penalty_probe_program(&science, bacteria, drug0, drug1);
        let transition = penalty_probe_transition(
            &program,
            &science,
            bacteria,
            syndrome,
            drug0,
            drug1,
            rule_level_for_activity(&science, bacteria, syndrome, drug1, 0.075),
            0.0,
        );
        assert_eq!(transition.any_mask, 0b1);
        // Emergence evaluated the mechanism once and it emerged; the
        // promotion block then enumerates the new minority mechanism once.
        assert_eq!(transition.evaluations, 2);
    }

    #[test]
    fn multi_drug_penalty_applies_with_two_protective_site_components() {
        let (science, template) = reference_programs();
        let (bacteria, syndrome, drug0, drug1) = protective_penalty_context(&science, &template);
        // Both drugs protective (rule-derived activity 0.6 each): mechanism 0
        // covers only drug 0, so the single-drug inhibition (0.0) blocks
        // emergence entirely.
        let program = penalty_probe_program(&science, bacteria, drug0, drug1);
        let transition = penalty_probe_transition(
            &program,
            &science,
            bacteria,
            syndrome,
            drug0,
            drug1,
            rule_level_for_activity(&science, bacteria, syndrome, drug1, 0.6),
            0.0,
        );
        assert_eq!(transition.any_mask, 0);
        assert_eq!(transition.evaluations, 1);
    }

    #[test]
    fn multi_drug_penalty_ignores_inactive_drug_level() {
        let (science, template) = reference_programs();
        let (bacteria, syndrome, drug0, drug1) = protective_penalty_context(&science, &template);
        // Drug 1 has level 0 (inactive): zero site exposure, not protective.
        let program = penalty_probe_program(&science, bacteria, drug0, drug1);
        let transition = penalty_probe_transition(
            &program, &science, bacteria, syndrome, drug0, drug1, 0.0, 0.0,
        );
        assert_eq!(transition.any_mask, 0b1);
        // Emergence fired; the promotion block enumerates the new minority
        // mechanism once more.
        assert_eq!(transition.evaluations, 2);
    }

    #[test]
    fn fully_resisted_drug_is_not_a_protective_combination_component() {
        let (science, template) = reference_programs();
        let (bacteria, syndrome, drug0, drug1) = protective_penalty_context(&science, &template);
        assert!(science.max_resistance_level() > f64::EPSILON);
        // Drug 1's raw site activity would be protective (0.6) but it is
        // fully resisted (any_r = max_resistance_level -> normalized 1 ->
        // site-effective activity exactly zero), so it must not count.
        let program = penalty_probe_program(&science, bacteria, drug0, drug1);
        let transition = penalty_probe_transition(
            &program,
            &science,
            bacteria,
            syndrome,
            drug0,
            drug1,
            rule_level_for_activity(&science, bacteria, syndrome, drug1, 0.6),
            science.max_resistance_level(),
        );
        assert_eq!(
            transition.any_mask, 0b1,
            "a fully resisted drug is not a protective combination component"
        );
    }

    #[test]
    fn de_novo_gate_blocks_host_ineligible_infection_emergence() {
        let (science, template) = reference_programs();
        let (bacteria, syndrome, drug0, drug1) = protective_penalty_context(&science, &template);
        let mut program = penalty_probe_program(&science, bacteria, drug0, drug1);
        program.de_novo_mask_by_bacteria[bacteria] &= !1;
        let transition = penalty_probe_transition(
            &program,
            &science,
            bacteria,
            syndrome,
            drug0,
            drug1,
            rule_level_for_activity(&science, bacteria, syndrome, drug1, 0.075),
            0.0,
        );
        assert_eq!(transition.any_mask, 0);
        assert_eq!(
            transition.evaluations, 0,
            "a mechanism outside the de-novo mask must not even be evaluated"
        );

        program.de_novo_mask_by_bacteria[bacteria] |= 1;
        let transition = penalty_probe_transition(
            &program,
            &science,
            bacteria,
            syndrome,
            drug0,
            drug1,
            rule_level_for_activity(&science, bacteria, syndrome, drug1, 0.075),
            0.0,
        );
        assert_eq!(transition.any_mask, 0b1);
    }

    #[test]
    fn emergence_exposure_factor_tends_to_zero_and_peaks_at_medium_site_level() {
        // Registered, running equivalent of the upstream continuity test
        // (pinned snapshot `61d0b0d0` src/rules/mod.rs:8443-8461). Upstream
        // never registers the test target it lives in, so its copy runs
        // nowhere there - the verified author-side defect this tree must not
        // inherit. Expected values are derived from the revised rule.
        let (_, program) = reference_programs();
        let zero = program.emergence_drug_factor(0.0, 1.0, 0.65);
        let tiny = program.emergence_drug_factor(1.0e-9, 1.0, 1.0);
        let low = program.emergence_drug_factor(0.01, 1.0, 1.0);
        let medium = program.emergence_drug_factor(0.1, 1.0, 1.0);
        let near_peak = program.emergence_drug_factor(0.4999, 1.0, 1.0);
        let peak = program.emergence_drug_factor(0.5, 1.0, 1.0);
        let high = program.emergence_drug_factor(1.0, 1.0, 1.0);
        let distant = program.emergence_drug_factor(10.0, 1.0, 1.0);

        assert_eq!(zero, 0.0);
        assert!(tiny > zero);
        assert!(tiny < low);
        assert!(low < medium);
        assert!(medium < near_peak);
        assert!((peak - 1.0).abs() < 1.0e-12);
        // For every x >= 0.5 the revised rule
        // equals the unmodified Gaussian window, so the distant-exposure
        // value is retained (F(1.0) ~ 0.0535) and the 0.01 floor survives
        // at x = 10.
        assert!((high - 0.053497564287173345).abs() < 1.0e-9);
        assert!(high > zero && high < peak);
        assert!((distant - 0.01).abs() < 1.0e-12);
    }

    #[test]
    fn emergence_drug_factor_pins_the_revised_rule_boundary_values() {
        // Hand-derived from the rule statement (independent derivation,
        // recorded in the BL-03R builder assessment):
        // F(x) = G(x) * clamp(gate(x)/gate(0.5), 0, 1), gate(x) = x/(x+0.05),
        // G(x) = 0.01 + 0.99 * exp(-(x-0.5)^2 / (2*0.2^2)).
        let pin = |value: f64, expected: f64| {
            assert!(
                (value - expected).abs() <= expected.abs() * 1.0e-9 + 1.0e-15,
                "value {value} vs rule-derived {expected}"
            );
        };
        // The pins are derived for H = 0.05, the half-saturation the
        // program compiles from the adopted store.
        let (_, program) = reference_programs();
        assert_eq!(
            program.emergence_low_exposure_half_saturation.to_bits(),
            0.05f64.to_bits()
        );
        pin(
            program.emergence_drug_factor(1.0e-9, 1.0, 1.0),
            1.1769464027407164e-9,
        );
        pin(
            program.emergence_drug_factor(0.01, 1.0, 1.0),
            0.01085839785767479,
        );
        pin(
            program.emergence_drug_factor(0.1, 1.0, 1.0),
            0.1055867489631141,
        );
        pin(
            program.emergence_drug_factor(0.4999, 1.0, 1.0),
            0.99998169112769,
        );
        // F(0.5) = 1.0 exactly: the normalised gate is exactly one and the
        // window is exactly one at the peak.
        assert_eq!(
            program.emergence_drug_factor(0.5, 1.0, 1.0).to_bits(),
            1.0f64.to_bits()
        );
        // Identity-region pins: F(1.0) equals the unmodified window and
        // F(10) is the 0.01 distant-exposure floor exactly.
        pin(
            program.emergence_drug_factor(1.0, 1.0, 1.0),
            0.053497564287173345,
        );
        assert_eq!(
            program.emergence_drug_factor(10.0, 1.0, 1.0).to_bits(),
            0.01f64.to_bits()
        );
        // Divergence magnitude at x = 0.01: exactly the gate ratio 60/11
        // (~5.45x below the superseded window value).
        let gaussian_at_001 = 0.05922762467822613;
        let ratio = gaussian_at_001 / program.emergence_drug_factor(0.01, 1.0, 1.0);
        assert!((ratio - 60.0 / 11.0).abs() < 1.0e-9);
    }

    #[test]
    fn emergence_drug_factor_is_zero_without_effective_site_exposure() {
        // Zero-edge fixtures retained from the superseded BL-03 repair: the
        // 0.01 distant-exposure baseline belongs to positive site exposure
        // only, so a drug that does not reach the site (zero penetration, no
        // raw level, no normalization level, or a non-positive level) has
        // exactly zero selection pressure - not the window value at x = 0
        // (0.01 + 0.99 * exp(-3.125) = 0.0535...).
        let (_, program) = reference_programs();
        assert_eq!(
            program.emergence_drug_factor(1.0, 1.0, 0.0).to_bits(),
            0.0f64.to_bits(),
            "zero syndrome penetration must yield exactly zero selection"
        );
        assert_eq!(
            program.emergence_drug_factor(0.0, 1.0, 0.65).to_bits(),
            0.0f64.to_bits(),
            "zero raw level must yield exactly zero selection"
        );
        assert_eq!(
            program.emergence_drug_factor(1.0, 0.0, 0.65).to_bits(),
            0.0f64.to_bits(),
            "zero normalization level must yield exactly zero selection"
        );
        assert_eq!(
            program.emergence_drug_factor(-1.0, 1.0, 0.65).to_bits(),
            0.0f64.to_bits(),
            "a non-positive level has x = 0 under the rule, not a clamped window value"
        );
    }

    #[test]
    fn emergence_drug_factor_identity_region_matches_the_unmodified_window_bits() {
        // C-1 regression pin: for every x >= 0.5 the revised factor is
        // bit-identical to the unmodified Gaussian selection window.
        let expected_gaussian = |x: f64| {
            let exponent = -((x - EMERGENCE_DRUG_PEAK).powi(2))
                / (2.0 * EMERGENCE_DRUG_SIGMA * EMERGENCE_DRUG_SIGMA);
            (EMERGENCE_DRUG_BASELINE + (1.0 - EMERGENCE_DRUG_BASELINE) * exponent.exp())
                .clamp(0.0, 1.0)
        };
        let (_, program) = reference_programs();
        for x in [0.5, 0.6, 0.65, 0.7, 1.0, 2.0, 3.3, 5.0, 10.0] {
            assert_eq!(
                program.emergence_drug_factor(x, 1.0, 1.0).to_bits(),
                expected_gaussian(x).to_bits(),
                "identity region broken at x = {x}"
            );
        }
    }

    #[test]
    fn emergence_drug_factor_divergence_is_confined_below_half_saturation_peak() {
        // On 0 < x < 0.5 the revised factor is the window scaled by the
        // normalised gate; above the peak the two rules coincide.
        let expected_gaussian = |x: f64| {
            let exponent = -((x - EMERGENCE_DRUG_PEAK).powi(2))
                / (2.0 * EMERGENCE_DRUG_SIGMA * EMERGENCE_DRUG_SIGMA);
            (EMERGENCE_DRUG_BASELINE + (1.0 - EMERGENCE_DRUG_BASELINE) * exponent.exp())
                .clamp(0.0, 1.0)
        };
        let (_, program) = reference_programs();
        let half_saturation = program.emergence_low_exposure_half_saturation;
        let peak_gate = EMERGENCE_DRUG_PEAK / (EMERGENCE_DRUG_PEAK + half_saturation);
        for x in [0.01, 0.05, 0.1, 0.25, 0.4, 0.4999] {
            let gate = x / (x + half_saturation);
            let expected = expected_gaussian(x) * (gate / peak_gate).clamp(0.0, 1.0);
            let value = program.emergence_drug_factor(x, 1.0, 1.0);
            assert!(
                (value - expected).abs() <= expected.abs() * 1.0e-12 + 1.0e-15,
                "x = {x}: value {value} vs rule-derived {expected}"
            );
            assert!(
                value < expected_gaussian(x),
                "x = {x} must be gated below the window"
            );
        }
    }

    fn default_drug_index(name: &str) -> usize {
        DRUG_SHORT_NAMES
            .iter()
            .position(|&candidate| candidate == name)
            .unwrap_or_else(|| panic!("{name} must exist in the default store"))
    }

    #[test]
    fn protective_counting_threshold_is_inclusive() {
        // Rule E2 boundary: `>= 0.15` is inclusive; one ulp below does not
        // count; a fully resisted drug has exactly zero remaining activity.
        let (_, program) = reference_programs();
        let threshold = program.protective_combination_minimum_site_effective_activity;
        assert_eq!(threshold.to_bits(), 0.15f64.to_bits());
        assert!(program.is_protective_site_active_drug(threshold));
        let one_ulp_below = f64::from_bits(threshold.to_bits() - 1);
        assert!(!program.is_protective_site_active_drug(one_ulp_below));
        assert!(!program.is_protective_site_active_drug(0.0));
    }

    #[test]
    fn local_selection_threshold_is_inclusive() {
        // Rule E3 boundary: `>= 0.05` is inclusive; one ulp below does not
        // pass; zero site pressure never passes.
        let (_, program) = reference_programs();
        let threshold = program.local_selection_minimum_site_activity;
        assert_eq!(threshold.to_bits(), 0.05f64.to_bits());
        assert!(program.has_local_site_selection_pressure(threshold));
        let one_ulp_below = f64::from_bits(threshold.to_bits() - 1);
        assert!(!program.has_local_site_selection_pressure(one_ulp_below));
        assert!(!program.has_local_site_selection_pressure(0.0));
    }

    #[test]
    fn site_effective_activity_excludes_resisted_and_zero_penetration_drugs() {
        let (science, template) = reference_programs();
        let (bacteria, syndrome, drug0, _drug1) = protective_penalty_context(&science, &template);
        let initial = vec![1.0; science.drug_count()];
        let level = rule_level_for_activity(&science, bacteria, syndrome, drug0, 0.6);
        let mut any_r = vec![0.0; science.drug_count()];
        any_r[drug0] = science.max_resistance_level();
        assert_eq!(
            template.protective_site_active_drug_mask(
                &science,
                bacteria,
                syndrome,
                &initial,
                [(drug0, level)].into_iter(),
                &any_r,
            ),
            0,
            "a fully resisted drug is not a protective combination component"
        );
        any_r[drug0] = 0.0;
        assert_ne!(
            template.protective_site_active_drug_mask(
                &science,
                bacteria,
                syndrome,
                &initial,
                [(drug0, level)].into_iter(),
                &any_r,
            ),
            0,
            "an unresisted protective-level drug counts"
        );
        // Zero-penetration store fact: daptomycin at the respiratory site.
        let daptomycin = default_drug_index("daptomycin");
        let respiratory = 3usize;
        assert_eq!(
            science.syndrome_drug_penetration()[respiratory * science.drug_count() + daptomycin]
                .to_bits(),
            0.0f64.to_bits()
        );
        assert_eq!(
            template.protective_site_active_drug_mask(
                &science,
                bacteria,
                respiratory,
                &initial,
                [(daptomycin, 1.0e9)].into_iter(),
                &any_r,
            ),
            0,
            "a zero-penetration drug has zero site exposure and is never protective"
        );
    }

    #[test]
    fn protective_counting_boundary_flips_the_penalty_through_the_transition() {
        let (science, template) = reference_programs();
        let (bacteria, syndrome, drug0, drug1) = protective_penalty_context(&science, &template);
        let program = penalty_probe_program(&science, bacteria, drug0, drug1);
        let threshold = program.protective_combination_minimum_site_effective_activity;
        // Rule-formula activity at a level (initial level 1.0), matching the
        // rule's arithmetic shape: potency * (level * pen).
        let activity_at = |level: f64| {
            let potency = science.pair_potency()[science.pair_index(bacteria, drug1)];
            let pen = science.syndrome_drug_penetration()[syndrome * science.drug_count() + drug1];
            potency * (level * pen)
        };
        // Smallest level whose rule-formula activity reaches the inclusive
        // threshold: a boundary solver over the rule formula (monotone in
        // level), not a copy of implementation output.
        let mut level = rule_level_for_activity(&science, bacteria, syndrome, drug1, threshold);
        let mut steps = 0;
        while activity_at(level) < threshold {
            level = f64::from_bits(level.to_bits() + 1);
            steps += 1;
            assert!(steps <= 16, "boundary walk exceeded a few ulps");
        }
        let at = penalty_probe_transition(
            &program, &science, bacteria, syndrome, drug0, drug1, level, 0.0,
        );
        assert_eq!(
            at.any_mask, 0,
            "at exactly the inclusive threshold the drug counts protectively and the penalty applies"
        );
        let below_level = f64::from_bits(level.to_bits() - 1);
        assert!(activity_at(below_level) < threshold);
        let below = penalty_probe_transition(
            &program,
            &science,
            bacteria,
            syndrome,
            drug0,
            drug1,
            below_level,
            0.0,
        );
        assert_eq!(
            below.any_mask, 0b1,
            "one ulp below the threshold the drug no longer counts and the penalty lifts"
        );
    }

    #[test]
    fn promotion_selection_gate_boundary_is_inclusive_through_the_transition() {
        let (science, template) = reference_programs();
        let (bacteria, syndrome, drug0, drug1) = protective_penalty_context(&science, &template);
        let mut program = penalty_probe_program(&science, bacteria, drug0, drug1);
        program.emergence_rate_by_bacteria_mechanism[bacteria * science.mechanism_count()] = 0.0;
        program.majority_evolution_probability = 1.0;
        let gate = program.local_selection_minimum_site_activity;
        let activity_at = |level: f64| {
            let potency = science.pair_potency()[science.pair_index(bacteria, drug0)];
            let pen = science.syndrome_drug_penetration()[syndrome * science.drug_count() + drug0];
            potency * (level * pen)
        };
        let mut level = rule_level_for_activity(&science, bacteria, syndrome, drug0, gate);
        let mut steps = 0;
        while activity_at(level) < gate {
            level = f64::from_bits(level.to_bits() + 1);
            steps += 1;
            assert!(steps <= 16, "boundary walk exceeded a few ulps");
        }
        let at = program.infection_transition(
            &science,
            &vec![1.0; science.drug_count()],
            bacteria,
            1,
            0,
            1.0,
            syndrome,
            &[ResistanceExposure {
                drug: drug0 as u8,
                level,
            }],
            &vec![0.0; science.drug_count()],
            0xA17E_5EED,
        );
        assert_eq!(
            at.majority_mask, 1,
            "at the inclusive gate the mechanism promotes"
        );
        assert_eq!(at.evaluations, 1);
        let below_level = f64::from_bits(level.to_bits() - 1);
        assert!(activity_at(below_level) < gate);
        let below = program.infection_transition(
            &science,
            &vec![1.0; science.drug_count()],
            bacteria,
            1,
            0,
            1.0,
            syndrome,
            &[ResistanceExposure {
                drug: drug0 as u8,
                level: below_level,
            }],
            &vec![0.0; science.drug_count()],
            0xA17E_5EED,
        );
        assert_eq!(
            below.majority_mask, 0,
            "one ulp below the gate no promotion fires"
        );
        assert_eq!(below.evaluations, 0);
    }

    #[test]
    fn reversion_blocking_gate_boundary_is_inclusive_through_the_production_mask() {
        let (science, template) = reference_programs();
        let (bacteria, syndrome, drug0, _drug1) = protective_penalty_context(&science, &template);
        let mut program = template;
        let drug_count = science.drug_count();
        let mechanism_count = science.mechanism_count();
        for drug in 0..drug_count {
            program.applicable_mechanisms_by_pair[bacteria * drug_count + drug] =
                u64::from(drug == drug0);
        }
        program.applicable_drugs_by_bacteria_mechanism[bacteria * mechanism_count] = 1u64 << drug0;
        program.force_single_infection_reversion_for_test(0);
        let gate = program.local_selection_minimum_site_activity;
        let activity_at = |level: f64| {
            let potency = science.pair_potency()[science.pair_index(bacteria, drug0)];
            let pen = science.syndrome_drug_penetration()[syndrome * science.drug_count() + drug0];
            potency * (level * pen)
        };
        let mut level = rule_level_for_activity(&science, bacteria, syndrome, drug0, gate);
        let mut steps = 0;
        while activity_at(level) < gate {
            level = f64::from_bits(level.to_bits() + 1);
            steps += 1;
            assert!(steps <= 16, "boundary walk exceeded a few ulps");
        }
        let initial = vec![1.0; drug_count];
        let mask_at = site_pressure_drug_mask(
            &program,
            &science,
            bacteria,
            syndrome,
            &initial,
            [(drug0, level)].into_iter(),
        );
        assert_eq!(
            mask_at,
            1u64 << drug0,
            "the gate-passing drug enters the mask"
        );
        let at = program.infection_reversion_transition(bacteria, 1, 1, mask_at, true, 0xC0AC_29B7);
        assert_eq!(
            at.majority_mask, 1,
            "site pressure at the inclusive gate blocks reversion"
        );
        let below_level = f64::from_bits(level.to_bits() - 1);
        assert!(activity_at(below_level) < gate);
        let mask_below = site_pressure_drug_mask(
            &program,
            &science,
            bacteria,
            syndrome,
            &initial,
            [(drug0, below_level)].into_iter(),
        );
        assert_eq!(
            mask_below, 0,
            "one ulp below the gate the drug leaves the mask"
        );
        let below =
            program.infection_reversion_transition(bacteria, 1, 1, mask_below, true, 0xC0AC_29B7);
        assert_eq!(
            below.majority_mask, 0,
            "sub-gate pressure does not block reversion"
        );
    }

    #[test]
    fn microbiome_binary_trigger_ignores_site_penetration_but_infection_does_not() {
        // Preserved-behaviour probe (BL-03R): the microbiome pathway keeps the
        // raw positive-level binary trigger, while the infection-side
        // selection gates require genuine site pressure.
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        let drug_count = science.drug_count();
        let daptomycin = default_drug_index("daptomycin");
        let respiratory = 3usize;
        assert_eq!(
            science.syndrome_drug_penetration()[respiratory * drug_count + daptomycin].to_bits(),
            0.0f64.to_bits()
        );
        let staph = BACTERIA_LIST
            .iter()
            .position(|&name| name == "staphylococcus_aureus")
            .expect("S. aureus must exist");
        // Infection side: zero-penetration exposure exerts no site pressure.
        assert_eq!(
            site_pressure_drug_mask(
                &program,
                &science,
                staph,
                respiratory,
                &vec![1.0; drug_count],
                [(daptomycin, 1.0e9)].into_iter(),
            ),
            0
        );
        // Microbiome side: the same raw-active drug still selects its
        // applicable mechanisms (binary trigger preserved).
        assert!(
            program.microbiome_transition_any_probability_for_test(
                staph,
                0,
                1u64 << daptomycin,
                true
            ) > 0.0,
            "the microbiome binary trigger must still fire on raw positive level"
        );
    }

    #[test]
    fn production_respiratory_daptomycin_boundary_is_reachable_and_neutral() {
        let store = parameter_store();
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        let drug_count = science.drug_count();
        let mechanism_count = science.mechanism_count();
        let staph = BACTERIA_LIST
            .iter()
            .position(|&name| name == "staphylococcus_aureus")
            .expect("S. aureus must exist");
        let daptomycin = default_drug_index("daptomycin");
        let mprf = ResistanceMechanism::all()
            .iter()
            .position(|&candidate| candidate == ResistanceMechanism::MutationMprF)
            .expect("MprF must exist");
        let respiratory = 3usize;
        let skin = 2usize;

        // Production reachability preconditions re-checked against the
        // compiled program (zero-site boundary reachability chain).
        assert_eq!(
            science.syndrome_drug_penetration()[respiratory * drug_count + daptomycin].to_bits(),
            0.0f64.to_bits()
        );
        assert!(science.syndrome_drug_penetration()[skin * drug_count + daptomycin] > 0.0);
        let threshold = store.globals.minimal_potency_threshold_for_drug_selection;
        assert!(science.pair_potency()[science.pair_index(staph, daptomycin)] >= threshold);
        assert!(program.relevant_drugs_by_bacteria[staph] & (1u64 << daptomycin) != 0);
        assert!(science.mechanism_applies(mprf, staph, daptomycin));
        assert!(science.mechanism_allows_de_novo(mprf, staph));
        assert!(program.emergence_rate_by_bacteria_mechanism[staph * mechanism_count + mprf] > 0.0);

        let initial_levels: Vec<f64> = (0..drug_count)
            .map(|drug| store.drug.initial_level(drug))
            .collect();
        let max_level = science.bacteria_max_level()[staph];
        let exposures = [ResistanceExposure {
            drug: daptomycin as u8,
            level: initial_levels[daptomycin],
        }];
        let mut skin_changes = 0u64;
        for seed in 0..50_000u64 {
            let respiratory_transition = program.infection_transition(
                &science,
                &initial_levels,
                staph,
                0,
                0,
                max_level,
                respiratory,
                &exposures,
                &vec![0.0; drug_count],
                seed,
            );
            assert_eq!(
                respiratory_transition.any_mask, 0,
                "zero effective site exposure must neutralize every candidate mechanism for every seed"
            );
            let skin_transition = program.infection_transition(
                &science,
                &initial_levels,
                staph,
                0,
                0,
                max_level,
                skin,
                &exposures,
                &vec![0.0; drug_count],
                seed,
            );
            skin_changes += skin_transition.changes;
        }
        assert!(
            skin_changes > 0,
            "the same exposure at a penetrating site must still drive emergence through the real production program"
        );
    }

    #[test]
    fn de_novo_gate_blocks_host_ineligible_microbiome_emergence() {
        let science = V3ScientificProgram::from_default_store();
        let mut program = ResistanceDynamicsProgram::from_default_store(&science);
        program.applicable_mechanisms_by_pair[0] = 0b1;
        program.applicable_drugs_by_bacteria_mechanism[0] = 0b1;
        program.microbiome_emergence_probability_by_mechanism[0] = 1.0;
        program.de_novo_mask_by_bacteria[0] = 0;

        let transition = program.scheduled_microbiome_transition(0, 0, 0b1, true, 0xC0AC_29B7);
        assert_eq!(transition.any_mask, 0);
        assert_eq!(transition.evaluations, 0);
        assert_eq!(
            program.schedule_microbiome_transition_on_or_after(0, 0, 0b1, true, 7, 0xC0AC_29B7),
            u32::MAX
        );

        program.de_novo_mask_by_bacteria[0] = 0b1;
        let transition = program.scheduled_microbiome_transition(0, 0, 0b1, true, 0xC0AC_29B7);
        assert_eq!(transition.any_mask, 0b1);
    }

    #[test]
    fn microbiome_scheduler_never_backdates_out_of_domain_draw() {
        let science = V3ScientificProgram::from_default_store();
        let mut program = ResistanceDynamicsProgram::from_default_store(&science);
        program.reversion_rate_by_mechanism.fill(0.0);
        program.reversion_multiplier = 1.0;
        program.reversion_rate_by_mechanism[0] = 0.5;

        let probability = program.microbiome_transition_any_probability(0, 1, 0, true);
        assert_eq!(probability.to_bits(), 0.5f64.to_bits());
        let one_trial_seed = (0..10_000u64)
            .find(|&seed| geometric_trials(seed, probability) == 1)
            .expect("fixture requires a one-trial geometric draw");
        let multi_trial_seed = (0..10_000u64)
            .find(|&seed| geometric_trials(seed, probability) >= 2)
            .expect("fixture requires a multi-trial geometric draw");
        let last_schedulable_day = u64::from(u32::MAX - 1);

        assert_eq!(
            program.schedule_microbiome_transition_on_or_after(
                0,
                1,
                0,
                true,
                last_schedulable_day,
                one_trial_seed,
            ),
            u32::MAX - 1,
            "a genuinely sampled final-day event remains schedulable"
        );
        assert_eq!(
            program.schedule_microbiome_transition_on_or_after(
                0,
                1,
                0,
                true,
                last_schedulable_day,
                multi_trial_seed,
            ),
            u32::MAX,
            "a sampled event beyond the day domain must be unscheduled, not backdated"
        );
        assert_eq!(
            program.schedule_microbiome_transition_on_or_after(
                0,
                1,
                0,
                true,
                u64::from(u32::MAX),
                one_trial_seed,
            ),
            u32::MAX,
            "a first day outside the schedulable domain must be unscheduled"
        );
        assert_eq!(
            program.schedule_microbiome_transition_on_or_after(
                0,
                1,
                0,
                true,
                u64::MAX,
                multi_trial_seed,
            ),
            u32::MAX,
            "saturating u64 overflow must remain unscheduled"
        );

        program.reversion_rate_by_mechanism[0] = 0.0;
        assert_eq!(
            program.schedule_microbiome_transition_on_or_after(0, 1, 0, true, 7, one_trial_seed,),
            u32::MAX,
            "zero transition probability remains unscheduled"
        );
    }

    #[test]
    fn compiled_resistance_controls_match_configured_inputs() {
        let store = parameter_store();
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        let rule = program
            .mdr_tb_multidrug_bonus_rule()
            .expect("MDR-TB on roster");
        for (value, key) in [
            (program.hgt_multiplier, RUN_PATHWAY_HGT_MULTIPLIER_KEY),
            (
                program.reversion_multiplier,
                RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY,
            ),
            (
                program.infection_de_novo_multiplier,
                RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY,
            ),
            (rule.synergy_multiplier(), MDR_TB_SYNERGY_MULTIPLIER_KEY),
            (
                rule.background_effectiveness(),
                MDR_TB_BACKGROUND_EFFECTIVENESS_KEY,
            ),
            (
                rule.component_activity_threshold(),
                COMBINATION_MINIMUM_SITE_EFFECTIVE_ACTIVITY_KEY,
            ),
            (
                program.drug_assisted_carriage_clearance_probability(),
                DRUG_ASSISTED_CARRIAGE_CLEARANCE_PROBABILITY_KEY,
            ),
        ] {
            assert_eq!(
                value.to_bits(),
                store.required_numeric(key).to_bits(),
                "{key}"
            );
        }
        assert_eq!(
            rule.minimum_qualifying_drugs(),
            store.required_numeric(MDR_TB_SYNERGY_THRESHOLD_KEY) as usize
        );
        if store.required_numeric(RUN_PATHWAY_HGT_MULTIPLIER_KEY) == 0.0 {
            assert!(program.hgt_envelope_paths().is_empty());
        }
        let globals = &store.globals;
        assert_eq!(
            program.emergence_low_exposure_half_saturation.to_bits(),
            globals
                .resistance_emergence_low_exposure_half_saturation
                .to_bits()
        );
        assert_eq!(
            program
                .protective_combination_minimum_site_effective_activity
                .to_bits(),
            globals
                .resistance_combination_minimum_site_effective_activity
                .to_bits()
        );
        assert_eq!(
            program.local_selection_minimum_site_activity.to_bits(),
            globals
                .resistance_local_selection_minimum_site_activity
                .to_bits()
        );
        assert_eq!(
            program.community_reversion_multiplier_by_bacteria,
            store.bacteria.community_mechanism_reversion_multiplier
        );
    }

    #[test]
    fn compiled_daily_mechanism_probabilities_match_current_science() {
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        for bacteria in 0..science.bacteria_count() {
            for mechanism in 0..science.mechanism_count() {
                let index = bacteria * science.mechanism_count() + mechanism;
                let expected = (program.emergence_rate_by_bacteria_mechanism[index]
                    * program.counterfactual_resistance_multiplier)
                    .clamp(0.0, 1.0);
                assert_eq!(
                    program
                        .microbiome_emergence_probability(bacteria, mechanism)
                        .to_bits(),
                    expected.to_bits()
                );
            }
        }
        assert_eq!(
            program.majority_evolution_probability.to_bits(),
            parameter_store()
                .required_numeric("majority_r_evolution_rate_per_day_when_drug_present")
                .clamp(0.0, 1.0)
                .to_bits()
        );
    }

    #[test]
    fn pneumococcal_pbp_penicillin_respiratory_emergence_precision_is_pinned() {
        // Qualified v1 `2c59d16c` / tree `e0be061d`, source blob
        // `0e65e7d7577125596a5f03405f2f94fa7b47706b`, narrows the Gaussian
        // exponent to f32 before `fast_math::exp` (rules/mod.rs:5632-5648,
        // 6790-6799). The v1 constants below bind locked fast-math 0.1.1 under
        // the Gate-compatible x86_64 Linux build contract; v3 retains precise f64.
        // EQ-01 P2 adopts the original team's current 775ab76 emergence rate
        // 1e-7 (upstream src/config.rs
        // `bacteria_streptococcus_pneumoniae_mechanism_mutation_pbp_mosaic_emergence_rate`,
        // formerly 5e-7); the two probability pins below are that rate times the
        // unchanged factor pins, in the production multiplication order.
        const V1_H2C59_FAST_MATH_FACTOR_BITS: u64 = 0x3fe8_4379_dae1_47ae;
        const V3_PRECISE_F64_FACTOR_BITS: u64 = 0x3fe8_3bba_c465_f1bc;
        const V1_H2C59_PNEUMOCOCCAL_MAX_LOAD_PROBABILITY_BITS: u64 = 0x3ea9_7134_6435_b497;
        const V3_PRECISE_F64_PNEUMOCOCCAL_MAX_LOAD_PROBABILITY_BITS: u64 = 0x3ea9_6914_f920_6e58;
        const RESPIRATORY_SYNDROME: usize = 3;

        let store = crate::config::reference_inputs_for_test();
        let science = V3ScientificProgram::from_parameter_store(store);
        let program = ResistanceDynamicsProgram::from_store(store, &science, 1.0);
        let bacteria = BACTERIA_LIST
            .iter()
            .position(|&name| name == "streptococcus_pneumoniae")
            .expect("pneumococcus must exist");
        let mechanism = ResistanceMechanism::all()
            .iter()
            .position(|&candidate| candidate == ResistanceMechanism::MutationPbpMosaic)
            .expect("PBP mosaic must exist");
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "penicillin_g")
            .expect("penicillin G must exist");

        assert!(science.mechanism_allows_de_novo(mechanism, bacteria));
        assert!(science.mechanism_applies(mechanism, bacteria, drug));
        assert_eq!(
            program.emergence_rate_by_bacteria_mechanism
                [bacteria * science.mechanism_count() + mechanism]
                .to_bits(),
            0.000_000_1f64.to_bits()
        );
        assert_eq!(
            program.infection_de_novo_multiplier.to_bits(),
            1.0f64.to_bits()
        );
        assert_eq!(
            program.counterfactual_resistance_multiplier.to_bits(),
            1.0f64.to_bits()
        );

        let initial_level = store.drug.initial_level(drug);
        let penetration =
            science.syndrome_drug_penetration()[RESPIRATORY_SYNDROME * science.drug_count() + drug];
        assert_eq!(initial_level.to_bits(), 10.0f64.to_bits());
        assert_eq!(penetration.to_bits(), 0.65f64.to_bits());
        assert_eq!(
            program.bacteria_level_multiplier.to_bits(),
            9.0f64.to_bits()
        );
        assert_eq!(program.multi_drug_penalty_threshold, 2);

        let v3_factor = program.emergence_drug_factor(initial_level, initial_level, penetration);
        let normalized = (initial_level * penetration / initial_level).clamp(0.0, 10.0);
        let exponent = -((normalized - 0.5f64).powi(2)) / (2.0 * 0.2f64 * 0.2f64);
        let v1_factor = (0.01 + 0.99 * fast_math::exp(exponent as f32) as f64).clamp(0.0, 1.0);
        let maximum_level = science.bacteria_max_level()[bacteria];
        assert_eq!(maximum_level.to_bits(), 5.0f64.to_bits());
        let level_factor = bacteria_level_factor(
            maximum_level,
            maximum_level,
            program.bacteria_level_multiplier,
        );
        assert_eq!(level_factor.to_bits(), 9.0f64.to_bits());
        let index = bacteria * science.mechanism_count() + mechanism;
        let exposures = [ResistanceExposure {
            drug: u8::try_from(drug).expect("drug index must fit the production exposure ABI"),
            level: initial_level,
        }];
        // BL-03R: the penalty-counting mirror uses the revised protective
        // predicate (site-effective activity after pre-existing resistance;
        // this pinned exposure has no resistance). Whether the single drug
        // reaches the 0.15 threshold or not, one counted drug can never meet
        // the >= 2 penalty threshold, so the pinned neutral penalty and the
        // pinned probability bits below are unchanged.
        let potency = science.pair_potency()[science.pair_index(bacteria, drug)];
        let site_effective_activity = potency * normalized;
        let drug_counts_protectively = usize::from(
            site_effective_activity
                >= program.protective_combination_minimum_site_effective_activity,
        );
        let active_drugs = active_drug_mask(&exposures);
        let applicable_covers_drug =
            program.applicable_drugs_by_bacteria_mechanism[index] & active_drugs != 0;
        let active_relevant_count = drug_counts_protectively;
        let affected_count = usize::from(applicable_covers_drug) * drug_counts_protectively;
        assert!(active_relevant_count <= 1);
        assert_eq!(affected_count, active_relevant_count);
        let neutral_single_drug_penalty = if active_relevant_count
            >= program.multi_drug_penalty_threshold
            && affected_count < active_relevant_count
        {
            if affected_count <= 1 {
                program.single_drug_inhibition
            } else {
                program.partial_cross_inhibition
            }
        } else {
            1.0
        };
        assert_eq!(neutral_single_drug_penalty.to_bits(), 1.0f64.to_bits());

        // The full transition exposes no probability helper, so mirror its
        // inline multiplication order here after calling both production
        // factor helpers and pinning every coefficient above.
        let v1_probability = program.emergence_rate_by_bacteria_mechanism[index]
            * program.infection_de_novo_multiplier
            * program.counterfactual_resistance_multiplier
            * (1.0 + level_factor)
            * v1_factor
            * neutral_single_drug_penalty;
        let v3_probability = program.emergence_rate_by_bacteria_mechanism[index]
            * program.infection_de_novo_multiplier
            * program.counterfactual_resistance_multiplier
            * (1.0 + level_factor)
            * v3_factor
            * neutral_single_drug_penalty;

        #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
        {
            assert_eq!(v1_factor.to_bits(), V1_H2C59_FAST_MATH_FACTOR_BITS);
            assert_eq!(v3_factor.to_bits(), V3_PRECISE_F64_FACTOR_BITS);
            assert_eq!(
                v1_probability.to_bits(),
                V1_H2C59_PNEUMOCOCCAL_MAX_LOAD_PROBABILITY_BITS
            );
            assert_eq!(
                v3_probability.to_bits(),
                V3_PRECISE_F64_PNEUMOCOCCAL_MAX_LOAD_PROBABILITY_BITS
            );
        }
        assert!(
            v1_factor > v3_factor,
            "the qualified-H2c59 narrowing is higher at this point, opposite the Gate4 v3 excess"
        );
    }

    #[test]
    fn majority_promotion_evaluates_each_mechanism_once_per_day() {
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        let (bacteria, mechanism, drugs) = (0..science.bacteria_count())
            .find_map(|bacteria| {
                (0..science.mechanism_count()).find_map(|mechanism| {
                    let drugs = program.applicable_drugs_by_bacteria_mechanism
                        [bacteria * science.mechanism_count() + mechanism];
                    (drugs.count_ones() >= 2).then_some((bacteria, mechanism, drugs))
                })
            })
            .expect("at least one mechanism should be selected by multiple drugs");
        // BL-03R: rule-derived uniform level so every applicable drug
        // clears the selection gate (`potency * x >= 0.05`) at syndrome 0
        // (initial level 1.0), preserving the once-per-day evaluation
        // intent of this test under the revised rule.
        let units = (0..science.drug_count())
            .filter(|&drug| drugs & (1u64 << drug) != 0)
            .map(|drug| rule_unit_activity(&science, bacteria, 0, drug))
            .collect::<Vec<_>>();
        let weakest_unit = units.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(
            weakest_unit.is_finite() && weakest_unit >= 0.005,
            "fixture needs gate-reachable drugs"
        );
        let exposures = (0..science.drug_count())
            .filter(|&drug| drugs & (1u64 << drug) != 0)
            .map(|drug| ResistanceExposure {
                drug: drug as u8,
                level: (program.local_selection_minimum_site_activity * 2.0) / weakest_unit,
            })
            .collect::<Vec<_>>();
        let transition = program.infection_transition(
            &science,
            &vec![1.0; science.drug_count()],
            bacteria,
            1u64 << mechanism,
            0,
            0.0,
            0,
            &exposures,
            &vec![0.0; science.drug_count()],
            0xA17E_5EED,
        );
        assert_eq!(transition.evaluations, 1);
    }

    #[test]
    fn systemic_infection_preserves_carriage_compartment_for_hgt() {
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        let bacteria = 0;
        let base = carriage_compartment_mask(bacteria);
        let mask = program.presence_compartment_mask(bacteria, false, Some(4));
        assert_ne!(mask & CarriageCompartment::Systemic.bit(), 0);
        assert_ne!(mask & base, 0);
    }

    #[test]
    fn infection_transition_never_promotes_absent_mechanisms() {
        let science = V3ScientificProgram::from_default_store();
        let program = ResistanceDynamicsProgram::from_default_store(&science);
        let transition = program.infection_transition(
            &science,
            &vec![1.0; science.drug_count()],
            0,
            0,
            u64::MAX,
            1.0,
            1,
            &[],
            &vec![0.0; science.drug_count()],
            7,
        );
        assert_eq!(transition.any_mask, 0);
        assert_eq!(transition.majority_mask, 0);
    }

    #[test]
    fn infection_promotion_and_reversion_follow_official_d16_d18_order() {
        let science = V3ScientificProgram::from_default_store();
        let mut program = ResistanceDynamicsProgram::from_default_store(&science);
        let bacteria = 0usize;
        let drug = 0usize;
        let selected = 0usize;
        let unrelated = 1usize;
        let selected_bit = 1u64 << selected;
        let unrelated_bit = 1u64 << unrelated;
        let any_mask = selected_bit | unrelated_bit;

        program.applicable_mechanisms_by_pair[bacteria * science.drug_count() + drug] =
            selected_bit;
        program.applicable_drugs_by_bacteria_mechanism
            [bacteria * science.mechanism_count() + selected] = 1u64 << drug;
        program.majority_evolution_probability = 1.0;
        program.force_single_infection_reversion_for_test(unrelated);

        // BL-03R: rule-derived gate-passing level (2x the selection gate)
        // so drug 0 clears `potency * x >= 0.05` at syndrome 0 with the
        // fixture's initial level 1.0, keeping the promotion assertion
        // meaningful under the revised rule.
        let unit_activity = rule_unit_activity(&science, bacteria, 0, drug);
        assert!(
            unit_activity > 0.0
                && science.pair_potency()[science.pair_index(bacteria, drug)] >= 0.005,
            "fixture needs a gate-reachable drug"
        );
        let exposures = [ResistanceExposure {
            drug: drug as u8,
            level: (program.local_selection_minimum_site_activity * 2.0) / unit_activity,
        }];
        let event_seed = 0xD16D_18D1_6D18_D16Du64;
        let d16 = program.infection_transition(
            &science,
            &vec![1.0; science.drug_count()],
            bacteria,
            any_mask,
            unrelated_bit,
            1.0,
            0,
            &exposures,
            &vec![0.0; science.drug_count()],
            event_seed,
        );
        assert_eq!(d16.any_mask, any_mask);
        assert_eq!(
            d16.majority_mask, any_mask,
            "D16 must promote the selected mechanism without prematurely reverting \
             the unrelated majority mechanism"
        );

        let d18 = program.infection_reversion_transition(
            bacteria,
            d16.any_mask,
            d16.majority_mask,
            1u64 << drug,
            true,
            event_seed,
        );
        assert_eq!(d18.any_mask, any_mask);
        assert_eq!(
            d18.majority_mask, selected_bit,
            "D18 must preserve selected majority resistance and demote the \
             unselected mechanism without removing minority carriage"
        );
        assert_eq!(d18.evaluations, 1);
        assert_eq!(d18.changes, 1);
    }

    #[test]
    fn geometric_reversion_scheduler_preserves_daily_hazard_mean() {
        let probability = 0.2;
        let samples = 100_000u64;
        let mean = (0..samples)
            .map(|sample| geometric_trials(sample ^ 0xA17E_5EED_D15E_A5E5, probability) as f64)
            .sum::<f64>()
            / samples as f64;
        assert!((mean - probability.recip()).abs() < 0.05);
    }

    #[test]
    fn scheduled_reversion_event_removes_at_least_one_candidate() {
        let (_, program) = reference_programs();
        let mechanism = program
            .reversion_rate_by_mechanism
            .iter()
            .position(|&probability| probability > 0.0)
            .expect("at least one resistance mechanism should have a reversion hazard");
        let mask = 1u64 << mechanism;
        let transition = program.scheduled_microbiome_transition(0, mask, 0, true, 17);
        assert_eq!(transition.any_mask, 0);
        assert_eq!(transition.changes, 1);
    }

    #[test]
    fn microbiome_reversion_is_mechanism_specific_under_unrelated_pressure() {
        let (science, mut program) = reference_programs();
        let (bacteria, drug, selected, unrelated) = (0..science.bacteria_count())
            .find_map(|bacteria| {
                (0..science.drug_count()).find_map(|drug| {
                    let selected_mask = program.applicable_mechanisms(bacteria, drug)
                        & program.known_mechanism_mask;
                    let selected =
                        (selected_mask != 0).then(|| selected_mask.trailing_zeros() as usize)?;
                    let unrelated_mask = program.known_mechanism_mask & !selected_mask;
                    let unrelated =
                        (unrelated_mask != 0).then(|| unrelated_mask.trailing_zeros() as usize)?;
                    Some((bacteria, drug, selected, unrelated))
                })
            })
            .expect("a selecting drug and unrelated mechanism should exist");
        program.reversion_rate_by_mechanism.fill(0.0);
        program.reversion_rate_by_mechanism[unrelated] = 1.0;
        program
            .microbiome_emergence_probability_by_mechanism
            .fill(0.0);
        let initial_mask = (1u64 << selected) | (1u64 << unrelated);
        let transition = program.scheduled_microbiome_transition(
            bacteria,
            initial_mask,
            1u64 << drug,
            true,
            0xC0AC_29B7,
        );
        assert_ne!(transition.any_mask & (1u64 << selected), 0);
        assert_eq!(transition.any_mask & (1u64 << unrelated), 0);
    }

    #[test]
    fn scheduled_emergence_event_adds_an_applicable_mechanism() {
        let (science, program) = reference_programs();
        let (bacteria, drug) = (0..science.bacteria_count())
            .find_map(|bacteria| {
                (0..science.drug_count()).find_map(|drug| {
                    let candidates = program.applicable_mechanisms(bacteria, drug)
                        & program.known_mechanism_mask;
                    let has_positive_rate = (0..science.mechanism_count()).any(|mechanism| {
                        candidates & (1u64 << mechanism) != 0
                            && program.emergence_rate_by_bacteria_mechanism
                                [bacteria * science.mechanism_count() + mechanism]
                                > 0.0
                    });
                    has_positive_rate.then_some((bacteria, drug))
                })
            })
            .expect("at least one bacteria-drug pair should permit resistance emergence");
        let transition =
            program.scheduled_microbiome_transition(bacteria, 0, 1u64 << drug, false, 23);
        assert_ne!(transition.any_mask, 0);
        assert!(transition.changes >= 1);
    }

    fn check_hgt_envelopes(check: fn(&ResistanceDynamicsProgram)) {
        let (_, reference) = reference_programs();
        assert!(!reference.hgt_envelope_paths().is_empty());
        check(&reference);
        let science = V3ScientificProgram::from_default_store();
        check(&ResistanceDynamicsProgram::from_default_store(&science));
    }

    #[test]
    fn hgt_envelopes_bound_every_runtime_context() {
        check_hgt_envelopes(assert_hgt_context_bounds);
    }

    fn assert_hgt_context_bounds(program: &ResistanceDynamicsProgram) {
        for path in program.hgt_envelope_paths() {
            let donor = path.donor_bacteria as usize;
            let recipient = path.recipient_bacteria as usize;
            for hospitalized in [false, true] {
                for antibiotic in [false, true] {
                    for donor_infection in [false, true] {
                        for recipient_infection in [false, true] {
                            for donor_majority in [false, true] {
                                for shared in [
                                    CarriageCompartment::Respiratory.bit(),
                                    CarriageCompartment::Gut.bit(),
                                ] {
                                    let actual = program.hgt_mechanism_probability(
                                        donor,
                                        recipient,
                                        donor_majority,
                                        hospitalized,
                                        antibiotic,
                                        donor_infection,
                                        recipient_infection,
                                        shared,
                                    );
                                    assert!(actual <= path.probability + 16.0 * f64::EPSILON);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn hgt_context_corrections_reconstruct_each_envelope() {
        check_hgt_envelopes(assert_hgt_corrections);
    }

    fn assert_hgt_corrections(program: &ResistanceDynamicsProgram) {
        for path in program.hgt_envelope_paths() {
            let hospital = 1.0
                - (1.0 - path.baseline_probability) * (1.0 - path.hospital_correction_probability);
            let antibiotic = 1.0
                - (1.0 - path.baseline_probability)
                    * (1.0 - path.antibiotic_correction_probability);
            let hospital_antibiotic = 1.0
                - (1.0 - path.baseline_probability)
                    * (1.0 - path.hospital_correction_probability)
                    * (1.0 - path.hospital_antibiotic_correction_probability);
            assert!((hospital - path.hospital_envelope_probability).abs() <= 1e-12);
            assert!((antibiotic - path.antibiotic_envelope_probability).abs() <= 1e-12);
            assert!(
                (hospital_antibiotic - path.hospital_antibiotic_envelope_probability).abs()
                    <= 1e-12
            );
        }
    }

    // ------------------------------------------------------------------
    // EQ-01 P3 G2 (original-model MDR-TB multidrug bonus) and G1 parameter
    // reads. Expected values are the original team's own regression cases at
    // upstream `775ab76` (`tests/unit/mdr_tb.rs`, added in `b53f2d3`) and the
    // literal configured values in upstream `src/config.rs`; none is copied
    // from v3 output.
    // ------------------------------------------------------------------

    const MDR_TB: &str = "mdr_mycobacterium_tuberculosis";
    const MDR_TB_MODERN_DAY: u64 = 95 * 365;
    const BLOODSTREAM: usize = 4;

    fn default_bacteria_index(name: &str) -> usize {
        BACTERIA_LIST
            .iter()
            .position(|&candidate| candidate == name)
            .unwrap_or_else(|| panic!("{name} must exist in the canonical roster"))
    }

    /// One exposure at `exposure_before_penetration` times the drug's
    /// configured initial level (upstream `DailyCase::drug`).
    fn mdr_tb_exposure(name: &str, exposure_before_penetration: f64) -> ResistanceExposure {
        let drug = default_drug_index(name);
        ResistanceExposure {
            drug: drug as u8,
            level: reference_inputs_for_test().drug.initial_level(drug)
                * exposure_before_penetration,
        }
    }

    fn mdr_tb_bonus_for(
        program: &ResistanceDynamicsProgram,
        science: &V3ScientificProgram,
        bacteria: usize,
        syndrome: usize,
        exposures: &[ResistanceExposure],
        any_r: &[(&str, f64)],
        explicit: f64,
        day: u64,
    ) -> Option<f64> {
        let mut sorted = exposures.to_vec();
        sorted.sort_unstable_by_key(|exposure| exposure.drug);
        let mut profile = vec![0.0; science.drug_count()];
        for &(name, value) in any_r {
            profile[default_drug_index(name)] = value;
        }
        let initial_levels = (0..science.drug_count())
            .map(|drug| reference_inputs_for_test().drug.initial_level(drug))
            .collect::<Vec<_>>();
        program.mdr_tb_multidrug_bonus(
            science,
            &initial_levels,
            bacteria,
            syndrome,
            &sorted,
            &profile,
            explicit,
            day,
        )
    }

    fn expected_mdr_tb_bonus(explicit: f64, era_factor: f64) -> f64 {
        // Upstream 775ab76 src/config.rs:3777-3779: multiplier 2.5 and
        // background 0.8; src/rules/mod.rs:6501-6503 groups the terms so.
        (explicit * (2.5 - 1.0)) + 0.8 * era_factor
    }

    #[test]
    fn mdr_tb_component_qualifies_requires_each_component_to_reach_the_threshold() {
        // Upstream `mdr_tb_eligibility_requires_each_component_to_reach_the_threshold`.
        let threshold = 0.15_f64;
        let below_threshold = f64::from_bits(threshold.to_bits() - 1);
        for (potency, level, penetration, resistance, qualifies) in [
            (below_threshold, 10.0, 1.0, 0.0, false),
            (threshold, 10.0, 1.0, 0.0, true),
            (0.90, 0.0, 1.0, 0.0, false),
            (0.90, 10.0, 0.0, 0.0, false),
            (0.0, 10.0, 1.0, 0.0, false),
            (0.90, 10.0, 1.0, 1.0, false),
            (0.90, 1e-9, 1.0, 0.0, false),
            // No additional baseline-potency floor of 0.10 (retired by b53f2d3).
            (0.05, 40.0, 1.0, 0.0, true),
        ] {
            assert_eq!(
                mdr_tb_component_qualifies(
                    potency,
                    level,
                    10.0,
                    penetration,
                    resistance,
                    1.0,
                    threshold
                ),
                qualifies,
                "potency {potency}, level {level}, penetration {penetration}, any_r {resistance}"
            );
        }
        let subthreshold_count = [0.10, 0.10, 0.10]
            .iter()
            .filter(|&&potency| {
                mdr_tb_component_qualifies(potency, 10.0, 10.0, 1.0, 0.0, 1.0, threshold)
            })
            .count();
        assert_eq!(subthreshold_count, 0);
    }

    #[test]
    fn mdr_tb_component_qualifies_at_zero_threshold_still_requires_positive_activity() {
        // Upstream `mdr_tb_eligibility_at_zero_threshold_still_requires_positive_activity`.
        for (potency, level, penetration, resistance) in [
            (0.0, 10.0, 1.0, 0.0),
            (0.90, 0.0, 1.0, 0.0),
            (0.90, 10.0, 0.0, 0.0),
            (0.90, 10.0, 1.0, 1.0),
        ] {
            assert!(!mdr_tb_component_qualifies(
                potency,
                level,
                10.0,
                penetration,
                resistance,
                1.0,
                0.0
            ));
        }
        assert!(mdr_tb_component_qualifies(
            0.90, 1e-9, 10.0, 1.0, 0.0, 1.0, 0.0
        ));
    }

    #[test]
    fn mdr_tb_component_qualifies_resists_rifampicin_at_ordinary_but_not_maximum_exposure() {
        // Upstream `mdr_tb_eligibility_resists_rifampicin_at_ordinary_but_not_maximum_exposure`.
        for (exposure, expected_activity, qualifies) in
            [(1.0, 0.045, false), (2.0, 0.09, false), (10.0, 0.45, true)]
        {
            let current_level = exposure * 10.0;
            let activity =
                0.90 * standardized_site_exposure(current_level, 10.0, 1.0) * (1.0 - 0.95);
            assert!((activity - expected_activity).abs() < 1e-12);
            assert_eq!(
                mdr_tb_component_qualifies(0.90, current_level, 10.0, 1.0, 0.95, 1.0, 0.15),
                qualifies
            );
        }
        assert_eq!(standardized_site_exposure(200.0, 10.0, 1.0), 10.0);
        assert!(mdr_tb_component_qualifies(
            0.90, 200.0, 10.0, 1.0, 0.95, 1.0, 0.15
        ));
    }

    #[test]
    fn mdr_tb_component_qualifies_normalizes_resistance_on_the_configured_scale() {
        // Upstream `mdr_tb_eligibility_uses_decoded_resistance_on_the_ordinary_activity_scale`:
        // any_r is normalized by max_resistance_level and the normalized value
        // is clamped to [0, 1] only after validation.
        for (resistance, scale) in [(0.95, 1.0), (0.475, 0.5)] {
            for (exposure, qualifies) in [(1.0, false), (2.0, false), (10.0, true)] {
                assert_eq!(
                    mdr_tb_component_qualifies(
                        0.90,
                        exposure * 10.0,
                        10.0,
                        1.0,
                        resistance,
                        scale,
                        0.15
                    ),
                    qualifies,
                    "any_r {resistance} on scale {scale} at exposure {exposure}"
                );
            }
        }
        assert!(mdr_tb_component_qualifies(
            0.90, 10.0, 10.0, 1.0, -0.1, 1.0, 0.15
        ));
        assert!(!mdr_tb_component_qualifies(
            0.90, 10.0, 10.0, 1.0, 1.1, 1.0, 0.15
        ));
    }

    #[test]
    fn mdr_tb_component_qualifies_rejects_invalid_inputs_before_clamping() {
        // Upstream `mdr_tb_eligibility_rejects_invalid_inputs_before_clamping`.
        let qualifies = |values: [f64; 7]| {
            mdr_tb_component_qualifies(
                values[0], values[1], values[2], values[3], values[4], values[5], values[6],
            )
        };
        let valid = [0.90, 10.0, 10.0, 1.0, 0.0, 1.0, 0.15];
        assert!(qualifies(valid));
        for index in 0..valid.len() {
            for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let mut values = valid;
                values[index] = invalid;
                assert!(!qualifies(values), "input {index} = {invalid}");
            }
        }
        for index in [0, 1, 2, 3, 5] {
            for invalid in [0.0, -1.0] {
                let mut values = valid;
                values[index] = invalid;
                assert!(!qualifies(values), "input {index} = {invalid}");
            }
        }
        let mut negative_threshold = valid;
        negative_threshold[6] = -0.01;
        assert!(!qualifies(negative_threshold));
        // A non-finite final activity must not pass, even with finite inputs.
        assert!(!mdr_tb_component_qualifies(
            f64::MAX,
            100.0,
            10.0,
            1.0,
            0.0,
            1.0,
            0.15
        ));
    }

    #[test]
    fn mdr_tb_component_activity_is_the_protective_site_effective_activity() {
        // The qualifier consumes the same quantities as the protective-combination
        // rule: for every drug and syndrome of the configured program, a valid
        // MDR-TB component qualifies exactly when its protective site-effective
        // activity is positive and reaches the shared inclusive threshold.
        let (science, program) = reference_programs();
        let tb = default_bacteria_index(MDR_TB);
        let threshold = program.protective_combination_minimum_site_effective_activity;
        let mut qualifying_cells = 0usize;
        let mut nonqualifying_positive_cells = 0usize;
        for syndrome in 0..science.syndrome_count() {
            for drug in 0..science.drug_count() {
                let initial_level = reference_inputs_for_test().drug.initial_level(drug);
                for exposure in [0.05, 0.5, 1.0, 2.0, 25.0] {
                    for any_r in [0.0, 0.5, 0.95, science.max_resistance_level()] {
                        let level = initial_level * exposure;
                        let protective = infection_site_effective_activity(
                            &science,
                            tb,
                            drug,
                            syndrome,
                            level,
                            initial_level,
                            any_r,
                        );
                        let qualifies = mdr_tb_component_qualifies(
                            science.pair_potency()[science.pair_index(tb, drug)],
                            level,
                            initial_level,
                            science.syndrome_drug_penetration()
                                [syndrome * science.drug_count() + drug],
                            any_r,
                            science.max_resistance_level(),
                            threshold,
                        );
                        assert_eq!(
                            qualifies,
                            protective > 0.0 && program.is_protective_site_active_drug(protective),
                            "drug {} syndrome {syndrome} exposure {exposure} any_r {any_r}",
                            DRUG_SHORT_NAMES[drug]
                        );
                        if qualifies {
                            qualifying_cells += 1;
                        } else if protective > 0.0 {
                            nonqualifying_positive_cells += 1;
                        }
                    }
                }
            }
        }
        assert!(qualifying_cells > 0 && nonqualifying_positive_cells > 0);
    }

    #[test]
    fn mdr_tb_background_era_factor_uses_365_day_years_at_both_boundaries() {
        // Upstream `daily_mdr_tb_two_components_receive_both_bonus_terms_at_existing_era_boundaries`
        // and src/rules/mod.rs:6493-6498: year = 1930 + day / 365.
        for (day, factor) in [
            (0u64, 0.01),
            (14 * 365 - 1, 0.01),
            (14 * 365, 0.3),
            (36 * 365 - 1, 0.3),
            (36 * 365, 1.0),
            (MDR_TB_MODERN_DAY, 1.0),
        ] {
            assert_eq!(
                mdr_tb_background_era_factor(day).to_bits(),
                f64::to_bits(factor),
                "day {day}"
            );
        }
        // The 365.25-day convention would misplace the 1944 boundary: day 5110
        // is exactly 1944.0 under 1930 + d/365 but still before 1944 under
        // 1930 + d/365.25.
        assert_eq!(1930.0 + (14.0 * 365.0) / 365.0, 1944.0);
        assert!(1930.0 + (14.0 * 365.0) / 365.25 < 1944.0);
    }

    #[test]
    fn mdr_tb_bonus_rule_compiles_the_original_parameters() {
        let (_, program) = reference_programs();
        let rule = program
            .mdr_tb_multidrug_bonus_rule()
            .expect("the canonical roster has MDR-TB");
        // Upstream 775ab76 src/config.rs:3777-3779 (2.0, 2.5, 0.8), :3428-3431
        // (0.15) and :11771 (0.8).
        assert_eq!(BACTERIA_LIST[rule.bacteria()], MDR_TB);
        assert_eq!(rule.minimum_qualifying_drugs(), 2);
        assert_eq!(rule.synergy_multiplier().to_bits(), 2.5f64.to_bits());
        assert_eq!(rule.background_effectiveness().to_bits(), 0.8f64.to_bits());
        assert_eq!(
            rule.component_activity_threshold().to_bits(),
            0.15f64.to_bits()
        );
        assert_eq!(
            rule.component_activity_threshold().to_bits(),
            program
                .protective_combination_minimum_site_effective_activity
                .to_bits(),
            "the bonus qualifies drugs with the protective-combination threshold"
        );
        assert_eq!(
            program
                .drug_assisted_carriage_clearance_probability()
                .to_bits(),
            0.8f64.to_bits()
        );
    }

    #[test]
    fn mdr_tb_bonus_follows_the_original_daily_cases() {
        let (science, program) = reference_programs();
        let tb = default_bacteria_index(MDR_TB);
        let explicit = 0.37;
        let bonus = |exposures: &[ResistanceExposure], any_r: &[(&str, f64)], syndrome: usize| {
            mdr_tb_bonus_for(
                &program,
                &science,
                tb,
                syndrome,
                exposures,
                any_r,
                explicit,
                MDR_TB_MODERN_DAY,
            )
            .map(f64::to_bits)
        };
        let linezolid = mdr_tb_exposure("linezolid", 1.0);
        let amikacin = mdr_tb_exposure("amikacin", 1.0);
        let full_bonus = Some(expected_mdr_tb_bonus(explicit, 1.0).to_bits());

        // Two qualifying components receive both terms; one does not.
        assert_eq!(bonus(&[linezolid, amikacin], &[], BLOODSTREAM), full_bonus);
        assert_eq!(bonus(&[linezolid], &[], BLOODSTREAM), None);
        assert_eq!(bonus(&[], &[], BLOODSTREAM), None);

        // Upstream `daily_mdr_tb_resistant_rifampicin_keeps_direct_effect_without_either_bonus`
        // and `daily_mdr_tb_rifampicin_can_qualify_at_permitted_maximum_exposure`.
        for exposure in [1.0, 2.0] {
            let rifampicin = mdr_tb_exposure("rifampicin", exposure);
            assert_eq!(
                bonus(
                    &[linezolid, rifampicin],
                    &[("rifampicin", 0.95)],
                    BLOODSTREAM
                ),
                None,
                "resisted rifampicin at exposure {exposure} is not a component"
            );
        }
        let rifampicin = mdr_tb_exposure("rifampicin", 10.0);
        assert_eq!(
            bonus(
                &[linezolid, rifampicin],
                &[("rifampicin", 0.95)],
                BLOODSTREAM
            ),
            full_bonus
        );

        // Upstream `daily_mdr_tb_eligibility_uses_the_infections_actual_syndrome`.
        let fidaxomicin = mdr_tb_exposure("fidaxomicin", 1.0);
        assert_eq!(bonus(&[linezolid, amikacin], &[], 6), None);
        assert_eq!(
            bonus(&[linezolid, fidaxomicin], &[], BLOODSTREAM),
            full_bonus
        );
        assert_eq!(bonus(&[linezolid, fidaxomicin], &[], 3), None);

        // Upstream `daily_mdr_tb_bonus_cannot_make_subthreshold_components_eligible`:
        // two activities of 0.10 never qualify individually.
        let potency =
            |name: &str| science.pair_potency()[science.pair_index(tb, default_drug_index(name))];
        let subthreshold = [
            mdr_tb_exposure("linezolid", 0.10 / potency("linezolid")),
            mdr_tb_exposure("amikacin", 0.10 / potency("amikacin")),
        ];
        assert_eq!(bonus(&subthreshold, &[], BLOODSTREAM), None);

        // Upstream `daily_non_tb_activity_does_not_receive_tb_bonus`.
        let escherichia_coli = default_bacteria_index("escherichia_coli");
        assert_eq!(
            mdr_tb_bonus_for(
                &program,
                &science,
                escherichia_coli,
                BLOODSTREAM,
                &[mdr_tb_exposure("meropenem", 1.0), amikacin],
                &[],
                explicit,
                MDR_TB_MODERN_DAY,
            ),
            None
        );

        // Era scaling applies to the background term only.
        for (day, era_factor) in [
            (14 * 365 - 1, 0.01),
            (14 * 365, 0.3),
            (36 * 365 - 1, 0.3),
            (36 * 365, 1.0),
        ] {
            assert_eq!(
                mdr_tb_bonus_for(
                    &program,
                    &science,
                    tb,
                    BLOODSTREAM,
                    &[linezolid, amikacin],
                    &[],
                    explicit,
                    day,
                )
                .map(f64::to_bits),
                Some(expected_mdr_tb_bonus(explicit, era_factor).to_bits()),
                "day {day}"
            );
        }
    }

    #[test]
    fn mdr_tb_bonus_requires_the_configured_count_of_qualifying_components() {
        let science = V3ScientificProgram::from_parameter_store(reference_inputs_for_test());
        let tb = default_bacteria_index(MDR_TB);
        let linezolid = mdr_tb_exposure("linezolid", 1.0);
        let amikacin = mdr_tb_exposure("amikacin", 1.0);
        let levofloxacin = mdr_tb_exposure("levofloxacin", 1.0);
        let explicit = 0.25;
        let with_minimum = |minimum: usize, exposures: &[ResistanceExposure]| {
            let mut program =
                ResistanceDynamicsProgram::from_store(reference_inputs_for_test(), &science, 1.0);
            program.set_mdr_tb_minimum_qualifying_drugs_for_test(minimum);
            mdr_tb_bonus_for(
                &program,
                &science,
                tb,
                BLOODSTREAM,
                exposures,
                &[],
                explicit,
                MDR_TB_MODERN_DAY,
            )
            .map(f64::to_bits)
        };
        let full_bonus = Some(expected_mdr_tb_bonus(explicit, 1.0).to_bits());
        assert_eq!(with_minimum(3, &[linezolid, amikacin]), None);
        assert_eq!(
            with_minimum(3, &[linezolid, amikacin, levofloxacin]),
            full_bonus
        );
        assert_eq!(with_minimum(1, &[linezolid]), full_bonus);
        // Upstream compares `count >= threshold`: a zero minimum applies the
        // bonus even without any exposure (explicit activity is then zero).
        let mut zero =
            ResistanceDynamicsProgram::from_store(reference_inputs_for_test(), &science, 1.0);
        zero.set_mdr_tb_minimum_qualifying_drugs_for_test(0);
        assert_eq!(
            mdr_tb_bonus_for(
                &zero,
                &science,
                tb,
                BLOODSTREAM,
                &[],
                &[],
                0.0,
                MDR_TB_MODERN_DAY
            )
            .map(f64::to_bits),
            Some(expected_mdr_tb_bonus(0.0, 1.0).to_bits())
        );
        // An unreachable minimum disables the rule entirely (the P3 control).
        assert_eq!(with_minimum(63, &[linezolid, amikacin, levofloxacin]), None);
    }

    fn resistance_program_from_overrides(overrides: &[(&str, f64)]) -> ResistanceDynamicsProgram {
        let store = reference_inputs_for_test().with_numeric_overrides_for_test(overrides);
        let science = V3ScientificProgram::from_parameter_store(&store);
        ResistanceDynamicsProgram::from_store(&store, &science, 1.0)
    }

    #[test]
    fn mdr_tb_bonus_reads_the_raw_component_threshold_like_the_original() {
        // A negative raw threshold is clamped to zero by the typed reader but
        // disables every component upstream (src/rules/mod.rs:6459-6467,
        // :2225); the compiled rule keeps the raw value.
        let program = resistance_program_from_overrides(&[(
            COMBINATION_MINIMUM_SITE_EFFECTIVE_ACTIVITY_KEY,
            -0.01,
        )]);
        let rule = program
            .mdr_tb_multidrug_bonus_rule()
            .expect("the canonical roster has MDR-TB");
        assert_eq!(
            rule.component_activity_threshold().to_bits(),
            (-0.01f64).to_bits()
        );
        let science = V3ScientificProgram::from_parameter_store(reference_inputs_for_test());
        let tb = default_bacteria_index(MDR_TB);
        assert_eq!(
            mdr_tb_bonus_for(
                &program,
                &science,
                tb,
                BLOODSTREAM,
                &[
                    mdr_tb_exposure("linezolid", 1.0),
                    mdr_tb_exposure("amikacin", 1.0)
                ],
                &[],
                0.3,
                MDR_TB_MODERN_DAY,
            ),
            None
        );
        // Truncation of a fractional count, exactly like upstream `as usize`.
        let fractional = resistance_program_from_overrides(&[(MDR_TB_SYNERGY_THRESHOLD_KEY, 2.9)]);
        assert_eq!(
            fractional
                .mdr_tb_multidrug_bonus_rule()
                .unwrap()
                .minimum_qualifying_drugs(),
            2
        );
        // The P3 control value is accepted and is unreachable (62 drugs).
        let unreachable =
            resistance_program_from_overrides(&[(MDR_TB_SYNERGY_THRESHOLD_KEY, 1000.0)]);
        assert_eq!(
            unreachable
                .mdr_tb_multidrug_bonus_rule()
                .unwrap()
                .minimum_qualifying_drugs(),
            1000
        );
        // The G1 control value p = 0 is accepted.
        let zero_probability = resistance_program_from_overrides(&[(
            DRUG_ASSISTED_CARRIAGE_CLEARANCE_PROBABILITY_KEY,
            0.0,
        )]);
        assert_eq!(
            zero_probability
                .drug_assisted_carriage_clearance_probability()
                .to_bits(),
            0.0f64.to_bits()
        );
    }

    #[test]
    #[should_panic(
        expected = "microbiome_clearance_probability_on_drug_treatment must be a probability"
    )]
    fn drug_assisted_carriage_clearance_probability_above_one_fails_closed() {
        let _ = resistance_program_from_overrides(&[(
            DRUG_ASSISTED_CARRIAGE_CLEARANCE_PROBABILITY_KEY,
            1.5,
        )]);
    }

    #[test]
    #[should_panic(
        expected = "microbiome_clearance_probability_on_drug_treatment must be a probability"
    )]
    fn drug_assisted_carriage_clearance_probability_below_zero_fails_closed() {
        let _ = resistance_program_from_overrides(&[(
            DRUG_ASSISTED_CARRIAGE_CLEARANCE_PROBABILITY_KEY,
            -0.1,
        )]);
    }

    #[test]
    #[should_panic(
        expected = "mdr_mycobacterium_tuberculosis_multi_drug_synergy_threshold must be a finite nonnegative count"
    )]
    fn mdr_tb_negative_component_count_fails_closed() {
        let _ = resistance_program_from_overrides(&[(MDR_TB_SYNERGY_THRESHOLD_KEY, -1.0)]);
    }

    #[test]
    #[should_panic(expected = "invalid matched-baseline parameter source")]
    fn non_finite_drug_effect_parameters_never_reach_the_program() {
        // The matched-baseline store rejects every non-finite numeric input
        // before any program is compiled, so the program's own finiteness
        // checks on the G1/G2 parameters are defensive only.
        let _ = resistance_program_from_overrides(&[(
            DRUG_ASSISTED_CARRIAGE_CLEARANCE_PROBABILITY_KEY,
            f64::NAN,
        )]);
    }

    #[test]
    fn eq01_p3_drug_effect_parameters_are_read_by_the_engine_program() {
        // EQ-01 P3: the four G1/G2 keys (and the raw component threshold) are
        // consumed by the compiled resistance-dynamics program itself, not only
        // by the legacy `ParameterKeyCache` built inside the science program.
        let store = parameter_store();
        let science = V3ScientificProgram::from_parameter_store(store);
        let capture = crate::config::ParameterAccessorConsumptionCaptureGuard::start();
        let _program = ResistanceDynamicsProgram::from_store(store, &science, 1.0);
        let capture = capture.finish();
        let engine_keys = capture.source_keys("numeric");
        for key in [
            MDR_TB_SYNERGY_THRESHOLD_KEY,
            MDR_TB_SYNERGY_MULTIPLIER_KEY,
            MDR_TB_BACKGROUND_EFFECTIVENESS_KEY,
            DRUG_ASSISTED_CARRIAGE_CLEARANCE_PROBABILITY_KEY,
            COMBINATION_MINIMUM_SITE_EFFECTIVE_ACTIVITY_KEY,
        ] {
            assert!(
                engine_keys.contains(key),
                "{key} must be read by the compiled resistance-dynamics program"
            );
        }
        assert!(capture.canonical_rows().any(|row| row
            == "numeric\toptional_numeric_declared\tresistance_combination_minimum_site_effective_activity\tsource\tnone\tunclamped_mdr_tb_component_activity_threshold"));
    }

    // ------------------------------------------------------------------
    // The three BL-03R thresholds must follow the store supplied to this
    // program. Reading process-wide defaults would break compiled identity.
    // ------------------------------------------------------------------

    const HALF_SATURATION_KEY: &str = "resistance_emergence_low_exposure_half_saturation";
    const LOCAL_SELECTION_KEY: &str = "resistance_local_selection_minimum_site_activity";

    #[test]
    fn bl03r_selection_thresholds_are_compiled_from_the_program_store() {
        let (science, default_program) = reference_programs();
        // The adopted settings (upstream 775ab76 src/config.rs) are 0.05, 0.15
        // and 0.05; a program compiled from an unmodified copy of the
        // reference inputs must reproduce the original program.
        assert_eq!(
            default_program
                .emergence_low_exposure_half_saturation
                .to_bits(),
            0.05f64.to_bits()
        );
        assert_eq!(
            default_program
                .protective_combination_minimum_site_effective_activity
                .to_bits(),
            0.15f64.to_bits()
        );
        assert_eq!(
            default_program
                .local_selection_minimum_site_activity
                .to_bits(),
            0.05f64.to_bits()
        );
        let default_identity = default_program.compiled_identity();
        assert_eq!(
            resistance_program_from_overrides(&[]).compiled_identity(),
            default_identity
        );
        let (bacteria, syndrome, drug0, drug1) =
            protective_penalty_context(&science, &default_program);
        let initial = vec![1.0; science.drug_count()];
        let no_resistance = vec![0.0; science.drug_count()];

        // Half-saturation H = 0.2 in the program's store; the reference
        // store keeps 0.05. The override reaches exactly the compiled field.
        let program = resistance_program_from_overrides(&[(HALF_SATURATION_KEY, 0.2)]);
        assert_eq!(
            reference_inputs_for_test()
                .globals
                .resistance_emergence_low_exposure_half_saturation
                .to_bits(),
            0.05f64.to_bits()
        );
        assert_eq!(
            program.emergence_low_exposure_half_saturation.to_bits(),
            0.2f64.to_bits()
        );
        let mut expected = default_program.clone();
        expected.emergence_low_exposure_half_saturation = 0.2;
        assert_eq!(program.compiled_identity(), expected.compiled_identity());
        assert_ne!(program.compiled_identity(), default_identity);
        // The emergence factor uses the compiled H. At x = 0.1 the rule gives
        // G(0.1) * (0.1 / (0.1 + H)) / (0.5 / (0.5 + H)) with
        // G(0.1) = 0.01 + 0.99 * exp(-(0.1 - 0.5)^2 / (2 * 0.2^2)) = 0.01 + 0.99 * exp(-2).
        let window = 0.01 + 0.99 * (-2.0f64).exp();
        for (candidate, half_saturation) in [(&program, 0.2), (&default_program, 0.05)] {
            let gate_ratio = (0.1 / (0.1 + half_saturation)) / (0.5 / (0.5 + half_saturation));
            let expected_factor = window * gate_ratio;
            let factor = candidate.emergence_drug_factor(0.1, 1.0, 1.0);
            assert!(
                (factor - expected_factor).abs() <= expected_factor * 1.0e-12,
                "H = {half_saturation}: factor {factor} vs rule-derived {expected_factor}"
            );
        }

        // Protective-combination threshold 0.3 in the program's store: the
        // protective rule and the MDR-TB bonus rule both read it from there.
        let program = resistance_program_from_overrides(&[(
            COMBINATION_MINIMUM_SITE_EFFECTIVE_ACTIVITY_KEY,
            0.3,
        )]);
        assert_eq!(
            program
                .protective_combination_minimum_site_effective_activity
                .to_bits(),
            0.3f64.to_bits()
        );
        assert_eq!(
            program
                .mdr_tb_multidrug_bonus_rule()
                .expect("the canonical roster has MDR-TB")
                .component_activity_threshold()
                .to_bits(),
            0.3f64.to_bits()
        );
        let mut expected = default_program.clone();
        expected.protective_combination_minimum_site_effective_activity = 0.3;
        expected
            .mdr_tb_multidrug_bonus
            .as_mut()
            .expect("the canonical roster has MDR-TB")
            .component_activity_threshold = 0.3;
        assert_eq!(program.compiled_identity(), expected.compiled_identity());
        assert_ne!(program.compiled_identity(), default_identity);
        // A second drug at site-effective activity 0.2 is a protective
        // combination component under 0.15 (the single-drug inhibition 0.0
        // then blocks emergence through the first drug) but not under the
        // compiled 0.3 (no penalty; emergence is certain), through the D16
        // transition.
        let second_level = rule_level_for_activity(&science, bacteria, syndrome, drug1, 0.2);
        let default_probe = penalty_probe_program(&science, bacteria, drug0, drug1);
        let override_probe = penalty_probe_program_from(program, &science, bacteria, drug0, drug1);
        assert_eq!(
            penalty_probe_transition(
                &default_probe,
                &science,
                bacteria,
                syndrome,
                drug0,
                drug1,
                second_level,
                0.0,
            )
            .any_mask,
            0
        );
        assert_eq!(
            penalty_probe_transition(
                &override_probe,
                &science,
                bacteria,
                syndrome,
                drug0,
                drug1,
                second_level,
                0.0,
            )
            .any_mask,
            0b1
        );

        // Local selection threshold 0.1 in the program's store: a drug with
        // site pressure 0.075 passes the default gate 0.05 but not the
        // compiled 0.1, both in the production D18 site-pressure mask and in
        // D16 minority-to-majority promotion.
        let program = resistance_program_from_overrides(&[(LOCAL_SELECTION_KEY, 0.1)]);
        assert_eq!(
            program.local_selection_minimum_site_activity.to_bits(),
            0.1f64.to_bits()
        );
        let mut expected = default_program.clone();
        expected.local_selection_minimum_site_activity = 0.1;
        assert_eq!(program.compiled_identity(), expected.compiled_identity());
        assert_ne!(program.compiled_identity(), default_identity);
        let level = rule_level_for_activity(&science, bacteria, syndrome, drug0, 0.075);
        assert_eq!(
            site_pressure_drug_mask(
                &default_program,
                &science,
                bacteria,
                syndrome,
                &initial,
                [(drug0, level)].into_iter(),
            ),
            1u64 << drug0
        );
        assert_eq!(
            site_pressure_drug_mask(
                &program,
                &science,
                bacteria,
                syndrome,
                &initial,
                [(drug0, level)].into_iter(),
            ),
            0
        );
        let promoted_majority = |base: ResistanceDynamicsProgram| {
            let mut probe = penalty_probe_program_from(base, &science, bacteria, drug0, drug1);
            probe.emergence_rate_by_bacteria_mechanism[bacteria * science.mechanism_count()] = 0.0;
            probe.majority_evolution_probability = 1.0;
            probe
                .infection_transition(
                    &science,
                    &initial,
                    bacteria,
                    1,
                    0,
                    1.0,
                    syndrome,
                    &[ResistanceExposure {
                        drug: drug0 as u8,
                        level,
                    }],
                    &no_resistance,
                    0xA17E_5EED,
                )
                .majority_mask
        };
        assert_eq!(promoted_majority(default_program.clone()), 1);
        assert_eq!(promoted_majority(program), 0);
    }

    #[test]
    fn bl03r_selection_thresholds_keep_the_typed_reader_floors() {
        // The program compiles the typed (`GlobalScalars`) values, so the
        // typed reader's floors still apply to a program-specific store: the
        // half-saturation is floored at `f64::EPSILON` and both activity
        // thresholds at zero. The MDR-TB bonus rule keeps the raw value of the
        // shared combination key (upstream reads that key raw).
        let program = resistance_program_from_overrides(&[
            (HALF_SATURATION_KEY, 0.0),
            (COMBINATION_MINIMUM_SITE_EFFECTIVE_ACTIVITY_KEY, -0.01),
            (LOCAL_SELECTION_KEY, -1.0),
        ]);
        assert_eq!(
            program.emergence_low_exposure_half_saturation.to_bits(),
            f64::EPSILON.to_bits()
        );
        assert_eq!(
            program
                .protective_combination_minimum_site_effective_activity
                .to_bits(),
            0.0f64.to_bits()
        );
        assert_eq!(
            program.local_selection_minimum_site_activity.to_bits(),
            0.0f64.to_bits()
        );
        assert_eq!(
            program
                .mdr_tb_multidrug_bonus_rule()
                .expect("the canonical roster has MDR-TB")
                .component_activity_threshold()
                .to_bits(),
            (-0.01f64).to_bits()
        );
    }
}
