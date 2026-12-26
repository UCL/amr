use amr_project::config::{
    parameter_store, BacteriumMechanismStatus, PARAMETERS, RUN_PATHWAY_HGT_MULTIPLIER_KEY,
    RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY,
    RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY, RUN_PATHWAY_RATCHET_ENABLED_KEY,
    RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY,
};
use amr_project::simulation::population::{
    bacterium_mechanism_host_is_eligible, mechanism_is_hgt_transferable, ResistanceMechanism,
    BACTERIA_LIST, DRUG_SHORT_NAMES,
};
use std::collections::{BTreeSet, HashSet};

const CONFIG_RS: &str = include_str!("../src/config.rs");
const MAIN_RS: &str = include_str!("../src/main.rs");
const RULES_RS: &str = include_str!("../src/rules/mod.rs");
const V3_READERS: &[&str] = &[
    include_str!("../src/engine_v3/resistance.rs"),
    include_str!("../src/engine_v3/science.rs"),
    include_str!("../src/engine_v3/testing.rs"),
    include_str!("../src/engine_v3/treatment.rs"),
];

fn skip_ascii_whitespace(source: &str, mut offset: usize) -> usize {
    let bytes = source.as_bytes();
    while offset < bytes.len() && bytes[offset].is_ascii_whitespace() {
        offset += 1;
    }
    offset
}

fn read_quoted_value(source: &str, offset: usize) -> Option<(String, usize)> {
    let bytes = source.as_bytes();
    if bytes.get(offset).copied() != Some(b'"') {
        return None;
    }

    let start = offset + 1;
    let relative_end = source[start..].find('"')?;
    let end = start + relative_end;
    Some((source[start..end].to_string(), end + 1))
}

fn collect_string_after(source: &str, marker: &str) -> HashSet<String> {
    let mut values = HashSet::new();
    let mut offset = 0;

    while let Some(relative_start) = source[offset..].find(marker) {
        let start = offset + relative_start + marker.len();
        let Some(relative_end) = source[start..].find('"') else {
            break;
        };
        values.insert(source[start..start + relative_end].to_string());
        offset = start + relative_end + 1;
    }

    values
}

fn collect_get_or_default_literal_keys(source: &str) -> HashSet<String> {
    let mut values = HashSet::new();
    let mut offset = 0;
    let marker = "get_or_default(";

    while let Some(relative_start) = source[offset..].find(marker) {
        let mut cursor = offset + relative_start + marker.len();
        cursor = skip_ascii_whitespace(source, cursor);

        if !source[cursor..].starts_with("map") {
            offset = cursor.saturating_add(1).min(source.len());
            continue;
        }
        cursor += "map".len();
        cursor = skip_ascii_whitespace(source, cursor);

        if !source[cursor..].starts_with(',') {
            offset = cursor.saturating_add(1).min(source.len());
            continue;
        }
        cursor += 1;
        cursor = skip_ascii_whitespace(source, cursor);

        if let Some((value, end)) = read_quoted_value(source, cursor) {
            values.insert(value);
            offset = end;
        } else {
            offset = cursor.saturating_add(1).min(source.len());
        }
    }

    values
}

#[test]
fn literal_required_numeric_keys_exist_in_parameters() {
    let parameter_keys = PARAMETERS.keys().cloned().collect::<HashSet<_>>();
    let lookup_keys = [CONFIG_RS, MAIN_RS, RULES_RS]
        .into_iter()
        .chain(V3_READERS.iter().copied())
        .flat_map(|source| collect_string_after(source, "required_numeric(\""))
        .collect::<HashSet<_>>();

    assert!(!lookup_keys.is_empty(), "no required keys checked");
    let mut missing_keys = lookup_keys
        .difference(&parameter_keys)
        .cloned()
        .collect::<Vec<_>>();
    missing_keys.sort();

    assert!(
        missing_keys.is_empty(),
        "literal required_numeric keys missing from PARAMETERS: {missing_keys:?}"
    );
}

#[test]
fn literal_get_or_default_missing_keys_are_explicitly_reviewed() {
    let parameter_keys = PARAMETERS.keys().cloned().collect::<HashSet<_>>();
    let lookup_keys = collect_get_or_default_literal_keys(CONFIG_RS);

    let mut missing_keys = lookup_keys
        .difference(&parameter_keys)
        .cloned()
        .collect::<Vec<_>>();
    missing_keys.sort();

    assert_eq!(
        missing_keys,
        vec!["default_clearance_delay_days".to_string()],
        "every absent literal get_or_default key must be an explicitly reviewed fallback"
    );
    assert!(
        CONFIG_RS.contains("get_or_default(map, \"default_clearance_delay_days\", 3.0)"),
        "the reviewed absent clearance-delay key must retain its exact 3.0-day fallback"
    );
}

#[test]
fn current_calibrations_reach_the_typed_parameter_store() {
    let store = parameter_store();
    let microbiome_fallback = *PARAMETERS
        .get("log_odds_microbiome_vs_infection")
        .expect("global microbiome-vs-infection fallback must be configured");
    let sepsis_fallback = *PARAMETERS
        .get("sepsis_baseline_log_odds")
        .expect("global sepsis fallback must be configured");

    for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
        let microbiome_key = format!("{bacteria}_log_odds_microbiome_vs_infection");
        let expected_microbiome = PARAMETERS
            .get(&microbiome_key)
            .copied()
            .unwrap_or(microbiome_fallback);
        assert_eq!(
            store
                .bacteria
                .microbiome_vs_infection_log_odds(bacteria_idx)
                .to_bits(),
            expected_microbiome.to_bits(),
            "{bacteria} microbiome-vs-infection typed projection drifted"
        );

        let sepsis_key = format!("{bacteria}_sepsis_baseline_log_odds");
        let expected_sepsis = PARAMETERS
            .get(&sepsis_key)
            .copied()
            .unwrap_or(sepsis_fallback);
        assert_eq!(
            store
                .bacteria
                .sepsis_baseline_log_odds(bacteria_idx)
                .to_bits(),
            expected_sepsis.to_bits(),
            "{bacteria} sepsis baseline typed projection drifted"
        );
    }
}

// The retired-key, pathway-control, emergence-grid, and mechanism-status tests below were
// originally ported verbatim from tip 54513895 tests/config_invariants.rs (545 origin
// historical). The retired-key surface is now bound to the current tip c2e312: the
// official c2e312 tests/config_invariants.rs assertions are extracted into
// tests/fixtures/v1_c2e312/config_keys_retired.tsv (extractor-parsed, manifest-bound),
// and this test executes the absence check against the live PARAMETERS map. Every
// retired entry asserted absent at the tip is also absent from this tree's PARAMETERS
// map (the c2e312 worktree-vs-tip comparison shows zero worktree-only keys).

#[test]
fn retired_resistance_parameter_names_are_absent() {
    for key in [
        "any_r_emergence_level_on_first_emergence",
        "multi_drug_penalty_for_single_drug_resistance",
        "multi_drug_penalty_for_partial_cross_resistance",
        "resistance_floor_feature_enabled",
        "resistance_floor_all_bacteria_enabled",
        "resistance_floor_default_level",
        "local_mechanism_persistence_reactivation_probability",
        "microbiome_resistance_multiplier_on_acquisition",
        "mechanism_reversion_rate_global_multiplier",
        "majority_r_memory_retention_per_day",
        "microbiome_majority_decay_half_life_days",
        "microbiome_minority_decay_half_life_days",
        "microbiome_majority_promotion_rate_per_day",
        "run_pathway_microbiome_de_novo_multiplier",
        "run_pathway_carrier_inheritance_multiplier",
        "run_pathway_community_dilution_multiplier",
        "run_pathway_microbiome_disruption_multiplier",
        "infection_de_novo_multiplier",
        "microbiome_de_novo_multiplier",
        "hgt_multiplier",
        "staph_aureus_lineage_enrichment_enabled",
        "staph_aureus_lineage_enrichment_bla_z_probability",
        "staph_aureus_lineage_enrichment_erm_b_probability",
        "staph_aureus_lineage_enrichment_aac_aph_probability",
        "staph_aureus_lineage_enrichment_gyra_primary_probability",
        "staph_aureus_lineage_enrichment_gyra_secondary_if_primary_probability",
        "staph_aureus_lineage_enrichment_tet_m_probability",
        "staph_aureus_lineage_enrichment_fus_b_probability",
        "staph_aureus_lineage_enrichment_hospital_multiplier",
    ] {
        assert!(
            !PARAMETERS.contains_key(key),
            "retired resistance parameter returned to PARAMETERS: {key}"
        );
    }

    assert!(
        PARAMETERS.keys().all(|key| !key.contains("as_yet_unknown")),
        "retired as-yet-unknown mechanism keys returned to PARAMETERS"
    );
    assert!(
        !CONFIG_RS.contains("as_yet_unknown"),
        "retired as-yet-unknown mechanism surface returned to config.rs"
    );
}

#[test]
fn retired_coselection_floor_suffix_is_absent() {
    assert!(
        PARAMETERS
            .keys()
            .all(|key| !key.contains("_coselection_floor")),
        "retired _coselection_floor key returned to PARAMETERS"
    );
    assert!(
        !CONFIG_RS.contains("_coselection_floor"),
        "retired _coselection_floor parser surface returned to config.rs"
    );
}

#[test]
fn retired_hospital_concentration_factor_is_absent() {
    assert!(
        PARAMETERS
            .keys()
            .all(|key| !key.contains("hospital_resistance_concentration_factor")),
        "retired hospital concentration parameter returned to PARAMETERS"
    );
    assert!(
        !CONFIG_RS.contains("hospital_resistance_concentration_factor"),
        "retired hospital concentration parser surface returned to config.rs"
    );
}

#[test]
fn retired_hospital_microbiome_boost_is_absent() {
    assert!(
        PARAMETERS
            .keys()
            .all(|key| !key.contains("hospital_microbiome_r_multiplier")),
        "retired hospital carriage boost returned to PARAMETERS"
    );
    assert!(
        !CONFIG_RS.contains("hospital_microbiome_r_multiplier"),
        "retired hospital carriage boost parser surface returned to config.rs"
    );
}

#[test]
fn retained_pathway_sensitivity_controls_match_the_configured_inputs() {
    for key in [
        RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY,
        RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY,
        RUN_PATHWAY_HGT_MULTIPLIER_KEY,
        RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY,
        RUN_PATHWAY_RATCHET_ENABLED_KEY,
    ] {
        assert_eq!(
            PARAMETERS.get(key).map(|value| value.to_bits()),
            Some(parameter_store().required_numeric(key).to_bits()),
            "pathway sensitivity control must reach the store unchanged: {key}"
        );
    }
}

#[test]
fn bacterium_mechanism_emergence_grid_is_complete_and_exact() {
    let expected = BACTERIA_LIST
        .iter()
        .flat_map(|bacteria| {
            ResistanceMechanism::all().iter().map(move |mechanism| {
                format!(
                    "bacteria_{bacteria}_mechanism_{}_emergence_rate",
                    mechanism.as_str()
                )
            })
        })
        .collect::<BTreeSet<_>>();
    let actual = PARAMETERS
        .keys()
        .filter(|key| {
            key.starts_with("bacteria_")
                && key.contains("_mechanism_")
                && key.ends_with("_emergence_rate")
        })
        .cloned()
        .collect::<BTreeSet<_>>();

    let missing = expected.difference(&actual).cloned().collect::<Vec<_>>();
    let unexpected = actual.difference(&expected).cloned().collect::<Vec<_>>();

    assert_eq!(
        actual.len(),
        BACTERIA_LIST.len() * ResistanceMechanism::all().len(),
        "expected one emergence-rate key for every bacterium-mechanism pair"
    );
    assert!(
        missing.is_empty() && unexpected.is_empty(),
        "emergence-rate grid mismatch; missing={missing:#?}, unexpected={unexpected:#?}"
    );
}

#[test]
fn bacterium_mechanism_status_matrix_has_explicit_route_semantics() {
    let store = parameter_store();
    let mut statuses_seen = BTreeSet::new();

    for bacteria_idx in 0..BACTERIA_LIST.len() {
        for (mechanism_idx, &mechanism) in ResistanceMechanism::all().iter().enumerate() {
            let host_is_eligible = bacterium_mechanism_host_is_eligible(bacteria_idx, mechanism);
            let emergence_rate = store
                .bacteria_mechanism_emergence
                .rate(bacteria_idx, mechanism_idx);
            let expected = if !host_is_eligible {
                BacteriumMechanismStatus::ExcludedHost
            } else if emergence_rate > 0.0 {
                BacteriumMechanismStatus::DeNovo
            } else if mechanism_is_hgt_transferable(mechanism) {
                BacteriumMechanismStatus::HgtOnly
            } else {
                BacteriumMechanismStatus::EligibleNoDeNovo
            };
            let actual = store
                .bacteria_mechanism_status
                .status(bacteria_idx, mechanism_idx);
            assert_eq!(
                actual,
                expected,
                "status mismatch for {} / {}",
                BACTERIA_LIST[bacteria_idx],
                mechanism.as_str()
            );

            let bit = 1u64 << mechanism_idx;
            assert_eq!(
                store
                    .bacteria_mechanism_status
                    .host_eligible_mask(bacteria_idx)
                    & bit
                    != 0,
                actual.host_is_eligible()
            );
            assert_eq!(
                store.bacteria_mechanism_status.de_novo_mask(bacteria_idx) & bit != 0,
                actual.allows_de_novo()
            );
            assert_eq!(
                store
                    .bacteria_mechanism_status
                    .hgt_recipient_mask(bacteria_idx)
                    & bit
                    != 0,
                actual.host_is_eligible() && mechanism_is_hgt_transferable(mechanism)
            );
            statuses_seen.insert(format!("{actual:?}"));
        }
    }

    assert_eq!(
        statuses_seen,
        ["DeNovo", "EligibleNoDeNovo", "ExcludedHost", "HgtOnly"]
            .into_iter()
            .map(str::to_string)
            .collect(),
        "all four route statuses should be represented in the current matrix"
    );
}

// Each organism–mechanism rate carries its historical scope annotation. Check
// the comments against the values consumed by the typed store, even when the
// input sections have been rearranged.
#[test]
fn emergence_rate_tier_zero_comments_only_label_zero_rates() {
    let store = parameter_store();
    let mut comments = std::collections::HashMap::new();
    for line in include_str!("../inputs/amr-config.toml").lines() {
        let Some((setting, comment)) = line.split_once('#') else {
            continue;
        };
        if let Some((key, _)) = setting.split_once('=') {
            comments.insert(key.trim().trim_matches('"'), comment.trim());
        }
    }

    for (bacteria_idx, bacterium) in BACTERIA_LIST.iter().enumerate() {
        for (mechanism_idx, mechanism) in ResistanceMechanism::all().iter().enumerate() {
            let key = format!(
                "bacteria_{bacterium}_mechanism_{}_emergence_rate",
                mechanism.as_str()
            );
            let comment = comments.get(key.as_str()).copied().unwrap_or_default();
            assert!(!comment.is_empty(), "{key} needs a scope comment");
            if comment.to_ascii_lowercase().contains("tier 0") {
                assert_eq!(
                    store
                        .bacteria_mechanism_emergence
                        .rate(bacteria_idx, mechanism_idx),
                    0.0,
                    "the tier-0 label for {key} requires a zero rate"
                );
            }
        }
    }
}

#[test]
fn reviewed_raw_potencies_are_normalized_in_the_typed_matrix() {
    let store = parameter_store();
    let cases = [
        (
            "drug_trim_sulf_for_bacteria_stenotrophomonas_maltophilia_potency_when_no_r",
            "stenotrophomonas_maltophilia",
            "trim_sulf",
            1.00_f64,
        ),
        (
            "drug_vancomycin_for_bacteria_staphylococcus_epidermidis_potency_when_no_r",
            "staphylococcus_epidermidis",
            "vancomycin",
            1.00_f64,
        ),
    ];

    for (key, bacteria, drug, expected_raw) in cases {
        assert_eq!(
            PARAMETERS.get(key).map(|value| value.to_bits()),
            Some(expected_raw.to_bits()),
            "{key} should preserve the reviewed raw calibration input"
        );

        let bacteria_idx = BACTERIA_LIST
            .iter()
            .position(|candidate| *candidate == bacteria)
            .unwrap_or_else(|| panic!("unknown bacteria {bacteria}"));
        let drug_idx = DRUG_SHORT_NAMES
            .iter()
            .position(|candidate| *candidate == drug)
            .unwrap_or_else(|| panic!("unknown drug {drug}"));

        assert_eq!(
            store
                .drug_bacteria
                .potency(bacteria_idx, drug_idx)
                .to_bits(),
            1.0_f64.to_bits(),
            "{key} should be clamped before simulation use"
        );
    }
}
