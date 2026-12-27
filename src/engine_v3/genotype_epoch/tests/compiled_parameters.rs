use super::*;

#[test]
fn compiled_stack_parameter_accessor_consumption_audit() {
    // EQ-01 P3 re-pin (emitted with AMR_K3_050_EMIT_ACCESSOR_MAPPING):
    // 18147b1350652c367579f779d7495fc6f1f529f1e66a2a045a40c1d8f447a5c1.
    // The P2 value was 9640c0e0c6293da4ebdeaf3f24e048b46cf0499ced5a4369e0560421ba4bf3f4;
    // the only new record is the declared raw-threshold read noted below.
    const EXPECTED_ACCESSOR_SHA256: [u8; 32] = [
        0x18, 0x14, 0x7b, 0x13, 0x50, 0x65, 0x2c, 0x36, 0x75, 0x79, 0xf7, 0x79, 0xd7, 0x49, 0x5f,
        0xc6, 0xf1, 0xf5, 0x29, 0xf1, 0xe6, 0x6a, 0x2a, 0x04, 0x5a, 0x40, 0xc1, 0xd8, 0xf4, 0x47,
        0xa5, 0xc1,
    ];
    const EXPECTED_UNCONSUMED_NUMERIC_SHA256: [u8; 32] = [
        0x99, 0xfd, 0x1b, 0xfb, 0xbb, 0xa4, 0x13, 0xe7, 0x25, 0xa9, 0xd3, 0x68, 0x43, 0x1e, 0x7c,
        0xde, 0x1f, 0x4c, 0x45, 0x5f, 0xfc, 0xa1, 0xf7, 0x0c, 0xc1, 0x34, 0xec, 0x53, 0x85, 0xfe,
        0x27, 0x5b,
    ];
    const EXPLICIT_V1_INERT_NUMERIC_KEYS: [&str; 37] = [
        // Legacy aliases whose spelling does not name a canonical v1 bacterium or drug.
        "drug_cefotaxime_for_bacteria_neisseria_meningitidis_initiation_multiplier",
        "salmonella_enteritidis_drug_cessation_probability",
        "shigella_spp_drug_cessation_probability",
        // Superseded testing, resistance-observation, sepsis, and toxicity controls.
        "bacterial_testing_adoption_rate_per_year",
        "log_odds_sepsis_region_a",
        "log_odds_sepsis_region_b",
        "majority_r_freeze_at_last_positive",
        "majority_r_min_total_samples",
        "majority_r_window_days",
        "prob_test_r_done",
        "resistance_testing_adoption_rate_per_year",
        "test_rate_per_day",
        "toxicity_death_base_log_odds",
        "toxicity_death_log_odds_age_adult",
        "toxicity_death_log_odds_age_child",
        "toxicity_death_log_odds_age_elderly",
        "toxicity_death_log_odds_age_infant",
        "toxicity_death_log_odds_hospitalized",
        "toxicity_death_log_odds_immunosuppressed",
        "toxicity_death_log_odds_per_reservoir_unit",
        // Superseded global decay, co-administration, and TB adjustment families.
        "drug_decay_per_day",
        "drug_level_multiplier_azithromycin_when_coadministered_with_rifampicin",
        "drug_level_multiplier_ciprofloxacin_when_coadministered_with_amoxicillin_clavulanate",
        "drug_level_multiplier_ciprofloxacin_when_coadministered_with_erythromycin",
        "drug_level_multiplier_clarithromycin_when_coadministered_with_rifampicin",
        "drug_level_multiplier_levofloxacin_when_coadministered_with_amoxicillin_clavulanate",
        "drug_level_multiplier_levofloxacin_when_coadministered_with_azithromycin",
        "drug_level_multiplier_levofloxacin_when_coadministered_with_rifampicin",
        "drug_level_multiplier_moxifloxacin_when_coadministered_with_rifampicin",
        "mdr_mycobacterium_tuberculosis_africa_adherence_modifier",
        "mdr_mycobacterium_tuberculosis_asia_adherence_modifier",
        "mdr_mycobacterium_tuberculosis_europe_adherence_modifier",
        "mdr_mycobacterium_tuberculosis_north_america_adherence_modifier",
        "mdr_mycobacterium_tuberculosis_oceania_adherence_modifier",
        "mdr_mycobacterium_tuberculosis_south_america_adherence_modifier",
        "mdr_tb_ineffective_treatment_mortality_multiplier",
        "mdr_tb_pre_antibiotic_mortality_multiplier",
    ];

    fn canonical_key_set_sha256(keys: &std::collections::BTreeSet<String>) -> [u8; 32] {
        use sha2::{Digest, Sha256};

        let mut hasher = Sha256::new();
        for key in keys {
            hasher.update(key.as_bytes());
            hasher.update(b"\n");
        }
        hasher.finalize().into()
    }

    let capture = crate::config::ParameterAccessorConsumptionCaptureGuard::start();
    let store = crate::config::parameter_store();
    let _programs = CompiledScientificPrograms::from_store(store, 128, 0.5, 64);
    let capture = capture.finish();

    if std::env::var_os("AMR_K3_050_EMIT_ACCESSOR_MAPPING").is_some() {
        eprintln!(
            "AMR_K3_050_ACCESSOR_SUMMARY\t{}\t{}",
            capture.records().len(),
            capture.canonical_sha256_hex(),
        );
        for row in capture.canonical_rows() {
            eprintln!("AMR_K3_050_ACCESSOR\t{row}");
        }
    }

    // EQ-01 P3: the compiled resistance-dynamics program reads the raw
    // `resistance_combination_minimum_site_effective_activity` through a
    // declared accessor (the unclamped MDR-TB component threshold), which
    // adds exactly one accessor record and one accessor-read source key;
    // that key was previously consumed only by the typed `GlobalScalars`
    // constructor. The four G1/G2 keys add no record here: the legacy
    // `ParameterKeyCache` built inside `V3ScientificProgram` already read
    // them through the identical `required_numeric` record, which is also
    // why they were never in the declared-inert set below. The focused
    // capture after this block proves the engine program itself now reads
    // them.
    assert_eq!(capture.records().len(), 126_132);
    assert_eq!(capture.canonical_sha256(), EXPECTED_ACCESSOR_SHA256);
    assert!(!capture.contains_accessor("undeclared_numeric_value"));
    {
        let science = V3ScientificProgram::from_parameter_store(store);
        let engine_capture = crate::config::ParameterAccessorConsumptionCaptureGuard::start();
        let _resistance = ResistanceDynamicsProgram::from_store(store, &science, 1.0);
        let engine_keys = engine_capture.finish().source_keys("numeric");
        for key in [
            "mdr_mycobacterium_tuberculosis_multi_drug_synergy_threshold",
            "mdr_mycobacterium_tuberculosis_multi_drug_synergy_multiplier",
            "mdr_mycobacterium_tuberculosis_background_drug_effectiveness",
            "microbiome_clearance_probability_on_drug_treatment",
            "resistance_combination_minimum_site_effective_activity",
        ] {
            assert!(
                engine_keys.contains(key),
                "EQ-01 P3: {key} must be read by the compiled engine program"
            );
        }
    }

    let numeric_source_keys = store.numeric_source_keys();
    let string_source_keys = store.string_source_keys();
    let drug_introduction_source_keys = store.drug_introduction_source_keys();
    assert_eq!(numeric_source_keys.len(), 12_104);
    assert_eq!(string_source_keys.len(), 51);
    assert_eq!(drug_introduction_source_keys.len(), 62);

    let accessor_numeric_source_keys = capture.source_keys("numeric");
    let accessor_drug_introduction_source_keys = capture.source_keys("drug_introduction_day");
    // EQ-01 P3: 595 + the raw combination threshold read above.
    assert_eq!(accessor_numeric_source_keys.len(), 596);
    assert!(capture.source_keys("string").is_empty());
    assert_eq!(
        accessor_drug_introduction_source_keys,
        drug_introduction_source_keys
    );

    let constructor_numeric_source_keys = store.constructor_consumed_numeric_source_keys();
    assert_eq!(constructor_numeric_source_keys.len(), 11_347);
    let all_consumed_numeric_source_keys = constructor_numeric_source_keys
        .union(&accessor_numeric_source_keys)
        .cloned()
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(all_consumed_numeric_source_keys.len(), 11_941);
    let unconsumed_numeric_source_keys = numeric_source_keys
        .difference(&all_consumed_numeric_source_keys)
        .cloned()
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(unconsumed_numeric_source_keys.len(), 163);
    assert_eq!(
        canonical_key_set_sha256(&unconsumed_numeric_source_keys),
        EXPECTED_UNCONSUMED_NUMERIC_SHA256
    );

    let mut declared_v1_inert_numeric_keys = EXPLICIT_V1_INERT_NUMERIC_KEYS
        .into_iter()
        .map(str::to_string)
        .collect::<std::collections::BTreeSet<_>>();
    for &bacteria in BACTERIA_LIST.iter() {
        // These three complete 42-bacterium grids were present in the v1 source map but
        // never consumed: the template hook is uncalled and the symptom grids were
        // superseded by typed logistic symptom parameters.
        declared_v1_inert_numeric_keys.insert(format!("{bacteria}_age_effect_scaling"));
        declared_v1_inert_numeric_keys
            .insert(format!("{bacteria}_daily_symptom_onset_probability"));
        declared_v1_inert_numeric_keys.insert(format!("{bacteria}_symptom_onset_level_multiplier"));
    }
    assert_eq!(declared_v1_inert_numeric_keys.len(), 163);
    assert_eq!(
        unconsumed_numeric_source_keys,
        declared_v1_inert_numeric_keys
    );
}

#[test]
fn compiled_scientific_program_digest_tree_is_complete_and_mechanics_independent() {
    let store = crate::config::parameter_store();
    let first = CompiledScientificPrograms::from_store(store, 1, 0.25, 2)
        .compiled_identity(store.matched_baseline_identity_sha256());
    let different_mechanics = CompiledScientificPrograms::from_store(store, 1024, 2.0, 128)
        .compiled_identity(store.matched_baseline_identity_sha256());
    assert_eq!(first, different_mechanics);
    // A saved input with independent native exports gives this test an oracle
    // beyond agreement between two invocations of the same compiler.
    use sha2::{Digest, Sha256};
    let snapshot = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/inputs/amr-config.toml"
    ));
    let normalized = snapshot.replace("\r\n", "\n");
    // The two snapshots differ only in the guidance comments in the configuration file.
    if matches!(
        format!("{:x}", Sha256::digest(normalized.as_bytes())).as_str(),
        "c3235466cad3e41c49b5259aa00cb6b99d658545f91b9d048a29605a3e51611c"
            | "a18ab0ff84dab8cb2ed6bf34c625482aa80692364299d47cd15229e956e5fb94"
    ) {
        assert_eq!(
            store.matched_baseline_identity_sha256_hex(),
            "cda8dfb42f94b5d517976268839d02d50cb02e993afa2e0504434ed920663e9d"
        );
        assert_eq!(
            first.root_sha256_hex(),
            "030b32455e3f92f0c5f7c1fff291fd20fe96eb7e344399feb6047586f3857a41"
        );
    }

    assert_eq!(
        first,
        matched_baseline_compiled_scientific_program_digest_tree()
    );
    assert_eq!(
        first.source_identity_sha256(),
        store.matched_baseline_identity_sha256()
    );
    assert_eq!(
        first
            .leaves()
            .iter()
            .map(|leaf| leaf.component())
            .collect::<Vec<_>>(),
        [
            "acquisition",
            "clinical_progression",
            "core_science",
            "demography",
            "diagnostic_testing",
            "identity_contract",
            "mortality",
            "person_lifecycle",
            "resistance_dynamics",
            "supportive_care",
            "syndrome_acquisition",
            "treatment",
        ]
    );
    assert!(first
        .leaves()
        .iter()
        .all(|leaf| leaf.record_count() > 0 && leaf.value_count() > 0));
    if std::env::var_os("AMR_K3_051_EMIT_COMPILED_IDENTITY").is_some() {
        eprintln!(
            "AMR_K3_051_COMPILED_ROOT\t{}\t{}",
            first.leaves().len(),
            first.root_sha256_hex(),
        );
        for leaf in first.leaves() {
            eprintln!(
                "AMR_K3_051_COMPILED_LEAF\t{}\t{}\t{}\t{}\t{}",
                leaf.component(),
                leaf.record_count(),
                leaf.value_count(),
                leaf.canonical_bytes().len(),
                leaf.sha256_hex(),
            );
        }
    }

    if let Some(output) = std::env::var_os("AMR_K3_051_EXPORT_DIR") {
        first.write_new_artifact_directory_for_test(std::path::Path::new(&output));
    }
}

#[test]
fn reference_compiled_program_preserves_the_reviewed_treatment_delta() {
    // Episode rules add 14 records (16 values) to clinical_progression only.
    // Retain the independently checked treatment leaf and reverse the same
    // flucloxacillin allergy bit below to check every other component.
    let current = reference_compiled_tree_for_test();
    assert_eq!(current.root_sha256_hex(), REFERENCE_COMPILED_ROOT);
    let treatment = current
        .leaves()
        .iter()
        .find(|leaf| leaf.component() == "treatment")
        .unwrap();
    assert_eq!(
        treatment.sha256_hex(),
        "007adfd2b09815d3382545bfb14a91430d89abe5ba76f80fd3de811dd7482616"
    );

    // Reverse just that named bit in a copy of the canonical record.
    // Require a byte-for-byte round trip and every original pin below.
    const BEFORE: u64 = 0x0078_0000_0000_003e;
    const AFTER: u64 = BEFORE | (1 << 58);
    assert_eq!(DRUG_SHORT_NAMES[58], "flucloxacillin");
    let first = current.with_test_allergy_mask(AFTER, BEFORE);
    assert_eq!(first.with_test_allergy_mask(BEFORE, AFTER), current);

    // The root depends on every leaf in order. Community mechanism
    // reversion changed only resistance dynamics. Community resistance
    // dilution changed only acquisition. The unaccepted D9 candidate
    // updated the affected leaves for all 602 governed input values.
    // The prophylaxis-pool correction changed treatment. F20 added the
    // name-resolved C. difficile identity and two bounded progression
    // parameters to acquisition. EQ-01 P2 adopted the original team's
    // 775ab76 model settings as a whole. AMR_K3_051_EMIT_COMPILED_IDENTITY
    // emitted the corresponding values below.
    // EQ-01 P3 added six G2/G1 drug-effect records to resistance dynamics
    // alone (MDR-TB bonus bacterium, minimum count, multiplier, background,
    // raw component threshold and drug-assisted carriage-clearance
    // probability). This changed the root and took that leaf from 33 to
    // 39 records and 10,483 to 10,489 values.
    // N3 compiles the three BL-03R selection-rule thresholds
    // (low-exposure half-saturation, protective-combination and local
    // selection minimum site activities) from the program's store into
    // the resistance-dynamics leaf only (39 -> 42 records, 10,489 ->
    // 10,492 values); every other leaf is unchanged.
    // EQ-01 C1 removes the MDR-TB row from the serious-resistance
    // marker map, changing one byte of the diagnostic_testing leaf
    // (21 records, 109 values, 1,979 bytes unchanged); every other leaf
    // is unchanged and the root re-derives.
    assert_eq!(
        first.root_sha256_hex(),
        "18f0c6b1b11d7977a2e718f2675a3b2840b1dbeeaf1a81b5e3da47c8c5f8bd9a"
    );
    assert_eq!(
        first
            .leaves()
            .iter()
            .map(|leaf| (
                leaf.component(),
                leaf.record_count(),
                leaf.value_count(),
                leaf.canonical_bytes().len(),
                leaf.sha256_hex(),
            ))
            .collect::<Vec<_>>(),
        [
            (
                "acquisition",
                35,
                7_997,
                66_986,
                "b4b6f85e3c2b4c3bef57489416698c6ed3883e90139028af8b2c500a1ebed8bc".to_string()
            ),
            (
                "clinical_progression",
                36,
                517,
                6_725,
                "5f85dad0e9553906d913e5e31acd8640b5d3083f4bf0cf03baed4a76376e277c".to_string()
            ),
            (
                "core_science",
                94,
                544_777,
                3_390_091,
                "ec5c1acc88a92262d4e2d97cc70a81cfc9d4b1d9fcc8c87c946b7b2bc3b307a4".to_string()
            ),
            (
                "demography",
                7,
                438,
                2_528,
                "2b1c8e7378ab54f2b0013a6554ec16f9b9076eecf48d28e424126322e9747541".to_string()
            ),
            (
                "diagnostic_testing",
                21,
                109,
                1_979,
                "84853f9e84e025d25ddb5f4c310dacadf2bc7edbc784a2b2a64a80ebcfe61a47".to_string()
            ),
            (
                "identity_contract",
                2,
                16,
                857,
                "9276d16b47227e00b15090d5b8f0a8a900ece957bcab7ec6d6c0273c391fe835".to_string()
            ),
            (
                "mortality",
                28,
                139,
                3_327,
                "dc91db1d7375db61ff5ed9d7337a38e3d3a7ec521b08c73f5d01b260a0e2fab1".to_string()
            ),
            (
                "person_lifecycle",
                7,
                16,
                787,
                "e1217d6b87df3bc2a5085c568d0e0964bc7291819ba09f5380384e9eef095348".to_string()
            ),
            (
                "resistance_dynamics",
                42,
                10_492,
                87_056,
                "392ee16f6803aa026d919809ffd3f2e10fa7b375705484545e69bf058f684b11".to_string()
            ),
            (
                "supportive_care",
                11,
                78,
                1_065,
                "82c8d5ff925f4fea9fdb0b9391a75a299ab0f394553c3daa9eb14bd77ab98646".to_string()
            ),
            (
                "syndrome_acquisition",
                3,
                463,
                801,
                "45544894f3dc5f42c35bd43d4c1dbaa89e348fa8b2fc2981b8c43ee263befeca".to_string()
            ),
            (
                "treatment",
                80,
                29_095,
                206_885,
                "705b0cc4410533d3aeaf384d986ffbf2f2b9da35ba91e91aedde8df67df02db6".to_string()
            ),
        ]
    );
}

#[test]
fn full_compiled_stack_consumes_one_source_bound_matched_baseline_artifact() {
    let mut map = crate::config::PARAMETERS.clone();
    map.insert("microbiome_majority_threshold".to_string(), 0.875);
    map.insert(
        crate::config::RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY.to_string(),
        0.0,
    );
    map.insert(
        crate::config::RUN_PATHWAY_HGT_MULTIPLIER_KEY.to_string(),
        0.0,
    );
    map.insert(
        "carrier_resistance_inheritance_probability".to_string(),
        0.0,
    );
    map.insert("bacterial_testing_base_rate_per_day".to_string(), 0.0);
    map.insert("resistance_testing_base_rate_per_day".to_string(), 0.0);
    map.insert("drug_evaluation_days_post_infection".to_string(), 13.0);
    map.insert("travel_probability_per_day".to_string(), 0.0);
    map.insert("hospitalization_base_log_odds".to_string(), 100.0);
    map.insert("background_mortality_baseline_log_odds".to_string(), 100.0);
    map.insert("sepsis_age_log_odds_baseline".to_string(), 100.0);
    for (name, value) in &mut map {
        if name.starts_with("demo_")
            || name == "community_human_reservoir_profile_probability"
            || name.ends_with("_community_human_reservoir_profile_probability")
            || name.ends_with("_microbiome_disruption_log_odds")
        {
            *value = 0.0;
        }
    }
    map.insert("demo_asia_age_neg40000_neg36000".to_string(), 1.0);

    let store = crate::config::parameter_store_from_map_for_test(&map);
    let programs = CompiledScientificPrograms::from_store(&store, 128, 0.5, 64);
    let custom_identity = programs.compiled_identity(store.matched_baseline_identity_sha256());
    let default_store = crate::config::parameter_store();
    let default_identity = CompiledScientificPrograms::from_store(default_store, 128, 0.5, 64)
        .compiled_identity(default_store.matched_baseline_identity_sha256());
    assert_ne!(
        custom_identity.root_sha256(),
        default_identity.root_sha256()
    );
    assert!(custom_identity
        .leaves()
        .iter()
        .zip(default_identity.leaves())
        .any(
            |(custom, default)| custom.component() != "identity_contract"
                && custom.sha256() != default.sha256()
        ));

    assert_eq!(
        programs.program.microbiome_majority_threshold().to_bits(),
        0.875_f64.to_bits()
    );
    assert_eq!(
        programs
            .acquisition
            .microbiome_profile_inheritance_probability(0, false, 1.0),
        0.0
    );
    assert_eq!(
        programs
            .acquisition
            .infection_human_reservoir_probability(0, false),
        0.0
    );
    assert_eq!(programs.acquisition.carrier_inheritance_probability(), 0.0);

    let mut saw_positive_hgt_source_probability = false;
    for donor in 0..programs.program.bacteria_count() {
        for recipient in 0..programs.program.bacteria_count() {
            if programs.resistance.hgt_probability(donor, recipient) > 0.0 {
                saw_positive_hgt_source_probability = true;
                assert_eq!(
                    programs.resistance.hgt_mechanism_probability(
                        donor,
                        recipient,
                        true,
                        true,
                        true,
                        true,
                        true,
                        u32::MAX,
                    ),
                    0.0
                );
            }
        }
    }
    assert!(saw_positive_hgt_source_probability);
    assert!(programs.resistance.hgt_envelope_paths().is_empty());

    let testing_rates = programs.testing.daily_rates(100_000);
    let testing_context = TestingContext {
        region: 0,
        hospitalized: false,
        immunodeficient: false,
        has_sepsis: false,
    };
    assert_eq!(
        programs
            .testing
            .bacterial_probability(testing_rates, testing_context),
        0.0
    );
    assert_eq!(
        programs
            .testing
            .resistance_probability(testing_rates, testing_context),
        0.0
    );
    assert_eq!(programs.treatment.drug_evaluation_days(), 13);
    assert_eq!(programs.treatment.microbiome_disruption_input(0), 0.0);
    assert_eq!(programs.lifecycle.travel_probability(0), 0.0);

    assert!(
        programs.care.admission_probability(
            0,
            CareAdmissionContext {
                region_living: 0,
                has_sepsis: false,
                has_severe_symptomatic_infection: false,
                has_serious_resistance: false,
            },
        ) > 0.999_999
    );
    assert!(
        programs.mortality.background_probability(
            0,
            0,
            BackgroundMortalityContext {
                region: 0,
                male: false,
                immunodeficient: false,
                hospitalized: false,
            },
        ) > 0.999_999
    );
    assert!(
        programs.clinical.sepsis_onset_probability(
            0,
            0.0,
            0,
            SepsisOnsetContext {
                age_days: 0,
                region: 0,
                syndrome: 0,
                immunodeficient: false,
                hospitalized: false,
                under_care: true,
                active_infections: 2,
            },
        ) > 0.999_999
    );

    for person in 0..64 {
        let sampled = programs.demography.sample(person, 0x4B33_3034_38);
        assert_eq!(sampled.region_living, Region::Asia as u8);
        assert!((-40_000..-36_000).contains(&sampled.age_days_at_anchor));
    }
    assert_ne!(
        store.matched_baseline_identity_sha256(),
        crate::config::matched_baseline_inputs().matched_baseline_identity_sha256()
    );
}

// ------------------------------------------------------------------
// S50 same-prestate oracle layer T5: the diagnostic-slot state machine
// and result-delay boundary behind the S50/S51 stocks. Shared claim
// boundary in the T-group header of `engine_v3/testing.rs`: behavior-
// layer conformance to pinned governed-v1 semantics only; no
// equivalence, model-output, or empirical-binary claim; v1 RNG
// keying/order stays unpinned (D17 pending). The shard-level
// strip-once semantics are already exercised through the real
// production `strip_infection_clinical_state` in the under-care
// fixtures; the first failing cell name is the discriminator entry.
// ------------------------------------------------------------------

#[test]
fn oracle_t5_diagnostic_slot_lifecycle_cells() {
    let testing = TestingProgram::from_store(crate::config::reference_inputs_for_test());
    let mut diagnostics = DiagnosticStore::default();

    // (a) Identify then clear before any initiation: release returns no
    // result profile, so only the identified stock is released and S51
    // is untouched (the clearance release path releases result-ready
    // only for a completed panel).
    let slot = diagnostics.allocate();
    assert_eq!(
        diagnostics.initiated_day(slot),
        NO_DIAGNOSTIC_DAY,
        "T5.a fresh slot uninitiated"
    );
    assert!(
        !diagnostics.result_profile(slot).is_valid(),
        "T5.a fresh slot result-free"
    );
    let released = diagnostics.release(slot);
    assert!(
        !released.is_valid(),
        "T5.a release-before-initiation returns no result profile"
    );

    // (b) Rebound: the recycled slot is handed out again clean, so a new
    // identification can re-earn the identified stock exactly once.
    let rebound = diagnostics.allocate();
    assert_eq!(rebound, slot, "T5.b slot recycling");
    assert_eq!(
        diagnostics.initiated_day(rebound),
        NO_DIAGNOSTIC_DAY,
        "T5.b recycled slot uninitiated"
    );
    assert_eq!(
        diagnostics.result_error_mask(rebound),
        0,
        "T5.b recycled slot error-free"
    );

    // (c) Initiation alone never publishes: result-ready (S51) moves only
    // when the panel completes.
    diagnostics.initiate(rebound, 25_550);
    assert_eq!(
        diagnostics.initiated_day(rebound),
        25_550,
        "T5.c initiation recorded"
    );
    assert!(
        !diagnostics.result_profile(rebound).is_valid(),
        "T5.c initiation alone leaves no result"
    );

    // (d) Result-delay boundary through the production API: due exactly
    // two days after initiation (delay self-asserted in T2).
    assert!(
        !testing.result_due(25_550, 25_551),
        "T5.d result not due at delay minus one"
    );
    assert!(
        testing.result_due(25_550, 25_552),
        "T5.d result due at exact delay"
    );

    // (e) Completed panel: set_result records profile and error mask,
    // clear_result empties the panel without releasing the slot, and the
    // final release returns the completed result profile.
    let profile = GenotypeProfileId::from_u32(7);
    diagnostics.set_result(rebound, profile, 0x00FF_00FF_00FF_00FF);
    assert_eq!(
        diagnostics.result_profile(rebound).as_u32(),
        7,
        "T5.e result recorded"
    );
    assert_eq!(
        diagnostics.result_error_mask(rebound),
        0x00FF_00FF_00FF_00FF,
        "T5.e error mask recorded"
    );
    let cleared = diagnostics.clear_result(rebound);
    assert_eq!(cleared.as_u32(), 7, "T5.e clear_result returns the profile");
    assert!(
        !diagnostics.result_profile(rebound).is_valid(),
        "T5.e clear_result empties the panel"
    );
    diagnostics.set_result(rebound, profile, 0);
    assert_eq!(
        diagnostics.release(rebound).as_u32(),
        7,
        "T5.e release returns the completed panel"
    );
    assert_eq!(
        diagnostics.active_records(),
        0,
        "T5.e store drains to zero active records"
    );
}
