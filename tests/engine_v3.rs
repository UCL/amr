#![cfg(feature = "engine-v3")]

use amr_project::engine_v3::{
    counter_u64, AlignedColumn, CounterRngKey, GenotypeEpochInitialization, GenotypeEpochRunConfig,
    GenotypeEpochRuntime, GenotypeEpochRuntimeConfig, V3ScientificProgram,
};
use amr_project::simulation::population::{
    bacterium_mechanism_host_is_eligible, mechanism_is_hgt_transferable, ResistanceMechanism,
    BACTERIA_LIST, DRUG_SHORT_NAMES,
};
use std::ffi::OsString;
use std::sync::{Mutex, MutexGuard, OnceLock};

static ENV_VAR_TEST_LOCK: OnceLock<Mutex<()>> = OnceLock::new();

struct EnvVarsGuard {
    previous: Vec<(&'static str, Option<OsString>)>,
    _guard: MutexGuard<'static, ()>,
}

impl EnvVarsGuard {
    fn set(vars: &[(&'static str, &'static str)]) -> Self {
        let guard = ENV_VAR_TEST_LOCK
            .get_or_init(|| Mutex::new(()))
            .lock()
            .expect("env var test lock poisoned");
        let previous = vars
            .iter()
            .map(|(name, _)| (*name, std::env::var_os(name)))
            .collect::<Vec<_>>();
        for (name, value) in vars {
            unsafe {
                std::env::set_var(name, value);
            }
        }
        Self {
            previous,
            _guard: guard,
        }
    }
}

impl Drop for EnvVarsGuard {
    fn drop(&mut self) {
        unsafe {
            for (name, previous) in self.previous.iter().rev() {
                if let Some(previous) = previous {
                    std::env::set_var(name, previous);
                } else {
                    std::env::remove_var(name);
                }
            }
        }
    }
}

#[test]
fn s67_plane_is_retained_when_contextual_env_switches_are_off() {
    // S67 (`any_r_sum_by_bacteria_drug_hospital`) follows the base
    // resistance-summary persistence requirement regardless of
    // AMR_V3_COLLECT_CONTEXTUAL_RESISTANCE_SUMMARY and
    // AMR_V3_PERSIST_CONTEXTUAL_RESISTANCE_SUMMARY. The contextual
    // switches still gate the optional hospital-acquired and
    // hospitalized-positive planes. The guard restores the environment
    // on drop. A shared lock serializes tests that change it.
    let _env = EnvVarsGuard::set(&[
        ("AMR_V3_COLLECT_CONTEXTUAL_RESISTANCE_SUMMARY", "0"),
        ("AMR_V3_PERSIST_CONTEXTUAL_RESISTANCE_SUMMARY", "0"),
        ("AMR_V3_PERSIST_RESISTANCE_SUMMARY", "1"),
    ]);
    let mut runtime = GenotypeEpochRuntime::new(GenotypeEpochRuntimeConfig {
        people: 2_048,
        worker_count: 2,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 1_024,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 2,
        immune_clearance: true,
        steady_state_clearance_replacement: true,
        acquisition_events: true,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 8,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    });
    let report = runtime.run(GenotypeEpochRunConfig {
        passes: 6,
        epoch_start: 25_550,
        seed: 0xC7C7_5EED_0803,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    });
    assert_eq!(report.completed_passes, 6);
    assert_eq!(report.resistance_summaries.len(), 6);
    let pair_count = report.resistance_summaries.layout().pair_count();
    for row_idx in 0..6 {
        let row = report.resistance_summaries.row(row_idx).unwrap();
        assert_eq!(
            row.hospitalized_sum_q_by_pair().len(),
            pair_count,
            "the required S67 plane stays full-width with contextual switches off"
        );
        assert!(
            row.hospital_acquired_sum_by_pair().is_empty(),
            "optional acquisition plane must be absent"
        );
        assert!(
            row.hospitalized_positive_by_pair().is_empty(),
            "optional hospitalized-positive plane must be absent"
        );
    }
    let total_q: u64 = (0..6)
        .map(|row_idx| {
            report
                .resistance_summaries
                .row(row_idx)
                .unwrap()
                .hospitalized_sum_q_by_pair()
                .iter()
                .sum::<u64>()
        })
        .sum();
    assert!(
        total_q > 0,
        "a hospitalized resistant infection in the window must leave a nonzero S67 numerator"
    );
}

#[test]
fn aligned_column_starts_on_cacheline_boundary() {
    let column = AlignedColumn::filled(1024, 7u32);
    assert_eq!(column.alignment_offset(), 0);
    assert_eq!(column.as_slice()[0], 7);
    assert_eq!(column.as_slice()[1023], 7);
}

#[test]
fn scientific_program_projects_canonical_parameters_into_aligned_columns() {
    let program = V3ScientificProgram::from_default_store();

    assert!(program.is_cacheline_aligned());
    assert_eq!(program.bacteria_count(), BACTERIA_LIST.len());
    assert_eq!(program.drug_count(), DRUG_SHORT_NAMES.len());
    assert_eq!(program.mechanism_count(), ResistanceMechanism::all().len());
    assert_eq!(program.region_count(), 7);
    assert_eq!(
        program.pair_count(),
        BACTERIA_LIST.len() * DRUG_SHORT_NAMES.len()
    );
    assert_eq!(
        program.mechanism_bacteria_count(),
        BACTERIA_LIST.len() * ResistanceMechanism::all().len()
    );
    assert!(program
        .drug_decay_per_day_q32()
        .iter()
        .any(|value| *value > 0));
    assert!(program
        .bacteria_base_growth_q20()
        .iter()
        .any(|value| *value != 0));
    assert!(program.pair_potency_q16().iter().any(|value| *value > 0));
    assert!(program
        .pair_initiation_multiplier_q20()
        .iter()
        .any(|value| *value > 0));
    assert!(program
        .bacteria_vaccine_birth_coverage_q32()
        .iter()
        .any(|value| *value > 0));
    assert_eq!(
        program.bacteria_sepsis_age_log_odds_q20().len(),
        BACTERIA_LIST.len() * 4
    );
    assert!(program
        .bacteria_sepsis_age_log_odds_q20()
        .chunks_exact(4)
        .any(|bucket| bucket[0] != bucket[2] || bucket[3] != bucket[2]));
    assert!(program
        .bacteria_lane_pressure_seed_u16()
        .iter()
        .any(|value| *value > 0));
    assert!(program
        .pair_pressure_coeff_u16()
        .iter()
        .any(|value| *value > 0));
    assert!(program
        .pair_resistance_coeff_u16()
        .iter()
        .any(|value| *value > 0));
    assert!(program
        .pair_activity_coeff_u16()
        .iter()
        .any(|value| *value > 0));
    assert!(program
        .pair_exposure_seed_coeff_u16()
        .iter()
        .any(|value| *value > 0));
    assert!(program
        .pair_activity_sub_coeff_u16()
        .iter()
        .any(|value| *value > 0));
    assert!(program
        .drug_introduction_day()
        .iter()
        .any(|value| *value > 0 && *value < u32::MAX));
    assert!(program.mortality_age_linear_log_odds_q20() > 0);
    assert!(program.mortality_age_quadratic_log_odds_q20() >= 0);
    assert!(program.hospitalization_age_linear_log_odds_q20() > 0);
    assert!(program.hospitalization_sepsis_log_odds_q20() > 0);
    assert!(program.hospitalization_symptomatic_log_odds_q20() > 0);
    assert!(program.hospitalization_resistance_log_odds_q20() > 0);
    assert!(program.hospitalization_symptomatic_threshold_q20() > 0);
    assert!(program.hospitalization_recovery_rate_q32() > 0);
    assert!(program.hospitalization_max_days_q20() > 0);
    assert_eq!(program.demographic_cdf_q32().len(), 108);
    assert_eq!(program.demographic_age_min_day().len(), 108);
    assert_eq!(program.demographic_age_span_day().len(), 108);
    assert_eq!(program.demographic_region_index().len(), 108);
    assert_eq!(
        program.demographic_cdf_q32().last().copied(),
        Some(u32::MAX)
    );
    assert!(program
        .demographic_cdf_q32()
        .windows(2)
        .all(|window| window[0] <= window[1]));
    assert!(program
        .demographic_age_span_day()
        .iter()
        .all(|span| *span > 0));
    assert!(program
        .demographic_region_index()
        .iter()
        .all(|region| (*region as usize) < program.region_count()));
    assert_ne!(program.fingerprint(), 0);
}

#[test]
fn scientific_program_uses_stable_pair_and_mechanism_layouts() {
    let program = V3ScientificProgram::from_default_store();
    let drug_count = DRUG_SHORT_NAMES.len();
    let mechanism_count = ResistanceMechanism::all().len();
    let bacteria_idx = 3;
    let drug_idx = 5;
    let mechanism_idx = 7;

    assert_eq!(
        program.pair_index(bacteria_idx, drug_idx),
        bacteria_idx * drug_count + drug_idx
    );
    assert_eq!(
        program.mechanism_bacteria_index(bacteria_idx, mechanism_idx),
        bacteria_idx * mechanism_count + mechanism_idx
    );

    let repeated = V3ScientificProgram::from_default_store();
    assert_eq!(program.fingerprint(), repeated.fingerprint());
}

#[test]
fn counter_rng_is_order_independent_and_stream_separated() {
    let key = CounterRngKey::new(12345);
    let first = key.draw_u64(100, 7, 3, 0);
    let unrelated = key.draw_u64(101, 7, 3, 0);
    let repeated = key.draw_u64(100, 7, 3, 0);
    let other_stream = key.draw_u64(100, 7, 4, 0);

    assert_eq!(first, repeated);
    assert_ne!(first, unrelated);
    assert_ne!(first, other_stream);
    assert_eq!(first, counter_u64(12345, 100, 7, 3, 0));
}

#[test]
fn current_default_emergence_and_status_masks_compile_from_parameter_store() {
    let store = amr_project::config::parameter_store();
    let program = V3ScientificProgram::from_default_store();
    let mechanisms = ResistanceMechanism::all();
    let q32 = program.mechanism_emergence_by_bacteria_q32();
    let unit_to_q32 = |value: f64| (value.clamp(0.0, 1.0) * u32::MAX as f64).round() as u32;

    assert_eq!(program.bacteria_count(), BACTERIA_LIST.len());
    assert_eq!(q32.len(), BACTERIA_LIST.len() * mechanisms.len());
    for bacteria in 0..BACTERIA_LIST.len() {
        let mut expected_host_eligible = 0u64;
        let mut expected_de_novo = 0u64;
        let mut expected_hgt_recipient = 0u64;
        for (mechanism, &kind) in mechanisms.iter().enumerate() {
            let rate = store.bacteria_mechanism_emergence.rate(bacteria, mechanism);
            assert_eq!(
                q32[bacteria * mechanisms.len() + mechanism],
                unit_to_q32(rate),
                "compiled emergence mismatch for {}/{}",
                BACTERIA_LIST[bacteria],
                kind.as_str()
            );

            let bit = 1u64 << mechanism;
            let host_eligible = bacterium_mechanism_host_is_eligible(bacteria, kind);
            if host_eligible {
                expected_host_eligible |= bit;
            }
            if host_eligible && rate > 0.0 {
                expected_de_novo |= bit;
            }
            if host_eligible && mechanism_is_hgt_transferable(kind) {
                expected_hgt_recipient |= bit;
            }
        }

        for (kind, compiled, stored, expected) in [
            (
                "host_eligible",
                program.host_eligible_mechanism_mask(bacteria),
                store.bacteria_mechanism_status.host_eligible_mask(bacteria),
                expected_host_eligible,
            ),
            (
                "de_novo",
                program.de_novo_mechanism_mask(bacteria),
                store.bacteria_mechanism_status.de_novo_mask(bacteria),
                expected_de_novo,
            ),
            (
                "hgt_recipient",
                program.hgt_recipient_mechanism_mask(bacteria),
                store.bacteria_mechanism_status.hgt_recipient_mask(bacteria),
                expected_hgt_recipient,
            ),
        ] {
            assert_eq!(
                stored, expected,
                "parameter-store {kind} mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
            assert_eq!(
                compiled, expected,
                "compiled {kind} mask mismatch for {}",
                BACTERIA_LIST[bacteria]
            );
        }
    }
}

#[test]
fn v1_c2e312_and_ba6e48c_status_fixture_lineage_is_exact() {
    // Historical fixtures are lineage evidence. They must not be compared to
    // a later live calibration; the active default is checked independently above.
    let fixture = include_str!("fixtures/v1_c2e312/derived_status.tsv");
    let mut fixture_masks = std::collections::HashMap::new();
    for line in fixture.lines().skip(1) {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.first() != Some(&"mask") {
            continue;
        }
        assert_eq!(columns.len(), 4, "malformed mask row: {line}");
        let mask = u64::from_str_radix(columns[3], 16)
            .unwrap_or_else(|error| panic!("invalid HEX16 in row {line}: {error}"));
        let previous = fixture_masks.insert((columns[1], columns[2]), mask);
        assert!(previous.is_none(), "duplicate mask row: {line}");
    }
    assert_eq!(fixture_masks.len(), 3 * BACTERIA_LIST.len());
    for &bacteria in &BACTERIA_LIST {
        for kind in ["host_eligible", "de_novo", "hgt_recipient"] {
            assert!(
                fixture_masks.contains_key(&(bacteria, kind)),
                "missing c2e312 fixture mask for {bacteria} {kind}"
            );
        }
    }

    let base_moraxella = *fixture_masks
        .get(&("moraxella_catarrhalis", "de_novo"))
        .expect("c2e312 Moraxella de-novo mask");
    assert_eq!(base_moraxella, 0x00000c028e8ff0c7);
    let moraxella_host = *fixture_masks
        .get(&("moraxella_catarrhalis", "host_eligible"))
        .expect("c2e312 Moraxella host mask");
    let moraxella_hgt = *fixture_masks
        .get(&("moraxella_catarrhalis", "hgt_recipient"))
        .expect("c2e312 Moraxella HGT mask");
    assert_eq!(base_moraxella & (1u64 << 36), 0);
    assert_ne!(moraxella_host & (1u64 << 36), 0);
    assert_ne!(moraxella_hgt & (1u64 << 36), 0);
    let layered_moraxella = base_moraxella | (1u64 << 36);
    assert_eq!(layered_moraxella, 0x00000c128e8ff0c7);

    let ba_fixture = include_str!("fixtures/v1_ba6e48c/emergence_overlay.tsv");
    let zero_crossings = ba_fixture
        .lines()
        .skip(1)
        .filter_map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            assert_eq!(columns.len(), 8, "malformed ba6e48c row: {line}");
            let old_v =
                f64::from_bits(u64::from_str_radix(columns[6], 16).expect("ba6e48c old_bits_hex"));
            let new_v =
                f64::from_bits(u64::from_str_radix(columns[7], 16).expect("ba6e48c new_bits_hex"));
            (old_v == 0.0 && new_v > 0.0).then(|| {
                (
                    columns[1],
                    columns[2].parse::<usize>().expect("mechanism_index"),
                )
            })
        })
        .collect::<Vec<_>>();
    assert_eq!(zero_crossings, [("moraxella_catarrhalis", 36)]);

    let ed_fixture = include_str!("fixtures/v1_ed0243b4/emergence_overlay.tsv");
    for line in ed_fixture.lines().skip(1) {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns.len(), 8, "malformed ed0243b4 row: {line}");
        let old_v =
            f64::from_bits(u64::from_str_radix(columns[6], 16).expect("ed0243b4 old_bits_hex"));
        let new_v =
            f64::from_bits(u64::from_str_radix(columns[7], 16).expect("ed0243b4 new_bits_hex"));
        assert_eq!(
            old_v > 0.0,
            new_v > 0.0,
            "ed0243b4 must not change raw status for {}/{}",
            columns[1],
            columns[3]
        );
    }
}

// Reconstruct the historical overlay arithmetic from fixed inputs.
// A separate test checks the active calibration, which may supersede it.
#[test]
fn v1_ba6e48c_overlay_lineage_consequences_are_exact() {
    let fixture = include_str!("fixtures/v1_ba6e48c/emergence_overlay.tsv");
    let unit_to_q32 = |value: f64| (value.clamp(0.0, 1.0) * u32::MAX as f64).round() as u32;
    let mut cells = Vec::new();
    for line in fixture.lines().skip(1) {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns.len(), 8, "malformed overlay row: {line}");
        let bacteria: usize = columns[0].parse().expect("bacteria_index");
        let mechanism: usize = columns[2].parse().expect("mechanism_index");
        let old_v = f64::from_bits(u64::from_str_radix(columns[6], 16).expect("old_bits_hex"));
        let new_v = f64::from_bits(u64::from_str_radix(columns[7], 16).expect("new_bits_hex"));
        cells.push((bacteria, mechanism, old_v, new_v));
    }
    assert_eq!(cells.len(), 80, "the overlay must carry exactly 80 cells");

    let ed_fixture = include_str!("fixtures/v1_ed0243b4/emergence_overlay.tsv");
    let mut ed_values: std::collections::BTreeMap<(usize, usize), (f64, f64)> =
        std::collections::BTreeMap::new();
    for line in ed_fixture.lines().skip(1) {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns.len(), 8, "malformed ed0243b4 overlay row: {line}");
        let bacteria: usize = columns[0].parse().expect("bacteria_index");
        let mechanism: usize = columns[2].parse().expect("mechanism_index");
        let old_v = f64::from_bits(u64::from_str_radix(columns[6], 16).expect("old_bits_hex"));
        let new_v = f64::from_bits(u64::from_str_radix(columns[7], 16).expect("new_bits_hex"));
        ed_values.insert((bacteria, mechanism), (old_v, new_v));
    }
    assert_eq!(ed_values.len(), 312);

    let (mut zero_positive, mut saturated, mut superseded, mut coincidence) =
        (0usize, 0usize, 0usize, 0usize);
    for (bacteria, mechanism, old_v, ba_new_v) in &cells {
        let final_v = if let Some((ed_old_v, ed_new_v)) = ed_values.get(&(*bacteria, *mechanism)) {
            superseded += 1;
            assert_eq!(
                ba_new_v.to_bits(),
                ed_old_v.to_bits(),
                "overlay chain mismatch for {bacteria}/{mechanism}"
            );
            *ed_new_v
        } else {
            *ba_new_v
        };
        let old_q = unit_to_q32(*old_v);
        let ba_new_q = unit_to_q32(*ba_new_v);
        let final_q = unit_to_q32(final_v);
        if old_q == 0 && ba_new_q > 0 {
            zero_positive += 1;
        }
        if old_q == ba_new_q {
            saturated += 1;
            assert_eq!(old_q, u32::MAX);
            assert_eq!(ba_new_q, u32::MAX);
        }
        if old_q == final_q && final_q != u32::MAX {
            coincidence += 1;
            assert_eq!(BACTERIA_LIST[*bacteria], "haemophilus_influenzae");
        }
    }
    assert_eq!(superseded, 76);
    assert_eq!(zero_positive, 7);
    assert_eq!(saturated, 3);
    assert_eq!(coincidence, 3);

    let moraxella = BACTERIA_LIST
        .iter()
        .position(|&name| name == "moraxella_catarrhalis")
        .expect("moraxella in the axis");
    let (_, _, old_v, new_v) = cells
        .iter()
        .find(|(bacteria, mechanism, _, _)| *bacteria == moraxella && *mechanism == 36)
        .expect("Moraxella mechanism-36 overlay row");
    assert_eq!(*old_v, 0.0);
    assert_eq!(*new_v, 0.03);
}

// The self-contained fixture `tests/fixtures/v1_ba6e48c_lingering_band.md`
// records official `ba6e48c` behavior for reacquisition in the lingering
// band. The fixture includes keyed source identities and twenty-one
// verbatim source regions. These cover eligibility, replacement
// assignment, the existing-arm activity
// recompute, the emission and scientific application, the `INFECTION_EPS`
// definition, the arm transition with `is_infected = true`, the post-route
// `if is_infected` application wrapper, the strict 0.0001 physical-clearance
// comparison, the clearance state zeroing, the post-route safety block and
// clearance arming, the sepsis-onset gate, the lingering-sepsis clear, the
// active-infection discharge definition, the H. pylori co-infection gate,
// active-gated failure selection, the unique active-symptomatic syndrome
// collection, the strict cessation threshold, death attribution, and the
// active resistance/MIC/mechanism/profile-publication captures), each pinned
// by SHA-256 of its exact bytes. This test detects fixture drift.
// Verifying the excerpts against the original Git objects requires the
// historical repository. The fixture describes that separate check.
#[test]
fn v1_lingering_band_oracle_binds_ba6e48c_source() {
    use sha2::{Digest, Sha256};
    use std::path::PathBuf;

    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/v1_ba6e48c_lingering_band.md");
    let text = std::fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("fixture {} readable: {error}", path.display()));
    let expected_identities: [(&str, &str); 9] = [
        ("commit:tip", "ba6e48c225ff25314a205315f77aa2a36901b204"),
        (
            "commit:direct_parent",
            "c2e3122816321a9147434d1400e11896f3c4252a",
        ),
        ("tree:tip", "a900a68410a0481b9c0b54244a869faeba36220a"),
        (
            "tree:direct_parent",
            "52254db41fa0303939ee04844e1ed366602ae969",
        ),
        (
            "blob:tip:src/rules/mod.rs",
            "7818b6a2c80ca12ab17f7a0bd7ff5ad537a9d42e",
        ),
        (
            "blob:direct_parent:src/rules/mod.rs",
            "7818b6a2c80ca12ab17f7a0bd7ff5ad537a9d42e",
        ),
        (
            "blob:tip:src/simulation/population.rs",
            "5438be066ba20626e2a9e54a1614d7e9289c834f",
        ),
        (
            "blob:tip:src/simulation/simulation.rs",
            "ab6a407a3d5c22b7aa26321ef95baf919a9c984e",
        ),
        (
            "bundle:official-v1-ba6e48c.bundle",
            "ca6e534df42e069a6cfdfb905675a1363045e55b3732e6c17f3eacf7d06f59d9",
        ),
    ];
    let mut identities: std::collections::BTreeMap<String, String> =
        std::collections::BTreeMap::new();
    for line in text.lines() {
        let Some(rest) = line.strip_prefix("- ") else {
            continue;
        };
        let Some((key, value)) = rest.split_once(" = `") else {
            continue;
        };
        let Some(hex) = value.strip_suffix('`') else {
            continue;
        };
        if hex.len() == 40 || hex.len() == 64 {
            identities.insert(key.to_string(), hex.to_string());
        }
    }
    assert_eq!(
        identities.len(),
        expected_identities.len(),
        "the keyed identity block must carry exactly the nine role-labelled identities"
    );
    for (key, hex) in &expected_identities {
        assert_eq!(
            identities.get(*key).map(String::as_str),
            Some(*hex),
            "keyed identity {key} drifted or swapped"
        );
    }
    // Extract the twenty-one fenced code blocks; block text is each line plus "\n".
    let mut blocks: Vec<String> = Vec::new();
    let mut current: Option<String> = None;
    for line in text.lines() {
        match (line.starts_with("```"), current.is_some()) {
            (true, false) => current = Some(String::new()),
            (true, true) => blocks.push(current.take().expect("open block")),
            (false, true) => {
                let block = current.as_mut().expect("open block");
                block.push_str(line);
                block.push('\n');
            }
            (false, false) => {}
        }
    }
    assert_eq!(
        blocks.len(),
        21,
        "fixture carries exactly twenty-one source regions"
    );
    let hash = |bytes: &[u8]| format!("{:x}", Sha256::digest(bytes));
    let expected_hashes = [
        "b25d795a66b316a2373491a4a265629ff8f773ff57b5a7da8d2b275373b16a2c",
        "e2b8c2c0fa5a5814230437ad40e90bd7334107af7baaa27ebed7d4a369d25017",
        "95805d6fbee2fc43b166df487de83b133e19797012d8288e2c14d5bdf52cf937",
        "06421c20e890fbfc0ecf80f5770f467dda2cd814e49d2d7c71cfcff3a2bfea62",
        "1c753b399c6cb0a2144cea5206f7bfa6b253b19bd4515b165b8c518c7ee899fb",
        "ef4b4f9c43c30578fe005c217653db25fc25dfffd4ab268d0adc085e4445146c",
        "7d67a91d687955e7113b3e753a5e8f2fd64f6be86a43b56dcf7d7f1380e6ec5d",
        "b45b0519ab8c86a17f649ed26f3f5bd73e1ba51ec09b391ddfa4e494091ea59a",
        "50775e744a8266d348a66d37ee516368a5fbceaffebe79d0bbbd2e642d8db766",
        "f74036daa70577b11eeeaa201e98911fce0827281e21187d14f98a7a1c7a7cdf",
        "0b757990e03f4cd47edbb6bd19490178f8a0fe2f9e80257284a99d7f8575801d",
        "96ed43ef1a0d1f65d19aabab0769938d532cc01e607bedd3d4eb3fe45e4d2900",
        "84f649232e1343af1771fb6fd30f0f929f5ea73c028529f4860250f725647d40",
        "f23813c96066fef06b588df88bd9e74636ccb8ad75bd134dcdf949bdae5da89e",
        "a1a0e4bdc6994d511684c8e5fe8376cf46ea5c3ea884de6e5fd48448b668a5fe",
        "12b7db08d03254f3a8321ca06c6e5b940db48db02d4d38068c79c0abde648e66",
        "f08d49da8d59abc20c3e1e3c537718566c1ca542615b684c73f9b9dbba62deea",
        "96c9582f178b90477e74a61af1b4e538631b4f0e71db8637f2c26e64ebf44532",
        "41dfed9c1d80a9bf6a9ef6621e41292386f6976992620b4548d9cd999f42f35c",
        "1972dba123768df543ceb6fd099667fadce6f8ff68e0ab7e41019035f8cf308a",
        "947287aff1025f3a0ba9d1a7a50b8e084705e5d3107676c830164f52e380e304",
    ];
    for (index, (block, pinned)) in blocks.iter().zip(expected_hashes.iter()).enumerate() {
        assert_eq!(
            hash(block.as_bytes()),
            *pinned,
            "route block {index} drifted from the official ba6e48c bytes"
        );
    }
    // Check the within-day activity rule and the handling of stored numerators.
    assert!(blocks[0].contains("Every numerator and denominator uses this same within-day state"));
    assert!(blocks[0].contains("individual.level[b_idx] > INFECTION_EPS"));
    assert!(blocks[1].contains("existing_therapy_prevents_incoming_infection"));
    assert!(blocks[1]
        .contains("individual.level[b_idx] = store.bacteria.initial_infection_level(b_idx);"));
    assert!(blocks[1].contains("individual.date_last_infected[b_idx] = time_step as i32;"));
    assert!(
        !blocks[1].contains("activity_r ="),
        "the replacement assignment must not touch the stored numerator"
    );
    assert!(blocks[2].contains("resistance_data.activity_r = store_float("));
    assert!(blocks[3].contains("total_reduction_due_to_antibiotic = observation.activity_sum;"));
    assert!(blocks[3].contains("events.applied_activity.push(observation);"));
    // Follow the infection branch through application, clearance and sepsis reset.
    assert!(blocks[4].contains("pub const INFECTION_EPS: f64 = 0.001;"));
    assert!(blocks[5].contains("is_infected = true;"));
    assert!(blocks[5].contains("} else {"));
    assert!(blocks[5].contains("Existing infection progression."));
    assert!(blocks[6].contains("if is_infected {"));
    assert!(blocks[7].contains("new_bacteria_level < 0.0001"));
    assert!(blocks[8].contains("resistance_data.activity_r = store_float(0.0);"));
    assert!(blocks[8].contains("individual.level[b_idx] = 0.0;"));
    assert!(blocks[9].contains("if !is_infected {"));
    assert!(blocks[9].contains("individual.test_identified_infection[b_idx] = false;"));
    assert!(blocks[9].contains("individual.infection_has_caused_symptoms[b_idx] = false;"));
    assert!(blocks[9].contains("individual.clearance_ready_day[b_idx] = -1;"));
    assert!(blocks[9].contains("individual.clearance_hazard[b_idx] = 0.0;"));
    assert!(blocks[10].contains("if current_level > 0.0 {"));
    assert!(blocks[11].contains("individual.level[b_idx] <= INFECTION_EPS"));
    assert!(blocks[11].contains("individual.sepsis[b_idx] = false;"));
    // Check which active records can influence care, death attribution and outputs.
    assert!(blocks[12].contains("individual.level.iter().any(|&lvl| lvl > INFECTION_EPS)"));
    assert!(blocks[13].contains("idx != b_idx && level > INFECTION_EPS"));
    assert!(blocks[13].contains("helicobacter_pylori"));
    assert!(blocks[14].contains("individual.level[b_idx] <= INFECTION_EPS"));
    assert!(blocks[14].contains("failure_documented = true;"));
    assert!(blocks[15].contains("fn collect_active_symptomatic_syndromes"));
    assert!(blocks[15].contains("individual.level[b_idx] <= INFECTION_EPS"));
    assert!(blocks[15].contains("!buffer[..len].contains(&syndrome_id)"));
    assert!(blocks[16].contains("individual.level[b_idx] > 0.0001"));
    assert!(blocks[17].contains("individual.level[b_idx] > INFECTION_EPS"));
    assert!(blocks[17].contains("lt.deaths_by_bacteria[b_idx] += 1;"));
    assert!(blocks[18].contains("individual.level[b_idx] > INFECTION_EPS"));
    assert!(blocks[18].contains("lt.mic_sum_by_bacteria_drug[base + d_idx] += mic;"));
    assert!(blocks[19].contains("lt.infected_with_bacteria_and_mechanism[flat_idx] += 1;"));
    assert!(blocks[20].contains("lt.mechanism_profiles.record("));
}

// Reconstruct the historical ed0243b4 overlay consequences solely
// from the c2e312 -> ba6e48c -> ed0243b4 fixture chain.
#[test]
fn v1_ed0243b4_overlay_consequences_are_exact() {
    let fixture = include_str!("fixtures/v1_ed0243b4/emergence_overlay.tsv");
    let unit_to_q32 = |value: f64| (value.clamp(0.0, 1.0) * u32::MAX as f64).round() as u32;
    let mut cells = Vec::new();
    for line in fixture.lines().skip(1) {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns.len(), 8, "malformed overlay row: {line}");
        let bacteria: usize = columns[0].parse().expect("bacteria_index");
        let mechanism: usize = columns[2].parse().expect("mechanism_index");
        let old_v = f64::from_bits(u64::from_str_radix(columns[6], 16).expect("old_bits_hex"));
        let new_v = f64::from_bits(u64::from_str_radix(columns[7], 16).expect("new_bits_hex"));
        cells.push((bacteria, mechanism, old_v, new_v));
    }
    assert_eq!(cells.len(), 312, "the overlay must carry exactly 312 cells");

    let (mut zero_positive, mut saturated) = (0usize, 0usize);
    for (_, _, old_v, new_v) in &cells {
        let old_q = unit_to_q32(*old_v);
        let new_q = unit_to_q32(*new_v);
        assert_eq!(*old_v > 0.0, *new_v > 0.0, "raw status must not change");
        if old_q == 0 && new_q > 0 {
            zero_positive += 1;
        }
        if old_q == new_q {
            saturated += 1;
            assert_eq!(old_q, u32::MAX);
            assert_eq!(new_q, u32::MAX);
        }
    }
    assert_eq!(zero_positive, 9);
    assert_eq!(saturated, 12);

    let base_fixture = include_str!("fixtures/v1_c2e312/emergence_grid.tsv");
    let mut historical = std::collections::BTreeMap::<(String, String), f64>::new();
    for line in base_fixture.lines().skip(1) {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns.len(), 4, "malformed c2e312 emergence row: {line}");
        let value =
            f64::from_bits(u64::from_str_radix(columns[3], 16).expect("c2e312 rate_bits_hex"));
        assert!(
            historical
                .insert((columns[0].to_string(), columns[1].to_string()), value)
                .is_none(),
            "duplicate c2e312 emergence row"
        );
    }
    assert_eq!(
        historical.len(),
        BACTERIA_LIST.len() * ResistanceMechanism::all().len()
    );

    let ba_fixture = include_str!("fixtures/v1_ba6e48c/emergence_overlay.tsv");
    for line in ba_fixture.lines().skip(1) {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns.len(), 8, "malformed ba6e48c overlay row: {line}");
        let old_v =
            f64::from_bits(u64::from_str_radix(columns[6], 16).expect("ba6e48c old_bits_hex"));
        let new_v =
            f64::from_bits(u64::from_str_radix(columns[7], 16).expect("ba6e48c new_bits_hex"));
        let key = (columns[1].to_string(), columns[3].to_string());
        let value = historical.get_mut(&key).expect("ba6e48c cell in base grid");
        assert_eq!(value.to_bits(), old_v.to_bits(), "ba6e48c chain mismatch");
        *value = new_v;
    }

    let narrow = "enzyme_narrow_spectrum_gram_negative_penicillinase";
    let q32_positive_hosts = |grid: &std::collections::BTreeMap<(String, String), f64>| {
        grid.iter()
            .filter(|((_, mechanism), value)| mechanism == narrow && unit_to_q32(**value) > 0)
            .count()
    };
    assert_eq!(q32_positive_hosts(&historical), 7);
    let proteus_key = ("proteus_spp.".to_string(), narrow.to_string());
    let proteus_before = *historical
        .get(&proteus_key)
        .expect("Proteus narrow-spectrum base cell");
    assert!(proteus_before > 0.0);
    assert_eq!(unit_to_q32(proteus_before), 0);

    for (bacteria, mechanism, old_v, new_v) in &cells {
        let key = (
            BACTERIA_LIST[*bacteria].to_string(),
            ResistanceMechanism::all()[*mechanism].as_str().to_string(),
        );
        let value = historical
            .get_mut(&key)
            .expect("ed0243b4 cell in layered grid");
        assert_eq!(value.to_bits(), old_v.to_bits(), "ed0243b4 chain mismatch");
        *value = *new_v;
    }
    assert_eq!(q32_positive_hosts(&historical), 8);
    let proteus_after = *historical
        .get(&proteus_key)
        .expect("Proteus narrow-spectrum final cell");
    assert!(proteus_after > 0.0);
    assert!(unit_to_q32(proteus_after) > 0);
}
