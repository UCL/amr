//! Fixture-lineage and active-default validation for the v3 resistance
//! substrate. The EQ-01 P2 package adopted the original team's current
//! upstream-775ab76 model-read settings as a whole; the live potency surface
//! and applicability cube are bound to the adopted-basis oracle fixtures in
//! `tests/fixtures/v1_775ab76/` (provenance in its ENCODING.md). The
//! historical c2e312/ba6e48c/ed0243b4 fixture lineages in
//! `tests/fixtures/v1_c2e312/` and siblings remain the immutable historical
//! record and are validated as fixture lineages; current defaults are also
//! validated separately against the live parameter map and public eligibility
//! rules.
//!
//! - Layer A recomputes each calibration-stable canonical substrate byte
//!   string from compiled v3 data (`V3ScientificProgram`,
//!   `rules::ParameterKeyCache`, and the live `PARAMETERS` map) and pins its
//!   SHA-256 to hand-reviewed constants copied from `EXPECTED_HASHES.json`.
//! - Layer B compares calibration-stable surfaces cell-by-cell and validates
//!   varying historical and active surfaces under their separate contracts.
//! - Layer C proves the comparison harness is load-bearing with
//!   mutation-sensitive negative tests.
//! - Layer D guards the `DailyGenotypeDetailSummaryLayout` bacteria×mechanism
//!   identity surface (S44) against dimension/order drift.
//!
//! - Layer E pins the fixture byte/manifest contract itself: every managed
//!   file is UTF-8 LF with exactly one terminal LF, `MANIFEST.sha256` matches
//!   its pinned raw hash and manages exactly the files present, and
//!   `SOURCE_IDENTITIES.sha256` matches the pinned official commit/tree/blob
//!   identities. `.gitattributes` forces `eol=lf` for the fixture directory so
//!   this contract survives a clean `core.autocrlf=true` checkout.

use amr_project::config::{
    parameter_store, BacteriumMechanismStatus, PARAMETERS, RUN_PATHWAY_HGT_MULTIPLIER_KEY,
    RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY,
    RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY, RUN_PATHWAY_RATCHET_ENABLED_KEY,
    RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY,
};
use amr_project::engine_v3::daily_summary::DailyGenotypeDetailSummaryLayout;
use amr_project::engine_v3::science::V3ScientificProgram;
use amr_project::rules::{mechanism_applies_to_drug, ParameterKeyCache};
use amr_project::simulation::population::{
    bacterium_mechanism_host_is_eligible, mechanism_is_hgt_transferable, DrugClass,
    ResistanceMechanism, BACTERIA_LIST, DRUG_CLASS_LOOKUP, DRUG_SHORT_NAMES,
};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;
use std::sync::OnceLock;

// Hand-reviewed canonical identities copied from
// tests/fixtures/v1_c2e312/EXPECTED_HASHES.json (tip
// c2e3122816321a9147434d1400e11896f3c4252a). Verified offline against the
// fixture bytes before pinning; do not edit to silence a failure.
const PINNED_MECHANISM_NAMES_SHA256: &str =
    "7f804c19fcbc84ba21eee2bfa67c99e6fc40e9d7731a3e2ebaf69a54434b3865";
const PINNED_HOST_MASK_ROWS_SHA256: &str =
    "821ddaf852304f5fd4464d33df9369c85c6e7d67995ec50819c61b060dedd56a";
const PINNED_MECHANISM_DRUG_EFFECT_SURFACE_SHA256: &str =
    "83211adae70853991cbbdfbb20a99873415a21c8f6537c5b20a9df4ead27a443";
const PINNED_POTENCY_SURFACE_SHA256: &str =
    "46287521cbec5be764ebd57e5dc4ea2e4b18dc41e3a5a520505705a8e62a8173";
const PINNED_CONFIG_KEYS_ACTIVE_SHA256: &str =
    "ddff0862a2fdfe63109a32bf5598033ddcbb41e7d75273dabd7f90c667277870";
const PINNED_APPLICABILITY_CUBE_SHA256: &str =
    "b4e7f06ad25cacfd3a26a2eabecf1392833e5f2e3571c39a3bf259e1bd077053";
const PINNED_DERIVED_STATUS_MASKS_SHA256: &str =
    "e5e73e5d5dd70e11d90bfdd0a77663b3bec821791db20129b809fab21a8de400";
// The c2e312+ba6e48c derived-status mask sets bit 36 in the Moraxella
// de_novo row. The canonical mask was verified offline before pinning.
const PINNED_DERIVED_STATUS_MASKS_BA6E48C_SHA256: &str =
    "3632e51c2893dbdda0ad40939a172e50208e005c4a2e8e4f0fbe00456384beca";

// EQ-01 P2 adopted-basis oracle constants (fixtures tests/fixtures/v1_775ab76/):
// the potency surface and applicability cube under the original team's current
// upstream-775ab76 settings, adopted as a whole. Each surface is pinned to a
// value computed two independent ways and required to agree byte-for-byte: the
// V3 typed-store and ParameterKeyCache dump from the adopted build, and
// an independent stdlib-Python recomputation from the parsed sources and the
// adopted runtime map (the same port reproduces the v1_c2e312 fixtures
// byte-for-byte). The byte-identity probe matched the adopted input
// map to 775ab76's canonical matched-baseline artifact with SHA-256
// 3fdd0d4b1418236f8cea7c079b4ce7f250c9f72c8db2664e15f0c6ab136c2385.
const PINNED_P2_775AB76_POTENCY_SURFACE_SHA256: &str =
    "fb32d87260570b21c1438b96780c0ab5250c52c02c363189d7ba26ea917ef45e";
const PINNED_P2_775AB76_APPLICABILITY_CUBE_SHA256: &str =
    "0b57212cbce6bd0e2a8f8c078efd0cc574699dab0a8868934948e35aa7cec59e";
const EXPECTED_P2_775AB76_APPLICABLE_CELLS: usize = 5_731;

// Pinned raw byte hash of MANIFEST.sha256 itself (the manifest cannot hash
// itself). Verified offline against the fixture bytes before pinning.
const PINNED_MANIFEST_RAW_SHA256: &str =
    "ffa45d9a2955d25cc6fbb915b0cad9921240e9b498425b173e8e0536ee67fb11";

// Pinned official source identities (SOURCE_IDENTITIES.sha256; verified
// against `git rev-parse` output before pinning — recomputed, not copied).
const PINNED_TIP_COMMIT: &str = "c2e3122816321a9147434d1400e11896f3c4252a";
const PINNED_BASE_COMMIT: &str = "13e99a3f3d0f352b0ce3c3f0845f3c4eef3d56ce";
const PINNED_TIP_TREE: &str = "52254db41fa0303939ee04844e1ed366602ae969";
const PINNED_BASE_TREE: &str = "2daffbeea9be4633bddef06130f5ad8e84f7299a";
const PINNED_SOURCE_BLOBS: [(&str, &str, &str); 8] = [
    (
        "c2e3122816321a9147434d1400e11896f3c4252a",
        "src/simulation/population.rs",
        "5438be066ba20626e2a9e54a1614d7e9289c834f",
    ),
    (
        "c2e3122816321a9147434d1400e11896f3c4252a",
        "src/config.rs",
        "31c28769a2c8fb55588e64d2142d5de0a0935105",
    ),
    (
        "c2e3122816321a9147434d1400e11896f3c4252a",
        "src/rules/mod.rs",
        "7818b6a2c80ca12ab17f7a0bd7ff5ad537a9d42e",
    ),
    (
        "c2e3122816321a9147434d1400e11896f3c4252a",
        "tests/config_invariants.rs",
        "49fb59165886324964964b22f801b5333400e2ca",
    ),
    (
        "c2e3122816321a9147434d1400e11896f3c4252a",
        "data/model_potency_matrix.csv",
        "c614a00c6d83e5250d029afea0255aba1e554261",
    ),
    (
        "13e99a3f3d0f352b0ce3c3f0845f3c4eef3d56ce",
        "src/simulation/population.rs",
        "5c72eeb5191d9f777827e4feddc852cf1ff153d4",
    ),
    (
        "13e99a3f3d0f352b0ce3c3f0845f3c4eef3d56ce",
        "src/config.rs",
        "4d37e9f1959a55ade2bf7785a30c9ef775321cfe",
    ),
    (
        "13e99a3f3d0f352b0ce3c3f0845f3c4eef3d56ce",
        "src/rules/mod.rs",
        "589fb830884a687d7c830784b909b4eff4c392b0",
    ),
];

// Reviewed substrate dimensions (EXPECTED_HASHES.json `counts`).
const EXPECTED_MECHANISM_COUNT: usize = 46;
const EXPECTED_BACTERIA_COUNT: usize = 42;
const EXPECTED_DRUG_COUNT: usize = 62;
const EXPECTED_DRUG_CLASS_COUNT: usize = 39;
const EXPECTED_EMERGENCE_CELLS: usize = 1_932;
const EXPECTED_POTENCY_CELLS: usize = 2_604;
const EXPECTED_APPLICABLE_CELLS: usize = 5_535;
const EXPECTED_ACTIVE_CONFIG_KEYS: usize = 7_834;
const EXPECTED_ROUTE_PAIRS: usize = 358;

// Pin the reviewed `deltas` in EXPECTED_HASHES.json for direct parent
// 13e99a3 and tip c2e312. The extractor recomputes each value from the
// parsed official sources and rejects any mismatch. This independent
// copy detects changes to the generated file.
const EXPECTED_DELTA_PARAMETER_VALUE_CHANGES: usize = 487;
const EXPECTED_DELTA_EMERGENCE_RATE_CHANGES: usize = 478;
const EXPECTED_DELTA_ENHANCEMENT_CHANGES: usize = 9;
const EXPECTED_DELTA_ACTIVE_KEYS_PARENT: usize = 7_833;
const EXPECTED_DELTA_ACTIVE_KEYS_TIP: usize = 7_834;
const EXPECTED_DELTA_ACTIVE_KEYS_ADDED: usize = 1;
const EXPECTED_DELTA_ACTIVE_KEYS_REMOVED: usize = 0;
const EXPECTED_DELTA_REMOVED_COMMENTED_REMNANTS: usize = 12;
const EXPECTED_DELTA_ROUTE_PAIRS_PARENT: usize = 361;
const EXPECTED_DELTA_ROUTE_PAIRS_TIP: usize = 358;
const EXPECTED_DELTA_APPLICABLE_CELLS_PARENT: usize = 5_585;
const EXPECTED_DELTA_APPLICABLE_CELLS_TIP: usize = 5_535;
const EXPECTED_DELTA_POTENCY_DIFF_CELLS: usize = 0;

// PREVIOUS_FROZEN_SUBSTRATE identifies the earlier frozen snapshot.
// Pin the raw bytes of tests/fixtures/v1_54513895/MANIFEST.sha256
// so the continuity check cannot silently use a changed manifest.
const PINNED_545_MANIFEST_RAW_SHA256: &str =
    "7fdef5d05400c308a32b4ad7f38497740f0f66b3208d50d30437480a4e4d2c93";

// Official `ba6e48c` ("Retune underrepresented resistance routes") has
// direct parent c2e312, verified with `git rev-parse ba6e48c^`. Its
// 80-cell emergence overlay applies to that base. The exact one-file
// 80/80 upstream diff establishes the unchanged complement without
// duplicating it here. The reviewed identities come from
// tests/fixtures/v1_ba6e48c/{EXPECTED_HASHES.json,SOURCE_IDENTITIES.sha256,
// MANIFEST.sha256} and were verified offline before pinning.
const BA6E48C_TIP_COMMIT: &str = "ba6e48c225ff25314a205315f77aa2a36901b204";
const BA6E48C_TIP_TREE: &str = "a900a68410a0481b9c0b54244a869faeba36220a";
const BA6E48C_BUNDLE_SHA256: &str =
    "ca6e534df42e069a6cfdfb905675a1363045e55b3732e6c17f3eacf7d06f59d9";
const PINNED_BA6E48C_MANIFEST_RAW_SHA256: &str =
    "585c6fbd2070220cf5348a8f71209817ae7b416db24334403d99d2bf622b9da7";
const PINNED_BA6E48C_CANONICAL_OVERLAY_SHA256: &str =
    "e522e55fdbdd9442b278b393aa598dcef47cb078e23312e5cc361c8028aeec5e";
const EXPECTED_BA6E48C_CHANGED_CELLS: usize = 80;
const EXPECTED_BA6E48C_Q32_CHANGED: usize = 77;
const EXPECTED_BA6E48C_Q32_SATURATED_UNCHANGED: usize = 3;
const EXPECTED_BA6E48C_Q32_ZERO_TO_POSITIVE: usize = 7;
const EXPECTED_BA6E48C_GROUPS: [(&str, usize); 6] = [
    ("invasive_non-typhoidal_salmonella_spp.", 14),
    ("moraxella_catarrhalis", 11),
    ("haemophilus_influenzae", 16),
    ("enterococcus_faecalis", 14),
    ("enterococcus_faecium", 13),
    ("bacteroides_fragilis", 12),
];
// The one derived-status consequence: Moraxella mechanism 36
// (enzyme_narrow_spectrum_gram_negative_penicillinase, HGT-transferable)
// transitions HgtOnly -> DeNovo.
const BA6E48C_TRANSITION_BACTERIA: &str = "moraxella_catarrhalis";
const BA6E48C_TRANSITION_MECHANISM: usize = 36;
const BA6E48C_OLD_DE_NOVO_MASK: u64 = 0x0000_0c02_8e8f_f0c7;
const BA6E48C_NEW_DE_NOVO_MASK: u64 = 0x0000_0c12_8e8f_f0c7;

/// The 7 substrate globals, in the extractor's SUBSTRATE_GLOBALS order
/// (scripts/extract_v1_resistance_substrate_c2e312.py:50-58).
const SUBSTRATE_GLOBALS: [&str; 7] = [
    "minimal_potency_threshold_for_drug_selection",
    "multi_drug_penalty_threshold_num_drugs",
    "resistance_development_inhibition_single_drug",
    "resistance_development_inhibition_partial_cross",
    "mechanism_assignment_probability_on_any_r_gain",
    "majority_r_evolution_rate_per_day_when_drug_present",
    "microbiome_majority_threshold",
];

/// The 5 RUN_PATHWAY_* runtime pathway-control keys of the tip oracle
/// (extractor PATHWAY_CONTROL_CONSTS). This tree defines further
/// RUN_PATHWAY_* consts, but only these 5 are inserted into PARAMETERS.
const PATHWAY_KEYS: [&str; 5] = [
    RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY,
    RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY,
    RUN_PATHWAY_HGT_MULTIPLIER_KEY,
    RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY,
    RUN_PATHWAY_RATCHET_ENABLED_KEY,
];

const MISSPELLED_BURKHOLDERA_KEY: &str =
    "bacteria_burkholdera_cepacia_complex_mechanism_efflux_mtr_cde_emergence_rate";
const CORRECT_BURKHOLDERIA_KEY: &str =
    "bacteria_burkholderia_cepacia_complex_mechanism_efflux_mtr_cde_emergence_rate";

// ---------------------------------------------------------------------------
// Shared compiled-state and fixture loaders
// ---------------------------------------------------------------------------

static PROGRAM: OnceLock<V3ScientificProgram> = OnceLock::new();

fn program() -> &'static V3ScientificProgram {
    PROGRAM.get_or_init(|| V3ScientificProgram::from_parameter_store(parameter_store()))
}

static KEY_CACHE: OnceLock<ParameterKeyCache> = OnceLock::new();

fn key_cache() -> &'static ParameterKeyCache {
    KEY_CACHE.get_or_init(ParameterKeyCache::new)
}

fn fixture_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("v1_c2e312")
}

fn read_fixture(name: &str) -> String {
    let path = fixture_dir().join(name);
    std::fs::read_to_string(&path)
        .unwrap_or_else(|error| panic!("failed to read fixture {}: {error}", path.display()))
}

fn adopted_fixture_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("v1_775ab76")
}

/// The EQ-01 P2 adopted-basis surfaces (the original team's current upstream
/// 775ab76 settings, adopted as a whole), loaded from
/// `tests/fixtures/v1_775ab76/` with the same encodings as v1_c2e312.
struct AdoptedSurfaces {
    potency_bits: Vec<u64>,
    cube_rows: Vec<String>,
    cube_total_applicable: usize,
}

static ADOPTED_SURFACES: OnceLock<AdoptedSurfaces> = OnceLock::new();

fn adopted_surfaces() -> &'static AdoptedSurfaces {
    ADOPTED_SURFACES.get_or_init(|| {
        let text = std::fs::read_to_string(adopted_fixture_dir().join("potency.tsv"))
            .expect("adopted potency.tsv readable");
        let mut lines = text.lines();
        assert_eq!(
            lines.next(),
            Some("bacteria_index\tbacteria\tdrug_index\tdrug\tpotency_decimal\tpotency_bits_hex"),
            "adopted potency.tsv header drift"
        );
        let mut potency_bits = Vec::new();
        for (row, line) in lines.enumerate() {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 6, "malformed adopted potency.tsv row: {line}");
            let expected_bacteria = row / EXPECTED_DRUG_COUNT;
            let expected_drug = row % EXPECTED_DRUG_COUNT;
            assert_eq!(cols[0].parse::<usize>().unwrap(), expected_bacteria);
            assert_eq!(cols[1], BACTERIA_LIST[expected_bacteria]);
            assert_eq!(cols[2].parse::<usize>().unwrap(), expected_drug);
            assert_eq!(cols[3], DRUG_SHORT_NAMES[expected_drug]);
            potency_bits.push(parse_bits_hex(cols[5], "adopted potency.tsv"));
        }
        assert_eq!(potency_bits.len(), EXPECTED_POTENCY_CELLS);

        let text =
            std::fs::read_to_string(adopted_fixture_dir().join("applicability_cube.bin.txt"))
                .expect("adopted applicability_cube.bin.txt readable");
        let mut cube_rows = Vec::new();
        let mut cube_total_applicable = None;
        for (row, line) in text.lines().enumerate() {
            if let Some(total) = line.strip_prefix("total_applicable ") {
                cube_total_applicable = Some(
                    total
                        .parse::<usize>()
                        .unwrap_or_else(|_| panic!("bad adopted total_applicable line: {line}")),
                );
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 3, "malformed adopted cube row: {line}");
            assert_eq!(
                cols[0].parse::<usize>().unwrap(),
                row / EXPECTED_BACTERIA_COUNT
            );
            assert_eq!(
                cols[1].parse::<usize>().unwrap(),
                row % EXPECTED_BACTERIA_COUNT
            );
            assert_eq!(
                cols[2].len(),
                EXPECTED_DRUG_COUNT,
                "adopted cube row width: {line}"
            );
            assert!(cols[2].bytes().all(|c| c == b'0' || c == b'1'));
            cube_rows.push(cols[2].to_string());
        }
        assert_eq!(cube_rows.len(), EXPECTED_EMERGENCE_CELLS);
        let cube_total_applicable =
            cube_total_applicable.expect("adopted cube missing total_applicable line");
        assert_eq!(
            cube_rows
                .iter()
                .map(|row| row.bytes().filter(|&c| c == b'1').count())
                .sum::<usize>(),
            cube_total_applicable,
            "adopted cube total_applicable disagrees with the row bits"
        );
        AdoptedSurfaces {
            potency_bits,
            cube_rows,
            cube_total_applicable,
        }
    })
}

fn parse_bits_hex(text: &str, context: &str) -> u64 {
    assert_eq!(
        text.len(),
        16,
        "{context}: bits-hex must be 16 chars: {text}"
    );
    u64::from_str_radix(text, 16)
        .unwrap_or_else(|error| panic!("{context}: bad bits hex {text}: {error}"))
}

/// Parsed v1_c2e312 oracle fixtures. Loaders assert the fixture-internal
/// shape mandated by ENCODING.md (row order, counts, column structure); the
/// value binding to compiled data happens in the tests.
struct SubstrateFixtures {
    bacteria_names: Vec<String>,
    drug_names: Vec<String>,
    drug_class_indices: Vec<usize>,
    drug_class_names: Vec<String>,
    mechanism_enum_names: Vec<String>,
    mechanism_config_names: Vec<String>,
    mechanism_hgt_transferable: Vec<bool>,
    host_mask_rows: Vec<String>,
    route_enhancement_bits: BTreeMap<(usize, usize), u64>,
    reversion_bits: BTreeMap<usize, u64>,
    potency_bits: Vec<u64>,
    cube_total_applicable: usize,
    emergence_bits: Vec<u64>,
    statuses: Vec<BacteriumMechanismStatus>,
    status_mask_rows: Vec<u64>,
    config_keys: BTreeSet<String>,
}

fn parse_status(text: &str, context: &str) -> BacteriumMechanismStatus {
    match text {
        "ExcludedHost" => BacteriumMechanismStatus::ExcludedHost,
        "EligibleNoDeNovo" => BacteriumMechanismStatus::EligibleNoDeNovo,
        "HgtOnly" => BacteriumMechanismStatus::HgtOnly,
        "DeNovo" => BacteriumMechanismStatus::DeNovo,
        other => panic!("{context}: unknown fixture status {other}"),
    }
}

fn load_fixtures() -> SubstrateFixtures {
    // bacteria.tsv: index, name (BACTERIA_LIST order at tip).
    let text = read_fixture("bacteria.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("index\tname"),
        "bacteria.tsv header drift"
    );
    let mut bacteria_names = Vec::new();
    for (expected_index, line) in lines.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 2, "malformed bacteria.tsv row: {line}");
        assert_eq!(
            cols[0].parse::<usize>().unwrap(),
            expected_index,
            "bacteria.tsv index drift at row {expected_index}"
        );
        bacteria_names.push(cols[1].to_string());
    }
    assert_eq!(bacteria_names.len(), EXPECTED_BACTERIA_COUNT);

    // drugs.tsv: index, short_name, class_index, class_name.
    let text = read_fixture("drugs.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("index\tshort_name\tclass_index\tclass_name"),
        "drugs.tsv header drift"
    );
    let mut drug_names = Vec::new();
    let mut drug_class_indices = Vec::new();
    let mut drug_class_names = Vec::new();
    for (expected_index, line) in lines.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 4, "malformed drugs.tsv row: {line}");
        assert_eq!(
            cols[0].parse::<usize>().unwrap(),
            expected_index,
            "drugs.tsv index drift at row {expected_index}"
        );
        drug_names.push(cols[1].to_string());
        drug_class_indices.push(
            cols[2]
                .parse::<usize>()
                .unwrap_or_else(|_| panic!("bad class_index in drugs.tsv row: {line}")),
        );
        drug_class_names.push(cols[3].to_string());
    }
    assert_eq!(drug_names.len(), EXPECTED_DRUG_COUNT);

    // mechanisms.tsv: index, enum_name, config_name, hgt_transferable,
    // index_at_13e99a3 (ResistanceMechanism::all() order at tip).
    let text = read_fixture("mechanisms.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("index\tenum_name\tconfig_name\thgt_transferable\tindex_at_13e99a3"),
        "mechanisms.tsv header drift"
    );
    let mut mechanism_enum_names = Vec::new();
    let mut mechanism_config_names = Vec::new();
    let mut mechanism_hgt_transferable = Vec::new();
    for (expected_index, line) in lines.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 5, "malformed mechanisms.tsv row: {line}");
        assert_eq!(
            cols[0].parse::<usize>().unwrap(),
            expected_index,
            "mechanisms.tsv index drift at row {expected_index}"
        );
        mechanism_enum_names.push(cols[1].to_string());
        mechanism_config_names.push(cols[2].to_string());
        mechanism_hgt_transferable.push(match cols[3] {
            "1" => true,
            "0" => false,
            other => panic!("bad hgt_transferable flag in mechanisms.tsv row: {other}"),
        });
    }
    assert_eq!(mechanism_config_names.len(), EXPECTED_MECHANISM_COUNT);

    // host_mask.tsv: bacteria, mechanism_mask_46.
    let text = read_fixture("host_mask.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("bacteria\tmechanism_mask_46"),
        "host_mask.tsv header drift"
    );
    let mut host_mask_rows = Vec::new();
    for (expected_index, line) in lines.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 2, "malformed host_mask.tsv row: {line}");
        assert_eq!(
            cols[0], bacteria_names[expected_index],
            "host_mask.tsv bacteria order drift at row {expected_index}"
        );
        assert_eq!(
            cols[1].len(),
            EXPECTED_MECHANISM_COUNT,
            "host mask row width: {line}"
        );
        assert!(
            cols[1].bytes().all(|c| c == b'0' || c == b'1'),
            "host mask row must be 0/1: {line}"
        );
        host_mask_rows.push(cols[1].to_string());
    }
    assert_eq!(host_mask_rows.len(), EXPECTED_BACTERIA_COUNT);

    // mechanism_drug_routes.tsv: mechanism, drug, enhancement_bits_hex,
    // enhancement_decimal. One row per (mechanism, drug) whose static route
    // applies in at least one host.
    let text = read_fixture("mechanism_drug_routes.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("mechanism\tdrug\tenhancement_bits_hex\tenhancement_decimal"),
        "mechanism_drug_routes.tsv header drift"
    );
    let mut route_enhancement_bits = BTreeMap::new();
    for line in lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(
            cols.len(),
            4,
            "malformed mechanism_drug_routes.tsv row: {line}"
        );
        let mechanism_idx = mechanism_config_names
            .iter()
            .position(|name| name == cols[0])
            .unwrap_or_else(|| panic!("unknown route mechanism {} in {line}", cols[0]));
        let drug_idx = drug_names
            .iter()
            .position(|name| name == cols[1])
            .unwrap_or_else(|| panic!("unknown route drug {} in {line}", cols[1]));
        let bits = parse_bits_hex(cols[2], "mechanism_drug_routes.tsv");
        let previous = route_enhancement_bits.insert((mechanism_idx, drug_idx), bits);
        assert!(previous.is_none(), "duplicate route row: {line}");
    }
    assert_eq!(route_enhancement_bits.len(), EXPECTED_ROUTE_PAIRS);

    // enhancement.tsv: mechanism, enhancement_bits_hex_by_class_39,
    // reversion_bits_hex, reversion_decimal. One row per mechanism; the
    // reversion_bits_hex cell is the official fitness-cost reversion rate
    // checked cell by cell below.
    let text = read_fixture("enhancement.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("mechanism\tenhancement_bits_hex_by_class_39\treversion_bits_hex\treversion_decimal"),
        "enhancement.tsv header drift"
    );
    let mut reversion_bits = BTreeMap::new();
    for line in lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 4, "malformed enhancement.tsv row: {line}");
        let mechanism_idx = mechanism_config_names
            .iter()
            .position(|name| name == cols[0])
            .unwrap_or_else(|| panic!("unknown enhancement mechanism {} in {line}", cols[0]));
        let bits = parse_bits_hex(cols[2], "enhancement.tsv reversion_bits_hex");
        let previous = reversion_bits.insert(mechanism_idx, bits);
        assert!(previous.is_none(), "duplicate enhancement row: {line}");
    }
    assert_eq!(reversion_bits.len(), EXPECTED_MECHANISM_COUNT);

    // potency.tsv: bacteria_index, bacteria, drug_index, drug,
    // potency_decimal, potency_bits_hex; row-major bacteria-major then drug.
    let text = read_fixture("potency.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("bacteria_index\tbacteria\tdrug_index\tdrug\tpotency_decimal\tpotency_bits_hex"),
        "potency.tsv header drift"
    );
    let mut potency_bits = Vec::new();
    for (row, line) in lines.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 6, "malformed potency.tsv row: {line}");
        let expected_bacteria = row / EXPECTED_DRUG_COUNT;
        let expected_drug = row % EXPECTED_DRUG_COUNT;
        assert_eq!(
            cols[0].parse::<usize>().unwrap(),
            expected_bacteria,
            "potency.tsv bacteria order drift at row {row}"
        );
        assert_eq!(cols[1], bacteria_names[expected_bacteria]);
        assert_eq!(
            cols[2].parse::<usize>().unwrap(),
            expected_drug,
            "potency.tsv drug order drift at row {row}"
        );
        assert_eq!(cols[3], drug_names[expected_drug]);
        potency_bits.push(parse_bits_hex(cols[5], "potency.tsv"));
    }
    assert_eq!(potency_bits.len(), EXPECTED_POTENCY_CELLS);

    // applicability_cube.bin.txt: 1932 rows m_idx, b_idx, 62-char 0/1 string
    // (row-major m-major then b) + one `total_applicable <n>` line.
    let text = read_fixture("applicability_cube.bin.txt");
    let mut cube_rows = Vec::new();
    let mut cube_total_applicable = None;
    for (row, line) in text.lines().enumerate() {
        if let Some(total) = line.strip_prefix("total_applicable ") {
            cube_total_applicable = Some(
                total
                    .parse::<usize>()
                    .unwrap_or_else(|_| panic!("bad total_applicable line: {line}")),
            );
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 3, "malformed applicability cube row: {line}");
        let expected_mechanism = row / EXPECTED_BACTERIA_COUNT;
        let expected_bacteria = row % EXPECTED_BACTERIA_COUNT;
        assert_eq!(
            cols[0].parse::<usize>().unwrap(),
            expected_mechanism,
            "cube mechanism order drift at row {row}"
        );
        assert_eq!(
            cols[1].parse::<usize>().unwrap(),
            expected_bacteria,
            "cube bacteria order drift at row {row}"
        );
        assert_eq!(cols[2].len(), EXPECTED_DRUG_COUNT, "cube row width: {line}");
        assert!(cols[2].bytes().all(|c| c == b'0' || c == b'1'));
        cube_rows.push(cols[2].to_string());
    }
    assert_eq!(cube_rows.len(), EXPECTED_EMERGENCE_CELLS);
    let cube_total_applicable =
        cube_total_applicable.expect("applicability_cube.bin.txt missing total_applicable line");
    assert_eq!(
        cube_rows
            .iter()
            .map(|row| row.bytes().filter(|&c| c == b'1').count())
            .sum::<usize>(),
        cube_total_applicable,
        "cube total_applicable disagrees with the row bits"
    );

    // emergence_grid.tsv: bacteria, mechanism, rate_decimal, rate_bits_hex;
    // row-major bacteria-major then mechanism.
    let text = read_fixture("emergence_grid.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("bacteria\tmechanism\trate_decimal\trate_bits_hex"),
        "emergence_grid.tsv header drift"
    );
    let mut emergence_bits = Vec::new();
    for (row, line) in lines.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 4, "malformed emergence_grid.tsv row: {line}");
        assert_eq!(
            cols[0],
            bacteria_names[row / EXPECTED_MECHANISM_COUNT],
            "emergence grid bacteria order drift at row {row}"
        );
        assert_eq!(
            cols[1],
            mechanism_config_names[row % EXPECTED_MECHANISM_COUNT],
            "emergence grid mechanism order drift at row {row}"
        );
        emergence_bits.push(parse_bits_hex(cols[3], "emergence_grid.tsv"));
    }
    assert_eq!(emergence_bits.len(), EXPECTED_EMERGENCE_CELLS);

    // derived_status.tsv: row_kind, bacteria, mechanism_or_mask, value.
    // 1932 `status` rows (bacteria-major then mechanism) + 126 `mask` rows
    // (per bacterium: host_eligible, de_novo, hgt_recipient).
    let text = read_fixture("derived_status.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("row_kind\tbacteria\tmechanism_or_mask\tvalue"),
        "derived_status.tsv header drift"
    );
    let mut statuses = Vec::new();
    let mut status_mask_rows = Vec::new();
    for line in lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 4, "malformed derived_status.tsv row: {line}");
        match cols[0] {
            "status" => {
                let row = statuses.len();
                assert_eq!(cols[1], bacteria_names[row / EXPECTED_MECHANISM_COUNT]);
                assert_eq!(
                    cols[2],
                    mechanism_config_names[row % EXPECTED_MECHANISM_COUNT]
                );
                statuses.push(parse_status(cols[3], "derived_status.tsv"));
            }
            "mask" => {
                let row = status_mask_rows.len();
                assert_eq!(
                    cols[1],
                    bacteria_names[row / 3],
                    "mask row bacteria order drift"
                );
                assert_eq!(
                    cols[2],
                    ["host_eligible", "de_novo", "hgt_recipient"][row % 3],
                    "mask row kind order drift"
                );
                status_mask_rows.push(parse_bits_hex(cols[3], "derived_status.tsv"));
            }
            other => panic!("unknown derived_status.tsv row_kind {other}"),
        }
    }
    assert_eq!(statuses.len(), EXPECTED_EMERGENCE_CELLS);
    assert_eq!(status_mask_rows.len(), 3 * EXPECTED_BACTERIA_COUNT);

    // config_keys_active.tsv: one key per line, no header. Parsed as a set;
    // `str::lines` absorbs the file's current CRLF endings (see module docs).
    let text = read_fixture("config_keys_active.tsv");
    let config_keys: BTreeSet<String> = text.lines().map(|line| line.to_string()).collect();
    assert_eq!(config_keys.len(), EXPECTED_ACTIVE_CONFIG_KEYS);

    SubstrateFixtures {
        bacteria_names,
        drug_names,
        drug_class_indices,
        drug_class_names,
        mechanism_enum_names,
        mechanism_config_names,
        mechanism_hgt_transferable,
        host_mask_rows,
        route_enhancement_bits,
        reversion_bits,
        potency_bits,
        cube_total_applicable,
        emergence_bits,
        statuses,
        status_mask_rows,
        config_keys,
    }
}

static FIXTURES: OnceLock<SubstrateFixtures> = OnceLock::new();
static BA6E48C_OVERLAY: OnceLock<Ba6e48cOverlay> = OnceLock::new();

fn fixtures() -> &'static SubstrateFixtures {
    FIXTURES.get_or_init(load_fixtures)
}

// ---------------------------------------------------------------------------
// Load the ba6e48c overlay from tests/fixtures/v1_ba6e48c/.
// ---------------------------------------------------------------------------

/// The 80-cell official ba6e48c emergence overlay on the c2e312 base.
struct Ba6e48cOverlay {
    /// (bacteria_idx, mechanism_idx, old_bits, new_bits) in overlay row order.
    cells: Vec<(usize, usize, u64, u64)>,
}

fn overlay_fixture_bytes(name: &str) -> Vec<u8> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("v1_ba6e48c")
        .join(name);
    std::fs::read(&path)
        .unwrap_or_else(|error| panic!("failed to read fixture {}: {error}", path.display()))
}

fn overlay_fixture_text(name: &str) -> String {
    String::from_utf8(overlay_fixture_bytes(name)).expect("overlay fixture is UTF-8")
}

fn ba6e48c_overlay() -> &'static Ba6e48cOverlay {
    BA6E48C_OVERLAY.get_or_init(|| {
        let text = overlay_fixture_text("emergence_overlay.tsv");
        let mut lines = text.lines();
        assert_eq!(
            lines.next(),
            Some(
                "bacteria_index\tbacteria\tmechanism_index\tmechanism\told_decimal\tnew_decimal\told_bits_hex\tnew_bits_hex"
            ),
            "emergence_overlay.tsv header drift"
        );
        let mut cells = Vec::new();
        for line in lines {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 8, "malformed emergence_overlay.tsv row: {line}");
            let bacteria_idx = cols[0]
                .parse::<usize>()
                .unwrap_or_else(|_| panic!("bad bacteria_index in row: {line}"));
            let mechanism_idx = cols[2]
                .parse::<usize>()
                .unwrap_or_else(|_| panic!("bad mechanism_index in row: {line}"));
            assert_eq!(
                cols[1],
                fixtures().bacteria_names[bacteria_idx],
                "overlay bacteria name/index mismatch at row: {line}"
            );
            assert_eq!(
                cols[3],
                fixtures().mechanism_config_names[mechanism_idx],
                "overlay mechanism name/index mismatch at row: {line}"
            );
            cells.push((
                bacteria_idx,
                mechanism_idx,
                parse_bits_hex(cols[6], "emergence_overlay.tsv old_bits_hex"),
                parse_bits_hex(cols[7], "emergence_overlay.tsv new_bits_hex"),
            ));
        }
        assert_eq!(
            cells.len(),
            EXPECTED_BA6E48C_CHANGED_CELLS,
            "overlay must carry exactly the 80 official changed cells"
        );
        Ba6e48cOverlay { cells }
    })
}

/// Grid index of an overlay cell: row-major bacteria-major, then mechanism.
fn grid_index(bacteria: usize, mechanism: usize) -> usize {
    bacteria * EXPECTED_MECHANISM_COUNT + mechanism
}

/// Mirror of `unit_to_q32` in src/engine_v3/science.rs: clamp to [0, 1],
/// scale by u32::MAX, round to nearest.
fn overlay_unit_to_q32(value: f64) -> u32 {
    (value.clamp(0.0, 1.0) * u32::MAX as f64).round() as u32
}

// ---------------------------------------------------------------------------
// Compiled-actual builders (single source of truth for layers A/B/C)
// ---------------------------------------------------------------------------

fn compiled_mechanism_names() -> Vec<String> {
    let names: Vec<String> = ResistanceMechanism::all()
        .iter()
        .map(|mechanism| mechanism.as_str().to_string())
        .collect();
    assert_eq!(
        program().mechanism_count(),
        names.len(),
        "compiled v3 program mechanism count drifted from ResistanceMechanism::all()"
    );
    names
}

fn compiled_host_mask_rows() -> Vec<String> {
    let program = program();
    (0..program.bacteria_count())
        .map(|bacteria| {
            let mask = program.host_eligible_mechanism_mask(bacteria);
            (0..program.mechanism_count())
                .map(|mechanism| {
                    if mask & (1u64 << mechanism) != 0 {
                        '1'
                    } else {
                        '0'
                    }
                })
                .collect()
        })
        .collect()
}

/// Static-route existence exactly as the fixture defines it
/// (ENCODING.md mechanism_drug_routes.tsv / mechanism_drug_effect_surface):
/// `mechanism_applies_to_drug` is host-eligibility AND the static route, so
/// OR-ing over all hosts yields "static route exists in >=1 host".
fn route_exists_in_any_host(mechanism: ResistanceMechanism, drug: &str) -> bool {
    BACTERIA_LIST
        .iter()
        .any(|&bacteria| mechanism_applies_to_drug(mechanism, bacteria, drug))
}

/// 46×62 effect-surface cells (f64 bits): class-resolved enhancement where a
/// static route exists in >=1 host, else bits of 0.0. The enhancement value
/// is read from the same store accessor the compiled program uses
/// (src/engine_v3/science.rs:388-391).
fn compiled_effect_surface_bits() -> Vec<u64> {
    let store = parameter_store();
    let mechanisms = ResistanceMechanism::all();
    let mut cells = Vec::with_capacity(mechanisms.len() * DRUG_SHORT_NAMES.len());
    for (mechanism_idx, &mechanism) in mechanisms.iter().enumerate() {
        for (drug_idx, &drug) in DRUG_SHORT_NAMES.iter().enumerate() {
            cells.push(if route_exists_in_any_host(mechanism, drug) {
                store
                    .resistance_mechanism
                    .enhancement_multiplier(mechanism_idx, DRUG_CLASS_LOOKUP[drug_idx])
                    .to_bits()
            } else {
                0.0_f64.to_bits()
            });
        }
    }
    cells
}

fn compiled_potency_bits() -> Vec<u64> {
    program()
        .pair_potency()
        .iter()
        .map(|value| value.to_bits())
        .collect()
}

fn compiled_cube_rows_from_key_cache() -> Vec<String> {
    let cache = key_cache();
    let mut rows = Vec::with_capacity(EXPECTED_MECHANISM_COUNT * EXPECTED_BACTERIA_COUNT);
    for mechanism in 0..ResistanceMechanism::all().len() {
        for bacteria in 0..BACTERIA_LIST.len() {
            rows.push(
                (0..DRUG_SHORT_NAMES.len())
                    .map(|drug| {
                        if cache.mechanism_applicable(mechanism, bacteria, drug) {
                            '1'
                        } else {
                            '0'
                        }
                    })
                    .collect(),
            );
        }
    }
    rows
}

fn compiled_cube_rows_from_program() -> Vec<String> {
    let program = program();
    let cube = program.mechanism_applicability();
    let (mechanism_count, bacteria_count, drug_count) = (
        program.mechanism_count(),
        program.bacteria_count(),
        program.drug_count(),
    );
    assert_eq!(cube.len(), mechanism_count * bacteria_count * drug_count);
    let mut rows = Vec::with_capacity(mechanism_count * bacteria_count);
    for mechanism in 0..mechanism_count {
        for bacteria in 0..bacteria_count {
            let base = (mechanism * bacteria_count + bacteria) * drug_count;
            rows.push(
                (0..drug_count)
                    .map(|drug| if cube[base + drug] != 0 { '1' } else { '0' })
                    .collect(),
            );
        }
    }
    rows
}

fn current_store_emergence_bits() -> Vec<u64> {
    let store = parameter_store();
    let mut bits = Vec::with_capacity(EXPECTED_EMERGENCE_CELLS);
    for bacteria in 0..BACTERIA_LIST.len() {
        for mechanism in 0..ResistanceMechanism::all().len() {
            bits.push(
                store
                    .bacteria_mechanism_emergence
                    .rate(bacteria, mechanism)
                    .to_bits(),
            );
        }
    }
    bits
}

fn current_store_statuses() -> Vec<BacteriumMechanismStatus> {
    let store = parameter_store();
    let mut statuses = Vec::with_capacity(EXPECTED_EMERGENCE_CELLS);
    for bacteria in 0..BACTERIA_LIST.len() {
        for mechanism in 0..ResistanceMechanism::all().len() {
            statuses.push(store.bacteria_mechanism_status.status(bacteria, mechanism));
        }
    }
    statuses
}

fn current_program_status_mask_rows() -> Vec<u64> {
    let program = program();
    let mut rows = Vec::with_capacity(3 * program.bacteria_count());
    for bacteria in 0..program.bacteria_count() {
        rows.push(program.host_eligible_mechanism_mask(bacteria));
        rows.push(program.de_novo_mechanism_mask(bacteria));
        rows.push(program.hgt_recipient_mechanism_mask(bacteria));
    }
    rows
}

/// Rebuild the 126 mask rows from a status vector using the canonical rules
/// also recorded in fixture ENCODING.md: host_eligible != ExcludedHost,
/// de_novo = status == DeNovo, hgt_recipient = host-eligible AND
/// hgt-transferable; bit i = mechanism index i.
fn masks_from_statuses(statuses: &[BacteriumMechanismStatus]) -> Vec<u64> {
    let mechanisms = ResistanceMechanism::all();
    assert_eq!(statuses.len(), BACTERIA_LIST.len() * mechanisms.len());
    let mut rows = Vec::with_capacity(3 * BACTERIA_LIST.len());
    for bacteria in 0..BACTERIA_LIST.len() {
        let (mut host, mut de_novo, mut hgt) = (0u64, 0u64, 0u64);
        for (mechanism_idx, &mechanism) in mechanisms.iter().enumerate() {
            let status = statuses[bacteria * mechanisms.len() + mechanism_idx];
            let bit = 1u64 << mechanism_idx;
            if status.host_is_eligible() {
                host |= bit;
            }
            if status.allows_de_novo() {
                de_novo |= bit;
            }
            if status.host_is_eligible() && mechanism_is_hgt_transferable(mechanism) {
                hgt |= bit;
            }
        }
        rows.extend([host, de_novo, hgt]);
    }
    rows
}

// ---------------------------------------------------------------------------
// Active substrate config-key family (extractor regex parity)
// ---------------------------------------------------------------------------

/// `^prefix(.+)infix(.+)suffix$` with Python-greedy first group (rfind) and
/// both capture groups non-empty.
fn split_three(key: &str, prefix: &str, infix: &str, suffix: &str) -> bool {
    let Some(rest) = key.strip_prefix(prefix) else {
        return false;
    };
    let Some(rest) = rest.strip_suffix(suffix) else {
        return false;
    };
    let Some(pos) = rest.rfind(infix) else {
        return false;
    };
    !rest[..pos].is_empty() && !rest[pos + infix.len()..].is_empty()
}

/// `^prefix(.+)suffix$` with a non-empty capture group.
fn split_two(key: &str, prefix: &str, suffix: &str) -> bool {
    let Some(rest) = key.strip_prefix(prefix) else {
        return false;
    };
    let Some(rest) = rest.strip_suffix(suffix) else {
        return false;
    };
    !rest.is_empty()
}

/// `^drug_(.+)_for_bacteria_(.+)_initiation_multiplier(?:_before_\d+)?$`
fn matches_initiation_key(key: &str) -> bool {
    const STEM: &str = "_initiation_multiplier";
    const ERA: &str = "_before_";
    if split_three(key, "drug_", "_for_bacteria_", STEM) {
        return true;
    }
    let Some(rest) = key.strip_prefix("drug_") else {
        return false;
    };
    let Some(era_pos) = rest.rfind(ERA) else {
        return false;
    };
    let digits = &rest[era_pos + ERA.len()..];
    if digits.is_empty() || !digits.bytes().all(|byte| byte.is_ascii_digit()) {
        return false;
    }
    split_three(&rest[..era_pos], "", "_for_bacteria_", STEM)
}

/// `^bacteria_(.+)_mechanism_(.+)_environmental_floor(?:_before_\d+)?$`
fn matches_floor_key(key: &str) -> bool {
    const STEM: &str = "_environmental_floor";
    const ERA: &str = "_before_";
    if split_three(key, "bacteria_", "_mechanism_", STEM) {
        return true;
    }
    let Some(rest) = key.strip_prefix("bacteria_") else {
        return false;
    };
    let Some(era_pos) = rest.rfind(ERA) else {
        return false;
    };
    let digits = &rest[era_pos + ERA.len()..];
    if digits.is_empty() || !digits.bytes().all(|byte| byte.is_ascii_digit()) {
        return false;
    }
    split_three(&rest[..era_pos], "", "_mechanism_", STEM)
}

/// `^resistance_mechanism_(.+)_enhancement_(.+)$`
fn matches_enhancement_class_key(key: &str) -> bool {
    let Some(rest) = key.strip_prefix("resistance_mechanism_") else {
        return false;
    };
    let Some(pos) = rest.rfind("_enhancement_") else {
        return false;
    };
    !rest[..pos].is_empty() && !rest[pos + "_enhancement_".len()..].is_empty()
}

/// `^mechanism_(.+)_applies_to_(.+)$`
fn matches_applies_to_key(key: &str) -> bool {
    let Some(rest) = key.strip_prefix("mechanism_") else {
        return false;
    };
    let Some(pos) = rest.rfind("_applies_to_") else {
        return false;
    };
    !rest[..pos].is_empty() && !rest[pos + "_applies_to_".len()..].is_empty()
}

/// The 8 substrate key families of the extractor
/// (scripts/extract_v1_resistance_substrate_c2e312.py:1602-1611): potency,
/// initiation (incl. era variants), emergence, environmental floors (incl.
/// era variants), legacy + per-class enhancement, reversion, applies_to
/// overrides.
fn is_substrate_family_key(key: &str) -> bool {
    split_three(key, "drug_", "_for_bacteria_", "_potency_when_no_r")
        || matches_initiation_key(key)
        || split_three(key, "bacteria_", "_mechanism_", "_emergence_rate")
        || matches_floor_key(key)
        || split_two(key, "resistance_mechanism_", "_enhancement_multiplier")
        || matches_enhancement_class_key(key)
        || split_two(key, "resistance_mechanism_", "_reversion_rate")
        || matches_applies_to_key(key)
}

/// Sorted active substrate config-key set from the live PARAMETERS map: the 8
/// families + the 7 substrate globals + the 5 pathway-control keys (the
/// extractor asserts globals present and pathway defaults literally 1.0;
/// both are mirrored here).
fn live_substrate_config_keys() -> BTreeSet<String> {
    let mut keys: BTreeSet<String> = PARAMETERS
        .keys()
        .filter(|key| is_substrate_family_key(key))
        .cloned()
        .collect();
    for global in SUBSTRATE_GLOBALS {
        assert!(
            PARAMETERS.contains_key(global),
            "substrate global missing from live PARAMETERS: {global}"
        );
        keys.insert(global.to_string());
    }
    for pathway in PATHWAY_KEYS {
        assert_eq!(
            PARAMETERS.get(pathway).map(|value| value.to_bits()),
            Some(1.0_f64.to_bits()),
            "pathway control must be present at the neutral 1.0 default: {pathway}"
        );
        keys.insert(pathway.to_string());
    }
    keys
}

// ---------------------------------------------------------------------------
// Comparison harness (layers B and C)
// ---------------------------------------------------------------------------

/// Human-readable mismatches between an expected (fixture-derived) vector and
/// the compiled-actual vector; empty means the surfaces agree. Element
/// comparisons use `PartialEq`; f64 surfaces are compared as bits upstream.
fn compare_vectors<T: PartialEq + std::fmt::Debug>(
    label: &str,
    expected: &[T],
    actual: &[T],
) -> Vec<String> {
    let mut mismatches = Vec::new();
    if expected.len() != actual.len() {
        mismatches.push(format!(
            "{label}: length differs: expected {} cells, actual {} cells",
            expected.len(),
            actual.len()
        ));
    }
    for (index, (expected_cell, actual_cell)) in expected.iter().zip(actual).enumerate() {
        if expected_cell != actual_cell {
            mismatches.push(format!(
                "{label}: cell {index} differs: expected {expected_cell:?}, actual {actual_cell:?}"
            ));
        }
    }
    mismatches
}

fn compare_sets(
    label: &str,
    expected: &BTreeSet<String>,
    actual: &BTreeSet<String>,
) -> Vec<String> {
    let mut mismatches = Vec::new();
    for missing in expected.difference(actual) {
        mismatches.push(format!(
            "{label}: expected key missing from actual: {missing}"
        ));
    }
    for unexpected in actual.difference(expected) {
        mismatches.push(format!("{label}: unexpected key in actual: {unexpected}"));
    }
    mismatches
}

fn sha256_hex(text: &str) -> String {
    let digest = Sha256::digest(text.as_bytes());
    let mut hex = String::with_capacity(64);
    for byte in digest {
        hex.push_str(&format!("{byte:02x}"));
    }
    hex
}

fn bits_hex_rows(bits: &[u64]) -> String {
    bits.iter()
        .map(|value| format!("{value:016x}"))
        .collect::<Vec<_>>()
        .join("\n")
}

fn mask_hex_rows(masks: &[u64]) -> String {
    bits_hex_rows(masks)
}

fn effect_surface_canonical(cells: &[u64]) -> String {
    cells
        .chunks(DRUG_SHORT_NAMES.len())
        .map(|row| {
            row.iter()
                .map(|bits| format!("{bits:016x}"))
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect::<Vec<_>>()
        .join("\n")
}

// ---------------------------------------------------------------------------
// Layer A: canonical fingerprints of the COMPILED substrate
// ---------------------------------------------------------------------------

#[test]
fn v1_c2e312_canonical_mechanism_names_fingerprint() {
    let canonical = compiled_mechanism_names().join("\n");
    assert_eq!(sha256_hex(&canonical), PINNED_MECHANISM_NAMES_SHA256);
}

#[test]
fn v1_c2e312_canonical_host_mask_rows_fingerprint() {
    let canonical = compiled_host_mask_rows().join("\n");
    assert_eq!(sha256_hex(&canonical), PINNED_HOST_MASK_ROWS_SHA256);
}

#[test]
fn v1_c2e312_canonical_mechanism_drug_effect_surface_fingerprint() {
    let canonical = effect_surface_canonical(&compiled_effect_surface_bits());
    assert_eq!(
        sha256_hex(&canonical),
        PINNED_MECHANISM_DRUG_EFFECT_SURFACE_SHA256
    );
}

#[test]
fn v1_775ab76_canonical_potency_surface_fingerprint() {
    let canonical = bits_hex_rows(&compiled_potency_bits());
    assert_eq!(
        sha256_hex(&canonical),
        PINNED_P2_775AB76_POTENCY_SURFACE_SHA256
    );
}

#[test]
fn v1_c2e312_canonical_config_keys_active_fingerprint() {
    let keys = live_substrate_config_keys();
    assert_eq!(keys.len(), EXPECTED_ACTIVE_CONFIG_KEYS);
    let canonical = keys.into_iter().collect::<Vec<_>>().join("\n");
    assert_eq!(sha256_hex(&canonical), PINNED_CONFIG_KEYS_ACTIVE_SHA256);
}

#[test]
fn v1_775ab76_canonical_applicability_cube_fingerprint() {
    let from_cache = compiled_cube_rows_from_key_cache();
    let from_program = compiled_cube_rows_from_program();
    assert!(
        compare_vectors(
            "applicability_cube(cache vs program)",
            &from_cache,
            &from_program
        )
        .is_empty(),
        "ParameterKeyCache and compiled v3 program cubes disagree"
    );
    let canonical = from_cache.join("\n");
    assert_eq!(
        sha256_hex(&canonical),
        PINNED_P2_775AB76_APPLICABILITY_CUBE_SHA256
    );
}

#[test]
fn current_default_emergence_statuses_and_masks_follow_parameter_map_and_rules() {
    let mechanisms = ResistanceMechanism::all();
    let mut expected_rate_bits = Vec::with_capacity(EXPECTED_EMERGENCE_CELLS);
    let mut expected_statuses = Vec::with_capacity(EXPECTED_EMERGENCE_CELLS);

    for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
        for &mechanism in mechanisms {
            let key = format!(
                "bacteria_{bacteria}_mechanism_{}_emergence_rate",
                mechanism.as_str()
            );
            let rate = *PARAMETERS
                .get(&key)
                .unwrap_or_else(|| panic!("current calibration is missing {key}"));
            expected_rate_bits.push(rate.to_bits());

            let host_is_eligible = bacterium_mechanism_host_is_eligible(bacteria_idx, mechanism);
            expected_statuses.push(if !host_is_eligible {
                BacteriumMechanismStatus::ExcludedHost
            } else if rate > 0.0 {
                BacteriumMechanismStatus::DeNovo
            } else if mechanism_is_hgt_transferable(mechanism) {
                BacteriumMechanismStatus::HgtOnly
            } else {
                BacteriumMechanismStatus::EligibleNoDeNovo
            });
        }
    }

    assert_eq!(expected_rate_bits.len(), EXPECTED_EMERGENCE_CELLS);
    assert!(
        compare_vectors(
            "current emergence grid (map vs typed store)",
            &expected_rate_bits,
            &current_store_emergence_bits()
        )
        .is_empty(),
        "the typed emergence grid must project the current parameter map bit-exactly"
    );
    assert!(
        compare_vectors(
            "current statuses (map/rules vs typed store)",
            &expected_statuses,
            &current_store_statuses()
        )
        .is_empty(),
        "typed statuses must be derived from the current rates and public host/HGT rules"
    );

    let expected_masks = masks_from_statuses(&expected_statuses);
    let store = parameter_store();
    let program = program();
    for bacteria in 0..BACTERIA_LIST.len() {
        let row = bacteria * 3;
        assert_eq!(
            store.bacteria_mechanism_status.host_eligible_mask(bacteria),
            expected_masks[row],
            "typed host mask drift for {}",
            BACTERIA_LIST[bacteria]
        );
        assert_eq!(
            store.bacteria_mechanism_status.de_novo_mask(bacteria),
            expected_masks[row + 1],
            "typed de-novo mask drift for {}",
            BACTERIA_LIST[bacteria]
        );
        assert_eq!(
            store.bacteria_mechanism_status.hgt_recipient_mask(bacteria),
            expected_masks[row + 2],
            "typed HGT-recipient mask drift for {}",
            BACTERIA_LIST[bacteria]
        );
        assert_eq!(
            program.host_eligible_mechanism_mask(bacteria),
            expected_masks[row]
        );
        assert_eq!(
            program.de_novo_mechanism_mask(bacteria),
            expected_masks[row + 1]
        );
        assert_eq!(
            program.hgt_recipient_mechanism_mask(bacteria),
            expected_masks[row + 2]
        );
    }
    assert!(
        compare_vectors(
            "current status masks (map/rules vs compiled program)",
            &expected_masks,
            &current_program_status_mask_rows()
        )
        .is_empty(),
        "compiled program masks must follow the current calibration and public rules"
    );
}

#[test]
fn v1_c2e312_and_ba6e48c_historical_status_mask_fingerprint_is_exact() {
    // Starting from c2e312, the ba6e48c overlay changes only the
    // Moraxella de_novo row to 00000c128e8ff0c7 (bit 36 set).
    let mut composite_rows = fixtures().status_mask_rows.clone();
    let transition_bacteria = fixtures()
        .bacteria_names
        .iter()
        .position(|name| name == BA6E48C_TRANSITION_BACTERIA)
        .expect("the transition bacterium must exist in the axis");
    let de_novo_row = transition_bacteria * 3 + 1;
    assert_eq!(
        composite_rows[de_novo_row], BA6E48C_OLD_DE_NOVO_MASK,
        "the c2e312 fixture Moraxella de_novo row drifted"
    );
    composite_rows[de_novo_row] = BA6E48C_NEW_DE_NOVO_MASK;
    assert_eq!(
        BA6E48C_NEW_DE_NOVO_MASK,
        BA6E48C_OLD_DE_NOVO_MASK | (1u64 << BA6E48C_TRANSITION_MECHANISM)
    );
    let composite = mask_hex_rows(&composite_rows);
    assert_eq!(
        sha256_hex(&composite),
        PINNED_DERIVED_STATUS_MASKS_BA6E48C_SHA256,
        "the composite mask canonical drifted from the pinned ba6e48c hash"
    );
}

// ---------------------------------------------------------------------------
// Layer B: cell-by-cell binding
// ---------------------------------------------------------------------------

#[test]
fn v1_c2e312_mechanism_names_match_fixture_cell_by_cell() {
    let fixture = fixtures();
    let actual = compiled_mechanism_names();
    assert!(
        compare_vectors("mechanism_names", &fixture.mechanism_config_names, &actual).is_empty(),
        "mechanism config-name order mismatch"
    );
    for (index, &mechanism) in ResistanceMechanism::all().iter().enumerate() {
        assert_eq!(
            format!("{mechanism:?}"),
            fixture.mechanism_enum_names[index],
            "mechanism enum variant drift at index {index}"
        );
        assert_eq!(
            mechanism_is_hgt_transferable(mechanism),
            fixture.mechanism_hgt_transferable[index],
            "hgt-transferable flag drift for {}",
            fixture.mechanism_config_names[index]
        );
    }
}

#[test]
fn v1_c2e312_host_mask_matches_fixture_cell_by_cell() {
    let fixture = fixtures();
    let actual = compiled_host_mask_rows();
    assert!(
        compare_vectors("host_mask_rows", &fixture.host_mask_rows, &actual).is_empty(),
        "host-eligible mask row mismatch"
    );
    let store = parameter_store();
    for (bacteria, row) in fixture.host_mask_rows.iter().enumerate() {
        assert_eq!(
            store.bacteria_mechanism_status.host_eligible_mask(bacteria),
            program().host_eligible_mechanism_mask(bacteria),
            "store/program host mask disagreement for {bacteria}"
        );
        for (mechanism_idx, &mechanism) in ResistanceMechanism::all().iter().enumerate() {
            let expected = row.as_bytes()[mechanism_idx] == b'1';
            assert_eq!(
                bacterium_mechanism_host_is_eligible(bacteria, mechanism),
                expected,
                "host eligibility drift for {} / {}",
                fixture.bacteria_names[bacteria],
                fixture.mechanism_config_names[mechanism_idx]
            );
        }
    }
}

#[test]
fn v1_775ab76_potency_matches_adopted_fixture_cell_by_cell() {
    let adopted = adopted_surfaces();
    let actual = compiled_potency_bits();
    let store = parameter_store();
    let mismatches = compare_vectors("potency_surface", &adopted.potency_bits, &actual);
    if !mismatches.is_empty() {
        panic!("potency surface mismatch:\n{}", mismatches.join("\n"));
    }
    for (row, &expected_bits) in adopted.potency_bits.iter().enumerate() {
        let bacteria = row / EXPECTED_DRUG_COUNT;
        let drug = row % EXPECTED_DRUG_COUNT;
        assert_eq!(
            store.drug_bacteria.potency(bacteria, drug).to_bits(),
            expected_bits,
            "store potency drift for {} / {}",
            BACTERIA_LIST[bacteria],
            DRUG_SHORT_NAMES[drug]
        );
    }
}

#[test]
fn v1_775ab76_applicability_cube_matches_adopted_fixture_cell_by_cell() {
    let adopted = adopted_surfaces();
    let from_cache = compiled_cube_rows_from_key_cache();
    let from_program = compiled_cube_rows_from_program();
    let mut failures =
        compare_vectors("applicability_cube(cache)", &adopted.cube_rows, &from_cache);
    failures.extend(compare_vectors(
        "applicability_cube(program)",
        &adopted.cube_rows,
        &from_program,
    ));
    if !failures.is_empty() {
        panic!("applicability cube mismatch:\n{}", failures.join("\n"));
    }
    let applicable: usize = adopted
        .cube_rows
        .iter()
        .map(|row| row.bytes().filter(|&c| c == b'1').count())
        .sum();
    assert_eq!(
        applicable, EXPECTED_P2_775AB76_APPLICABLE_CELLS,
        "applicable cell count drift"
    );
    assert_eq!(applicable, adopted.cube_total_applicable);
    assert_eq!(
        program()
            .mechanism_applicability()
            .iter()
            .filter(|&&cell| cell != 0)
            .count(),
        EXPECTED_P2_775AB76_APPLICABLE_CELLS,
        "compiled program applicable cell count drift"
    );
}

/// Compare each official fitness-cost reversion rate in
/// `tests/fixtures/v1_c2e312/enhancement.tsv` with the compiled
/// parameter used at D18. The typed
/// `ResistanceMechanismParameters::reversion_rate` feeds
/// `ResistanceDynamicsProgram::reversion_rate_by_mechanism` one-to-one
/// at `src/engine_v3/resistance.rs:156-158`.
#[test]
fn v1_c2e312_reversion_rates_match_compiled_surface_cell_by_cell() {
    let store = parameter_store();
    let fixture = fixtures();
    for (mechanism_idx, expected_bits) in &fixture.reversion_bits {
        let actual = store.resistance_mechanism.reversion_rate(*mechanism_idx);
        assert_eq!(
            actual.to_bits(),
            *expected_bits,
            "reversion rate drift for mechanism {}",
            fixture.mechanism_config_names[*mechanism_idx]
        );
    }
    // The oracle cannot pass vacuously: at least one strictly positive and
    // at least two distinct reversion rates must exist across the 46 cells.
    assert!(
        fixture
            .reversion_bits
            .values()
            .any(|&bits| f64::from_bits(bits) > 0.0),
        "the reversion fixture must carry at least one positive rate"
    );
    let distinct: BTreeSet<u64> = fixture.reversion_bits.values().copied().collect();
    assert!(
        distinct.len() >= 2,
        "the reversion fixture must carry at least two distinct rates"
    );
}

#[test]
fn v1_c2e312_ba6e48c_ed0243b4_historical_emergence_lineage_is_exact() {
    // Apply the 80 official ba6e48c cells to c2e312. Each OLD value must
    // match the base fixture so a wrong base cannot pass silently.
    // Of the 312 official ed0243b4 cells applied next, 76 supersede a
    // ba6e48c cell and must match its NEW value in their OLD field.
    // The other 236 apply to untouched base cells. Three pinned H. influenzae
    // carbapenemase cells return to their exact c2e312 values. Checking
    // both steps distinguishes this coincidence from identity drift.
    let fixture = fixtures();
    let overlay = ba6e48c_overlay();
    let ed_overlay = ed0243b4_overlay();
    let mut expected = fixture.emergence_bits.clone();
    for &(bacteria, mechanism, old_bits, new_bits) in &overlay.cells {
        let index = grid_index(bacteria, mechanism);
        assert_eq!(
            expected[index], old_bits,
            "overlay base drift for {} / {}: the c2e312 fixture cell no longer matches the overlay's old value",
            fixture.bacteria_names[bacteria],
            fixture.mechanism_config_names[mechanism]
        );
        assert_ne!(
            old_bits, new_bits,
            "overlay row for {} / {} is not an actual change",
            fixture.bacteria_names[bacteria], fixture.mechanism_config_names[mechanism]
        );
        expected[index] = new_bits;
    }
    let mut superseded = 0usize;
    for &(bacteria, mechanism, old_bits, new_bits) in &ed_overlay.cells {
        let index = grid_index(bacteria, mechanism);
        if overlay
            .cells
            .iter()
            .any(|&(b, m, _, _)| b == bacteria && m == mechanism)
        {
            superseded += 1;
        }
        assert_eq!(
            expected[index], old_bits,
            "ed0243b4 chained base drift for {} / {}: the composite cell no longer matches the overlay's old value",
            fixture.bacteria_names[bacteria],
            fixture.mechanism_config_names[mechanism]
        );
        assert_ne!(
            old_bits, new_bits,
            "ed0243b4 overlay row for {} / {} is not an actual change",
            fixture.bacteria_names[bacteria], fixture.mechanism_config_names[mechanism]
        );
        expected[index] = new_bits;
    }
    assert_eq!(
        superseded, 76,
        "exactly 76 ba6e48c cells are superseded by the ed0243b4 overlay"
    );
    // Bind the exact historical touched union and final difference counts.
    let overlay_positions: BTreeSet<usize> = overlay
        .cells
        .iter()
        .map(|&(bacteria, mechanism, _, _)| grid_index(bacteria, mechanism))
        .collect();
    assert_eq!(overlay_positions.len(), EXPECTED_BA6E48C_CHANGED_CELLS);
    let ed_positions: BTreeSet<usize> = ed_overlay
        .cells
        .iter()
        .map(|&(bacteria, mechanism, _, _)| grid_index(bacteria, mechanism))
        .collect();
    assert_eq!(ed_positions.len(), EXPECTED_ED0243B4_CHANGED_CELLS);
    let touched_positions: BTreeSet<usize> =
        overlay_positions.union(&ed_positions).copied().collect();
    assert_eq!(
        touched_positions.len(),
        316,
        "the two historical overlays must touch exactly 316 unique cells"
    );
    // The three pinned cells whose ed0243b4 value coincides with the exact
    // c2e312 base value (H. influenzae KPC/NDM-VIM/OXA-48).
    let coincidence_positions: BTreeSet<usize> = [
        ("haemophilus_influenzae", "enzyme_kpc"),
        ("haemophilus_influenzae", "enzyme_ndm_vim"),
        ("haemophilus_influenzae", "enzyme_oxa_48"),
    ]
    .iter()
    .map(|&(bacteria, mechanism)| {
        let bi = fixture
            .bacteria_names
            .iter()
            .position(|name| name == bacteria)
            .expect("coincidence bacterium in the axis");
        let mi = fixture
            .mechanism_config_names
            .iter()
            .position(|name| name == mechanism)
            .expect("coincidence mechanism in the axis");
        grid_index(bi, mi)
    })
    .collect();
    assert_eq!(coincidence_positions.len(), 3);
    for (index, (&base, &composite)) in fixture
        .emergence_bits
        .iter()
        .zip(expected.iter())
        .enumerate()
    {
        if coincidence_positions.contains(&index) {
            assert!(
                overlay_positions.contains(&index) && ed_positions.contains(&index),
                "coincidence cell {index} must be retuned at BOTH layers"
            );
            assert_eq!(
                base, composite,
                "coincidence cell {index} must return to the exact c2e312 base value"
            );
        } else if overlay_positions.contains(&index) || ed_positions.contains(&index) {
            assert_ne!(
                base, composite,
                "overlay cell {index} must differ from the base"
            );
        } else {
            assert_eq!(
                base, composite,
                "unchanged-complement cell {index} must equal the c2e312 fixture"
            );
        }
    }
    let final_differences = fixture
        .emergence_bits
        .iter()
        .zip(expected.iter())
        .filter(|(base, composite)| base != composite)
        .count();
    assert_eq!(
        final_differences, 313,
        "316 touched cells minus the three exact return-to-base coincidences must leave 313 final differences"
    );
}

#[test]
fn v1_c2e312_and_ba6e48c_historical_status_lineage_is_exact() {
    // The ba6e48c overlay changes only the status of Moraxella mechanism
    // 36 (narrow-spectrum penicillinase). The HgtOnly -> DeNovo transition
    // corresponds to an emergence-rate change of 0.0 -> 0.03. Since the
    // mechanism is HGT-transferable, the base status at 0.0 must be
    // HgtOnly. Check the other 1,931 cells against c2e312 exactly.
    let fixture = fixtures();
    let overlay = ba6e48c_overlay();
    let transition_bacteria = fixture
        .bacteria_names
        .iter()
        .position(|name| name == BA6E48C_TRANSITION_BACTERIA)
        .expect("the transition bacterium must exist in the axis");
    let transition_cell = grid_index(transition_bacteria, BA6E48C_TRANSITION_MECHANISM);
    let mut expected = fixture.statuses.clone();
    assert_eq!(
        expected[transition_cell],
        BacteriumMechanismStatus::HgtOnly,
        "the c2e312 base status at the transition cell must be HgtOnly"
    );
    expected[transition_cell] = BacteriumMechanismStatus::DeNovo;
    // The overlay's transition row is consistent with the mask constants.
    assert!(
        overlay
            .cells
            .iter()
            .any(|&(bacteria, mechanism, old_bits, new_bits)| {
                bacteria == transition_bacteria
                    && mechanism == BA6E48C_TRANSITION_MECHANISM
                    && f64::from_bits(old_bits) == 0.0
                    && f64::from_bits(new_bits) > 0.0
            }),
        "the overlay must carry the Moraxella m36 0.0 -> positive transition"
    );
    // The composite differs from the pure c2e312 fixture at exactly the one
    // transition cell.
    for (index, (&base, &composite)) in fixture.statuses.iter().zip(expected.iter()).enumerate() {
        if index == transition_cell {
            assert_ne!(base, composite, "the transition cell must move");
        } else {
            assert_eq!(
                base, composite,
                "status cell {index} must equal the c2e312 fixture"
            );
        }
    }
    // Historical mask binding: the composite mask rows equal masks rebuilt
    // from the composite statuses. They are the c2e312 rows with exactly the
    // Moraxella de_novo row moved 00000c028e8ff0c7 -> 00000c128e8ff0c7.
    let mut expected_mask_rows = fixture.status_mask_rows.clone();
    let de_novo_row = transition_bacteria * 3 + 1;
    assert_eq!(
        expected_mask_rows[de_novo_row], BA6E48C_OLD_DE_NOVO_MASK,
        "the c2e312 fixture Moraxella de_novo row drifted"
    );
    expected_mask_rows[de_novo_row] = BA6E48C_NEW_DE_NOVO_MASK;
    let rebuilt = masks_from_statuses(&expected);
    assert!(
        compare_vectors(
            "derived_status_masks(composite)",
            &expected_mask_rows,
            &rebuilt
        )
        .is_empty(),
        "composite mask rows disagree with the composite status rows"
    );
}

#[test]
fn v1_c2e312_mechanism_drug_effect_surface_matches_fixture_cell_by_cell() {
    let fixture = fixtures();
    let store = parameter_store();
    let mechanisms = ResistanceMechanism::all();
    let program = program();
    for (mechanism_idx, &mechanism) in mechanisms.iter().enumerate() {
        for (drug_idx, &drug) in DRUG_SHORT_NAMES.iter().enumerate() {
            let route_exists = route_exists_in_any_host(mechanism, drug);
            let enhancement_bits = store
                .resistance_mechanism
                .enhancement_multiplier(mechanism_idx, DRUG_CLASS_LOOKUP[drug_idx])
                .to_bits();
            // The compiled program stores the same class-resolved enhancement
            // (ungated) at [mechanism * drug_count + drug].
            assert_eq!(
                program.mechanism_enhancement_by_drug()
                    [mechanism_idx * EXPECTED_DRUG_COUNT + drug_idx]
                    .to_bits(),
                enhancement_bits,
                "compiled program enhancement drift for {} / {drug}",
                fixture.mechanism_config_names[mechanism_idx]
            );
            match fixture
                .route_enhancement_bits
                .get(&(mechanism_idx, drug_idx))
            {
                Some(&fixture_bits) => {
                    assert!(
                        route_exists,
                        "fixture route without a compiled route: {} / {drug}",
                        fixture.mechanism_config_names[mechanism_idx]
                    );
                    assert_eq!(
                        enhancement_bits, fixture_bits,
                        "route enhancement drift for {} / {drug}",
                        fixture.mechanism_config_names[mechanism_idx]
                    );
                }
                None => assert!(
                    !route_exists,
                    "compiled route missing from the fixture: {} / {drug}",
                    fixture.mechanism_config_names[mechanism_idx]
                ),
            }
        }
    }
    assert_eq!(
        compiled_effect_surface_bits()
            .iter()
            .filter(|&&bits| bits != 0.0_f64.to_bits())
            .count(),
        EXPECTED_ROUTE_PAIRS,
        "effect-surface route cell count drift"
    );
}

#[test]
fn v1_c2e312_substrate_dimensions_and_axis_order_match_reviewed_counts() {
    let fixture = fixtures();
    assert_eq!(ResistanceMechanism::all().len(), EXPECTED_MECHANISM_COUNT);
    assert_eq!(program().mechanism_count(), EXPECTED_MECHANISM_COUNT);
    assert_eq!(
        fixture.mechanism_config_names.len(),
        EXPECTED_MECHANISM_COUNT
    );
    assert_eq!(BACTERIA_LIST.len(), EXPECTED_BACTERIA_COUNT);
    assert_eq!(program().bacteria_count(), EXPECTED_BACTERIA_COUNT);
    assert_eq!(fixture.bacteria_names.len(), EXPECTED_BACTERIA_COUNT);
    assert_eq!(DRUG_SHORT_NAMES.len(), EXPECTED_DRUG_COUNT);
    assert_eq!(program().drug_count(), EXPECTED_DRUG_COUNT);
    assert_eq!(fixture.drug_names.len(), EXPECTED_DRUG_COUNT);
    assert_eq!(DrugClass::all().len(), EXPECTED_DRUG_CLASS_COUNT);
    assert_eq!(DrugClass::NUM_CLASSES, EXPECTED_DRUG_CLASS_COUNT);
    assert_eq!(fixture.emergence_bits.len(), EXPECTED_EMERGENCE_CELLS);
    assert_eq!(
        EXPECTED_EMERGENCE_CELLS,
        EXPECTED_BACTERIA_COUNT * EXPECTED_MECHANISM_COUNT
    );
    assert_eq!(fixture.potency_bits.len(), EXPECTED_POTENCY_CELLS);
    assert_eq!(program().pair_potency().len(), EXPECTED_POTENCY_CELLS);
    assert_eq!(
        EXPECTED_POTENCY_CELLS,
        EXPECTED_BACTERIA_COUNT * EXPECTED_DRUG_COUNT
    );
    assert_eq!(fixture.cube_total_applicable, EXPECTED_APPLICABLE_CELLS);
    assert_eq!(fixture.config_keys.len(), EXPECTED_ACTIVE_CONFIG_KEYS);
    assert_eq!(
        live_substrate_config_keys().len(),
        EXPECTED_ACTIVE_CONFIG_KEYS
    );

    // Axis order binding: bacteria, drug, and drug-class identities.
    assert!(
        compare_vectors(
            "bacteria order",
            &fixture.bacteria_names,
            &BACTERIA_LIST
                .iter()
                .map(|name| name.to_string())
                .collect::<Vec<_>>()
        )
        .is_empty(),
        "BACTERIA_LIST order drift"
    );
    assert!(
        compare_vectors(
            "drug order",
            &fixture.drug_names,
            &DRUG_SHORT_NAMES
                .iter()
                .map(|name| name.to_string())
                .collect::<Vec<_>>()
        )
        .is_empty(),
        "DRUG_SHORT_NAMES order drift"
    );
    for (drug_idx, &class_idx) in fixture.drug_class_indices.iter().enumerate() {
        assert_eq!(
            DRUG_CLASS_LOOKUP[drug_idx], class_idx,
            "drug-class lookup drift for {}",
            fixture.drug_names[drug_idx]
        );
        assert_eq!(
            DrugClass::all()[class_idx].as_str(),
            fixture.drug_class_names[drug_idx],
            "drug-class name drift for {}",
            fixture.drug_names[drug_idx]
        );
    }
}

#[test]
fn v1_c2e312_config_keys_match_fixture_and_live_parameters() {
    let fixture = fixtures();
    let live = live_substrate_config_keys();
    let mismatches = compare_sets("config_keys_active", &fixture.config_keys, &live);
    if !mismatches.is_empty() {
        panic!(
            "config-key set mismatch ({} differences):\n{}",
            mismatches.len(),
            mismatches.join("\n")
        );
    }
}

// ---------------------------------------------------------------------------
// Layer C: mutation-sensitive negative tests
// ---------------------------------------------------------------------------

#[test]
fn mutation_flip_one_host_mask_bit_is_detected() {
    let expected = fixtures().host_mask_rows.clone();
    let actual = compiled_host_mask_rows();
    assert!(compare_vectors("host_mask_rows", &expected, &actual).is_empty());

    let mut mutated = expected.clone();
    let flip = mutated[0]
        .bytes()
        .position(|c| c == b'1')
        .expect("row 0 must have a set bit to flip");
    mutated[0].replace_range(flip..=flip, "0");
    let mismatches = compare_vectors("host_mask_rows", &mutated, &actual);
    assert_eq!(
        mismatches.len(),
        1,
        "one flipped host bit must be detected: {mismatches:?}"
    );
    assert_ne!(
        sha256_hex(&mutated.join("\n")),
        PINNED_HOST_MASK_ROWS_SHA256,
        "canonical host-mask hash must move under the mutation"
    );
}

#[test]
fn mutation_drop_one_mechanism_name_is_detected() {
    let expected = fixtures().mechanism_config_names.clone();
    let actual = compiled_mechanism_names();
    assert!(compare_vectors("mechanism_names", &expected, &actual).is_empty());

    let mut mutated = expected.clone();
    let dropped = mutated.remove(7);
    let mismatches = compare_vectors("mechanism_names", &mutated, &actual);
    assert!(
        !mismatches.is_empty(),
        "dropping mechanism {dropped} must be detected"
    );
    assert!(
        mismatches.iter().any(|m| m.contains("length differs")),
        "the drop must surface as a length mismatch: {mismatches:?}"
    );
}

#[test]
fn mutation_change_one_potency_cell_by_one_ulp_is_detected() {
    let expected = adopted_surfaces().potency_bits.clone();
    let actual = compiled_potency_bits();
    assert!(compare_vectors("potency_surface", &expected, &actual).is_empty());

    // One ULP up on a positive binary64 cell = bits + 1 (all potency values
    // are clamped to [0, 1], so the sign bit is never set).
    let cell = 0_usize;
    let mut mutated = expected.clone();
    mutated[cell] = expected[cell] + 1;
    let mismatches = compare_vectors("potency_surface", &mutated, &actual);
    assert_eq!(
        mismatches.len(),
        1,
        "one ULP change must be detected: {mismatches:?}"
    );
}

#[test]
fn mutation_misspelled_burkholdera_emergence_key_is_detected_as_set_mismatch() {
    // The live PARAMETERS map must carry the correctly spelled key and must
    // never have carried the misspelling.
    assert!(
        PARAMETERS.contains_key(CORRECT_BURKHOLDERIA_KEY),
        "correctly spelled key missing from PARAMETERS: {CORRECT_BURKHOLDERIA_KEY}"
    );
    assert!(
        !PARAMETERS.contains_key(MISSPELLED_BURKHOLDERA_KEY),
        "misspelled key present in PARAMETERS: {MISSPELLED_BURKHOLDERA_KEY}"
    );

    let expected = fixtures().config_keys.clone();
    let actual = live_substrate_config_keys();
    assert!(compare_sets("config_keys_active", &expected, &actual).is_empty());

    let mut mutated = expected.clone();
    assert!(mutated.remove(CORRECT_BURKHOLDERIA_KEY));
    assert!(mutated.insert(MISSPELLED_BURKHOLDERA_KEY.to_string()));
    let mismatches = compare_sets("config_keys_active", &mutated, &actual);
    assert_eq!(
        mismatches.len(),
        2,
        "the typo must surface as one missing + one unexpected key: {mismatches:?}"
    );
    assert!(
        mismatches
            .iter()
            .any(|m| m.contains(CORRECT_BURKHOLDERIA_KEY))
            && mismatches
                .iter()
                .any(|m| m.contains(MISSPELLED_BURKHOLDERA_KEY)),
        "both sides of the typo must be reported: {mismatches:?}"
    );
}

#[test]
fn mutation_reorder_two_mechanism_names_is_detected() {
    let expected = fixtures().mechanism_config_names.clone();
    let actual = compiled_mechanism_names();
    assert!(compare_vectors("mechanism_names", &expected, &actual).is_empty());

    let mut mutated = expected.clone();
    mutated.swap(0, 1);
    let mismatches = compare_vectors("mechanism_names", &mutated, &actual);
    assert_eq!(
        mismatches.len(),
        2,
        "the swap must move exactly two cells: {mismatches:?}"
    );
    // Order drift, not content drift: as sets the mutated list still agrees.
    let mutated_set: BTreeSet<String> = mutated.into_iter().collect();
    let actual_set: BTreeSet<String> = actual.into_iter().collect();
    assert!(compare_sets("mechanism_names(set)", &mutated_set, &actual_set).is_empty());
}

#[test]
fn mutation_flip_one_applicability_cube_cell_is_detected() {
    let expected = adopted_surfaces().cube_rows.clone();
    let from_cache = compiled_cube_rows_from_key_cache();
    let from_program = compiled_cube_rows_from_program();
    assert!(compare_vectors("applicability_cube(cache)", &expected, &from_cache).is_empty());
    assert!(compare_vectors("applicability_cube(program)", &expected, &from_program).is_empty());

    let mut mutated = expected.clone();
    let row = 0_usize;
    let cell = mutated[row]
        .bytes()
        .position(|c| c == b'0')
        .expect("row 0 must have a clear bit");
    mutated[row].replace_range(cell..=cell, "1");
    let cache_misses = compare_vectors("applicability_cube(cache)", &mutated, &from_cache);
    let program_misses = compare_vectors("applicability_cube(program)", &mutated, &from_program);
    assert_eq!(
        cache_misses.len(),
        1,
        "cube flip vs cache: {cache_misses:?}"
    );
    assert_eq!(
        program_misses.len(),
        1,
        "cube flip vs program: {program_misses:?}"
    );
}

#[test]
fn mutation_change_one_derived_status_cell_is_detected() {
    let actual = current_store_statuses();
    let expected = actual.clone();
    assert!(compare_vectors("derived_status", &expected, &actual).is_empty());

    let mechanisms = ResistanceMechanism::all();
    let cell = expected
        .iter()
        .enumerate()
        .position(|(index, &status)| {
            status == BacteriumMechanismStatus::DeNovo
                && mechanism_is_hgt_transferable(mechanisms[index % mechanisms.len()])
        })
        .expect("current calibration must contain a transferable DeNovo cell to mutate");
    let mut mutated = expected.clone();
    mutated[cell] = BacteriumMechanismStatus::HgtOnly;
    let mismatches = compare_vectors("derived_status", &mutated, &actual);
    assert_eq!(
        mismatches.len(),
        1,
        "status cell change must be detected: {mismatches:?}"
    );

    // ENCODING.md: a DeNovo -> HgtOnly change also moves derived_status_masks
    // (the de_novo bit of that bacterium clears).
    let actual_masks = current_program_status_mask_rows();
    assert!(compare_vectors(
        "derived_status_masks",
        &masks_from_statuses(&expected),
        &actual_masks
    )
    .is_empty());
    let mask_misses = compare_vectors(
        "derived_status_masks",
        &masks_from_statuses(&mutated),
        &actual_masks,
    );
    assert_eq!(
        mask_misses.len(),
        1,
        "the de_novo mask row must move under the status mutation: {mask_misses:?}"
    );
}

#[test]
fn emergence_grid_missing_key_would_read_as_zero_so_completeness_is_pinned() {
    // Actual behavior of the store reader:
    // `BacteriaMechanismEmergenceRates::from_map` (src/config.rs:3177-3197)
    // looks every grid key up via `get_or_default(map, key, 0.0)`, so a
    // MISSING key is silently indistinguishable from an explicitly configured
    // 0.0 — it is NOT an error. Missing-vs-zero is therefore pinned by grid
    // completeness: here against the independent fixture, and by
    // tests/config_invariants.rs::bacterium_mechanism_emergence_grid_is_complete_and_exact.
    let store = parameter_store();
    let mut explicit_zero_cells = 0_usize;
    for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
        for (mechanism_idx, &mechanism) in ResistanceMechanism::all().iter().enumerate() {
            let key = format!(
                "bacteria_{bacteria}_mechanism_{}_emergence_rate",
                mechanism.as_str()
            );
            let value = PARAMETERS.get(&key).unwrap_or_else(|| {
                panic!("missing emergence key {key} would silently read as 0.0 in the store")
            });
            let rate = store
                .bacteria_mechanism_emergence
                .rate(bacteria_idx, mechanism_idx);
            assert_eq!(
                rate.to_bits(),
                value.to_bits(),
                "store rate must be the explicit map value, not the missing-key default: {key}"
            );
            if rate == 0.0 {
                explicit_zero_cells += 1;
            }
        }
    }
    assert!(
        explicit_zero_cells > 0,
        "the grid contains explicit 0.0 cells; their keys must exist so a \
         missing key cannot masquerade as a configured zero"
    );
}

// ---------------------------------------------------------------------------
// Layer D: genotype-detail summary layout identity surface (S44)
// ---------------------------------------------------------------------------

#[test]
fn daily_genotype_detail_layout_matches_resistance_mechanism_all_order() {
    let program = program();
    // Production construction path: SummaryExchange::new is fed
    // program.{bacteria,drug,mechanism}_count (src/engine_v3/genotype_epoch.rs:1806-1817)
    // and builds DailyGenotypeDetailSummaryLayout::new from them
    // (src/engine_v3/genotype_epoch.rs:974-975).
    let layout = DailyGenotypeDetailSummaryLayout::new(
        program.bacteria_count(),
        program.drug_count(),
        program.mechanism_count(),
    );
    assert_eq!(layout.bacteria_count(), EXPECTED_BACTERIA_COUNT);
    assert_eq!(layout.drug_count(), EXPECTED_DRUG_COUNT);
    assert_eq!(layout.mechanism_count(), EXPECTED_MECHANISM_COUNT);
    assert_eq!(
        layout.mechanism_cell_count(),
        EXPECTED_BACTERIA_COUNT * EXPECTED_MECHANISM_COUNT,
        "genotype-detail bacteria×mechanism cell count drift"
    );
    assert_eq!(layout.pair_count(), EXPECTED_POTENCY_CELLS);

    // The layout's mechanism_index(bacteria, mechanism) = bacteria *
    // mechanism_count + mechanism (src/engine_v3/daily_summary.rs:523-527);
    // the science program's mechanism_bacteria_index uses the identical
    // row-major formula over the same counts, so pinning one pins the other.
    for bacteria in 0..EXPECTED_BACTERIA_COUNT {
        for mechanism in 0..EXPECTED_MECHANISM_COUNT {
            assert_eq!(
                program.mechanism_bacteria_index(bacteria, mechanism),
                bacteria * EXPECTED_MECHANISM_COUNT + mechanism,
                "mechanism axis index drift at ({bacteria}, {mechanism})"
            );
        }
    }

    // Writers fill the layout by u64 mask bit position
    // (InfectionMechanismTracker, src/engine_v3/genotype_epoch.rs:2755-2758),
    // and bit i is mechanism i of ResistanceMechanism::all() — the identity
    // the fixture mask rows already pin. Assert the program's per-cell
    // accessor agrees with its own mask bits so the ordering cannot drift
    // between the mask surface and the indexed surface.
    for bacteria in 0..EXPECTED_BACTERIA_COUNT {
        let mask = program.host_eligible_mechanism_mask(bacteria);
        for mechanism in 0..EXPECTED_MECHANISM_COUNT {
            assert_eq!(
                program.mechanism_host_is_eligible(mechanism, bacteria),
                mask & (1u64 << mechanism) != 0,
                "mask-bit vs indexed accessor drift at ({bacteria}, {mechanism})"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Layer E — fixture byte/manifest/source-identity contract
// ---------------------------------------------------------------------------

fn read_fixture_bytes(name: &str) -> Vec<u8> {
    let path = fixture_dir().join(name);
    std::fs::read(&path)
        .unwrap_or_else(|error| panic!("failed to read fixture {}: {error}", path.display()))
}

fn sha256_bytes(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    let mut hex = String::with_capacity(64);
    for byte in digest {
        hex.push_str(&format!("{byte:02x}"));
    }
    hex
}

fn assert_documented_text_bytes(name: &str, bytes: &[u8]) {
    let text = std::str::from_utf8(bytes)
        .unwrap_or_else(|error| panic!("{name}: fixture is not UTF-8: {error}"));
    assert!(
        !text.contains('\r'),
        "{name}: fixture contract requires LF-only bytes; found CR"
    );
    assert!(
        text.ends_with('\n') && !text.ends_with("\n\n"),
        "{name}: fixture contract requires exactly one terminal LF"
    );
}

/// Pin the manifest's raw bytes separately because it cannot hash
/// itself. Parse every `file:` entry, hash each file's raw bytes and
/// require UTF-8 with LF endings and a single terminal LF. Enumerate
/// the directory to catch both missing and undocumented files. The
/// former exception for `OFFICIAL_RUNTIME_CHECK.txt` no longer applies.
#[test]
fn fixture_manifest_byte_integrity() {
    let manifest_bytes = read_fixture_bytes("MANIFEST.sha256");
    assert_eq!(
        sha256_bytes(&manifest_bytes),
        PINNED_MANIFEST_RAW_SHA256,
        "MANIFEST.sha256 raw bytes drifted from the pinned hash"
    );
    assert_documented_text_bytes("MANIFEST.sha256", &manifest_bytes);
    let manifest = String::from_utf8(manifest_bytes).expect("manifest is UTF-8");

    let mut managed: BTreeMap<String, String> = BTreeMap::new();
    for (line_no, line) in manifest.lines().enumerate() {
        let Some((hash, name)) = line.split_once("  file:") else {
            continue;
        };
        assert!(
            managed.insert(name.to_string(), hash.to_string()).is_none(),
            "duplicate file: entry {name} at line {}",
            line_no + 1
        );
    }
    assert!(
        managed.contains_key("SOURCE_IDENTITIES.sha256"),
        "the source-identity fixture must chain through the pinned manifest"
    );

    for (name, pinned) in &managed {
        let bytes = read_fixture_bytes(name);
        assert_documented_text_bytes(name, &bytes);
        assert_eq!(
            &sha256_bytes(&bytes),
            pinned,
            "{name}: raw bytes no longer match the manifest (checkout line endings?)"
        );
    }

    let mut on_disk: BTreeSet<String> = BTreeSet::new();
    for entry in std::fs::read_dir(fixture_dir()).expect("fixture dir readable") {
        let entry = entry.expect("fixture dir entry");
        assert!(
            entry.file_type().expect("file type").is_file(),
            "{}: unexpected non-file entry in the fixture directory",
            entry.file_name().to_string_lossy()
        );
        on_disk.insert(entry.file_name().to_string_lossy().into_owned());
    }
    let mut expected: BTreeSet<String> = managed.keys().cloned().collect();
    expected.insert("MANIFEST.sha256".to_string());
    // Require the exact managed set. Even optional diagnostics would
    // change the directory contents.
    assert_eq!(
        on_disk, expected,
        "fixture directory contents differ from the managed set"
    );
}

/// Compare every field of the generated `deltas` object for direct
/// parent 13e99a3 and tip c2e312. The extractor recomputes the values
/// from parsed official sources and rejects mismatches. Also compare
/// the tip values with the live compiled dimensions above.
#[test]
fn expected_hashes_delta_inventory_is_pinned() {
    let text = read_fixture("EXPECTED_HASHES.json");
    assert!(
        text.contains(
            "\"previous_frozen_substrate_commit\": \"54513895b1f31728f79256e1064a02b8309efadc\""
        ),
        "the third identity (previous frozen substrate) drifted"
    );
    for (key, value) in [
        (
            "parameter_value_changes",
            EXPECTED_DELTA_PARAMETER_VALUE_CHANGES,
        ),
        (
            "emergence_rate_changes",
            EXPECTED_DELTA_EMERGENCE_RATE_CHANGES,
        ),
        ("enhancement_changes", EXPECTED_DELTA_ENHANCEMENT_CHANGES),
        ("active_keys_parent", EXPECTED_DELTA_ACTIVE_KEYS_PARENT),
        ("active_keys_tip", EXPECTED_DELTA_ACTIVE_KEYS_TIP),
        ("active_keys_added", EXPECTED_DELTA_ACTIVE_KEYS_ADDED),
        ("active_keys_removed", EXPECTED_DELTA_ACTIVE_KEYS_REMOVED),
        (
            "removed_commented_remnants",
            EXPECTED_DELTA_REMOVED_COMMENTED_REMNANTS,
        ),
        ("route_pairs_parent", EXPECTED_DELTA_ROUTE_PAIRS_PARENT),
        ("route_pairs_tip", EXPECTED_DELTA_ROUTE_PAIRS_TIP),
        (
            "applicable_cells_parent",
            EXPECTED_DELTA_APPLICABLE_CELLS_PARENT,
        ),
        ("applicable_cells_tip", EXPECTED_DELTA_APPLICABLE_CELLS_TIP),
        ("potency_diff_cells", EXPECTED_DELTA_POTENCY_DIFF_CELLS),
    ] {
        assert!(
            text.contains(&format!("\"{key}\": {value}")),
            "EXPECTED_HASHES.json deltas entry `\"{key}\": {value}` drifted"
        );
    }
    // The tip-side delta values must agree with the live pinned dimensions.
    assert_eq!(EXPECTED_DELTA_ACTIVE_KEYS_TIP, EXPECTED_ACTIVE_CONFIG_KEYS);
    assert_eq!(EXPECTED_DELTA_ROUTE_PAIRS_TIP, EXPECTED_ROUTE_PAIRS);
    assert_eq!(
        EXPECTED_DELTA_APPLICABLE_CELLS_TIP,
        EXPECTED_APPLICABLE_CELLS
    );
}

/// Verify the ba6e48c overlay against the raw manifest hash, managed
/// file hashes, canonical overlay hash, official identities and exact
/// change inventory. Reject any undocumented file.
#[test]
fn v1_ba6e48c_overlay_fixture_is_fail_closed() {
    // 1. Manifest raw bytes are pinned.
    let manifest_bytes = overlay_fixture_bytes("MANIFEST.sha256");
    assert_eq!(
        sha256_bytes(&manifest_bytes),
        PINNED_BA6E48C_MANIFEST_RAW_SHA256,
        "v1_ba6e48c MANIFEST.sha256 raw bytes drifted"
    );
    let manifest = String::from_utf8(manifest_bytes).expect("manifest is UTF-8");
    // 2. Every managed file hashes to its manifest entry, and the fixture
    //    directory contains exactly the managed set.
    let mut managed: BTreeMap<String, String> = BTreeMap::new();
    let mut canonical_overlay = String::new();
    for line in manifest.lines() {
        if let Some((hash, name)) = line.split_once("  file:") {
            assert!(
                managed.insert(name.to_string(), hash.to_string()).is_none(),
                "duplicate file: entry {name}"
            );
        } else if let Some((hash, _)) = line.split_once("  canonical:emergence_overlay") {
            canonical_overlay = hash.to_string();
        }
    }
    assert_eq!(
        canonical_overlay, PINNED_BA6E48C_CANONICAL_OVERLAY_SHA256,
        "canonical overlay hash drifted"
    );
    for (name, pinned) in &managed {
        assert_eq!(
            &sha256_bytes(&overlay_fixture_bytes(name)),
            pinned,
            "{name}: raw bytes no longer match the manifest"
        );
    }
    let mut on_disk: BTreeSet<String> = BTreeSet::new();
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("v1_ba6e48c");
    for entry in std::fs::read_dir(&dir).expect("overlay fixture dir readable") {
        let entry = entry.expect("overlay fixture dir entry");
        assert!(entry.file_type().expect("file type").is_file());
        on_disk.insert(entry.file_name().to_string_lossy().into_owned());
    }
    let mut expected: BTreeSet<String> = managed.keys().cloned().collect();
    expected.insert("MANIFEST.sha256".to_string());
    assert_eq!(
        on_disk, expected,
        "overlay fixture directory must be managed"
    );
    // 3. Official identities: tip, direct parent (c2e312), trees, config
    //    blobs, and the source bundle hash, all pinned.
    let identities = overlay_fixture_text("SOURCE_IDENTITIES.sha256");
    for pinned in [
        format!("{BA6E48C_TIP_COMMIT}  commit:tip"),
        format!("{PINNED_TIP_COMMIT}  commit:direct_parent"),
        format!("{BA6E48C_TIP_TREE}  tree:tip"),
        format!("{PINNED_TIP_TREE}  tree:direct_parent"),
        format!("{BA6E48C_BUNDLE_SHA256}  bundle:official-v1-ba6e48c.bundle"),
    ] {
        assert!(
            identities.contains(&pinned),
            "missing pinned identity: {pinned}"
        );
    }
    // 4. The deterministic overlay fingerprint recomputes from the fixture
    //    rows and matches the pinned canonical hash.
    let overlay = ba6e48c_overlay();
    let canonical = overlay
        .cells
        .iter()
        .map(|&(bacteria, mechanism, old_bits, new_bits)| {
            format!("{bacteria}\t{mechanism}\t{old_bits:016x}\t{new_bits:016x}")
        })
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(
        sha256_hex(&canonical),
        PINNED_BA6E48C_CANONICAL_OVERLAY_SHA256,
        "the overlay rows no longer reproduce the pinned canonical fingerprint"
    );
    // 5. EXPECTED_HASHES.json pins the exact change inventory.
    let expected_json = overlay_fixture_text("EXPECTED_HASHES.json");
    for fragment in [
        format!("\"tip_commit\": \"{BA6E48C_TIP_COMMIT}\""),
        format!("\"direct_parent_commit\": \"{PINNED_TIP_COMMIT}\""),
        format!("\"bundle_sha256\": \"{BA6E48C_BUNDLE_SHA256}\""),
        format!("\"canonical_overlay_sha256\": \"{PINNED_BA6E48C_CANONICAL_OVERLAY_SHA256}\""),
        "\"changed_cells\": 80".to_string(),
        "\"q32_changed\": 77".to_string(),
        "\"q32_saturated_unchanged\": 3".to_string(),
        "\"q32_zero_to_positive\": 7".to_string(),
        "\"status_transitions\": 1".to_string(),
        "\"old_de_novo_mask_hex16\": \"00000c028e8ff0c7\"".to_string(),
        "\"new_de_novo_mask_hex16\": \"00000c128e8ff0c7\"".to_string(),
    ] {
        assert!(
            expected_json.contains(&fragment),
            "EXPECTED_HASHES.json missing pinned fragment: {fragment}"
        );
    }
    for (group, count) in EXPECTED_BA6E48C_GROUPS {
        assert!(
            expected_json.contains(&format!("\"{group}\": {count}")),
            "EXPECTED_HASHES.json group inventory drifted for {group}"
        );
    }
    // 6. The group inventory reproduces from the rows themselves.
    let mut group_counts: BTreeMap<&str, usize> = BTreeMap::new();
    for &(bacteria, _, _, _) in &overlay.cells {
        *group_counts
            .entry(fixtures().bacteria_names[bacteria].as_str())
            .or_insert(0) += 1;
    }
    for (group, count) in EXPECTED_BA6E48C_GROUPS {
        assert_eq!(
            group_counts.get(group),
            Some(&count),
            "overlay row inventory for {group} drifted"
        );
    }
    assert_eq!(group_counts.len(), EXPECTED_BA6E48C_GROUPS.len());
}

/// For the ba6e48c overlay, distinguish changed Q32 values from
/// unchanged saturated values. Check zero-to-positive transitions and
/// the single derived-status change.
#[test]
fn v1_ba6e48c_overlay_q32_consequences_are_exact() {
    let overlay = ba6e48c_overlay();
    let mut q32_changed = 0usize;
    let mut q32_saturated = 0usize;
    let mut zero_to_positive = 0usize;
    let mut saturated_cells = Vec::new();
    for &(bacteria, mechanism, old_bits, new_bits) in &overlay.cells {
        let old_v = f64::from_bits(old_bits);
        let new_v = f64::from_bits(new_bits);
        let old_q = overlay_unit_to_q32(old_v);
        let new_q = overlay_unit_to_q32(new_v);
        if old_q != new_q {
            q32_changed += 1;
        } else {
            q32_saturated += 1;
            saturated_cells.push((bacteria, mechanism, old_v, new_v));
        }
        if old_q == 0 && new_q > 0 {
            zero_to_positive += 1;
        }
    }
    assert_eq!(q32_changed, EXPECTED_BA6E48C_Q32_CHANGED);
    assert_eq!(
        q32_saturated, EXPECTED_BA6E48C_Q32_SATURATED_UNCHANGED,
        "the saturated-unchanged count must be exact"
    );
    assert_eq!(zero_to_positive, EXPECTED_BA6E48C_Q32_ZERO_TO_POSITIVE);
    // The three saturated cells clamp to 1.0 on both sides (unit_to_q32's
    // clamp is what makes them unchanged): E. faecium Fos 5->20 and
    // H. influenzae 23S / ErmB 9->30.
    for (bacteria, mechanism, old_v, new_v) in saturated_cells {
        assert!(
            old_v >= 1.0 && new_v >= 1.0,
            "saturated cell {} / {} must clamp to 1.0 on both sides",
            fixtures().bacteria_names[bacteria],
            fixtures().mechanism_config_names[mechanism]
        );
    }
}

/// The earlier frozen substrate `54513895` is a third identity.
/// The direct parent of c2e312 is 13e99a3. Only four surfaces carry
/// over unchanged from 54513895 to c2e312. Compare mechanism names,
/// host-mask rows, potency and derived status masks against the
/// committed 54513895 fixture manifest, whose raw hash is pinned below.
/// Require the other canonical surfaces to differ so comparing a
/// fixture to itself cannot pass.
#[test]
fn previous_frozen_substrate_54513895_continuity_holds() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/v1_54513895/MANIFEST.sha256");
    let bytes = std::fs::read(&path)
        .unwrap_or_else(|error| panic!("545 manifest readable at {}: {error}", path.display()));
    assert_eq!(
        sha256_bytes(&bytes),
        PINNED_545_MANIFEST_RAW_SHA256,
        "the committed v1_54513895 manifest drifted from the pinned raw hash"
    );
    let text = String::from_utf8(bytes).expect("545 manifest is UTF-8");
    let mut canonical: BTreeMap<String, String> = BTreeMap::new();
    for line in text.lines() {
        if let Some((hash, name)) = line.split_once("  canonical:") {
            canonical.insert(name.to_string(), hash.to_string());
        }
    }
    // The four surfaces recorded as unchanged must hash identically to the
    // c2e312 pinned constants.
    for (name, pinned) in [
        ("mechanism_names", PINNED_MECHANISM_NAMES_SHA256),
        ("host_mask_rows", PINNED_HOST_MASK_ROWS_SHA256),
        ("potency_surface", PINNED_POTENCY_SURFACE_SHA256),
        ("derived_status_masks", PINNED_DERIVED_STATUS_MASKS_SHA256),
    ] {
        assert_eq!(
            canonical.get(name).map(String::as_str),
            Some(pinned),
            "545->c2e312 continuity broken for canonical:{name}"
        );
    }
    // The remaining canonical surfaces MUST differ (enhancement retune,
    // applicability arm removals, key-set changes), so the equality above is
    // not a same-file artifact.
    for (name, pinned) in [
        (
            "mechanism_drug_effect_surface",
            PINNED_MECHANISM_DRUG_EFFECT_SURFACE_SHA256,
        ),
        ("config_keys_active", PINNED_CONFIG_KEYS_ACTIVE_SHA256),
        ("applicability_cube", PINNED_APPLICABILITY_CUBE_SHA256),
    ] {
        let old_hash = canonical
            .get(name)
            .unwrap_or_else(|| panic!("545 manifest carries canonical:{name}"));
        assert_ne!(
            old_hash, pinned,
            "canonical:{name} must DIFFER between 545 and c2e312 (the delta is real)"
        );
    }
}

/// Pin the official source identities without any Git dependency: parse
/// SOURCE_IDENTITIES.sha256 and require exactly the two pinned commits, the
/// two pinned tree identities (recomputed from `git rev-parse <c>^{tree}`),
/// and the eight pinned source blob identities, in the documented layout.
#[test]
fn fixture_source_identities_are_pinned() {
    let text = read_fixture("SOURCE_IDENTITIES.sha256");
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 12, "expected 2 commits + 2 trees + 8 blobs");

    let mut commits: BTreeMap<String, String> = BTreeMap::new();
    let mut trees: BTreeMap<String, String> = BTreeMap::new();
    let mut blobs: BTreeMap<(String, String), String> = BTreeMap::new();
    for line in lines {
        let (hash, name) = line
            .split_once("  ")
            .unwrap_or_else(|| panic!("malformed identity line: {line}"));
        if let Some(kind) = name.strip_prefix("commit:") {
            commits.insert(kind.to_string(), hash.to_string());
        } else if let Some(kind) = name.strip_prefix("tree:") {
            trees.insert(kind.to_string(), hash.to_string());
        } else if let Some(rest) = name.strip_prefix("blob:") {
            let (commit, path) = rest
                .split_once(':')
                .unwrap_or_else(|| panic!("malformed blob identity: {line}"));
            blobs.insert((commit.to_string(), path.to_string()), hash.to_string());
        } else {
            panic!("unknown identity kind in line: {line}");
        }
    }

    assert_eq!(commits.get("tip"), Some(&PINNED_TIP_COMMIT.to_string()));
    assert_eq!(
        commits.get("direct_parent"),
        Some(&PINNED_BASE_COMMIT.to_string())
    );
    assert_eq!(trees.get("tip"), Some(&PINNED_TIP_TREE.to_string()));
    assert_eq!(
        trees.get("direct_parent"),
        Some(&PINNED_BASE_TREE.to_string())
    );
    assert_eq!(blobs.len(), 8, "exactly eight source blobs are pinned");
    for (commit, path, blob) in PINNED_SOURCE_BLOBS {
        assert_eq!(
            blobs.get(&(commit.to_string(), path.to_string())),
            Some(&blob.to_string()),
            "blob identity drifted for {commit}:{path}"
        );
    }
}

// ---------------------------------------------------------------------------
// Load the ed0243b4 overlay from tests/fixtures/v1_ed0243b4/.
// ---------------------------------------------------------------------------

const ED0243B4_TIP_COMMIT: &str = "ed0243b479699a7dec29477997980653acd98de4";
const ED0243B4_TIP_TREE: &str = "5ea2967350b9c89c4bd2e705e7cae15c7b4ca7d6";
const ED0243B4_BASE_COMMIT: &str = "ba6e48c225ff25314a205315f77aa2a36901b204";
const PINNED_ED0243B4_MANIFEST_RAW_SHA256: &str =
    "8b8713a6bc9169cc9406bfbc640c8d6e5f9f62728297c8dc142c2a3f6b11bdf3";
const PINNED_ED0243B4_CANONICAL_OVERLAY_SHA256: &str =
    "bc32d3a22b7b78ce41ca2940a560db165b07ed8f920085b36f81a332adb06a7e";
const EXPECTED_ED0243B4_CHANGED_CELLS: usize = 312;
const EXPECTED_ED0243B4_Q32_CHANGED: usize = 300;
const EXPECTED_ED0243B4_Q32_SATURATED_UNCHANGED: usize = 12;
const EXPECTED_ED0243B4_Q32_ZERO_TO_POSITIVE: usize = 9;
const EXPECTED_ED0243B4_GROUPS: [(&str, usize); 19] = [
    ("acinetobacter_baumannii", 12),
    ("bacteroides_fragilis", 15),
    ("citrobacter_spp.", 23),
    ("enterobacter_cloacae", 19),
    ("enterobacter_spp.", 25),
    ("enterococcus_faecalis", 14),
    ("enterococcus_faecium", 14),
    ("haemophilus_influenzae", 12),
    ("invasive_non-typhoidal_salmonella_spp.", 17),
    ("klebsiella_pneumoniae", 12),
    ("moraxella_catarrhalis", 11),
    ("morganella_spp.", 20),
    ("p_stuartii", 14),
    ("proteus_spp.", 23),
    ("salmonella_enterica_serovar_paratyphi_a", 15),
    ("serratia_spp.", 22),
    ("staphylococcus_epidermidis", 7),
    ("stenotrophomonas_maltophilia", 15),
    ("yersinia_enterocolitica", 22),
];
const ED0243B4_RANGE_COMMITS: [&str; 6] = [
    "c43bd2a3b3f77508ecfe444bd56c0df4c5a04307",
    "64bf4d1948f07f793df561d0d828b39a77a1e708",
    "40ea5cba5080dc75d9ce185fddfae617090a278a",
    "e927b7a697907cd5ccaeba3c11b39b4ef85eb302",
    "a89795bff3989c2acc29780b53e17aa4696dd230",
    "ed0243b479699a7dec29477997980653acd98de4",
];

/// The 312-cell official ed0243b4 emergence overlay on the ba6e48c base.
struct Ed0243b4Overlay {
    /// (bacteria_idx, mechanism_idx, old_bits, new_bits) in overlay row order.
    cells: Vec<(usize, usize, u64, u64)>,
}

static ED0243B4_OVERLAY: OnceLock<Ed0243b4Overlay> = OnceLock::new();

fn ed0243b4_fixture_bytes(name: &str) -> Vec<u8> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("v1_ed0243b4")
        .join(name);
    std::fs::read(&path)
        .unwrap_or_else(|error| panic!("failed to read fixture {}: {error}", path.display()))
}

fn ed0243b4_fixture_text(name: &str) -> String {
    String::from_utf8(ed0243b4_fixture_bytes(name)).expect("ed0243b4 fixture is UTF-8")
}

fn ed0243b4_overlay() -> &'static Ed0243b4Overlay {
    ED0243B4_OVERLAY.get_or_init(|| {
        let text = ed0243b4_fixture_text("emergence_overlay.tsv");
        let mut lines = text.lines();
        assert_eq!(
            lines.next(),
            Some(
                "bacteria_index\tbacteria\tmechanism_index\tmechanism\told_decimal\tnew_decimal\told_bits_hex\tnew_bits_hex"
            ),
            "ed0243b4 emergence_overlay.tsv header drift"
        );
        let mut cells = Vec::new();
        for line in lines {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 8, "malformed ed0243b4 overlay row: {line}");
            let bacteria_idx = cols[0]
                .parse::<usize>()
                .unwrap_or_else(|_| panic!("bad bacteria_index in row: {line}"));
            let mechanism_idx = cols[2]
                .parse::<usize>()
                .unwrap_or_else(|_| panic!("bad mechanism_index in row: {line}"));
            assert_eq!(
                cols[1],
                fixtures().bacteria_names[bacteria_idx],
                "ed0243b4 overlay bacteria name/index mismatch at row: {line}"
            );
            assert_eq!(
                cols[3],
                fixtures().mechanism_config_names[mechanism_idx],
                "ed0243b4 overlay mechanism name/index mismatch at row: {line}"
            );
            cells.push((
                bacteria_idx,
                mechanism_idx,
                parse_bits_hex(cols[6], "ed0243b4 old_bits_hex"),
                parse_bits_hex(cols[7], "ed0243b4 new_bits_hex"),
            ));
        }
        assert_eq!(
            cells.len(),
            EXPECTED_ED0243B4_CHANGED_CELLS,
            "the ed0243b4 overlay must carry exactly the 312 official changed cells"
        );
        Ed0243b4Overlay { cells }
    })
}

/// Verify the ed0243b4 raw manifest hash, managed file hashes,
/// canonical overlay hash and official identities for the tip, base
/// and six range commits. Check the exact inventory, host count,
/// single comment change and pinned pneumococcal value. Reject
/// undocumented files.
#[test]
fn v1_ed0243b4_overlay_fixture_is_fail_closed() {
    // 1. Manifest raw bytes are pinned.
    let manifest_bytes = ed0243b4_fixture_bytes("MANIFEST.sha256");
    assert_eq!(
        sha256_bytes(&manifest_bytes),
        PINNED_ED0243B4_MANIFEST_RAW_SHA256,
        "v1_ed0243b4 MANIFEST.sha256 raw bytes drifted"
    );
    let manifest = String::from_utf8(manifest_bytes).expect("manifest is UTF-8");
    // 2. Every managed file hashes to its manifest entry, and the fixture
    //    directory contains exactly the managed set.
    let mut managed: BTreeMap<String, String> = BTreeMap::new();
    let mut canonical_overlay = String::new();
    for line in manifest.lines() {
        if let Some((hash, name)) = line.split_once("  file:") {
            assert!(
                managed.insert(name.to_string(), hash.to_string()).is_none(),
                "duplicate file: entry {name}"
            );
        } else if let Some((hash, _)) = line.split_once("  canonical:emergence_overlay") {
            canonical_overlay = hash.to_string();
        }
    }
    assert_eq!(
        canonical_overlay, PINNED_ED0243B4_CANONICAL_OVERLAY_SHA256,
        "ed0243b4 canonical overlay hash drifted"
    );
    for (name, pinned) in &managed {
        assert_eq!(
            &sha256_bytes(&ed0243b4_fixture_bytes(name)),
            pinned,
            "{name}: raw bytes no longer match the manifest"
        );
    }
    let mut on_disk: BTreeSet<String> = BTreeSet::new();
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("v1_ed0243b4");
    for entry in std::fs::read_dir(&dir).expect("ed0243b4 fixture dir readable") {
        let entry = entry.expect("ed0243b4 fixture dir entry");
        assert!(entry.file_type().expect("file type").is_file());
        on_disk.insert(entry.file_name().to_string_lossy().into_owned());
    }
    let mut expected: BTreeSet<String> = managed.keys().cloned().collect();
    expected.insert("MANIFEST.sha256".to_string());
    assert_eq!(
        on_disk, expected,
        "ed0243b4 fixture directory must be managed"
    );
    // 3. Official identities: tip, base, both trees, and all six range
    //    commits, all pinned.
    let identities = ed0243b4_fixture_text("SOURCE_IDENTITIES.sha256");
    for pinned in [
        format!("{ED0243B4_TIP_COMMIT}  commit:tip"),
        format!("{ED0243B4_BASE_COMMIT}  commit:base"),
        format!("{ED0243B4_TIP_TREE}  tree:tip"),
        format!("{BA6E48C_TIP_TREE}  tree:base"),
    ] {
        assert!(
            identities.contains(&pinned),
            "missing pinned identity: {pinned}"
        );
    }
    for commit in ED0243B4_RANGE_COMMITS {
        assert!(
            identities.contains(&format!("{commit}  commit:range")),
            "missing pinned range commit: {commit}"
        );
    }
    // 4. The deterministic overlay fingerprint recomputes from the fixture
    //    rows and matches the pinned canonical hash.
    let overlay = ed0243b4_overlay();
    let canonical = overlay
        .cells
        .iter()
        .map(|&(bacteria, mechanism, old_bits, new_bits)| {
            format!("{bacteria}\t{mechanism}\t{old_bits:016x}\t{new_bits:016x}")
        })
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(
        sha256_hex(&canonical),
        PINNED_ED0243B4_CANONICAL_OVERLAY_SHA256,
        "the ed0243b4 overlay rows no longer reproduce the pinned canonical fingerprint"
    );
    // 5. EXPECTED_HASHES.json pins the exact change inventory, the witness,
    //    the comment change, and the pneumococcal record.
    let expected_json = ed0243b4_fixture_text("EXPECTED_HASHES.json");
    for fragment in [
        format!("\"tip_commit\": \"{ED0243B4_TIP_COMMIT}\""),
        format!("\"base_commit\": \"{ED0243B4_BASE_COMMIT}\""),
        format!("\"canonical_overlay_sha256\": \"{PINNED_ED0243B4_CANONICAL_OVERLAY_SHA256}\""),
        "\"changed_cells\": 312".to_string(),
        "\"q32_changed\": 300".to_string(),
        "\"q32_saturated_unchanged\": 12".to_string(),
        "\"q32_zero_to_positive\": 9".to_string(),
        "\"raw_zero_crossings\": 0".to_string(),
        "\"status_transitions\": 0".to_string(),
        "\"raw_positive_hosts_base\": 8".to_string(),
        "\"raw_positive_hosts_tip\": 8".to_string(),
        "\"q32_positive_hosts_base\": 7".to_string(),
        "\"q32_positive_hosts_tip\": 8".to_string(),
        "\"key\": \"streptococcus_pneumoniae_acquisition_log_odds_baseline\"".to_string(),
        "\"official_value\": -12.25".to_string(),
        "\"official_value_base\": -12.25".to_string(),
        "\"official_value_tip\": -12.25".to_string(),
        "\"old\": \"classes: pen; very low provisional TEM-1-family rate\"".to_string(),
        "\"new\": \"classes: pen; provisional TEM-1-family rate\"".to_string(),
    ] {
        assert!(
            expected_json.contains(&fragment),
            "EXPECTED_HASHES.json missing pinned fragment: {fragment}"
        );
    }
    for (group, count) in EXPECTED_ED0243B4_GROUPS {
        assert!(
            expected_json.contains(&format!("\"{group}\": {count}")),
            "EXPECTED_HASHES.json group inventory drifted for {group}"
        );
    }
    // 6. The group inventory reproduces from the rows themselves.
    let mut group_counts: BTreeMap<&str, usize> = BTreeMap::new();
    for &(bacteria, _, _, _) in &overlay.cells {
        *group_counts
            .entry(fixtures().bacteria_names[bacteria].as_str())
            .or_insert(0) += 1;
    }
    for (group, count) in EXPECTED_ED0243B4_GROUPS {
        assert_eq!(
            group_counts.get(group),
            Some(&count),
            "ed0243b4 overlay row inventory for {group} drifted"
        );
    }
    assert_eq!(group_counts.len(), EXPECTED_ED0243B4_GROUPS.len());
}

/// For ed0243b4, distinguish changed Q32 values from saturated values
/// that stayed fixed. Nine Proteus cells cross from zero to positive
/// in Q32. No raw value crosses zero, so derived status stays fixed.
/// The Proteus cell accounts for the compiled narrow-spectrum host
/// count transition 7 -> 8. The raw count remains 8 at both endpoints.
#[test]
fn v1_ed0243b4_overlay_q32_consequences_are_exact() {
    let overlay = ed0243b4_overlay();
    let mut q32_changed = 0usize;
    let mut q32_saturated = 0usize;
    let mut zero_to_positive = 0usize;
    let mut saturated_cells = Vec::new();
    let mut proteus_narrow_z2p = 0usize;
    for &(bacteria, mechanism, old_bits, new_bits) in &overlay.cells {
        let old_v = f64::from_bits(old_bits);
        let new_v = f64::from_bits(new_bits);
        // No cell crosses raw zero in either direction: every derived
        // ExcludedHost/DeNovo/HgtOnly/EligibleNoDeNovo status (raw rate > 0)
        // and every de-novo mask is unchanged by this overlay.
        assert!(
            old_v > 0.0 && new_v > 0.0,
            "cell {} / {} crosses raw zero — a status transition would be required",
            fixtures().bacteria_names[bacteria],
            fixtures().mechanism_config_names[mechanism]
        );
        let old_q = overlay_unit_to_q32(old_v);
        let new_q = overlay_unit_to_q32(new_v);
        if old_q != new_q {
            q32_changed += 1;
        } else {
            q32_saturated += 1;
            saturated_cells.push((bacteria, mechanism, old_v, new_v));
        }
        if old_q == 0 && new_q > 0 {
            zero_to_positive += 1;
            if fixtures().bacteria_names[bacteria] == "proteus_spp." && mechanism == 36 {
                proteus_narrow_z2p += 1;
            }
        }
    }
    assert_eq!(q32_changed, EXPECTED_ED0243B4_Q32_CHANGED);
    assert_eq!(
        q32_saturated, EXPECTED_ED0243B4_Q32_SATURATED_UNCHANGED,
        "the saturated-unchanged count must be exact"
    );
    assert_eq!(zero_to_positive, EXPECTED_ED0243B4_Q32_ZERO_TO_POSITIVE);
    assert_eq!(
        proteus_narrow_z2p, 1,
        "the Proteus narrow-spectrum cell must be the host-count witness"
    );
    // All twelve saturated cells clamp to 1.0 on both sides.
    for (bacteria, mechanism, old_v, new_v) in saturated_cells {
        assert!(
            old_v >= 1.0 && new_v >= 1.0,
            "saturated cell {} / {} must clamp to 1.0 on both sides",
            fixtures().bacteria_names[bacteria],
            fixtures().mechanism_config_names[mechanism]
        );
    }
}

/// The typed acquisition baseline must project the current calibration map;
/// historical fixed-value claims remain in their immutable source fixtures.
#[test]
fn current_default_pneumococcal_baseline_matches_parameter_map() {
    let streptococcus = BACTERIA_LIST
        .iter()
        .position(|&name| name == "streptococcus_pneumoniae")
        .expect("streptococcus_pneumoniae in the active bacteria axis");
    let store = parameter_store();
    let value = store.bacteria.acquisition_log_odds_baseline[streptococcus];
    let configured =
        store.required_numeric("streptococcus_pneumoniae_acquisition_log_odds_baseline");
    assert_eq!(
        value.to_bits(),
        configured.to_bits(),
        "the typed pneumococcal acquisition baseline must match the current parameter map bit-exactly"
    );
}
