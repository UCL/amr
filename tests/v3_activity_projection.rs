//! Check v3 activity projection against the official source.
//!
//! The independent extraction in
//! `tests/fixtures/v1_ed0243b4_activity_projection/` supplies the expected
//! values. Check every compiled penetration `f64` bit pattern, the exact
//! drug and syndrome roster order, the official order of operations and
//! the managed fixture manifest. Comparing against another representation
//! in this tree could let the same error appear on both sides.

use amr_project::config::parameter_store;
use amr_project::engine_v3::genotype_epoch::{
    activity_terms_for_integration_test, current_v1_output_activity_terms_for_integration_test,
};
use amr_project::engine_v3::V3ScientificProgram;
use amr_project::simulation::population::DRUG_SHORT_NAMES;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

const SYNDROME_COUNT: usize = 11;
const DRUG_COUNT: usize = 62;
const CELL_COUNT: usize = SYNDROME_COUNT * DRUG_COUNT;
const EXPECTED_SYNDROME_NAMES: [&str; SYNDROME_COUNT] = [
    "none",
    "uti",
    "skin_soft_tissue",
    "respiratory",
    "bloodstream",
    "intra_abdominal",
    "cns_meningitis",
    "gastrointestinal",
    "genital_sti",
    "bone_joint",
    "other",
];
const MANAGED_FIXTURE_FILES: [&str; 5] = [
    "ENCODING.md",
    "EXPECTED_HASHES.json",
    "SOURCE_IDENTITIES.sha256",
    "formula_slices.md",
    "penetration.tsv",
];
const PENETRATION_TABLE_CANONICAL_SHA256: &str =
    "468ac0b453fdf0d2cb502c0f7d8af7017ea92a8f5ac95daaa646b4e2c27abfd8";
const MANIFEST_RAW_SHA256: &str =
    "73ae0eae81cb4b4d387094cd17960fb9e7bef43a461622fb2ecd5374d0d5c60d";

#[derive(Debug, Clone)]
struct PenetrationRow {
    syndrome: usize,
    syndrome_name: String,
    drug: usize,
    drug_name: String,
    decimal: String,
    bits: u64,
}

fn fixture_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("v1_ed0243b4_activity_projection")
        .join(name)
}

fn read_fixture(name: &str) -> String {
    std::fs::read_to_string(fixture_path(name))
        .unwrap_or_else(|error| panic!("failed to read fixture {name}: {error}"))
}

fn parse_bits_hex(text: &str, context: &str) -> u64 {
    u64::from_str_radix(text, 16).unwrap_or_else(|_| panic!("{context}: malformed bits hex {text}"))
}

fn penetration_rows() -> Vec<PenetrationRow> {
    let text = read_fixture("penetration.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some(
            "syndrome_index\tsyndrome\tdrug_index\tdrug\tpenetration_decimal\tpenetration_bits_hex"
        ),
        "penetration.tsv header drift"
    );
    let mut rows = Vec::new();
    for line in lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 6, "malformed penetration.tsv row: {line}");
        let row = PenetrationRow {
            syndrome: cols[0].parse::<usize>().expect("syndrome_index"),
            syndrome_name: cols[1].to_string(),
            drug: cols[2].parse::<usize>().expect("drug_index"),
            drug_name: cols[3].to_string(),
            decimal: cols[4].to_string(),
            bits: parse_bits_hex(cols[5], "penetration_bits_hex"),
        };
        assert_eq!(
            f64::from_bits(row.bits).to_bits(),
            row.decimal
                .parse::<f64>()
                .expect("penetration_decimal")
                .to_bits(),
            "decimal/bits disagreement in row: {line}"
        );
        rows.push(row);
    }
    rows
}

fn canonical_table_hash(rows: &[PenetrationRow]) -> String {
    let canonical = rows
        .iter()
        .map(|row| format!("{}\t{}\t{:016x}", row.syndrome, row.drug, row.bits))
        .collect::<Vec<_>>()
        .join("\n");
    let digest = Sha256::digest(canonical.as_bytes());
    digest.iter().map(|byte| format!("{byte:02x}")).collect()
}

fn sha256_hex(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    digest.iter().map(|byte| format!("{byte:02x}")).collect()
}

/// Exact MANIFEST.sha256 parser: every line must be a well-formed
/// `<64 lowercase hex>  file:<name>` entry or the single
/// `canonical:penetration_table` entry. Unknown, duplicate, missing, or
/// malformed lines are hard failures; the managed file set must be exactly
/// the pinned five (MANIFEST.sha256 does not list itself).
fn parse_manifest() -> (BTreeMap<String, String>, String) {
    let manifest = read_fixture("MANIFEST.sha256");
    let mut managed: BTreeMap<String, String> = BTreeMap::new();
    let mut canonical: Option<String> = None;
    for line in manifest.lines() {
        let (hash, rest) = line
            .split_once("  ")
            .unwrap_or_else(|| panic!("malformed MANIFEST line (no hash/name separator): {line}"));
        assert_eq!(hash.len(), 64, "malformed MANIFEST hash length: {line}");
        assert!(
            hash.bytes()
                .all(|byte| byte.is_ascii_hexdigit() && !byte.is_ascii_uppercase()),
            "malformed MANIFEST hash (need 64 lowercase hex): {line}"
        );
        if let Some(name) = rest.strip_prefix("file:") {
            assert!(!name.is_empty(), "empty MANIFEST file name: {line}");
            assert!(
                managed.insert(name.to_string(), hash.to_string()).is_none(),
                "duplicate file: entry {name}"
            );
        } else if rest == "canonical:penetration_table" {
            assert!(
                canonical.replace(hash.to_string()).is_none(),
                "duplicate canonical:penetration_table entry"
            );
        } else {
            panic!("unknown MANIFEST entry: {line}");
        }
    }
    let canonical = canonical.expect("missing canonical:penetration_table");
    let managed_names: BTreeSet<String> = managed.keys().cloned().collect();
    let expected_names: BTreeSet<String> = MANAGED_FIXTURE_FILES
        .iter()
        .map(|name| name.to_string())
        .collect();
    assert_eq!(
        managed_names, expected_names,
        "MANIFEST managed file set drift (missing or extra entries)"
    );
    (managed, canonical)
}

#[test]
fn penetration_rosters_match_official_order() {
    let rows = penetration_rows();
    assert_eq!(rows.len(), CELL_COUNT, "the table must be exactly 11x62");
    assert_eq!(DRUG_SHORT_NAMES.len(), DRUG_COUNT);
    for (index, row) in rows.iter().enumerate() {
        let expected_syndrome = index / DRUG_COUNT;
        let expected_drug = index % DRUG_COUNT;
        assert_eq!(
            row.syndrome, expected_syndrome,
            "syndrome row-major drift at {index}"
        );
        assert_eq!(row.drug, expected_drug, "drug row-major drift at {index}");
        assert_eq!(
            row.syndrome_name, EXPECTED_SYNDROME_NAMES[row.syndrome],
            "syndrome roster drift at index {}",
            row.syndrome
        );
        assert_eq!(
            row.drug_name, DRUG_SHORT_NAMES[row.drug],
            "drug roster drift at index {}",
            row.drug
        );
    }
    let mut seen = BTreeSet::new();
    for row in &rows {
        assert!(
            seen.insert((row.syndrome, row.drug)),
            "duplicate cell: {row:?}"
        );
    }
}

#[test]
fn penetration_table_matches_compiled_store_cell_by_cell() {
    let store = parameter_store();
    for row in penetration_rows() {
        let actual = store.syndrome.drug_penetration(row.syndrome, row.drug);
        assert_eq!(
            actual.to_bits(),
            row.bits,
            "compiled store penetration drift at syndrome {} ({}) drug {} ({})",
            row.syndrome,
            row.syndrome_name,
            row.drug,
            row.drug_name
        );
    }
}

#[test]
fn penetration_table_matches_compiled_science_program_cell_by_cell() {
    let program = V3ScientificProgram::from_default_store();
    let surface = program.syndrome_drug_penetration();
    assert_eq!(surface.len(), CELL_COUNT);
    for row in penetration_rows() {
        let actual = surface[row.syndrome * DRUG_COUNT + row.drug];
        assert_eq!(
            actual.to_bits(),
            row.bits,
            "compiled science penetration drift at syndrome {} ({}) drug {} ({})",
            row.syndrome,
            row.syndrome_name,
            row.drug,
            row.drug_name
        );
    }
}

#[test]
fn penetration_fixture_manifest_is_fail_closed() {
    // Independent raw-bytes pin of the manifest itself, before any manifest
    // line is trusted: a coordinated fixture-plus-manifest edit must fail
    // here, mirroring the Python extractor --check authority. Transitively
    // this binds the exact formula_slices.md, EXPECTED_HASHES.json,
    // SOURCE_IDENTITIES.sha256, ENCODING.md, and penetration.tsv bytes.
    let manifest_bytes = std::fs::read(fixture_path("MANIFEST.sha256"))
        .expect("failed to read managed file MANIFEST.sha256");
    assert_eq!(
        sha256_hex(&manifest_bytes),
        MANIFEST_RAW_SHA256,
        "MANIFEST.sha256 raw bytes no longer match the independent pin"
    );
    let (managed, canonical) = parse_manifest();
    assert_eq!(canonical, PENETRATION_TABLE_CANONICAL_SHA256);
    for (name, pinned) in &managed {
        let bytes = std::fs::read(fixture_path(name))
            .unwrap_or_else(|error| panic!("failed to read managed file {name}: {error}"));
        let digest = Sha256::digest(&bytes);
        let hex: String = digest.iter().map(|byte| format!("{byte:02x}")).collect();
        assert_eq!(
            &hex, pinned,
            "{name}: raw bytes no longer match the manifest"
        );
    }
    let rows = penetration_rows();
    assert_eq!(
        canonical_table_hash(&rows),
        PENETRATION_TABLE_CANONICAL_SHA256,
        "the penetration rows no longer reproduce the pinned canonical fingerprint"
    );
    let mut on_disk: BTreeSet<String> = BTreeSet::new();
    let dir = std::fs::read_dir(fixture_path("")).expect("fixture dir readable");
    for entry in dir {
        let entry = entry.expect("fixture dir entry");
        // DirEntry::file_type does not follow symlinks (lstat semantics).
        assert!(
            entry.file_type().expect("file type").is_file(),
            "non-regular entry in the fixture directory"
        );
        on_disk.insert(entry.file_name().to_string_lossy().into_owned());
    }
    let mut expected: BTreeSet<String> = managed.keys().cloned().collect();
    expected.insert("MANIFEST.sha256".to_string());
    assert_eq!(on_disk, expected, "fixture directory must be managed");
}

#[test]
fn activity_formula_follows_official_operation_order() {
    let store = parameter_store();
    let program = V3ScientificProgram::from_default_store();
    // The official source clamps and normalizes against the compiled default
    // max_resistance_level. Bind that default explicitly: this guard proves
    // the formula at the default value only and does not generalize to
    // counterfactual values.
    assert_eq!(
        store.globals.max_resistance_level.to_bits(),
        1.0f64.to_bits(),
        "the default max_resistance_level must be exactly 1.0 for this guard"
    );
    assert_eq!(
        program.max_resistance_level().to_bits(),
        store.globals.max_resistance_level.to_bits(),
        "the science program must carry the store's default max_resistance_level"
    );
    let max_resistance_level = store.globals.max_resistance_level;
    // Two declared boundary levels, because half 2.7.1 selects its scalar
    // f64 -> f16 implementation at runtime: the first binds the
    // direct/fallback/aarch64 f64-to-f16 rounding route and the second binds
    // the x86 F16C f64-to-f32-to-f16 route, both at the already source-bound
    // bacteria 0 / drug 0 / syndrome 0 cell (potency 0.1, penetration 1.0).
    // Neither level is a portable post-half regrouping witness alone (each
    // route erases the other level's boundary), so the aggregate existential
    // guard below proves a non-vacuous stored-projection regrouping
    // distinction under the actual runtime backend; the pair also supplies
    // full-f64 grouping witnesses.
    let drug_levels: [f64; 2] = [0.010_075_722_898_508_365, 0.010_075_723_480_593_856];
    let any_r: f64 = 1.0 / u16::MAX as f64;
    let mut covered = 0usize;
    let mut precision_witnesses = 0usize;
    let mut full_grouping_witnesses = 0usize;
    let mut stored_grouping_witnesses = 0usize;
    for drug_level in drug_levels {
        for bacteria_idx in [0usize, 5, 18] {
            for syndrome_idx in [0usize, 3, 6, 10] {
                for drug_idx in 0..DRUG_COUNT {
                    let potency =
                        program.pair_potency()[program.pair_index(bacteria_idx, drug_idx)];
                    if potency <= 0.0 {
                        continue;
                    }
                    covered += 1;
                    let penetration =
                        program.syndrome_drug_penetration()[syndrome_idx * DRUG_COUNT + drug_idx];
                    // Official operation order (fixture formula_slices.md):
                    // clamp/quantize any_r, guarded normalization,
                    // level*penetration, then left-to-right products. Compute
                    // expectations in exactly that order.
                    let stored_any_r = ((any_r.clamp(0.0, 1.0) * u16::MAX as f64).round() as u16)
                        as f64
                        / u16::MAX as f64;
                    let normalized_any_r = if max_resistance_level > 0.0 {
                        stored_any_r / max_resistance_level
                    } else {
                        0.0
                    };
                    let susceptible_fraction = (1.0 - normalized_any_r).clamp(0.0, 1.0);
                    let effective_drug_level = drug_level * penetration;
                    let expected_output = [
                        half::f16::from_f64(potency * effective_drug_level * susceptible_fraction)
                            .to_f64(),
                        potency * drug_level * penetration,
                        potency * susceptible_fraction,
                        potency,
                    ];
                    let actual_output = current_v1_output_activity_terms_for_integration_test(
                        &program,
                        bacteria_idx,
                        drug_idx,
                        syndrome_idx,
                        drug_level,
                        any_r,
                    );
                    assert_eq!(
                        actual_output.map(f64::to_bits),
                        expected_output.map(f64::to_bits),
                        "output projection order drift at bacteria {bacteria_idx} syndrome {syndrome_idx} drug {drug_idx}"
                    );
                    // v3's separate full-precision scientific activity: no
                    // u16/f16 quantization and no susceptible clamp. Compare
                    // all four terms bit-for-bit in production order.
                    let full_susceptible = 1.0 - any_r / max_resistance_level;
                    let max_activity = potency * drug_level * penetration;
                    let expected_full = [
                        max_activity * full_susceptible,
                        max_activity,
                        potency * full_susceptible,
                        potency,
                    ];
                    let actual_full = activity_terms_for_integration_test(
                        &program,
                        bacteria_idx,
                        drug_idx,
                        syndrome_idx,
                        drug_level,
                        any_r,
                    );
                    assert_eq!(
                        actual_full.map(f64::to_bits),
                        expected_full.map(f64::to_bits),
                        "full-precision activity drift at bacteria {bacteria_idx} syndrome {syndrome_idx} drug {drug_idx}"
                    );
                    // The representations must stay distinct over the pinned
                    // surface: the stored/output projection quantizes (u16
                    // resistance, f16 activity) while v3 keeps f64. Zero
                    // penetration and exact rounding coincidences are
                    // legitimate, so the guard requires at least one proven
                    // distinction rather than a per-cell difference.
                    if actual_output[0].to_bits() != actual_full[0].to_bits() {
                        precision_witnesses += 1;
                    }
                    // Negative-control witnesses for operation grouping. The
                    // global bit-for-bit assertions above already prove
                    // production follows the official grouping on every cell;
                    // these counters prove the alternative regrouping
                    // genuinely produces different bits somewhere, so the
                    // control is not vacuous. The stored witness is searched
                    // post-quantization under the actual runtime half
                    // backend, aggregated existentially across both declared
                    // levels because each level targets a mutually exclusive
                    // conversion route.
                    let regrouped_full = potency * (drug_level * penetration * full_susceptible);
                    if expected_full[0].to_bits() != regrouped_full.to_bits() {
                        full_grouping_witnesses += 1;
                    }
                    let regrouped_stored = half::f16::from_f64(
                        potency * (effective_drug_level * susceptible_fraction),
                    )
                    .to_f64();
                    if expected_output[0].to_bits() != regrouped_stored.to_bits() {
                        stored_grouping_witnesses += 1;
                    }
                }
            }
        }
    }
    assert!(
        covered > 0,
        "the formula guard must cover at least one potent cell"
    );
    assert!(
        precision_witnesses > 0,
        "no precision distinction between the stored projection and full-precision activity"
    );
    assert!(
        full_grouping_witnesses > 0,
        "no full-precision grouping witness found: the negative control is vacuous"
    );
    assert!(
        stored_grouping_witnesses > 0,
        "no stored-projection grouping witness survived f16 quantization"
    );
}

#[test]
fn fixture_expected_hashes_pin_dimensions_and_provenance() {
    let expected = read_fixture("EXPECTED_HASHES.json");
    for fragment in [
        "\"syndromes\": 11",
        "\"drugs\": 62",
        "\"cells\": 682",
        "\"override_key_count\": 0",
        "\"override_template_count\": 1",
        "\"override_concrete_key_count\": 0",
        "\"override_consumer_count\": 1",
        "\"ed0243b479699a7dec29477997980653acd98de4\"",
        "\"5ea2967350b9c89c4bd2e705e7cae15c7b4ca7d6\"",
        "\"f1a49d303617372f3306869abbf1e93dbd7b4634\"",
        "\"0e65e7d7577125596a5f03405f2f94fa7b47706b\"",
        &format!(
            "\"penetration_table_canonical_sha256\": \"{PENETRATION_TABLE_CANONICAL_SHA256}\""
        ),
    ] {
        assert!(
            expected.contains(fragment),
            "EXPECTED_HASHES.json missing pinned fragment: {fragment}"
        );
    }
    let identities = read_fixture("SOURCE_IDENTITIES.sha256");
    for fragment in [
        "commit:official_head",
        "tree:official_head",
        "blob:ed0243b479699a7dec29477997980653acd98de4:src/config.rs",
        "blob:ed0243b479699a7dec29477997980653acd98de4:src/rules/mod.rs",
        "blob:ed0243b479699a7dec29477997980653acd98de4:src/simulation/population.rs",
        "blob:ed0243b479699a7dec29477997980653acd98de4:src/bin/dump_parameter_appendix.rs",
    ] {
        assert!(
            identities.contains(fragment),
            "SOURCE_IDENTITIES.sha256 missing pinned fragment: {fragment}"
        );
    }
}
