// The tests originated in 54513895 tests/potency_matrix_invariants.rs.
// The first fixture update used c2e312. That fixture remains the
// historical basis for tests/v3_resistance_substrate.rs.
//
// EQ-01 P2 adopted the original team's 775ab76 settings as a whole.
// The current comparison uses `tests/fixtures/v1_775ab76/potency.tsv`.
// Its ENCODING.md records the byte-identity check against upstream.
//
// The original `exported_model_potencies_match_the_typed_rust_matrix`
// compared against the projection CSV `data/model_potency_matrix.csv`.
// Here `typed_potencies_match_the_extracted_tip_fixture` compares all 2,604
// bacteria-drug pairs in `PARAMETER_STORE.drug_bacteria.potency()` with
// the extracted fixture's IEEE-754 `potency_bits_hex` column, bit for bit.
// The two reviewed-spectrum tests below are the 775ab76 versions.
use amr_project::config::{PARAMETERS, PARAMETER_STORE};
use amr_project::simulation::population::{BACTERIA_LIST, DRUG_SHORT_NAMES};
use csv::ReaderBuilder;
use std::collections::BTreeSet;
use std::path::PathBuf;

fn potency(bacterium: &str, drug: &str) -> f64 {
    let bacteria_idx = BACTERIA_LIST
        .iter()
        .position(|name| *name == bacterium)
        .unwrap_or_else(|| panic!("unknown bacterium {bacterium}"));
    let drug_idx = DRUG_SHORT_NAMES
        .iter()
        .position(|name| *name == drug)
        .unwrap_or_else(|| panic!("unknown drug {drug}"));
    PARAMETER_STORE
        .drug_bacteria
        .potency(bacteria_idx, drug_idx)
}

#[test]
fn typed_potencies_match_the_extracted_tip_fixture() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join("v1_775ab76")
        .join("potency.tsv");
    let mut reader = ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(&path)
        .unwrap_or_else(|error| panic!("failed to open {}: {error}", path.display()));
    let fixture_headers: Vec<&str> = reader
        .headers()
        .expect("potency fixture header")
        .iter()
        .collect();
    assert_eq!(
        fixture_headers,
        [
            "bacteria_index",
            "bacteria",
            "drug_index",
            "drug",
            "potency_decimal",
            "potency_bits_hex"
        ]
    );

    let mut seen = BTreeSet::new();
    for record in reader.records() {
        let record = record.expect("valid potency fixture row");
        let bacteria_idx: usize = record[0]
            .parse()
            .unwrap_or_else(|_| panic!("invalid fixture bacteria_index {}", &record[0]));
        assert_eq!(
            &record[1], BACTERIA_LIST[bacteria_idx],
            "fixture bacteria order drift at index {bacteria_idx}"
        );
        let drug_idx: usize = record[2]
            .parse()
            .unwrap_or_else(|_| panic!("invalid fixture drug_index {}", &record[2]));
        assert_eq!(
            &record[3], DRUG_SHORT_NAMES[drug_idx],
            "fixture drug order drift at index {drug_idx}"
        );
        assert!(
            seen.insert((bacteria_idx, drug_idx)),
            "duplicate fixture potency for {}/{}",
            &record[1],
            &record[3]
        );

        let expected_bits = u64::from_str_radix(&record[5], 16)
            .unwrap_or_else(|_| panic!("invalid fixture bits hex {}", &record[5]));
        let typed = PARAMETER_STORE
            .drug_bacteria
            .potency(bacteria_idx, drug_idx);
        assert_eq!(
            typed.to_bits(),
            expected_bits,
            "potency drift for {}/{}",
            &record[1],
            &record[3]
        );
    }

    assert_eq!(
        seen.len(),
        BACTERIA_LIST.len() * DRUG_SHORT_NAMES.len(),
        "potency fixture must contain every typed bacterium-drug pair"
    );
}

#[test]
fn ceftolozane_tazobactam_potencies_match_reviewed_spectrum() {
    let reviewed = [
        ("staphylococcus_aureus", 0.10),
        ("staphylococcus_epidermidis", 0.10),
        ("campylobacter_jejuni", 0.10),
        ("legionella_pneumophila", 0.05),
        ("streptococcus_pneumoniae", 0.75),
        ("streptococcus_pyogenes", 0.75),
        ("streptococcus_agalactiae", 0.75),
        ("bacteroides_fragilis", 0.45),
        ("pseudomonas_aeruginosa", 0.95),
    ];

    for (bacterium, expected) in reviewed {
        assert_eq!(
            potency(bacterium, "ceftolozane_tazobactam"),
            expected,
            "reviewed ceftolozane/tazobactam potency drift for {bacterium}"
        );
    }
}

#[test]
fn cefiderocol_potencies_match_reviewed_aerobic_gram_negative_spectrum() {
    let reviewed = [
        ("staphylococcus_aureus", 0.00),
        ("staphylococcus_epidermidis", 0.00),
        ("streptococcus_pneumoniae", 0.00),
        ("streptococcus_pyogenes", 0.00),
        ("streptococcus_agalactiae", 0.00),
        ("bacteroides_fragilis", 0.00),
        ("campylobacter_jejuni", 0.10),
        ("legionella_pneumophila", 0.05),
        ("stenotrophomonas_maltophilia", 0.95),
        ("burkholderia_cepacia_complex", 0.95),
        ("acinetobacter_baumannii", 0.90),
        ("pseudomonas_aeruginosa", 0.90),
    ];

    for (bacterium, expected) in reviewed {
        assert_eq!(
            potency(bacterium, "cefiderocol"),
            expected,
            "reviewed cefiderocol potency drift for {bacterium}"
        );
    }
}

// The loader rejects duplicate keys before constructing the table. Verify that
// these two rows reach the clinical matrix without any subsequent substitutions.
#[test]
fn staphylococcus_potencies_preserve_the_authoritative_matrix_entries() {
    for bacterium in ["staphylococcus_aureus", "staphylococcus_epidermidis"] {
        for drug in DRUG_SHORT_NAMES {
            let key = format!("drug_{drug}_for_bacteria_{bacterium}_potency_when_no_r");
            let configured = PARAMETERS[&key];
            assert_eq!(
                potency(bacterium, drug),
                configured.clamp(0.0, 1.0),
                "the configured value for {key} must reach the typed matrix"
            );
        }
    }
}
