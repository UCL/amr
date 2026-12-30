//! The run controls and all three parameter tables come from the same Git blob.
//!
//! The offline native build accepts a deliberately small TOML subset shared
//! with the AMR adapter. Each table heading or scalar occupies its own line.
//! Numbers are decimal, with optional '_' separators between digits. Keys and
//! historical text need no escapes. A '#' always begins a comment.

use crate::config_validation::{validate_parameter_map, ConfigValidationMode};
use sha2::{Digest, Sha256};
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::num::NonZeroUsize;
use std::ops::Deref;
use std::str::FromStr;
use std::sync::LazyLock;

pub(crate) const SOURCE: &str = include_str!("../../inputs/amr-config.toml");
const MAX_BYTES: usize = 4 * 1024 * 1024;
// Section names recur in every schema row, so bound them before hashing.
const MAX_NAME_BYTES: usize = 256;

// Pin names and placement independently of editable values. This also catches
// a missing or renamed key when the file itself defines the parameter lists.
const SCHEMA_SHA256: &str = "5289c056e8c9413c43cefac5c65a988e0dbd28d2a5fbbb6d887b0801bdfc648c";
const INACTIVE_SHA256: &str = "7501a6345a25e58ff6642b957ed2feb2fae2fa27d8b90e1fd134769a430f86ff";

/// A standalone run discovers its process budget only when requested.
/// A numeric setting fixes the worker count for repeatable runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WorkerSetting {
    Auto,
    Fixed(NonZeroUsize),
}

impl WorkerSetting {
    fn parse(value: &str) -> Result<Self, String> {
        if quoted(value) == Some("auto") {
            return Ok(Self::Auto);
        }
        integer::<NonZeroUsize>(value)
            .map(Self::Fixed)
            .ok_or_else(|| r#"workers must be "auto" or a positive integer"#.to_owned())
    }
}

/// A random setting becomes one number when a standalone run is prepared.
/// A numeric setting fixes the seed for repeatable runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeedSetting {
    Random,
    Fixed(u64),
}

impl SeedSetting {
    fn parse(value: &str) -> Result<Self, String> {
        if quoted(value) == Some("random") {
            return Ok(Self::Random);
        }
        run_number("base_seed", value).map(Self::Fixed)
    }
}

/// The versioned run controls. The actual seed and worker count are recorded separately.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CommittedRunSettings {
    pub population_size: usize,
    pub time_steps: usize,
    pub base_seed: SeedSetting,
    pub workers: WorkerSetting,
}

struct Inputs<'a> {
    run: CommittedRunSettings,
    numeric: HashMap<String, f64>,
    text: HashMap<String, String>,
    days: HashMap<&'a str, usize>,
}

static INPUTS: LazyLock<Result<Inputs<'static>, String>> =
    LazyLock::new(|| parse(SOURCE).map_err(|error| format!("inputs/amr-config.toml: {error}")));

/// Allow the launcher to report invalid committed inputs before building a run.
pub fn validate_committed_settings() -> Result<(), &'static str> {
    INPUTS.as_ref().map(|_| ()).map_err(String::as_str)
}

fn inputs() -> &'static Inputs<'static> {
    INPUTS.as_ref().unwrap_or_else(|error| panic!("{error}"))
}

pub fn committed_run_settings() -> &'static CommittedRunSettings {
    &inputs().run
}

/// Keep the existing map accessors without parsing or copying the file per map.
pub struct InputTable<T>(for<'a> fn(&'a Inputs<'static>) -> &'a T);

impl<T> Deref for InputTable<T> {
    type Target = T;

    fn deref(&self) -> &T {
        (self.0)(inputs())
    }
}

pub static PARAMETERS: InputTable<HashMap<String, f64>> = InputTable(|data| &data.numeric);
pub static STRING_PARAMETERS: InputTable<HashMap<String, String>> = InputTable(|data| &data.text);
pub static DRUG_INTRODUCTION_DATES: InputTable<HashMap<&'static str, usize>> =
    InputTable(|data| &data.days);

fn quoted(value: &str) -> Option<&str> {
    value.strip_prefix('"')?.strip_suffix('"')
}

fn simple_name(value: &str, allowed: impl Fn(u8) -> bool) -> bool {
    !value.is_empty() && value.bytes().all(allowed)
}

fn valid_section(name: &str) -> bool {
    matches!(
        name,
        "run" | "introduction_days" | "inactive.numeric" | "inactive.conditional" | "inactive.text"
    ) || name.strip_prefix("parameters.").is_some_and(|slug| {
        simple_name(slug, |c| {
            c.is_ascii_lowercase() || c.is_ascii_digit() || c == b'_'
        })
    })
}

fn unsigned(value: &str) -> bool {
    simple_name(value, |c| c.is_ascii_digit()) && (value == "0" || !value.starts_with('0'))
}

// TOML allows '_' between two decimal digits and nowhere else. Removing it
// first lets every reader apply the same digit, sign and range checks.
fn without_separators(value: &str) -> Option<Cow<'_, str>> {
    if !value.contains('_') {
        return Some(Cow::Borrowed(value));
    }
    let bytes = value.as_bytes();
    for (index, _) in value.match_indices('_') {
        if index == 0
            || !bytes[index - 1].is_ascii_digit()
            || !bytes.get(index + 1)?.is_ascii_digit()
        {
            return None;
        }
    }
    Some(Cow::Owned(value.replace('_', "")))
}

// Rust's integer parsers also accept a plus sign and leading zeros.
fn integer<T: FromStr>(value: &str) -> Option<T> {
    let digits = without_separators(value).filter(|digits| unsigned(digits))?;
    digits.parse().ok()
}

// Rust's float parser also accepts NaN, infinity, leading zeros, and incomplete
// fractions. Require TOML decimals and reject silent overflow and underflow.
fn number(value: &str) -> Option<f64> {
    let value = without_separators(value)?;
    let bare = value.strip_prefix(['+', '-']).unwrap_or(&value);
    let significand = bare.split(['e', 'E']).next()?;
    let whole = if let Some((whole, fraction)) = significand.split_once('.') {
        if !simple_name(fraction, |c| c.is_ascii_digit()) {
            return None;
        }
        whole
    } else {
        significand
    };
    if !unsigned(whole) {
        return None;
    }
    // TOML integers have no signed zero. Preserve the sign for -0.0 and -0e0.
    if value == "-0" {
        return Some(0.0);
    }
    let parsed: f64 = value.parse().ok()?;
    let underflow = parsed == 0.0 && significand.bytes().any(|c| matches!(c, b'1'..=b'9'));
    (parsed.is_finite() && !underflow).then_some(parsed)
}

// A committed edit must not silently change meaning when a typed reader
// thresholds a flag or casts a duration. Leave continuous half-lives and
// fractional time scales alone.
fn validate_scientific_scalar(key: &str, value: f64) -> Result<(), String> {
    let max_days = match key {
        "antibiotic_initiation_multiplier_nonsevere_community"
        | "drug_selection_multiplier_parenteral_nonsevere_community"
        | "drug_selection_multiplier_local_uti_severe_community"
        | "drug_selection_multiplier_local_uti_severe_inpatient" => {
            return if (0.0..=1.0).contains(&value) {
                Ok(())
            } else {
                Err("must be a multiplier between 0 and 1".into())
            };
        }
        "recovered_ast_stop_probability" => {
            return (0.0..=1.0)
                .contains(&value)
                .then_some(())
                .ok_or_else(|| "must be a probability between 0 and 1".to_owned());
        }
        "external_treatment_enabled"
        | "enable_restart_window"
        | "enable_treatment_failure_assessment"
        | "hospitalization_prevent_discharge_with_sepsis"
        | "run_pathway_ratchet_enabled"
        | "local_mechanism_persistence_enabled" => {
            return if value == 0.0 || value == 1.0 {
                Ok(())
            } else {
                Err("must be 0 or 1".into())
            };
        }
        // These probabilities have a qualifier after the word probability,
        // so the shared suffix checks in validate_parameter_map miss them.
        "chronic_immunodeficiency_probability_age_0_1"
        | "chronic_immunodeficiency_probability_age_1_18"
        | "chronic_immunodeficiency_probability_age_18_65"
        | "chronic_immunodeficiency_probability_age_65_plus"
        | "double_dose_probability_if_identified_infection"
        | "random_drug_cessation_probability_if_no_active_infection"
        | "microbiome_clearance_probability_on_drug_treatment" => {
            return if (0.0..=1.0).contains(&value) {
                Ok(())
            } else {
                Err("must be a probability between 0 and 1".into())
            };
        }
        "external_h_pylori_days" | "external_ds_tb_days" | "external_rr_tb_injectable_days" => {
            if value.fract() != 0.0 || !(1.0..=3650.0).contains(&value) {
                return Err("must be a whole number of days in 1..=3650".into());
            }
            return Ok(());
        }
        _ if key.starts_with("external_") && key.contains("_rate_") => {
            if !(0.0..=100_000.0).contains(&value) {
                return Err("must be an annual rate per 100,000 in 0..=100000".into());
            }
            return Ok(());
        }
        "hospitalization_max_days" | "serious_illness_duration_days" => u32::MAX,
        "test_delay_days"
        | "resistance_test_result_delay_days"
        | "bacterial_testing_available_from_day"
        | "resistance_testing_available_from_day"
        | "treatment_failure_assessment_day"
        | "drug_failure_memory_days"
        | "restart_window_days"
        | "drug_evaluation_days_post_infection"
        | "toxicity_discontinuation_avoidance_days"
        | "sepsis_minimum_duration_days" => i32::MAX as u32,
        // Preserve the reviewed v1 input and its hash. The clinical program
        // has always cast this one 2.5-day input to a two-day delay.
        "stenotrophomonas_maltophilia_symptom_onset_delay_days" if value == 2.5 => return Ok(()),
        _ if key.ends_with("_symptom_onset_delay_days") => i32::MAX as u32,
        _ => return Ok(()),
    };
    if value.fract() != 0.0 || !(0.0..=f64::from(max_days)).contains(&value) {
        return Err(format!("must be a whole number of days in 0..={max_days}"));
    }
    Ok(())
}

fn run_number(key: &str, value: &str) -> Result<u64, String> {
    let (min, max) = match key {
        // The committed default is not a ceiling. Only the integer type bounds it here.
        "population_size" => (1, usize::MAX as u64),
        "time_steps" => (1, 35_040),
        "base_seed" => (0, u64::MAX),
        _ => return Err(format!("unknown run setting {key:?}")),
    };
    integer::<u64>(value)
        .filter(|n| (min..=max).contains(n))
        .ok_or_else(|| match key {
            // Quoting the type's largest value would read as a population limit.
            "population_size" => format!(
                "{key} must be a whole number of at least 1 that fits in {} bits",
                usize::BITS
            ),
            "base_seed" => {
                format!(r#"{key} must be "random" or an unsigned integer in {min}..={max}"#)
            }
            _ => format!("{key} must be an unsigned integer in {min}..={max}"),
        })
}

fn trim(text: &str) -> &str {
    text.trim_matches([' ', '\t'])
}

fn parse(text: &str) -> Result<Inputs<'_>, String> {
    if text.len() > MAX_BYTES {
        return Err("configuration exceeds 4 MiB".into());
    }

    let mut version_seen = false;
    let mut sections = HashSet::new();
    let mut section = "";
    let mut empty = false;
    let mut rows = BTreeMap::new();
    for (index, raw) in text.lines().enumerate() {
        let line = index + 1;
        if raw.bytes().any(|c| c.is_ascii_control() && c != b'\t') {
            return Err(format!("line {line}: unexpected control character"));
        }
        let entry = trim(raw.split_once('#').map_or(raw, |(prefix, _)| prefix));
        if entry.is_empty() {
            continue;
        }
        // The format identifies the run policy. It is not a scientific input
        // and must stay outside the table and value fingerprints.
        if !version_seen {
            match entry.split_once('=') {
                Some((key, value)) if trim(key) == "format_version" && trim(value) == "2" => {
                    version_seen = true;
                    continue;
                }
                _ => {
                    return Err(format!(
                        "line {line}: expected format_version = 2 before all tables"
                    ))
                }
            }
        }
        if entry.starts_with('[') {
            if empty {
                return Err(format!("empty table [{section}]"));
            }
            section = entry
                .strip_prefix('[')
                .and_then(|s| s.strip_suffix(']'))
                .filter(|s| s.len() <= MAX_NAME_BYTES && valid_section(s))
                .ok_or_else(|| format!("line {line}: unknown or malformed table heading"))?;
            if !sections.insert(section) {
                return Err(format!("line {line}: duplicate table [{section}]"));
            }
            empty = true;
            continue;
        }
        if section.is_empty() {
            return Err(format!(
                "line {line}: expected a table heading after format_version"
            ));
        }
        let (key, value) = entry
            .split_once('=')
            .ok_or_else(|| format!("line {line}: expected key = value"))?;
        let key = trim(key);
        let key = if section == "run" {
            key
        } else {
            quoted(key)
                .filter(|name| {
                    simple_name(name, |c| {
                        c.is_ascii_alphanumeric() || matches!(c, b'_' | b'.' | b'-')
                    })
                })
                .ok_or_else(|| format!("line {line}: expected a quoted parameter name"))?
        };
        if key.len() > MAX_NAME_BYTES {
            return Err(format!(
                "line {line}: setting name exceeds {MAX_NAME_BYTES} bytes"
            ));
        }
        if rows.insert((section, key), (line, trim(value))).is_some() {
            return Err(format!("line {line}: duplicate key {key:?} in [{section}]"));
        }
        empty = false;
    }
    if !version_seen {
        return Err("missing format_version = 2".into());
    }
    if empty {
        return Err(format!("empty table [{section}]"));
    }

    let mut run = HashMap::new();
    let mut base_seed = None;
    let mut workers = None;
    let mut numeric = HashMap::new();
    let mut strings = HashMap::new();
    let mut days = HashMap::new();
    let mut schema = Sha256::new();
    let mut inactive = Sha256::new();
    // Rows are sorted by (table, key). Whitespace, order and comments have
    // no effect on either check. Encode inactive numbers as exact f64 bits.
    for ((section, key), (line, value)) in rows {
        schema.update(format!("{section}\t{key}\n"));
        match section {
            "run" if key == "workers" => {
                workers =
                    Some(WorkerSetting::parse(value).map_err(|err| format!("line {line}: {err}"))?);
            }
            "run" if key == "base_seed" => {
                base_seed =
                    Some(SeedSetting::parse(value).map_err(|err| format!("line {line}: {err}"))?);
            }
            "run" => {
                let n = run_number(key, value).map_err(|err| format!("line {line}: {err}"))?;
                run.insert(key, n);
            }
            "introduction_days" => {
                let day = integer::<u32>(value).ok_or_else(|| {
                    format!("line {line}: {key} must be a whole day in 0..=4294967295")
                })?;
                days.insert(key, day as usize);
            }
            "inactive.text" => {
                let label = quoted(value)
                    .filter(|s| {
                        s.len() <= MAX_NAME_BYTES
                            && simple_name(s, |c| c.is_ascii_lowercase() || c == b'_')
                    })
                    .ok_or_else(|| format!("line {line}: {key} must be a quoted template name"))?;
                inactive.update(format!("{section}\t{key}\t{label}\n"));
                strings.insert(key.to_owned(), label.to_owned());
            }
            _ => {
                let n = number(value).ok_or_else(|| {
                    format!("line {line}: {key} requires a finite decimal number")
                })?;
                validate_scientific_scalar(key, n)
                    .map_err(|reason| format!("line {line}: {key} {reason}"))?;
                if numeric.insert(key.to_owned(), n).is_some() {
                    return Err(format!("line {line}: {key} occurs in more than one table"));
                }
                if section.starts_with("inactive.") {
                    inactive.update(format!("{section}\t{key}\t{:016x}\n", n.to_bits()));
                }
            }
        }
    }

    for key in ["population_size", "time_steps"] {
        if !run.contains_key(key) {
            return Err(format!("missing [run] setting {key}"));
        }
    }
    let base_seed = base_seed.ok_or("missing [run] setting base_seed")?;
    let workers = workers.ok_or("missing [run] setting workers")?;
    let population_size = run["population_size"] as usize;
    if let WorkerSetting::Fixed(count) = workers {
        if count.get() > population_size {
            return Err("workers exceeds population_size".into());
        }
    }
    if format!("{:x}", schema.finalize()) != SCHEMA_SHA256 {
        return Err("the parameter list differs from the model schema. Check for missing, added, renamed or misplaced keys.".into());
    }
    if format!("{:x}", inactive.finalize()) != INACTIVE_SHA256 {
        return Err("the [inactive.*] entries are retained for historical comparisons and must keep their original values".into());
    }
    let report = validate_parameter_map(&numeric);
    if report.has_errors() {
        return Err(report.render(ConfigValidationMode::Strict));
    }

    Ok(Inputs {
        run: CommittedRunSettings {
            population_size,
            time_steps: run["time_steps"] as usize,
            base_seed,
            workers,
        },
        numeric,
        text: strings,
        days,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rejected(source: &str, expected: &str) {
        let error = parse(source).err().expect("malformed inputs were accepted");
        assert!(
            error.contains(expected),
            "{expected:?} absent from {error:?}"
        );
    }

    fn rejected_tables(tables: &str, expected: &str) {
        rejected(&format!("format_version = 2\n{tables}"), expected);
    }

    #[test]
    fn version_is_required_once_at_the_root_and_is_not_a_run_control() {
        for invalid in [
            "",
            "[run]",
            "format_version = 1",
            "format_version = \"2\"",
            "format_version = 2.0",
            "format_version = 02",
            "format_version = +2",
            "format_version = 2\nformat_version = 2",
            "format_version = 2\n[run]\nformat_version = 2",
        ] {
            rejected(invalid, "format_version");
        }
        let edited = SOURCE.replacen("format_version = 2", "\tformat_version\t=\t2  # format", 1);
        assert_ne!(edited, SOURCE);
        assert_eq!(parse(&edited).unwrap().run, *committed_run_settings());
    }

    #[test]
    fn duplicate_names_never_override_an_earlier_value() {
        rejected_tables("[run]\nworkers = 4\nworkers = 8", "duplicate key");
        rejected_tables(
            "[run]\nworkers = 4\n[run]\nbase_seed = 1",
            "duplicate table",
        );
        rejected_tables(
            "[parameters.a]\n\"same\" = 1\n[parameters.b]\n\"same\" = 2",
            "more than one table",
        );
    }

    #[test]
    fn syntax_and_ranges_are_checked_before_the_model_uses_a_value() {
        assert_eq!(
            run_number("base_seed", "18446744073709551615"),
            Ok(u64::MAX)
        );
        assert_eq!(number("-1.5e-4"), Some(-0.00015));
        assert!(number("-0").unwrap().is_sign_positive());
        assert!(number("-0.0").unwrap().is_sign_negative());
        for invalid in [
            "inf", "nan", "1e309", "1e-400", ".5", "01", "1.", "true", "\"0\"",
        ] {
            assert_eq!(number(invalid), None, "{invalid}");
        }
        for (line, reason) in [
            ("[run]\nworkers = 0", "workers"),
            ("[run]\ntime_steps = 35041", "time_steps"),
            ("[run]\npopulation_size = 1.0", "population_size"),
            ("[run]\npopulation_size = 0", "population_size"),
            ("[run]\npopulation_size = -1", "population_size"),
            (
                "[run]\npopulation_size = 18446744073709551616",
                "population_size",
            ),
            ("[run]\nbase_seed = 18446744073709551616", "base_seed"),
            ("[introduction_days]\n\"drug\" = 4294967296", "whole day"),
            ("[parameters.a]\nbare = 1", "quoted parameter"),
            ("[parameters.a]\n\"dotted.name\" = -inf", "dotted.name"),
            ("[parameters.a]\n# no entries", "empty table"),
            ("[other]", "unknown or malformed"),
        ] {
            rejected_tables(line, reason);
        }
    }

    #[test]
    fn digit_separators_follow_toml_and_never_change_a_value() {
        for (separated, plain) in [
            ("0.123_456_78", 0.12345678_f64),
            ("0.000_000_01", 1e-8),
            ("-1_234.5_6", -1234.56),
            ("+1_0e+0_2", 1e3),
            ("2.5E-1_0", 2.5e-10),
            ("-0.0_0", -0.0),
        ] {
            assert_eq!(
                number(separated).map(f64::to_bits),
                Some(plain.to_bits()),
                "{separated}"
            );
        }
        // The last two are well formed, but overflow and underflow.
        for invalid in [
            "_1", "1_", "1__0", "0_1", "-_1", "1_.5", "1._5", "1.5_", "1_e5", "1e_5", "1e5_",
            "1e-_5", "0x1_0", "1e3_09", "1e-4_00",
        ] {
            assert_eq!(number(invalid), None, "{invalid}");
        }

        assert_eq!(integer::<u32>("4_294_967_295"), Some(u32::MAX));
        for invalid in ["_1", "1_", "1__0", "0_1", "+1_0", "1_0.0", "4_294_967_296"] {
            assert_eq!(integer::<u32>(invalid), None, "{invalid}");
        }
        rejected_tables("[run]\ntime_steps = 35_041", "time_steps");
    }

    #[test]
    fn every_kind_of_setting_loads_with_digit_separators() {
        let mut edited = SOURCE.to_owned();
        for (key, value) in [
            ("population_size", "10_000_001"),
            ("time_steps", "35_040"),
            ("base_seed", "18_446_744_073_709_551_615"),
            ("workers", "1_28"),
            ("\"amikacin\"", "16_690"),
            ("\"opat_admission_probability\"", "0.123_456_78"),
        ] {
            let line = SOURCE
                .lines()
                .find(|line| trim(line).starts_with(key))
                .unwrap();
            // The guide above [run] repeats some of these assignments.
            let replacement = format!("{key} = {value}");
            edited = edited.replacen(&format!("\n{line}"), &format!("\n{replacement}"), 1);
            assert!(edited.lines().any(|entry| entry == replacement), "{key}");
        }
        let parsed = parse(&edited).unwrap();
        assert_eq!(
            parsed.run,
            CommittedRunSettings {
                population_size: 10_000_001,
                time_steps: 35_040,
                base_seed: SeedSetting::Fixed(u64::MAX),
                workers: WorkerSetting::Fixed(NonZeroUsize::new(128).unwrap()),
            }
        );
        assert_eq!(parsed.days["amikacin"], 16_690);
        assert_eq!(parsed.numeric["opat_admission_probability"], 0.12345678);
    }

    #[test]
    fn population_above_the_committed_default_loads_exactly() {
        for people in [1, 10_000_001, 102_261_127, usize::MAX as u64] {
            assert_eq!(
                run_number("population_size", &people.to_string()),
                Ok(people)
            );
        }
        for invalid in ["0", "18446744073709551616"] {
            let error = run_number("population_size", invalid).unwrap_err();
            assert!(error.contains("whole number of at least 1"), "{error}");
            assert!(!error.contains(&usize::MAX.to_string()), "{error}");
        }

        let line = SOURCE
            .lines()
            .find(|line| trim(line).starts_with("population_size"))
            .unwrap();
        let edited = SOURCE.replacen(line, "population_size = 10000001", 1);
        assert_eq!(parse(&edited).unwrap().run.population_size, 10_000_001);
    }

    #[test]
    fn worker_setting_accepts_only_auto_or_a_positive_integer() {
        assert_eq!(WorkerSetting::parse(r#""auto""#), Ok(WorkerSetting::Auto));
        for value in [
            "auto",
            r#""AUTO""#,
            r#""72""#,
            "0",
            "-1",
            "+1",
            "1.5",
            "00",
            "18446744073709551616",
        ] {
            assert!(WorkerSetting::parse(value).is_err(), "{value}");
        }
        for n in [1, 48, 64, 65, 72, 128] {
            let fixed = WorkerSetting::Fixed(NonZeroUsize::new(n).unwrap());
            assert_eq!(WorkerSetting::parse(&n.to_string()), Ok(fixed));
        }
        for workers in [2, 48, 64, 65, 72, 128] {
            let run = format!(
                "[run]\nworkers = {workers}\npopulation_size = {}\ntime_steps = 1\nbase_seed = 1",
                workers - 1
            );
            rejected_tables(&run, "workers exceeds population_size");
        }
    }

    #[test]
    fn base_seed_accepts_only_random_or_an_unsigned_integer() {
        let line = SOURCE
            .lines()
            .find(|line| trim(line).starts_with("base_seed"))
            .unwrap();
        let load = |value: &str| {
            // The guide above [run] also includes a base_seed example.
            let assignment = format!("\n{line}");
            let edited = SOURCE.replacen(&assignment, &format!("\nbase_seed = {value}"), 1);
            parse(&edited).map(|inputs| inputs.run.base_seed)
        };
        assert_eq!(load(r#""random""#), Ok(SeedSetting::Random));
        for seed in [0, 17, 20_261_023_001, u64::MAX] {
            assert_eq!(load(&seed.to_string()), Ok(SeedSetting::Fixed(seed)));
        }

        for value in [
            "random",
            "'random'",
            r#""Random""#,
            r#""random ""#,
            r#""""#,
            r#""17""#,
            "true",
            "1.5",
            "1e3",
            "-1",
            "+1",
            "01",
            "18446744073709551616",
        ] {
            rejected_tables(
                &format!("[run]\nbase_seed = {value}"),
                r#"base_seed must be "random" or an unsigned integer"#,
            );
        }
        // A missing seed is an error. It never becomes zero or a random choice.
        rejected_tables(
            "[run]\npopulation_size = 8\ntime_steps = 2\nworkers = 1",
            "missing [run] setting base_seed",
        );
    }

    #[test]
    fn committed_values_are_checked_before_thresholding_or_casting() {
        for (key, value, reason) in [
            ("enable_restart_window", "0.5", "0 or 1"),
            ("external_treatment_enabled", "0.5", "0 or 1"),
            ("external_ds_tb_days", "0", "a whole number"),
            ("external_h_pylori_days", "1.5", "a whole number"),
            ("external_rr_tb_rate_africa", "-1", "an annual rate"),
            (
                "hospitalization_prevent_discharge_with_sepsis",
                "2",
                "0 or 1",
            ),
            (
                "chronic_immunodeficiency_probability_age_65_plus",
                "-0.1",
                "a probability",
            ),
            (
                "double_dose_probability_if_identified_infection",
                "1.01",
                "a probability",
            ),
            (
                "microbiome_clearance_probability_on_drug_treatment",
                "2",
                "a probability",
            ),
            ("test_delay_days", "3.5", "a whole number"),
            ("resistance_test_result_delay_days", "-1", "a whole number"),
            (
                "bacterial_testing_available_from_day",
                "2147483648",
                "a whole number",
            ),
            ("hospitalization_max_days", "4294967296", "a whole number"),
            ("serious_illness_duration_days", "0.5", "a whole number"),
            (
                "acinetobacter_baumannii_symptom_onset_delay_days",
                "2.5",
                "a whole number",
            ),
        ] {
            rejected_tables(
                &format!("[parameters.example]\n\"{key}\" = {value}"),
                &format!("line 3: {key} must be {reason}"),
            );
        }

        for (key, value) in [
            ("enable_restart_window", 0.0),
            ("local_mechanism_persistence_enabled", 1.0),
            (
                "random_drug_cessation_probability_if_no_active_infection",
                1.0,
            ),
            ("test_delay_days", f64::from(i32::MAX)),
            ("hospitalization_max_days", f64::from(u32::MAX)),
            ("stenotrophomonas_maltophilia_symptom_onset_delay_days", 2.5),
            ("default_toxicity_reservoir_half_life_days", 1.5),
        ] {
            validate_scientific_scalar(key, value).unwrap();
        }
    }

    #[test]
    fn full_file_accepts_edits_but_preserves_key_placement_and_historical_values() {
        // Exercise the committed reader, including its schema and domain checks,
        // before typed model construction can mask an omission with a fallback.
        let change = |key: &str, replacement: &str| {
            let prefix = format!("\"{key}\"");
            let line = SOURCE
                .lines()
                .find(|line| trim(line).starts_with(&prefix))
                .unwrap();
            SOURCE.replacen(line, replacement, 1)
        };
        let key = "background_mortality_baseline_log_odds";
        let edited = change(key, &format!("\"{key}\"\t= -14.31 # one change"));
        let windows = edited.replace("\r\n", "\n").replace('\n', "\r\n");
        let parsed = parse(&windows).expect("an edited scientific value must load");
        assert_eq!(parsed.numeric[key], -14.31);
        assert_eq!(parsed.run, *committed_run_settings());
        assert_eq!(parsed.numeric.len(), 12_135);
        for name in [
            "antibiotic_initiation_multiplier_nonsevere_community",
            "drug_selection_multiplier_parenteral_nonsevere_community",
            "drug_selection_multiplier_local_uti_severe_community",
            "drug_selection_multiplier_local_uti_severe_inpatient",
        ] {
            rejected(&change(name, &format!("\"{name}\" = -0.1")), "multiplier");
            rejected(&change(name, &format!("\"{name}\" = 1.1")), "multiplier");
        }
        rejected(
            &change(
                "recovered_ast_stop_probability",
                "\"recovered_ast_stop_probability\" = 1.2",
            ),
            "probability",
        );
        assert_eq!(parsed.text.len(), 51);
        assert_eq!(parsed.days.len(), 62);

        rejected(&change(key, ""), "schema");
        rejected(&change(key, "\"unknown_name\" = -14.3"), "schema");
        let historical = "bacterial_testing_adoption_rate_per_year";
        rejected(
            &change(historical, &format!("\"{historical}\" = 0.75")),
            "inactive",
        );
        let probability = "random_drug_cessation_probability";
        rejected(
            &change(probability, &format!("\"{probability}\" = 1.25")),
            probability,
        );
    }
}
