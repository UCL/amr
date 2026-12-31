//! Exercise the executable from an empty run directory, including process exit codes.
#![cfg(all(feature = "engine-v3", not(feature = "v3-b17-mode-observer")))]

use amr_project::config::{committed_run_settings, SeedSetting};
use amr_project::engine_v3::CURRENT_V1_FULL_SCHEMA_VERSION;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::time::{SystemTime, UNIX_EPOCH};

struct RunDirectory(PathBuf);

impl RunDirectory {
    fn new(label: &str) -> Self {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!("amr-{label}-{}-{nonce}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path.canonicalize().unwrap())
    }

    fn command(&self) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_v3_full_horizon"));
        command.current_dir(&self.0);
        command
    }

    fn files(&self) -> BTreeMap<String, [u8; 32]> {
        fs::read_dir(&self.0)
            .unwrap()
            .map(|entry| {
                let entry = entry.unwrap();
                let name = entry.file_name().into_string().unwrap();
                (name, Sha256::digest(fs::read(entry.path()).unwrap()).into())
            })
            .collect()
    }
}

impl Drop for RunDirectory {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn terminal(output: &Output, code: i32, status: &str) {
    let log = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(code), "{log}");
    assert_eq!(log.matches("event=run_end,").count(), 1, "{log}");
    assert!(
        log.contains(&format!("event=run_end,status={status},")),
        "{log}"
    );
}

// Parse the digits as they were written. Reading them as a double could round them.
fn recorded_seed(record: &str) -> u64 {
    let (_, seed) = record.split_once("\"seed\": ").unwrap();
    let digits = seed.split(|c: char| !c.is_ascii_digit()).next().unwrap();
    digits.parse().unwrap()
}

#[test]
fn aliased_outputs_are_rejected_before_starting_the_model() {
    let dir = RunDirectory::new("aliases");
    let run = |regional: &Path| {
        dir.command()
            .args([
                "--population",
                "64",
                "--passes",
                "2",
                "--epoch-start",
                "0",
                "--workers",
                "1",
                "--seed",
                "17",
                "--output-mode",
                "full",
                "--run-id",
                "314159",
                "--output",
                "report.csv",
                "--regional-resistance-output",
            ])
            .arg(regional)
            .output()
            .unwrap()
    };

    let refused = run(&dir.0.join("report.csv"));
    terminal(&refused, 2, "error");
    let log = String::from_utf8_lossy(&refused.stderr);
    assert!(!log.contains("event=run_start,"), "{log}");
    assert!(dir.files().is_empty());

    // Two different directories may legitimately use the same filename.
    let other = RunDirectory::new("regional");
    terminal(&run(&other.0.join("report.csv")), 0, "complete");
    // Both files have two rows. Check the identifying columns at each destination.
    let check = |folder: &RunDirectory, expected: [[&str; 4]; 3]| {
        let mut csv = csv::ReaderBuilder::new()
            .has_headers(false)
            .from_path(folder.0.join("report.csv"))
            .unwrap();
        let mut records = csv.records();
        for fields in expected {
            let row = records.next().expect("missing CSV record").unwrap();
            assert_eq!(row.iter().take(4).collect::<Vec<_>>(), fields);
        }
        assert!(records.next().is_none(), "unexpected extra CSV record");
    };
    let full_schema = CURRENT_V1_FULL_SCHEMA_VERSION.to_string();
    check(
        &dir,
        [
            [
                "time_step",
                "simulation_summary_schema_version",
                "policy_option",
                "run_id",
            ],
            ["0", &full_schema, "0", "314159"],
            ["1", &full_schema, "0", "314159"],
        ],
    );
    check(
        &other,
        [
            [
                "schema_version",
                "time_step",
                "run_id",
                "regional_resistance_collected",
            ],
            ["amr.v3-regional-resistance.v1", "0", "314159", "1"],
            ["amr.v3-regional-resistance.v1", "1", "314159", "1"],
        ],
    );
}

#[test]
fn settings_preview_and_saved_config_replay_respect_build_identity() {
    let inputs = RunDirectory::new("settings");
    let settings = inputs.0.join("settings.json");
    let original = br#"{"population_size":64,"time_steps":2,"fixed_seed_value":17}"#;
    fs::write(&settings, original).unwrap();
    let run = RunDirectory::new("manual");
    let invoke = |mode: &str| {
        run.command()
            .arg(mode)
            .arg(&settings)
            .args(["--workers", "1"])
            .output()
            .unwrap()
    };

    let preview = invoke("--check-settings");
    assert!(run.files().is_empty());
    if env!("AMR_V3_COMPILED_SOURCE_COMMIT").is_empty() {
        // A local build without a Git identity must never create a replay receipt.
        terminal(&preview, 2, "error");
        terminal(&invoke("--settings"), 2, "error");
        assert!(run.files().is_empty());
        return;
    }
    assert!(preview.status.success(), "{preview:?}");
    // A supplied seed is final, so the preview has nothing to explain.
    assert!(preview.stderr.is_empty(), "{preview:?}");
    terminal(&invoke("--settings"), 0, "complete");
    let files = run.files();
    let envelope = files
        .keys()
        .find(|name| name.starts_with("amr-v3-run-config_"))
        .expect("the settings run must save a replayable configuration");
    let id = envelope
        .strip_prefix("amr-v3-run-config_")
        .unwrap()
        .strip_suffix(".json")
        .unwrap();
    let summary = format!("simulation_summary_{id}.csv");
    let manifest = format!("run_manifest_{id}.json");
    assert_eq!(
        files[&format!("amr-run-settings_{id}.json")],
        <[u8; 32]>::from(Sha256::digest(original))
    );
    assert!(files.contains_key(&manifest));
    let planned = String::from_utf8(preview.stdout).unwrap();
    assert!(planned.contains(&summary) && planned.contains(&manifest));

    terminal(&invoke("--settings"), 2, "error");
    assert_eq!(
        run.files(),
        files,
        "duplicate run changed the original files"
    );

    let replay = RunDirectory::new("replay");
    let result = replay
        .command()
        .arg("--config")
        .arg(run.0.join(envelope))
        .output()
        .unwrap();
    terminal(&result, 0, "complete");
    let repeated = replay.files();
    assert!(repeated.contains_key(&manifest));
    assert_eq!(files[&summary], repeated[&summary]);
}

#[test]
fn a_run_without_a_seed_records_the_one_it_used_for_replay() {
    if env!("AMR_V3_COMPILED_SOURCE_COMMIT").is_empty() {
        return; // No configured run is possible without the matching source identity.
    }
    let inputs = RunDirectory::new("unseeded");
    let settings = inputs.0.join("settings.json");
    fs::write(&settings, br#"{"population_size":64,"time_steps":2}"#).unwrap();
    let run = RunDirectory::new("recorded");
    let invoke = |mode: &str| {
        run.command()
            .arg(mode)
            .arg(&settings)
            .args(["--workers", "1"])
            .output()
            .unwrap()
    };
    // The committed file may hold either kind of seed. Only a random one needs a note.
    let check = |output: &Output, record: &str, note: &str| {
        let seed = recorded_seed(record);
        let log = String::from_utf8_lossy(&output.stderr);
        match committed_run_settings().base_seed {
            SeedSetting::Random => {
                assert!(seed < (1 << 53), "{seed}");
                let note = format!("amr: Seed {seed} {note}");
                assert!(log.contains(&note), "{log}");
            }
            SeedSetting::Fixed(committed) => {
                assert_eq!(seed, committed);
                assert!(!log.contains("amr: Seed"), "{log}");
            }
        }
        seed
    };

    let mut previews = vec![invoke("--check-settings")];
    // The committed defaults can need more workers than this machine has CPUs.
    let defaults = run.command().arg("--check-defaults").output().unwrap();
    if !String::from_utf8_lossy(&defaults.stderr).contains("workers") {
        previews.push(defaults);
    }
    for preview in &previews {
        assert!(preview.status.success(), "{preview:?}");
        let receipt = String::from_utf8_lossy(&preview.stdout);
        check(preview, &receipt, "is a sample for this preview.");
    }
    assert!(run.files().is_empty());

    let output = invoke("--settings");
    terminal(&output, 0, "complete");
    let files = run.files();
    let named = |start: &str| files.keys().find(|name| name.starts_with(start)).unwrap();
    let saved = |start: &str| fs::read_to_string(run.0.join(named(start))).unwrap();
    let seed = check(
        &output,
        &saved("amr-v3-run-config_"),
        "was chosen at random for this run.",
    );
    let manifest = saved("run_manifest_");
    assert_eq!(recorded_seed(&manifest), seed);
    assert!(!manifest.contains("fixed_seed_value"), "{manifest}");
    assert_eq!(recorded_seed(&saved("amr-v3-effective-config_")), seed);

    let replay = RunDirectory::new("replayed");
    let repeated = replay
        .command()
        .arg("--config")
        .arg(run.0.join(named("amr-v3-effective-config_")))
        .output()
        .unwrap();
    terminal(&repeated, 0, "complete");
    assert!(!String::from_utf8_lossy(&repeated.stderr).contains("amr: Seed"));
    for stderr in [&output.stderr, &repeated.stderr] {
        let log = String::from_utf8_lossy(stderr);
        assert!(log.contains(&format!(",seed={seed},")), "{log}");
    }
    let summary = named("simulation_summary_");
    assert_eq!(files[summary], replay.files()[summary]);
}

#[test]
fn the_config_template_leaves_the_seed_unset() {
    let dir = RunDirectory::new("template");
    for name in ["first.json", "second.json"] {
        let output = dir
            .command()
            .args(["--write-default-config", name])
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
    }
    let files = dir.files();
    assert_eq!(files["first.json"], files["second.json"]);
    let template = fs::read_to_string(dir.0.join("first.json")).unwrap();
    assert!(template.contains("\"seed\": null,"), "{template}");
}

#[test]
fn settings_preview_bounds_population_by_workers_not_by_the_default() {
    if env!("AMR_V3_COMPILED_SOURCE_COMMIT").is_empty() {
        return; // No configured run is possible without the matching source identity.
    }
    let dir = RunDirectory::new("population");
    let settings = dir.0.join("settings.json");
    // A preview checks the settings without allocating the model.
    let preview = |people: usize| {
        let request =
            format!(r#"{{"population_size":{people},"time_steps":2,"fixed_seed_value":17}}"#);
        fs::write(&settings, request).unwrap();
        dir.command()
            .arg("--check-settings")
            .arg(&settings)
            .args(["--workers", "1"])
            .output()
            .unwrap()
    };
    for people in [10_000_001, 102_261_126] {
        let accepted = preview(people);
        assert!(accepted.status.success(), "{accepted:?}");
        let receipt = String::from_utf8(accepted.stdout).unwrap();
        let expected = format!("\"population\": {people},");
        assert!(receipt.contains(&expected), "{receipt}");
    }
    let refused = preview(102_261_127);
    terminal(&refused, 2, "error");
    let log = String::from_utf8_lossy(&refused.stderr);
    assert!(log.contains("at least 2 --workers"), "{log}");
}

#[test]
fn inherited_engine_switches_are_rejected_before_staging_replay_files() {
    if env!("AMR_V3_COMPILED_SOURCE_COMMIT").is_empty() {
        return; // No configured run is possible without the matching source identity.
    }
    let source = RunDirectory::new("tiny");
    let settings = source.0.join("settings.json");
    fs::write(
        &settings,
        br#"{"population_size":64,"time_steps":3,"fixed_seed_value":17}"#,
    )
    .unwrap();
    for key in [
        "AMR_V3_HGT_DONOR_FRONTIER",
        "AMR_V3_ACQUISITION_DECOMPOSITION",
        "AMR_V3_COLLECT_CURRENT_STATE_SUMMARY",
    ] {
        let run = RunDirectory::new("override");
        for mode in ["--check-settings", "--settings"] {
            let output = run
                .command()
                .env(key, "0")
                .arg(mode)
                .arg(&settings)
                .args(["--workers", "1"])
                .output()
                .unwrap();
            terminal(&output, 2, "error");
            let log = String::from_utf8_lossy(&output.stderr);
            assert!(log.contains(key), "{log}");
            assert!(!log.contains("event=run_start,"), "{log}");
            assert!(run.files().is_empty());
        }
    }
}
