//! Exercise the executable from an empty run directory, including process exit codes.
#![cfg(all(feature = "engine-v3", not(feature = "v3-b17-mode-observer")))]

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
    check(
        &dir,
        [
            [
                "time_step",
                "simulation_summary_schema_version",
                "policy_option",
                "run_id",
            ],
            ["0", "6", "0", "314159"],
            ["1", "6", "0", "314159"],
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
