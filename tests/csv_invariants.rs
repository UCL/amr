//! Check the published CSV by column name, after native row validation and encoding.
#![cfg(all(feature = "engine-v3", not(feature = "v3-b17-mode-observer")))]

use amr_project::simulation::population::BACTERIA_LIST;
use std::collections::HashMap;
use std::fs;
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

fn full_summary(workers: usize) -> Vec<u8> {
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let path = std::env::temp_dir().join(format!("amr-full-{}-{nonce}.csv", std::process::id()));
    let run = Command::new(env!("CARGO_BIN_EXE_v3_full_horizon"))
        .args([
            "--population",
            "128",
            "--passes",
            "3",
            "--epoch-start",
            "0",
            "--seed",
            "987654321",
            "--workers",
            &workers.to_string(),
            "--output-mode",
            "full",
            "--output",
        ])
        .arg(&path)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let bytes = fs::read(&path).unwrap();
    fs::remove_file(path).unwrap();
    bytes
}

#[test]
fn fixed_worker_replay_preserves_full_csv_and_named_counts() {
    // Explicit flags exercise replay even in builds without a compiled Git identity.
    let workers = std::thread::available_parallelism().unwrap().get().min(2);
    let bytes = full_summary(workers);
    assert!(
        bytes == full_summary(workers),
        "fixed-worker CSV replay differed"
    );

    let mut reader = csv::Reader::from_reader(bytes.as_slice());
    let headers = reader.headers().unwrap().clone();
    let columns: HashMap<_, _> = headers
        .iter()
        .enumerate()
        .map(|(i, name)| (name, i))
        .collect();
    assert_eq!(columns.len(), headers.len(), "duplicate CSV field");
    let vectors: Vec<_> = headers
        .iter()
        .filter(|name| name.ends_with("_by_bacteria"))
        .collect();
    assert_eq!(vectors.len(), 32);

    let mut rows = reader.records();
    for day in 0..3 {
        let row = rows.next().expect("missing daily summary").unwrap();
        let count = |name: &str| row[columns[name]].parse::<u64>().unwrap();
        assert_eq!(count("time_step"), day);
        for &name in &vectors {
            let field = &row[columns[name]];
            assert_eq!(
                field.split(';').count(),
                BACTERIA_LIST.len(),
                "{name} on day {day}"
            );
        }

        let people = count("infection_acquisition_people_count");
        let any = count("infection_acquisition_people_with_any_r_count");
        let serious = count("infection_acquisition_people_with_serious_r_count");
        let eligible = count("infection_acquisition_people_serious_r_marker_eligible_count");
        assert!(
            serious <= any && any <= people,
            "resistance counts on day {day}"
        );
        assert!(
            serious <= eligible && eligible <= people,
            "marker counts on day {day}"
        );

        // Each vector element must agree with the named fields for the same organism.
        let events = row[columns["infection_acquisition_events_by_bacteria"]].split(';');
        for (bacterium, value) in BACTERIA_LIST.iter().zip(events) {
            let total = value.parse::<u64>().unwrap();
            let split = |suffix: &str| {
                count(&format!(
                    "{bacterium}_infection_acquisition_events_{suffix}"
                ))
            };
            assert_eq!(
                split("carrier_at_acquisition") + split("non_carrier_at_acquisition"),
                total,
                "{bacterium} carriage on day {day}"
            );
            assert!(
                split("under_5") + split("over_65") <= total,
                "{bacterium} age on day {day}"
            );
        }
    }
    assert!(rows.next().is_none(), "unexpected daily summary");
}
