use amr_project::engine_v3::full_horizon::{
    check_full_horizon_config, committed_full_horizon_config, execute_with_journeys,
    help_requested, read_full_horizon_config, read_full_horizon_settings,
    write_full_horizon_config_template, FullHorizonConfig, FullHorizonTelemetry,
    FULL_HORIZON_USAGE,
};
use amr_project::engine_v3::genotype_epoch::journeys::JourneyRequest;
use std::error::Error;
use std::ffi::OsString;
use std::io::{self, Write};
use std::path::Path;

fn main() {
    let mut telemetry = FullHorizonTelemetry::new(io::stderr());
    // This records returned failures and unwind-capable panics. Process
    // aborts, OOM aborts, and external signals cannot run Rust cleanup or
    // terminal telemetry.
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run(&mut telemetry)));
    match result {
        Ok(Ok(())) => {}
        Ok(Err(error)) => {
            let _ = telemetry.run_failed();
            eprintln!("v3_full_horizon: {error}");
            std::process::exit(2);
        }
        Err(payload) => {
            let _ = telemetry.run_failed();
            std::panic::resume_unwind(payload);
        }
    }
}

fn run<W: io::Write>(telemetry: &mut FullHorizonTelemetry<W>) -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args_os().collect::<Vec<OsString>>();
    if help_requested(&args) {
        println!("{FULL_HORIZON_USAGE}");
        println!("Optional prefix before run arguments: --journeys NEW.csv [--journey-count N] [--journey-from-day DAY] [--journey-days N] [--journey-bacterium NAME] [--journey-syndrome 1..10]");
        return Ok(());
    }
    let journeys = journey_prefix(&mut args)?;
    amr_project::config::validate_committed_settings()?;
    let config = match args.get(1).and_then(|arg| arg.to_str()) {
        Some(mode @ ("--check-defaults" | "--run-defaults")) => {
            if args.len() != 2 {
                return Err(
                    format!("{mode} takes the committed settings without extra flags").into(),
                );
            }
            let config = committed_full_horizon_config()?;
            if mode == "--check-defaults" {
                return preview(&config);
            }
            config
        }
        Some(mode @ ("--write-default-config" | "--check-config" | "--config")) => {
            if args.len() != 3
                || args[2].is_empty()
                || args[2].to_str().is_some_and(|path| path.starts_with("--"))
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("{mode} requires exactly one path and cannot be combined with flags"),
                )
                .into());
            }
            let path = Path::new(&args[2]);
            if mode == "--write-default-config" {
                return write_full_horizon_config_template(path);
            }
            let config = read_full_horizon_config(path)?;
            if mode == "--check-config" {
                return preview(&config);
            }
            config
        }
        Some(mode @ ("--check-settings" | "--settings")) => {
            let path = args
                .get(2)
                .filter(|path| !path.is_empty())
                .filter(|path| !path.to_str().is_some_and(|path| path.starts_with("--")))
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("{mode} requires an editable settings JSON path"),
                    )
                })?;
            let config = read_full_horizon_settings(Path::new(path), args.iter().skip(3).cloned())?;
            if mode == "--check-settings" {
                return preview(&config);
            }
            config
        }
        _ => FullHorizonConfig::parse_from(args).map_err(|error| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("{error}\n\n{FULL_HORIZON_USAGE}"),
            )
        })?,
    };
    if let Some(seed) = config.random_seed() {
        eprintln!(
            "amr: Seed {seed} was chosen at random for this run. To repeat it, use --config \
             with the effective configuration JSON saved in the run directory."
        );
    }
    execute_with_journeys(&config, telemetry, journeys.as_ref())?;
    Ok(())
}

fn journey_prefix(args: &mut Vec<OsString>) -> Result<Option<JourneyRequest>, Box<dyn Error>> {
    if args.get(1).is_none_or(|x| x != "--journeys") {
        return Ok(None);
    }
    let path = args
        .get(2)
        .filter(|x| !x.is_empty() && !x.to_string_lossy().starts_with("--"))
        .ok_or("--journeys needs a new CSV path")?;
    let mut request = JourneyRequest::new(path.into());
    let mut seen = std::collections::HashSet::new();
    let mut i = 3;
    while let Some(flag) = args
        .get(i)
        .and_then(|x| x.to_str())
        .filter(|x| x.starts_with("--journey"))
    {
        if !seen.insert(flag) {
            return Err(format!("duplicate {flag}").into());
        }
        let v = args
            .get(i + 1)
            .and_then(|x| x.to_str())
            .filter(|v| !v.is_empty() && !v.starts_with("--"))
            .ok_or_else(|| format!("missing value for {flag}"))?;
        match flag {
            "--journey-count" => request.count = v.parse()?,
            "--journey-from-day" => request.from_day = Some(v.parse()?),
            "--journey-days" => request.days = v.parse()?,
            "--journey-bacterium" => request.bacterium = Some(v.into()),
            "--journey-syndrome" => request.syndrome = Some(v.parse()?),
            _ => return Err(format!("unknown journey option {flag}").into()),
        }
        i += 2;
    }
    if matches!(
        args.get(i).and_then(|s| s.to_str()),
        Some("--check-defaults" | "--check-config" | "--check-settings" | "--write-default-config")
    ) {
        return Err("journeys can only accompany a simulation run".into());
    }
    args.drain(1..i);
    Ok(Some(request))
}

fn preview(config: &FullHorizonConfig) -> Result<(), Box<dyn Error>> {
    let receipt = check_full_horizon_config(config)?;
    io::stdout().lock().write_all(receipt.as_bytes())?;
    // The receipt must match the manifest of a run with the same configuration,
    // so explain a sample seed beside it.
    if let Some(seed) = config.random_seed() {
        eprintln!(
            "amr: Seed {seed} is a sample for this preview. A run chooses its own, \
             so its configuration hashes will differ."
        );
    }
    Ok(())
}

#[cfg(test)]
mod journey_tests {
    use super::*;

    #[test]
    fn journey_prefix_is_optional_and_preserves_ordinary_arguments() {
        let mut args: Vec<OsString> = ["amr", "--config", "run.json"]
            .into_iter()
            .map(Into::into)
            .collect();
        let original = args.clone();
        assert!(journey_prefix(&mut args).unwrap().is_none());
        assert_eq!(args, original);
        args.splice(
            1..1,
            [
                "--journeys",
                "sample.csv",
                "--journey-count",
                "21",
                "--journey-bacterium",
                "Escherichia coli",
                "--journey-syndrome",
                "1",
            ]
            .into_iter()
            .map(OsString::from),
        );
        let request = journey_prefix(&mut args).unwrap().unwrap();
        assert_eq!(args, original);
        assert_eq!(request.count, 21);
        assert_eq!(request.bacterium.as_deref(), Some("Escherichia coli"));
        assert_eq!(request.syndrome, Some(1));
    }

    #[test]
    fn journey_prefix_rejects_missing_duplicate_and_preview_options() {
        for args in [
            vec!["amr", "--journeys"],
            vec!["amr", "--journeys", "--config", "run.json"],
            vec![
                "amr",
                "--journeys",
                "a.csv",
                "--journey-count",
                "5",
                "--journey-count",
                "15",
                "--run-defaults",
            ],
            vec!["amr", "--journeys", "a.csv", "--check-defaults"],
            vec![
                "amr",
                "--journeys",
                "a.csv",
                "--journey-days",
                "--run-defaults",
            ],
        ] {
            let mut args = args.into_iter().map(OsString::from).collect();
            assert!(journey_prefix(&mut args).is_err());
        }
    }
}
