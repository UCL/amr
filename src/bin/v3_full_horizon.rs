use amr_project::engine_v3::full_horizon::{
    check_full_horizon_config, committed_full_horizon_config, execute_full_horizon, help_requested,
    read_full_horizon_config, read_full_horizon_settings, write_full_horizon_config_template,
    FullHorizonConfig, FullHorizonTelemetry, FULL_HORIZON_USAGE,
};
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
    let args = std::env::args_os().collect::<Vec<OsString>>();
    if help_requested(&args) {
        println!("{FULL_HORIZON_USAGE}");
        return Ok(());
    }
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
    execute_full_horizon(&config, telemetry)?;
    Ok(())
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
