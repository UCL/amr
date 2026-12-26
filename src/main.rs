//! Compatibility entry point for callers that explicitly request the old binary.
//!
//! Keep earlier commands from starting a different run. A different seed,
//! reporting window or output destination would make the result ambiguous.
use std::process::ExitCode;

fn main() -> ExitCode {
    eprintln!(
        "To replay this run, check out the Git revision that produced it. \
         For a new run, use Job Runner or see cargo run --release --bin v3_full_horizon -- --help."
    );
    ExitCode::from(2)
}
