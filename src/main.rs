//! Compatibility entry point for callers that explicitly request the old binary.
//!
//! Never translate a V1 invocation into a V3 run silently. A different seed,
//! reporting window or output destination would make the result ambiguous.
use std::process::ExitCode;

fn main() -> ExitCode {
    eprintln!(
        "To replay a V1 run, check out its original Git revision. \
         For a new run, use Job Runner or see cargo run --release --bin v3_full_horizon -- --help."
    );
    ExitCode::from(2)
}
