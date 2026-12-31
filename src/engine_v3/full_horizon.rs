//! Thin release entry point support for matched-baseline v3 runs.
//!
//! An epoch of zero evolves the fresh `CurrentDemography` state naturally
//! from day zero. A nonzero epoch starts that same fresh state directly at a
//! later calendar day; telemetry labels those two trajectories distinctly.
//!
//! State-only runs disable retained daily output at the runtime boundary.
//! Full runs retain the seven typed daily logs required by the accepted
//! compatibility artifact, then stream that borrowed artifact through bounded
//! reusable row buffers. No second Full-output history is materialized.

#[cfg(feature = "v3-b17-mode-observer")]
use super::b17_mode_observer::{B17ModeRunIdentity, B17_MODE_OBSERVER_HORIZON_DAYS};
use super::genotype_epoch::{
    check_worker_storage, matched_baseline_post_infection_horizon_days, MAX_PEOPLE_PER_WORKER,
};
use super::regional_resistance_output::RegionalResistanceOutputAttestation;
use super::scoped_death_output::{ScopedDeathOutputAttestation, ScopedDeathOutputIdentity};
use super::{
    matched_baseline_runtime_config, GenotypeEpochRunConfig, GenotypeEpochRunReport,
    GenotypeEpochRuntime, GenotypeEpochRuntimeConfig, V3FullOutputArtifact,
    V3FullOutputAttestation, V3FullOutputCoverageAttestation, V3FullOutputCoverageExpectation,
    V3FullOutputIdentity,
};
use crate::config::SeedSetting;
use crate::engine_v3::acquisition::ExpectedHazardReport;
#[cfg(feature = "r8-05-formulary-telemetry")]
use crate::engine_v3::treatment::formulary_telemetry_snapshot;
#[cfg(feature = "r8-23-eligibility-telemetry")]
use crate::engine_v3::treatment::uti_eligibility_telemetry_json;
#[cfg(feature = "prophylaxis-pool-telemetry")]
use crate::engine_v3::treatment::write_prophylaxis_pool_telemetry;
use crate::simulation::population::BACTERIA_LIST;
use sha2::{Digest, Sha256};
use std::error::Error;
#[cfg(target_os = "linux")]
use std::ffi::CString;
use std::ffi::OsString;
use std::fmt;
use std::fs::{self, File, OpenOptions};
use std::io::{self, BufReader, BufWriter, Read, Seek, Write};
use std::num::NonZeroUsize;
use std::path::{Component, Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

#[cfg(target_os = "linux")]
use std::os::unix::{ffi::OsStrExt, fs::MetadataExt};

pub const MAX_FULL_HORIZON_PASSES: usize = 35_040;

const NATIVE_C_KERNELS_ENABLED: bool =
    cfg!(all(feature = "native-c-kernels", target_arch = "x86_64"));

#[cfg(not(feature = "v3-b17-mode-observer"))]
pub const FULL_HORIZON_USAGE: &str = "\
usage: v3_full_horizon \\
  --population PEOPLE --passes 1..35040 --epoch-start DAY \\
  --seed SEED --workers COUNT --output-mode state-only|full \\
  [--output PATH --run-id 1..1000000 --regional-resistance-output PATH]\n\
  [--scoped-death-output PATH --scoped-death-source-commit SHA1 \\
   --scoped-death-binary-sha256 SHA256 --artifact-id RUN[_repeat_N] \\
   --repeat-id 0..4294967295]\n\
  [--run-config-output PATH --run-manifest-output PATH \\
   --source-commit SHA1 --repeat-id 0..4294967295]\n\
\n\
v3_full_horizon --check-defaults\n\
v3_full_horizon --run-defaults\n\
v3_full_horizon --write-default-config PATH\n\
v3_full_horizon --check-config PATH\n\
v3_full_horizon --config PATH\n\
v3_full_horizon --check-settings PATH --workers COUNT [--seed SEED]\n\
v3_full_horizon --settings PATH --workers COUNT [--seed SEED]\n\
\n\
--check-defaults validates the committed inputs/amr-config.toml in this build.\n\
--run-defaults runs one copy and saves the TOML, both CSVs and provenance.\n\
Use a fresh output directory. Rebuild after editing the committed file.\n\
The committed base_seed accepts \"random\" or a whole number from 0 to\n\
18446744073709551615. With \"random\", each run chooses its own seed and saves\n\
the number. A check shows a sample seed, which the run does not reuse.\n\
--config always uses the seed in its file.\n\
The committed workers setting accepts \"auto\" or a positive integer. Auto uses\n\
the CPUs available to this process, with at most one worker per person.\n\
An explicit --workers value must fit the population and available CPUs.\n\
--population takes a positive whole number. The committed default is not a\n\
maximum. A larger population needs more memory and can need more workers.\n\
No check measures available memory, so a run that starts can still run out.\n\
The --config modes require exactly one path and use the native JSON schema.\n\
Populate the template's null fields before checking. The typed run keys\n\
population_size and time_steps may replace population and passes respectively.\n\
In the native JSON run object, fixed_seed_value may replace seed.\n\
time_steps requires epoch_start 0. File runs bind input bytes and a separately\n\
published effective config in native run provenance.\n\
The manual settings modes take a JSON object with population_size, time_steps\n\
and optional fixed_seed_value. Supply at most one of fixed_seed_value and\n\
--seed. With neither, the committed base_seed applies.\n\
Run in a fresh output directory. The model supplies its own source\n\
and run identity and produces the native envelope and raw settings evidence.\n\
\n\
Natural full-horizon runs use --epoch-start 0. A nonzero epoch starts fresh\n\
CurrentDemography directly at that calendar day; it does not replay prior\n\
days. --output is required only for full mode; output files are create-only\n\
and are never overwritten. The optional regional-resistance and scoped-death\n\
outputs create versioned companion artifacts without changing the compatible\n\
Full schema. Scoped-death identity flags are required together; repeat 0 names\n\
the base artifact and positive values name _repeat_N artifacts.\n\
Native run provenance requires all four options, full mode and the exact\n\
source commit supplied at build time. The config and manifest are create-only.\n\
The CSVs and run_manifest_<artifact-id>.json must share a directory and use\n\
the registered artifact names.";

#[cfg(feature = "v3-b17-mode-observer")]
pub const FULL_HORIZON_USAGE: &str = "\
usage: v3_full_horizon \\
  --population PEOPLE --passes 1..35040 --epoch-start DAY \\
  --seed SEED --workers COUNT --output-mode state-only \\
  [--b17-mode-output PATH]\n\
\n\
--workers is a positive count within the population and available CPUs.\n\
This scalar diagnostic build supports state-only controls at any valid horizon.\n\
--b17-mode-output opts into the fixed --epoch-start 0, --passes 35040 observer\n\
sidecar. Sidecar files are create-only and are never overwritten.";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FullHorizonOutputMode {
    StateOnly,
    Full,
}

impl FullHorizonOutputMode {
    pub fn label(self) -> &'static str {
        match self {
            Self::StateOnly => "state-only",
            Self::Full => "full",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullHorizonConfig {
    population: usize,
    passes: usize,
    epoch_start: u64,
    seed: u64,
    workers: usize,
    output_mode: FullHorizonOutputMode,
    output_path: Option<PathBuf>,
    regional_resistance_output_path: Option<PathBuf>,
    scoped_death_output_path: Option<PathBuf>,
    scoped_death_output_identity: Option<ScopedDeathOutputIdentity>,
    #[cfg(feature = "v3-b17-mode-observer")]
    b17_mode_output_path: Option<PathBuf>,
    run_id: u32,
    native_run_provenance: Option<NativeRunProvenanceRequest>,
    consumed_run_config: Option<ConsumedRunConfig>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct NativeRunProvenanceRequest {
    config_path: PathBuf,
    manifest_path: PathBuf,
    source_commit: String,
    repeat_id: u32,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullHorizonConfigError(String);

impl FullHorizonConfigError {
    fn new(message: impl Into<String>) -> Self {
        Self(message.into())
    }
}

impl fmt::Display for FullHorizonConfigError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.0)
    }
}

impl Error for FullHorizonConfigError {}

impl FullHorizonConfig {
    pub fn parse_from<I, S>(args: I) -> Result<Self, FullHorizonConfigError>
    where
        I: IntoIterator<Item = S>,
        S: Into<OsString>,
    {
        let mut args = args.into_iter().map(Into::into);
        let _program = args.next();
        let mut population = None;
        let mut passes = None;
        let mut epoch_start = None;
        let mut seed = None;
        let mut workers = None;
        let mut output_mode = None;
        let mut output_path = None;
        let mut regional_resistance_output_path = None;
        let mut scoped_death_output_path = None;
        let mut scoped_death_source_commit = None;
        let mut scoped_death_binary_sha256 = None;
        let mut artifact_id = None;
        let mut repeat_id = None;
        let mut run_config_output = None;
        let mut run_manifest_output = None;
        let mut source_commit = None;
        #[cfg(feature = "v3-b17-mode-observer")]
        let mut b17_mode_output_path = None;
        let mut run_id = None;

        while let Some(flag) = args.next() {
            let flag_text = flag
                .to_str()
                .ok_or_else(|| FullHorizonConfigError::new("option names must be valid UTF-8"))?;
            match flag_text {
                "--population" => set_once(
                    &mut population,
                    take_value(&mut args, flag_text)?,
                    flag_text,
                )?,
                "--passes" => set_once(&mut passes, take_value(&mut args, flag_text)?, flag_text)?,
                "--epoch-start" => set_once(
                    &mut epoch_start,
                    take_value(&mut args, flag_text)?,
                    flag_text,
                )?,
                "--seed" => set_once(&mut seed, take_value(&mut args, flag_text)?, flag_text)?,
                "--workers" => {
                    set_once(&mut workers, take_value(&mut args, flag_text)?, flag_text)?
                }
                "--output-mode" => set_once(
                    &mut output_mode,
                    take_value(&mut args, flag_text)?,
                    flag_text,
                )?,
                "--output" => {
                    let value = take_value(&mut args, "--output")?;
                    if value.is_empty() {
                        return Err(FullHorizonConfigError::new("--output must not be empty"));
                    }
                    set_once(&mut output_path, PathBuf::from(value), "--output")?;
                }
                "--regional-resistance-output" => {
                    let value = take_value(&mut args, "--regional-resistance-output")?;
                    if value.is_empty() {
                        return Err(FullHorizonConfigError::new(
                            "--regional-resistance-output must not be empty",
                        ));
                    }
                    set_once(
                        &mut regional_resistance_output_path,
                        PathBuf::from(value),
                        "--regional-resistance-output",
                    )?;
                }
                "--scoped-death-output" => {
                    let value = take_value(&mut args, "--scoped-death-output")?;
                    if value.is_empty() {
                        return Err(FullHorizonConfigError::new(
                            "--scoped-death-output must not be empty",
                        ));
                    }
                    set_once(
                        &mut scoped_death_output_path,
                        PathBuf::from(value),
                        "--scoped-death-output",
                    )?;
                }
                "--scoped-death-source-commit" => set_once(
                    &mut scoped_death_source_commit,
                    take_value(&mut args, flag_text)?,
                    flag_text,
                )?,
                "--scoped-death-binary-sha256" => set_once(
                    &mut scoped_death_binary_sha256,
                    take_value(&mut args, flag_text)?,
                    flag_text,
                )?,
                "--artifact-id" => set_once(
                    &mut artifact_id,
                    take_value(&mut args, flag_text)?,
                    flag_text,
                )?,
                "--repeat-id" => {
                    set_once(&mut repeat_id, take_value(&mut args, flag_text)?, flag_text)?
                }
                #[cfg(feature = "v3-b17-mode-observer")]
                "--b17-mode-output" => {
                    let value = take_value(&mut args, "--b17-mode-output")?;
                    if value.is_empty() {
                        return Err(FullHorizonConfigError::new(
                            "--b17-mode-output must not be empty",
                        ));
                    }
                    set_once(
                        &mut b17_mode_output_path,
                        PathBuf::from(value),
                        "--b17-mode-output",
                    )?;
                }
                "--run-id" => set_once(&mut run_id, take_value(&mut args, flag_text)?, flag_text)?,
                "--run-config-output" => set_once(
                    &mut run_config_output,
                    take_value(&mut args, flag_text)?,
                    flag_text,
                )?,
                "--run-manifest-output" => set_once(
                    &mut run_manifest_output,
                    take_value(&mut args, flag_text)?,
                    flag_text,
                )?,
                "--source-commit" => set_once(
                    &mut source_commit,
                    take_value(&mut args, flag_text)?,
                    flag_text,
                )?,
                _ => {
                    return Err(FullHorizonConfigError::new(format!(
                        "unknown option {flag_text:?}"
                    )));
                }
            }
        }

        let native_run_provenance = if run_config_output.is_some()
            || run_manifest_output.is_some()
            || source_commit.is_some()
        {
            let config_path = PathBuf::from(required(run_config_output, "--run-config-output")?);
            let manifest_path =
                PathBuf::from(required(run_manifest_output, "--run-manifest-output")?);
            let source_commit = required(source_commit, "--source-commit")?
                .into_string()
                .map_err(|_| FullHorizonConfigError::new("--source-commit must be valid UTF-8"))?;
            if !is_lower_hex(&source_commit, 40) {
                return Err(FullHorizonConfigError::new(
                    "--source-commit must be a full lowercase hexadecimal Git commit",
                ));
            }
            if config_path.as_os_str().is_empty() || manifest_path.as_os_str().is_empty() {
                return Err(FullHorizonConfigError::new(
                    "native provenance paths must not be empty",
                ));
            }
            Some(NativeRunProvenanceRequest {
                config_path,
                manifest_path,
                source_commit,
                repeat_id: parse_u32("--repeat-id", required(repeat_id.clone(), "--repeat-id")?)?,
            })
        } else {
            None
        };

        let population = parse_usize("--population", required(population, "--population")?)?;
        let passes = parse_usize("--passes", required(passes, "--passes")?)?;
        let epoch_start = parse_u64("--epoch-start", required(epoch_start, "--epoch-start")?)?;
        let seed = parse_u64("--seed", required(seed, "--seed")?)?;
        let workers = parse_usize("--workers", required(workers, "--workers")?)?;
        let output_mode = match required(output_mode, "--output-mode")?.to_str() {
            Some("state-only") => FullHorizonOutputMode::StateOnly,
            Some("full") => FullHorizonOutputMode::Full,
            _ => {
                return Err(FullHorizonConfigError::new(
                    "--output-mode must be state-only or full",
                ));
            }
        };

        if native_run_provenance.is_some() && output_mode != FullHorizonOutputMode::Full {
            return Err(FullHorizonConfigError::new(
                "native run provenance requires full mode",
            ));
        }

        if population == 0 {
            return Err(FullHorizonConfigError::new(
                "--population must be at least 1",
            ));
        }
        if !(1..=MAX_FULL_HORIZON_PASSES).contains(&passes) {
            return Err(FullHorizonConfigError::new(format!(
                "--passes must be in 1..={MAX_FULL_HORIZON_PASSES}"
            )));
        }
        if workers == 0 {
            return Err(FullHorizonConfigError::new("--workers must be positive"));
        }
        if workers > population {
            return Err(FullHorizonConfigError::new(
                "--workers must not exceed --population",
            ));
        }
        // Rounding up gives the largest share that any worker will own.
        if population.div_ceil(workers) > MAX_PEOPLE_PER_WORKER {
            return Err(FullHorizonConfigError::new(format!(
                "--population {population} needs at least {} --workers. \
                 One worker can index at most {MAX_PEOPLE_PER_WORKER} people.",
                population.div_ceil(MAX_PEOPLE_PER_WORKER),
            )));
        }
        let pass_offset = u64::try_from(passes - 1)
            .map_err(|_| FullHorizonConfigError::new("--passes does not fit u64"))?;
        let terminal_day = epoch_start.checked_add(pass_offset).ok_or_else(|| {
            FullHorizonConfigError::new("--epoch-start plus --passes overflows u64")
        })?;
        if terminal_day >= u64::from(u32::MAX) {
            return Err(FullHorizonConfigError::new(
                "terminal day must be below u32::MAX",
            ));
        }
        let runtime_config = matched_baseline_runtime_config(population, workers, seed);
        let post_infection_horizon = matched_baseline_post_infection_horizon_days(
            &runtime_config,
            crate::config::matched_baseline_inputs(),
        );
        let post_infection_horizon_day = terminal_day
            .checked_add(u64::from(post_infection_horizon))
            .ok_or_else(|| {
                FullHorizonConfigError::new(
                    "terminal day plus post-infection evaluation horizon overflows u64",
                )
            })?;
        if post_infection_horizon_day > u64::from(u32::MAX) {
            return Err(FullHorizonConfigError::new(format!(
                "terminal day plus post-infection evaluation horizon ({post_infection_horizon} days) must not exceed u32::MAX"
            )));
        }
        #[cfg(all(
            feature = "v3-compact-pair-state",
            not(feature = "v3-versioned-pair-events")
        ))]
        if terminal_day >= u64::from(u16::MAX) {
            return Err(FullHorizonConfigError::new(
                "terminal day must be below u16::MAX for compact pair state",
            ));
        }

        #[cfg(feature = "v3-b17-mode-observer")]
        if output_mode == FullHorizonOutputMode::Full {
            return Err(FullHorizonConfigError::new(
                "v3-b17-mode-observer builds are scalar state-only; full mode is unavailable",
            ));
        }

        let (output_path, run_id) = match output_mode {
            FullHorizonOutputMode::StateOnly => {
                if output_path.is_some()
                    || regional_resistance_output_path.is_some()
                    || scoped_death_output_path.is_some()
                    || scoped_death_source_commit.is_some()
                    || scoped_death_binary_sha256.is_some()
                    || artifact_id.is_some()
                    || repeat_id.is_some()
                    || run_id.is_some()
                {
                    return Err(FullHorizonConfigError::new(
                        "output, run, repeat and sidecar identity options are valid only in full mode",
                    ));
                }
                (None, 1)
            }
            FullHorizonOutputMode::Full => {
                let output_path = output_path
                    .ok_or_else(|| FullHorizonConfigError::new("full mode requires --output"))?;
                let run_id = match run_id {
                    Some(value) => parse_u32("--run-id", value)?,
                    None => 1,
                };
                V3FullOutputIdentity::baseline(run_id).map_err(|error| {
                    FullHorizonConfigError::new(format!("invalid --run-id: {error}"))
                })?;
                (Some(output_path), run_id)
            }
        };
        let scoped_death_output_identity = match scoped_death_output_path.as_ref() {
            Some(_) => {
                let source_commit =
                    required(scoped_death_source_commit, "--scoped-death-source-commit")?
                        .into_string()
                        .map_err(|_| {
                            FullHorizonConfigError::new(
                                "--scoped-death-source-commit must be valid UTF-8",
                            )
                        })?;
                let binary_sha256 =
                    required(scoped_death_binary_sha256, "--scoped-death-binary-sha256")?
                        .into_string()
                        .map_err(|_| {
                            FullHorizonConfigError::new(
                                "--scoped-death-binary-sha256 must be valid UTF-8",
                            )
                        })?;
                let repeat_id = parse_u32("--repeat-id", required(repeat_id, "--repeat-id")?)?;
                let artifact_id = required(artifact_id, "--artifact-id")?
                    .into_string()
                    .map_err(|_| {
                        FullHorizonConfigError::new("--artifact-id must be valid UTF-8")
                    })?;
                Some(
                    ScopedDeathOutputIdentity::new(
                        source_commit,
                        binary_sha256,
                        artifact_id,
                        run_id,
                        repeat_id,
                    )
                    .map_err(|error| FullHorizonConfigError::new(error.to_string()))?,
                )
            }
            None => {
                if scoped_death_source_commit.is_some()
                    || scoped_death_binary_sha256.is_some()
                    || artifact_id.is_some()
                    || (repeat_id.is_some() && native_run_provenance.is_none())
                {
                    return Err(FullHorizonConfigError::new(
                        "scoped-death identity options require --scoped-death-output",
                    ));
                }
                None
            }
        };
        if let (Some(path), Some(identity)) = (
            scoped_death_output_path.as_ref(),
            scoped_death_output_identity.as_ref(),
        ) {
            let expected = format!("scoped_deaths_{}.csv", identity.artifact_id);
            if path.file_name().and_then(|name| name.to_str()) != Some(expected.as_str()) {
                return Err(FullHorizonConfigError::new(format!(
                    "--scoped-death-output filename must be {expected:?}"
                )));
            }
        }
        require_separate_outputs(
            output_path.as_deref(),
            regional_resistance_output_path.as_deref(),
            "--output and --regional-resistance-output must name different paths",
        )?;
        for path in [
            output_path.as_deref(),
            regional_resistance_output_path.as_deref(),
        ] {
            require_separate_outputs(
                path,
                scoped_death_output_path.as_deref(),
                "Full and companion outputs must name distinct paths",
            )?;
        }

        #[cfg(feature = "v3-b17-mode-observer")]
        if b17_mode_output_path.is_some() {
            if output_mode != FullHorizonOutputMode::StateOnly {
                return Err(FullHorizonConfigError::new(
                    "--b17-mode-output is valid only in state-only mode",
                ));
            }
            if epoch_start != 0 || passes != B17_MODE_OBSERVER_HORIZON_DAYS {
                return Err(FullHorizonConfigError::new(format!(
                    "--b17-mode-output requires --epoch-start 0 and --passes {B17_MODE_OBSERVER_HORIZON_DAYS}"
                )));
            }
        }

        Ok(Self {
            population,
            passes,
            epoch_start,
            seed,
            workers,
            output_mode,
            output_path,
            regional_resistance_output_path,
            scoped_death_output_path,
            scoped_death_output_identity,
            #[cfg(feature = "v3-b17-mode-observer")]
            b17_mode_output_path,
            run_id,
            native_run_provenance,
            consumed_run_config: None,
        })
    }

    // Parsing is machine independent. Check the process limit at preflight
    // and again before any output reservation or worker-sized allocation.
    // Never silently change an admitted count: it affects seeded trajectories.
    fn check_worker_capacity(&self, available: NonZeroUsize) -> Result<(), FullHorizonConfigError> {
        if self.workers > available.get() {
            return Err(FullHorizonConfigError::new(format!(
                "requested {} workers but only {available} CPUs are available to this process",
                self.workers,
            )));
        }
        Ok(())
    }

    fn manual_inputs(&self) -> Option<&ManualRunInputs> {
        self.consumed_run_config.as_ref()?.manual_inputs.as_ref()
    }

    /// The seed, if this process chose it at random. A supplied, committed or
    /// replayed number returns `None`.
    pub fn random_seed(&self) -> Option<u64> {
        self.manual_inputs()?.random_seed.then_some(self.seed)
    }

    pub fn runtime_config(&self) -> GenotypeEpochRuntimeConfig {
        matched_baseline_runtime_config(self.population, self.workers, self.seed)
    }

    pub fn model_run_config(&self) -> GenotypeEpochRunConfig {
        GenotypeEpochRunConfig {
            passes: self.passes,
            epoch_start: self.epoch_start,
            seed: self.seed,
            calibration_collect_stride: match self.output_mode {
                FullHorizonOutputMode::StateOnly => 0,
                FullHorizonOutputMode::Full => 1,
            },
            clearance_prefetch_distance: 128,
        }
    }

    pub fn trajectory_label(&self) -> &'static str {
        if self.epoch_start == 0 {
            "natural-day-zero"
        } else {
            "fresh-state-at-calendar-epoch"
        }
    }
}

fn is_lower_hex(value: &str, length: usize) -> bool {
    value.len() == length
        && value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
}

fn take_value<I>(args: &mut I, flag: &str) -> Result<OsString, FullHorizonConfigError>
where
    I: Iterator<Item = OsString>,
{
    args.next()
        .ok_or_else(|| FullHorizonConfigError::new(format!("{flag} requires a value")))
}

fn required<T>(value: Option<T>, flag: &str) -> Result<T, FullHorizonConfigError> {
    value.ok_or_else(|| FullHorizonConfigError::new(format!("missing required {flag}")))
}

fn set_once<T>(slot: &mut Option<T>, value: T, flag: &str) -> Result<(), FullHorizonConfigError> {
    if slot.is_some() {
        return Err(FullHorizonConfigError::new(format!(
            "duplicate option {flag}"
        )));
    }
    *slot = Some(value);
    Ok(())
}

// New files cannot be canonicalized yet. Resolve their existing directories
// only when the names match, retaining the paths the caller supplied.
fn require_separate_outputs(
    a: Option<&Path>,
    b: Option<&Path>,
    conflict: &'static str,
) -> Result<(), FullHorizonConfigError> {
    let (Some(a), Some(b)) = (a, b) else {
        return Ok(());
    };
    if a.file_name() != b.file_name() {
        return Ok(());
    }
    let directory = |path: &Path| {
        let parent = path.parent().filter(|dir| !dir.as_os_str().is_empty());
        fs::canonicalize(parent.unwrap_or(Path::new("."))).map_err(|error| {
            FullHorizonConfigError::new(format!(
                "cannot resolve output directory for {}: {error}",
                path.display()
            ))
        })
    };
    if a == b || directory(a)? == directory(b)? {
        return Err(FullHorizonConfigError::new(conflict));
    }
    Ok(())
}

fn parse_u64(flag: &str, value: OsString) -> Result<u64, FullHorizonConfigError> {
    let value = value
        .to_str()
        .ok_or_else(|| FullHorizonConfigError::new(format!("{flag} must be valid UTF-8")))?;
    let parsed = if let Some(hex) = value
        .strip_prefix("0x")
        .or_else(|| value.strip_prefix("0X"))
    {
        u64::from_str_radix(hex, 16)
    } else {
        value.parse::<u64>()
    };
    parsed.map_err(|error| {
        FullHorizonConfigError::new(format!("invalid {flag} value {value:?}: {error}"))
    })
}

fn parse_usize(flag: &str, value: OsString) -> Result<usize, FullHorizonConfigError> {
    let value = parse_u64(flag, value)?;
    usize::try_from(value)
        .map_err(|_| FullHorizonConfigError::new(format!("{flag} does not fit usize")))
}

fn parse_u32(flag: &str, value: OsString) -> Result<u32, FullHorizonConfigError> {
    let value = parse_u64(flag, value)?;
    u32::try_from(value)
        .map_err(|_| FullHorizonConfigError::new(format!("{flag} does not fit u32")))
}

// The native file schema only uses objects, strings, unsigned integers and
// booleans. Keep this reader bounded and reject duplicate decoded keys before
// constructing the typed run request.
const MAX_RUN_CONFIG_BYTES: usize = 16 * 1024;

enum RunConfigValue {
    Object(std::collections::BTreeMap<String, RunConfigValue>),
    Text(String),
    Integer(u64),
    Boolean(bool),
    Null,
}

struct RunConfigJson<'a>(&'a str);

impl RunConfigJson<'_> {
    fn parse(mut self) -> Result<RunConfigValue, FullHorizonConfigError> {
        let value = self.value(0)?;
        if !self.token().is_empty() {
            return Err(FullHorizonConfigError::new(
                "extra data after the config JSON",
            ));
        }
        Ok(value)
    }

    fn token(&mut self) -> &str {
        self.0 = self.0.trim_start_matches([' ', '\t', '\n', '\r']);
        self.0
    }

    fn take(&mut self, literal: &str) -> bool {
        self.token();
        if let Some(rest) = self.0.strip_prefix(literal) {
            self.0 = rest;
            true
        } else {
            false
        }
    }

    fn expect(&mut self, literal: &str) -> Result<(), FullHorizonConfigError> {
        if self.take(literal) {
            Ok(())
        } else {
            Err(FullHorizonConfigError::new(format!(
                "expected {literal:?} in config JSON"
            )))
        }
    }

    fn value(&mut self, depth: u8) -> Result<RunConfigValue, FullHorizonConfigError> {
        match self.token().as_bytes().first().copied() {
            Some(b'{') if depth < 4 => self.object(depth + 1).map(RunConfigValue::Object),
            Some(b'"') => self.string().map(RunConfigValue::Text),
            Some(b'0'..=b'9') => self.integer().map(RunConfigValue::Integer),
            Some(b't') if self.take("true") => Ok(RunConfigValue::Boolean(true)),
            Some(b'f') if self.take("false") => Ok(RunConfigValue::Boolean(false)),
            Some(b'n') if self.take("null") => Ok(RunConfigValue::Null),
            _ => Err(FullHorizonConfigError::new(
                "unsupported or malformed config JSON value",
            )),
        }
    }

    fn object(
        &mut self,
        depth: u8,
    ) -> Result<std::collections::BTreeMap<String, RunConfigValue>, FullHorizonConfigError> {
        self.expect("{")?;
        let mut fields = std::collections::BTreeMap::new();
        if self.take("}") {
            return Ok(fields);
        }
        loop {
            let key = self.string()?;
            self.expect(":")?;
            let value = self.value(depth)?;
            if fields.contains_key(&key) {
                return Err(FullHorizonConfigError::new(format!(
                    "duplicate config key {key:?}"
                )));
            }
            fields.insert(key, value);
            if self.take("}") {
                return Ok(fields);
            }
            self.expect(",")?;
        }
    }

    fn integer(&mut self) -> Result<u64, FullHorizonConfigError> {
        let len = self.0.bytes().take_while(u8::is_ascii_digit).count();
        let (digits, rest) = self.0.split_at(len);
        self.0 = rest;
        if digits.len() > 1 && digits.starts_with('0') {
            return Err(FullHorizonConfigError::new(
                "config JSON integers cannot have leading zeros",
            ));
        }
        digits
            .parse()
            .map_err(|_| FullHorizonConfigError::new("config JSON integer exceeds u64"))
    }

    fn character(&mut self) -> Result<char, FullHorizonConfigError> {
        let mut chars = self.0.chars();
        let scalar = chars
            .next()
            .ok_or_else(|| FullHorizonConfigError::new("unterminated config JSON string"))?;
        self.0 = chars.as_str();
        Ok(scalar)
    }

    fn string(&mut self) -> Result<String, FullHorizonConfigError> {
        self.expect("\"")?;
        let mut decoded = String::new();
        loop {
            let scalar = match self.character()? {
                '"' => return Ok(decoded),
                '\\' => match self.character()? {
                    scalar @ ('"' | '\\' | '/') => scalar,
                    'b' => '\u{0008}',
                    'f' => '\u{000c}',
                    'n' => '\n',
                    'r' => '\r',
                    't' => '\t',
                    'u' => self.escaped_scalar()?,
                    _ => {
                        return Err(FullHorizonConfigError::new(
                            "invalid config JSON string escape",
                        ));
                    }
                },
                scalar if scalar <= '\u{001f}' => {
                    return Err(FullHorizonConfigError::new(
                        "unescaped control character in config JSON string",
                    ));
                }
                scalar => scalar,
            };
            decoded.push(scalar);
        }
    }

    fn hex_quad(&mut self) -> Result<u32, FullHorizonConfigError> {
        let digits = self
            .0
            .get(..4)
            .filter(|digits| digits.bytes().all(|byte| byte.is_ascii_hexdigit()))
            .ok_or_else(|| FullHorizonConfigError::new("invalid config JSON Unicode escape"))?;
        let code = u32::from_str_radix(digits, 16)
            .map_err(|_| FullHorizonConfigError::new("invalid config JSON Unicode escape"))?;
        self.0 = &self.0[4..];
        Ok(code)
    }

    fn escaped_scalar(&mut self) -> Result<char, FullHorizonConfigError> {
        let first = self.hex_quad()?;
        let scalar = if (0xd800..=0xdbff).contains(&first) {
            self.0 = self.0.strip_prefix("\\u").ok_or_else(|| {
                FullHorizonConfigError::new("missing low surrogate in config JSON string")
            })?;
            let low = self.hex_quad()?;
            if !(0xdc00..=0xdfff).contains(&low) {
                return Err(FullHorizonConfigError::new(
                    "invalid low surrogate in config JSON string",
                ));
            }
            0x10000 + ((first - 0xd800) << 10) + low - 0xdc00
        } else {
            first
        };
        char::from_u32(scalar)
            .ok_or_else(|| FullHorizonConfigError::new("invalid Unicode scalar in config JSON"))
    }
}

struct RunConfigFields {
    label: &'static str,
    fields: std::collections::BTreeMap<String, RunConfigValue>,
}

impl RunConfigFields {
    fn new(label: &'static str, value: RunConfigValue) -> Result<Self, FullHorizonConfigError> {
        let RunConfigValue::Object(fields) = value else {
            return Err(FullHorizonConfigError::new(format!(
                "config {label} must be a JSON object"
            )));
        };
        Ok(Self { label, fields })
    }

    fn take(&mut self, key: &str) -> Result<RunConfigValue, FullHorizonConfigError> {
        self.fields.remove(key).ok_or_else(|| {
            FullHorizonConfigError::new(format!("missing config {}.{key}", self.label))
        })
    }

    fn object(&mut self, key: &'static str) -> Result<Self, FullHorizonConfigError> {
        Self::new(key, self.take(key)?)
    }

    fn text(&mut self, key: &str) -> Result<String, FullHorizonConfigError> {
        match self.take(key)? {
            RunConfigValue::Text(value) => Ok(value),
            _ => Err(self.expected(key, "a string")),
        }
    }

    fn boolean(&mut self, key: &str) -> Result<bool, FullHorizonConfigError> {
        match self.take(key)? {
            RunConfigValue::Boolean(value) => Ok(value),
            _ => Err(self.expected(key, "a Boolean")),
        }
    }

    fn integer(&mut self, key: &str) -> Result<u64, FullHorizonConfigError> {
        match self.take(key)? {
            RunConfigValue::Integer(value) => Ok(value),
            _ => Err(self.expected(key, "an unsigned integer")),
        }
    }

    fn integer_with_original_name(
        &mut self,
        established: &str,
        original: &str,
    ) -> Result<(u64, bool), FullHorizonConfigError> {
        if self.fields.contains_key(original) {
            if self.fields.contains_key(established) {
                return Err(FullHorizonConfigError::new(format!(
                    "conflicting config {}.{established} and {}.{original}",
                    self.label, self.label
                )));
            }
            Ok((self.integer(original)?, true))
        } else {
            Ok((self.integer(established)?, false))
        }
    }

    fn expect_text(&mut self, key: &str, expected: &str) -> Result<(), FullHorizonConfigError> {
        if self.text(key)? == expected {
            Ok(())
        } else {
            Err(self.expected(key, &format!("{expected:?}")))
        }
    }

    fn expected(&self, key: &str, wanted: &str) -> FullHorizonConfigError {
        FullHorizonConfigError::new(format!("config {}.{key} must be {wanted}", self.label))
    }

    fn only(&self, allowed: &[&str]) -> Result<(), FullHorizonConfigError> {
        match self
            .fields
            .keys()
            .find(|key| !allowed.contains(&key.as_str()))
        {
            None => Ok(()),
            Some(key) => Err(FullHorizonConfigError::new(format!(
                "unsupported config key {}.{key:?}",
                self.label
            ))),
        }
    }
}

// Preserve the exact authoring file used for a standalone run. A one-off
// JSON request never changes the scientific inputs embedded in the build.
#[derive(Debug, Clone, PartialEq, Eq)]
enum StandaloneSettings {
    Committed,
    Override(Vec<u8>),
}

impl StandaloneSettings {
    fn bytes(&self) -> &[u8] {
        match self {
            Self::Committed => crate::config::COMMITTED_CONFIG_SOURCE.as_bytes(),
            Self::Override(bytes) => bytes,
        }
    }

    fn filename(&self, artifact: &str) -> String {
        match self {
            Self::Committed => format!("amr-config_{artifact}.toml"),
            Self::Override(_) => format!("amr-run-settings_{artifact}.json"),
        }
    }
}

fn manual_envelope_name(artifact: &str) -> String {
    format!("amr-v3-run-config_{artifact}.json")
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct ManualRunInputs {
    settings: StandaloneSettings,
    envelope: String,
    random_seed: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct ConsumedRunConfig {
    bytes: usize,
    sha256: String,
    supplied_population_size: bool,
    supplied_time_steps: bool,
    supplied_fixed_seed_value: bool,
    manual_inputs: Option<ManualRunInputs>,
}

fn read_run_config_bytes(path: &Path) -> io::Result<Vec<u8>> {
    let path = checked_destination(path)?;
    let observed = fs::symlink_metadata(&path)?;
    if !observed.is_file() || observed.len() > MAX_RUN_CONFIG_BYTES as u64 {
        return Err(invalid_provenance(
            "config must be a regular file of at most 16 KiB",
        ));
    }
    let mut options = OpenOptions::new();
    options.read(true);
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
    }
    let file = options.open(path)?;
    let metadata = file.metadata()?;
    if !metadata.is_file() || !same_file(&observed, &metadata) {
        return Err(invalid_provenance("config file changed while opening"));
    }
    let mut bytes = Vec::new();
    file.take(MAX_RUN_CONFIG_BYTES as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > MAX_RUN_CONFIG_BYTES {
        return Err(invalid_provenance("config exceeds 16 KiB"));
    }
    Ok(bytes)
}

fn native_artifact_id(run_id: u32, repeat_id: u32) -> String {
    if repeat_id == 0 {
        format!("{run_id:06}")
    } else {
        format!("{run_id:06}_repeat_{repeat_id}")
    }
}

fn effective_run_config_name(artifact: &str) -> String {
    format!("amr-v3-effective-config_{artifact}.json")
}

pub fn write_full_horizon_config_template(path: &Path) -> Result<(), Box<dyn Error>> {
    if cfg!(feature = "v3-b17-mode-observer") {
        return Err(invalid_provenance("config file modes require a full-output build").into());
    }
    // The ordinary coordinator fills the explicit run and identity fields.
    // Leave fields with no native default unset rather than inventing a run.
    let source_commit = option_env!("AMR_V3_COMPILED_SOURCE_COMMIT")
        .filter(|commit| is_lower_hex(commit, 40))
        .map_or_else(|| "null".to_owned(), |commit| format!("\"{commit}\""));
    let base = crate::config::matched_baseline_inputs().matched_baseline_identity_sha256_hex();
    let template = format!(
        concat!(
            "{{\n",
            "  \"identity\": {{\"repeat_id\": 0, \"run_id\": null, \"source_commit\": {source_commit}}},\n",
            "  \"model_inputs\": {{\n",
            "    \"base\": \"built-in\",\n",
            "    \"base_identity_sha256\": \"{base}\",\n",
            "    \"drug_introduction_day_overrides\": {{}},\n",
            "    \"numeric_overrides\": {{}}\n",
            "  }},\n",
            "  \"outputs\": {{\"directory\": \".\", \"regional_resistance\": false, \"scoped_deaths\": false}},\n",
            "  \"run\": {{\n",
            "    \"epoch_start\": 0,\n",
            "    \"output_mode\": \"full\",\n",
            "    \"passes\": null,\n",
            "    \"population\": null,\n",
            "    \"seed\": null,\n",
            "    \"workers\": null\n",
            "  }},\n",
            "  \"schema\": \"amr.v3-run-config.v1\"\n",
            "}}\n"
        ),
        source_commit = source_commit,
        base = base,
    );
    let destination = checked_new_destination(path)?;
    let mut output = OutputReservation::create(&destination)?;
    write_flush_sync(output.take_file(), |writer| {
        writer.write_all(template.as_bytes())?;
        Ok(())
    })?;
    output.publish()?;
    #[cfg(target_os = "linux")]
    sync_output_directory(&destination)?;
    Ok(())
}

struct ManualRunSettings {
    population_size: u64,
    time_steps: u64,
    seed: SeedSetting,
    supplied_fixed_seed_value: bool,
}

fn parse_manual_run_settings(
    bytes: &[u8],
    cli_seed: Option<OsString>,
    committed_seed: SeedSetting,
) -> Result<ManualRunSettings, FullHorizonConfigError> {
    let text = std::str::from_utf8(bytes)
        .map_err(|_| FullHorizonConfigError::new("settings must be valid UTF-8 JSON"))?;
    let mut settings = RunConfigFields::new("settings", RunConfigJson(text).parse()?)?;
    settings.only(&["population_size", "time_steps", "fixed_seed_value"])?;
    let population_size = settings.integer("population_size")?;
    let time_steps = settings.integer("time_steps")?;
    let supplied_fixed_seed_value = settings.fields.contains_key("fixed_seed_value");
    let seed = match (supplied_fixed_seed_value, cli_seed) {
        (true, Some(_)) => {
            return Err(FullHorizonConfigError::new(
                "conflicting seed inputs: settings.fixed_seed_value and --seed",
            ));
        }
        (true, None) => SeedSetting::Fixed(settings.integer("fixed_seed_value")?),
        (false, Some(seed)) => SeedSetting::Fixed(parse_u64("--seed", seed)?),
        (false, None) => committed_seed,
    };
    Ok(ManualRunSettings {
        population_size,
        time_steps,
        seed,
        supplied_fixed_seed_value,
    })
}

pub fn read_full_horizon_settings(
    path: &Path,
    mut args: impl Iterator<Item = OsString>,
) -> Result<FullHorizonConfig, Box<dyn Error>> {
    if cfg!(feature = "v3-b17-mode-observer") {
        return Err(invalid_provenance("config file modes require a full-output build").into());
    }
    let mut workers = None;
    let mut seed = None;
    while let Some(flag) = args.next() {
        match flag.to_str() {
            Some("--workers") => set_once(
                &mut workers,
                take_value(&mut args, "--workers")?,
                "--workers",
            )?,
            Some("--seed") => set_once(&mut seed, take_value(&mut args, "--seed")?, "--seed")?,
            _ => {
                return Err(FullHorizonConfigError::new(format!(
                    "unsupported manual run option {flag:?}; use --workers and --seed"
                ))
                .into())
            }
        }
    }
    let workers = parse_usize("--workers", required(workers, "--workers")?)?;
    let bytes = read_run_config_bytes(path)?;
    let committed = crate::config::committed_run_settings();
    let settings = parse_manual_run_settings(&bytes, seed, committed.base_seed)?;
    standalone_config(settings, workers, StandaloneSettings::Override(bytes))
}

fn standalone_workers(run: &crate::config::CommittedRunSettings, available: NonZeroUsize) -> usize {
    match run.workers {
        crate::config::WorkerSetting::Auto => available.get().min(run.population_size),
        crate::config::WorkerSetting::Fixed(count) => count.get(),
    }
}

/// Settle the seed before the run request is written, so that every record of
/// the run and any replay hold the same number.
fn standalone_seed(
    setting: SeedSetting,
    entropy: impl FnOnce(&mut [u8]) -> io::Result<()>,
) -> Result<u64, FullHorizonConfigError> {
    match setting {
        SeedSetting::Fixed(seed) => Ok(seed),
        SeedSetting::Random => {
            let mut bytes = [0_u8; 8];
            entropy(&mut bytes).map_err(|error| {
                FullHorizonConfigError::new(format!(
                    "cannot choose a random seed: {error}. Try again or set a fixed seed."
                ))
            })?;
            // Keep 53 bits. JSON readers that store numbers as doubles then
            // hold the seed exactly. A numeric setting can use all 64 bits.
            Ok(u64::from_le_bytes(bytes) >> 11)
        }
    }
}

/// Run the exact committed model without maintaining a second set of defaults.
pub fn committed_full_horizon_config() -> Result<FullHorizonConfig, Box<dyn Error>> {
    if cfg!(feature = "v3-b17-mode-observer") {
        return Err(invalid_provenance("committed settings require a full-output build").into());
    }
    let run = crate::config::committed_run_settings();
    let settings = ManualRunSettings {
        population_size: run.population_size as u64,
        time_steps: run.time_steps as u64,
        seed: run.base_seed,
        supplied_fixed_seed_value: false,
    };
    standalone_config(
        settings,
        standalone_workers(run, std::thread::available_parallelism()?),
        StandaloneSettings::Committed,
    )
}

fn standalone_config(
    settings: ManualRunSettings,
    workers: usize,
    original: StandaloneSettings,
) -> Result<FullHorizonConfig, Box<dyn Error>> {
    let source = option_env!("AMR_V3_COMPILED_SOURCE_COMMIT")
        .filter(|commit| is_lower_hex(commit, 40))
        .ok_or_else(|| invalid_provenance("manual run requires the compiled Git source commit"))?;
    let seed = standalone_seed(settings.seed, |bytes| {
        // The Linux runner and standalone CLI use the OS random source.
        // A fixed seed never opens the device, including during replay.
        std::fs::File::open("/dev/urandom")?.read_exact(bytes)
    })?;

    // Check and run use the same local identity in a run directory. Neither
    // the editable bytes nor the CLI may supply native run ID or output names.
    let directory = std::env::current_dir()?.canonicalize()?;
    let mut run_identity = Sha256::new();
    run_identity.update(b"amr.v3-manual-run-directory.v1\0");
    run_identity.update(source.as_bytes());
    run_identity.update(directory.as_os_str().as_encoded_bytes());
    let digest = run_identity.finalize();
    let run_id = u32::from_be_bytes([digest[0], digest[1], digest[2], digest[3]]) % 1_000_000 + 1;

    let base = crate::config::matched_baseline_inputs().matched_baseline_identity_sha256_hex();
    let (file_seed, cli_seed) = if settings.supplied_fixed_seed_value {
        (
            format!("    \"fixed_seed_value\": {},\n", seed),
            String::new(),
        )
    } else {
        (String::new(), format!("    \"seed\": {},\n", seed))
    };
    let run = format!(
        concat!(
            "  \"run\": {{\n",
            "    \"epoch_start\": 0,\n",
            "{}",
            "    \"output_mode\": \"full\",\n",
            "    \"population_size\": {},\n",
            "{}",
            "    \"time_steps\": {},\n",
            "    \"workers\": {}\n",
            "  }},\n"
        ),
        file_seed, settings.population_size, cli_seed, settings.time_steps, workers,
    );
    let regional = matches!(original, StandaloneSettings::Committed);
    let envelope = native_config_json(source, &base, run_id, 0, (regional, false), &run);
    let mut config = parse_full_horizon_config(envelope.as_bytes())?;
    let consumed = config
        .consumed_run_config
        .as_mut()
        .expect("native JSON parsing records the consumed envelope");
    consumed.manual_inputs = Some(ManualRunInputs {
        settings: original,
        envelope,
        random_seed: settings.seed == SeedSetting::Random,
    });
    Ok(config)
}

pub fn read_full_horizon_config(path: &Path) -> Result<FullHorizonConfig, Box<dyn Error>> {
    if cfg!(feature = "v3-b17-mode-observer") {
        return Err(invalid_provenance("config file modes require a full-output build").into());
    }
    parse_full_horizon_config(&read_run_config_bytes(path)?)
}

fn parse_full_horizon_config(bytes: &[u8]) -> Result<FullHorizonConfig, Box<dyn Error>> {
    let text = std::str::from_utf8(bytes)
        .map_err(|_| FullHorizonConfigError::new("config must be valid UTF-8 JSON"))?;
    let mut document = RunConfigFields::new("document", RunConfigJson(text).parse()?)?;
    document.only(&["schema", "run", "identity", "outputs", "model_inputs"])?;
    document.expect_text("schema", "amr.v3-run-config.v1")?;
    let mut run = document.object("run")?;
    let mut identity = document.object("identity")?;
    let mut outputs = document.object("outputs")?;
    let mut model_inputs = document.object("model_inputs")?;
    run.only(&[
        "population",
        "population_size",
        "passes",
        "time_steps",
        "epoch_start",
        "seed",
        "fixed_seed_value",
        "workers",
        "output_mode",
    ])?;
    identity.only(&["run_id", "repeat_id", "source_commit"])?;
    outputs.only(&["directory", "regional_resistance", "scoped_deaths"])?;
    model_inputs.only(&[
        "base",
        "base_identity_sha256",
        "drug_introduction_day_overrides",
        "numeric_overrides",
    ])?;

    let (population, supplied_population_size) =
        run.integer_with_original_name("population", "population_size")?;
    let (passes, supplied_time_steps) = run.integer_with_original_name("passes", "time_steps")?;
    let epoch_start = run.integer("epoch_start")?;
    let (seed, supplied_fixed_seed_value) =
        run.integer_with_original_name("seed", "fixed_seed_value")?;
    let workers = run.integer("workers")?;
    run.expect_text("output_mode", "full")?;
    if supplied_time_steps && epoch_start != 0 {
        return Err(invalid_provenance("run.time_steps requires run.epoch_start = 0").into());
    }

    let run_id = u32::try_from(identity.integer("run_id")?)
        .map_err(|_| identity.expected("run_id", "an unsigned 32-bit integer"))?;
    let repeat_id = u32::try_from(identity.integer("repeat_id")?)
        .map_err(|_| identity.expected("repeat_id", "an unsigned 32-bit integer"))?;
    let source_commit = identity.text("source_commit")?;
    verify_source_commit(&source_commit, option_env!("AMR_V3_COMPILED_SOURCE_COMMIT"))?;

    outputs.expect_text("directory", ".")?;
    let regional = outputs.boolean("regional_resistance")?;
    let scoped = outputs.boolean("scoped_deaths")?;

    model_inputs.expect_text("base", "built-in")?;
    let base = crate::config::matched_baseline_inputs().matched_baseline_identity_sha256_hex();
    model_inputs.expect_text("base_identity_sha256", &base)?;
    model_inputs
        .object("drug_introduction_day_overrides")?
        .only(&[])?;
    model_inputs.object("numeric_overrides")?.only(&[])?;

    // Project only the accepted file fields into the ordinary CLI validator.
    // Its range, horizon, output and scoped-death checks stay authoritative.
    let artifact = native_artifact_id(run_id, repeat_id);
    let mut args = vec![
        "v3_full_horizon".to_owned(),
        "--population".to_owned(),
        population.to_string(),
        "--passes".to_owned(),
        passes.to_string(),
        "--epoch-start".to_owned(),
        epoch_start.to_string(),
        "--seed".to_owned(),
        seed.to_string(),
        "--workers".to_owned(),
        workers.to_string(),
        "--output-mode".to_owned(),
        "full".to_owned(),
        "--output".to_owned(),
        format!("simulation_summary_{artifact}.csv"),
        "--run-id".to_owned(),
        run_id.to_string(),
        "--repeat-id".to_owned(),
        repeat_id.to_string(),
        "--source-commit".to_owned(),
        source_commit.clone(),
        "--run-config-output".to_owned(),
        effective_run_config_name(&artifact),
        "--run-manifest-output".to_owned(),
        format!("run_manifest_{artifact}.json"),
    ];
    if regional {
        args.extend([
            "--regional-resistance-output".to_owned(),
            format!("regional_resistance_{artifact}.csv"),
        ]);
    }
    if scoped {
        args.extend([
            "--scoped-death-output".to_owned(),
            format!("scoped_deaths_{artifact}.csv"),
            "--scoped-death-source-commit".to_owned(),
            source_commit,
            "--scoped-death-binary-sha256".to_owned(),
            file_sha256(running_executable()?)?.1,
            "--artifact-id".to_owned(),
            artifact,
        ]);
    }
    let mut config = FullHorizonConfig::parse_from(args)?;
    config.consumed_run_config = Some(ConsumedRunConfig {
        bytes: bytes.len(),
        sha256: format!("{:x}", Sha256::digest(bytes)),
        supplied_population_size,
        supplied_time_steps,
        supplied_fixed_seed_value,
        manual_inputs: None,
    });
    Ok(config)
}

#[derive(Debug)]
pub struct FullHorizonPhaseToken {
    phase: &'static str,
    started: Instant,
}

pub struct FullHorizonTelemetry<W: Write> {
    writer: W,
    sequence: u64,
    run_started: Instant,
}

impl<W: Write> FullHorizonTelemetry<W> {
    pub fn new(writer: W) -> Self {
        Self {
            writer,
            sequence: 0,
            run_started: Instant::now(),
        }
    }

    pub fn run_start(&mut self, config: &FullHorizonConfig) -> io::Result<()> {
        self.record(format_args!(
            "event=run_start,status=running,population={},passes={},epoch_start={},trajectory={},seed={},workers={},output_mode={},native_c_kernels_enabled={}",
            config.population,
            config.passes,
            config.epoch_start,
            config.trajectory_label(),
            config.seed,
            config.workers,
            config.output_mode.label(),
            NATIVE_C_KERNELS_ENABLED,
        ))
    }

    fn model_summary(&mut self, report: &GenotypeEpochRunReport) -> io::Result<()> {
        self.record(format_args!(
            "event=model_summary,status=complete,completed_passes={},worker_count={},report_elapsed_seconds={:.9},worker_balance_percent={:.6},mechanism_worker_seconds={:.9},hgt_worker_seconds={:.9},activity_worker_seconds={:.9},progression_worker_seconds={:.9},clinical_worker_seconds={:.9},treatment_worker_seconds={:.9},mortality_worker_seconds={:.9},host_age_transition_worker_seconds={:.9},birth_worker_seconds={:.9},immunodeficiency_worker_seconds={:.9},travel_worker_seconds={:.9},hospitalization_worker_seconds={:.9},acquisition_worker_seconds={:.9},acquisition_infection_generation_worker_seconds={:.9},acquisition_microbiome_generation_worker_seconds={:.9},acquisition_microbiome_evaluation_worker_seconds={:.9},acquisition_genotype_activation_worker_seconds={:.9},acquisition_pair_commit_worker_seconds={:.9},acquisition_infection_application_worker_seconds={:.9},profile_exchange_worker_seconds={:.9},exchange_barrier_worker_seconds={:.9},calibration_worker_seconds={:.9},acquisition_native_full_evaluation_applies={},checksum={}",
            report.completed_passes,
            report.worker_count,
            report.elapsed.as_secs_f64(),
            report.worker_balance_percent(),
            report.mechanism_worker_seconds(),
            report.hgt_worker_seconds(),
            report.activity_worker_seconds(),
            report.progression_worker_seconds(),
            report.clinical_worker_seconds(),
            report.treatment_worker_seconds(),
            report.mortality_worker_seconds(),
            report.host_age_transition_worker_seconds(),
            report.birth_worker_seconds(),
            report.immunodeficiency_worker_seconds(),
            report.travel_worker_seconds(),
            report.hospitalization_worker_seconds(),
            report.acquisition_worker_seconds(),
            report.acquisition_infection_generation_worker_seconds(),
            report.acquisition_microbiome_generation_worker_seconds(),
            report.acquisition_microbiome_evaluation_worker_seconds(),
            report.acquisition_genotype_activation_worker_seconds(),
            report.acquisition_pair_commit_worker_seconds(),
            report.acquisition_infection_application_worker_seconds(),
            report.profile_exchange_worker_seconds(),
            report.exchange_barrier_worker_seconds(),
            report.calibration_worker_seconds(),
            report.acquisition_native_full_evaluation_applies,
            report.checksum,
        ))?;
        // EQ-01 P3: how often the original model's MDR-TB multidrug bonus (G2)
        // and drug-assisted carriage clearance (G1) acted in this run.
        // Telemetry only; outputs and model state are unaffected.
        self.record(format_args!(
            "event=eq01_mechanism_counts,mdr_tb_multidrug_bonus_applications={},drug_assisted_infection_clearances={},drug_assisted_carriage_clearance_draws={},drug_assisted_carriage_clearances={}",
            report.mdr_tb_multidrug_bonus_applications,
            report.drug_assisted_infection_clearances,
            report.drug_assisted_carriage_clearance_draws,
            report.drug_assisted_carriage_clearances,
        ))?;
        if let Some(expected_hazard) = report.acquisition_expected_hazard.as_ref() {
            self.expected_hazard_summary(expected_hazard)?;
            if let Some(gate) = expected_hazard.prevention_gate.as_ref() {
                self.prevention_gate_summary(expected_hazard, gate)?;
            }
        }
        Ok(())
    }

    /// One structured prevention-gate line. Fail-closed: every lifecycle
    /// and cross-instrument equation is asserted before emission, so a
    /// failed invariant can never publish a trustworthy-looking line.
    fn prevention_gate_summary(
        &mut self,
        expected_hazard: &ExpectedHazardReport,
        gate: &crate::engine_v3::acquisition::PreventionGateTelemetry,
    ) -> io::Result<()> {
        let gate_records = gate.total_gate_records();
        assert!(
            gate.conservation_ok(),
            "prevention-gate cell conservation failed"
        );
        assert_eq!(
            gate.total_prevented(),
            expected_hazard.prevented_events,
            "prevention-gate prevented total must equal the report counter"
        );
        assert_eq!(
            gate.total_accepted(),
            expected_hazard.accepted_events,
            "prevention-gate accepted total must equal the report counter"
        );
        assert_eq!(
            gate_records,
            expected_hazard
                .prevented_events
                .wrapping_add(expected_hazard.accepted_events),
            "prevention-gate records must equal prevented plus accepted"
        );
        assert_eq!(
            expected_hazard.generated_events(),
            expected_hazard.active_rejections.wrapping_add(gate_records),
            "prevention-gate lifecycle must close against generated events"
        );
        let bacteria_name = BACTERIA_LIST
            .get(expected_hazard.bacteria)
            .expect("expected-hazard bacterium index must name a configured bacterium");
        let mut line = format!(
            "event=v3_prevention_gate_telemetry,v=1,prevention_law=acq14_per_drug_v1,bacteria_index={},bacteria_name={},cut_step={},gate_records={},lifecycle_conservation=pass",
            expected_hazard.bacteria,
            bacteria_name,
            crate::engine_v3::acquisition::PREVENTION_GATE_CUT_STEP,
            gate_records,
        );
        for (index, cell) in gate.cells.iter().enumerate() {
            let name = crate::engine_v3::acquisition::PREVENTION_GATE_CELL_NAMES[index];
            let list = |values: &[u64]| {
                values
                    .iter()
                    .map(|value| value.to_string())
                    .collect::<Vec<_>>()
                    .join(";")
            };
            line.push_str(&format!(
                ",c{index}_{name}_records={},c{index}_{name}_no_current={},c{index}_{name}_none_base={},c{index}_{name}_all_blocked={},c{index}_{name}_final_qualifying={},c{index}_{name}_prevented={},c{index}_{name}_accepted={},c{index}_{name}_final_qualifying_accepted={},c{index}_{name}_treated_witness={},c{index}_{name}_expected_prevented={:.17e},c{index}_{name}_k_current={},c{index}_{name}_k_base={},c{index}_{name}_k_blocked={},c{index}_{name}_k_final={},c{index}_{name}_drug_current={},c{index}_{name}_drug_base={},c{index}_{name}_drug_blocked={},c{index}_{name}_drug_final={}",
                cell.gate_records,
                cell.no_current,
                cell.current_none_base_qualifying,
                cell.base_qualifying_all_resistance_blocked,
                cell.final_qualifying,
                cell.prevented,
                cell.accepted,
                cell.final_qualifying_accepted,
                cell.treated_witness,
                cell.expected_prevented_probability_sum,
                list(&cell.k_current),
                list(&cell.k_base_qualifying),
                list(&cell.k_resistance_blocked),
                list(&cell.k_final_qualifying),
                list(&cell.drug_current),
                list(&cell.drug_base_qualifying),
                list(&cell.drug_resistance_blocked),
                list(&cell.drug_final_qualifying),
            ));
        }
        self.record(format_args!("{line}"))
    }

    fn expected_hazard_summary(
        &mut self,
        expected_hazard: &ExpectedHazardReport,
    ) -> io::Result<()> {
        let generated_events = expected_hazard.generated_events();
        let classified_events = expected_hazard
            .active_rejections
            .wrapping_add(expected_hazard.prevented_events)
            .wrapping_add(expected_hazard.accepted_events);
        assert_eq!(
            generated_events, classified_events,
            "expected-hazard generated-event conservation failed"
        );
        let bacteria_name = BACTERIA_LIST
            .get(expected_hazard.bacteria)
            .expect("expected-hazard bacterium index must name a configured bacterium");
        self.record(format_args!(
            "event=acquisition_expected_hazard,status=complete,bacteria_index={},bacteria_name={},non_carrier_envelope_visits={},non_carrier_active_blocked={},non_carrier_eligible_visits={},non_carrier_ht_expected={:.17e},non_carrier_ht_variance={:.17e},non_carrier_generated_conditional_variance={:.17e},non_carrier_generated_events={},carrier_envelope_visits={},carrier_active_blocked={},carrier_eligible_visits={},carrier_ht_expected={:.17e},carrier_ht_variance={:.17e},carrier_generated_conditional_variance={:.17e},carrier_generated_events={},carrier_disruption_applicable_visits={},carrier_disruption_positive_visits={},carrier_disruption_capped_visits={},carrier_disruption_log_odds_sum={:.17e},generated_events={},active_rejections={},prevented_events={},accepted_events={},conservation=pass",
            expected_hazard.bacteria,
            bacteria_name,
            expected_hazard.non_carrier.envelope_visits,
            expected_hazard.non_carrier.active_blocked,
            expected_hazard.non_carrier.eligible_visits,
            expected_hazard.non_carrier.horvitz_thompson_expected,
            expected_hazard.non_carrier.horvitz_thompson_variance,
            expected_hazard.non_carrier.generated_conditional_variance,
            expected_hazard.non_carrier.generated_events,
            expected_hazard.carrier.envelope_visits,
            expected_hazard.carrier.active_blocked,
            expected_hazard.carrier.eligible_visits,
            expected_hazard.carrier.horvitz_thompson_expected,
            expected_hazard.carrier.horvitz_thompson_variance,
            expected_hazard.carrier.generated_conditional_variance,
            expected_hazard.carrier.generated_events,
            expected_hazard.carrier.disruption_applicable_visits,
            expected_hazard.carrier.disruption_positive_visits,
            expected_hazard.carrier.disruption_capped_visits,
            expected_hazard.carrier.disruption_log_odds_sum,
            generated_events,
            expected_hazard.active_rejections,
            expected_hazard.prevented_events,
            expected_hazard.accepted_events,
        ))
    }

    pub fn begin(&mut self, phase: &'static str) -> io::Result<FullHorizonPhaseToken> {
        self.record(format_args!(
            "event=phase_begin,status=running,phase={phase}"
        ))?;
        Ok(FullHorizonPhaseToken {
            phase,
            started: Instant::now(),
        })
    }

    pub fn end(&mut self, token: FullHorizonPhaseToken) -> io::Result<Duration> {
        let elapsed = token.started.elapsed();
        self.record(format_args!(
            "event=phase_end,status=complete,phase={},elapsed_seconds={:.9}",
            token.phase,
            elapsed.as_secs_f64(),
        ))?;
        Ok(elapsed)
    }

    pub fn run_end(&mut self, outcome: &FullHorizonOutcome) -> io::Result<()> {
        let elapsed = self.run_started.elapsed();
        let (output_rows, output_bytes, output_sha256, source_resident_bytes) = outcome
            .full_output
            .as_ref()
            .map(|attestation| {
                (
                    attestation.rows,
                    attestation.bytes,
                    attestation.sha256.as_str(),
                    attestation.source_resident_bytes,
                )
            })
            .unwrap_or((0, 0, "none", 0));
        let (regional_rows, regional_columns, regional_bytes, regional_sha256) = outcome
            .regional_resistance_output
            .as_ref()
            .map(|attestation| {
                (
                    attestation.rows,
                    attestation.columns,
                    attestation.bytes,
                    attestation.sha256.as_str(),
                )
            })
            .unwrap_or((0, 0, 0, "none"));
        let (scoped_death_rows, scoped_death_columns, scoped_death_bytes, scoped_death_sha256) =
            outcome
                .scoped_death_output
                .as_ref()
                .map(|attestation| {
                    (
                        attestation.rows,
                        attestation.columns,
                        attestation.bytes,
                        attestation.sha256.as_str(),
                    )
                })
                .unwrap_or((0, 0, 0, "none"));
        self.record(format_args!(
            "event=run_end,status=complete,completed_passes={},alive_people={},unborn_people={},deaths_total={},output_rows={},output_bytes={},output_sha256={},source_resident_bytes={},regional_output_rows={},regional_output_columns={},regional_output_bytes={},regional_output_sha256={},scoped_death_output_rows={},scoped_death_output_columns={},scoped_death_output_bytes={},scoped_death_output_sha256={},elapsed_seconds={:.9}",
            outcome.completed_passes,
            outcome.alive_people,
            outcome.unborn_people,
            outcome.deaths_total,
            output_rows,
            output_bytes,
            output_sha256,
            source_resident_bytes,
            regional_rows,
            regional_columns,
            regional_bytes,
            regional_sha256,
            scoped_death_rows,
            scoped_death_columns,
            scoped_death_bytes,
            scoped_death_sha256,
            elapsed.as_secs_f64(),
        ))
    }

    pub fn run_failed(&mut self) -> io::Result<()> {
        let elapsed = self.run_started.elapsed();
        self.record(format_args!(
            "event=run_end,status=error,elapsed_seconds={:.9}",
            elapsed.as_secs_f64(),
        ))
    }

    pub fn into_inner(self) -> W {
        self.writer
    }

    fn record(&mut self, fields: fmt::Arguments<'_>) -> io::Result<()> {
        writeln!(
            self.writer,
            "amr_v3_full_horizon_phase,schema=amr.v3-full-horizon-phase.v1,sequence={},{}",
            self.sequence, fields
        )?;
        self.writer.flush()?;
        self.sequence = self
            .sequence
            .checked_add(1)
            .expect("full-horizon telemetry sequence overflowed");
        Ok(())
    }
}

#[derive(Debug)]
pub struct FullHorizonOutcome {
    pub completed_passes: usize,
    pub alive_people: usize,
    pub unborn_people: usize,
    pub deaths_total: u64,
    pub coverage: Option<V3FullOutputCoverageAttestation>,
    pub full_output: Option<V3FullOutputAttestation>,
    pub regional_resistance_output: Option<RegionalResistanceOutputAttestation>,
    pub scoped_death_output: Option<ScopedDeathOutputAttestation>,
}

struct OutputReservation {
    final_path: PathBuf,
    staging_path: PathBuf,
    file: Option<File>,
    published: bool,
}

static OUTPUT_RESERVATION_SEQUENCE: AtomicU64 = AtomicU64::new(0);

#[cfg(target_os = "linux")]
fn publish_noclobber(staging_path: &Path, final_path: &Path) -> io::Result<()> {
    let staging = CString::new(staging_path.as_os_str().as_bytes()).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "incomplete output path contains NUL: {}",
                staging_path.display()
            ),
        )
    })?;
    let final_name = CString::new(final_path.as_os_str().as_bytes()).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("final output path contains NUL: {}", final_path.display()),
        )
    })?;
    // SAFETY: both C strings are owned and NUL-terminated for the duration of
    // the call. The paths are siblings, so a successful rename is one atomic
    // same-filesystem publication. RENAME_NOREPLACE preserves a racing final.
    let status = unsafe {
        libc::renameat2(
            libc::AT_FDCWD,
            staging.as_ptr(),
            libc::AT_FDCWD,
            final_name.as_ptr(),
            libc::RENAME_NOREPLACE,
        )
    };
    if status == 0 {
        Ok(())
    } else {
        Err(io::Error::last_os_error())
    }
}

#[cfg(not(target_os = "linux"))]
fn publish_noclobber(staging_path: &Path, final_path: &Path) -> io::Result<()> {
    fs::hard_link(staging_path, final_path)?;
    if let Err(cleanup_error) = fs::remove_file(staging_path) {
        let _ = fs::remove_file(final_path);
        return Err(cleanup_error);
    }
    Ok(())
}

impl OutputReservation {
    fn create(final_path: &Path) -> io::Result<Self> {
        Self::create_with_readback(final_path, false)
    }

    fn create_with_readback(final_path: &Path, readback: bool) -> io::Result<Self> {
        match fs::symlink_metadata(final_path) {
            Ok(_) => {
                return Err(io::Error::new(
                    io::ErrorKind::AlreadyExists,
                    format!(
                        "output destination already exists: {}",
                        final_path.display()
                    ),
                ));
            }
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => return Err(error),
        }

        let file_name = final_path.file_name().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "output destination has no file name: {}",
                    final_path.display()
                ),
            )
        })?;
        for _ in 0..1_024 {
            let sequence = OUTPUT_RESERVATION_SEQUENCE.fetch_add(1, Ordering::Relaxed);
            let mut staging_name = file_name.to_os_string();
            staging_name.push(format!(
                ".amr-v3-{}-{sequence}.incomplete",
                std::process::id()
            ));
            let staging_path = final_path.with_file_name(staging_name);
            match OpenOptions::new()
                .read(readback)
                .write(true)
                .create_new(true)
                .open(&staging_path)
            {
                Ok(file) => {
                    return Ok(Self {
                        final_path: final_path.to_owned(),
                        staging_path,
                        file: Some(file),
                        published: false,
                    });
                }
                Err(error) if error.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(error) => return Err(error),
            }
        }
        Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!(
                "could not reserve a unique incomplete sibling for {}",
                final_path.display()
            ),
        ))
    }

    fn take_file(&mut self) -> File {
        self.file
            .take()
            .expect("unpublished output reservation owns its incomplete file")
    }

    fn publish(&mut self) -> io::Result<()> {
        if self.file.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "output reservation must close its incomplete file before publication",
            ));
        }
        publish_noclobber(&self.staging_path, &self.final_path)?;
        self.published = true;
        Ok(())
    }

    fn staging_path(&self) -> &Path {
        &self.staging_path
    }
}

impl Drop for OutputReservation {
    fn drop(&mut self) {
        if !self.published {
            drop(self.file.take());
            let _ = fs::remove_file(&self.staging_path);
        }
    }
}

trait SyncOutput: Write {
    fn sync_output(&self) -> io::Result<()>;
}

impl SyncOutput for File {
    fn sync_output(&self) -> io::Result<()> {
        self.sync_all()
    }
}

fn write_flush_sync<T, W, F>(output: W, write: F) -> Result<T, Box<dyn Error>>
where
    W: SyncOutput,
    F: FnOnce(&mut BufWriter<W>) -> Result<T, Box<dyn Error>>,
{
    let mut writer = BufWriter::new(output);
    let result = write(&mut writer)?;
    writer.flush()?;
    writer.get_ref().sync_output()?;
    drop(writer);
    Ok(result)
}

fn stage_config_artifact(
    path: &Path,
    bytes: &[u8],
) -> Result<(OutputReservation, File), Box<dyn Error>> {
    let mut output = OutputReservation::create(path)?;
    let file = output.take_file();
    let readback = file.try_clone()?;
    write_flush_sync(file, |writer| {
        writer.write_all(bytes)?;
        Ok(())
    })?;
    Ok((output, readback))
}

fn verify_manual_input_artifact(path: &Path, file: &File, expected: &[u8]) -> io::Result<()> {
    verify_published_file(path, Some(file), expected.len() as u64)?;
    if fs::read(path)?.as_slice() != expected {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "published manual run input differs from its accepted bytes",
        ));
    }
    Ok(())
}

struct ManualInputArtifacts<T> {
    settings: T,
    envelope: T,
}

struct NativeRunPaths {
    config: PathBuf,
    manifest: PathBuf,
    full: PathBuf,
    regional: Option<PathBuf>,
    scoped: Option<PathBuf>,
    manual_inputs: Option<ManualInputArtifacts<PathBuf>>,
}

impl NativeRunPaths {
    fn new(
        config: &FullHorizonConfig,
        request: &NativeRunProvenanceRequest,
        artifact_id: &str,
    ) -> io::Result<Self> {
        let manifest = checked_new_destination(&request.manifest_path)?;
        let root = manifest
            .parent()
            .expect("absolute manifest path has a parent");
        require_output_name(&manifest, root, &format!("run_manifest_{artifact_id}.json"))?;

        let full = checked_new_destination(
            config
                .output_path
                .as_deref()
                .expect("native full run has an output"),
        )?;
        require_output_name(
            &full,
            root,
            &format!("simulation_summary_{artifact_id}.csv"),
        )?;
        let regional = config
            .regional_resistance_output_path
            .as_deref()
            .map(checked_new_destination)
            .transpose()?;
        if let Some(path) = &regional {
            require_output_name(
                path,
                root,
                &format!("regional_resistance_{artifact_id}.csv"),
            )?;
        }
        let scoped = config
            .scoped_death_output_path
            .as_deref()
            .map(checked_new_destination)
            .transpose()?;
        if let Some(path) = &scoped {
            require_output_name(path, root, &format!("scoped_deaths_{artifact_id}.csv"))?;
        }
        let original = config.manual_inputs();
        let config = checked_new_destination(&request.config_path)?;
        if [&manifest, &full]
            .into_iter()
            .chain(regional.iter())
            .chain(scoped.iter())
            .any(|path| path == &config)
        {
            return Err(invalid_provenance(
                "config and output destinations must be distinct",
            ));
        }
        let manual_inputs = if let Some(input) = original {
            Some(ManualInputArtifacts {
                settings: checked_new_destination(
                    &root.join(input.settings.filename(artifact_id)),
                )?,
                envelope: checked_new_destination(&root.join(manual_envelope_name(artifact_id)))?,
            })
        } else {
            None
        };
        Ok(Self {
            config,
            manifest,
            full,
            regional,
            scoped,
            manual_inputs,
        })
    }
}

fn invalid_provenance(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

fn checked_destination(path: &Path) -> io::Result<PathBuf> {
    let name = path
        .file_name()
        .and_then(|name| name.to_str())
        .filter(|name| {
            path.as_os_str()
                .to_str()
                .is_some_and(|text| text.ends_with(name))
        })
        .filter(|name| !name.contains(['\0', '/', '\\', ':']))
        .ok_or_else(|| {
            invalid_provenance(format!(
                "invalid provenance destination: {}",
                path.display()
            ))
        })?;
    let absolute = if path.is_absolute() {
        path.to_owned()
    } else {
        if path.has_root() || matches!(path.components().next(), Some(Component::Prefix(_))) {
            return Err(invalid_provenance(format!(
                "ambiguous destination: {}",
                path.display()
            )));
        }
        std::env::current_dir()?.join(path)
    };
    let mut parent = PathBuf::new();
    for component in absolute
        .parent()
        .ok_or_else(|| {
            invalid_provenance(format!("destination has no parent: {}", path.display()))
        })?
        .components()
    {
        match component {
            Component::ParentDir => {
                return Err(invalid_provenance(format!(
                    "provenance destination contains '..': {}",
                    path.display()
                )));
            }
            Component::CurDir => {}
            _ => {
                parent.push(component.as_os_str());
                if matches!(component, Component::RootDir | Component::Normal(_))
                    && !fs::symlink_metadata(&parent)?.file_type().is_dir()
                {
                    return Err(invalid_provenance(format!(
                        "provenance parent must be a real directory: {}",
                        parent.display()
                    )));
                }
            }
        }
    }
    Ok(parent.join(name))
}

fn checked_new_destination(path: &Path) -> io::Result<PathBuf> {
    let destination = checked_destination(path)?;
    match fs::symlink_metadata(&destination) {
        Ok(_) => Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!(
                "provenance destination already exists: {}",
                destination.display()
            ),
        )),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(destination),
        Err(error) => Err(error),
    }
}

fn require_output_name(path: &Path, root: &Path, name: &str) -> io::Result<()> {
    if path != root.join(name).as_path() {
        return Err(invalid_provenance(format!(
            "expected {name} in the native run output directory, got {}",
            path.display()
        )));
    }
    Ok(())
}

fn verify_source_commit<'a>(requested: &str, compiled: Option<&'a str>) -> io::Result<&'a str> {
    match compiled.filter(|value| !value.is_empty()) {
        None => Err(invalid_provenance(
            "native run provenance requires AMR_SOURCE_COMMIT at build time",
        )),
        Some(commit) if !is_lower_hex(commit, 40) || commit != requested => Err(
            invalid_provenance("--source-commit differs from the compiled source commit"),
        ),
        Some(commit) => Ok(commit),
    }
}

#[cfg(target_os = "linux")]
fn running_executable() -> io::Result<File> {
    // Open the kernel's reference to this executable, even if its launch
    // pathname has since been moved or replaced.
    File::open("/proc/self/exe")
}

#[cfg(not(target_os = "linux"))]
fn running_executable() -> io::Result<File> {
    File::open(std::env::current_exe()?)
}

fn file_sha256(mut file: impl Read) -> io::Result<(u64, String)> {
    let mut digest = Sha256::new();
    let bytes = io::copy(&mut file, &mut digest)?;
    Ok((bytes, format!("{:x}", digest.finalize())))
}

struct NativeRunIdentity<'a> {
    request: &'a NativeRunProvenanceRequest,
    source_commit: &'a str,
    artifact_id: String,
    binary_sha256: String,
    base_identity_sha256: String,
    compiled_program_root_sha256: String,
}

impl<'a> NativeRunIdentity<'a> {
    fn resolve(
        config: &FullHorizonConfig,
        request: &'a NativeRunProvenanceRequest,
    ) -> io::Result<Self> {
        let source_commit = verify_source_commit(
            &request.source_commit,
            option_env!("AMR_V3_COMPILED_SOURCE_COMMIT"),
        )?;
        let (_, binary_sha256) = file_sha256(running_executable()?)?;
        let inputs = crate::config::matched_baseline_inputs();
        let compiled =
            super::genotype_epoch::matched_baseline_compiled_scientific_program_digest_tree();
        if compiled.source_identity_sha256() != inputs.matched_baseline_identity_sha256() {
            return Err(invalid_provenance(
                "compiled program and built-in input identities differ",
            ));
        }
        let identity = Self {
            request,
            source_commit,
            artifact_id: native_artifact_id(config.run_id, request.repeat_id),
            binary_sha256,
            base_identity_sha256: inputs.matched_baseline_identity_sha256_hex(),
            compiled_program_root_sha256: compiled.root_sha256_hex(),
        };
        if let Some(scoped) = &config.scoped_death_output_identity {
            identity.verify_scoped(config.run_id, scoped)?;
        }
        Ok(identity)
    }

    fn receipt_fields(&self, config: &FullHorizonConfig, config_bytes: &str) -> String {
        let effective = file_identity_json(
            config_bytes.len(),
            &format!("{:x}", Sha256::digest(config_bytes.as_bytes())),
        );
        let (accepted_config, effective_config, original_names) = match &config.consumed_run_config
        {
            Some(input) => {
                let name = effective_run_config_name(&self.artifact_id);
                let effective_config = format!(
                    "  \"effective_config\": {{\"file\": {effective}, \"name\": \"{name}\"}},\n"
                );
                let mut settings = Vec::new();
                if input.supplied_fixed_seed_value {
                    settings.push(format!("\"fixed_seed_value\": {}", config.seed));
                }
                if input.supplied_population_size {
                    settings.push(format!("\"population_size\": {}", config.population));
                }
                if input.supplied_time_steps {
                    settings.push(format!("\"time_steps\": {}", config.passes));
                }
                (
                    file_identity_json(input.bytes, &input.sha256),
                    effective_config,
                    format!(
                        "  \"original_run_settings\": {{{}}},\n",
                        settings.join(", ")
                    ),
                )
            }
            None => (effective, String::new(), String::new()),
        };
        let manual_inputs = config.manual_inputs().map_or_else(String::new, |input| {
            let settings = input.settings.filename(&self.artifact_id);
            let envelope = manual_envelope_name(&self.artifact_id);
            let settings_file = file_identity_json(
                input.settings.bytes().len(),
                &format!("{:x}", Sha256::digest(input.settings.bytes())),
            );
            format!(
                concat!(
                    "  \"editable_settings\": {{\"file\": {settings_file}, \"name\": \"{settings}\"}},\n",
                    "  \"native_config\": {{\"file\": {accepted_config}, \"name\": \"{envelope}\"}},\n"
                ),
                settings_file = settings_file,
                settings = settings,
                accepted_config = accepted_config,
                envelope = envelope,
            )
        });
        format!(
            concat!(
                "  \"binary_sha256\": \"{}\",\n",
                "  \"config\": {},\n",
                "{}",
                "{}",
                "  \"identity\": {{\"artifact_id\": \"{}\", \"repeat_id\": {}, \"run_id\": {}}},\n",
                "  \"model_inputs\": {{\n",
                "    \"base\": \"built-in\",\n",
                "    \"base_identity_sha256\": \"{}\",\n",
                "    \"compiled_program_root_sha256\": \"{}\",\n",
                "    \"drug_introduction_day_overrides\": {{}},\n",
                "    \"numeric_overrides\": {{}},\n",
                "    \"resolved_identity_sha256\": \"{}\"\n",
                "  }},\n",
                "{}"
            ),
            self.binary_sha256,
            accepted_config,
            effective_config,
            manual_inputs,
            self.artifact_id,
            self.request.repeat_id,
            config.run_id,
            self.base_identity_sha256,
            self.compiled_program_root_sha256,
            self.base_identity_sha256,
            original_names,
        )
    }

    fn verify_scoped(&self, run_id: u32, output: &ScopedDeathOutputIdentity) -> io::Result<()> {
        if output.source_commit != self.source_commit
            || output.binary_sha256 != self.binary_sha256
            || output.artifact_id != self.artifact_id
            || output.run_id != run_id
            || output.repeat_id != self.request.repeat_id
        {
            return Err(invalid_provenance(
                "scoped-death output identity differs from native run provenance",
            ));
        }
        Ok(())
    }

    fn config_bytes(&self, config: &FullHorizonConfig) -> String {
        native_config_json(
            self.source_commit,
            &self.base_identity_sha256,
            config.run_id,
            self.request.repeat_id,
            (
                config.regional_resistance_output_path.is_some(),
                config.scoped_death_output_path.is_some(),
            ),
            &run_json(config),
        )
    }
}

fn native_config_json(
    source_commit: &str,
    base_identity_sha256: &str,
    run_id: u32,
    repeat_id: u32,
    (regional, scoped): (bool, bool),
    run_json: &str,
) -> String {
    // Fixed schema and key order match the consumer's sorted, indented JSON.
    // Only validated hex, fixed ASCII labels and parsed numbers enter strings.
    format!(
        concat!(
            "{{\n",
            "  \"identity\": {{\n",
            "    \"repeat_id\": {},\n",
            "    \"run_id\": {},\n",
            "    \"source_commit\": \"{}\"\n",
            "  }},\n",
            "  \"model_inputs\": {{\n",
            "    \"base\": \"built-in\",\n",
            "    \"base_identity_sha256\": \"{}\",\n",
            "    \"drug_introduction_day_overrides\": {{}},\n",
            "    \"numeric_overrides\": {{}}\n",
            "  }},\n",
            "  \"outputs\": {{\n",
            "    \"directory\": \".\",\n",
            "    \"regional_resistance\": {},\n",
            "    \"scoped_deaths\": {}\n",
            "  }},\n",
            "{}",
            "  \"schema\": \"amr.v3-run-config.v1\"\n",
            "}}\n"
        ),
        repeat_id, run_id, source_commit, base_identity_sha256, regional, scoped, run_json,
    )
}

fn run_json(config: &FullHorizonConfig) -> String {
    format!(
        concat!(
            "  \"run\": {{\n",
            "    \"epoch_start\": {},\n",
            "    \"output_mode\": \"{}\",\n",
            "    \"passes\": {},\n",
            "    \"population\": {},\n",
            "    \"seed\": {},\n",
            "    \"workers\": {}\n",
            "  }},\n"
        ),
        config.epoch_start,
        config.output_mode.label(),
        config.passes,
        config.population,
        config.seed,
        config.workers,
    )
}

fn file_identity_json(bytes: usize, sha256: &str) -> String {
    format!("{{\"bytes\": {bytes}, \"sha256\": \"{sha256}\"}}")
}

// These development switches can change the assignment of random draws,
// invalidate a replay checksum or remove mandatory Full output fields.
// A saved configuration cannot describe those runs. Check before staging
// files and use the same decision for preview and execution.
fn check_replay_environment(config: &FullHorizonConfig) -> Result<(), Box<dyn Error>> {
    if config.native_run_provenance.is_none() {
        return Ok(());
    }
    for (name, _) in std::env::vars_os() {
        let Some(key) = name.to_str() else {
            continue;
        };
        if matches!(
            key,
            "AMR_V3_HGT_DONOR_FRONTIER"
                | "AMR_V3_HGT_DONOR_INDEX"
                | "AMR_V3_COLLECT_ACTIVITY_SUMMARY"
                | "AMR_V3_COLLECT_CONTEXTUAL_RESISTANCE_SUMMARY"
                | "AMR_V3_COLLECT_CURRENT_STATE_SUMMARY"
                | "AMR_V3_COLLECT_GENOTYPE_DETAIL_SUMMARY"
                | "AMR_V3_COLLECT_INFECTION_CONTEXT_SUMMARY"
                | "AMR_V3_COLLECT_TESTING_SUMMARY"
                | "AMR_V3_PERSIST_RESISTANCE_SUMMARY"
                | "AMR_V3_PERSIST_CONTEXTUAL_RESISTANCE_SUMMARY"
                | "AMR_V3_PERSIST_CURRENT_STATE_SUMMARY"
                | "AMR_V3_PERSIST_GENOTYPE_DETAIL_SUMMARY"
                | "AMR_V3_PERSIST_INFECTION_CONTEXT_SUMMARY"
                | "AMR_V3_PERSIST_TESTING_SUMMARY"
                | "AMR_V3_ACQUISITION_DECOMPOSITION"
                | "AMR_V3_ACQUISITION_CANONICAL_GROUP_SNAPSHOT"
                | "AMR_V3_ACQUISITION_NATIVE_TRAVERSAL_AVX512"
                | "AMR_V3_ACQUISITION_QUAD_TRAVERSAL_AVX512"
                | "AMR_V3_ACQUISITION_NATIVE_POSTPROCESS_AVX512"
                | "AMR_V3_ACQUISITION_NATIVE_FULL_EVALUATION"
                | "AMR_V3_ACQUISITION_CLEARANCE_LOWER_BOUND"
                | "AMR_V3_ACQUISITION_DIAGNOSTIC_CHECKSUM"
        ) {
            return Err(invalid_provenance(format!(
                "Unset {key} before running. The saved configuration cannot reproduce this engine override."
            )).into());
        }
    }
    Ok(())
}

pub fn check_full_horizon_config(config: &FullHorizonConfig) -> Result<String, Box<dyn Error>> {
    check_replay_environment(config)?;
    config.check_worker_capacity(std::thread::available_parallelism()?)?;
    let request = config
        .native_run_provenance
        .as_ref()
        .filter(|_| config.consumed_run_config.is_some())
        .ok_or_else(|| invalid_provenance("config check requires a parsed native config file"))?;
    let identity = NativeRunIdentity::resolve(config, request)?;
    let paths = NativeRunPaths::new(config, request, &identity.artifact_id)?;
    let planned_outputs = std::iter::once(&paths.full)
        .chain(paths.regional.iter())
        .chain(paths.scoped.iter())
        .chain(std::iter::once(&paths.manifest))
        .chain(
            paths
                .manual_inputs
                .iter()
                .flat_map(|inputs| [&inputs.settings, &inputs.envelope]),
        )
        .map(|path| {
            // NativeRunPaths admits only the fixed names derived from the run
            // identity, so these basenames need no JSON escaping.
            let name = path
                .file_name()
                .and_then(|name| name.to_str())
                .expect("native output has a validated filename");
            format!("\"{name}\"")
        })
        .collect::<Vec<_>>()
        .join(", ");
    Ok(format!(
        concat!(
            "{{\n",
            "{}",
            "  \"planned_outputs\": [{}],\n",
            "{}",
            "  \"schema\": \"amr.v3-run-config-check.v1\",\n",
            "  \"source_commit\": \"{}\",\n",
            "  \"trajectory\": \"{}\"\n",
            "}}\n"
        ),
        identity.receipt_fields(config, &identity.config_bytes(config)),
        planned_outputs,
        run_json(config),
        identity.source_commit,
        config.trajectory_label(),
    ))
}

struct NativeRunProvenance<'a> {
    paths: NativeRunPaths,
    identity: NativeRunIdentity<'a>,
    config_bytes: String,
    config_file: File,
    manual_inputs: Option<ManualInputArtifacts<File>>,
    manifest: OutputReservation,
    full_file: Option<File>,
    regional_file: Option<File>,
}

impl<'a> NativeRunProvenance<'a> {
    fn prepare(
        config: &FullHorizonConfig,
        request: &'a NativeRunProvenanceRequest,
    ) -> Result<Self, Box<dyn Error>> {
        let identity = NativeRunIdentity::resolve(config, request)?;
        let paths = NativeRunPaths::new(config, request, &identity.artifact_id)?;
        let manifest = OutputReservation::create(&paths.manifest)?;
        let config_bytes = identity.config_bytes(config);
        let (mut config_output, config_file) =
            stage_config_artifact(&paths.config, config_bytes.as_bytes())?;
        let manual_inputs = if let Some((paths, input)) =
            paths.manual_inputs.as_ref().zip(config.manual_inputs())
        {
            let (mut settings_output, settings) =
                stage_config_artifact(&paths.settings, input.settings.bytes())?;
            let (mut envelope_output, envelope) =
                stage_config_artifact(&paths.envelope, input.envelope.as_bytes())?;
            settings_output.publish()?;
            envelope_output.publish()?;
            Some(ManualInputArtifacts { settings, envelope })
        } else {
            None
        };
        config_output.publish()?;
        #[cfg(target_os = "linux")]
        sync_output_directory(&paths.config)?;
        Ok(Self {
            paths,
            identity,
            config_bytes,
            config_file,
            manual_inputs,
            manifest,
            full_file: None,
            regional_file: None,
        })
    }

    fn stage_manifest(
        &mut self,
        config: &FullHorizonConfig,
        outcome: &FullHorizonOutcome,
        scoped_file: Option<&File>,
    ) -> Result<(), Box<dyn Error>> {
        let bytes = self.manifest_bytes(config, outcome, scoped_file)?;
        #[cfg(target_os = "linux")]
        sync_output_directory(&self.paths.manifest)?;
        write_flush_sync(self.manifest.take_file(), |writer| {
            writer.write_all(bytes.as_bytes())?;
            Ok(())
        })
    }

    fn manifest_bytes(
        &self,
        config: &FullHorizonConfig,
        outcome: &FullHorizonOutcome,
        scoped_file: Option<&File>,
    ) -> io::Result<String> {
        if outcome.completed_passes != config.passes {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "native run did not complete every requested pass",
            ));
        }
        let identity = &self.identity;
        let full = outcome.full_output.as_ref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "missing full output attestation",
            )
        })?;
        if full.run_id != config.run_id || full.rows == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "full output attestation differs from the run",
            ));
        }
        let full = csv_descriptor(
            &self.paths.full,
            self.full_file.as_ref(),
            full.rows,
            full.columns,
            full.bytes,
            &full.sha256,
        )?;
        let regional = if let Some(path) = &self.paths.regional {
            let observed = outcome.regional_resistance_output.as_ref().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "missing regional output attestation",
                )
            })?;
            csv_descriptor(
                path,
                self.regional_file.as_ref(),
                observed.rows,
                observed.columns,
                observed.bytes,
                &observed.sha256,
            )?
        } else {
            // Full mode still attests its private regional spill when the
            // companion is disabled. It is never reported as a published file.
            "null".into()
        };
        let scoped = match (&self.paths.scoped, &outcome.scoped_death_output) {
            (Some(path), Some(observed)) => {
                identity.verify_scoped(config.run_id, &observed.identity)?;
                csv_descriptor(
                    path,
                    scoped_file,
                    observed.rows,
                    observed.columns,
                    observed.bytes,
                    &observed.sha256,
                )?
            }
            (None, None) => "null".into(),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "scoped-death output differs from the planned output",
                ))
            }
        };
        verify_published_file(
            &self.paths.config,
            Some(&self.config_file),
            self.config_bytes
                .len()
                .try_into()
                .expect("config length fits u64"),
        )?;
        if fs::read(&self.paths.config)?.as_slice() != self.config_bytes.as_bytes() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "published native run config differs from its original bytes",
            ));
        }
        if let Some(input) = config.manual_inputs() {
            let paths = self
                .paths
                .manual_inputs
                .as_ref()
                .ok_or_else(|| invalid_provenance("missing manual run input paths"))?;
            let files = self
                .manual_inputs
                .as_ref()
                .ok_or_else(|| invalid_provenance("missing manual run input artifact handles"))?;
            verify_manual_input_artifact(&paths.settings, &files.settings, input.settings.bytes())?;
            verify_manual_input_artifact(
                &paths.envelope,
                &files.envelope,
                input.envelope.as_bytes(),
            )?;
        }
        Ok(format!(
            concat!(
                "{{\n",
                "{}",
                "  \"outcome\": {{\"completed_passes\": {}}},\n",
                "  \"outputs\": {{\"full\": {}, \"regional_resistance\": {}, \"scoped_deaths\": {}}},\n",
                "{}",
                "  \"schema\": \"amr.v3-run-manifest.v1\",\n",
                "  \"source_commit\": \"{}\",\n",
                "  \"trajectory\": \"{}\"\n",
                "}}\n"
            ),
            identity.receipt_fields(config, &self.config_bytes),
            outcome.completed_passes,
            full,
            regional,
            scoped,
            run_json(config),
            identity.source_commit,
            config.trajectory_label(),
        ))
    }
}

#[cfg(target_os = "linux")]
fn sync_output_directory(path: &Path) -> io::Result<()> {
    let path = checked_destination(path)?;
    File::open(path.parent().expect("validated output parent"))?.sync_all()
}

fn verify_published_file<'a>(
    path: &Path,
    opened: Option<&'a File>,
    bytes: u64,
) -> io::Result<&'a File> {
    let opened = opened.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "missing published output handle",
        )
    })?;
    let expected = opened.metadata()?;
    let actual = fs::symlink_metadata(checked_destination(path)?)?;
    if !actual.is_file()
        || actual.len() != bytes
        || expected.len() != bytes
        || !same_file(&actual, &expected)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "published output differs from the writer's file: {}",
                path.display()
            ),
        ));
    }
    Ok(opened)
}

#[cfg(target_os = "linux")]
fn same_file(actual: &fs::Metadata, expected: &fs::Metadata) -> bool {
    actual.dev() == expected.dev() && actual.ino() == expected.ino()
}

#[cfg(not(target_os = "linux"))]
fn same_file(actual: &fs::Metadata, expected: &fs::Metadata) -> bool {
    matches!((actual.modified(), expected.modified()), (Ok(actual), Ok(expected)) if actual == expected)
}

fn csv_descriptor(
    path: &Path,
    opened: Option<&File>,
    rows: usize,
    columns: usize,
    bytes: u64,
    sha256: &str,
) -> io::Result<String> {
    if bytes == 0 || columns == 0 || !is_lower_hex(sha256, 64) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid output or writer attestation: {}", path.display()),
        ));
    }
    let opened = verify_published_file(path, opened, bytes)?;
    // The synchronized writer is finished. Read the same open file rather
    // than reopening its name, which could now refer to different content.
    let mut readback = opened;
    readback.rewind()?;
    let (observed_bytes, observed_sha256) = file_sha256(readback)?;
    if observed_bytes != bytes || observed_sha256 != sha256 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "published CSV bytes differ from the writer's attestation: {}",
                path.display()
            ),
        ));
    }
    verify_published_file(path, Some(opened), bytes)?;
    let name = path
        .file_name()
        .and_then(|name| name.to_str())
        .expect("validated native output name");
    Ok(format!(
        "{{\"name\":\"{name}\",\"rows\":{rows},\"columns\":{columns},\"bytes\":{bytes},\"sha256\":\"{sha256}\"}}"
    ))
}

pub fn execute_full_horizon<W: Write>(
    config: &FullHorizonConfig,
    telemetry: &mut FullHorizonTelemetry<W>,
) -> Result<FullHorizonOutcome, Box<dyn Error>> {
    execute_with_journeys(config, telemetry, None)
}

/// A separate, optional observation file. It never participates in model decisions
/// or changes the configuration or schema of the two ordinary output files.
pub fn execute_with_journeys<W: Write>(
    config: &FullHorizonConfig,
    telemetry: &mut FullHorizonTelemetry<W>,
    journeys: Option<&super::genotype_epoch::journeys::JourneyRequest>,
) -> Result<FullHorizonOutcome, Box<dyn Error>> {
    let selection = journeys
        .map(|j| j.selection(config.model_run_config()))
        .transpose()?;
    check_replay_environment(config)?;
    config.check_worker_capacity(std::thread::available_parallelism()?)?;
    // Refuse a table that cannot be numbered or addressed before writing any file.
    // Rounding up gives the largest share. Previews do not need this run guard.
    check_worker_storage(config.population.div_ceil(config.workers))
        .map_err(FullHorizonConfigError::new)?;
    let mut native_provenance = config
        .native_run_provenance
        .as_ref()
        .map(|request| NativeRunProvenance::prepare(config, request))
        .transpose()?;
    telemetry.run_start(config)?;
    let full_output_path = native_provenance
        .as_ref()
        .map(|provenance| provenance.paths.full.as_path())
        .or(config.output_path.as_deref());
    let regional_output_path = native_provenance
        .as_ref()
        .and_then(|provenance| provenance.paths.regional.as_deref())
        .or(config.regional_resistance_output_path.as_deref());
    let scoped_output_path = native_provenance
        .as_ref()
        .and_then(|provenance| provenance.paths.scoped.as_deref())
        .or(config.scoped_death_output_path.as_deref());

    // Reserve an explicitly incomplete sibling before allocating the model so
    // an existing final destination fails immediately while the final name
    // remains absent until successful publication.
    let output_reservation = telemetry.begin("output_reservation")?;
    let mut journey_file = if let Some(j) = journeys {
        for other in [full_output_path, regional_output_path, scoped_output_path] {
            require_separate_outputs(
                Some(&j.path),
                other,
                "journey output must have a separate path",
            )?;
        }
        #[cfg(feature = "v3-b17-mode-observer")]
        require_separate_outputs(
            Some(&j.path),
            config.b17_mode_output_path.as_deref(),
            "journey and B17 outputs must have separate paths",
        )?;
        Some(OutputReservation::create(&j.path)?)
    } else {
        None
    };
    let readback = native_provenance.is_some();
    let reserve_published_csv =
        |path: &Path| OutputReservation::create_with_readback(path, readback);
    let mut output_reservation_guard = match config.output_mode {
        FullHorizonOutputMode::StateOnly => None,
        FullHorizonOutputMode::Full => {
            let output_path =
                full_output_path.expect("validated Full configuration has an output path");
            Some(reserve_published_csv(output_path)?)
        }
    };
    let mut regional_resistance_output_reservation_guard = regional_output_path
        .map(reserve_published_csv)
        .transpose()?;
    // The same exact observation stream supplies the main file and an optional
    // companion. An internal reservation is never published and its guard
    // removes the spill on success, failure or unwind.
    let mut regional_spill_guard = if config.output_mode == FullHorizonOutputMode::Full
        && regional_resistance_output_reservation_guard.is_none()
    {
        let output = full_output_path.expect("Full output path");
        let mut name = output
            .file_name()
            .expect("validated file name")
            .to_os_string();
        name.push(".schema6-regional-spill");
        Some(OutputReservation::create(&output.with_file_name(name))?)
    } else {
        None
    };
    let mut scoped_death_output_reservation_guard =
        scoped_output_path.map(reserve_published_csv).transpose()?;
    #[cfg(feature = "v3-b17-mode-observer")]
    let mut b17_mode_output_reservation_guard = config
        .b17_mode_output_path
        .as_deref()
        .map(OutputReservation::create)
        .transpose()?;
    telemetry.end(output_reservation)?;

    let initialization = telemetry.begin("runtime_initialization")?;
    let inputs = crate::config::matched_baseline_inputs();
    let mut runtime = match config.output_mode {
        FullHorizonOutputMode::StateOnly => {
            GenotypeEpochRuntime::new_with_matched_baseline_inputs(config.runtime_config(), inputs)
        }
        FullHorizonOutputMode::Full => GenotypeEpochRuntime::new_with_matched_baseline_full_output(
            config.runtime_config(),
            inputs,
        ),
    };
    if let Some(reservation) = regional_resistance_output_reservation_guard
        .as_mut()
        .or(regional_spill_guard.as_mut())
    {
        let file = reservation.take_file();
        if let Some(provenance) = native_provenance.as_mut() {
            if provenance.paths.regional.is_some() {
                provenance.regional_file = Some(file.try_clone()?);
            }
        }
        runtime.enable_regional_resistance_output(file, config.run_id);
    }
    let scoped_death_sync_file =
        if let Some(reservation) = scoped_death_output_reservation_guard.as_mut() {
            let file = reservation.take_file();
            let sync_file = file.try_clone()?;
            runtime
                .enable_scoped_death_output(
                    file,
                    config
                        .scoped_death_output_identity
                        .clone()
                        .expect("validated scoped-death output has identity"),
                )
                .map_err(|error| io::Error::new(io::ErrorKind::InvalidInput, error))?;
            Some(sync_file)
        } else {
            None
        };
    #[cfg(feature = "v3-b17-mode-observer")]
    if config.b17_mode_output_path.is_some() {
        runtime.enable_b17_mode_observer();
    }
    telemetry.end(initialization)?;

    let model = telemetry.begin("model")?;
    let (report, mut runtime) = runtime.run_terminal_observed(config.model_run_config(), selection);
    let regional_resistance_output = runtime
        .finish_regional_resistance_output()
        .map_err(|error| io::Error::new(io::ErrorKind::Other, error))?;
    let scoped_death_output = runtime
        .finish_scoped_death_output()
        .map_err(|error| io::Error::new(io::ErrorKind::Other, error))?;
    telemetry.end(model)?;
    telemetry.model_summary(&report)?;
    #[cfg(feature = "r8-05-formulary-telemetry")]
    if let Some(formulary) = formulary_telemetry_snapshot() {
        eprintln!(
            "AMR_R8_05_FORMULARY_TELEMETRY={{\"schema\":\"amr.r8-05-formulary-telemetry.v1\",\"strata\":[\"0\",\"1\",\"2\",\"3\",\"4\",\"5_plus\"],\"routine_exposures\":{:?},\"accepted_draws\":{:?},\"old_law_accepted_draws\":{:?},\"selection_reached\":{:?},\"no_viable_candidate\":{:?},\"successful_course_actions\":{:?},\"started_actions\":{:?},\"refreshed_actions\":{:?},\"at_capacity\":{:?},\"forced_action_suppressed\":{:?},\"successful_forced_failure_replacements\":{},\"forced_failure_no_second_line\":{},\"successful_forced_restarts\":{}}}",
            formulary.routine_exposures,
            formulary.accepted_draws,
            formulary.old_law_accepted_draws,
            formulary.selection_reached,
            formulary.no_viable_candidate,
            formulary.successful_course_actions,
            formulary.started_actions,
            formulary.refreshed_actions,
            formulary.at_capacity,
            formulary.forced_action_suppressed,
            report.treatment_failure_switches,
            report.treatment_no_second_line,
            report.treatment_restarts,
        );
    }
    #[cfg(feature = "r8-23-eligibility-telemetry")]
    eprintln!(
        "AMR_R8_23_ELIGIBILITY_TELEMETRY={}",
        uti_eligibility_telemetry_json()
    );
    #[cfg(feature = "prophylaxis-pool-telemetry")]
    {
        let path = std::env::var_os("AMR_PROPHYLAXIS_POOL_TELEMETRY_PATH").ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "prophylaxis-pool-telemetry requires AMR_PROPHYLAXIS_POOL_TELEMETRY_PATH",
            )
        })?;
        write_prophylaxis_pool_telemetry(Path::new(&path))?;
        eprintln!(
            "AMR_PROPHYLAXIS_POOL_TELEMETRY_PATH={}",
            Path::new(&path).display()
        );
    }

    let runtime_release = telemetry.begin("runtime_release")?;
    drop(runtime);
    telemetry.end(runtime_release)?;

    let output_validation = telemetry.begin("output_validation")?;
    let (artifact, coverage) = match config.output_mode {
        FullHorizonOutputMode::StateOnly => {
            let retained_rows = [
                report.daily_summaries.len(),
                report.activity_summaries.len(),
                report.testing_summaries.len(),
                report.infection_context_summaries.len(),
                report.current_state_summaries.len(),
                report.resistance_summaries.len(),
                report.genotype_detail_summaries.len(),
            ];
            if retained_rows.iter().any(|&rows| rows != 0) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("state-only run unexpectedly retained output rows: {retained_rows:?}"),
                )
                .into());
            }
            (None, None)
        }
        FullHorizonOutputMode::Full => {
            let artifact = V3FullOutputArtifact::new(
                V3FullOutputIdentity::baseline(config.run_id)?,
                (&report).into(),
            )?;
            let expectation = V3FullOutputCoverageExpectation::new(
                config.passes,
                config.epoch_start,
                1,
                u64::try_from(config.population)?,
            )?;
            let coverage = artifact.validate_coverage(expectation)?;
            (Some(artifact), Some(coverage))
        }
    };
    telemetry.end(output_validation)?;

    let output_write = telemetry.begin("output_write")?;
    let full_output = match artifact {
        None => None,
        Some(artifact) => {
            let reservation = output_reservation_guard
                .as_mut()
                .expect("Full mode reserved an output file");
            let file = reservation.take_file();
            if let Some(provenance) = native_provenance.as_mut() {
                provenance.full_file = Some(file.try_clone()?);
            }
            let spill = regional_resistance_output_reservation_guard
                .as_ref()
                .or(regional_spill_guard.as_ref())
                .expect("Full mode requires a regional observation spill");
            let spill_reader = BufReader::new(File::open(spill.staging_path())?);
            let regional = regional_resistance_output.as_ref().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "Full regional observations are unavailable",
                )
            })?;
            let attestation = write_flush_sync(file, |writer| {
                Ok(artifact.write_compatible_csv_with_budget(
                    writer,
                    spill_reader,
                    regional,
                    config.workers,
                )?)
            })?;
            Some(attestation)
        }
    };
    if let Some(reservation) = output_reservation_guard.as_mut() {
        reservation.publish()?;
    }
    if let Some(sync_file) = native_provenance
        .as_ref()
        .and_then(|provenance| provenance.regional_file.as_ref())
    {
        sync_file.sync_all()?;
    }
    if let Some(reservation) = regional_resistance_output_reservation_guard.as_mut() {
        reservation.publish()?;
    }
    if let Some(sync_file) = scoped_death_sync_file.as_ref() {
        sync_file.sync_all()?;
    }
    if let Some(reservation) = scoped_death_output_reservation_guard.as_mut() {
        reservation.publish()?;
    }
    #[cfg(feature = "v3-b17-mode-observer")]
    if let Some(reservation) = b17_mode_output_reservation_guard.as_mut() {
        let observer = report.b17_mode_observer.as_ref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "requested B17 mode output is missing its observer report",
            )
        })?;
        let identity = B17ModeRunIdentity {
            population: config.population,
            passes: config.passes,
            epoch_start: config.epoch_start,
            seed: config.seed,
            workers: config.workers,
            end_alive_people: report.alive_people,
            end_unborn_people: report.unborn_people,
            end_deaths_total: report.deaths_total,
            model_checksum: report.checksum,
        };
        let file = reservation.take_file();
        write_flush_sync(file, |writer| {
            observer.write_tsv(writer, identity)?;
            Ok(())
        })?;
        reservation.publish()?;
    }
    if let (Some(reservation), Some(selection)) = (&mut journey_file, selection) {
        write_flush_sync(reservation.take_file(), |writer| {
            super::genotype_epoch::journeys::export(&report, selection, config.run_id, writer)?;
            Ok(())
        })?;
        reservation.publish()?;
    }
    telemetry.end(output_write)?;

    let outcome = FullHorizonOutcome {
        completed_passes: report.completed_passes,
        alive_people: report.alive_people,
        unborn_people: report.unborn_people,
        deaths_total: report.deaths_total,
        coverage,
        full_output,
        regional_resistance_output,
        scoped_death_output,
    };

    let report_release = telemetry.begin("report_release")?;
    drop(report);
    telemetry.end(report_release)?;
    if let Some(provenance) = native_provenance.as_mut() {
        provenance.stage_manifest(config, &outcome, scoped_death_sync_file.as_ref())?;
        publish_manifest_and_report(&mut provenance.manifest, telemetry, &outcome)?;
    } else {
        telemetry.run_end(&outcome)?;
    }
    Ok(outcome)
}

fn publish_manifest_and_report<W: Write>(
    manifest: &mut OutputReservation,
    telemetry: &mut FullHorizonTelemetry<W>,
    outcome: &FullHorizonOutcome,
) -> io::Result<()> {
    checked_new_destination(&manifest.final_path)?;
    manifest.publish()?;
    // The final manifest commits the run. A disconnected progress reader
    // after this point must not turn a committed result into a failed retry.
    let _ = telemetry.run_end(outcome);
    Ok(())
}

pub fn help_requested(args: &[OsString]) -> bool {
    args.len() == 2 && matches!(args[1].to_str(), Some("-h" | "--help"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine_v3::GenotypeEpochInitialization;

    #[test]
    fn random_seed_keeps_53_bits_and_never_replaces_failed_entropy() {
        let draw = |source: io::Result<u64>| {
            standalone_seed(SeedSetting::Random, |bytes| {
                bytes.copy_from_slice(&source?.to_le_bytes());
                Ok(())
            })
        };
        assert_eq!(draw(Ok(0x0123_4567_89ab_cdef)), Ok(0x2468_acf1_3579));
        // The largest draw is the largest safe integer in JavaScript.
        assert_eq!(draw(Ok(u64::MAX)), Ok(9_007_199_254_740_991));
        let error = draw(Err(io::Error::other("entropy unavailable"))).unwrap_err();
        assert!(error.to_string().contains("random seed"), "{error}");

        for seed in [0, 17, u64::MAX] {
            let fixed = standalone_seed(SeedSetting::Fixed(seed), |_| panic!("unused"));
            assert_eq!(fixed, Ok(seed));
        }

        // The keyword belongs to the committed file. A saved run needs its number.
        let saved = concat!(
            r#"{"schema":"amr.v3-run-config.v1","identity":{},"outputs":{},"model_inputs":{},"#,
            r#""run":{"population":8,"passes":2,"epoch_start":0,"seed":"random"}}"#
        );
        assert_eq!(
            parse_full_horizon_config(saved.as_bytes())
                .unwrap_err()
                .to_string(),
            "config run.seed must be an unsigned integer"
        );
    }

    #[test]
    fn manual_fixed_seed_uses_at_most_one_seed_source() {
        let legacy = br#"{"population_size":1024,"time_steps":2}"#;
        let flat =
            br#"{"population_size":1024,"time_steps":2,"fixed_seed_value":18446744073709551615}"#;

        let explicit =
            parse_manual_run_settings(legacy, Some(OsString::from("17")), SeedSetting::Random)
                .unwrap();
        assert_eq!(explicit.seed, SeedSetting::Fixed(17));
        assert!(!explicit.supplied_fixed_seed_value);

        let named = parse_manual_run_settings(flat, None, SeedSetting::Random).unwrap();
        assert_eq!(named.population_size, 1024);
        assert_eq!(named.time_steps, 2);
        assert_eq!(named.seed, SeedSetting::Fixed(u64::MAX));
        assert!(named.supplied_fixed_seed_value);

        // Without a seed of its own, a request follows the committed setting.
        for committed in [SeedSetting::Random, SeedSetting::Fixed(0)] {
            let unset = parse_manual_run_settings(legacy, None, committed).unwrap();
            assert_eq!(unset.seed, committed);
            assert!(!unset.supplied_fixed_seed_value);
        }
        let conflict = parse_manual_run_settings(
            flat,
            Some(OsString::from(u64::MAX.to_string())),
            SeedSetting::Random,
        )
        .err()
        .unwrap();
        assert!(conflict.to_string().contains("conflicting seed inputs"));
    }

    #[test]
    fn manual_fixed_seed_rejects_wrong_types_and_aliases() {
        for seed in [
            r#""fixed_seed_value":false"#,
            r#""fixed_seed_value":"17""#,
            r#""fixed_seed_value":"random""#,
            r#""fixed_seed_value":null"#,
            r#""fixed_seed_value":-1"#,
            r#""fixed_seed_value":1.5"#,
            r#""fixed_seed_value":18446744073709551616"#,
            r#""fixed_seed_value":17,"fixed_seed_value":17"#,
            r#""fixed_seed_value":17,"fixed\u005fseed_value":17"#,
            r#""use_fixed_seed":true"#,
            r#""fixed_seed":17"#,
            r#""rng_seed":17"#,
            r#""AMR_RNG_SEED":17"#,
        ] {
            let raw = format!(r#"{{"population_size":1024,"time_steps":2,{seed}}}"#);
            assert!(
                parse_manual_run_settings(raw.as_bytes(), None, SeedSetting::Random).is_err(),
                "{seed}"
            );
        }
    }

    fn base_args(mode: &str) -> Vec<&str> {
        vec![
            "v3_full_horizon",
            "--population",
            "10000000",
            "--passes",
            "35040",
            "--epoch-start",
            "0",
            "--seed",
            "0x1234abcd",
            "--workers",
            "64",
            "--output-mode",
            mode,
        ]
    }

    fn parse(args: Vec<&str>) -> Result<FullHorizonConfig, FullHorizonConfigError> {
        FullHorizonConfig::parse_from(args)
    }

    fn replace_value<'a>(args: &mut [&'a str], flag: &str, value: &'a str) {
        let index = args
            .iter()
            .position(|candidate| *candidate == flag)
            .expect("test flag");
        args[index + 1] = value;
    }

    #[cfg(not(feature = "v3-b17-mode-observer"))]
    #[test]
    fn default_population_and_full_duration_are_accepted() {
        let mut args = base_args("full");
        args.extend(["--output", "natural-full.csv", "--run-id", "42"]);
        let config = parse(args).unwrap();
        assert_eq!(config.population, 10_000_000);
        assert_eq!(config.passes, MAX_FULL_HORIZON_PASSES);
        assert_eq!(config.epoch_start, 0);
        assert_eq!(config.seed, 0x1234_abcd);
        assert_eq!(config.workers, 64);
        assert_eq!(config.output_mode, FullHorizonOutputMode::Full);
        assert_eq!(config.output_path, Some(PathBuf::from("natural-full.csv")));
        assert_eq!(config.run_id, 42);
        assert_eq!(config.trajectory_label(), "natural-day-zero");
    }

    #[test]
    fn automatic_workers_follow_process_capacity_and_fixed_replays_stay_exact() {
        use crate::config::{CommittedRunSettings, WorkerSetting};

        let mut run = CommittedRunSettings {
            population_size: 10_000_000,
            time_steps: 35_040,
            base_seed: SeedSetting::Fixed(17),
            workers: WorkerSetting::Auto,
        };
        for cpu_count in [1, 8, 20, 48, 64, 65, 72, 128, 256] {
            let available = NonZeroUsize::new(cpu_count).unwrap();
            assert_eq!(standalone_workers(&run, available), cpu_count);

            // A recorded worker count always travels through the numeric
            // envelope. A smaller allocation must not re-resolve it.
            let count = cpu_count.to_string();
            let mut args = base_args("state-only");
            replace_value(&mut args, "--workers", &count);
            let config = parse(args).unwrap();
            assert_eq!(config.runtime_config().worker_count, cpu_count);
            assert!(config.check_worker_capacity(available).is_ok());
            if let Some(smaller) = NonZeroUsize::new(cpu_count - 1) {
                assert!(config.check_worker_capacity(smaller).is_err());
            }
        }

        let capacity = NonZeroUsize::new(72).unwrap();
        run.population_size = 4;
        assert_eq!(standalone_workers(&run, capacity), 4);
        run.population_size = 1024;
        run.workers = WorkerSetting::Fixed(NonZeroUsize::new(48).unwrap());
        assert_eq!(standalone_workers(&run, capacity), 48);
        assert_eq!(standalone_workers(&run, NonZeroUsize::new(20).unwrap()), 48);
    }

    // An explicit functional check of the real worker exchange past one
    // mask word. Exercise the internal runtime directly so the test can run
    // on fewer physical CPUs without weakening the process admission guard.
    #[cfg(not(feature = "v3-b17-mode-observer"))]
    #[test]
    #[cfg_attr(
        debug_assertions,
        ignore = "72-thread functional case runs in the release suite"
    )]
    fn full_output_completes_with_72_worker_shards() {
        let mut args = base_args("full");
        replace_value(&mut args, "--workers", "72");
        replace_value(&mut args, "--population", "1024");
        replace_value(&mut args, "--passes", "2");
        args.extend(["--output", "worker-shards.csv", "--run-id", "42"]);
        let config = parse(args).unwrap();
        let mut runtime = GenotypeEpochRuntime::new_with_matched_baseline_full_output(
            config.runtime_config(),
            crate::config::matched_baseline_inputs(),
        );
        let report = runtime.run(config.model_run_config());
        assert_eq!(report.worker_count, 72);
        assert_eq!(report.workers.len(), 72);
        assert_eq!(report.completed_passes, 2);
        assert_eq!(report.daily_summaries.len(), 2);
        assert_eq!(report.resistance_summaries.len(), 2);
        assert_eq!(report.workers.iter().map(|w| w.people).sum::<usize>(), 1024);
        for (id, worker) in report.workers.iter().enumerate() {
            assert_eq!(worker.worker_id, id);
            assert_eq!(worker.completed_passes, 2);
            assert!(worker.people > 0);
        }
    }

    fn parse_people(people: usize, workers: usize) -> Result<usize, FullHorizonConfigError> {
        let (people, workers) = (people.to_string(), workers.to_string());
        let mut args = base_args("state-only");
        replace_value(&mut args, "--population", &people);
        replace_value(&mut args, "--workers", &workers);
        parse(args).map(|config| config.runtime_config().people)
    }

    #[test]
    fn population_is_bounded_by_worker_indexes_not_by_the_default() {
        for people in [10_000_001, 50_000_000, u32::MAX as usize + 1] {
            assert_eq!(parse_people(people, 64), Ok(people));
            let json = format!(r#"{{"population_size":{people},"time_steps":2}}"#);
            let settings =
                parse_manual_run_settings(json.as_bytes(), None, SeedSetting::Fixed(17)).unwrap();
            assert_eq!(settings.population_size, people as u64);
        }

        // One worker can index 102,261,126 people. Shares round up, so one person
        // more than one or two full workers needs another worker.
        for (people, workers) in [(102_261_126, 1), (204_522_252, 2)] {
            assert_eq!(parse_people(people, workers), Ok(people));
            let error = parse_people(people + 1, workers).unwrap_err().to_string();
            let needed = format!("at least {} --workers", workers + 1);
            assert!(error.contains(&needed), "{error}");
            assert_eq!(parse_people(people + 1, workers + 1), Ok(people + 1));
        }
    }

    #[test]
    fn a_run_refuses_an_oversized_worker_before_it_writes_or_allocates() {
        // Parsing refuses this pair too. Set it directly to reach the run's own guard.
        let mut config = parse(base_args("state-only")).unwrap();
        (config.population, config.workers) = (102_261_127, 1);
        let mut telemetry = FullHorizonTelemetry::new(Vec::new());
        let error = execute_full_horizon(&config, &mut telemetry)
            .unwrap_err()
            .to_string();
        assert!(error.contains("too many for one worker"), "{error}");
        assert!(telemetry.writer.is_empty());
    }

    #[test]
    fn numeric_bounds_and_terminal_day_fail_closed() {
        for (flag, value, marker) in [
            ("--population", "0", "--population"),
            ("--population", "-1", "--population"),
            ("--population", "18446744073709551616", "--population"),
            ("--passes", "0", "--passes"),
            ("--passes", "35041", "--passes"),
            ("--workers", "0", "--workers"),
            ("--workers", "-1", "--workers"),
            ("--workers", "18446744073709551615", "--workers"),
            ("--workers", "18446744073709551616", "--workers"),
        ] {
            let mut args = base_args("state-only");
            replace_value(&mut args, flag, value);
            let error = parse(args).unwrap_err();
            assert!(
                error.to_string().contains(marker),
                "{flag}={value}: {error}"
            );
        }

        let mut workers_exceed_people = base_args("state-only");
        replace_value(&mut workers_exceed_people, "--population", "2");
        assert!(parse(workers_exceed_people)
            .unwrap_err()
            .to_string()
            .contains("must not exceed"));

        let mut terminal_overflow = base_args("state-only");
        replace_value(&mut terminal_overflow, "--epoch-start", "4294967294");
        assert!(parse(terminal_overflow)
            .unwrap_err()
            .to_string()
            .contains("terminal day"));

        let runtime = matched_baseline_runtime_config(10_000_000, 64, 0x1234_abcd);
        let horizon = matched_baseline_post_infection_horizon_days(
            &runtime,
            crate::config::matched_baseline_inputs(),
        );
        assert!(horizon > 0);
        let first_horizon_rejection = (u64::from(u32::MAX) - u64::from(horizon) + 1).to_string();
        let mut horizon_overflow = base_args("state-only");
        replace_value(&mut horizon_overflow, "--passes", "1");
        replace_value(
            &mut horizon_overflow,
            "--epoch-start",
            &first_horizon_rejection,
        );
        assert!(parse(horizon_overflow)
            .unwrap_err()
            .to_string()
            .contains("post-infection evaluation horizon"));

        let mut late_calendar_start = base_args("state-only");
        replace_value(&mut late_calendar_start, "--epoch-start", "25550");
        assert_eq!(
            parse(late_calendar_start).unwrap().trajectory_label(),
            "fresh-state-at-calendar-epoch"
        );
    }

    #[test]
    fn output_mode_owns_output_arguments_and_collection_stride() {
        let state = parse(base_args("state-only")).unwrap();
        assert_eq!(state.model_run_config().calibration_collect_stride, 0);

        let mut state_with_output = base_args("state-only");
        state_with_output.extend(["--output", "forbidden.csv"]);
        assert!(parse(state_with_output).is_err());

        let mut state_with_regional = base_args("state-only");
        state_with_regional.extend(["--regional-resistance-output", "forbidden.csv"]);
        assert!(parse(state_with_regional).is_err());

        #[cfg(not(feature = "v3-b17-mode-observer"))]
        {
            let full_without_output = base_args("full");
            assert!(parse(full_without_output)
                .unwrap_err()
                .to_string()
                .contains("requires --output"));

            let mut full = base_args("full");
            full.extend([
                "--output",
                "full.csv",
                "--regional-resistance-output",
                "regional.csv",
            ]);
            let parsed = parse(full).unwrap();
            assert_eq!(parsed.model_run_config().calibration_collect_stride, 1);
            assert_eq!(
                parsed.regional_resistance_output_path,
                Some(PathBuf::from("regional.csv"))
            );

            let mut scoped = base_args("full");
            scoped.extend([
                "--output",
                "full.csv",
                "--scoped-death-output",
                "scoped_deaths_123456_repeat_2.csv",
                "--scoped-death-source-commit",
                "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
                "--scoped-death-binary-sha256",
                "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb",
                "--artifact-id",
                "123456_repeat_2",
                "--repeat-id",
                "2",
                "--run-id",
                "42",
            ]);
            let parsed = parse(scoped).unwrap();
            assert_eq!(
                parsed.scoped_death_output_path,
                Some(PathBuf::from("scoped_deaths_123456_repeat_2.csv"))
            );
            let identity = parsed.scoped_death_output_identity.unwrap();
            assert_eq!(identity.run_id, 42);
            assert_eq!(identity.repeat_id, 2);
            assert_eq!(identity.artifact_id, "123456_repeat_2");

            let mut incomplete_scoped = base_args("full");
            incomplete_scoped.extend([
                "--output",
                "full.csv",
                "--scoped-death-output",
                "scoped_deaths_123456.csv",
            ]);
            assert!(parse(incomplete_scoped)
                .unwrap_err()
                .to_string()
                .contains("--scoped-death-source-commit"));

            let mut same_path = base_args("full");
            same_path.extend([
                "--output",
                "same.csv",
                "--regional-resistance-output",
                "same.csv",
            ]);
            assert!(parse(same_path)
                .unwrap_err()
                .to_string()
                .contains("different paths"));

            let mut same_scoped_path = base_args("full");
            same_scoped_path.extend([
                "--output",
                "scoped_deaths_123456.csv",
                "--scoped-death-output",
                "scoped_deaths_123456.csv",
                "--scoped-death-source-commit",
                "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
                "--scoped-death-binary-sha256",
                "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb",
                "--artifact-id",
                "123456",
                "--repeat-id",
                "0",
            ]);
            assert!(parse(same_scoped_path)
                .unwrap_err()
                .to_string()
                .contains("distinct paths"));
        }

        #[cfg(feature = "v3-b17-mode-observer")]
        {
            let mut full = base_args("full");
            full.extend(["--output", "full.csv"]);
            assert!(parse(full)
                .unwrap_err()
                .to_string()
                .contains("scalar state-only"));
        }
    }

    #[cfg(feature = "v3-b17-mode-observer")]
    #[test]
    fn b17_mode_output_is_optional_control_or_exact_state_only_diagnostic() {
        let control = parse(base_args("state-only")).unwrap();
        assert!(control.b17_mode_output_path.is_none());

        let mut observed_args = base_args("state-only");
        observed_args.extend(["--b17-mode-output", "b17-mode.tsv"]);
        let observed = parse(observed_args).unwrap();
        assert_eq!(
            observed.b17_mode_output_path,
            Some(PathBuf::from("b17-mode.tsv"))
        );
        assert_eq!(
            control.runtime_config().people,
            observed.runtime_config().people
        );
        assert_eq!(
            control.model_run_config().passes,
            observed.model_run_config().passes
        );
        assert_eq!(
            control.model_run_config().seed,
            observed.model_run_config().seed
        );

        let mut short = base_args("state-only");
        replace_value(&mut short, "--passes", "35039");
        short.extend(["--b17-mode-output", "short.tsv"]);
        assert!(parse(short)
            .unwrap_err()
            .to_string()
            .contains("--epoch-start 0 and --passes 35040"));

        let mut late = base_args("state-only");
        replace_value(&mut late, "--epoch-start", "1");
        late.extend(["--b17-mode-output", "late.tsv"]);
        assert!(parse(late).is_err());

        let mut full = base_args("full");
        full.extend(["--output", "full.csv", "--b17-mode-output", "forbidden.tsv"]);
        assert!(parse(full).unwrap_err().to_string().contains("state-only"));

        assert!(parse(base_args("full"))
            .unwrap_err()
            .to_string()
            .contains("scalar state-only"));
    }

    #[cfg(not(feature = "v3-b17-mode-observer"))]
    #[test]
    fn feature_off_rejects_b17_mode_output_option() {
        let mut args = base_args("state-only");
        args.extend(["--b17-mode-output", "forbidden.tsv"]);
        assert!(parse(args)
            .unwrap_err()
            .to_string()
            .contains("unknown option"));
    }

    #[test]
    fn release_config_maps_to_the_accepted_matched_baseline() {
        let config = parse(base_args("state-only")).unwrap();
        let runtime = config.runtime_config();
        assert_eq!(runtime.people, 10_000_000);
        assert_eq!(runtime.worker_count, 64);
        assert!(matches!(
            runtime.initialization,
            GenotypeEpochInitialization::CurrentDemography { seed: 0x1234_abcd }
        ));
        assert_eq!(runtime.carriage_stride, 5);
        assert_eq!(runtime.infection_stride, 1_024);
        assert_eq!(runtime.mechanism_event_stride, 64);
        assert_eq!(runtime.treatment_infection_stride, 4);
        assert_eq!(runtime.active_drugs_per_treatment, 1);
        assert!(runtime.immune_clearance);
        assert!(!runtime.steady_state_clearance_replacement);
        assert!(runtime.acquisition_events);
        assert!(runtime.microbiome_clearance);
        assert!(runtime.clinical_progression);
        assert!(runtime.testing);
        assert!(runtime.hospitalization);
        assert_eq!(runtime.acquisition_disruption_tier_width, 0.5);
        assert_eq!(runtime.acquisition_disruption_tier_count, 64);
        assert_eq!(runtime.profile_reclaim_stride, 0);
        assert!(!runtime.native_summary_reduce);
        assert!(!runtime.pin_workers);
        assert!(runtime.worker_cpu_ids.is_none());
        assert!(runtime.worker_population_weights.is_none());

        let run = config.model_run_config();
        assert_eq!(run.passes, 35_040);
        assert_eq!(run.epoch_start, 0);
        assert_eq!(run.seed, 0x1234_abcd);
        assert_eq!(run.clearance_prefetch_distance, 128);
    }

    #[test]
    fn telemetry_sequence_records_phase_order_without_a_model() {
        let config = parse(base_args("state-only")).unwrap();
        let mut telemetry = FullHorizonTelemetry::new(Vec::new());
        telemetry.run_start(&config).unwrap();
        for phase in [
            "output_reservation",
            "runtime_initialization",
            "model",
            "runtime_release",
            "output_validation",
            "output_write",
            "report_release",
        ] {
            let token = telemetry.begin(phase).unwrap();
            telemetry.end(token).unwrap();
        }
        let output = String::from_utf8(telemetry.into_inner()).unwrap();
        let lines = output.lines().collect::<Vec<_>>();
        assert_eq!(lines.len(), 15);
        assert!(lines[0].contains("trajectory=natural-day-zero"));
        assert!(lines[0].contains(&format!(
            "native_c_kernels_enabled={NATIVE_C_KERNELS_ENABLED}"
        )));
        for (sequence, line) in lines.iter().enumerate() {
            assert!(line.contains(&format!("sequence={sequence},")));
        }
        let completed = lines
            .iter()
            .filter(|line| line.contains("event=phase_end"))
            .map(|line| {
                line.split("phase=")
                    .nth(1)
                    .unwrap()
                    .split(',')
                    .next()
                    .unwrap()
            })
            .collect::<Vec<_>>();
        assert_eq!(
            completed,
            [
                "output_reservation",
                "runtime_initialization",
                "model",
                "runtime_release",
                "output_validation",
                "output_write",
                "report_release",
            ]
        );
    }

    #[test]
    fn prevention_gate_telemetry_emits_cells_and_closes_lifecycle() {
        let mut expected_hazard = ExpectedHazardReport::new(4);
        expected_hazard.non_carrier.generated_events = 1;
        expected_hazard.prevented_events = 1;
        let gate = expected_hazard
            .prevention_gate
            .as_mut()
            .expect("targeted report carries gate telemetry");
        gate.cell_mut(0)
            .record_classified_lanes(&[1], &[1], &[], &[1], 0.7);
        gate.record_prevented(0);
        gate.record_treated_witness(0);
        assert!(gate.conservation_ok());

        let mut telemetry = FullHorizonTelemetry::new(Vec::new());
        telemetry
            .prevention_gate_summary(
                &expected_hazard,
                expected_hazard.prevention_gate.as_ref().unwrap(),
            )
            .unwrap();
        let output = String::from_utf8(telemetry.into_inner()).unwrap();
        assert!(output.contains("event=v3_prevention_gate_telemetry,v=1"));
        assert!(output.contains("prevention_law=acq14_per_drug_v1"));
        assert!(output.contains("cut_step=2555,gate_records=1,lifecycle_conservation=pass"));
        assert!(output.contains("c0_noncarrier_pre_community_records=1"));
        assert!(output.contains("c0_noncarrier_pre_community_final_qualifying=1"));
        assert!(output.contains("c0_noncarrier_pre_community_prevented=1"));
        assert!(output.contains("c0_noncarrier_pre_community_accepted=0"));
        assert!(output.contains("c0_noncarrier_pre_community_final_qualifying_accepted=0"));
        assert!(output.contains("c0_noncarrier_pre_community_k_final=0;1;0;0"));
        assert!(output.contains("c0_noncarrier_pre_community_drug_current="));
        assert!(output.contains("c7_carrier_post_hospital_records=0"));
    }

    #[test]
    #[should_panic(expected = "prevented total must equal the report counter")]
    fn prevention_gate_telemetry_rejects_unclosed_lifecycle() {
        let mut expected_hazard = ExpectedHazardReport::new(4);
        expected_hazard.non_carrier.generated_events = 1;
        expected_hazard.prevented_events = 1;
        let gate = expected_hazard
            .prevention_gate
            .as_mut()
            .expect("targeted report carries gate telemetry");
        // The cell itself closes consistently (event accepted), but the
        // report claims one prevention, so the individually bound prevented
        // total must fail before any emission.
        gate.cell_mut(0)
            .record_classified_lanes(&[], &[], &[], &[], 0.7);
        gate.record_accepted(0);
        assert!(gate.conservation_ok());
        let mut telemetry = FullHorizonTelemetry::new(Vec::new());
        let _ = telemetry.prevention_gate_summary(
            &expected_hazard,
            expected_hazard.prevention_gate.as_ref().unwrap(),
        );
    }

    #[test]
    fn expected_hazard_telemetry_is_targeted_and_conserves_generated_events() {
        let mut expected_hazard = ExpectedHazardReport::new(4);
        expected_hazard.non_carrier.envelope_visits = 13;
        expected_hazard.non_carrier.active_blocked = 2;
        expected_hazard.non_carrier.eligible_visits = 11;
        expected_hazard.non_carrier.horvitz_thompson_expected = 4.25;
        expected_hazard.non_carrier.horvitz_thompson_variance = 0.75;
        expected_hazard.non_carrier.generated_conditional_variance = 1.5;
        expected_hazard.non_carrier.generated_events = 3;
        expected_hazard.carrier.envelope_visits = 7;
        expected_hazard.carrier.active_blocked = 1;
        expected_hazard.carrier.eligible_visits = 6;
        expected_hazard.carrier.horvitz_thompson_expected = 2.5;
        expected_hazard.carrier.horvitz_thompson_variance = 0.25;
        expected_hazard.carrier.generated_conditional_variance = 0.5;
        expected_hazard.carrier.generated_events = 2;
        expected_hazard.active_rejections = 1;
        expected_hazard.prevented_events = 1;
        expected_hazard.accepted_events = 3;

        let mut telemetry = FullHorizonTelemetry::new(Vec::new());
        telemetry.expected_hazard_summary(&expected_hazard).unwrap();
        let output = String::from_utf8(telemetry.into_inner()).unwrap();
        assert!(output.contains("event=acquisition_expected_hazard,status=complete"));
        assert!(output.contains("bacteria_index=4,bacteria_name=enterococcus_faecium"));
        assert!(output.contains("non_carrier_envelope_visits=13"));
        assert!(output.contains("carrier_eligible_visits=6"));
        assert!(output.contains(
            "generated_events=5,active_rejections=1,prevented_events=1,accepted_events=3,conservation=pass"
        ));
    }

    #[test]
    #[should_panic(expected = "expected-hazard generated-event conservation failed")]
    fn expected_hazard_telemetry_rejects_unclassified_generated_events() {
        let mut expected_hazard = ExpectedHazardReport::new(4);
        expected_hazard.non_carrier.generated_events = 1;
        let mut telemetry = FullHorizonTelemetry::new(Vec::new());
        let _ = telemetry.expected_hazard_summary(&expected_hazard);
    }

    #[cfg(not(feature = "v3-b17-mode-observer"))]
    mod native_run_provenance {
        use super::*;

        const SOURCE: &str = "abcdef0123456789abcdef0123456789abcdef01";
        const OTHER_SOURCE: &str = "0123456789abcdef0123456789abcdef01234567";
        const BINARY_HASH: &str =
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
        const BASE_HASH: &str = "1111111111111111111111111111111111111111111111111111111111111111";
        const COMPILED_HASH: &str =
            "2222222222222222222222222222222222222222222222222222222222222222";

        fn full_args() -> Vec<&'static str> {
            let mut args = base_args("full");
            replace_value(&mut args, "--population", "8");
            replace_value(&mut args, "--passes", "2");
            replace_value(&mut args, "--workers", "2");
            args.extend([
                "--output",
                "simulation_summary_000042_repeat_3.csv",
                "--run-id",
                "42",
            ]);
            args
        }

        fn provenance_args() -> [&'static str; 8] {
            [
                "--run-config-output",
                "config.json",
                "--run-manifest-output",
                "run_manifest_000042_repeat_3.json",
                "--source-commit",
                SOURCE,
                "--repeat-id",
                "3",
            ]
        }

        #[test]
        fn cli_requires_the_complete_provenance_set() {
            let args = full_args();
            assert!(parse(args.clone()).unwrap().native_run_provenance.is_none());
            let options = provenance_args();
            for omitted in 0..4 {
                let mut incomplete = args.clone();
                for (index, pair) in options.chunks_exact(2).enumerate() {
                    if omitted != index {
                        incomplete.extend_from_slice(pair);
                    }
                }
                assert!(
                    parse(incomplete).is_err(),
                    "accepted missing {}",
                    options[omitted * 2]
                );
            }
            let mut full = args.clone();
            full.extend(options);
            assert_eq!(
                parse(full.clone())
                    .unwrap()
                    .native_run_provenance
                    .unwrap()
                    .repeat_id,
                3
            );
            for (flag, bad_value) in [
                ("--run-config-output", ""),
                ("--source-commit", "f01947c"),
                ("--repeat-id", "-1"),
            ] {
                let mut invalid = full.clone();
                replace_value(&mut invalid, flag, bad_value);
                assert!(parse(invalid).is_err(), "accepted {flag} {bad_value:?}");
            }
            full.extend(["--source-commit", SOURCE]);
            assert!(parse(full)
                .unwrap_err()
                .to_string()
                .contains("duplicate option"));
            let mut state_only = base_args("state-only");
            state_only.extend(options);
            assert!(parse(state_only)
                .unwrap_err()
                .to_string()
                .contains("requires full mode"));
        }

        #[test]
        fn compiled_source_and_executable_digest_use_exact_bytes() {
            assert_eq!(verify_source_commit(SOURCE, Some(SOURCE)).unwrap(), SOURCE);
            for compiled in [None, Some(""), Some("abcdef0"), Some(OTHER_SOURCE)] {
                assert!(verify_source_commit(SOURCE, compiled).is_err());
            }
            let dir = TestDirectory::new();
            let binary = dir.0.join("fixture-binary");
            fs::write(&binary, b"abc").unwrap();
            assert_eq!(
                file_sha256(File::open(binary).unwrap()).unwrap(),
                (3, BINARY_HASH.to_owned())
            );
        }

        struct TestDirectory(PathBuf);

        impl TestDirectory {
            fn new() -> Self {
                let path = unique_output_path("native-run-provenance");
                fs::create_dir(&path).unwrap();
                Self(fs::canonicalize(path).unwrap())
            }
        }

        impl Drop for TestDirectory {
            fn drop(&mut self) {
                fs::remove_dir_all(&self.0).unwrap();
            }
        }

        fn bound_identity(request: &NativeRunProvenanceRequest) -> NativeRunIdentity<'_> {
            NativeRunIdentity {
                request,
                source_commit: SOURCE,
                artifact_id: "000042_repeat_3".into(),
                binary_sha256: BINARY_HASH.into(),
                base_identity_sha256: BASE_HASH.into(),
                compiled_program_root_sha256: COMPILED_HASH.into(),
            }
        }

        fn config_in(dir: &Path) -> FullHorizonConfig {
            let mut args = full_args();
            args.extend(provenance_args());
            let mut config = parse(args).unwrap();
            config.output_path = Some(dir.join(config.output_path.as_ref().unwrap()));
            let request = config.native_run_provenance.as_mut().unwrap();
            request.config_path = dir.join(&request.config_path);
            request.manifest_path = dir.join(&request.manifest_path);
            config
        }

        #[test]
        fn canonical_config_matches_sorted_consumer_bytes() {
            let mut args = full_args();
            args.extend(provenance_args());
            let config = parse(args).unwrap();
            let request = config.native_run_provenance.as_ref().unwrap();
            let expected = concat!(
                "{\n",
                "  \"identity\": {\n",
                "    \"repeat_id\": 3,\n",
                "    \"run_id\": 42,\n",
                "    \"source_commit\": \"abcdef0123456789abcdef0123456789abcdef01\"\n",
                "  },\n",
                "  \"model_inputs\": {\n",
                "    \"base\": \"built-in\",\n",
                "    \"base_identity_sha256\": \"1111111111111111111111111111111111111111111111111111111111111111\",\n",
                "    \"drug_introduction_day_overrides\": {},\n",
                "    \"numeric_overrides\": {}\n",
                "  },\n",
                "  \"outputs\": {\n",
                "    \"directory\": \".\",\n",
                "    \"regional_resistance\": false,\n",
                "    \"scoped_deaths\": false\n",
                "  },\n",
                "  \"run\": {\n",
                "    \"epoch_start\": 0,\n",
                "    \"output_mode\": \"full\",\n",
                "    \"passes\": 2,\n",
                "    \"population\": 8,\n",
                "    \"seed\": 305441741,\n",
                "    \"workers\": 2\n",
                "  },\n",
                "  \"schema\": \"amr.v3-run-config.v1\"\n",
                "}\n"
            );
            assert_eq!(bound_identity(request).config_bytes(&config), expected);
        }

        #[test]
        fn destinations_refuse_name_path_and_existing_file_mismatches() {
            let dir = TestDirectory::new();
            let mut config = config_in(&dir.0);
            let request = config.native_run_provenance.as_ref().unwrap().clone();
            let artifact = "000042_repeat_3";
            assert!(NativeRunPaths::new(&config, &request, artifact).is_ok());

            let existing = config.output_path.as_ref().unwrap();
            fs::write(existing, b"existing").unwrap();
            let error = NativeRunPaths::new(&config, &request, artifact)
                .err()
                .unwrap();
            assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
            assert_eq!(fs::read(existing).unwrap(), b"existing");
            fs::remove_file(existing).unwrap();

            // Joining onto a canonical Windows verbatim path normalises ".."
            // before the validator sees it. Preserve the literal test input.
            let mut traversal = dir.0.join("nested").into_os_string();
            traversal.push(std::path::MAIN_SEPARATOR_STR);
            traversal.push("..");
            traversal.push(std::path::MAIN_SEPARATOR_STR);
            traversal.push("simulation_summary_000042_repeat_3.csv");
            let traversal = PathBuf::from(traversal);
            assert!(traversal.components().any(|p| p == Component::ParentDir));
            for invalid in [dir.0.join("simulation_summary_000042.csv"), traversal] {
                config.output_path = Some(invalid);
                assert!(NativeRunPaths::new(&config, &request, artifact).is_err());
            }
            config = config_in(&dir.0);
            let mut colliding = request.clone();
            colliding.config_path = request.manifest_path.clone();
            assert!(NativeRunPaths::new(&config, &colliding, artifact).is_err());
            let subdirectory = dir.0.join("subdirectory");
            fs::create_dir(&subdirectory).unwrap();
            config.output_path =
                Some(subdirectory.join(config.output_path.unwrap().file_name().unwrap()));
            assert!(NativeRunPaths::new(&config, &request, artifact).is_err());
        }

        #[test]
        #[cfg(unix)]
        fn destinations_refuse_symlinked_parents_and_dangling_finals() {
            use std::os::unix::fs::symlink;

            let dir = TestDirectory::new();
            let nested = dir.0.join("nested");
            fs::create_dir(&nested).unwrap();
            let alias = dir.0.join("alias");
            symlink(&nested, &alias).unwrap();
            assert!(checked_new_destination(&alias.join("config.json")).is_err());
            let final_path = nested.join("config.json");
            symlink(nested.join("missing.json"), &final_path).unwrap();
            assert_eq!(
                checked_new_destination(&final_path).unwrap_err().kind(),
                io::ErrorKind::AlreadyExists
            );
        }

        fn publish_fixture(path: &Path, bytes: &[u8]) -> File {
            let mut reservation = OutputReservation::create_with_readback(path, true).unwrap();
            let file = reservation.take_file();
            let handle = file.try_clone().unwrap();
            write_flush_sync(file, |writer| {
                writer.write_all(bytes)?;
                Ok(())
            })
            .unwrap();
            reservation.publish().unwrap();
            handle
        }

        fn full_outcome(data: &[u8], completed_passes: usize) -> FullHorizonOutcome {
            FullHorizonOutcome {
                completed_passes,
                alive_people: 0,
                unborn_people: 0,
                deaths_total: 0,
                coverage: None,
                full_output: Some(V3FullOutputAttestation {
                    schema_version: 0,
                    policy_option: 0,
                    run_id: 42,
                    rows: 2,
                    columns: 2,
                    first_time_step: 0,
                    last_time_step: 1,
                    bytes: data.len().try_into().unwrap(),
                    sha256: format!("{:x}", Sha256::digest(data)),
                    header_sha256: "",
                    source_resident_bytes: 0,
                    max_row_buffer_capacity: 0,
                    elapsed: Duration::ZERO,
                }),
                regional_resistance_output: None,
                scoped_death_output: None,
            }
        }

        #[test]
        fn manifest_conflict_does_not_report_success() {
            let dir = TestDirectory::new();
            let path = dir.0.join("manifest.json");
            let (mut manifest, _file) = stage_config_artifact(&path, b"new").unwrap();
            fs::write(&path, b"existing").unwrap();
            let mut telemetry = FullHorizonTelemetry::new(Vec::new());
            let result =
                publish_manifest_and_report(&mut manifest, &mut telemetry, &full_outcome(b"", 2));
            assert_eq!(result.unwrap_err().kind(), io::ErrorKind::AlreadyExists);
            assert!(telemetry.into_inner().is_empty());
            assert_eq!(fs::read(path).unwrap(), b"existing");
        }

        #[test]
        fn committed_manifest_survives_a_closed_progress_stream() {
            let dir = TestDirectory::new();
            let path = dir.0.join("manifest.json");
            let (mut manifest, _file) = stage_config_artifact(&path, b"committed").unwrap();
            // An empty slice cannot accept even one byte of the completion record.
            let mut sink = [0u8; 0];
            let mut telemetry = FullHorizonTelemetry::new(sink.as_mut_slice());
            publish_manifest_and_report(&mut manifest, &mut telemetry, &full_outcome(b"", 2))
                .unwrap();
            assert_eq!(fs::read(path).unwrap(), b"committed");
        }

        #[test]
        fn manifest_uses_published_writer_attestations_and_real_completion_fields() {
            let dir = TestDirectory::new();
            let mut config = config_in(&dir.0);
            config.regional_resistance_output_path =
                Some(dir.0.join("regional_resistance_000042_repeat_3.csv"));
            config.scoped_death_output_path = Some(dir.0.join("scoped_deaths_000042_repeat_3.csv"));
            let request = config.native_run_provenance.as_ref().unwrap();
            let identity = bound_identity(request);
            let paths = NativeRunPaths::new(&config, request, &identity.artifact_id).unwrap();
            let config_bytes = identity.config_bytes(&config);
            let config_file = publish_fixture(&paths.config, config_bytes.as_bytes());
            let full = b"x,y\n1,2\n3,4\n";
            let regional = b"x,y\n5,6\n";
            let scoped = b"x,y\n";
            let full_file = publish_fixture(&paths.full, full);
            let regional_file = publish_fixture(paths.regional.as_ref().unwrap(), regional);
            let scoped_file = publish_fixture(paths.scoped.as_ref().unwrap(), scoped);
            let manifest = OutputReservation::create(&paths.manifest).unwrap();
            let mut provenance = NativeRunProvenance {
                paths,
                identity,
                config_bytes,
                config_file,
                manual_inputs: None,
                manifest,
                full_file: Some(full_file),
                regional_file: Some(regional_file),
            };
            let mut outcome = full_outcome(full, 1);
            assert!(provenance
                .stage_manifest(&config, &outcome, Some(&scoped_file))
                .is_err());
            outcome.completed_passes = 2;
            assert!(provenance
                .stage_manifest(&config, &outcome, Some(&scoped_file))
                .is_err());
            outcome.regional_resistance_output = Some(RegionalResistanceOutputAttestation {
                rows: 1,
                columns: 2,
                bytes: regional.len().try_into().unwrap(),
                sha256: format!("{:x}", Sha256::digest(regional)),
            });
            outcome.scoped_death_output = Some(ScopedDeathOutputAttestation {
                identity: ScopedDeathOutputIdentity::new(
                    OTHER_SOURCE.into(),
                    BINARY_HASH.into(),
                    "000042_repeat_3".into(),
                    42,
                    3,
                )
                .unwrap(),
                rows: 0,
                columns: 2,
                bytes: scoped.len().try_into().unwrap(),
                sha256: format!("{:x}", Sha256::digest(scoped)),
            });
            assert!(provenance
                .stage_manifest(&config, &outcome, Some(&scoped_file))
                .is_err());
            outcome
                .scoped_death_output
                .as_mut()
                .unwrap()
                .identity
                .source_commit = SOURCE.into();
            assert!(!provenance.paths.manifest.exists());
            provenance
                .stage_manifest(&config, &outcome, Some(&scoped_file))
                .unwrap();
            assert!(!provenance.paths.manifest.exists());
            provenance.manifest.publish().unwrap();
            let text = fs::read_to_string(&provenance.paths.manifest).unwrap();
            assert!(text.contains("\"completed_passes\": 2"));
            assert!(text.contains("\"trajectory\": \"natural-day-zero\""));
            assert!(text.contains(&format!("\"binary_sha256\": \"{BINARY_HASH}\"")));
            assert!(text.contains(&format!("\"source_commit\": \"{SOURCE}\"")));
            assert!(text.contains(&format!("\"base_identity_sha256\": \"{BASE_HASH}\"")));
            assert!(text.contains(&format!("\"resolved_identity_sha256\": \"{BASE_HASH}\"")));
            assert!(text.contains(&format!(
                "\"compiled_program_root_sha256\": \"{COMPILED_HASH}\""
            )));
            let config_digest = Sha256::digest(fs::read(&provenance.paths.config).unwrap());
            assert!(text.contains(&format!(
                "\"config\": {{\"bytes\": {}, \"sha256\": \"{config_digest:x}\"}}",
                provenance.config_bytes.len(),
            )));
            for (name, rows, data) in [
                ("simulation_summary_000042_repeat_3.csv", 2, full.as_slice()),
                (
                    "regional_resistance_000042_repeat_3.csv",
                    1,
                    regional.as_slice(),
                ),
                ("scoped_deaths_000042_repeat_3.csv", 0, scoped.as_slice()),
            ] {
                assert!(text.contains(&format!(
                    "{{\"name\":\"{name}\",\"rows\":{rows},\"columns\":2,\"bytes\":{},\"sha256\":\"{:x}\"}}",
                    data.len(), Sha256::digest(data),
                )));
            }
        }

        #[test]
        fn disabled_outputs_are_null_and_mismatched_publication_keeps_manifest_absent() {
            let dir = TestDirectory::new();
            let config = config_in(&dir.0);
            let request = config.native_run_provenance.as_ref().unwrap();
            let identity = bound_identity(request);
            let paths = NativeRunPaths::new(&config, request, &identity.artifact_id).unwrap();
            let config_bytes = identity.config_bytes(&config);
            let config_file = publish_fixture(&paths.config, config_bytes.as_bytes());
            let bytes = b"x,y\n1,2\n3,4\n";
            let full_file = publish_fixture(&paths.full, bytes);
            let manifest = OutputReservation::create(&paths.manifest).unwrap();
            let mut provenance = NativeRunProvenance {
                paths,
                identity,
                config_bytes,
                config_file,
                manual_inputs: None,
                manifest,
                full_file: Some(full_file),
                regional_file: None,
            };
            let mut outcome = full_outcome(bytes, 2);
            outcome.regional_resistance_output = Some(RegionalResistanceOutputAttestation {
                rows: 1,
                columns: 2,
                bytes: 8,
                sha256: BINARY_HASH.into(),
            });
            let valid = provenance.manifest_bytes(&config, &outcome, None).unwrap();
            assert!(valid.contains("\"regional_resistance\": null, \"scoped_deaths\": null"));

            // This edit preserves the original inode, file size and CSV shape.
            let edited = b"x,y\n1,2\n3,5\n";
            fs::write(&provenance.paths.full, edited).unwrap();
            verify_published_file(
                &provenance.paths.full,
                provenance.full_file.as_ref(),
                bytes.len().try_into().unwrap(),
            )
            .expect("identity and length checks alone accept an in-place edit");
            let error = provenance
                .stage_manifest(&config, &outcome, None)
                .unwrap_err();
            assert!(error.to_string().contains("published CSV bytes differ"));
            assert!(!provenance.paths.manifest.exists());

            fs::write(&provenance.paths.full, b"changed").unwrap();
            assert!(provenance.stage_manifest(&config, &outcome, None).is_err());
            #[cfg(target_os = "linux")]
            {
                fs::remove_file(&provenance.paths.full).unwrap();
                fs::write(&provenance.paths.full, bytes).unwrap();
                assert!(provenance.stage_manifest(&config, &outcome, None).is_err());
            }
            assert!(!provenance.paths.manifest.exists());
        }
    }

    fn unique_output_path(label: &str) -> PathBuf {
        let unique = format!(
            "amr-v3-full-horizon-reservation-{label}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn output_reservation_never_exposes_requested_final_name_before_publish() {
        let final_path = unique_output_path("early-final.csv");
        let reservation = OutputReservation::create(&final_path).unwrap();
        assert!(
            !final_path.exists(),
            "reservation exposed the final name early"
        );
        assert!(reservation.staging_path().exists());
        assert!(reservation
            .staging_path()
            .file_name()
            .unwrap()
            .to_string_lossy()
            .ends_with(".incomplete"));
        drop(reservation);
        assert!(!final_path.exists());
    }

    #[test]
    fn output_reservation_refuses_existing_final_and_publishes_exact_bytes() {
        let existing_path = unique_output_path("existing.tsv");
        fs::write(&existing_path, b"sentinel").unwrap();
        let error = match OutputReservation::create(&existing_path) {
            Ok(_) => panic!("create-new reservation must refuse an existing destination"),
            Err(error) => error,
        };
        assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
        assert_eq!(fs::read(&existing_path).unwrap(), b"sentinel");
        fs::remove_file(&existing_path).unwrap();

        let final_path = unique_output_path("published.csv");
        let staging_path;
        {
            let mut reservation = OutputReservation::create(&final_path).unwrap();
            staging_path = reservation.staging_path().to_owned();
            let file = reservation.take_file();
            write_flush_sync(file, |writer| {
                writer.write_all(b"complete")?;
                Ok(())
            })
            .unwrap();
            assert!(!final_path.exists());
            reservation.publish().unwrap();
        }
        assert_eq!(fs::read(&final_path).unwrap(), b"complete");
        assert!(!staging_path.exists());
        fs::remove_file(&final_path).unwrap();
    }

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum InjectedOutputFailure {
        Write,
        Flush,
        Sync,
    }

    struct InjectedOutput {
        file: File,
        failure: InjectedOutputFailure,
    }

    impl Write for InjectedOutput {
        fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
            if self.failure == InjectedOutputFailure::Write {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    "injected output write failure",
                ));
            }
            self.file.write(buffer)
        }

        fn flush(&mut self) -> io::Result<()> {
            if self.failure == InjectedOutputFailure::Flush {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    "injected output flush failure",
                ));
            }
            self.file.flush()
        }
    }

    impl SyncOutput for InjectedOutput {
        fn sync_output(&self) -> io::Result<()> {
            if self.failure == InjectedOutputFailure::Sync {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    "injected output sync failure",
                ));
            }
            self.file.sync_all()
        }
    }

    #[test]
    fn output_reservation_cleans_write_flush_and_sync_failures() {
        for failure in [
            InjectedOutputFailure::Write,
            InjectedOutputFailure::Flush,
            InjectedOutputFailure::Sync,
        ] {
            let final_path = unique_output_path("injected-failure.csv");
            let staging_path;
            {
                let mut reservation = OutputReservation::create(&final_path).unwrap();
                staging_path = reservation.staging_path().to_owned();
                let output = InjectedOutput {
                    file: reservation.take_file(),
                    failure,
                };
                let error = write_flush_sync(output, |writer| {
                    writer.write_all(b"partial")?;
                    Ok(())
                })
                .unwrap_err();
                assert!(error.to_string().contains("injected output"));
                assert!(!final_path.exists());
            }
            assert!(!final_path.exists());
            assert!(!staging_path.exists());
        }
    }

    #[test]
    fn output_reservation_late_final_race_is_no_clobber() {
        let final_path = unique_output_path("late-race.csv");
        let staging_path;
        {
            let mut reservation = OutputReservation::create(&final_path).unwrap();
            staging_path = reservation.staging_path().to_owned();
            let file = reservation.take_file();
            write_flush_sync(file, |writer| {
                writer.write_all(b"owned-complete")?;
                Ok(())
            })
            .unwrap();
            fs::write(&final_path, b"racing-sentinel").unwrap();
            let error = reservation.publish().unwrap_err();
            assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
        }
        assert_eq!(fs::read(&final_path).unwrap(), b"racing-sentinel");
        assert!(!staging_path.exists());
        fs::remove_file(&final_path).unwrap();
    }

    #[test]
    fn output_reservation_unwind_publishes_no_final() {
        let final_path = unique_output_path("unwind.csv");
        let final_for_unwind = final_path.clone();
        let staging_path = std::sync::Arc::new(std::sync::Mutex::new(None));
        let staged_for_unwind = std::sync::Arc::clone(&staging_path);
        let result = std::panic::catch_unwind(move || {
            let mut reservation = OutputReservation::create(&final_for_unwind).unwrap();
            *staged_for_unwind.lock().unwrap() = Some(reservation.staging_path().to_owned());
            reservation.take_file().write_all(b"uncommitted").unwrap();
            panic!("injected unwind before publication");
        });
        assert!(result.is_err());
        assert!(!final_path.exists());
        assert!(!staging_path.lock().unwrap().as_ref().unwrap().exists());
    }

    #[test]
    fn output_reservation_unclean_exit_leaves_only_incomplete_sibling() {
        const CHILD_PATH: &str = "AMR_OUTPUT_RESERVATION_ABORT_PATH";
        if let Some(path) = std::env::var_os(CHILD_PATH) {
            let mut reservation = OutputReservation::create(Path::new(&path)).unwrap();
            let mut file = reservation.take_file();
            file.write_all(b"unclean-partial").unwrap();
            file.flush().unwrap();
            std::process::abort();
        }

        let final_path = unique_output_path("abort.csv");
        let status = std::process::Command::new(std::env::current_exe().unwrap())
            .arg("output_reservation_unclean_exit_leaves_only_incomplete_sibling")
            .arg("--nocapture")
            .env(CHILD_PATH, &final_path)
            .status()
            .unwrap();
        assert!(!status.success());
        assert!(!final_path.exists());
        let final_name = final_path.file_name().unwrap().to_string_lossy();
        let mut incomplete = fs::read_dir(final_path.parent().unwrap())
            .unwrap()
            .filter_map(Result::ok)
            .map(|entry| entry.path())
            .filter(|path| {
                let name = path.file_name().unwrap().to_string_lossy();
                name.starts_with(final_name.as_ref()) && name.ends_with(".incomplete")
            })
            .collect::<Vec<_>>();
        assert_eq!(incomplete.len(), 1);
        let incomplete_path = incomplete.pop().unwrap();
        assert_eq!(fs::read(&incomplete_path).unwrap(), b"unclean-partial");
        fs::remove_file(incomplete_path).unwrap();
    }
}
