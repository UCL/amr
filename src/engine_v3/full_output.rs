//! V3 Full schema 18 adds 30-day follow-up after first AST orders.
//!
//! The native artifact is a borrowed, allocation-free view over the seven
//! retained typed logs. The compatibility adapter streams the pinned 64,880
//! column schema using bounded reusable buffers. It never materializes a
//! second output history. Schema compatibility does not preserve documented
//! v1 reporting defects: S03 and S35-S38 project their populated v3 daily
//! counters instead of v1's flag-suppressed zeros. Only policy option 0 is
//! accepted here. Later policy branches remain separate model-science work
//! and cannot be mislabeled by this baseline writer.

use super::daily_summary::{
    DailyActivityField, DailyActivitySummaryLog, DailyActivitySummaryRow, DailyBacteriaCount,
    DailyClinicalEpisodeCount, DailyCurrentStateSummaryLog, DailyCurrentStateSummaryRow,
    DailyGenotypeDetailSummaryLog, DailyGenotypeDetailSummaryRow, DailyInfectionContextField,
    DailyInfectionContextSummaryLog, DailyInfectionContextSummaryRow, DailyResistanceSummaryLog,
    DailyResistanceSummaryRow, DailyScalar, DailySummaryLog, DailySummaryRow, DailyTestingField,
    DailyTestingSummaryLog, DailyTestingSummaryRow, V1_OUTPUT_AGE_GROUP_COUNT,
    V1_OUTPUT_REGION_COUNT,
};
use super::genotype::ResistanceCompartment;
use super::genotype_epoch::GenotypeEpochRunReport;
use super::regional_resistance_output::{
    RegionalResistanceOutputAttestation, REGIONAL_RESISTANCE_SCHEMA_VERSION,
};
use sha2::{Digest, Sha256};
use std::fmt::{self, Write as _};
use std::io::{self, BufRead, Read, Write as IoWrite};
use std::sync::OnceLock;
use std::time::{Duration, Instant};

pub const V1_FULL_COMPAT_SCHEMA_VERSION: u64 = 1;
pub const V1_FULL_COMPAT_COLUMN_COUNT: usize = 33_202;
pub const V1_FULL_COMPAT_BACTERIA_COUNT: usize = 42;
pub const V1_FULL_COMPAT_DRUG_COUNT: usize = 62;
pub const V1_FULL_COMPAT_MECHANISM_COUNT: usize = 46;
pub const V1_FULL_COMPAT_HEADER_SHA256: &str =
    "5768a53e2abb798cd284884ec98d7a2df1fd28218ab92364ad85ebd2e392cbd7";

/// Full schema 18 appends one first-AST-order outcome vector to schema 17.
/// These constants describe the target format only. They do not certify the
/// observation definitions or select a production writer.
pub const CURRENT_V1_FULL_SCHEMA_VERSION: u64 = 18;
const CFR_START: usize = 64_704;
const CARE_FIELDS: [DailyScalar; 6] = [
    DailyScalar::InpatientAntibioticUsers,
    DailyScalar::InpatientAntibioticDrugDays,
    DailyScalar::InpatientMultipleAntibioticUsers,
    DailyScalar::AntibioticCourseStarts,
    DailyScalar::HospitalAdmissionsOrdinary,
    DailyScalar::HospitalAdmissionsDrugTriggered,
];
const ILLNESS_FIELDS: [DailyScalar; 8] = [
    DailyScalar::InHospitalBeforeMortality,
    DailyScalar::InHospitalWithActiveInfection,
    DailyScalar::WithSeriousUnderlyingIllness,
    DailyScalar::InHospitalWithSeriousUnderlyingIllness,
    DailyScalar::DeathsBackgroundInHospital,
    DailyScalar::DeathsBackgroundInHospitalWithActiveInfection,
    DailyScalar::DeathsInfectionInHospital,
    DailyScalar::DeathsWithSeriousUnderlyingIllness,
];
pub const CURRENT_V1_FULL_COLUMN_COUNT: usize = CFR_START
    + super::resistant_case_fatality::CELLS
    + CARE_FIELDS.len()
    + ILLNESS_FIELDS.len()
    + super::daily_summary::EXTERNAL_NAMES.len()
    + super::sti::COLUMNS.len()
    + 2
    + super::daily_summary::V1_OUTPUT_SYNDROME_COUNT
    + 4;
pub const CURRENT_V1_FULL_HEADER_SHA256: &str =
    "851308f970219dd05e1c13027d83a5afb3a0b029bbd7125136a548fab9c977d9";
pub const CURRENT_V1_DIAGNOSTIC_COLLECTION_COLUMN: usize = 34;
pub const CURRENT_V1_REGIONAL_COLLECTION_COLUMN: usize = 33_203;

const CURRENT_V1_FULL_HEADER: &str = include_str!("../../inputs/full-output-header.csv");

const V1_RUN_ID_MIN: u32 = 1;
const V1_RUN_ID_MAX: u32 = 1_000_000;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct V3FullOutputError(String);

impl V3FullOutputError {
    fn new(message: impl Into<String>) -> Self {
        Self(message.into())
    }
}

impl fmt::Display for V3FullOutputError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.0)
    }
}

impl std::error::Error for V3FullOutputError {}

/// Run identity supported by the baseline compatibility surface.
///
/// Construction deliberately exposes no non-zero policy option: the current
/// candidate has not yet implemented policy branches 1-4, so the output layer
/// cannot claim that it has.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct V3FullOutputIdentity {
    run_id: u32,
}

impl V3FullOutputIdentity {
    pub fn baseline(run_id: u32) -> Result<Self, V3FullOutputError> {
        if !(V1_RUN_ID_MIN..=V1_RUN_ID_MAX).contains(&run_id) {
            return Err(V3FullOutputError::new(format!(
                "v3 Full baseline run_id must be in {V1_RUN_ID_MIN}..={V1_RUN_ID_MAX}, got {run_id}"
            )));
        }
        Ok(Self { run_id })
    }

    #[inline]
    pub fn run_id(self) -> u32 {
        self.run_id
    }

    #[inline]
    pub fn policy_option(self) -> u8 {
        0
    }
}

/// Borrowed source set for the native Full-output artifact.
#[derive(Debug, Clone, Copy)]
pub struct V3FullOutputSources<'a> {
    pub daily: &'a DailySummaryLog,
    pub activity: &'a DailyActivitySummaryLog,
    pub testing: &'a DailyTestingSummaryLog,
    pub infection_context: &'a DailyInfectionContextSummaryLog,
    pub current_state: &'a DailyCurrentStateSummaryLog,
    pub resistance: &'a DailyResistanceSummaryLog,
    pub genotype_detail: &'a DailyGenotypeDetailSummaryLog,
}

impl<'a> From<&'a GenotypeEpochRunReport> for V3FullOutputSources<'a> {
    fn from(report: &'a GenotypeEpochRunReport) -> Self {
        Self {
            daily: &report.daily_summaries,
            activity: &report.activity_summaries,
            testing: &report.testing_summaries,
            infection_context: &report.infection_context_summaries,
            current_state: &report.current_state_summaries,
            resistance: &report.resistance_summaries,
            genotype_detail: &report.genotype_detail_summaries,
        }
    }
}

/// One allocation-free native row over all retained output families.
#[derive(Debug, Clone, Copy)]
pub struct V3FullOutputRow<'a> {
    pub daily: DailySummaryRow<'a>,
    pub activity: DailyActivitySummaryRow<'a>,
    pub testing: DailyTestingSummaryRow<'a>,
    pub infection_context: DailyInfectionContextSummaryRow<'a>,
    pub current_state: DailyCurrentStateSummaryRow<'a>,
    pub resistance: DailyResistanceSummaryRow<'a>,
    pub genotype_detail: DailyGenotypeDetailSummaryRow<'a>,
}

impl V3FullOutputRow<'_> {
    #[inline]
    pub fn epoch(self) -> u64 {
        self.daily.epoch()
    }
}

/// Measurement-ready borrowed artifact used by validation/calibration and by
/// the v1 compatibility adapter. Creation validates dimensions, row counts,
/// epoch alignment, and the contextual planes needed by the frozen schema.
#[derive(Debug, Clone, Copy)]
pub struct V3FullOutputArtifact<'a> {
    identity: V3FullOutputIdentity,
    sources: V3FullOutputSources<'a>,
    rows: usize,
    source_resident_bytes: usize,
}

/// Exact retained-row expectation for the native OUT-05 coverage pass.
///
/// The caller must supply the role's real cadence and population ceiling.
/// This prevents a bounded fixture from being mislabeled as the canonical
/// 1,460-row Full workload while allowing both to use the same validator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct V3FullOutputCoverageExpectation {
    rows: usize,
    first_time_step: u64,
    time_step_stride: u64,
    population_ceiling: u64,
    last_time_step: u64,
}

impl V3FullOutputCoverageExpectation {
    pub fn new(
        rows: usize,
        first_time_step: u64,
        time_step_stride: u64,
        population_ceiling: u64,
    ) -> Result<Self, V3FullOutputError> {
        if rows == 0 {
            return Err(V3FullOutputError::new(
                "v3 Full coverage expected rows must be positive",
            ));
        }
        if time_step_stride == 0 {
            return Err(V3FullOutputError::new(
                "v3 Full coverage time-step stride must be positive",
            ));
        }
        if population_ceiling == 0 {
            return Err(V3FullOutputError::new(
                "v3 Full coverage population ceiling must be positive",
            ));
        }
        let intervals = u64::try_from(rows - 1)
            .map_err(|_| V3FullOutputError::new("v3 Full coverage row count does not fit u64"))?;
        let last_time_step = time_step_stride
            .checked_mul(intervals)
            .and_then(|delta| first_time_step.checked_add(delta))
            .ok_or_else(|| {
                V3FullOutputError::new("v3 Full coverage time-step sequence overflowed")
            })?;
        Ok(Self {
            rows,
            first_time_step,
            time_step_stride,
            population_ceiling,
            last_time_step,
        })
    }

    #[inline]
    pub fn rows(self) -> usize {
        self.rows
    }

    #[inline]
    pub fn first_time_step(self) -> u64 {
        self.first_time_step
    }

    #[inline]
    pub fn last_time_step(self) -> u64 {
        self.last_time_step
    }

    #[inline]
    pub fn time_step_stride(self) -> u64 {
        self.time_step_stride
    }

    #[inline]
    pub fn population_ceiling(self) -> u64 {
        self.population_ceiling
    }
}

/// Result of directly validating the typed native artifact before formatting.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct V3FullOutputCoverageAttestation {
    pub rows: usize,
    /// Typed native prefix only; mandatory regional cells are checked by the
    /// final writer, whose attestation reports the complete schema width.
    pub native_base_columns: usize,
    pub native_base_cells: usize,
    pub first_time_step: u64,
    pub last_time_step: u64,
    pub time_step_stride: u64,
    pub population_ceiling: u64,
    pub finite_values_checked: u64,
    pub aggregate_checks: u64,
    pub source_resident_bytes: usize,
    pub elapsed: Duration,
}

impl<'a> V3FullOutputArtifact<'a> {
    /// Deterministic nonphysical regional source for bounded serialization
    /// tests. Production runs always supply their observed spill explicitly.
    #[cfg(test)]
    pub(crate) fn write_fixture_csv<W: IoWrite>(
        self,
        writer: W,
    ) -> io::Result<V3FullOutputAttestation> {
        let (bytes, attestation) = self.fixture_regional_source()?;
        self.write_compatible_csv(writer, io::Cursor::new(bytes), &attestation)
    }

    #[cfg(test)]
    fn fixture_regional_source(self) -> io::Result<(Vec<u8>, RegionalResistanceOutputAttestation)> {
        use super::regional_resistance_output::RegionalResistanceOutputStream;
        assert!(self.rows <= 730, "serialization fixture must stay bounded");
        let mut bytes = Vec::new();
        let mut regional = RegionalResistanceOutputStream::new(&mut bytes, self.identity.run_id())
            .map_err(|error| invalid_data(error.to_string()))?;
        let cells = V1_OUTPUT_REGION_COUNT * V1_FULL_COMPAT_BACTERIA_COUNT;
        for index in 0..self.rows {
            let infected = (0..cells)
                .map(|cell| 1_000_000 + index as u64 * 10_000 + cell as u64 * 1_000)
                .collect::<Vec<_>>();
            let positive = (0..cells * V1_FULL_COMPAT_DRUG_COUNT)
                .map(|pair| 100_000 + index as u64 * 10_000 + pair as u64)
                .collect::<Vec<_>>();
            let sum_q = (0..positive.len())
                .map(|pair| 1_000_000 + index as u64 * 10_000 + pair as u64)
                .collect::<Vec<_>>();
            regional
                .write_row(
                    self.row(index).expect("fixture row").epoch(),
                    &infected,
                    &positive,
                    &sum_q,
                )
                .map_err(|error| invalid_data(error.to_string()))?;
        }
        let attestation = regional.finish()?;
        Ok((bytes, attestation))
    }

    pub fn new(
        identity: V3FullOutputIdentity,
        sources: V3FullOutputSources<'a>,
    ) -> Result<Self, V3FullOutputError> {
        let rows = sources.daily.len();
        if rows == 0 {
            return Err(V3FullOutputError::new(
                "v3 Full output requires at least one retained row",
            ));
        }

        let lengths = [
            ("activity", sources.activity.len()),
            ("testing", sources.testing.len()),
            ("infection_context", sources.infection_context.len()),
            ("current_state", sources.current_state.len()),
            ("resistance", sources.resistance.len()),
            ("genotype_detail", sources.genotype_detail.len()),
        ];
        for (name, actual) in lengths {
            if actual != rows {
                return Err(V3FullOutputError::new(format!(
                    "v3 Full output row-count mismatch for {name}: daily={rows}, {name}={actual}"
                )));
            }
        }

        validate_layouts(sources)?;

        let pair_count = V1_FULL_COMPAT_BACTERIA_COUNT * V1_FULL_COMPAT_DRUG_COUNT;
        let mut previous_epoch = None;
        for index in 0..rows {
            let row = source_row(sources, index).ok_or_else(|| {
                V3FullOutputError::new(format!(
                    "v3 Full output source row {index} disappeared after length validation"
                ))
            })?;
            let epoch = row.epoch();
            let epochs = [
                ("activity", row.activity.epoch()),
                ("testing", row.testing.epoch()),
                ("infection_context", row.infection_context.epoch()),
                ("current_state", row.current_state.epoch()),
                ("resistance", row.resistance.epoch()),
                ("genotype_detail", row.genotype_detail.epoch()),
            ];
            for (name, actual) in epochs {
                if actual != epoch {
                    return Err(V3FullOutputError::new(format!(
                        "v3 Full output epoch mismatch at row {index}: daily={epoch}, {name}={actual}"
                    )));
                }
            }
            if previous_epoch.is_some_and(|previous| epoch <= previous) {
                return Err(V3FullOutputError::new(format!(
                    "v3 Full output epochs must increase strictly: row {index} has {epoch} after {}",
                    previous_epoch.expect("checked above")
                )));
            }
            previous_epoch = Some(epoch);

            if row.resistance.hospitalized_positive_by_pair().len() != pair_count {
                return Err(V3FullOutputError::new(format!(
                    "v3 Full output S64 contextual resistance plane is unavailable at row {index}"
                )));
            }
            if row.resistance.hospitalized_sum_q_by_pair().len() != pair_count {
                return Err(V3FullOutputError::new(format!(
                    "v3 Full output S67 resistance plane is unavailable at row {index}"
                )));
            }
        }

        let source_resident_bytes = [
            sources.daily.resident_bytes(),
            sources.activity.resident_bytes(),
            sources.testing.resident_bytes(),
            sources.infection_context.resident_bytes(),
            sources.current_state.resident_bytes(),
            sources.resistance.resident_bytes(),
            sources.genotype_detail.resident_bytes(),
        ]
        .into_iter()
        .try_fold(0usize, usize::checked_add)
        .ok_or_else(|| V3FullOutputError::new("v3 Full source resident-byte count overflowed"))?;

        Ok(Self {
            identity,
            sources,
            rows,
            source_resident_bytes,
        })
    }

    #[inline]
    pub fn identity(self) -> V3FullOutputIdentity {
        self.identity
    }

    #[inline]
    pub fn len(self) -> usize {
        self.rows
    }

    #[inline]
    pub fn is_empty(self) -> bool {
        self.rows == 0
    }

    #[inline]
    pub fn source_resident_bytes(self) -> usize {
        self.source_resident_bytes
    }

    pub fn row(self, index: usize) -> Option<V3FullOutputRow<'a>> {
        source_row(self.sources, index)
    }

    /// Validates every retained native row at its typed observation boundary.
    ///
    /// This is intentionally independent of CSV parsing. It checks the exact
    /// expected row sequence, finite/nonnegative floating planes, population
    /// bounds, subset relations, and independently recomputed aggregates.
    pub fn validate_coverage(
        self,
        expectation: V3FullOutputCoverageExpectation,
    ) -> Result<V3FullOutputCoverageAttestation, V3FullOutputError> {
        if self.rows != expectation.rows {
            return Err(V3FullOutputError::new(format!(
                "v3 Full coverage row-count mismatch: expected={}, actual={}",
                expectation.rows, self.rows
            )));
        }
        let started = Instant::now();
        let mut finite_values_checked = 0u64;
        let mut aggregate_checks = 0u64;
        for index in 0..self.rows {
            let expected_epoch = expectation
                .time_step_stride
                .checked_mul(u64::try_from(index).map_err(|_| {
                    V3FullOutputError::new("v3 Full coverage row index does not fit u64")
                })?)
                .and_then(|delta| expectation.first_time_step.checked_add(delta))
                .ok_or_else(|| {
                    V3FullOutputError::new("v3 Full coverage time-step sequence overflowed")
                })?;
            let row = self.row(index).ok_or_else(|| {
                V3FullOutputError::new(format!("v3 Full coverage native row {index} disappeared"))
            })?;
            if row.epoch() != expected_epoch {
                return Err(V3FullOutputError::new(format!(
                    "v3 Full coverage time-step mismatch at row {index}: expected={expected_epoch}, actual={}",
                    row.epoch()
                )));
            }
            validate_native_row(
                row,
                index,
                expectation.population_ceiling,
                &mut finite_values_checked,
                &mut aggregate_checks,
            )?;
        }
        let external_cells = self
            .rows
            .checked_mul(CURRENT_V1_REGIONAL_COLLECTION_COLUMN)
            .ok_or_else(|| V3FullOutputError::new("v3 Full external-cell count overflowed"))?;
        Ok(V3FullOutputCoverageAttestation {
            rows: self.rows,
            // Regional cells are validated separately while reading the spill.
            native_base_columns: CURRENT_V1_REGIONAL_COLLECTION_COLUMN,
            native_base_cells: external_cells,
            first_time_step: expectation.first_time_step,
            last_time_step: expectation.last_time_step,
            time_step_stride: expectation.time_step_stride,
            population_ceiling: expectation.population_ceiling,
            finite_values_checked,
            aggregate_checks,
            source_resident_bytes: self.source_resident_bytes,
            elapsed: started.elapsed(),
        })
    }

    /// Streams the exact current-v1 Full baseline header and every retained
    /// row. The returned attestation measures only this write/drain operation;
    /// it is evidence, not a parity or speed claim.
    pub fn write_compatible_csv<W: IoWrite, R: BufRead>(
        self,
        writer: W,
        regional: R,
        regional_attestation: &RegionalResistanceOutputAttestation,
    ) -> io::Result<V3FullOutputAttestation> {
        self.write_compatible_csv_with_budget(writer, regional, regional_attestation, 1)
    }

    pub(super) fn write_compatible_csv_with_budget<W: IoWrite, R: BufRead>(
        self,
        writer: W,
        regional: R,
        regional_attestation: &RegionalResistanceOutputAttestation,
        worker_budget: usize,
    ) -> io::Result<V3FullOutputAttestation> {
        let helpers = encoding_threads(self.rows, worker_budget);
        self.write_compatible_csv_with_helpers(
            writer,
            regional,
            regional_attestation,
            helpers,
            std::thread::Builder::new,
        )
    }

    /// `helper_thread` configures each helper before it starts. Tests use it to
    /// make a start fail without exhausting the host.
    fn write_compatible_csv_with_helpers<W: IoWrite, R: BufRead>(
        self,
        mut writer: W,
        mut regional: R,
        regional_attestation: &RegionalResistanceOutputAttestation,
        helpers: usize,
        helper_thread: impl FnMut() -> std::thread::Builder,
    ) -> io::Result<V3FullOutputAttestation> {
        if regional_attestation.rows != self.rows
            || regional_attestation.columns != CFR_START - CURRENT_V1_REGIONAL_COLLECTION_COLUMN + 3
        {
            return Err(invalid_data(
                "regional spill dimensions do not match the Full artifact",
            ));
        }
        let mut regional_hasher = Sha256::new();
        let mut regional_bytes = 0u64;
        let mut regional_line = String::new();
        read_bounded_regional_line(
            &mut regional,
            &mut regional_line,
            canonical_current_v1_full_header_line().len() + 64,
        )?;
        regional_hasher.update(regional_line.as_bytes());
        regional_bytes += regional_line.len() as u64;
        let expected_header = format!(
            "schema_version,time_step,run_id,{}\n",
            canonical_current_v1_full_header_line()
                .split(',')
                .take(CFR_START)
                .skip(CURRENT_V1_REGIONAL_COLLECTION_COLUMN)
                .collect::<Vec<_>>()
                .join(",")
        );
        if regional_line != expected_header {
            return Err(invalid_data(
                "regional spill header differs from the pinned current layout",
            ));
        }
        let started = Instant::now();
        let mut hasher = Sha256::new();
        let mut bytes = 0u64;
        write_hashed(
            &mut writer,
            canonical_current_v1_full_header_line().as_bytes(),
            &mut hasher,
            &mut bytes,
        )?;

        let mut read = |line: &mut String| {
            line.clear();
            if read_bounded_regional_line(&mut regional, line, CURRENT_V1_FULL_COLUMN_COUNT * 512)?
                == 0
            {
                return Err(invalid_data("regional spill is truncated"));
            }
            regional_hasher.update(line.as_bytes());
            regional_bytes += line.len() as u64;
            Ok(())
        };
        let mut max_row_buffer_capacity = 0;
        let mut emit = |encoder: &FullRowEncoder| {
            max_row_buffer_capacity = max_row_buffer_capacity.max(encoder.capacity());
            write_hashed(&mut writer, encoder.as_bytes(), &mut hasher, &mut bytes)
        };
        // A helper that cannot start leaves every row unread, so encode serially.
        if helpers == 0 || !self.stream_parallel(helpers, helper_thread, &mut read, &mut emit)? {
            let mut encoder = FullRowEncoder::new();
            for index in 0..self.rows {
                encoder.clear();
                let row = self.row(index).expect("artifact rows were validated");
                encode_row(&mut encoder, self.identity, row)?;
                read(&mut regional_line)?;
                finish_row(&mut encoder, self.identity, row, &regional_line)?;
                emit(&encoder)?;
            }
        }
        regional_line.clear();
        if read_bounded_regional_line(
            &mut regional,
            &mut regional_line,
            CURRENT_V1_FULL_COLUMN_COUNT * 512,
        )? != 0
            || regional_bytes != regional_attestation.bytes
            || format!("{:x}", regional_hasher.finalize()) != regional_attestation.sha256
        {
            return Err(invalid_data(
                "regional spill row count, byte count or hash mismatch",
            ));
        }
        writer.flush()?;

        let first_time_step = self.row(0).expect("nonempty artifact").epoch();
        let last_time_step = self.row(self.rows - 1).expect("nonempty artifact").epoch();
        Ok(V3FullOutputAttestation {
            schema_version: CURRENT_V1_FULL_SCHEMA_VERSION,
            policy_option: self.identity.policy_option(),
            run_id: self.identity.run_id(),
            rows: self.rows,
            columns: CURRENT_V1_FULL_COLUMN_COUNT,
            first_time_step,
            last_time_step,
            bytes,
            sha256: format!("{:x}", hasher.finalize()),
            header_sha256: CURRENT_V1_FULL_HEADER_SHA256,
            source_resident_bytes: self.source_resident_bytes,
            max_row_buffer_capacity,
            elapsed: started.elapsed(),
        })
    }

    // Only immutable native rows and owned buffers cross the thread boundary.
    // One extra slot lets the caller overlap I/O and hashing even with one helper.
    // Returns false, before any row is read or emitted, if a helper cannot start.
    fn stream_parallel(
        self,
        helpers: usize,
        mut helper_thread: impl FnMut() -> std::thread::Builder,
        mut read: impl FnMut(&mut String) -> io::Result<()>,
        mut emit: impl FnMut(&FullRowEncoder) -> io::Result<()>,
    ) -> io::Result<bool> {
        use std::sync::mpsc::sync_channel;

        std::thread::scope(|scope| {
            let mut lanes = Vec::with_capacity(helpers);
            let mut free = Vec::with_capacity(helpers + 1);
            free.push(RowBuffers::new());
            for _ in 0..helpers {
                let (submit, jobs) = sync_channel::<(usize, RowBuffers, io::Result<()>)>(2);
                let (complete, results) = sync_channel(2);
                let started = helper_thread().spawn_scoped(scope, move || {
                    while let Ok((index, mut buffers, input)) = jobs.recv() {
                        let row = self.row(index).expect("artifact rows were validated");
                        let result = buffers.encode(self.identity, row, input);
                        if complete.send(result.map(|()| buffers)).is_err() {
                            break;
                        }
                    }
                });
                if started.is_err() {
                    // Dropping the lanes stops the helpers already started, and
                    // the scope joins them before the caller encodes serially.
                    return Ok(false);
                }
                lanes.push((submit, results));
                free.push(RowBuffers::new());
            }

            // Each helper has at most two outstanding jobs. On error, dropping
            // the lanes disconnects both channels before the scope joins workers.
            let mut submitted = 0;
            let mut draining = false;
            for index in 0..self.rows {
                while !draining && submitted < self.rows && !free.is_empty() {
                    let mut buffers = free.pop().expect("available row slot");
                    let input = read(&mut buffers.regional);
                    // Stop read-ahead on a failed read or an exceptionally large
                    // spill. Only one such line can be live, even for hostile data.
                    draining = input.is_err() || buffers.regional.len() > MAX_POOLED_SPILL_BYTES;
                    lanes[submitted % helpers]
                        .0
                        .send((submitted, buffers, input))
                        .map_err(|_| invalid_data("Full row encoder disconnected"))?;
                    submitted += 1;
                }
                let mut buffers = lanes[index % helpers]
                    .1
                    .recv()
                    .map_err(|_| invalid_data("Full row encoder disconnected"))??;
                emit(&buffers.encoder)?;
                if draining && index + 1 == submitted {
                    buffers = RowBuffers::new();
                    draining = false;
                }
                free.push(buffers);
            }
            Ok(true)
        })
    }
}

// Short runs keep the serial path. The caller occupies one CPU doing ordered
// I/O and both hashes. Bound workspace independently of machine size and passes.
const MAX_ENCODING_THREADS: usize = 4;
const MAX_POOLED_SPILL_BYTES: usize = 512 * 1024;

fn encoding_threads(rows: usize, budget: usize) -> usize {
    if rows < 16 || budget <= 1 {
        return 0;
    }
    let available = std::thread::available_parallelism().map_or(1, |n| n.get());
    (budget.min(available) - 1).min(MAX_ENCODING_THREADS)
}

struct RowBuffers {
    encoder: FullRowEncoder,
    regional: String,
}

impl RowBuffers {
    fn new() -> Self {
        Self {
            encoder: FullRowEncoder::new(),
            regional: String::new(),
        }
    }

    fn encode(
        &mut self,
        identity: V3FullOutputIdentity,
        row: V3FullOutputRow<'_>,
        input: io::Result<()>,
    ) -> io::Result<()> {
        self.encoder.clear();
        encode_row(&mut self.encoder, identity, row)?;
        // The serial writer checks the base projection before reading the spill.
        input?;
        finish_row(&mut self.encoder, identity, row, &self.regional)
    }
}

/// Append the validated regional spill row and the 30-day outcome counts, then
/// end the line.
fn finish_row(
    encoder: &mut FullRowEncoder,
    identity: V3FullOutputIdentity,
    row: V3FullOutputRow<'_>,
    regional_line: &str,
) -> io::Result<()> {
    let mut fields = regional_line.trim_end_matches('\n').splitn(4, ',');
    let schema = fields.next();
    let epoch = fields.next().and_then(|value| value.parse::<u64>().ok());
    let run_id = fields.next().and_then(|value| value.parse::<u32>().ok());
    let suffix = fields.next().unwrap_or_default();
    let mut cells = suffix.split(',');
    if schema != Some(REGIONAL_RESISTANCE_SCHEMA_VERSION)
        || epoch != Some(row.epoch())
        || run_id != Some(identity.run_id())
        || cells.next() != Some("1")
    {
        return Err(invalid_data(
            "regional spill identity, epoch or collection flag mismatch",
        ));
    }
    let groups = V1_OUTPUT_REGION_COUNT * V1_FULL_COMPAT_BACTERIA_COUNT;
    for _ in 0..groups {
        let infected = cells
            .next()
            .ok_or_else(|| invalid_data("regional spill infected cell missing"))?;
        let infected_count = infected
            .parse::<u64>()
            .map_err(|_| invalid_data("regional infected count is invalid"))?;
        for _ in 0..V1_FULL_COMPAT_DRUG_COUNT {
            let positive = cells
                .next()
                .ok_or_else(|| invalid_data("regional spill positive cell missing"))?;
            let sum = cells
                .next()
                .ok_or_else(|| invalid_data("regional spill sum cell missing"))?;
            // Two exact zero fields satisfy the bounds for every infected count.
            if positive == "0" && sum == "0" {
                continue;
            }
            let positive_count = positive
                .parse::<u64>()
                .map_err(|_| invalid_data("regional positive count is invalid"))?;
            let sum_value = sum
                .parse::<f64>()
                .map_err(|_| invalid_data("regional sum is invalid"))?;
            if positive_count > infected_count
                || !sum_value.is_finite()
                || sum_value < 0.0
                || sum_value > positive_count as f64
            {
                return Err(invalid_data(
                    "regional spill values exceed their observation bounds",
                ));
            }
        }
    }
    if cells.next().is_some() {
        return Err(invalid_data("regional spill has extra columns"));
    }
    // The flag is exactly "1" and all other fields were already text.
    // Copy their original spelling, including signs and exponents, in one pass.
    encoder.separator();
    encoder.line.push_str(suffix);
    encoder.columns += 1 + groups * (1 + 2 * V1_FULL_COMPAT_DRUG_COUNT);
    encoder.push_u64_cells(row.daily.case_fatality_counts());
    for field in ILLNESS_FIELDS {
        encoder.push_u64(row.daily.scalar(field));
    }
    encoder.push_u64_cells(row.daily.external_counts());
    if let Some(sti) = row.daily.sti {
        for counts in &sti.0 {
            encoder.push_u64_vector(counts);
        }
    } else {
        for _ in super::sti::COLUMNS {
            encoder.push_zero_vector(super::sti::WIDTH);
        }
    }
    if let Some(bone) = row.daily.bone {
        encoder.push_u64_vector(&bone.0);
    } else {
        encoder.push_zero_vector(super::bone_joint::WIDTH);
    }
    if let Some(cd) = row.daily.cdi {
        encoder.push_u64_vector(&cd.0);
    } else {
        encoder.push_zero_vector(2);
    }
    encoder.push_u64_cells(row.daily.infection_acquisition_events_by_syndrome());
    if let Some(blood) = row.daily.bloodstream {
        encoder.push_u64_vector(&blood.0);
    } else {
        encoder.push_zero_vector(2);
    }
    if let Some(episodes) = row.daily.pathways {
        encoder.push_u64_vector(&episodes.0);
    } else {
        encoder.push_zero_vector(2);
    }
    for field in CARE_FIELDS {
        encoder.push_u64(row.daily.scalar(field));
    }
    if let Some(episodes) = row.daily.pathways {
        encoder.push_u64_vector(&episodes.1);
        encoder.push_u64_vector(&episodes.2);
    } else {
        encoder.push_zero_vector(2);
        encoder.push_zero_vector(2);
    }
    encoder.finish()
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct V3FullOutputAttestation {
    pub schema_version: u64,
    pub policy_option: u8,
    pub run_id: u32,
    pub rows: usize,
    pub columns: usize,
    pub first_time_step: u64,
    pub last_time_step: u64,
    pub bytes: u64,
    pub sha256: String,
    pub header_sha256: &'static str,
    pub source_resident_bytes: usize,
    pub max_row_buffer_capacity: usize,
    pub elapsed: Duration,
}

pub fn canonical_v1_full_header_line() -> &'static str {
    static HEADER: OnceLock<String> = OnceLock::new();
    HEADER.get_or_init(|| {
        // The previous layout predates the diagnostic collection flag and
        // regional suffix. Its independent digest below guards the projection.
        let names = canonical_current_v1_full_header_line()
            .split(',')
            .take(CURRENT_V1_REGIONAL_COLLECTION_COLUMN)
            .enumerate();
        let mut header = String::new();
        let mut columns = 0usize;
        for (index, name) in names {
            if index == CURRENT_V1_DIAGNOSTIC_COLLECTION_COLUMN {
                continue;
            }
            if columns != 0 {
                header.push(',');
            }
            assert!(!name.is_empty(), "v1 Full header contains an empty field");
            assert!(
                !name.contains(',') && !name.contains('\r') && !name.contains('\n'),
                "v1 Full header contains a non-canonical field"
            );
            header.push_str(name);
            columns += 1;
        }
        assert_eq!(columns, V1_FULL_COMPAT_COLUMN_COUNT);
        header.push('\n');
        let actual = format!("{:x}", Sha256::digest(header.as_bytes()));
        assert_eq!(actual, V1_FULL_COMPAT_HEADER_SHA256);
        header
    })
}

/// Current Full header, including the schema-18 additions.
pub fn canonical_current_v1_full_header_line() -> &'static str {
    static VALIDATED: OnceLock<()> = OnceLock::new();
    VALIDATED.get_or_init(|| {
        assert!(CURRENT_V1_FULL_HEADER.ends_with('\n'));
        assert_eq!(
            CURRENT_V1_FULL_HEADER
                .bytes()
                .filter(|&b| b == b'\n')
                .count(),
            1
        );
        assert!(!CURRENT_V1_FULL_HEADER.contains('\r'));
        let columns = CURRENT_V1_FULL_HEADER.trim_end_matches('\n').split(',');
        assert_eq!(columns.clone().count(), CURRENT_V1_FULL_COLUMN_COUNT);
        assert!(columns.into_iter().all(|name| !name.is_empty()));
        let actual = format!("{:x}", Sha256::digest(CURRENT_V1_FULL_HEADER.as_bytes()));
        assert_eq!(actual, CURRENT_V1_FULL_HEADER_SHA256);
    });
    CURRENT_V1_FULL_HEADER
}

fn validate_layouts(sources: V3FullOutputSources<'_>) -> Result<(), V3FullOutputError> {
    let daily = sources.daily.layout();
    let activity = sources.activity.layout();
    let testing = sources.testing.layout();
    let infection_context = sources.infection_context.layout();
    let current_state = sources.current_state.layout();
    let resistance = sources.resistance.layout();
    let genotype_detail = sources.genotype_detail.layout();

    let dimensions = [
        (
            "daily bacteria",
            daily.bacteria_count(),
            V1_FULL_COMPAT_BACTERIA_COUNT,
        ),
        (
            "activity bacteria",
            activity.bacteria_count(),
            V1_FULL_COMPAT_BACTERIA_COUNT,
        ),
        (
            "testing bacteria",
            testing.bacteria_count(),
            V1_FULL_COMPAT_BACTERIA_COUNT,
        ),
        (
            "infection-context bacteria",
            infection_context.bacteria_count(),
            V1_FULL_COMPAT_BACTERIA_COUNT,
        ),
        (
            "current-state bacteria",
            current_state.bacteria_count(),
            V1_FULL_COMPAT_BACTERIA_COUNT,
        ),
        (
            "resistance bacteria",
            resistance.bacteria_count(),
            V1_FULL_COMPAT_BACTERIA_COUNT,
        ),
        (
            "genotype-detail bacteria",
            genotype_detail.bacteria_count(),
            V1_FULL_COMPAT_BACTERIA_COUNT,
        ),
        (
            "current-state drugs",
            current_state.drug_count(),
            V1_FULL_COMPAT_DRUG_COUNT,
        ),
        (
            "resistance drugs",
            resistance.drug_count(),
            V1_FULL_COMPAT_DRUG_COUNT,
        ),
        (
            "genotype-detail drugs",
            genotype_detail.drug_count(),
            V1_FULL_COMPAT_DRUG_COUNT,
        ),
        (
            "genotype-detail mechanisms",
            genotype_detail.mechanism_count(),
            V1_FULL_COMPAT_MECHANISM_COUNT,
        ),
    ];
    for (name, actual, expected) in dimensions {
        if actual != expected {
            return Err(V3FullOutputError::new(format!(
                "v3 Full {name} dimension mismatch: expected={expected}, actual={actual}"
            )));
        }
    }
    Ok(())
}

fn checked_native_sum<I>(values: I, row: usize, label: &str) -> Result<u64, V3FullOutputError>
where
    I: IntoIterator<Item = u64>,
{
    values.into_iter().try_fold(0u64, |total, value| {
        total.checked_add(value).ok_or_else(|| {
            V3FullOutputError::new(format!(
                "v3 Full native aggregate overflow for {label} at row {row}"
            ))
        })
    })
}

fn native_equal(
    actual: u64,
    expected: u64,
    row: usize,
    label: &str,
    checks: &mut u64,
) -> Result<(), V3FullOutputError> {
    *checks = checks
        .checked_add(1)
        .ok_or_else(|| V3FullOutputError::new("v3 Full native aggregate-check count overflowed"))?;
    if actual != expected {
        return Err(V3FullOutputError::new(format!(
            "v3 Full native aggregate mismatch for {label} at row {row}: expected={expected}, actual={actual}"
        )));
    }
    Ok(())
}

fn native_subset(
    subset: u64,
    superset: u64,
    row: usize,
    label: &str,
    checks: &mut u64,
) -> Result<(), V3FullOutputError> {
    *checks = checks
        .checked_add(1)
        .ok_or_else(|| V3FullOutputError::new("v3 Full native aggregate-check count overflowed"))?;
    if subset > superset {
        return Err(V3FullOutputError::new(format!(
            "v3 Full native subset violation for {label} at row {row}: subset={subset}, superset={superset}"
        )));
    }
    Ok(())
}

fn validate_native_floats<I>(
    values: I,
    row: usize,
    label: &str,
    checked: &mut u64,
) -> Result<(), V3FullOutputError>
where
    I: IntoIterator<Item = f64>,
{
    for value in values {
        *checked = checked.checked_add(1).ok_or_else(|| {
            V3FullOutputError::new("v3 Full native finite-value count overflowed")
        })?;
        if !value.is_finite() || value < 0.0 {
            return Err(V3FullOutputError::new(format!(
                "v3 Full native {label} value is nonfinite or negative at row {row}"
            )));
        }
    }
    Ok(())
}

fn validate_native_row(
    row: V3FullOutputRow<'_>,
    row_index: usize,
    population_ceiling: u64,
    finite_values_checked: &mut u64,
    aggregate_checks: &mut u64,
) -> Result<(), V3FullOutputError> {
    let daily = row.daily;
    let current = row.current_state;
    let population = daily.scalar(DailyScalar::TotalPopulation);
    if let Some(totals) = daily.pathways {
        for group in totals
            .2
            .chunks_exact(super::resistant_case_fatality::AST_STRIDE)
        {
            native_equal(
                checked_native_sum([group[1], group[3]], row_index, "AST cases")?,
                group[0],
                row_index,
                "complete follow-up for first AST orders",
                aggregate_checks,
            )?;
            for pair in group[1..].chunks_exact(2) {
                native_subset(
                    pair[1],
                    pair[0],
                    row_index,
                    "AST deaths within cases",
                    aggregate_checks,
                )?;
            }
        }
    }
    for pair in daily.case_fatality_counts().chunks_exact(2) {
        native_subset(
            pair[1],
            pair[0],
            row_index,
            "30-day deaths within the acquisition cohort",
            aggregate_checks,
        )?;
    }
    native_subset(
        population,
        population_ceiling,
        row_index,
        "total population ceiling",
        aggregate_checks,
    )?;
    for (field, label) in [
        (DailyScalar::NumberInHospital, "hospital population"),
        (
            DailyScalar::NumberSeverelyImmunosuppressed,
            "severely immunosuppressed population",
        ),
        (DailyScalar::NumberWithSepsis, "sepsis population"),
        (
            DailyScalar::TotalCurrentlyInfected,
            "currently infected population",
        ),
        (
            DailyScalar::CurrentlyTakingDrugCount,
            "currently treated population",
        ),
    ] {
        native_subset(
            daily.scalar(field),
            population,
            row_index,
            label,
            aggregate_checks,
        )?;
    }
    native_subset(
        daily.scalar(DailyScalar::Infected10DaysCount),
        daily.scalar(DailyScalar::TotalCurrentlyInfected),
        row_index,
        "infected over ten days",
        aggregate_checks,
    )?;
    native_subset(
        daily.scalar(DailyScalar::Infected21DaysCount),
        daily.scalar(DailyScalar::Infected10DaysCount),
        row_index,
        "infected over twenty-one days",
        aggregate_checks,
    )?;
    native_subset(
        current.with_resistance_people(),
        population,
        row_index,
        "people with resistance",
        aggregate_checks,
    )?;
    native_subset(
        current.infected_and_on_drug_people(),
        daily.scalar(DailyScalar::TotalCurrentlyInfected),
        row_index,
        "infected people on drug",
        aggregate_checks,
    )?;
    native_subset(
        daily.scalar(DailyScalar::TakingTwoDrugsCount),
        daily.scalar(DailyScalar::CurrentlyTakingDrugCount),
        row_index,
        "people taking two drugs",
        aggregate_checks,
    )?;

    let drug_context_total = checked_native_sum(
        [
            DailyScalar::CurrentlyTakingDrugCountEmpiric,
            DailyScalar::CurrentlyTakingDrugCountTargeted,
            DailyScalar::CurrentlyTakingDrugCountProphylaxis,
            DailyScalar::CurrentlyTakingDrugCountOther,
        ]
        .into_iter()
        .map(|field| daily.scalar(field)),
        row_index,
        "current treatment contexts",
    )?;
    native_equal(
        daily.scalar(DailyScalar::CurrentlyTakingDrugCount),
        drug_context_total,
        row_index,
        "current treatment contexts",
        aggregate_checks,
    )?;
    let other_context_total = checked_native_sum(
        [
            DailyScalar::CurrentlyTakingDrugCountOtherNoActiveModelledInfection,
            DailyScalar::CurrentlyTakingDrugCountOtherActiveAsymptomaticModelledBacterialInfection,
            DailyScalar::CurrentlyTakingDrugCountOtherUnknownOrLegacy,
        ]
        .into_iter()
        .map(|field| daily.scalar(field))
        .chain([daily.external_counts()[12]]),
        row_index,
        "other treatment contexts",
    )?;
    native_equal(
        daily.scalar(DailyScalar::CurrentlyTakingDrugCountOther),
        other_context_total,
        row_index,
        "other treatment contexts",
        aggregate_checks,
    )?;

    let daily_death_causes = checked_native_sum(
        [
            DailyScalar::DeathsBackground,
            DailyScalar::DeathsSepsis,
            DailyScalar::DeathsInfectionNonSepsis,
            DailyScalar::DeathsDrugToxicity,
        ]
        .into_iter()
        .map(|field| daily.scalar(field)),
        row_index,
        "daily death causes",
    )?;
    native_equal(
        daily.scalar(DailyScalar::TotalDeaths),
        daily_death_causes,
        row_index,
        "daily death causes",
        aggregate_checks,
    )?;
    // The risk sets precede deaths. The existing population stock follows them.
    let before_deaths = checked_native_sum(
        [population, daily_death_causes],
        row_index,
        "population before mortality",
    )?;
    let hospital = daily.scalar(DailyScalar::InHospitalBeforeMortality);
    let infected = daily.scalar(DailyScalar::InHospitalWithActiveInfection);
    let serious = daily.scalar(DailyScalar::WithSeriousUnderlyingIllness);
    let serious_inpatients = daily.scalar(DailyScalar::InHospitalWithSeriousUnderlyingIllness);
    let background = daily.scalar(DailyScalar::DeathsBackgroundInHospital);
    let background_infected =
        daily.scalar(DailyScalar::DeathsBackgroundInHospitalWithActiveInfection);
    let infection_deaths = daily.scalar(DailyScalar::DeathsInfectionInHospital);
    for (count, total, label) in [
        (hospital, before_deaths, "inpatients before mortality"),
        (infected, hospital, "infected inpatients"),
        (
            serious,
            before_deaths,
            "people with serious underlying illness",
        ),
        (
            serious_inpatients,
            serious.min(hospital),
            "seriously ill inpatients",
        ),
        (
            background,
            daily.scalar(DailyScalar::DeathsBackground).min(hospital),
            "inpatient background deaths",
        ),
        (
            background_infected,
            background.min(infected),
            "infected inpatient background deaths",
        ),
        (
            infection_deaths,
            (daily.scalar(DailyScalar::DeathsSepsis)
                + daily.scalar(DailyScalar::DeathsInfectionNonSepsis))
            .min(hospital.saturating_sub(background)),
            "inpatient infection deaths",
        ),
        (
            daily.scalar(DailyScalar::DeathsWithSeriousUnderlyingIllness),
            serious.min(daily_death_causes),
            "deaths with serious underlying illness",
        ),
    ] {
        native_subset(count, total, row_index, label, aggregate_checks)?;
    }
    let ext = daily.external_counts();
    for (n, limit, label) in [
        (
            ext[17],
            daily.scalar(DailyScalar::DeathsBackground),
            "excess serious illness deaths",
        ),
        (
            ext[13],
            ext[14],
            "concurrent ordinary and external treatment",
        ),
        (ext[16], ext[15], "restricted antibiotic exposure"),
        (
            ext[15],
            daily.scalar(DailyScalar::CurrentlyTakingDrugCount),
            "antibiotic exposure",
        ),
        (ext[19], ext[18], "recovered without prescription"),
        (ext[20], ext[18], "recovered without exposure"),
        (ext[21], ext[18], "nonsevere recoveries"),
        (ext[22], ext[21], "nonsevere without prescription"),
        (ext[23], ext[21], "nonsevere without exposure"),
    ] {
        native_subset(n, limit, row_index, label, aggregate_checks)?;
    }
    native_equal(
        checked_native_sum([ext[14], ext[12]], row_index, "exposure partition")?,
        daily.scalar(DailyScalar::CurrentlyTakingDrugCount),
        row_index,
        "exposure partition",
        aggregate_checks,
    )?;
    let trailing_death_causes = checked_native_sum(
        [
            daily.deaths_background_past_year(),
            daily.deaths_sepsis_past_year(),
            daily.deaths_infection_non_sepsis_past_year(),
            daily.deaths_drug_toxicity_past_year(),
        ],
        row_index,
        "trailing death causes",
    )?;
    native_equal(
        daily.deaths_past_year(),
        trailing_death_causes,
        row_index,
        "trailing death causes",
        aggregate_checks,
    )?;

    let regional_age = current.living_by_region_age();
    let regional_age_total = checked_native_sum(
        regional_age.iter().copied(),
        row_index,
        "regional-age population",
    )?;
    native_equal(
        population,
        regional_age_total,
        row_index,
        "regional-age population",
        aggregate_checks,
    )?;
    let hospitalized = current.hospitalized_by_region();
    native_equal(
        daily.scalar(DailyScalar::NumberInHospital),
        checked_native_sum(
            hospitalized.iter().copied(),
            row_index,
            "regional hospital population",
        )?,
        row_index,
        "regional hospital population",
        aggregate_checks,
    )?;
    for region in 0..V1_OUTPUT_REGION_COUNT {
        let start = region * V1_OUTPUT_AGE_GROUP_COUNT;
        let living = checked_native_sum(
            regional_age[start..start + V1_OUTPUT_AGE_GROUP_COUNT]
                .iter()
                .copied(),
            row_index,
            "one regional population",
        )?;
        native_subset(
            hospitalized[region],
            living,
            row_index,
            "regional hospital population",
            aggregate_checks,
        )?;
    }

    let infections = daily.by_bacteria(DailyBacteriaCount::Infections);
    let microbiome = daily.by_bacteria(DailyBacteriaCount::MicrobiomePresence);
    let resistant_microbiome = daily.by_bacteria(DailyBacteriaCount::MicrobiomeResistantPresence);
    let carrier = row
        .infection_context
        .by_bacteria(DailyInfectionContextField::CarrierInfections);
    let non_carrier = row
        .infection_context
        .by_bacteria(DailyInfectionContextField::NonCarrierInfections);
    let hospital = row
        .infection_context
        .by_bacteria(DailyInfectionContextField::CurrentlyHospitalizedInfections);
    let community = row
        .infection_context
        .by_bacteria(DailyInfectionContextField::CurrentlyCommunityInfections);
    let resistant_carrier = row
        .infection_context
        .by_bacteria(DailyInfectionContextField::ResistantCarrierInfections);
    let resistant_non_carrier = row
        .infection_context
        .by_bacteria(DailyInfectionContextField::ResistantNonCarrierInfections);
    let resistant_hospital = row
        .infection_context
        .by_bacteria(DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections);
    let resistant_community = row
        .infection_context
        .by_bacteria(DailyInfectionContextField::ResistantCurrentlyCommunityInfections);
    let identified = row
        .testing
        .by_bacteria(DailyTestingField::IdentifiedInfections);
    let resistance_tested = row
        .testing
        .by_bacteria(DailyTestingField::ResistanceTestedInfections);
    for bacteria in 0..V1_FULL_COMPAT_BACTERIA_COUNT {
        native_subset(
            infections[bacteria],
            population,
            row_index,
            "per-bacterium infections",
            aggregate_checks,
        )?;
        native_subset(
            microbiome[bacteria],
            population,
            row_index,
            "per-bacterium carriage",
            aggregate_checks,
        )?;
        native_subset(
            resistant_microbiome[bacteria],
            microbiome[bacteria],
            row_index,
            "resistant carriage",
            aggregate_checks,
        )?;
        native_equal(
            infections[bacteria],
            checked_native_sum(
                [carrier[bacteria], non_carrier[bacteria]],
                row_index,
                "carrier infection split",
            )?,
            row_index,
            "carrier infection split",
            aggregate_checks,
        )?;
        native_equal(
            infections[bacteria],
            checked_native_sum(
                [hospital[bacteria], community[bacteria]],
                row_index,
                "care-setting infection split",
            )?,
            row_index,
            "care-setting infection split",
            aggregate_checks,
        )?;
        native_equal(
            checked_native_sum(
                [resistant_carrier[bacteria], resistant_non_carrier[bacteria]],
                row_index,
                "resistant carrier split",
            )?,
            checked_native_sum(
                [resistant_hospital[bacteria], resistant_community[bacteria]],
                row_index,
                "resistant care split",
            )?,
            row_index,
            "resistant infection context agreement",
            aggregate_checks,
        )?;
        for (subset, superset, label) in [
            (
                resistant_carrier[bacteria],
                carrier[bacteria],
                "resistant carrier",
            ),
            (
                resistant_non_carrier[bacteria],
                non_carrier[bacteria],
                "resistant non-carrier",
            ),
            (
                resistant_hospital[bacteria],
                hospital[bacteria],
                "resistant hospital",
            ),
            (
                resistant_community[bacteria],
                community[bacteria],
                "resistant community",
            ),
        ] {
            native_subset(subset, superset, row_index, label, aggregate_checks)?;
        }
        native_subset(
            resistance_tested[bacteria],
            identified[bacteria],
            row_index,
            "resistance-tested infections",
            aggregate_checks,
        )?;
    }

    let acquisitions = daily.by_bacteria(DailyBacteriaCount::NewlyInfected);
    let preexisting_carrier =
        daily.infection_acquisition_events_in_preexisting_carriers_by_bacteria();
    let preexisting_non_carrier =
        daily.infection_acquisition_events_in_preexisting_non_carriers_by_bacteria();
    let any_r_carrier =
        daily.infection_acquisition_events_with_any_r_in_preexisting_carriers_by_bacteria();
    let any_r_non_carrier =
        daily.infection_acquisition_events_with_any_r_in_preexisting_non_carriers_by_bacteria();
    let acquired_carrier = daily.infection_acquisition_events_carrier_at_acquisition_by_bacteria();
    let acquired_non_carrier =
        daily.infection_acquisition_events_non_carrier_at_acquisition_by_bacteria();
    let home_regions = daily.infection_acquisition_events_by_bacteria_home_region();
    let any_r_hospital = daily.infection_acquisition_events_with_any_r_hospital_by_bacteria();
    let any_r_community = daily.infection_acquisition_events_with_any_r_community_by_bacteria();
    for bacteria in 0..V1_FULL_COMPAT_BACTERIA_COUNT {
        native_equal(
            acquisitions[bacteria],
            checked_native_sum(
                [
                    preexisting_carrier[bacteria],
                    preexisting_non_carrier[bacteria],
                ],
                row_index,
                "preexisting-carriage acquisitions",
            )?,
            row_index,
            "preexisting-carriage acquisitions",
            aggregate_checks,
        )?;
        native_equal(
            acquisitions[bacteria],
            checked_native_sum(
                [acquired_carrier[bacteria], acquired_non_carrier[bacteria]],
                row_index,
                "acquisition-carriage events",
            )?,
            row_index,
            "acquisition-carriage events",
            aggregate_checks,
        )?;
        let start = bacteria * V1_OUTPUT_REGION_COUNT;
        native_equal(
            acquisitions[bacteria],
            checked_native_sum(
                home_regions[start..start + V1_OUTPUT_REGION_COUNT]
                    .iter()
                    .copied(),
                row_index,
                "home-region acquisitions",
            )?,
            row_index,
            "home-region acquisitions",
            aggregate_checks,
        )?;
        native_equal(
            checked_native_sum(
                [any_r_carrier[bacteria], any_r_non_carrier[bacteria]],
                row_index,
                "any-R carrier acquisitions",
            )?,
            checked_native_sum(
                [any_r_hospital[bacteria], any_r_community[bacteria]],
                row_index,
                "any-R care acquisitions",
            )?,
            row_index,
            "any-R acquisition contexts",
            aggregate_checks,
        )?;
    }

    let deaths = daily.by_bacteria(DailyBacteriaCount::Deaths);
    let death_hospital = daily.deaths_hospital_acquired_by_bacteria();
    let death_community = daily.deaths_community_acquired_by_bacteria();
    let death_regions = daily.deaths_infected_by_bacteria_region();
    for bacteria in 0..V1_FULL_COMPAT_BACTERIA_COUNT {
        native_equal(
            deaths[bacteria],
            checked_native_sum(
                [death_hospital[bacteria], death_community[bacteria]],
                row_index,
                "death acquisition settings",
            )?,
            row_index,
            "death acquisition settings",
            aggregate_checks,
        )?;
        let start = bacteria * V1_OUTPUT_REGION_COUNT;
        // S22/S07/S08 include only qualifying non-background causes, while
        // S57 is the all-cause infected-death plane. Background death can
        // therefore make the regional plane strictly larger.
        native_subset(
            deaths[bacteria],
            checked_native_sum(
                death_regions[start..start + V1_OUTPUT_REGION_COUNT]
                    .iter()
                    .copied(),
                row_index,
                "death regions",
            )?,
            row_index,
            "qualifying deaths within all-cause infected death regions",
            aggregate_checks,
        )?;
    }
    let regional_cause_totals = [
        daily.scalar(DailyScalar::DeathsBackground),
        daily.deaths_sepsis_model_scope(),
        daily.deaths_infection_non_sepsis_model_scope(),
        daily.scalar(DailyScalar::DeathsDrugToxicity),
    ];
    for (cause, expected) in regional_cause_totals.into_iter().enumerate() {
        native_equal(
            expected,
            checked_native_sum(
                (0..V1_OUTPUT_REGION_COUNT)
                    .map(|region| daily.deaths_by_region()[region * 4 + cause]),
                row_index,
                "regional cause",
            )?,
            row_index,
            "regional scoped cause",
            aggregate_checks,
        )?;
        for region in 0..V1_OUTPUT_REGION_COUNT {
            native_equal(
                daily.deaths_by_region()[region * 4 + cause],
                checked_native_sum(
                    (0..V1_OUTPUT_AGE_GROUP_COUNT).map(|age| {
                        daily.deaths_by_region_age()
                            [(region * V1_OUTPUT_AGE_GROUP_COUNT + age) * 4 + cause]
                    }),
                    row_index,
                    "regional age cause",
                )?,
                row_index,
                "regional scoped age cause",
                aggregate_checks,
            )?;
        }
    }
    let regional_death_scope = checked_native_sum(
        [
            daily.scalar(DailyScalar::DeathsBackground),
            daily.scalar(DailyScalar::DeathsDrugToxicity),
            daily.deaths_sepsis_model_scope(),
            daily.deaths_infection_non_sepsis_model_scope(),
        ],
        row_index,
        "regional scoped death causes",
    )?;
    native_equal(
        regional_death_scope,
        checked_native_sum(
            daily.deaths_by_region().iter().copied(),
            row_index,
            "regional deaths",
        )?,
        row_index,
        "regional deaths",
        aggregate_checks,
    )?;
    native_equal(
        regional_death_scope,
        checked_native_sum(
            daily.deaths_by_region_age().iter().copied(),
            row_index,
            "regional-age deaths",
        )?,
        row_index,
        "regional-age deaths",
        aggregate_checks,
    )?;

    for (&effective, &exposed) in current
        .effective_exposed_infection_days()
        .iter()
        .zip(current.exposed_infection_days())
    {
        native_subset(
            effective,
            exposed,
            row_index,
            "effective infection-day exposure",
            aggregate_checks,
        )?;
    }
    let infected_people_by_syndrome = checked_native_sum(
        current.infected_people_by_syndrome().iter().copied(),
        row_index,
        "infected people by syndrome",
    )?;
    for bacteria in 0..V1_FULL_COMPAT_BACTERIA_COUNT {
        let start = bacteria * 10;
        native_equal(
            infections[bacteria],
            checked_native_sum(
                current.infections_by_bacteria_syndrome()[start..start + 10]
                    .iter()
                    .copied(),
                row_index,
                "infection syndrome assignments",
            )?,
            row_index,
            "infection syndrome assignments",
            aggregate_checks,
        )?;
    }
    let infections_with_syndrome = checked_native_sum(
        current.infections_by_bacteria_syndrome().iter().copied(),
        row_index,
        "infection syndrome assignments",
    )?;
    // Official v1 counts B08 only across the clinical reporting scope (H.
    // pylori excluded), S81 once per living person across every bacterium,
    // and S83 once per active (person, bacterium) record. They therefore form
    // subset relationships, not an equality: B08 <= S81 <= S83.
    native_subset(
        daily.scalar(DailyScalar::TotalCurrentlyInfected),
        infected_people_by_syndrome,
        row_index,
        "clinical infection people within syndrome-assigned people",
        aggregate_checks,
    )?;
    native_subset(
        infected_people_by_syndrome,
        infections_with_syndrome,
        row_index,
        "syndrome-assigned people within infection records",
        aggregate_checks,
    )?;
    native_subset(
        infected_people_by_syndrome,
        population,
        row_index,
        "infected people by syndrome",
        aggregate_checks,
    )?;
    let on_drug = current.on_drug_by_drug();
    let regional_drug = current.on_drug_by_region_drug();
    for drug in 0..V1_FULL_COMPAT_DRUG_COUNT {
        native_subset(
            on_drug[drug],
            population,
            row_index,
            "on-drug stock",
            aggregate_checks,
        )?;
        native_equal(
            on_drug[drug],
            checked_native_sum(
                (0..V1_OUTPUT_REGION_COUNT)
                    .map(|region| regional_drug[region * V1_FULL_COMPAT_DRUG_COUNT + drug]),
                row_index,
                "regional on-drug stock",
            )?,
            row_index,
            "regional on-drug stock",
            aggregate_checks,
        )?;
    }

    let resistant_infection = row
        .resistance
        .positive_by_pair(ResistanceCompartment::Infection);
    let hospitalized_resistant = row.resistance.hospitalized_positive_by_pair();
    for pair in 0..resistant_infection.len() {
        native_subset(
            hospitalized_resistant[pair],
            resistant_infection[pair],
            row_index,
            "hospitalized resistant infections",
            aggregate_checks,
        )?;
    }
    for field in DailyActivityField::ALL {
        validate_native_floats(
            row.activity.by_bacteria(field).iter().copied(),
            row_index,
            "activity",
            finite_values_checked,
        )?;
    }
    for compartment in [
        ResistanceCompartment::Infection,
        ResistanceCompartment::Microbiome,
    ] {
        validate_native_floats(
            row.resistance.sum_by_pair(compartment).iter().copied(),
            row_index,
            "resistance sum",
            finite_values_checked,
        )?;
    }
    validate_native_floats(
        row.resistance
            .hospital_acquired_sum_by_pair()
            .iter()
            .copied(),
        row_index,
        "hospital-acquired resistance sum",
        finite_values_checked,
    )?;
    validate_native_floats(
        row.resistance.hospitalized_sum_by_pair(),
        row_index,
        "hospitalized resistance sum",
        finite_values_checked,
    )?;
    validate_native_floats(
        row.genotype_detail.mic_sum_by_pair().iter().copied(),
        row_index,
        "MIC sum",
        finite_values_checked,
    )?;
    Ok(())
}

fn source_row(sources: V3FullOutputSources<'_>, index: usize) -> Option<V3FullOutputRow<'_>> {
    Some(V3FullOutputRow {
        daily: sources.daily.row(index)?,
        activity: sources.activity.row(index)?,
        testing: sources.testing.row(index)?,
        infection_context: sources.infection_context.row(index)?,
        current_state: sources.current_state.row(index)?,
        resistance: sources.resistance.row(index)?,
        genotype_detail: sources.genotype_detail.row(index)?,
    })
}

fn write_hashed<W: IoWrite>(
    writer: &mut W,
    value: &[u8],
    hasher: &mut Sha256,
    bytes: &mut u64,
) -> io::Result<()> {
    writer.write_all(value)?;
    hasher.update(value);
    *bytes = bytes
        .checked_add(
            u64::try_from(value.len()).map_err(|_| invalid_data("output chunk too large"))?,
        )
        .ok_or_else(|| invalid_data("v3 Full output byte count overflowed"))?;
    Ok(())
}

struct FullRowEncoder {
    line: String,
    columns: usize,
}

impl FullRowEncoder {
    fn new() -> Self {
        Self {
            line: String::with_capacity(512 * 1024),
            columns: 0,
        }
    }

    fn clear(&mut self) {
        self.line.clear();
        self.columns = 0;
    }

    fn capacity(&self) -> usize {
        self.line.capacity()
    }

    fn as_bytes(&self) -> &[u8] {
        self.line.as_bytes()
    }

    fn separator(&mut self) {
        if self.columns != 0 {
            self.line.push(',');
        }
    }

    fn push_display(&mut self, value: impl fmt::Display) {
        self.separator();
        write!(self.line, "{value}").expect("writing to a String cannot fail");
        self.columns += 1;
    }

    fn push_u64(&mut self, value: u64) {
        if value < 10 {
            self.separator();
            self.line.push(char::from(b'0' + value as u8));
            self.columns += 1;
        } else {
            self.push_display(value);
        }
    }

    fn push_f64(&mut self, value: f64) -> io::Result<()> {
        if !value.is_finite() {
            return Err(invalid_data("v3 Full output contains a non-finite value"));
        }
        // Only positive zero has the same spelling as integer zero.
        if value.to_bits() == 0 {
            self.push_u64(0);
        } else {
            self.push_display(value);
        }
        Ok(())
    }

    fn push_f64_fixed(&mut self, value: f64, decimals: usize) -> io::Result<()> {
        if !value.is_finite() {
            return Err(invalid_data("v3 Full output contains a non-finite value"));
        }
        self.separator();
        write!(self.line, "{value:.decimals$}").expect("writing to a String cannot fail");
        self.columns += 1;
        Ok(())
    }

    fn push_u64_cells(&mut self, values: &[u64]) {
        for &value in values {
            self.push_u64(value);
        }
    }

    fn push_f64_cells(&mut self, values: &[f64]) -> io::Result<()> {
        for &value in values {
            self.push_f64(value)?;
        }
        Ok(())
    }

    fn push_u64_vector(&mut self, values: &[u64]) {
        self.separator();
        for (index, value) in values.iter().enumerate() {
            if index != 0 {
                self.line.push(';');
            }
            write!(self.line, "{value}").expect("writing to a String cannot fail");
        }
        self.columns += 1;
    }

    fn push_f64_vector(&mut self, values: &[f64]) -> io::Result<()> {
        self.separator();
        for (index, value) in values.iter().enumerate() {
            if !value.is_finite() {
                return Err(invalid_data("v3 Full output contains a non-finite value"));
            }
            if index != 0 {
                self.line.push(';');
            }
            write!(self.line, "{value}").expect("writing to a String cannot fail");
        }
        self.columns += 1;
        Ok(())
    }

    fn push_zero_cells(&mut self, count: usize) {
        for _ in 0..count {
            self.push_u64(0);
        }
    }

    fn push_zero_vector(&mut self, count: usize) {
        self.separator();
        for index in 0..count {
            if index != 0 {
                self.line.push(';');
            }
            self.line.push('0');
        }
        self.columns += 1;
    }

    fn finish(&mut self) -> io::Result<()> {
        if self.columns != CURRENT_V1_FULL_COLUMN_COUNT {
            return Err(invalid_data(format!(
                "v3 Full row width mismatch: expected={CURRENT_V1_FULL_COLUMN_COUNT}, actual={}",
                self.columns
            )));
        }
        self.line.push('\n');
        Ok(())
    }
}

fn encode_row(
    output: &mut FullRowEncoder,
    identity: V3FullOutputIdentity,
    row: V3FullOutputRow<'_>,
) -> io::Result<()> {
    let daily = row.daily;
    let current = row.current_state;

    // Base columns B01-B27 (88 columns).
    output.push_u64(row.epoch());
    output.push_u64(CURRENT_V1_FULL_SCHEMA_VERSION);
    output.push_u64(u64::from(identity.policy_option()));
    output.push_u64(u64::from(identity.run_id()));
    output.push_f64_fixed(row.epoch() as f64 / 365.0, 3)?;
    for field in [
        DailyScalar::TotalPopulation,
        DailyScalar::NumberInHospital,
        DailyScalar::NumberSeverelyImmunosuppressed,
        DailyScalar::NumberWithSepsis,
        DailyScalar::SepsisEpisodeOnsetPeopleCount,
        DailyScalar::TotalCurrentlyInfected,
        DailyScalar::Infected10DaysCount,
        DailyScalar::Infected21DaysCount,
    ] {
        output.push_u64(daily.scalar(field));
    }
    output.push_u64(current.with_resistance_people());
    output.push_u64(daily.scalar(DailyScalar::CurrentlyTakingDrugCount));
    for field in [
        DailyScalar::CurrentlyTakingDrugCountEmpiric,
        DailyScalar::CurrentlyTakingDrugCountTargeted,
        DailyScalar::CurrentlyTakingDrugCountProphylaxis,
        DailyScalar::CurrentlyTakingDrugCountOther,
        DailyScalar::CurrentlyTakingDrugCountOtherNoActiveModelledInfection,
        DailyScalar::CurrentlyTakingDrugCountOtherActiveAsymptomaticModelledBacterialInfection,
        DailyScalar::CurrentlyTakingDrugCountOtherUnknownOrLegacy,
    ] {
        output.push_u64(daily.scalar(field));
    }
    output.push_u64(current.infected_and_on_drug_people());
    output.push_u64(daily.scalar(DailyScalar::TakingTwoDrugsCount));
    output.push_u64(daily.scalar(DailyScalar::NewlyInfectedCount));
    let persistence_infection = daily.scalar(DailyScalar::LocalPersistenceIncorporationsInfection);
    let persistence_carriage = daily.scalar(DailyScalar::LocalPersistenceIncorporationsCarriage);
    output.push_u64(
        persistence_infection
            .checked_add(persistence_carriage)
            .ok_or_else(|| invalid_data("v3 Full B16 local-persistence total overflowed"))?,
    );
    output.push_u64(persistence_infection);
    output.push_u64(persistence_carriage);
    output.push_u64(daily.infection_acquisition_people_with_any_r_count());
    output.push_u64(daily.infection_acquisition_people_with_serious_r_count());
    output.push_u64(daily.infection_acquisition_people_serious_r_marker_eligible_count());
    output.push_u64(daily.scalar(DailyScalar::NewDrugInitiationsCount));
    output.push_u64(daily.scalar(DailyScalar::NewDrugInitiationsCountInfected));
    output.push_u64(daily.infection_acquisition_people_past_year());
    output.push_u64(1);
    for field in DailyClinicalEpisodeCount::ALL {
        output.push_u64(daily.clinical_episode(field));
    }
    for field in [
        DailyScalar::TotalDeaths,
        DailyScalar::DeathsBackground,
        DailyScalar::DeathsSepsis,
        DailyScalar::DeathsInfectionNonSepsis,
        DailyScalar::DeathsDrugToxicity,
        DailyScalar::DrugStopsDueToToxicity,
    ] {
        output.push_u64(daily.scalar(field));
    }
    for value in [
        daily.deaths_past_year(),
        daily.deaths_background_past_year(),
        daily.deaths_sepsis_past_year(),
        daily.deaths_infection_non_sepsis_past_year(),
        daily.deaths_drug_toxicity_past_year(),
    ] {
        output.push_u64(value);
    }
    output.push_u64_cells(&current.living_by_age());
    output.push_u64(daily.scalar(DailyScalar::NumberWithAnyBacteriaMicrobiome));
    output.push_zero_cells(4);

    // Expanded groups S02-S31.
    output.push_u64_cells(daily.by_bacteria(DailyBacteriaCount::Infections));
    output.push_u64_cells(daily.by_bacteria(DailyBacteriaCount::InfectionsPrevented));
    output.push_u64_cells(daily.by_bacteria(DailyBacteriaCount::Deaths));
    output.push_u64_cells(daily.deaths_under_5_by_bacteria());
    output.push_u64_cells(daily.deaths_over_65_by_bacteria());
    output.push_u64_cells(daily.deaths_hospital_acquired_by_bacteria());
    output.push_u64_cells(daily.deaths_community_acquired_by_bacteria());
    output.push_u64_cells(daily.by_bacteria(DailyBacteriaCount::SepsisInfections));
    output.push_u64_cells(daily.by_bacteria(DailyBacteriaCount::NewSepsisCases));
    for field in [
        DailyActivityField::AppliedActivity,
        DailyActivityField::MaxPossibleAppliedActivity,
        DailyActivityField::AppliedExposurePotencyRetained,
        DailyActivityField::AppliedExposurePotency,
    ] {
        output.push_f64_cells(row.activity.by_bacteria(field))?;
    }
    output.push_f64_vector(
        row.activity
            .by_bacteria(DailyActivityField::PotentialActivityExistingDrugs),
    )?;
    output.push_f64_vector(
        row.activity
            .by_bacteria(DailyActivityField::MaxPossiblePotentialActivityExistingDrugs),
    )?;
    output.push_u64_vector(daily.by_bacteria(DailyBacteriaCount::NewlyInfected));
    output.push_u64_vector(daily.by_bacteria(DailyBacteriaCount::Infections));
    output.push_u64_vector(current.exposed_infection_days());
    output.push_u64_vector(current.effective_exposed_infection_days());
    output.push_u64_vector(daily.by_bacteria(DailyBacteriaCount::InfectionResolutions));
    output.push_u64_vector(daily.by_bacteria(DailyBacteriaCount::Deaths));
    output.push_u64_vector(daily.by_bacteria(DailyBacteriaCount::DrugFailures));
    output.push_u64_vector(daily.by_bacteria(DailyBacteriaCount::CarrierAtRiskPersonDays));
    output.push_u64_vector(daily.by_bacteria(DailyBacteriaCount::NonCarrierAtRiskPersonDays));
    output
        .push_u64_vector(daily.infection_acquisition_events_in_preexisting_carriers_by_bacteria());
    output.push_u64_vector(
        daily.infection_acquisition_events_in_preexisting_non_carriers_by_bacteria(),
    );
    output.push_u64_vector(
        daily.infection_acquisition_events_with_any_r_in_preexisting_carriers_by_bacteria(),
    );
    output.push_u64_vector(
        daily.infection_acquisition_events_with_any_r_in_preexisting_non_carriers_by_bacteria(),
    );
    output.push_u64_cells(daily.by_bacteria(DailyBacteriaCount::MicrobiomePresence));
    output.push_u64_cells(daily.by_bacteria(DailyBacteriaCount::MicrobiomeResistantPresence));

    // Frozen Full-mode zeros and infection-context/testing/acquisition groups S32-S57.
    output.push_zero_cells(84);
    output.push_zero_cells(252);
    output.push_zero_cells(210);
    for field in [
        DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug,
        DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug,
        DailyBacteriaCount::MicrobiomeClearancesOnDrug,
        DailyBacteriaCount::MicrobiomeClearancesOffDrug,
    ] {
        output.push_u64_cells(daily.by_bacteria(field));
    }
    output.push_zero_cells(168);
    for field in [
        DailyInfectionContextField::CarrierInfections,
        DailyInfectionContextField::NonCarrierInfections,
        DailyInfectionContextField::ResistantCarrierInfections,
        DailyInfectionContextField::ResistantNonCarrierInfections,
        DailyInfectionContextField::CurrentlyHospitalizedInfections,
        DailyInfectionContextField::CurrentlyCommunityInfections,
        DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections,
        DailyInfectionContextField::ResistantCurrentlyCommunityInfections,
    ] {
        output.push_u64_cells(row.infection_context.by_bacteria(field));
    }
    output.push_zero_cells(252 * 2);
    output.push_u64_cells(
        row.testing
            .by_bacteria(DailyTestingField::IdentifiedInfections),
    );
    output.push_u64_cells(
        row.testing
            .by_bacteria(DailyTestingField::ResistanceTestedInfections),
    );
    output.push_u64_cells(daily.infection_acquisition_events_by_bacteria_home_region());
    output.push_u64_cells(daily.infection_acquisition_events_carrier_at_acquisition_by_bacteria());
    output.push_u64_cells(
        daily.infection_acquisition_events_non_carrier_at_acquisition_by_bacteria(),
    );
    output.push_u64_cells(daily.infection_acquisition_events_under_5_by_bacteria());
    output.push_u64_cells(daily.infection_acquisition_events_over_65_by_bacteria());
    output.push_u64_cells(daily.deaths_infected_by_bacteria_region());

    // Dense drug/resistance/genotype groups S58-S70.
    output.push_u64_cells(current.on_drug_by_drug());
    output.push_u64_cells(row.genotype_detail.mic_lt2_by_pair());
    output.push_u64_cells(current.infected_on_drug_by_pair());
    output.push_u64_cells(
        row.resistance
            .positive_by_pair(ResistanceCompartment::Microbiome),
    );
    output.push_f64_cells(row.resistance.sum_by_pair(ResistanceCompartment::Infection))?;
    output.push_u64_cells(
        row.resistance
            .positive_by_pair(ResistanceCompartment::Infection),
    );
    output.push_u64_cells(row.resistance.hospitalized_positive_by_pair());
    for (&total, &hospitalized) in row
        .resistance
        .positive_by_pair(ResistanceCompartment::Infection)
        .iter()
        .zip(row.resistance.hospitalized_positive_by_pair())
    {
        output.push_u64(total.checked_sub(hospitalized).ok_or_else(|| {
            invalid_data("v3 Full S65 hospitalized resistant count exceeds total")
        })?);
    }
    output.push_f64_cells(row.genotype_detail.mic_sum_by_pair())?;
    for value in row.resistance.hospitalized_sum_by_pair() {
        output.push_f64(value)?;
    }
    output.push_u64_cells(current.on_drug_by_region_drug());
    output.push_u64_cells(current.infected_on_any_drug_by_bacteria());
    output.push_u64_cells(row.genotype_detail.mechanism_counts());

    // Frozen Full-mode detail zeros S71-S80.
    output.push_zero_vector(V1_FULL_COMPAT_BACTERIA_COUNT);
    for _ in 0..16 {
        output.push_zero_vector(V1_FULL_COMPAT_BACTERIA_COUNT);
    }
    output.push_zero_cells(42 * 8);

    // Syndrome/region and terminal groups S81-S98.
    output.push_u64_cells(current.infected_people_by_syndrome());
    output.push_u64_cells(daily.infection_acquisition_people_by_syndrome());
    output.push_u64_cells(current.infections_by_bacteria_syndrome());
    output.push_u64_cells(&current.living_by_region());
    output.push_u64_cells(current.hospitalized_by_region());
    output.push_u64_cells(daily.hospital_acquisition_events_by_bacteria_region());
    output.push_u64_cells(daily.infection_acquisition_events_with_any_r_hospital_by_bacteria());
    output.push_u64_cells(daily.infection_acquisition_events_with_any_r_community_by_bacteria());
    for region in 0..V1_OUTPUT_REGION_COUNT {
        for age_group in 0..V1_OUTPUT_AGE_GROUP_COUNT {
            output.push_f64_fixed(current.regional_age_proportion(region, age_group), 6)?;
        }
    }
    output.push_u64_cells(daily.deaths_by_region());
    output.push_u64_cells(daily.deaths_by_region_age());
    output.push_zero_cells(60);
    output.push_u64_cells(daily.syndrome_deaths_sepsis_by_region());
    output.push_u64_cells(daily.syndrome_deaths_infection_non_sepsis_by_region());
    output.push_zero_cells(42);
    output.push_zero_cells(2_604);
    output.push_zero_cells(4);
    output.push_u64(daily.deaths_sepsis_model_scope());
    output.push_u64(daily.deaths_infection_non_sepsis_model_scope());
    if output.columns != CURRENT_V1_REGIONAL_COLLECTION_COLUMN {
        return Err(invalid_data("current Full base projection width mismatch"));
    }
    Ok(())
}

fn invalid_data(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

fn read_bounded_regional_line<R: BufRead>(
    reader: &mut R,
    line: &mut String,
    limit: usize,
) -> io::Result<usize> {
    let bytes = reader.take(limit as u64 + 1).read_line(line)?;
    if bytes > limit || (bytes != 0 && !line.ends_with('\n')) {
        return Err(invalid_data(
            "regional spill row is overlong or lacks a complete line terminator",
        ));
    }
    Ok(bytes)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine_v3::daily_summary::{
        DailyActivitySummaryLayout, DailyCurrentStateField, DailyCurrentStateSummaryLayout,
        DailyGenotypeDetailSummaryLayout, DailyInfectionContextSummaryLayout,
        DailyResistanceSummaryLayout, DailySummaryLayout, DailyTestingSummaryLayout,
        WorkerDailySummary, V1_OUTPUT_SYNDROME_COUNT,
    };
    use std::collections::BTreeMap;

    const EPOCH: u64 = 365;
    // Schema 18 appends the AST-order follow-up column. These three early rows
    // precede the complete reporting window, so each ends with 0;0.
    const NATIVE_COVERAGE_GOLDEN_SHA256: &str =
        "429b8cef3aac0618e3def74dace73450814d1c10fa26d83adbf76a17a702670c";

    #[test]
    fn current_header_preserves_legacy_order_and_exact_collection_positions() {
        let current = canonical_current_v1_full_header_line()
            .trim_end_matches('\n')
            .split(',')
            .collect::<Vec<_>>();
        assert_eq!(current.len(), CURRENT_V1_FULL_COLUMN_COUNT);
        assert_eq!(
            current[CURRENT_V1_DIAGNOSTIC_COLLECTION_COLUMN],
            "diagnostic_cascade_collection_enabled"
        );
        assert_eq!(
            current[CURRENT_V1_REGIONAL_COLLECTION_COLUMN],
            "regional_resistance_collected"
        );
        let projected = current
            .into_iter()
            .take(CFR_START)
            .filter(|name| {
                *name != "diagnostic_cascade_collection_enabled"
                    && !name.starts_with("regional_resistance_")
            })
            .collect::<Vec<_>>();
        let legacy = canonical_v1_full_header_line()
            .trim_end_matches('\n')
            .split(',')
            .collect::<Vec<_>>();
        assert_eq!(projected, legacy);
    }

    #[test]
    fn current_regional_header_follows_region_bacteria_drug_axes() {
        use crate::engine_v3::regional_resistance_output::REGIONAL_RESISTANCE_REGION_NAMES;
        use crate::simulation::population::{BACTERIA_LIST, DRUG_SHORT_NAMES};

        let header = canonical_current_v1_full_header_line()
            .trim_end_matches('\n')
            .split(',')
            .collect::<Vec<_>>();
        let mut column = CURRENT_V1_REGIONAL_COLLECTION_COLUMN + 1;
        for region in REGIONAL_RESISTANCE_REGION_NAMES {
            for bacteria in BACTERIA_LIST {
                let bacteria = bacteria.replace(' ', "_");
                assert_eq!(
                    header[column],
                    format!("regional_resistance_{region}_{bacteria}_infected_count")
                );
                column += 1;
                for drug in DRUG_SHORT_NAMES {
                    assert_eq!(
                        header[column],
                        format!("regional_resistance_{region}_{bacteria}_{drug}_positive_count")
                    );
                    assert_eq!(
                        header[column + 1],
                        format!("regional_resistance_{region}_{bacteria}_{drug}_any_r_sum")
                    );
                    column += 2;
                }
            }
        }
        assert_eq!(column, CFR_START);
        for (bacterium, drug) in super::super::resistant_case_fatality::GROUPS {
            for status in ["resistant", "susceptible"] {
                for field in ["cases", "deaths"] {
                    assert_eq!(
                        header[column],
                        format!("cfr30_{bacterium}_{drug}_{status}_{field}")
                    );
                    column += 1;
                }
            }
        }
        assert_eq!(
            &header[column..column + ILLNESS_FIELDS.len()],
            &[
                "in_hospital_before_mortality",
                "in_hospital_with_active_infection",
                "with_serious_underlying_illness",
                "in_hospital_with_serious_underlying_illness",
                "deaths_background_in_hospital",
                "deaths_background_in_hospital_with_active_infection",
                "deaths_infection_in_hospital",
                "deaths_with_serious_underlying_illness",
            ]
        );
        column += ILLNESS_FIELDS.len();
        let external = &super::super::daily_summary::EXTERNAL_NAMES;
        assert_eq!(&header[column..column + external.len()], external);
        column += external.len();
        let sti = &super::super::sti::COLUMNS;
        assert_eq!(&header[column..column + sti.len()], sti);
        column += sti.len();
        assert_eq!(header[column], super::super::bone_joint::COLUMN);
        assert_eq!(header[column + 1], "cdi_window");
        for site in 1..=V1_OUTPUT_SYNDROME_COUNT {
            assert_eq!(
                header[column + 1 + site],
                format!("syndrome_{site}_infection_acquisition_events")
            );
        }
        assert_eq!(
            &header[header.len() - CARE_FIELDS.len() - 4],
            &super::super::genotype_epoch::bloodstream::COLUMN
        );
        assert_eq!(header[64_871], "episode_pathway_window");
        assert_eq!(
            &header[64_872..],
            &[
                "inpatient_antibiotic_users",
                "inpatient_antibiotic_drug_days",
                "inpatient_multiple_antibiotic_users",
                "antibiotic_course_starts",
                "hospital_admissions_ordinary",
                "hospital_admissions_drug_triggered",
                "diagnostic_contact_window",
                "ast_order_cfr30_window",
            ]
        );
    }

    struct FixtureLogs {
        daily: DailySummaryLog,
        activity: DailyActivitySummaryLog,
        testing: DailyTestingSummaryLog,
        infection_context: DailyInfectionContextSummaryLog,
        current_state: DailyCurrentStateSummaryLog,
        resistance: DailyResistanceSummaryLog,
        genotype_detail: DailyGenotypeDetailSummaryLog,
    }

    #[derive(Debug, Clone, Copy)]
    enum CoverageFault {
        None,
        ValidSyndromeScopeDifference,
        PopulationMismatch,
        NonFiniteActivity,
        InfectionContextMismatch,
        ResistantHospitalSubset,
        EffectiveExposureSubset,
        DeathCauseMismatch,
        HospitalAcquiredSumNegative,
        HospitalAcquiredSumNaN,
        HospitalAcquiredSumInfinite,
    }

    impl FixtureLogs {
        fn new(activity_epoch: u64, rows: usize) -> Self {
            Self::new_with_stride(activity_epoch, rows, 7)
        }

        fn new_with_stride(activity_epoch: u64, rows: usize, stride: u64) -> Self {
            assert!(rows > 0);
            assert!(stride > 0);
            let row_epoch = |row: usize| EPOCH + row as u64 * stride;
            let daily_layout = DailySummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
            let mut worker = WorkerDailySummary::new(
                daily_layout,
                128,
                (1u64 << V1_FULL_COMPAT_BACTERIA_COUNT) - 1,
            );
            worker.begin_day(true);
            for (field, value) in [
                (DailyScalar::TotalPopulation, 10_000),
                (DailyScalar::NumberInHospital, 100),
                (DailyScalar::NumberSeverelyImmunosuppressed, 101),
                (DailyScalar::NumberWithSepsis, 102),
                (DailyScalar::SepsisEpisodeOnsetPeopleCount, 7),
                (DailyScalar::TotalCurrentlyInfected, 103),
                (DailyScalar::Infected10DaysCount, 104),
                (DailyScalar::Infected21DaysCount, 105),
                (DailyScalar::CurrentlyTakingDrugCount, 106),
                (DailyScalar::TakingTwoDrugsCount, 107),
                (DailyScalar::NewlyInfectedCount, 108),
                (DailyScalar::LocalPersistenceIncorporationsInfection, 3),
                (DailyScalar::LocalPersistenceIncorporationsCarriage, 4),
                (DailyScalar::NumberWithAnyBacteriaMicrobiome, 109),
            ] {
                worker.set_scalar(field, value);
            }
            for (ordinal, field) in [
                DailyBacteriaCount::Infections,
                DailyBacteriaCount::Deaths,
                DailyBacteriaCount::DeathsUnder5,
                DailyBacteriaCount::DeathsOver65,
                DailyBacteriaCount::DeathsHospitalAcquired,
                DailyBacteriaCount::DeathsCommunityAcquired,
                DailyBacteriaCount::SepsisInfections,
                DailyBacteriaCount::NewSepsisCases,
                DailyBacteriaCount::NewlyInfected,
                DailyBacteriaCount::InfectionResolutions,
                DailyBacteriaCount::DrugFailures,
                DailyBacteriaCount::CarrierAtRiskPersonDays,
                DailyBacteriaCount::NonCarrierAtRiskPersonDays,
                DailyBacteriaCount::MicrobiomePresence,
                DailyBacteriaCount::MicrobiomeResistantPresence,
                DailyBacteriaCount::InfectionsPrevented,
                DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug,
                DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug,
                DailyBacteriaCount::MicrobiomeClearancesOnDrug,
                DailyBacteriaCount::MicrobiomeClearancesOffDrug,
            ]
            .into_iter()
            .enumerate()
            {
                worker.set_bacteria_counts(
                    field,
                    (0..V1_FULL_COMPAT_BACTERIA_COUNT)
                        .map(|bacteria| 100 + ordinal as u64 * 100 + bacteria as u64),
                );
            }
            let mut daily = DailySummaryLog::new(daily_layout);
            for row in 0..rows {
                daily.push(row_epoch(row), worker.counts());
            }

            let activity_layout = DailyActivitySummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
            let mut activity = DailyActivitySummaryLog::new(activity_layout);
            let activity_values = (0..activity_layout.value_count())
                .map(|index| index as f64 / 10.0 + 0.25)
                .collect::<Vec<_>>();
            for row in 0..rows {
                activity.push(activity_epoch + row as u64 * stride, &activity_values);
            }

            let testing_layout = DailyTestingSummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
            let mut testing = DailyTestingSummaryLog::new(testing_layout);
            let testing_values = (0..testing_layout.count_len())
                .map(|index| 3_000 + index as u64)
                .collect::<Vec<_>>();
            for row in 0..rows {
                testing.push(row_epoch(row), &testing_values);
            }

            let infection_context_layout =
                DailyInfectionContextSummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
            let mut infection_context =
                DailyInfectionContextSummaryLog::new(infection_context_layout);
            let infection_context_values = (0..infection_context_layout.count_len())
                .map(|index| 4_000 + index as u64)
                .collect::<Vec<_>>();
            for row in 0..rows {
                infection_context.push(row_epoch(row), &infection_context_values);
            }

            let current_state_layout = DailyCurrentStateSummaryLayout::new(
                V1_FULL_COMPAT_BACTERIA_COUNT,
                V1_FULL_COMPAT_DRUG_COUNT,
            );
            let mut current_state = DailyCurrentStateSummaryLog::new(current_state_layout);
            let current_state_values = (0..current_state_layout.count_len())
                .map(|index| 5_000 + index as u64)
                .collect::<Vec<_>>();
            for row in 0..rows {
                current_state.push(row_epoch(row), &current_state_values);
            }

            let resistance_layout = DailyResistanceSummaryLayout::new(
                V1_FULL_COMPAT_BACTERIA_COUNT,
                V1_FULL_COMPAT_DRUG_COUNT,
            );
            let pair_count = resistance_layout.pair_count();
            let mut resistance = DailyResistanceSummaryLog::new(resistance_layout, true);
            let sums = (0..resistance_layout.cell_count())
                .map(|index| index as f64 + 0.125)
                .collect::<Vec<_>>();
            let mut positive = vec![0u64; resistance_layout.cell_count()];
            for pair in 0..pair_count {
                positive[pair] = 10_000 + pair as u64;
                positive[pair_count + pair] = 20_000 + pair as u64;
            }
            let hospital_acquired_sums = (0..pair_count)
                .map(|pair| pair as f64 + 0.5)
                .collect::<Vec<_>>();
            let hospitalized_positive = (0..pair_count)
                .map(|pair| 100 + pair as u64)
                .collect::<Vec<_>>();
            let hospitalized_sum_q = (0..pair_count)
                .map(|pair| u64::from(u16::MAX) + pair as u64)
                .collect::<Vec<_>>();
            for row in 0..rows {
                resistance.push(
                    row_epoch(row),
                    &sums,
                    &positive,
                    &hospital_acquired_sums,
                    &hospitalized_positive,
                    &hospitalized_sum_q,
                );
            }

            let genotype_layout = DailyGenotypeDetailSummaryLayout::new(
                V1_FULL_COMPAT_BACTERIA_COUNT,
                V1_FULL_COMPAT_DRUG_COUNT,
                V1_FULL_COMPAT_MECHANISM_COUNT,
            );
            let mut genotype_detail = DailyGenotypeDetailSummaryLog::new(genotype_layout);
            let mic_sums = (0..genotype_layout.pair_count())
                .map(|index| index as f64 + 0.75)
                .collect::<Vec<_>>();
            let mic_lt2 = (0..genotype_layout.pair_count())
                .map(|index| 30_000 + index as u64)
                .collect::<Vec<_>>();
            let mechanism_counts = (0..genotype_layout.mechanism_cell_count())
                .map(|index| 40_000 + index as u64)
                .collect::<Vec<_>>();
            let microbiome_resistant = (0..V1_FULL_COMPAT_BACTERIA_COUNT)
                .map(|index| 500 + index as u64)
                .collect::<Vec<_>>();
            let microbiome_majority = (0..V1_FULL_COMPAT_BACTERIA_COUNT)
                .map(|index| 100 + index as u64)
                .collect::<Vec<_>>();
            for row in 0..rows {
                genotype_detail.push(
                    row_epoch(row),
                    &mic_sums,
                    &mic_lt2,
                    &mechanism_counts,
                    &microbiome_resistant,
                    &microbiome_majority,
                );
            }

            Self {
                daily,
                activity,
                testing,
                infection_context,
                current_state,
                resistance,
                genotype_detail,
            }
        }

        fn sources(&self) -> V3FullOutputSources<'_> {
            V3FullOutputSources {
                daily: &self.daily,
                activity: &self.activity,
                testing: &self.testing,
                infection_context: &self.infection_context,
                current_state: &self.current_state,
                resistance: &self.resistance,
                genotype_detail: &self.genotype_detail,
            }
        }

        fn asymmetric(rows: usize) -> Self {
            let mut fixture = Self::new(EPOCH, rows);
            let layout = DailySummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
            let mut daily = DailySummaryLog::new(layout);
            for row in 0..rows {
                let counts = (0..layout.count_len())
                    .map(|cell| 100_000 + row as u64 * 1_000_000 + cell as u64)
                    .collect::<Vec<_>>();
                daily.push(EPOCH + row as u64 * 7, &counts);
            }
            fixture.daily = daily;
            fixture
        }

        fn coverage(rows: usize, fault: CoverageFault) -> Self {
            assert!(rows > 0);
            let row_epoch = |row: usize| EPOCH + row as u64 * 7;
            let daily_layout = DailySummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
            let mut worker = WorkerDailySummary::new(
                daily_layout,
                128,
                (1u64 << V1_FULL_COMPAT_BACTERIA_COUNT) - 1,
            );
            worker.begin_day(true);
            worker.set_scalar(
                DailyScalar::TotalPopulation,
                if matches!(fault, CoverageFault::PopulationMismatch) {
                    31
                } else {
                    30
                },
            );
            worker.set_scalar(DailyScalar::NumberInHospital, 6);
            if matches!(fault, CoverageFault::ValidSyndromeScopeDifference) {
                // One clinical-scope infection plus one excluded-scope
                // infection in a second person: B08=1, S81=2, S83=2.
                const V1_H_PYLORI_INDEX: usize = 32;
                worker.set_scalar(DailyScalar::TotalCurrentlyInfected, 1);
                worker.add_bacteria(DailyBacteriaCount::Infections, 0, 1);
                worker.add_bacteria(DailyBacteriaCount::Infections, V1_H_PYLORI_INDEX, 1);
            }
            if matches!(fault, CoverageFault::DeathCauseMismatch) {
                worker.set_scalar(DailyScalar::TotalDeaths, 1);
            }
            worker.set_scalar(DailyScalar::LocalPersistenceIncorporationsInfection, 3);
            worker.set_scalar(DailyScalar::LocalPersistenceIncorporationsCarriage, 4);
            let mut daily = DailySummaryLog::new(daily_layout);
            for row in 0..rows {
                daily.push(row_epoch(row), worker.counts());
            }

            let activity_layout = DailyActivitySummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
            let mut activity = DailyActivitySummaryLog::new(activity_layout);
            let mut activity_values = vec![0.25; activity_layout.value_count()];
            if matches!(fault, CoverageFault::NonFiniteActivity) {
                activity_values[0] = f64::NAN;
            }
            for row in 0..rows {
                activity.push(row_epoch(row), &activity_values);
            }

            let testing_layout = DailyTestingSummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
            let mut testing = DailyTestingSummaryLog::new(testing_layout);
            let testing_values = vec![0u64; testing_layout.count_len()];
            for row in 0..rows {
                testing.push(row_epoch(row), &testing_values);
            }

            let infection_context_layout =
                DailyInfectionContextSummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
            let mut infection_context =
                DailyInfectionContextSummaryLog::new(infection_context_layout);
            let mut infection_context_values = vec![0u64; infection_context_layout.count_len()];
            if matches!(fault, CoverageFault::ValidSyndromeScopeDifference) {
                const V1_H_PYLORI_INDEX: usize = 32;
                for bacteria in [0usize, V1_H_PYLORI_INDEX] {
                    infection_context_values[DailyInfectionContextField::NonCarrierInfections
                        as usize
                        * V1_FULL_COMPAT_BACTERIA_COUNT
                        + bacteria] = 1;
                    infection_context_values
                        [DailyInfectionContextField::CurrentlyCommunityInfections as usize
                            * V1_FULL_COMPAT_BACTERIA_COUNT
                            + bacteria] = 1;
                }
            }
            if matches!(fault, CoverageFault::InfectionContextMismatch) {
                infection_context_values[DailyInfectionContextField::CarrierInfections as usize
                    * V1_FULL_COMPAT_BACTERIA_COUNT] = 1;
            }
            for row in 0..rows {
                infection_context.push(row_epoch(row), &infection_context_values);
            }

            let current_state_layout = DailyCurrentStateSummaryLayout::new(
                V1_FULL_COMPAT_BACTERIA_COUNT,
                V1_FULL_COMPAT_DRUG_COUNT,
            );
            let mut current_state = DailyCurrentStateSummaryLog::new(current_state_layout);
            let mut current_state_values = vec![0u64; current_state_layout.count_len()];
            for value in &mut current_state_values
                [current_state_layout.field_range(DailyCurrentStateField::LivingByRegionAge)]
            {
                *value = 1;
            }
            for value in &mut current_state_values
                [current_state_layout.field_range(DailyCurrentStateField::HospitalizedByRegion)]
            {
                *value = 1;
            }
            // Nonphysical serializer witness. The independent production-row
            // validator separately checks the S69/S02 subset relationship.
            current_state_values[current_state_layout
                .field_range(DailyCurrentStateField::InfectedOnAnyDrugByBacteria)
                .start] = 1;
            if matches!(fault, CoverageFault::ValidSyndromeScopeDifference) {
                const V1_H_PYLORI_INDEX: usize = 32;
                let s81 = current_state_layout
                    .field_range(DailyCurrentStateField::InfectedPeopleBySyndrome)
                    .start;
                current_state_values[s81] = 1;
                current_state_values[s81 + 1] = 1;
                let s83 = current_state_layout
                    .field_range(DailyCurrentStateField::InfectionsByBacteriaSyndrome)
                    .start;
                current_state_values[s83] = 1;
                current_state_values[s83 + V1_H_PYLORI_INDEX * V1_OUTPUT_SYNDROME_COUNT + 1] = 1;
            }
            if matches!(fault, CoverageFault::EffectiveExposureSubset) {
                current_state_values[current_state_layout
                    .field_range(DailyCurrentStateField::EffectiveExposedInfectionDays)
                    .start] = 1;
            }
            for row in 0..rows {
                current_state.push(row_epoch(row), &current_state_values);
            }

            let resistance_layout = DailyResistanceSummaryLayout::new(
                V1_FULL_COMPAT_BACTERIA_COUNT,
                V1_FULL_COMPAT_DRUG_COUNT,
            );
            let pair_count = resistance_layout.pair_count();
            let mut resistance = DailyResistanceSummaryLog::new(resistance_layout, true);
            let sums = vec![0.0; resistance_layout.cell_count()];
            let positive = vec![0u64; resistance_layout.cell_count()];
            let mut hospital_acquired_sums = vec![0.0; pair_count];
            if matches!(fault, CoverageFault::HospitalAcquiredSumNegative) {
                hospital_acquired_sums[0] = -0.25;
            }
            if matches!(fault, CoverageFault::HospitalAcquiredSumNaN) {
                hospital_acquired_sums[0] = f64::NAN;
            }
            if matches!(fault, CoverageFault::HospitalAcquiredSumInfinite) {
                hospital_acquired_sums[0] = f64::INFINITY;
            }
            let mut hospitalized_positive = vec![0u64; pair_count];
            if matches!(fault, CoverageFault::ResistantHospitalSubset) {
                hospitalized_positive[0] = 1;
            }
            let hospitalized_sum_q = vec![0u64; pair_count];
            for row in 0..rows {
                resistance.push(
                    row_epoch(row),
                    &sums,
                    &positive,
                    &hospital_acquired_sums,
                    &hospitalized_positive,
                    &hospitalized_sum_q,
                );
            }

            let genotype_layout = DailyGenotypeDetailSummaryLayout::new(
                V1_FULL_COMPAT_BACTERIA_COUNT,
                V1_FULL_COMPAT_DRUG_COUNT,
                V1_FULL_COMPAT_MECHANISM_COUNT,
            );
            let mut genotype_detail = DailyGenotypeDetailSummaryLog::new(genotype_layout);
            let mic_sums = vec![0.0; genotype_layout.pair_count()];
            let mic_lt2 = vec![0u64; genotype_layout.pair_count()];
            let mechanism_counts = vec![0u64; genotype_layout.mechanism_cell_count()];
            let microbiome_resistant = vec![0u64; V1_FULL_COMPAT_BACTERIA_COUNT];
            let microbiome_majority = vec![0u64; V1_FULL_COMPAT_BACTERIA_COUNT];
            for row in 0..rows {
                genotype_detail.push(
                    row_epoch(row),
                    &mic_sums,
                    &mic_lt2,
                    &mechanism_counts,
                    &microbiome_resistant,
                    &microbiome_majority,
                );
            }
            Self {
                daily,
                activity,
                testing,
                infection_context,
                current_state,
                resistance,
                genotype_detail,
            }
        }
    }

    fn mapping_ranges() -> BTreeMap<&'static str, (usize, usize, &'static str)> {
        let mapping = include_str!("../../docs/v1_v3_full_field_mapping.tsv");
        let mut cursor = 0usize;
        let mut ranges = BTreeMap::new();
        for line in mapping.lines().skip(1) {
            let cells = line.split('\t').collect::<Vec<_>>();
            assert_eq!(cells.len(), 8, "malformed mapping row: {line}");
            let count = cells[3].parse::<usize>().expect("numeric mapping width");
            let collection_flag_offset =
                usize::from(cursor >= CURRENT_V1_DIAGNOSTIC_COLLECTION_COLUMN);
            ranges.insert(
                cells[0],
                (
                    cursor + collection_flag_offset,
                    cursor + count + collection_flag_offset,
                    cells[4],
                ),
            );
            cursor += count;
        }
        assert_eq!(cursor, V1_FULL_COMPAT_COLUMN_COUNT);
        ranges
    }

    #[test]
    fn baseline_identity_rejects_out_of_range_run_ids() {
        assert!(V3FullOutputIdentity::baseline(0).is_err());
        assert!(V3FullOutputIdentity::baseline(1).is_ok());
        assert!(V3FullOutputIdentity::baseline(1_000_000).is_ok());
        assert!(V3FullOutputIdentity::baseline(1_000_001).is_err());
    }

    #[test]
    fn artifact_rejects_cross_log_epoch_mismatch() {
        let fixture = FixtureLogs::new(EPOCH + 1, 1);
        let error = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap_err();
        assert!(error.to_string().contains("epoch mismatch"));
    }

    #[test]
    fn native_coverage_validates_rows_floats_ranges_and_aggregates() {
        let fixture = FixtureLogs::coverage(3, CoverageFault::None);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let expectation = V3FullOutputCoverageExpectation::new(3, EPOCH, 7, 30).unwrap();
        let attestation = artifact.validate_coverage(expectation).unwrap();
        assert_eq!(attestation.rows, 3);
        assert_eq!(
            attestation.native_base_columns,
            CURRENT_V1_REGIONAL_COLLECTION_COLUMN
        );
        assert_eq!(
            attestation.native_base_cells,
            3 * CURRENT_V1_REGIONAL_COLLECTION_COLUMN
        );
        assert_eq!(attestation.first_time_step, EPOCH);
        assert_eq!(attestation.last_time_step, EPOCH + 14);
        assert_eq!(attestation.time_step_stride, 7);
        assert_eq!(attestation.population_ceiling, 30);
        assert!(attestation.finite_values_checked > 30_000);
        assert!(attestation.aggregate_checks > 3_000);
        assert_eq!(
            attestation.source_resident_bytes,
            artifact.source_resident_bytes()
        );
        let mut compatible = Vec::new();
        let write_attestation = artifact.write_fixture_csv(&mut compatible).unwrap();
        // The optional export lets an independent validator check the exact writer bytes.
        if let Some(path) = std::env::var_os("AMR_V3_FULL_OUTPUT_ACCEPTANCE_ARTIFACT") {
            let mut output = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .expect("create fresh bounded Full-output acceptance artifact");
            output
                .write_all(&compatible)
                .expect("write bounded Full-output acceptance artifact");
        }
        assert_eq!(write_attestation.sha256, NATIVE_COVERAGE_GOLDEN_SHA256);
        assert_eq!(compatible.len(), 5_753_791);
    }

    #[test]
    fn native_coverage_preserves_distinct_v1_infection_scope_aggregates() {
        let fixture = FixtureLogs::coverage(1, CoverageFault::ValidSyndromeScopeDifference);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        artifact
            .validate_coverage(V3FullOutputCoverageExpectation::new(1, EPOCH, 1, 30).unwrap())
            .unwrap();
    }

    #[test]
    fn native_coverage_expectation_fails_closed() {
        assert!(V3FullOutputCoverageExpectation::new(0, EPOCH, 1, 30).is_err());
        assert!(V3FullOutputCoverageExpectation::new(1, EPOCH, 0, 30).is_err());
        assert!(V3FullOutputCoverageExpectation::new(1, EPOCH, 1, 0).is_err());
        assert!(V3FullOutputCoverageExpectation::new(2, u64::MAX, 1, 30).is_err());

        let fixture = FixtureLogs::coverage(2, CoverageFault::None);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let error = artifact
            .validate_coverage(V3FullOutputCoverageExpectation::new(3, EPOCH, 7, 30).unwrap())
            .unwrap_err();
        assert!(error.to_string().contains("row-count mismatch"));
        let error = artifact
            .validate_coverage(V3FullOutputCoverageExpectation::new(2, EPOCH, 1, 30).unwrap())
            .unwrap_err();
        assert!(error.to_string().contains("time-step mismatch"));
    }

    #[test]
    fn native_coverage_rejects_representative_value_defects() {
        for (fault, marker) in [
            (CoverageFault::PopulationMismatch, "population ceiling"),
            (CoverageFault::NonFiniteActivity, "nonfinite or negative"),
            (
                CoverageFault::InfectionContextMismatch,
                "carrier infection split",
            ),
            (
                CoverageFault::ResistantHospitalSubset,
                "hospitalized resistant infections",
            ),
            (
                CoverageFault::EffectiveExposureSubset,
                "effective infection-day exposure",
            ),
            (CoverageFault::DeathCauseMismatch, "daily death causes"),
        ] {
            let fixture = FixtureLogs::coverage(1, fault);
            let artifact = V3FullOutputArtifact::new(
                V3FullOutputIdentity::baseline(42).unwrap(),
                fixture.sources(),
            )
            .unwrap();
            let error = artifact
                .validate_coverage(V3FullOutputCoverageExpectation::new(1, EPOCH, 1, 30).unwrap())
                .unwrap_err();
            assert!(
                error.to_string().contains(marker),
                "fault {fault:?} returned {error}"
            );
        }
    }

    #[test]
    fn native_coverage_rejects_hospital_acquired_sum_defects() {
        // The strict Full rejection of negative and nonfinite values in the
        // hospital-acquired resistance sum plane is unchanged: genuine
        // negative, NaN and infinity rows are all refused.
        for fault in [
            CoverageFault::HospitalAcquiredSumNegative,
            CoverageFault::HospitalAcquiredSumNaN,
            CoverageFault::HospitalAcquiredSumInfinite,
        ] {
            let fixture = FixtureLogs::coverage(1, fault);
            let artifact = V3FullOutputArtifact::new(
                V3FullOutputIdentity::baseline(42).unwrap(),
                fixture.sources(),
            )
            .unwrap();
            let error = artifact
                .validate_coverage(V3FullOutputCoverageExpectation::new(1, EPOCH, 1, 30).unwrap())
                .unwrap_err();
            assert!(
                error.to_string().contains("nonfinite or negative"),
                "fault {fault:?} returned {error}"
            );
        }
    }

    #[test]
    fn full_writer_emits_exact_schema_routes_corrected_flows_and_contract_zeros() {
        let fixture = FixtureLogs::new(EPOCH, 1);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        assert_eq!(artifact.len(), 1);
        assert!(!artifact.is_empty());
        assert_eq!(artifact.row(0).unwrap().epoch(), EPOCH);

        let mut bytes = Vec::new();
        let attestation = artifact.write_fixture_csv(&mut bytes).unwrap();
        assert_eq!(attestation.schema_version, CURRENT_V1_FULL_SCHEMA_VERSION);
        assert_eq!(attestation.policy_option, 0);
        assert_eq!(attestation.run_id, 42);
        assert_eq!(attestation.rows, 1);
        assert_eq!(attestation.columns, CURRENT_V1_FULL_COLUMN_COUNT);
        assert_eq!(attestation.first_time_step, EPOCH);
        assert_eq!(attestation.last_time_step, EPOCH);
        assert_eq!(attestation.bytes as usize, bytes.len());
        assert_eq!(attestation.sha256, format!("{:x}", Sha256::digest(&bytes)));
        assert_eq!(attestation.header_sha256, CURRENT_V1_FULL_HEADER_SHA256);
        assert!(attestation.source_resident_bytes > 0);
        assert!(attestation.max_row_buffer_capacity >= 512 * 1024);

        let mut csv = csv::ReaderBuilder::new()
            .has_headers(false)
            .from_reader(bytes.as_slice());
        let mut records = csv.records();
        let header = records.next().unwrap().unwrap();
        let values = records.next().unwrap().unwrap();
        assert!(records.next().is_none());
        assert_eq!(header.len(), CURRENT_V1_FULL_COLUMN_COUNT);
        assert_eq!(values.len(), CURRENT_V1_FULL_COLUMN_COUNT);
        assert_eq!(header.get(0), Some("time_step"));
        assert_eq!(
            header.get(33_202),
            Some("deaths_infection_non_sepsis_model_scope")
        );

        let ranges = mapping_ranges();
        let start = |id: &str| ranges.get(id).expect("mapped record").0;
        assert_eq!(values.get(start("B01")), Some("365"));
        assert_eq!(values.get(start("B02")), Some("18"));
        assert_eq!(values.get(start("B03")), Some("0"));
        assert_eq!(values.get(start("B04")), Some("42"));
        assert_eq!(values.get(start("B05")), Some("1.000"));
        assert_eq!(values.get(start("B07")), Some("7"));
        assert_eq!(values.get(start("B16")), Some("7"));
        assert_eq!(values.get(start("B16") + 1), Some("3"));
        assert_eq!(values.get(start("B16") + 2), Some("4"));
        assert_eq!(values.get(start("S02")), Some("100"));
        for (record_id, expected) in [
            ("S03", 1_600u64),
            ("S35", 1_700),
            ("S36", 1_800),
            ("S37", 1_900),
            ("S38", 2_000),
        ] {
            assert_eq!(
                ranges.get(record_id).expect("corrected mapped record").2,
                "contract-zero",
                "the frozen raw-v1 mapping must retain its historical classification"
            );
            for offset in 0..V1_FULL_COMPAT_BACTERIA_COUNT {
                let value = (expected + offset as u64).to_string();
                assert_eq!(
                    values.get(start(record_id) + offset),
                    Some(value.as_str()),
                    "corrected family {record_id} offset {offset}"
                );
            }
        }
        assert_eq!(
            values.get(start("S17")),
            Some(
                (0..V1_FULL_COMPAT_BACTERIA_COUNT)
                    .map(|index| (900 + index as u64).to_string())
                    .collect::<Vec<_>>()
                    .join(";")
                    .as_str()
            )
        );
        assert_eq!(values.get(start("S65")), Some("9900"));
        assert_eq!(values.get(start("S67")), Some("1"));
        let expected_s89 = format!(
            "{:.6}",
            artifact
                .row(0)
                .unwrap()
                .current_state
                .regional_age_proportion(0, 0)
        );
        assert_eq!(values.get(start("S89")), Some(expected_s89.as_str()));

        let mut contract_zero_columns = 0usize;
        const CORRECTED_V1_REPORTING_DEFECTS: [&str; 5] = ["S03", "S35", "S36", "S37", "S38"];
        for (&record_id, &(range_start, range_end, state)) in &ranges {
            if state != "contract-zero" || CORRECTED_V1_REPORTING_DEFECTS.contains(&record_id) {
                continue;
            }
            contract_zero_columns += range_end - range_start;
            for column in range_start..range_end {
                let value = values.get(column).expect("contract-zero column");
                assert!(
                    value.split(';').all(|element| element == "0"),
                    "contract-zero column {column} emitted {value}"
                );
            }
        }
        assert_eq!(contract_zero_columns, 4_285);
    }

    #[test]
    fn multi_row_writer_preserves_retained_cadence_and_is_byte_deterministic() {
        let fixture = FixtureLogs::new(EPOCH, 3);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(17).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let mut first = Vec::new();
        let mut second = Vec::new();
        let first_attestation = artifact.write_fixture_csv(&mut first).unwrap();
        let second_attestation = artifact.write_fixture_csv(&mut second).unwrap();

        assert_eq!(first, second);
        assert_eq!(first_attestation.sha256, second_attestation.sha256);
        assert_eq!(first_attestation.bytes, second_attestation.bytes);
        // Elapsed wall time is telemetry, not deterministic output identity.
        let mut first_identity = first_attestation.clone();
        let mut second_identity = second_attestation.clone();
        first_identity.elapsed = Duration::ZERO;
        second_identity.elapsed = Duration::ZERO;
        assert_eq!(first_identity, second_identity);
        assert_eq!(first_attestation.rows, 3);
        assert_eq!(first_attestation.first_time_step, EPOCH);
        assert_eq!(first_attestation.last_time_step, EPOCH + 14);
        assert_eq!(
            first_attestation.max_row_buffer_capacity,
            second_attestation.max_row_buffer_capacity
        );

        let mut csv = csv::ReaderBuilder::new()
            .has_headers(false)
            .from_reader(first.as_slice());
        let epochs = csv
            .records()
            .skip(1)
            .map(|record| record.unwrap().get(0).unwrap().parse::<u64>().unwrap())
            .collect::<Vec<_>>();
        assert_eq!(epochs, [EPOCH, EPOCH + 7, EPOCH + 14]);
    }

    #[test]
    fn writer_reserves_a_cpu_for_ordered_io_and_skips_small_inputs() {
        assert_eq!(encoding_threads(15, usize::MAX), 0);
        assert_eq!(encoding_threads(16, 1), 0);
        let available = std::thread::available_parallelism().map_or(1, |n| n.get());
        for budget in [2, 3, 8, usize::MAX] {
            let helpers = encoding_threads(16, budget);
            assert!(helpers < budget && helpers < available);
            assert!(helpers <= MAX_ENCODING_THREADS);
            assert_eq!(helpers > 0, available > 1);
        }
    }

    #[test]
    fn writer_encodes_serially_when_a_helper_cannot_start() {
        let fixture = FixtureLogs::asymmetric(3);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(17).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let (spill, attestation) = artifact.fixture_regional_source().unwrap();
        let mut expected = Vec::new();
        let mut serial = artifact
            .write_compatible_csv(&mut expected, spill.as_slice(), &attestation)
            .unwrap();
        serial.elapsed = Duration::ZERO;

        // Fail each helper in turn, then let all of them start. The writer checks
        // the spill digest, so success also proves each row was read exactly once.
        for startable in 0..=MAX_ENCODING_THREADS {
            let mut requested = 0;
            let helper_thread = || {
                requested += 1;
                let thread = std::thread::Builder::new();
                if requested <= startable {
                    thread
                } else {
                    // No address space can hold this stack, so the start fails.
                    thread.stack_size(1 << 60)
                }
            };
            let mut actual = Vec::new();
            let mut written = artifact
                .write_compatible_csv_with_helpers(
                    &mut actual,
                    spill.as_slice(),
                    &attestation,
                    MAX_ENCODING_THREADS,
                    helper_thread,
                )
                .unwrap();
            written.elapsed = Duration::ZERO;
            assert_eq!(requested, MAX_ENCODING_THREADS.min(startable + 1));
            assert_eq!(written, serial);
            assert!(actual == expected);
        }
    }

    #[test]
    fn budgeted_writer_preserves_bytes_across_an_oversized_spill_and_orders_errors() {
        let fixture = FixtureLogs::asymmetric(17);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(17).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let (bytes, mut attestation) = artifact.fixture_regional_source().unwrap();
        let mut spill = String::from_utf8(bytes).unwrap();
        // Exercise a drain and refill with a valid, unusually long infected count.
        let start = spill.match_indices('\n').nth(5).unwrap().0 + 1;
        let infected = start + spill[start..].match_indices(',').nth(3).unwrap().0 + 1;
        spill.insert_str(infected, &"0".repeat(MAX_POOLED_SPILL_BYTES));
        attestation.bytes = spill.len() as u64;
        attestation.sha256 = format!("{:x}", Sha256::digest(spill.as_bytes()));

        let mut expected = Vec::new();
        let mut serial = artifact
            .write_compatible_csv(&mut expected, spill.as_bytes(), &attestation)
            .unwrap();
        serial.elapsed = Duration::ZERO;
        for budget in [2, 5] {
            let mut actual = Vec::new();
            let mut parallel = artifact
                .write_compatible_csv_with_budget(
                    &mut actual,
                    spill.as_bytes(),
                    &attestation,
                    budget,
                )
                .unwrap();
            parallel.elapsed = Duration::ZERO;
            assert_eq!(serial, parallel);
            assert!(actual == expected);
        }

        // A malformed second row precedes an incomplete third row. Only the
        // header and first row may reach the consumer, even after read-ahead.
        let mut broken: String = spill.split_inclusive('\n').take(2).collect();
        broken.push_str("bad identity\nunterminated");
        let mut partial = Vec::new();
        let error = artifact
            .write_compatible_csv_with_budget(&mut partial, broken.as_bytes(), &attestation, 5)
            .unwrap_err();
        assert!(error.to_string().contains("identity"));
        assert!(expected.starts_with(&partial));
        assert_eq!(partial.iter().filter(|&&byte| byte == b'\n').count(), 2);

        // Exhaust the sink at the first data row. Its error must beat both
        // later input errors, and outstanding encoders must still shut down.
        let header = canonical_current_v1_full_header_line().len();
        let error = artifact
            .write_compatible_csv_with_budget(
                &mut partial[..header],
                broken.as_bytes(),
                &attestation,
                5,
            )
            .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::WriteZero);

        // On the same row, base projection errors precede even an EOF.
        let invalid = FixtureLogs::coverage(17, CoverageFault::NonFiniteActivity);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(17).unwrap(),
            invalid.sources(),
        )
        .unwrap();
        let only_header = spill.split_inclusive('\n').next().unwrap();
        let error = artifact
            .write_compatible_csv_with_budget(io::sink(), only_header.as_bytes(), &attestation, 5)
            .unwrap_err();
        assert!(error.to_string().contains("non-finite"));
    }

    #[test]
    fn current_schema_asymmetric_fixture_populates_every_observed_route() {
        let fixture = FixtureLogs::asymmetric(3);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let mut bytes = Vec::new();
        let attestation = artifact.write_fixture_csv(&mut bytes).unwrap();
        let mut reader = csv::Reader::from_reader(bytes.as_slice());
        let names = reader.headers().unwrap().clone();
        let mut placeholders = vec![false; CURRENT_V1_FULL_COLUMN_COUNT];
        for (id, (start, end, status)) in mapping_ranges() {
            if status == "contract-zero" && !["S03", "S35", "S36", "S37", "S38"].contains(&id) {
                placeholders[start..end].fill(true);
            }
        }
        assert_eq!(placeholders.iter().filter(|&&value| value).count(), 4_285);
        for row in reader.records() {
            let row = row.unwrap();
            for (column, value) in row.iter().enumerate() {
                let zero = value
                    .split(';')
                    .all(|part| part.parse::<f64>().unwrap() == 0.0);
                assert_eq!(zero, placeholders[column] || names.get(column) == Some("policy_option") || names[column].starts_with("sti_window_") || names[column].ends_with("_window"), "nonphysical routing fixture cell {} must distinguish live output from placeholders", &names[column]);
            }
        }
        if let Some(path) = std::env::var_os("AMR_SCHEMA6_ASYMMETRIC_CSV") {
            let mut file = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .unwrap();
            file.write_all(&bytes).unwrap();
            file.sync_all().unwrap();
            println!(
                "AMR_SCHEMA6_ASYMMETRIC rows=3 columns={} sha256={}",
                attestation.columns, attestation.sha256
            );
        }
    }

    #[test]
    fn scalar_shortcuts_preserve_display_and_fixed_precision() {
        let mut encoder = FullRowEncoder::new();
        for value in [0, 1, 9, 10, u64::MAX] {
            encoder.push_u64(value);
        }
        encoder.push_f64(0.0).unwrap();
        encoder.push_f64(-0.0).unwrap();
        encoder.push_f64_fixed(0.0, 3).unwrap();
        assert_eq!(encoder.columns, 8);
        assert_eq!(encoder.line, format!("0,1,9,10,{},0,-0,0.000", u64::MAX));
    }

    #[test]
    fn validated_regional_suffix_preserves_spelling_and_checks_zero_pairs() {
        let fixture = FixtureLogs::asymmetric(1);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let (bytes, mut attestation) = artifact.fixture_regional_source().unwrap();
        let text = std::str::from_utf8(&bytes).unwrap();
        let (header, row) = text.split_once('\n').unwrap();
        let mut cells = row.trim_end_matches('\n').split(',').collect::<Vec<_>>();
        cells[4..11].copy_from_slice(&["+1000000", "0", "0", "01", "-0", "+1", "5e-1"]);
        let mut write = |cells: &[&str]| -> io::Result<Vec<u8>> {
            let spill = format!("{header}\n{}\n", cells.join(","));
            // Re-attest each variant so a bad digest cannot mask skipped field checks.
            attestation.bytes = spill.len() as u64;
            attestation.sha256 = format!("{:x}", Sha256::digest(spill.as_bytes()));
            let mut output = Vec::new();
            artifact.write_compatible_csv(&mut output, spill.as_bytes(), &attestation)?;
            Ok(output)
        };
        let output = write(&cells).unwrap();
        // The outcome and illness counts follow the copied regional text.
        let daily = artifact.row(0).unwrap().daily;
        let outcomes = daily
            .case_fatality_counts()
            .iter()
            .copied()
            .chain(ILLNESS_FIELDS.map(|field| daily.scalar(field)))
            .chain(daily.external_counts().iter().copied())
            .map(|value| value.to_string())
            .chain((0..4).map(|_| vec!["0"; super::super::sti::WIDTH].join(";")))
            .chain(std::iter::once(
                vec!["0"; super::super::bone_joint::WIDTH].join(";"),
            ))
            .chain(std::iter::once("0;0".to_owned()))
            .chain(
                daily
                    .infection_acquisition_events_by_syndrome()
                    .iter()
                    .map(u64::to_string),
            )
            .chain(std::iter::once("0;0".to_owned()))
            .chain(std::iter::once("0;0".to_owned()))
            .chain(CARE_FIELDS.map(|field| daily.scalar(field).to_string()))
            .chain(std::iter::once("0;0".to_owned())) // diagnostic_contact_window
            .chain(std::iter::once("0;0".to_owned())) // ast_order_cfr30_window
            .collect::<Vec<_>>();
        let ending = format!(",{},{}\n", cells[3..].join(","), outcomes.join(","));
        assert!(output.ends_with(ending.as_bytes()));
        for (index, value) in [(4, " 1000000"), (5, "0x"), (6, "0 "), (6, "1"), (6, "NaN")] {
            let previous = cells[index];
            cells[index] = value;
            assert!(write(&cells).is_err());
            cells[index] = previous;
        }
    }

    #[test]
    fn full_row_writes_diagnostic_contacts_in_site_order() {
        let fixture = FixtureLogs::asymmetric(1);
        let identity = V3FullOutputIdentity::baseline(42).unwrap();
        let artifact = V3FullOutputArtifact::new(identity, fixture.sources()).unwrap();
        let (spill, _) = artifact.fixture_regional_source().unwrap();
        let mut buffers = RowBuffers::new();
        buffers.regional = String::from_utf8(spill)
            .unwrap()
            .lines()
            .nth(1)
            .unwrap()
            .to_owned();

        // Isolate the encoder from the calendar gate in DailySummaryLog.
        // Distinct attendance counts expose any reordering of the ten sites.
        let mut contacts = [0u64; 10 * 9];
        for (site, counts) in contacts.chunks_exact_mut(9).enumerate() {
            counts.copy_from_slice(&[4 + site as u64, 3, 3, 1, 1, 0, 0, 1, 1]);
        }
        let mut episodes = super::super::genotype_epoch::pathways::Summary::default();
        episodes.1.copy_from_slice(&contacts);
        episodes.2[..5].copy_from_slice(&[12, 8, 3, 4, 1]);
        let mut row = artifact.row(0).unwrap();
        row.daily.pathways = Some(&episodes);
        buffers.encode(identity, row, Ok(())).unwrap();
        let mut fields = buffers.encoder.line.trim_end().rsplit(',');
        let orders = fields.next().unwrap().split(';').collect::<Vec<_>>();
        assert_eq!(orders.len(), 23 * 5);
        assert_eq!(&orders[..5], &["12", "8", "3", "4", "1"]);
        assert_eq!(
            fields.next().unwrap(),
            contacts.map(|n| n.to_string()).join(";")
        );
    }

    #[test]
    fn current_schema_spill_rejects_truncation_epoch_corruption_nonfinite_and_extra_rows() {
        let fixture = FixtureLogs::new(EPOCH, 1);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let (bytes, attestation) = artifact.fixture_regional_source().unwrap();
        let text = String::from_utf8(bytes.clone()).unwrap();
        let (header, row) = text.split_once('\n').unwrap();
        let mut cells = row
            .trim_end_matches('\n')
            .split(',')
            .map(str::to_owned)
            .collect::<Vec<_>>();
        cells[6] = "NaN".to_owned();
        let nonfinite = format!("{header}\n{}\n", cells.join(",")).into_bytes();
        let epoch = text.replacen(",365,42,1,", ",366,42,1,", 1).into_bytes();
        let extra = format!("{text}{row}").into_bytes();
        for corrupted in [
            bytes[..bytes.len() - 1].to_vec(),
            bytes[..bytes.len() / 2].to_vec(),
            nonfinite,
            epoch,
            extra,
        ] {
            let mut output = Vec::new();
            assert!(artifact
                .write_compatible_csv(&mut output, io::Cursor::new(corrupted), &attestation)
                .is_err());
        }
        let mut wrong = attestation.clone();
        wrong.sha256 = "0".repeat(64);
        assert!(artifact
            .write_compatible_csv(Vec::new(), io::Cursor::new(bytes), &wrong)
            .is_err());
        let mut input = io::Cursor::new(vec![b'x'; 1_000]);
        let mut line = String::new();
        assert!(read_bounded_regional_line(&mut input, &mut line, 16).is_err());
        assert_eq!(
            line.len(),
            17,
            "overlong input cannot grow beyond the admitted read bound"
        );
    }

    #[test]
    fn full_writer_preserves_testing_post_rule_day_boundary() {
        // Identification and readiness acquired in step t belong to row t.
        // Their step-t+1 removal belongs to the next row, without a shift.
        let mut fixture = FixtureLogs::new_with_stride(EPOCH, 2, 1);
        let layout = DailyTestingSummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
        let mut testing = DailyTestingSummaryLog::new(layout);
        let before = vec![0u64; layout.count_len()];
        let mut after = before.clone();
        after[0] = 1;
        after[1] = 1;
        after[V1_FULL_COMPAT_BACTERIA_COUNT + 1] = 1;
        testing.push(EPOCH, &after);
        testing.push(EPOCH + 1, &before);
        fixture.testing = testing;

        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let mut bytes = Vec::new();
        artifact.write_fixture_csv(&mut bytes).unwrap();

        let ranges = mapping_ranges();
        let s50 = ranges["S50"];
        let s51 = ranges["S51"];
        let mut csv = csv::ReaderBuilder::new()
            .has_headers(false)
            .from_reader(bytes.as_slice());
        let mut rows = csv.records();
        let header = rows.next().unwrap().unwrap();
        let row_t = rows.next().unwrap().unwrap();
        let row_t1 = rows.next().unwrap().unwrap();
        assert!(rows.next().is_none());

        assert_eq!(
            header.get(s50.0),
            Some("acinetobacter_baumannii_infected_with_test_identified")
        );
        assert_eq!(
            header.get(s51.0 + 1),
            Some("citrobacter_spp._infected_with_test_for_resistance")
        );
        let epoch_t = EPOCH.to_string();
        let epoch_t1 = (EPOCH + 1).to_string();
        assert_eq!(row_t.get(0), Some(epoch_t.as_str()));
        assert_eq!(row_t.get(s50.0), Some("1"));
        assert_eq!(row_t.get(s51.0 + 1), Some("1"));
        assert_eq!(row_t1.get(0), Some(epoch_t1.as_str()));
        assert_eq!(row_t1.get(s50.0), Some("0"));
        assert_eq!(row_t1.get(s51.0 + 1), Some("0"));
    }

    #[test]
    fn b23_toxicity_course_stop_events_encode_in_exact_slot_per_row() {
        // B23 is six adjacent daily flows. Give every cell a value that is
        // distinct within its row so a slot swap, duplicated source, or
        // dropped field changes the encoded CSV. The stop column mirrors the
        // native production-epoch guard: two course stops on day t (one by a
        // person who dies that day), one further course stop by the surviving
        // person on day t+1, and none on day t+2. The writer must emit each
        // committed daily value verbatim, never a cumulative or per-person
        // deduplicated count.
        const B23_FIELDS: [(DailyScalar, &str); 6] = [
            (DailyScalar::TotalDeaths, "total_deaths"),
            (DailyScalar::DeathsBackground, "deaths_background"),
            (DailyScalar::DeathsSepsis, "deaths_sepsis"),
            (
                DailyScalar::DeathsInfectionNonSepsis,
                "deaths_infection_non_sepsis",
            ),
            (DailyScalar::DeathsDrugToxicity, "deaths_drug_toxicity"),
            (
                DailyScalar::DrugStopsDueToToxicity,
                "toxicity_drug_course_stop_events",
            ),
        ];
        const ROWS: [[u64; 6]; 3] = [
            [13, 3, 4, 5, 1, 2],
            [21, 6, 7, 8, 0, 1],
            [42, 9, 10, 11, 12, 0],
        ];

        let mut fixture = FixtureLogs::new_with_stride(EPOCH, ROWS.len(), 1);
        let layout = DailySummaryLayout::new(V1_FULL_COMPAT_BACTERIA_COUNT);
        let mut worker =
            WorkerDailySummary::new(layout, 128, (1u64 << V1_FULL_COMPAT_BACTERIA_COUNT) - 1);
        let mut daily = DailySummaryLog::new(layout);
        for (row, values) in ROWS.iter().enumerate() {
            assert_eq!(
                values[0],
                values[1..5].iter().sum::<u64>(),
                "fixture death causes partition total deaths"
            );
            worker.begin_day(true);
            worker.set_scalar(DailyScalar::TotalPopulation, 10_000);
            for (&(field, _), &value) in B23_FIELDS.iter().zip(values) {
                worker.set_scalar(field, value);
            }
            daily.push(EPOCH + row as u64, worker.counts());
        }
        fixture.daily = daily;

        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(42).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let mut bytes = Vec::new();
        artifact.write_fixture_csv(&mut bytes).unwrap();

        // Export the B23 fixture on request so an independent validator can
        // check the exact bytes produced by the Rust writer.
        if let Some(path) = std::env::var_os("AMR_V3_B23_GUARD_ARTIFACT") {
            let mut output = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .expect("create fresh bounded B23 guard artifact");
            output
                .write_all(&bytes)
                .expect("write bounded B23 guard artifact");
        }

        let (b23_start, b23_end, _) = mapping_ranges()["B23"];
        assert_eq!(
            (b23_start, b23_end),
            (68, 74),
            "B23 occupies the six columns after B01-B22"
        );
        assert_eq!(b23_end - b23_start, B23_FIELDS.len());
        let mut csv = csv::ReaderBuilder::new()
            .has_headers(false)
            .from_reader(bytes.as_slice());
        let mut records = csv.records();
        let header = records.next().unwrap().unwrap();
        for (offset, &(_, name)) in B23_FIELDS.iter().enumerate() {
            assert_eq!(
                header.get(b23_start + offset),
                Some(name),
                "B23 header slot {offset}"
            );
        }
        let mut encoded_stop_events = 0u64;
        for (row, expected) in ROWS.iter().enumerate() {
            let values = records.next().unwrap().unwrap();
            let epoch = (EPOCH + row as u64).to_string();
            assert_eq!(values.get(0), Some(epoch.as_str()));
            for (offset, (&(_, name), &value)) in B23_FIELDS.iter().zip(expected).enumerate() {
                let value = value.to_string();
                assert_eq!(
                    values.get(b23_start + offset),
                    Some(value.as_str()),
                    "row {row} {name}"
                );
            }
            encoded_stop_events += values.get(b23_end - 1).unwrap().parse::<u64>().unwrap();
        }
        assert!(records.next().is_none());
        assert_eq!(
            encoded_stop_events, 3,
            "three stopped courses by two people remain three encoded events"
        );
    }

    #[test]
    fn writer_streams_header_and_rows_in_order_without_an_output_copy() {
        #[derive(Default)]
        struct ObservingSink {
            chunks: usize,
            bytes: u64,
            first_cells: Vec<String>,
            flushes: usize,
        }

        impl IoWrite for ObservingSink {
            fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
                assert!(
                    buffer.ends_with(b"\n"),
                    "writer chunk is not one complete row"
                );
                let first_cell = std::str::from_utf8(buffer)
                    .unwrap()
                    .split(',')
                    .next()
                    .unwrap()
                    .to_owned();
                self.chunks += 1;
                self.bytes += u64::try_from(buffer.len()).unwrap();
                self.first_cells.push(first_cell);
                Ok(buffer.len())
            }

            fn flush(&mut self) -> io::Result<()> {
                self.flushes += 1;
                Ok(())
            }
        }

        let fixture = FixtureLogs::new(EPOCH, 3);
        let artifact = V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(17).unwrap(),
            fixture.sources(),
        )
        .unwrap();
        let mut sink = ObservingSink::default();
        let attestation = artifact.write_fixture_csv(&mut sink).unwrap();

        assert_eq!(sink.chunks, 4, "one header plus three direct row writes");
        assert_eq!(sink.bytes, attestation.bytes);
        assert_eq!(sink.flushes, 1);
        assert_eq!(
            sink.first_cells,
            [
                canonical_v1_full_header_line()
                    .split(',')
                    .next()
                    .unwrap()
                    .to_owned(),
                EPOCH.to_string(),
                (EPOCH + 7).to_string(),
                (EPOCH + 14).to_string(),
            ]
        );
    }
}
