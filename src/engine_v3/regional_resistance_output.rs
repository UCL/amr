//! Versioned regional-resistance observation sidecar for native v3 Full runs.
//!
//! The frozen compatible Full schema stays unchanged. Rows are accepted one at
//! a time so the caller can reduce and stream observations with bounded memory.

use crate::simulation::population::{BACTERIA_LIST, DRUG_SHORT_NAMES};
use sha2::{Digest, Sha256};
use std::fmt;
use std::io::{self, Write};

pub const REGIONAL_RESISTANCE_SCHEMA_VERSION: &str = "amr.v3-regional-resistance.v1";
pub const REGIONAL_RESISTANCE_REGION_NAMES: [&str; 6] = [
    "north_america",
    "south_america",
    "africa",
    "asia",
    "europe",
    "oceania",
];

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RegionalResistanceOutputError(String);
impl RegionalResistanceOutputError {
    fn new(message: impl Into<String>) -> Self {
        Self(message.into())
    }
}
impl fmt::Display for RegionalResistanceOutputError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for RegionalResistanceOutputError {}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RegionalResistanceOutputAttestation {
    pub rows: usize,
    pub columns: usize,
    pub bytes: u64,
    pub sha256: String,
}

pub struct RegionalResistanceOutputStream<W> {
    output: HashingWriter<W>,
    row: Vec<u8>,
    run_id: u32,
    rows: usize,
    columns: usize,
}

/// A consecutive range of region/bacteria groups, including all drug columns.
/// Keep the bytes private so the writer only receives validated fragments.
pub(super) struct RegionalResistanceFragment {
    epoch: u64,
    first: usize,
    groups: usize,
    bytes: Vec<u8>,
}

impl<W: Write> RegionalResistanceOutputStream<W> {
    pub fn new(output: W, run_id: u32) -> Result<Self, Box<dyn std::error::Error + Send + Sync>> {
        let columns = 4 + REGIONAL_RESISTANCE_REGION_NAMES.len()
            * BACTERIA_LIST.len()
            * (1 + 2 * DRUG_SHORT_NAMES.len());
        let mut header = Vec::new();
        write!(
            header,
            "schema_version,time_step,run_id,regional_resistance_collected"
        )?;
        for region in REGIONAL_RESISTANCE_REGION_NAMES {
            for bacteria in BACTERIA_LIST {
                let bacteria = bacteria.replace(' ', "_");
                write!(
                    header,
                    ",regional_resistance_{region}_{bacteria}_infected_count"
                )?;
                for drug in DRUG_SHORT_NAMES {
                    write!(header, ",regional_resistance_{region}_{bacteria}_{drug}_positive_count,regional_resistance_{region}_{bacteria}_{drug}_any_r_sum")?;
                }
            }
        }
        writeln!(header)?;
        let mut output = HashingWriter::new(output);
        output.write_all(&header)?;
        Ok(Self {
            output,
            row: Vec::with_capacity(2 * columns),
            run_id,
            rows: 0,
            columns,
        })
    }

    pub fn write_row(
        &mut self,
        epoch: u64,
        infected: &[u64],
        positive: &[u64],
        sum_q: &[u64],
    ) -> Result<(), Box<dyn std::error::Error + Send + Sync>> {
        let infected_cells = REGIONAL_RESISTANCE_REGION_NAMES.len() * BACTERIA_LIST.len();
        if infected.len() != infected_cells {
            return Err(RegionalResistanceOutputError::new(format!(
                "regional resistance row {epoch} has invalid dimensions"
            ))
            .into());
        }
        self.begin_row(epoch)?;
        RegionalResistanceFragment::append_groups(&mut self.row, epoch, infected, positive, sum_q)?;
        self.finish_row()?;
        Ok(())
    }

    pub(super) fn write_fragments(
        &mut self,
        epoch: u64,
        parts: &[RegionalResistanceFragment],
    ) -> Result<(), Box<dyn std::error::Error + Send + Sync>> {
        self.begin_row(epoch)?;
        let mut groups = 0;
        for part in parts {
            if part.epoch != epoch || part.first != groups {
                return Err(RegionalResistanceOutputError::new(format!(
                    "regional resistance row {epoch} has stale or unordered partitions"
                ))
                .into());
            }
            groups += part.groups;
            self.row.extend_from_slice(&part.bytes);
        }
        if groups != REGIONAL_RESISTANCE_REGION_NAMES.len() * BACTERIA_LIST.len() {
            return Err(RegionalResistanceOutputError::new(format!(
                "regional resistance row {epoch} has invalid dimensions"
            ))
            .into());
        }
        self.finish_row()?;
        Ok(())
    }

    fn begin_row(&mut self, epoch: u64) -> io::Result<()> {
        self.row.clear();
        write!(
            self.row,
            "{REGIONAL_RESISTANCE_SCHEMA_VERSION},{epoch},{},1",
            self.run_id
        )
    }

    fn finish_row(&mut self) -> io::Result<()> {
        // Submit a complete row to the hashing writer. This keeps file errors
        // observable on this row without a write and hash update per field.
        writeln!(self.row)?;
        self.output.write_all(&self.row)?;
        self.rows += 1;
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<RegionalResistanceOutputAttestation> {
        self.output.flush()?;
        let (bytes, sha256) = self.output.finish();
        Ok(RegionalResistanceOutputAttestation {
            rows: self.rows,
            columns: self.columns,
            bytes,
            sha256,
        })
    }
}

impl RegionalResistanceFragment {
    pub(super) fn epoch(&self) -> u64 {
        self.epoch
    }

    pub(super) fn encode(
        epoch: u64,
        first: usize,
        infected: &[u64],
        positive: &[u64],
        sum_q: &[u64],
    ) -> Result<Self, Box<dyn std::error::Error + Send + Sync>> {
        let groups = infected.len();
        let mut bytes = Vec::with_capacity(2 * groups * (1 + 2 * DRUG_SHORT_NAMES.len()));
        Self::append_groups(&mut bytes, epoch, infected, positive, sum_q)?;
        Ok(Self {
            epoch,
            first,
            groups,
            bytes,
        })
    }

    fn append_groups(
        row: &mut Vec<u8>,
        epoch: u64,
        infected: &[u64],
        positive: &[u64],
        sum_q: &[u64],
    ) -> Result<(), Box<dyn std::error::Error + Send + Sync>> {
        let pair_cells = infected.len() * DRUG_SHORT_NAMES.len();
        if positive.len() != pair_cells || sum_q.len() != pair_cells {
            return Err(RegionalResistanceOutputError::new(format!(
                "regional resistance row {epoch} has invalid dimensions"
            ))
            .into());
        }
        for pair in 0..pair_cells {
            let denominator = infected[pair / DRUG_SHORT_NAMES.len()];
            if positive[pair] > denominator {
                return Err(RegionalResistanceOutputError::new(format!(
                    "regional resistance row {epoch} positive count exceeds infected denominator"
                ))
                .into());
            }
            if sum_q[pair] > positive[pair].saturating_mul(u64::from(u16::MAX)) {
                return Err(RegionalResistanceOutputError::new(format!(
                    "regional resistance row {epoch} resistance sum exceeds positive-count bound"
                ))
                .into());
            }
        }
        for infected_index in 0..infected.len() {
            write!(row, ",{}", infected[infected_index])?;
            for drug in 0..DRUG_SHORT_NAMES.len() {
                let pair = infected_index * DRUG_SHORT_NAMES.len() + drug;
                // Validation above guarantees a zero sum for a zero count.
                if positive[pair] == 0 {
                    row.extend_from_slice(b",0,0");
                    continue;
                }
                let any_r_sum = sum_q[pair] as f64 / f64::from(u16::MAX);
                write!(row, ",{},{any_r_sum}", positive[pair])?;
            }
        }
        Ok(())
    }
}

struct HashingWriter<W> {
    inner: W,
    hasher: Sha256,
    bytes: u64,
}
impl<W> HashingWriter<W> {
    fn new(inner: W) -> Self {
        Self {
            inner,
            hasher: Sha256::new(),
            bytes: 0,
        }
    }
    fn finish(self) -> (u64, String) {
        (self.bytes, format!("{:x}", self.hasher.finalize()))
    }
}
impl<W: Write> Write for HashingWriter<W> {
    fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
        let written = self.inner.write(buffer)?;
        self.hasher.update(&buffer[..written]);
        self.bytes = self
            .bytes
            .checked_add(u64::try_from(written).expect("write length fits u64"))
            .expect("regional output byte count overflowed");
        Ok(written)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn dimensions() -> (usize, usize) {
        let infected = 6 * BACTERIA_LIST.len();
        (infected, infected * DRUG_SHORT_NAMES.len())
    }

    #[derive(Default)]
    struct RecordingWriter {
        bytes: Vec<u8>,
        writes: usize,
    }

    impl Write for RecordingWriter {
        fn write(&mut self, data: &[u8]) -> io::Result<usize> {
            self.writes += 1;
            self.bytes.extend_from_slice(data);
            Ok(data.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn fragments_reject_stale_missing_or_reversed_groups_before_writing() {
        let (groups, pairs) = dimensions();
        let mut stream =
            RegionalResistanceOutputStream::new(RecordingWriter::default(), 9).unwrap();
        let infected = vec![0; groups];
        let zeros = vec![0; pairs];
        let part = |start: usize, end: usize| {
            let range = start * DRUG_SHORT_NAMES.len()..end * DRUG_SHORT_NAMES.len();
            RegionalResistanceFragment::encode(
                17,
                start,
                &infected[start..end],
                &zeros[range.clone()],
                &zeros[range],
            )
            .unwrap()
        };
        let mut parts = [part(0, 1), part(1, groups)];
        assert!(stream.write_fragments(18, &parts).is_err());
        assert!(stream.write_fragments(17, &parts[..1]).is_err());
        parts.reverse();
        assert!(stream.write_fragments(17, &parts).is_err());
        assert_eq!(stream.output.inner.writes, 1);
        assert_eq!(stream.rows, 0);
        parts.reverse();
        stream.write_fragments(17, &parts).unwrap();
        assert_eq!(stream.output.inner.writes, 2);
        assert_eq!(stream.rows, 1);
        let mut reference = RegionalResistanceOutputStream::new(Vec::new(), 9).unwrap();
        reference.write_row(17, &infected, &zeros, &zeros).unwrap();
        assert_eq!(stream.output.inner.bytes, reference.output.inner);
        assert_eq!(stream.finish().unwrap(), reference.finish().unwrap());
    }

    #[test]
    fn batches_header_and_each_row_without_changing_bytes_or_digest() {
        let (cells, pairs) = dimensions();
        let mut sink = RecordingWriter::default();
        let mut stream = RegionalResistanceOutputStream::new(&mut sink, 9).unwrap();
        let mut infected = vec![0; cells];
        let mut positive = vec![0; pairs];
        let mut sum = vec![0; pairs];
        infected[0] = 2;
        positive[0] = 1;
        sum[0] = 1;
        stream.write_row(17, &infected, &positive, &sum).unwrap();
        infected[0] = 0;
        positive[0] = 0;
        sum[0] = 0;
        stream.write_row(18, &infected, &positive, &sum).unwrap();
        let attestation = stream.finish().unwrap();

        assert_eq!(sink.writes, 3);
        assert_eq!(attestation.rows, 2);
        assert_eq!(attestation.bytes, sink.bytes.len() as u64);
        assert_eq!(
            attestation.sha256,
            format!("{:x}", Sha256::digest(&sink.bytes))
        );
        let (_, rows) = std::str::from_utf8(&sink.bytes)
            .unwrap()
            .split_once('\n')
            .unwrap();
        let first = 1.0 / f64::from(u16::MAX);
        let tail = ",0".repeat(cells + 2 * pairs - 3);
        let expected = format!(
            "{REGIONAL_RESISTANCE_SCHEMA_VERSION},17,9,1,2,1,{first}{tail}\n\
             {REGIONAL_RESISTANCE_SCHEMA_VERSION},18,9,1,0,0,0{tail}\n"
        );
        assert_eq!(rows, expected);
    }

    // Force write_all to retry an interrupt, accept short writes and fail
    // after a prefix of a later row has already reached the file.
    struct ShortWriter {
        bytes: Vec<u8>,
        interrupt: bool,
        remaining: usize,
    }

    impl Write for ShortWriter {
        fn write(&mut self, data: &[u8]) -> io::Result<usize> {
            if std::mem::take(&mut self.interrupt) {
                return Err(io::ErrorKind::Interrupted.into());
            }
            if self.remaining == 0 {
                return Err(io::Error::other("injected write failure"));
            }
            let n = data.len().min(4093).min(self.remaining);
            self.bytes.extend_from_slice(&data[..n]);
            self.remaining -= n;
            Ok(n)
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn interrupted_short_writes_preserve_bytes_and_partial_rows_are_not_counted() {
        let (cells, pairs) = dimensions();
        let infected = vec![0; cells];
        let zeros = vec![0; pairs];
        let mut expected = Vec::new();
        let mut reference = RegionalResistanceOutputStream::new(&mut expected, 9).unwrap();
        reference.write_row(1, &infected, &zeros, &zeros).unwrap();
        let complete = reference.finish().unwrap();

        let sink = ShortWriter {
            bytes: Vec::new(),
            interrupt: false,
            remaining: expected.len() + 17,
        };
        let mut stream = RegionalResistanceOutputStream::new(sink, 9).unwrap();
        stream.output.inner.interrupt = true;
        stream.write_row(1, &infected, &zeros, &zeros).unwrap();
        assert_eq!(stream.output.inner.bytes, expected);
        assert_eq!(stream.output.bytes, complete.bytes);
        assert_eq!(
            format!("{:x}", stream.output.hasher.clone().finalize()),
            complete.sha256
        );

        let error = stream.write_row(2, &infected, &zeros, &zeros).unwrap_err();
        assert!(error.to_string().contains("injected write failure"));
        assert_eq!(stream.rows, 1);
        let accepted = &stream.output.inner.bytes;
        assert_eq!(accepted.len(), expected.len() + 17);
        assert_eq!(stream.output.bytes, accepted.len() as u64);
        assert_eq!(
            format!("{:x}", stream.output.hasher.finalize()),
            format!("{:x}", Sha256::digest(accepted))
        );
    }

    #[test]
    fn streaming_writer_has_complete_axes() {
        let (infected_cells, pair_cells) = dimensions();
        let mut stream = RegionalResistanceOutputStream::new(Vec::new(), 9).unwrap();
        stream
            .write_row(
                17,
                &vec![0; infected_cells],
                &vec![0; pair_cells],
                &vec![0; pair_cells],
            )
            .unwrap();
        let attestation = stream.finish().unwrap();
        assert_eq!((attestation.rows, attestation.columns), (1, 31_504));
    }

    #[test]
    fn sum_bound_uses_positive_count_and_tests_edges() {
        let (infected_cells, pair_cells) = dimensions();
        let mut infected = vec![0; infected_cells];
        let mut positive = vec![0; pair_cells];
        let mut sum_q = vec![0; pair_cells];
        infected[0] = 2;
        let mut stream = RegionalResistanceOutputStream::new(Vec::new(), 1).unwrap();
        sum_q[0] = 1;
        assert!(stream
            .write_row(1, &infected, &positive, &sum_q)
            .unwrap_err()
            .to_string()
            .contains("positive-count"));
        let mut stream = RegionalResistanceOutputStream::new(Vec::new(), 1).unwrap();
        positive[0] = 1;
        sum_q[0] = u64::from(u16::MAX);
        stream.write_row(1, &infected, &positive, &sum_q).unwrap();
        sum_q[0] += 1;
        assert!(stream
            .write_row(2, &infected, &positive, &sum_q)
            .unwrap_err()
            .to_string()
            .contains("positive-count"));
    }

    #[test]
    fn malformed_dimensions_fail_before_row_output() {
        let (infected_cells, pair_cells) = dimensions();
        let mut stream = RegionalResistanceOutputStream::new(Vec::new(), 1).unwrap();
        assert!(stream
            .write_row(
                1,
                &vec![0; infected_cells - 1],
                &vec![0; pair_cells],
                &vec![0; pair_cells]
            )
            .is_err());
    }
}
