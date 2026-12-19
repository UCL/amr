//! Versioned scoped infection-death observation sidecar for native Full runs.
//!
//! The frozen compatible Full schema stays unchanged. Each row is streamed
//! after deterministic worker reduction, so storage is bounded by worker count
//! rather than simulation horizon.

use sha2::{Digest, Sha256};
use std::fmt;
use std::io::{self, Write};

pub const SCOPED_DEATH_SCHEMA_VERSION: &str = "amr.v3-scoped-infection-deaths.v1";
pub const SCOPED_DEATH_REGION_NAMES: [&str; 6] = [
    "north_america",
    "south_america",
    "africa",
    "asia",
    "europe",
    "oceania",
];
pub const SCOPED_DEATH_AGE_NAMES: [&str; 5] = ["0_5", "6_14", "15_49", "50_79", "80plus"];
pub const SCOPED_DEATH_CAUSE_NAMES: [&str; 2] = ["sepsis", "infection_non_sepsis"];
pub const SCOPED_DEATH_CELL_COUNT: usize =
    SCOPED_DEATH_REGION_NAMES.len() * SCOPED_DEATH_AGE_NAMES.len() * SCOPED_DEATH_CAUSE_NAMES.len();

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScopedDeathOutputError(String);

impl ScopedDeathOutputError {
    fn new(message: impl Into<String>) -> Self {
        Self(message.into())
    }
}

impl fmt::Display for ScopedDeathOutputError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.0)
    }
}

impl std::error::Error for ScopedDeathOutputError {}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScopedDeathOutputIdentity {
    pub source_commit: String,
    pub binary_sha256: String,
    pub artifact_id: String,
    pub run_id: u32,
    pub repeat_id: u32,
}

impl ScopedDeathOutputIdentity {
    pub fn new(
        source_commit: String,
        binary_sha256: String,
        artifact_id: String,
        run_id: u32,
        repeat_id: u32,
    ) -> Result<Self, ScopedDeathOutputError> {
        if source_commit.len() != 40
            || !source_commit
                .bytes()
                .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
        {
            return Err(ScopedDeathOutputError::new(
                "scoped-death source commit must be exactly 40 lowercase hexadecimal characters",
            ));
        }
        if run_id == 0 || run_id > 1_000_000 {
            return Err(ScopedDeathOutputError::new(
                "scoped-death run_id must be in 1..=1000000",
            ));
        }
        if binary_sha256.len() != 64
            || !binary_sha256
                .bytes()
                .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
        {
            return Err(ScopedDeathOutputError::new(
                "scoped-death binary SHA-256 must be exactly 64 lowercase hexadecimal characters",
            ));
        }
        let artifact_repeat = parse_artifact_repeat_id(&artifact_id).ok_or_else(|| {
            ScopedDeathOutputError::new(
                "scoped-death artifact ID must be NNNNNN, NNNNNNN, or that token plus _repeat_N",
            )
        })?;
        if artifact_repeat != repeat_id {
            return Err(ScopedDeathOutputError::new(format!(
                "scoped-death artifact ID repeat suffix ({artifact_repeat}) does not match repeat_id ({repeat_id})"
            )));
        }
        Ok(Self {
            source_commit,
            binary_sha256,
            artifact_id,
            run_id,
            repeat_id,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ScopedDeathOutputAttestation {
    pub identity: ScopedDeathOutputIdentity,
    pub rows: usize,
    pub columns: usize,
    pub bytes: u64,
    pub sha256: String,
}

pub struct ScopedDeathOutputStream<W> {
    output: HashingWriter<W>,
    identity: ScopedDeathOutputIdentity,
    rows: usize,
    columns: usize,
}

impl<W: Write> ScopedDeathOutputStream<W> {
    pub fn new(
        output: W,
        identity: ScopedDeathOutputIdentity,
    ) -> Result<Self, Box<dyn std::error::Error + Send + Sync>> {
        let columns = 9
            + SCOPED_DEATH_CAUSE_NAMES.len()
            + SCOPED_DEATH_REGION_NAMES.len() * SCOPED_DEATH_CAUSE_NAMES.len()
            + SCOPED_DEATH_AGE_NAMES.len() * SCOPED_DEATH_CAUSE_NAMES.len()
            + SCOPED_DEATH_CELL_COUNT;
        let mut stream = Self {
            output: HashingWriter::new(output),
            identity,
            rows: 0,
            columns,
        };
        write!(
            stream.output,
            "schema_version,source_commit,binary_sha256,artifact_id,time_step,run_id,repeat_id,policy_option,scoped_deaths_collected"
        )?;
        for cause in SCOPED_DEATH_CAUSE_NAMES {
            write!(stream.output, ",scoped_deaths_{cause}_total")?;
        }
        for region in SCOPED_DEATH_REGION_NAMES {
            for cause in SCOPED_DEATH_CAUSE_NAMES {
                write!(stream.output, ",scoped_deaths_{region}_{cause}")?;
            }
        }
        for age in SCOPED_DEATH_AGE_NAMES {
            for cause in SCOPED_DEATH_CAUSE_NAMES {
                write!(stream.output, ",scoped_deaths_age_{age}_{cause}")?;
            }
        }
        for region in SCOPED_DEATH_REGION_NAMES {
            for age in SCOPED_DEATH_AGE_NAMES {
                for cause in SCOPED_DEATH_CAUSE_NAMES {
                    write!(stream.output, ",scoped_deaths_{region}_age_{age}_{cause}")?;
                }
            }
        }
        writeln!(stream.output)?;
        Ok(stream)
    }

    pub fn write_row(
        &mut self,
        epoch: u64,
        cells: &[u64],
    ) -> Result<(), Box<dyn std::error::Error + Send + Sync>> {
        if cells.len() != SCOPED_DEATH_CELL_COUNT {
            return Err(ScopedDeathOutputError::new(format!(
                "scoped-death row {epoch} has {} cells; expected {SCOPED_DEATH_CELL_COUNT}",
                cells.len()
            ))
            .into());
        }
        let mut globals = [0u64; SCOPED_DEATH_CAUSE_NAMES.len()];
        let mut regions = [[0u64; SCOPED_DEATH_CAUSE_NAMES.len()]; SCOPED_DEATH_REGION_NAMES.len()];
        let mut ages = [[0u64; SCOPED_DEATH_CAUSE_NAMES.len()]; SCOPED_DEATH_AGE_NAMES.len()];
        for region in 0..SCOPED_DEATH_REGION_NAMES.len() {
            for age in 0..SCOPED_DEATH_AGE_NAMES.len() {
                for cause in 0..SCOPED_DEATH_CAUSE_NAMES.len() {
                    let value = cells[cell_index(region, age, cause)];
                    globals[cause] = globals[cause].checked_add(value).ok_or_else(|| {
                        ScopedDeathOutputError::new(format!(
                            "scoped-death row {epoch} global marginal overflowed"
                        ))
                    })?;
                    regions[region][cause] =
                        regions[region][cause].checked_add(value).ok_or_else(|| {
                            ScopedDeathOutputError::new(format!(
                                "scoped-death row {epoch} regional marginal overflowed"
                            ))
                        })?;
                    ages[age][cause] = ages[age][cause].checked_add(value).ok_or_else(|| {
                        ScopedDeathOutputError::new(format!(
                            "scoped-death row {epoch} age marginal overflowed"
                        ))
                    })?;
                }
            }
        }

        write!(
            self.output,
            "{SCOPED_DEATH_SCHEMA_VERSION},{},{},{},{epoch},{},{},0,1",
            self.identity.source_commit,
            self.identity.binary_sha256,
            self.identity.artifact_id,
            self.identity.run_id,
            self.identity.repeat_id
        )?;
        for value in globals {
            write!(self.output, ",{value}")?;
        }
        for region in regions {
            for value in region {
                write!(self.output, ",{value}")?;
            }
        }
        for age in ages {
            for value in age {
                write!(self.output, ",{value}")?;
            }
        }
        for value in cells {
            write!(self.output, ",{value}")?;
        }
        writeln!(self.output)?;
        self.rows = self.rows.checked_add(1).ok_or_else(|| {
            ScopedDeathOutputError::new("scoped-death output row count overflowed")
        })?;
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<ScopedDeathOutputAttestation> {
        self.output.flush()?;
        let (bytes, sha256) = self.output.finish();
        Ok(ScopedDeathOutputAttestation {
            identity: self.identity,
            rows: self.rows,
            columns: self.columns,
            bytes,
            sha256,
        })
    }
}

#[inline]
pub const fn cell_index(region: usize, age: usize, cause: usize) -> usize {
    (region * SCOPED_DEATH_AGE_NAMES.len() + age) * SCOPED_DEATH_CAUSE_NAMES.len() + cause
}

fn parse_artifact_repeat_id(value: &str) -> Option<u32> {
    let (base, repeat) = match value.split_once("_repeat_") {
        Some((base, repeat)) => {
            if repeat.is_empty()
                || repeat.starts_with('0')
                || !repeat.bytes().all(|byte| byte.is_ascii_digit())
            {
                return None;
            }
            (base, repeat.parse::<u32>().ok()?)
        }
        None => (value, 0),
    };
    ((base.len() == 6 || base.len() == 7) && base.bytes().all(|byte| byte.is_ascii_digit()))
        .then_some(repeat)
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
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::Other, "scoped-death byte count overflowed")
            })?;
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complete_axes_and_marginals_are_emitted() {
        let identity = ScopedDeathOutputIdentity::new(
            "a".repeat(40),
            "b".repeat(64),
            "123456_repeat_2".to_owned(),
            42,
            2,
        )
        .unwrap();
        let mut output = Vec::new();
        {
            let mut stream = ScopedDeathOutputStream::new(&mut output, identity.clone()).unwrap();
            let mut cells = vec![0; SCOPED_DEATH_CELL_COUNT];
            cells[cell_index(0, 0, 0)] = 2;
            cells[cell_index(5, 4, 1)] = 3;
            stream.write_row(17, &cells).unwrap();
            let attestation = stream.finish().unwrap();
            assert_eq!(attestation.identity, identity);
            assert_eq!((attestation.rows, attestation.columns), (1, 93));
        }
        let text = String::from_utf8(output).unwrap();
        let mut lines = text.lines();
        let header = lines.next().unwrap().split(',').collect::<Vec<_>>();
        let row = lines.next().unwrap().split(',').collect::<Vec<_>>();
        assert_eq!(header.len(), 93);
        assert_eq!(row.len(), 93);
        let value = |name: &str| row[header.iter().position(|field| *field == name).unwrap()];
        assert_eq!(value("scoped_deaths_sepsis_total"), "2");
        assert_eq!(value("scoped_deaths_infection_non_sepsis_total"), "3");
        assert_eq!(value("scoped_deaths_north_america_sepsis"), "2");
        assert_eq!(value("scoped_deaths_age_80plus_infection_non_sepsis"), "3");
    }

    #[test]
    fn identity_and_dimensions_fail_closed() {
        assert!(ScopedDeathOutputIdentity::new(
            "A".repeat(40),
            "b".repeat(64),
            "123456".to_owned(),
            1,
            0
        )
        .is_err());
        assert!(ScopedDeathOutputIdentity::new(
            "a".repeat(39),
            "b".repeat(64),
            "123456".to_owned(),
            1,
            0
        )
        .is_err());
        assert!(ScopedDeathOutputIdentity::new(
            "a".repeat(40),
            "B".repeat(64),
            "123456".to_owned(),
            1,
            0
        )
        .is_err());
        assert!(ScopedDeathOutputIdentity::new(
            "a".repeat(40),
            "b".repeat(64),
            "123456".to_owned(),
            0,
            0
        )
        .is_err());
        assert!(ScopedDeathOutputIdentity::new(
            "a".repeat(40),
            "b".repeat(64),
            "123456_repeat_2".to_owned(),
            1,
            3
        )
        .is_err());
        let identity = ScopedDeathOutputIdentity::new(
            "a".repeat(40),
            "b".repeat(64),
            "123456".to_owned(),
            1,
            0,
        )
        .unwrap();
        let mut stream = ScopedDeathOutputStream::new(Vec::new(), identity).unwrap();
        assert!(stream
            .write_row(1, &[0; SCOPED_DEATH_CELL_COUNT - 1])
            .is_err());
    }
}
