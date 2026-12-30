//! Typed model inputs and validation.
//!
//! Edit `inputs/amr-config.toml` for run controls and scientific inputs.
//! The committed reader checks the whole configuration before exposing the
//! maps below. Defaults in lookup functions are internal fallbacks for keys
//! the model deliberately leaves absent, such as optional per-organism values.

mod committed;

#[cfg(feature = "engine-v3")]
pub(crate) use committed::SOURCE as COMMITTED_CONFIG_SOURCE;
pub use committed::{
    committed_run_settings, validate_committed_settings, CommittedRunSettings, SeedSetting,
    WorkerSetting, DRUG_INTRODUCTION_DATES, PARAMETERS, STRING_PARAMETERS,
};

use crate::simulation::population::{
    bacterium_mechanism_host_is_eligible, mechanism_is_hgt_transferable, AgeCategory, Region,
    ResistanceMechanism, AGE_CATEGORY_SEQUENCE, BACTERIA_LIST, DRUG_SHORT_NAMES,
};
use lazy_static::lazy_static;
use sha2::{Digest, Sha256};
use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::{BTreeSet, HashMap};
use std::fmt;

// ---------------- 1) Core indices & constants ----------------

lazy_static! {
    pub static ref BACTERIA_INDEX: HashMap<&'static str, usize> = {
        BACTERIA_LIST
            .iter()
            .enumerate()
            .map(|(idx, &name)| (name, idx))
            .collect()
    };
}

fn is_canonical_bacteria_slug(name: &str) -> bool {
    BACTERIA_INDEX.contains_key(name)
}

pub fn canonicalize_bacteria_slug<'a>(name: &'a str) -> Cow<'a, str> {
    let trimmed = name.trim();
    if trimmed.is_empty() {
        panic!("Bacteria name cannot be empty");
    }

    if is_canonical_bacteria_slug(trimmed) {
        return Cow::Borrowed(trimmed);
    }

    panic!(
        "Unknown bacteria name '{name}'. Use canonical slugs from BACTERIA_LIST (e.g., acinetobacter_baumannii)",
        name = name
    );
}

const REGION_NAMES: [&str; 6] = [
    "north_america",
    "south_america",
    "africa",
    "asia",
    "europe",
    "oceania",
];

const HOME_REGION_NAME: &str = "home";

pub const RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY: &str =
    "run_pathway_infection_de_novo_multiplier";
pub const RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY: &str = "run_pathway_reversion_rate_multiplier";
pub const RUN_PATHWAY_HGT_MULTIPLIER_KEY: &str = "run_pathway_hgt_multiplier";
pub const RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY: &str =
    "run_pathway_microbiome_acquisition_multiplier";
pub const RUN_PATHWAY_RATCHET_ENABLED_KEY: &str = "run_pathway_ratchet_enabled";

/// Stable, typed destinations in the matched-baseline input artifact.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum MatchedBaselineInputDestination {
    NumericParameter,
    StringParameter,
    DrugIntroductionDay,
}

impl fmt::Display for MatchedBaselineInputDestination {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NumericParameter => "numeric_parameter",
            Self::StringParameter => "string_parameter",
            Self::DrugIntroductionDay => "drug_introduction_day",
        })
    }
}

/// Domain enforced before a matched-baseline value can enter the typed store.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MatchedBaselineInputDomain {
    FiniteF64,
    NonNegativeFiniteF64,
    BooleanF64,
    NonEmptyUtf8,
    U32DayIndex,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MatchedBaselineInputDescriptor {
    pub name: String,
    pub destination: MatchedBaselineInputDestination,
    pub domain: MatchedBaselineInputDomain,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MatchedBaselineInputError {
    Duplicate {
        destination: MatchedBaselineInputDestination,
        name: String,
    },
    Unknown {
        destination: MatchedBaselineInputDestination,
        name: String,
    },
    Missing {
        destination: MatchedBaselineInputDestination,
        name: String,
    },
    NonFiniteNumeric {
        name: String,
        value_bits: u64,
    },
    NumericDomainViolation {
        name: String,
        domain: MatchedBaselineInputDomain,
        value_bits: u64,
    },
    EmptyString {
        name: String,
    },
    DrugIntroductionDayOutOfRange {
        name: String,
        day: usize,
    },
    InputLayoutMismatch {
        actual_sha256: [u8; 32],
    },
    NestedGetOrDefaultConsumptionCapture,
    GetOrDefaultConsumptionContractMismatch {
        expected_record_count: usize,
        actual_record_count: usize,
        expected_key_count: usize,
        actual_key_count: usize,
        expected_source_count: usize,
        actual_source_count: usize,
        expected_fallback_count: usize,
        actual_fallback_count: usize,
        expected_sha256: [u8; 32],
        actual_sha256: [u8; 32],
    },
    GetOrDefaultFallbackContractMismatch {
        expected_count: usize,
        actual_count: usize,
        expected_sha256: [u8; 32],
        actual_sha256: [u8; 32],
    },
    DirectParameterConsumptionContractMismatch {
        expected_count: usize,
        actual_count: usize,
        expected_sha256: [u8; 32],
        actual_sha256: [u8; 32],
    },
}

impl fmt::Display for MatchedBaselineInputError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Duplicate { destination, name } => {
                write!(f, "duplicate matched-baseline {destination} input {name}")
            }
            Self::Unknown { destination, name } => {
                write!(f, "unknown matched-baseline {destination} input {name}")
            }
            Self::Missing { destination, name } => {
                write!(f, "missing matched-baseline {destination} input {name}")
            }
            Self::NonFiniteNumeric { name, value_bits } => write!(
                f,
                "matched-baseline numeric input {name} is not finite (bits={value_bits:#018x})"
            ),
            Self::NumericDomainViolation {
                name,
                domain,
                value_bits,
            } => write!(
                f,
                "matched-baseline numeric input {name} violates {domain:?} (bits={value_bits:#018x})"
            ),
            Self::EmptyString { name } => {
                write!(f, "matched-baseline string input {name} is empty")
            }
            Self::DrugIntroductionDayOutOfRange { name, day } => write!(
                f,
                "matched-baseline drug introduction day {name}={day} exceeds u32"
            ),
            Self::InputLayoutMismatch { actual_sha256 } => write!(
                f,
                "parameter names or lookup rules differ from the reference model (layout {}). \
                 Check the edited key names and types.",
                hex_sha256(actual_sha256),
            ),
            Self::NestedGetOrDefaultConsumptionCapture => f.write_str(
                "matched-baseline get_or_default consumption capture is already active",
            ),
            Self::GetOrDefaultConsumptionContractMismatch {
                expected_record_count,
                actual_record_count,
                expected_key_count,
                actual_key_count,
                expected_source_count,
                actual_source_count,
                expected_fallback_count,
                actual_fallback_count,
                expected_sha256,
                actual_sha256,
            } => write!(
                f,
                "matched-baseline get_or_default consumption contract differs: expected \
                 records={expected_record_count} keys={expected_key_count} \
                 source={expected_source_count} fallback={expected_fallback_count} sha256={}, \
                 actual records={actual_record_count} keys={actual_key_count} \
                 source={actual_source_count} fallback={actual_fallback_count} sha256={}",
                hex_sha256(expected_sha256),
                hex_sha256(actual_sha256),
            ),
            Self::GetOrDefaultFallbackContractMismatch {
                expected_count,
                actual_count,
                expected_sha256,
                actual_sha256,
            } => write!(
                f,
                "matched-baseline get_or_default fallback contract differs: expected \
                 count={expected_count} sha256={}, actual count={actual_count} sha256={}",
                hex_sha256(expected_sha256),
                hex_sha256(actual_sha256),
            ),
            Self::DirectParameterConsumptionContractMismatch {
                expected_count,
                actual_count,
                expected_sha256,
                actual_sha256,
            } => write!(
                f,
                "matched-baseline direct parameter-consumption contract differs: expected \
                 count={expected_count} sha256={}, actual count={actual_count} sha256={}",
                hex_sha256(expected_sha256),
                hex_sha256(actual_sha256),
            ),
        }
    }
}

impl std::error::Error for MatchedBaselineInputError {}

// The reference identity belongs to the reviewed values, not to whatever
// happens to be compiled today. A legitimate edit creates a new identity.
// Check the historical file separately before adding the disabled V3 controls.
#[cfg(test)]
const ORIGINAL_EQ01_SHA256: [u8; 32] = [
    0x3f, 0xdd, 0x0d, 0x4b, 0x14, 0x18, 0x23, 0x6f, 0x8c, 0xea, 0x7c, 0x07, 0x9b, 0x4c, 0xe7, 0xf2,
    0x50, 0xc9, 0xf7, 0x2c, 0x8d, 0xb2, 0x66, 0x4e, 0x15, 0xf0, 0xc6, 0xab, 0x13, 0x6c, 0x23, 0x85,
];
const V1_REFERENCE_INPUT_SHA256: [u8; 32] = [
    0x60, 0x89, 0xf1, 0xc6, 0x6b, 0xf6, 0xdd, 0xb5, 0xff, 0x93, 0x22, 0x46, 0x42, 0x76, 0xfa, 0x88,
    0x2c, 0x19, 0x7c, 0x83, 0x4d, 0x5b, 0xf1, 0xc8, 0x4f, 0x56, 0x18, 0xe9, 0x8f, 0xe2, 0x37, 0xa8,
];
const V1_INPUT_LAYOUT_SHA256: [u8; 32] = [
    0x7f, 0x13, 0xdf, 0x5b, 0x6c, 0x1a, 0x0e, 0xab, 0x5f, 0xd8, 0xa2, 0xad, 0x4c, 0xb8, 0x0e, 0xa6,
    0x53, 0x42, 0x90, 0xfa, 0x9c, 0xba, 0x8d, 0xd3, 0x7c, 0x5d, 0x01, 0x29, 0x64, 0x34, 0x97, 0xba,
];

// Exact v3 construction-time `get_or_default` consumption after the EQ-01 P2
// adoption of the original team's current (775ab76) model-read settings.
// Encoding is one
// byte-sorted ASCII row per unique call result:
// `key<TAB>declared_default_f64_bits_lower_hex<TAB>source|fallback<LF>`.
const V1_GET_OR_DEFAULT_CONSUMPTION_RECORD_COUNT: usize = 12_124;
const V1_GET_OR_DEFAULT_CONSUMPTION_KEY_COUNT: usize = 12_122;
const V1_GET_OR_DEFAULT_SOURCE_COUNT: usize = 10_403;
const V1_GET_OR_DEFAULT_FALLBACK_COUNT: usize = 1_721;
const V1_GET_OR_DEFAULT_CONSUMPTION_TSV_SHA256: [u8; 32] = [
    0x48, 0x67, 0x29, 0x17, 0x82, 0xb1, 0x49, 0x18, 0x3f, 0x0f, 0x0f, 0x6a, 0x07, 0x96, 0xad, 0x1e,
    0xb6, 0x7d, 0x8d, 0xf9, 0x45, 0x4f, 0xfe, 0x4a, 0x6f, 0x84, 0x8f, 0xff, 0x92, 0x40, 0xb1, 0x41,
];
const V1_GET_OR_DEFAULT_FALLBACK_TSV_SHA256: [u8; 32] = [
    0x00, 0xe9, 0x51, 0x20, 0x01, 0xc2, 0x7c, 0x14, 0xd4, 0x0c, 0xf5, 0x60, 0x62, 0xbd, 0xf3, 0xc0,
    0x42, 0x82, 0x01, 0xf9, 0xf0, 0x96, 0xa0, 0x7b, 0x0d, 0x3d, 0xc1, 0xd2, 0xa6, 0xdc, 0x77, 0xa5,
];
const V1_DIRECT_PARAMETER_CONSUMPTION_COUNT: usize = 6_629;
const V1_DIRECT_PARAMETER_CONSUMPTION_TSV_SHA256: [u8; 32] = [
    0x72, 0xfc, 0x0b, 0xc4, 0x31, 0x01, 0xa9, 0x8f, 0x16, 0x5d, 0xa1, 0x66, 0xea, 0xa0, 0xe6, 0x14,
    0xe9, 0xca, 0xdb, 0x6e, 0x2b, 0x02, 0xd2, 0x36, 0x1c, 0x76, 0xf9, 0x26, 0x06, 0xb0, 0x96, 0xce,
];

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum GetOrDefaultResolution {
    Fallback,
    Source,
}

impl GetOrDefaultResolution {
    fn encoded(self) -> &'static [u8] {
        match self {
            Self::Fallback => b"fallback",
            Self::Source => b"source",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct GetOrDefaultConsumptionRecord {
    key: String,
    default_value_bits: u64,
    resolution: GetOrDefaultResolution,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct DirectParameterConsumptionRecord {
    kind: &'static str,
    key: String,
    source_value_bits: Option<u64>,
    fallback_value_bits: Option<u64>,
    transform: &'static str,
}

#[derive(Default)]
struct GetOrDefaultConsumptionCapture {
    records: BTreeSet<GetOrDefaultConsumptionRecord>,
    direct_records: BTreeSet<DirectParameterConsumptionRecord>,
}

thread_local! {
    static GET_OR_DEFAULT_CONSUMPTION_CAPTURE: RefCell<Option<GetOrDefaultConsumptionCapture>> =
        const { RefCell::new(None) };
}

#[cfg(test)]
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct ParameterAccessorConsumptionRecord {
    destination: &'static str,
    accessor: &'static str,
    key: String,
    source_present: bool,
    fallback_value_bits: Option<u64>,
    transform: &'static str,
}

#[cfg(test)]
#[derive(Default)]
pub(crate) struct ParameterAccessorConsumptionCapture {
    records: BTreeSet<ParameterAccessorConsumptionRecord>,
}

#[cfg(test)]
thread_local! {
    static PARAMETER_ACCESSOR_CONSUMPTION_CAPTURE:
        RefCell<Option<ParameterAccessorConsumptionCapture>> = const { RefCell::new(None) };
}

#[cfg(test)]
pub(crate) struct ParameterAccessorConsumptionCaptureGuard {
    active: bool,
}

#[cfg(test)]
impl ParameterAccessorConsumptionCaptureGuard {
    pub(crate) fn start() -> Self {
        PARAMETER_ACCESSOR_CONSUMPTION_CAPTURE.with(|slot| {
            let mut slot = slot.borrow_mut();
            assert!(
                slot.is_none(),
                "parameter accessor capture is already active"
            );
            *slot = Some(ParameterAccessorConsumptionCapture::default());
        });
        Self { active: true }
    }

    pub(crate) fn finish(mut self) -> ParameterAccessorConsumptionCapture {
        let capture = PARAMETER_ACCESSOR_CONSUMPTION_CAPTURE.with(|slot| {
            slot.borrow_mut()
                .take()
                .expect("parameter accessor capture should be active")
        });
        self.active = false;
        capture
    }
}

#[cfg(test)]
impl Drop for ParameterAccessorConsumptionCaptureGuard {
    fn drop(&mut self) {
        if self.active {
            PARAMETER_ACCESSOR_CONSUMPTION_CAPTURE.with(|slot| {
                slot.borrow_mut().take();
            });
        }
    }
}

#[cfg(test)]
impl ParameterAccessorConsumptionCapture {
    pub(crate) fn records(&self) -> &BTreeSet<ParameterAccessorConsumptionRecord> {
        &self.records
    }

    pub(crate) fn canonical_sha256(&self) -> [u8; 32] {
        let mut hasher = Sha256::new();
        for record in &self.records {
            hasher.update(record.destination.as_bytes());
            hasher.update(b"\t");
            hasher.update(record.accessor.as_bytes());
            hasher.update(b"\t");
            hasher.update(record.key.as_bytes());
            hasher.update(b"\t");
            hasher.update(if record.source_present {
                b"source".as_slice()
            } else {
                b"absent".as_slice()
            });
            hasher.update(b"\t");
            update_optional_f64_bits(&mut hasher, record.fallback_value_bits, b"none");
            hasher.update(b"\t");
            hasher.update(record.transform.as_bytes());
            hasher.update(b"\n");
        }
        hasher.finalize().into()
    }

    pub(crate) fn canonical_sha256_hex(&self) -> String {
        hex_sha256(&self.canonical_sha256())
    }

    pub(crate) fn source_keys(&self, destination: &str) -> BTreeSet<String> {
        self.records
            .iter()
            .filter(|record| record.destination == destination && record.source_present)
            .map(|record| record.key.clone())
            .collect()
    }

    pub(crate) fn contains_accessor(&self, accessor: &str) -> bool {
        self.records
            .iter()
            .any(|record| record.accessor == accessor)
    }

    pub(crate) fn canonical_rows(&self) -> impl Iterator<Item = String> + '_ {
        self.records.iter().map(|record| {
            format!(
                "{}\t{}\t{}\t{}\t{}\t{}",
                record.destination,
                record.accessor,
                record.key,
                if record.source_present {
                    "source"
                } else {
                    "absent"
                },
                record
                    .fallback_value_bits
                    .map(encode_lower_hex_u64)
                    .map(|value| String::from_utf8(value.to_vec()).expect("hex is UTF-8"))
                    .unwrap_or_else(|| "none".to_string()),
                record.transform,
            )
        })
    }
}

#[cfg(test)]
fn record_parameter_accessor_consumption(
    destination: &'static str,
    accessor: &'static str,
    key: &str,
    source_present: bool,
    fallback_value_bits: Option<u64>,
    transform: &'static str,
) {
    PARAMETER_ACCESSOR_CONSUMPTION_CAPTURE.with(|slot| {
        if let Some(capture) = slot.borrow_mut().as_mut() {
            capture.records.insert(ParameterAccessorConsumptionRecord {
                destination,
                accessor,
                key: key.to_string(),
                source_present,
                fallback_value_bits,
                transform,
            });
        }
    });
}

struct GetOrDefaultConsumptionCaptureGuard {
    active: bool,
}

impl GetOrDefaultConsumptionCaptureGuard {
    fn start() -> Result<Self, MatchedBaselineInputError> {
        let started = GET_OR_DEFAULT_CONSUMPTION_CAPTURE.with(|slot| {
            let mut slot = slot.borrow_mut();
            if slot.is_some() {
                false
            } else {
                *slot = Some(GetOrDefaultConsumptionCapture::default());
                true
            }
        });
        if !started {
            return Err(MatchedBaselineInputError::NestedGetOrDefaultConsumptionCapture);
        }
        Ok(Self { active: true })
    }

    fn finish(mut self) -> GetOrDefaultConsumptionCapture {
        let capture = GET_OR_DEFAULT_CONSUMPTION_CAPTURE.with(|slot| {
            slot.borrow_mut()
                .take()
                .expect("get_or_default consumption capture should be active")
        });
        self.active = false;
        capture
    }
}

impl Drop for GetOrDefaultConsumptionCaptureGuard {
    fn drop(&mut self) {
        if self.active {
            GET_OR_DEFAULT_CONSUMPTION_CAPTURE.with(|slot| {
                slot.borrow_mut().take();
            });
        }
    }
}

fn record_get_or_default_consumption(
    key: &str,
    default_value_bits: u64,
    resolution: GetOrDefaultResolution,
) {
    GET_OR_DEFAULT_CONSUMPTION_CAPTURE.with(|slot| {
        let mut slot = slot.borrow_mut();
        let capture = slot
            .as_mut()
            .expect("get_or_default may only run inside matched-baseline construction");
        capture.records.insert(GetOrDefaultConsumptionRecord {
            key: key.to_string(),
            default_value_bits,
            resolution,
        });
    });
}

fn record_direct_parameter_consumption(
    kind: &'static str,
    key: &str,
    source: Option<f64>,
    fallback: Option<f64>,
    transform: &'static str,
) {
    GET_OR_DEFAULT_CONSUMPTION_CAPTURE.with(|slot| {
        let mut slot = slot.borrow_mut();
        let capture = slot
            .as_mut()
            .expect("direct parameter reads may only run inside matched-baseline construction");
        capture
            .direct_records
            .insert(DirectParameterConsumptionRecord {
                kind,
                key: key.to_string(),
                source_value_bits: source.map(f64::to_bits),
                fallback_value_bits: fallback.map(f64::to_bits),
                transform,
            });
    });
}

fn encode_lower_hex_u64(value: u64) -> [u8; 16] {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut encoded = [0_u8; 16];
    for (index, output) in encoded.iter_mut().enumerate() {
        let shift = 4 * (15 - index);
        *output = HEX[((value >> shift) & 0x0f) as usize];
    }
    encoded
}

fn get_or_default_consumption_tsv_sha256(
    records: &BTreeSet<GetOrDefaultConsumptionRecord>,
) -> [u8; 32] {
    let mut hasher = Sha256::new();
    for record in records {
        hasher.update(record.key.as_bytes());
        hasher.update(b"\t");
        hasher.update(encode_lower_hex_u64(record.default_value_bits));
        hasher.update(b"\t");
        hasher.update(record.resolution.encoded());
        hasher.update(b"\n");
    }
    hasher.finalize().into()
}

fn get_or_default_fallback_tsv_sha256(
    records: &BTreeSet<GetOrDefaultConsumptionRecord>,
) -> [u8; 32] {
    let mut hasher = Sha256::new();
    for record in records
        .iter()
        .filter(|record| record.resolution == GetOrDefaultResolution::Fallback)
    {
        hasher.update(record.key.as_bytes());
        hasher.update(b"\t");
        hasher.update(encode_lower_hex_u64(record.default_value_bits));
        hasher.update(b"\n");
    }
    hasher.finalize().into()
}

fn update_optional_f64_bits(hasher: &mut Sha256, value: Option<u64>, missing: &[u8]) {
    if let Some(value) = value {
        hasher.update(encode_lower_hex_u64(value));
    } else {
        hasher.update(missing);
    }
}

fn direct_parameter_consumption_tsv_sha256(
    records: &BTreeSet<DirectParameterConsumptionRecord>,
) -> [u8; 32] {
    let mut hasher = Sha256::new();
    for record in records {
        hasher.update(record.kind.as_bytes());
        hasher.update(b"\t");
        hasher.update(record.key.as_bytes());
        hasher.update(b"\t");
        update_optional_f64_bits(&mut hasher, record.source_value_bits, b"absent");
        hasher.update(b"\t");
        update_optional_f64_bits(&mut hasher, record.fallback_value_bits, b"none");
        hasher.update(b"\t");
        hasher.update(record.transform.as_bytes());
        hasher.update(b"\n");
    }
    hasher.finalize().into()
}

fn validate_direct_parameter_consumption_against(
    records: &BTreeSet<DirectParameterConsumptionRecord>,
    expected_count: usize,
    expected_sha256: [u8; 32],
) -> Result<(usize, [u8; 32]), MatchedBaselineInputError> {
    let (actual_count, actual_sha256) = summarize_direct_parameter_consumption(records);
    if actual_count != expected_count || actual_sha256 != expected_sha256 {
        return Err(
            MatchedBaselineInputError::DirectParameterConsumptionContractMismatch {
                expected_count,
                actual_count,
                expected_sha256,
                actual_sha256,
            },
        );
    }
    Ok((actual_count, actual_sha256))
}

fn summarize_direct_parameter_consumption(
    records: &BTreeSet<DirectParameterConsumptionRecord>,
) -> (usize, [u8; 32]) {
    (
        records.len(),
        direct_parameter_consumption_tsv_sha256(records),
    )
}

fn validate_direct_parameter_consumption(
    records: &BTreeSet<DirectParameterConsumptionRecord>,
) -> Result<(usize, [u8; 32]), MatchedBaselineInputError> {
    validate_direct_parameter_consumption_against(
        records,
        V1_DIRECT_PARAMETER_CONSUMPTION_COUNT,
        V1_DIRECT_PARAMETER_CONSUMPTION_TSV_SHA256,
    )
}

#[allow(clippy::too_many_arguments)]
fn validate_get_or_default_consumption_capture_against(
    capture: &GetOrDefaultConsumptionCapture,
    expected_record_count: usize,
    expected_key_count: usize,
    expected_source_count: usize,
    expected_fallback_count: usize,
    expected_sha256: [u8; 32],
) -> Result<(usize, usize, usize, [u8; 32], [u8; 32]), MatchedBaselineInputError> {
    let actual = summarize_get_or_default_consumption_capture(capture);
    let actual_record_count = actual.0;
    let actual_key_count = actual.1;
    let actual_source_count = actual.2;
    let actual_fallback_count = actual_record_count - actual_source_count;
    let actual_sha256 = actual.3;
    if actual_record_count != expected_record_count
        || actual_key_count != expected_key_count
        || actual_source_count != expected_source_count
        || actual_fallback_count != expected_fallback_count
        || actual_sha256 != expected_sha256
    {
        return Err(
            MatchedBaselineInputError::GetOrDefaultConsumptionContractMismatch {
                expected_record_count,
                actual_record_count,
                expected_key_count,
                actual_key_count,
                expected_source_count,
                actual_source_count,
                expected_fallback_count,
                actual_fallback_count,
                expected_sha256,
                actual_sha256,
            },
        );
    }
    Ok(actual)
}

fn summarize_get_or_default_consumption_capture(
    capture: &GetOrDefaultConsumptionCapture,
) -> (usize, usize, usize, [u8; 32], [u8; 32]) {
    let record_count = capture.records.len();
    let key_count = capture
        .records
        .iter()
        .map(|record| record.key.as_str())
        .collect::<BTreeSet<_>>()
        .len();
    let source_count = capture
        .records
        .iter()
        .filter(|record| record.resolution == GetOrDefaultResolution::Source)
        .count();
    (
        record_count,
        key_count,
        source_count,
        get_or_default_consumption_tsv_sha256(&capture.records),
        get_or_default_fallback_tsv_sha256(&capture.records),
    )
}

fn validate_get_or_default_consumption_capture(
    capture: &GetOrDefaultConsumptionCapture,
) -> Result<(usize, usize, usize, [u8; 32], [u8; 32]), MatchedBaselineInputError> {
    let validated = validate_get_or_default_consumption_capture_against(
        capture,
        V1_GET_OR_DEFAULT_CONSUMPTION_RECORD_COUNT,
        V1_GET_OR_DEFAULT_CONSUMPTION_KEY_COUNT,
        V1_GET_OR_DEFAULT_SOURCE_COUNT,
        V1_GET_OR_DEFAULT_FALLBACK_COUNT,
        V1_GET_OR_DEFAULT_CONSUMPTION_TSV_SHA256,
    )?;
    let actual_fallback_count = validated.0 - validated.2;
    let actual_fallback_sha256 = validated.4;
    if actual_fallback_count != V1_GET_OR_DEFAULT_FALLBACK_COUNT
        || actual_fallback_sha256 != V1_GET_OR_DEFAULT_FALLBACK_TSV_SHA256
    {
        return Err(
            MatchedBaselineInputError::GetOrDefaultFallbackContractMismatch {
                expected_count: V1_GET_OR_DEFAULT_FALLBACK_COUNT,
                actual_count: actual_fallback_count,
                expected_sha256: V1_GET_OR_DEFAULT_FALLBACK_TSV_SHA256,
                actual_sha256: actual_fallback_sha256,
            },
        );
    }
    Ok(validated)
}

fn hex_sha256(value: &[u8; 32]) -> String {
    use std::fmt::Write as _;
    let mut output = String::with_capacity(64);
    for byte in value {
        write!(&mut output, "{byte:02x}").expect("writing to String cannot fail");
    }
    output
}

const REGION_VARIANTS: [Region; 7] = [
    Region::NorthAmerica,
    Region::SouthAmerica,
    Region::Africa,
    Region::Asia,
    Region::Europe,
    Region::Oceania,
    Region::Home,
];

const AGE_BUCKETS: [AgeCategory; AGE_CATEGORY_SEQUENCE.len()] = AGE_CATEGORY_SEQUENCE;
const AGE_BUCKET_COUNT: usize = AGE_BUCKETS.len();

// ---------------- 2) Parameter store & struct definitions ----------------
#[derive(Debug)]
pub struct ParameterStore {
    pub globals: GlobalScalars,
    pub immunodeficiency: ImmunodeficiencyParameters,
    pub region: RegionParameters,
    pub syndrome: SyndromeParameters,
    pub sex: SexParameters,
    pub vaccination: VaccinationParameters,
    pub drug: DrugParameters,
    pub bacteria: BacteriaParameters,
    pub clearance: ClearanceParameters,
    pub drug_bacteria: DrugBacteriaMatrix,
    pub region_bacteria: RegionBacteriaAcquisition,
    pub age_categories: AgeCategoryParameters,
    #[allow(dead_code)]
    pub age_tables: AgeTables,
    pub environmental_floors: EnvironmentalMechanismFloors,
    pub hgt: HgtMatrix,
    pub resistance_mechanism: ResistanceMechanismParameters,
    pub bacteria_mechanism_emergence: BacteriaMechanismEmergenceRates,
    pub bacteria_mechanism_status: BacteriaMechanismStatuses,
    source_numeric: HashMap<String, f64>,
    source_strings: HashMap<String, String>,
    source_drug_introduction_days: HashMap<String, usize>,
    matched_baseline_identity_sha256: [u8; 32],
    get_or_default_consumption_record_count: usize,
    get_or_default_consumption_key_count: usize,
    get_or_default_source_count: usize,
    get_or_default_consumption_sha256: [u8; 32],
    get_or_default_fallback_count: usize,
    get_or_default_fallback_sha256: [u8; 32],
    direct_parameter_consumption_count: usize,
    direct_parameter_consumption_sha256: [u8; 32],
    official_v1_default_consumption_contract_bound: bool,
    #[cfg(test)]
    constructor_consumed_numeric_source_keys: BTreeSet<String>,
}

/// Validated V3 inputs with the source values and lookup history used for replay checks.
pub type MatchedBaselineInputs = ParameterStore;

impl ParameterStore {
    fn from_parameter_map(map: &HashMap<String, f64>) -> Self {
        Self::try_from_matched_baseline_entries(
            map.iter().map(|(name, value)| (name.clone(), *value)),
            STRING_PARAMETERS
                .iter()
                .map(|(name, value)| (name.clone(), value.clone())),
            DRUG_INTRODUCTION_DATES
                .iter()
                .map(|(name, day)| ((*name).to_string(), *day)),
        )
        .unwrap_or_else(|error| panic!("invalid matched-baseline parameter source: {error}"))
    }

    pub fn try_from_matched_baseline_entries(
        numeric_entries: impl IntoIterator<Item = (String, f64)>,
        string_entries: impl IntoIterator<Item = (String, String)>,
        drug_introduction_entries: impl IntoIterator<Item = (String, usize)>,
    ) -> Result<Self, MatchedBaselineInputError> {
        let mut numeric = HashMap::new();
        for (name, value) in numeric_entries {
            if numeric.insert(name.clone(), value).is_some() {
                return Err(MatchedBaselineInputError::Duplicate {
                    destination: MatchedBaselineInputDestination::NumericParameter,
                    name,
                });
            }
            if !value.is_finite() {
                return Err(MatchedBaselineInputError::NonFiniteNumeric {
                    name,
                    value_bits: value.to_bits(),
                });
            }
        }

        let mut strings = HashMap::new();
        for (name, value) in string_entries {
            if strings.insert(name.clone(), value.clone()).is_some() {
                return Err(MatchedBaselineInputError::Duplicate {
                    destination: MatchedBaselineInputDestination::StringParameter,
                    name,
                });
            }
            if value.is_empty() {
                return Err(MatchedBaselineInputError::EmptyString { name });
            }
        }

        let mut drug_introduction_days = HashMap::new();
        for (name, day) in drug_introduction_entries {
            if drug_introduction_days.insert(name.clone(), day).is_some() {
                return Err(MatchedBaselineInputError::Duplicate {
                    destination: MatchedBaselineInputDestination::DrugIntroductionDay,
                    name,
                });
            }
            if day > u32::MAX as usize {
                return Err(MatchedBaselineInputError::DrugIntroductionDayOutOfRange { name, day });
            }
        }

        Self::validate_exact_names(
            MatchedBaselineInputDestination::NumericParameter,
            numeric.keys().cloned().collect(),
            PARAMETERS.keys().cloned().collect(),
        )?;
        Self::validate_exact_names(
            MatchedBaselineInputDestination::StringParameter,
            strings.keys().cloned().collect(),
            STRING_PARAMETERS.keys().cloned().collect(),
        )?;
        Self::validate_exact_names(
            MatchedBaselineInputDestination::DrugIntroductionDay,
            drug_introduction_days.keys().cloned().collect(),
            DRUG_SHORT_NAMES
                .iter()
                .map(|name| (*name).to_string())
                .collect(),
        )?;

        for key in [
            RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY,
            RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY,
            RUN_PATHWAY_HGT_MULTIPLIER_KEY,
            RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY,
            RUN_PATHWAY_RATCHET_ENABLED_KEY,
        ] {
            let value = *numeric
                .get(key)
                .ok_or_else(|| MatchedBaselineInputError::Missing {
                    destination: MatchedBaselineInputDestination::NumericParameter,
                    name: key.to_string(),
                })?;
            if key == RUN_PATHWAY_RATCHET_ENABLED_KEY {
                if value != 0.0 && value != 1.0 {
                    return Err(MatchedBaselineInputError::NumericDomainViolation {
                        name: key.to_string(),
                        domain: MatchedBaselineInputDomain::BooleanF64,
                        value_bits: value.to_bits(),
                    });
                }
            } else if value < 0.0 {
                return Err(MatchedBaselineInputError::NumericDomainViolation {
                    name: key.to_string(),
                    domain: MatchedBaselineInputDomain::NonNegativeFiniteF64,
                    value_bits: value.to_bits(),
                });
            }
        }

        let matched_baseline_identity_sha256 =
            Self::identity_for_sources(&numeric, &strings, &drug_introduction_days);
        let num_bacteria = BACTERIA_LIST.len();
        let num_drugs = DRUG_SHORT_NAMES.len();
        let consumption_capture = GetOrDefaultConsumptionCaptureGuard::start()?;

        let globals = GlobalScalars::from_map(&numeric);
        let immunodeficiency = ImmunodeficiencyParameters::from_map(&numeric);
        let region = RegionParameters::from_map(&numeric);
        let syndrome = SyndromeParameters::from_map(&numeric);
        let sex = SexParameters::from_map(&numeric);
        let vaccination = VaccinationParameters::from_map(&numeric);
        let drug = DrugParameters::from_map(&numeric, num_drugs);
        let bacteria = BacteriaParameters::from_map(&numeric, num_bacteria);
        let clearance = ClearanceParameters::from_map(&numeric, num_bacteria);
        let drug_bacteria = DrugBacteriaMatrix::from_map(&numeric, num_bacteria, num_drugs);
        let region_bacteria = RegionBacteriaAcquisition::from_map(&numeric, num_bacteria);
        let age_categories = AgeCategoryParameters::from_map(&numeric, num_bacteria);
        let age_tables = AgeTables::from_map(&numeric, num_bacteria);
        let environmental_floors = EnvironmentalMechanismFloors::from_map(&numeric, num_bacteria);
        let hgt = HgtMatrix::from_map(&numeric, num_bacteria);
        let resistance_mechanism = ResistanceMechanismParameters::from_map(&numeric);
        let bacteria_mechanism_emergence =
            BacteriaMechanismEmergenceRates::from_map(&numeric, BACTERIA_LIST.len());
        let bacteria_mechanism_status =
            BacteriaMechanismStatuses::from_emergence(&bacteria_mechanism_emergence);
        let consumption_capture = consumption_capture.finish();
        let official_v1_default_consumption_contract_bound =
            matched_baseline_identity_sha256 == V1_REFERENCE_INPUT_SHA256;
        if !official_v1_default_consumption_contract_bound {
            let actual_sha256 = Self::input_layout_sha256(
                &numeric,
                &strings,
                &drug_introduction_days,
                &consumption_capture,
            );
            if actual_sha256 != V1_INPUT_LAYOUT_SHA256 {
                return Err(MatchedBaselineInputError::InputLayoutMismatch { actual_sha256 });
            }
        }
        let (
            get_or_default_consumption_record_count,
            get_or_default_consumption_key_count,
            get_or_default_source_count,
            get_or_default_consumption_sha256,
            get_or_default_fallback_sha256,
        ) = if official_v1_default_consumption_contract_bound {
            validate_get_or_default_consumption_capture(&consumption_capture)?
        } else {
            summarize_get_or_default_consumption_capture(&consumption_capture)
        };
        let get_or_default_fallback_count =
            get_or_default_consumption_record_count - get_or_default_source_count;
        let (direct_parameter_consumption_count, direct_parameter_consumption_sha256) =
            if official_v1_default_consumption_contract_bound {
                validate_direct_parameter_consumption(&consumption_capture.direct_records)?
            } else {
                summarize_direct_parameter_consumption(&consumption_capture.direct_records)
            };
        #[cfg(test)]
        let constructor_consumed_numeric_source_keys = consumption_capture
            .records
            .iter()
            .filter(|record| record.resolution == GetOrDefaultResolution::Source)
            .map(|record| record.key.clone())
            .chain(
                consumption_capture
                    .direct_records
                    .iter()
                    .filter(|record| record.source_value_bits.is_some())
                    .map(|record| record.key.clone()),
            )
            .collect();

        Ok(ParameterStore {
            globals,
            immunodeficiency,
            region,
            syndrome,
            sex,
            vaccination,
            drug,
            bacteria,
            clearance,
            drug_bacteria,
            region_bacteria,
            age_categories,
            age_tables,
            environmental_floors,
            hgt,
            resistance_mechanism,
            bacteria_mechanism_emergence,
            bacteria_mechanism_status,
            source_numeric: numeric,
            source_strings: strings,
            source_drug_introduction_days: drug_introduction_days,
            matched_baseline_identity_sha256,
            get_or_default_consumption_record_count,
            get_or_default_consumption_key_count,
            get_or_default_source_count,
            get_or_default_consumption_sha256,
            get_or_default_fallback_count,
            get_or_default_fallback_sha256,
            direct_parameter_consumption_count,
            direct_parameter_consumption_sha256,
            official_v1_default_consumption_contract_bound,
            #[cfg(test)]
            constructor_consumed_numeric_source_keys,
        })
    }

    fn validate_exact_names(
        destination: MatchedBaselineInputDestination,
        actual: BTreeSet<String>,
        expected: BTreeSet<String>,
    ) -> Result<(), MatchedBaselineInputError> {
        if let Some(name) = actual.difference(&expected).next() {
            return Err(MatchedBaselineInputError::Unknown {
                destination,
                name: name.clone(),
            });
        }
        if let Some(name) = expected.difference(&actual).next() {
            return Err(MatchedBaselineInputError::Missing {
                destination,
                name: name.clone(),
            });
        }
        Ok(())
    }

    // An edited Git revision may change input values, including derived
    // fallbacks. It must still supply the same typed names and read them
    // through the same accessors. Keep the actual value digests separately.
    fn input_layout_sha256(
        numeric: &HashMap<String, f64>,
        strings: &HashMap<String, String>,
        days: &HashMap<String, usize>,
        reads: &GetOrDefaultConsumptionCapture,
    ) -> [u8; 32] {
        let mut hash = Sha256::new();
        let mut field =
            |bytes: &[u8]| Self::emit_identity_bytes(&mut |part| hash.update(part), bytes);
        field(b"amr-input-layout-v1");
        for (kind, names) in [
            (b"N", numeric.keys().collect::<BTreeSet<_>>()),
            (b"S", strings.keys().collect()),
            (b"D", days.keys().collect()),
        ] {
            for key in names {
                field(kind);
                field(key.as_bytes());
            }
        }
        for read in &reads.records {
            field(b"default");
            field(read.key.as_bytes());
            field(read.resolution.encoded());
        }
        for read in &reads.direct_records {
            field(read.kind.as_bytes());
            field(read.key.as_bytes());
            field(&[
                u8::from(read.source_value_bits.is_some()),
                u8::from(read.fallback_value_bits.is_some()),
            ]);
            field(read.transform.as_bytes());
        }
        hash.finalize().into()
    }

    fn identity_for_sources(
        numeric: &HashMap<String, f64>,
        strings: &HashMap<String, String>,
        drug_introduction_days: &HashMap<String, usize>,
    ) -> [u8; 32] {
        let mut hasher = Sha256::new();
        Self::visit_identity_sources(numeric, strings, drug_introduction_days, |chunk| {
            hasher.update(chunk)
        });
        hasher.finalize().into()
    }

    fn visit_identity_sources(
        numeric: &HashMap<String, f64>,
        strings: &HashMap<String, String>,
        drug_introduction_days: &HashMap<String, usize>,
        mut emit: impl FnMut(&[u8]),
    ) {
        emit(b"amr-matched-baseline-inputs-v1\0");

        let mut numeric_entries = numeric.iter().collect::<Vec<_>>();
        numeric_entries.sort_unstable_by(|left, right| left.0.cmp(right.0));
        for (name, value) in numeric_entries {
            emit(b"N");
            Self::emit_identity_bytes(&mut emit, name.as_bytes());
            emit(&value.to_bits().to_be_bytes());
        }

        let mut string_entries = strings.iter().collect::<Vec<_>>();
        string_entries.sort_unstable_by(|left, right| left.0.cmp(right.0));
        for (name, value) in string_entries {
            emit(b"S");
            Self::emit_identity_bytes(&mut emit, name.as_bytes());
            Self::emit_identity_bytes(&mut emit, value.as_bytes());
        }

        let mut introduction_entries = drug_introduction_days.iter().collect::<Vec<_>>();
        introduction_entries.sort_unstable_by(|left, right| left.0.cmp(right.0));
        for (name, day) in introduction_entries {
            emit(b"D");
            Self::emit_identity_bytes(&mut emit, name.as_bytes());
            emit(&(*day as u64).to_be_bytes());
        }
    }

    fn emit_identity_bytes(emit: &mut impl FnMut(&[u8]), bytes: &[u8]) {
        emit(&(bytes.len() as u64).to_be_bytes());
        emit(bytes);
    }

    #[inline]
    pub fn numeric_value(&self, key: &str) -> Option<f64> {
        let value = self.source_numeric.get(key).copied();
        #[cfg(test)]
        record_parameter_accessor_consumption(
            "numeric",
            "undeclared_numeric_value",
            key,
            value.is_some(),
            None,
            "undeclared_optional_numeric",
        );
        value
    }

    #[inline]
    pub(crate) fn optional_numeric_declared(
        &self,
        key: &str,
        _transform: &'static str,
    ) -> Option<f64> {
        let value = self.source_numeric.get(key).copied();
        #[cfg(test)]
        record_parameter_accessor_consumption(
            "numeric",
            "optional_numeric_declared",
            key,
            value.is_some(),
            None,
            _transform,
        );
        value
    }

    #[inline]
    pub(crate) fn numeric_or_declared(
        &self,
        key: &str,
        fallback: f64,
        _transform: &'static str,
    ) -> f64 {
        let value = self.source_numeric.get(key).copied();
        #[cfg(test)]
        record_parameter_accessor_consumption(
            "numeric",
            "numeric_or_declared",
            key,
            value.is_some(),
            Some(fallback.to_bits()),
            _transform,
        );
        value.unwrap_or(fallback)
    }

    #[track_caller]
    pub fn required_numeric(&self, key: &str) -> f64 {
        let value = self.source_numeric.get(key).copied();
        #[cfg(test)]
        record_parameter_accessor_consumption(
            "numeric",
            "required_numeric",
            key,
            value.is_some(),
            None,
            "required_identity_f64",
        );
        value.unwrap_or_else(|| panic!("required matched-baseline numeric input is missing: {key}"))
    }

    #[inline]
    pub fn string_value(&self, key: &str) -> Option<&str> {
        let value = self.source_strings.get(key).map(String::as_str);
        #[cfg(test)]
        record_parameter_accessor_consumption(
            "string",
            "string_value",
            key,
            value.is_some(),
            None,
            "optional_identity_utf8",
        );
        value
    }

    #[inline]
    pub fn drug_introduction_day(&self, drug_name: &str) -> Option<usize> {
        let value = self.source_drug_introduction_days.get(drug_name).copied();
        #[cfg(test)]
        record_parameter_accessor_consumption(
            "drug_introduction_day",
            "drug_introduction_day",
            drug_name,
            value.is_some(),
            None,
            "optional_day_index_usize",
        );
        value
    }

    #[track_caller]
    pub fn required_drug_introduction_day(&self, drug_name: &str) -> usize {
        let value = self.source_drug_introduction_days.get(drug_name).copied();
        #[cfg(test)]
        record_parameter_accessor_consumption(
            "drug_introduction_day",
            "required_drug_introduction_day",
            drug_name,
            value.is_some(),
            None,
            "required_day_index_usize",
        );
        value.unwrap_or_else(|| {
            panic!("required matched-baseline drug introduction day is missing: {drug_name}")
        })
    }

    pub fn drug_availability(
        &self,
        drug_name: &str,
        region: &str,
        region_living: Option<&str>,
    ) -> f64 {
        let effective_region = if region == "home" {
            region_living.unwrap_or("north_america")
        } else {
            region
        };
        self.numeric_or_declared(
            &format!("{}_drug_{}_availability", effective_region, drug_name),
            1.0,
            "fallback_one_region_drug_availability",
        )
    }

    #[cfg(test)]
    pub(crate) fn numeric_source_keys(&self) -> BTreeSet<String> {
        self.source_numeric.keys().cloned().collect()
    }

    #[cfg(test)]
    pub(crate) fn string_source_keys(&self) -> BTreeSet<String> {
        self.source_strings.keys().cloned().collect()
    }

    #[cfg(test)]
    pub(crate) fn drug_introduction_source_keys(&self) -> BTreeSet<String> {
        self.source_drug_introduction_days.keys().cloned().collect()
    }

    #[cfg(test)]
    pub(crate) fn constructor_consumed_numeric_source_keys(&self) -> &BTreeSet<String> {
        &self.constructor_consumed_numeric_source_keys
    }

    pub fn matched_baseline_identity_sha256(&self) -> [u8; 32] {
        self.matched_baseline_identity_sha256
    }

    pub fn matched_baseline_identity_sha256_hex(&self) -> String {
        hex_sha256(&self.matched_baseline_identity_sha256)
    }

    /// Unique key/default/resolution records observed across every typed-store
    /// `get_or_default` read during construction.
    pub fn get_or_default_consumption_record_count(&self) -> usize {
        self.get_or_default_consumption_record_count
    }

    pub fn get_or_default_consumption_key_count(&self) -> usize {
        self.get_or_default_consumption_key_count
    }

    pub fn get_or_default_source_count(&self) -> usize {
        self.get_or_default_source_count
    }

    /// Official-v1-bound identity of key, declared default, and actual
    /// source-versus-fallback resolution for every `get_or_default` read.
    pub fn get_or_default_consumption_sha256(&self) -> [u8; 32] {
        self.get_or_default_consumption_sha256
    }

    pub fn get_or_default_consumption_sha256_hex(&self) -> String {
        hex_sha256(&self.get_or_default_consumption_sha256)
    }

    /// Number of source-absent `get_or_default` derivations used while the
    /// typed parameter store was constructed.
    pub fn get_or_default_fallback_count(&self) -> usize {
        self.get_or_default_fallback_count
    }

    /// Official-v1-bound identity of the construction-time fallback grid.
    pub fn get_or_default_fallback_sha256(&self) -> [u8; 32] {
        self.get_or_default_fallback_sha256
    }

    pub fn get_or_default_fallback_sha256_hex(&self) -> String {
        hex_sha256(&self.get_or_default_fallback_sha256)
    }

    /// Direct required, optional, derived and pattern-selected constructor
    /// reads that do not use `get_or_default`.
    pub fn direct_parameter_consumption_count(&self) -> usize {
        self.direct_parameter_consumption_count
    }

    pub fn direct_parameter_consumption_sha256(&self) -> [u8; 32] {
        self.direct_parameter_consumption_sha256
    }

    pub fn direct_parameter_consumption_sha256_hex(&self) -> String {
        hex_sha256(&self.direct_parameter_consumption_sha256)
    }

    /// True only when the supplied source values are byte-identical to the
    /// official-v1 defaults whose consumption digests are pinned above.
    pub fn official_v1_default_consumption_contract_bound(&self) -> bool {
        self.official_v1_default_consumption_contract_bound
    }

    /// Canonical cross-engine bytes whose SHA-256 is the matched-input identity.
    ///
    /// This is an explicit comparison artifact, not a runtime serialization or
    /// checkpoint format. Ordinary model execution does not allocate it.
    pub fn matched_baseline_canonical_bytes(&self) -> Vec<u8> {
        let mut output = Vec::new();
        Self::visit_identity_sources(
            &self.source_numeric,
            &self.source_strings,
            &self.source_drug_introduction_days,
            |chunk| output.extend_from_slice(chunk),
        );
        output
    }

    pub fn matched_baseline_input_descriptors(&self) -> Vec<MatchedBaselineInputDescriptor> {
        let mut descriptors = self
            .source_numeric
            .keys()
            .map(|name| MatchedBaselineInputDescriptor {
                name: name.clone(),
                destination: MatchedBaselineInputDestination::NumericParameter,
                domain: if name == RUN_PATHWAY_RATCHET_ENABLED_KEY {
                    MatchedBaselineInputDomain::BooleanF64
                } else if matches!(
                    name.as_str(),
                    RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY
                        | RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY
                        | RUN_PATHWAY_HGT_MULTIPLIER_KEY
                        | RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY
                ) {
                    MatchedBaselineInputDomain::NonNegativeFiniteF64
                } else {
                    MatchedBaselineInputDomain::FiniteF64
                },
            })
            .chain(
                self.source_strings
                    .keys()
                    .map(|name| MatchedBaselineInputDescriptor {
                        name: name.clone(),
                        destination: MatchedBaselineInputDestination::StringParameter,
                        domain: MatchedBaselineInputDomain::NonEmptyUtf8,
                    }),
            )
            .chain(self.source_drug_introduction_days.keys().map(|name| {
                MatchedBaselineInputDescriptor {
                    name: name.clone(),
                    destination: MatchedBaselineInputDestination::DrugIntroductionDay,
                    domain: MatchedBaselineInputDomain::U32DayIndex,
                }
            }))
            .collect::<Vec<_>>();
        descriptors.sort_unstable_by(|left, right| {
            (left.destination, left.name.as_str()).cmp(&(right.destination, right.name.as_str()))
        });
        descriptors
    }

    pub fn age_dependent_bacteria_sepsis_risk_log_odds(
        &self,
        bacteria_name: &str,
        age_days: u32,
    ) -> f64 {
        let canonical = canonicalize_bacteria_slug(bacteria_name);
        let age_category = if age_days <= 28 {
            "neonatal"
        } else if age_days <= 365 * 18 {
            "pediatric"
        } else if age_days <= 365 * 65 {
            "young_adult"
        } else {
            "elderly"
        };
        let base = self.required_numeric("sepsis_age_log_odds_baseline");
        let age_delta = self.required_numeric(&format!("sepsis_age_log_odds_{age_category}"));
        let bacteria_age_delta = self.numeric_or_declared(
            &format!("{}_{}_sepsis_log_odds", canonical.as_ref(), age_category),
            0.0,
            "fallback_zero_bacteria_age_sepsis_delta",
        );
        base + age_delta + bacteria_age_delta
    }
}

#[cfg(test)]
pub(crate) use matched_baseline_input_tests::reference_inputs_for_test;

#[cfg(test)]
mod matched_baseline_input_tests {
    use super::*;

    // Use only names from the validated schema. Every value, including each
    // introduction day, comes from the fixed reference. Check row anchors
    // and the original digest so an omitted or reordered value fails closed.
    fn reference_table<T: std::str::FromStr>(
        names: impl Iterator<Item = String>,
        rows: &mut impl Iterator<Item = &'static str>,
    ) -> Vec<(String, T)> {
        let mut names = names.collect::<BTreeSet<_>>().into_iter().peekable();
        let mut entries = Vec::new();
        while let Some(first) = names.peek() {
            let mut row = rows
                .next()
                .expect("missing reference row")
                .split_whitespace();
            assert_eq!(row.next(), Some(first.as_str()));
            for value in row {
                let key = names.next().expect("extra reference value");
                let value = value
                    .parse()
                    .unwrap_or_else(|_| panic!("invalid value for {key}"));
                entries.push((key, value));
            }
        }
        entries
    }

    pub(crate) fn reference_inputs_for_test() -> &'static ParameterStore {
        static REFERENCE: std::sync::LazyLock<ParameterStore> = std::sync::LazyLock::new(|| {
            let mut rows = include_str!("../tests/fixtures/eq01-inputs.txt")
                .lines()
                .filter(|line| !line.starts_with('#'));
            const EXTRA: [&str; 31] = [
                "antibiotic_initiation_multiplier_nonsevere_community",
                "drug_selection_multiplier_parenteral_nonsevere_community",
                "drug_selection_multiplier_local_uti_severe_community",
                "drug_selection_multiplier_local_uti_severe_inpatient",
                "recovered_ast_stop_probability",
                "external_ds_tb_days",
                "external_ds_tb_rate_africa",
                "external_ds_tb_rate_asia",
                "external_ds_tb_rate_europe",
                "external_ds_tb_rate_north_america",
                "external_ds_tb_rate_oceania",
                "external_ds_tb_rate_south_america",
                "external_h_pylori_days",
                "external_h_pylori_rate_africa",
                "external_h_pylori_rate_asia",
                "external_h_pylori_rate_europe",
                "external_h_pylori_rate_north_america",
                "external_h_pylori_rate_oceania",
                "external_h_pylori_rate_south_america",
                "external_rr_tb_injectable_days",
                "external_rr_tb_rate_africa",
                "external_rr_tb_rate_asia",
                "external_rr_tb_rate_europe",
                "external_rr_tb_rate_north_america",
                "external_rr_tb_rate_oceania",
                "external_rr_tb_rate_south_america",
                "external_treatment_enabled",
                "serious_illness_baseline_admission_probability",
                "serious_illness_infection_admission_probability",
                "serious_illness_duration_days",
                "serious_illness_excess_death_probability_per_day",
            ];
            let mut numeric = reference_table(
                PARAMETERS
                    .keys()
                    .filter(|key| !EXTRA.contains(&key.as_str()))
                    .cloned(),
                &mut rows,
            );
            // Neutral multipliers and disabled late review preserve historical inputs.
            let extra_value = |name: &str| {
                if name.ends_with("_nonsevere_community")
                    || name.starts_with("drug_selection_multiplier_local_uti_")
                {
                    1.0
                } else {
                    0.0
                }
            };
            numeric.extend(EXTRA.map(|name| (name.to_owned(), extra_value(name))));
            let store = build(
                numeric,
                reference_table(STRING_PARAMETERS.keys().cloned(), &mut rows),
                reference_table(
                    DRUG_INTRODUCTION_DATES.keys().map(|key| (*key).to_owned()),
                    &mut rows,
                ),
            )
            .expect("the EQ-01 reference inputs must validate");
            assert_eq!(rows.next(), None);
            let mut original = store.source_numeric.clone();
            for name in EXTRA {
                assert_eq!(original.remove(name), Some(extra_value(name)));
            }
            assert_eq!(
                ParameterStore::identity_for_sources(
                    &original,
                    &store.source_strings,
                    &store.source_drug_introduction_days
                ),
                ORIGINAL_EQ01_SHA256,
            );
            assert_eq!(
                store.matched_baseline_identity_sha256(),
                V1_REFERENCE_INPUT_SHA256
            );
            store
        });
        &REFERENCE
    }

    impl ParameterStore {
        // Keep all three source tables from the same fixture for differential tests.
        pub(crate) fn with_numeric_overrides_for_test(&self, pairs: &[(&str, f64)]) -> Self {
            let mut numeric = self.source_numeric.clone();
            for &(key, value) in pairs {
                *numeric
                    .get_mut(key)
                    .unwrap_or_else(|| panic!("missing parameter {key}")) = value;
            }
            Self::try_from_matched_baseline_entries(
                numeric,
                self.source_strings.clone(),
                self.source_drug_introduction_days.clone(),
            )
            .unwrap_or_else(|error| panic!("invalid matched-baseline parameter source: {error}"))
        }
    }

    fn canonical_numeric() -> Vec<(String, f64)> {
        PARAMETERS
            .iter()
            .map(|(name, value)| (name.clone(), *value))
            .collect()
    }

    fn canonical_strings() -> Vec<(String, String)> {
        STRING_PARAMETERS
            .iter()
            .map(|(name, value)| (name.clone(), value.clone()))
            .collect()
    }

    fn canonical_introductions() -> Vec<(String, usize)> {
        DRUG_INTRODUCTION_DATES
            .iter()
            .map(|(name, day)| ((*name).to_string(), *day))
            .collect()
    }

    fn build(
        numeric: Vec<(String, f64)>,
        strings: Vec<(String, String)>,
        introductions: Vec<(String, usize)>,
    ) -> Result<ParameterStore, MatchedBaselineInputError> {
        ParameterStore::try_from_matched_baseline_entries(numeric, strings, introductions)
    }

    #[test]
    fn reference_inputs_preserve_original_consumption_digests() {
        let reference = reference_inputs_for_test();
        assert!(reference.official_v1_default_consumption_contract_bound());
        assert_eq!(
            reference.get_or_default_consumption_sha256(),
            V1_GET_OR_DEFAULT_CONSUMPTION_TSV_SHA256
        );
        assert_eq!(
            reference.get_or_default_fallback_sha256(),
            V1_GET_OR_DEFAULT_FALLBACK_TSV_SHA256
        );
        assert_eq!(
            reference.direct_parameter_consumption_sha256(),
            V1_DIRECT_PARAMETER_CONSUMPTION_TSV_SHA256
        );
    }

    #[test]
    fn matched_baseline_artifact_is_complete_typed_and_order_independent() {
        let canonical = build(
            canonical_numeric(),
            canonical_strings(),
            canonical_introductions(),
        )
        .expect("canonical matched-baseline inputs must validate");

        let mut numeric = canonical_numeric();
        let mut strings = canonical_strings();
        let mut introductions = canonical_introductions();
        numeric.reverse();
        strings.reverse();
        introductions.reverse();
        let reversed = build(numeric, strings, introductions)
            .expect("entry order must not affect matched-baseline validation");

        assert_eq!(
            canonical.matched_baseline_identity_sha256(),
            reversed.matched_baseline_identity_sha256()
        );
        let canonical_bytes = canonical.matched_baseline_canonical_bytes();
        let canonical_bytes_sha256: [u8; 32] = Sha256::digest(&canonical_bytes).into();
        assert!(canonical_bytes.starts_with(b"amr-matched-baseline-inputs-v1\0"));
        assert_eq!(
            canonical_bytes_sha256,
            canonical.matched_baseline_identity_sha256()
        );
        assert_eq!(canonical_bytes, reversed.matched_baseline_canonical_bytes());
        assert_eq!(canonical.matched_baseline_identity_sha256_hex().len(), 64);
        assert_eq!(
            canonical.get_or_default_consumption_record_count(),
            V1_GET_OR_DEFAULT_CONSUMPTION_RECORD_COUNT
        );
        assert_eq!(
            canonical.get_or_default_consumption_key_count(),
            V1_GET_OR_DEFAULT_CONSUMPTION_KEY_COUNT
        );
        assert_eq!(
            canonical.get_or_default_source_count(),
            V1_GET_OR_DEFAULT_SOURCE_COUNT
        );
        assert_eq!(
            canonical.get_or_default_consumption_sha256(),
            reversed.get_or_default_consumption_sha256()
        );
        assert_eq!(canonical.get_or_default_consumption_sha256_hex().len(), 64);
        assert_eq!(
            canonical.get_or_default_fallback_count(),
            V1_GET_OR_DEFAULT_FALLBACK_COUNT
        );
        assert_eq!(
            canonical.get_or_default_fallback_sha256(),
            reversed.get_or_default_fallback_sha256()
        );
        assert_eq!(canonical.get_or_default_fallback_sha256_hex().len(), 64);
        assert_eq!(
            canonical.direct_parameter_consumption_count(),
            V1_DIRECT_PARAMETER_CONSUMPTION_COUNT
        );
        assert_eq!(
            canonical.direct_parameter_consumption_sha256(),
            reversed.direct_parameter_consumption_sha256()
        );
        assert_eq!(
            canonical.direct_parameter_consumption_sha256_hex().len(),
            64
        );
        assert_eq!(
            canonical_bytes_sha256,
            matched_baseline_inputs().matched_baseline_identity_sha256()
        );
        for store in [&canonical, &reversed] {
            assert_eq!(
                store.official_v1_default_consumption_contract_bound(),
                canonical_bytes_sha256 == V1_REFERENCE_INPUT_SHA256
            );
        }
        assert_eq!(DRUG_INTRODUCTION_DATES.len(), DRUG_SHORT_NAMES.len());
        assert_eq!(
            canonical.matched_baseline_input_descriptors().len(),
            PARAMETERS.len() + STRING_PARAMETERS.len() + DRUG_INTRODUCTION_DATES.len()
        );
        assert!(canonical
            .matched_baseline_input_descriptors()
            .windows(2)
            .all(|pair| (pair[0].destination, pair[0].name.as_str())
                < (pair[1].destination, pair[1].name.as_str())));

        let mut changed_strings = canonical_strings();
        changed_strings[0].1.push_str("_identity_probe");
        let changed_string = build(
            canonical_numeric(),
            changed_strings,
            canonical_introductions(),
        )
        .expect("a nonempty string override must validate");
        assert_ne!(
            canonical.matched_baseline_identity_sha256(),
            changed_string.matched_baseline_identity_sha256()
        );
        assert!(!changed_string.official_v1_default_consumption_contract_bound());

        let mut changed_introductions = canonical_introductions();
        changed_introductions[0].1 ^= 1;
        let changed_introduction = build(
            canonical_numeric(),
            canonical_strings(),
            changed_introductions,
        )
        .expect("an in-range introduction-day override must validate");
        assert_ne!(
            canonical.matched_baseline_identity_sha256(),
            changed_introduction.matched_baseline_identity_sha256()
        );
        assert_eq!(
            changed_introduction.official_v1_default_consumption_contract_bound(),
            changed_introduction.matched_baseline_identity_sha256() == V1_REFERENCE_INPUT_SHA256
        );
    }

    #[test]
    fn get_or_default_consumption_contract_rejects_value_resolution_and_omission_drift() {
        let records = BTreeSet::from([
            GetOrDefaultConsumptionRecord {
                key: "alpha".to_string(),
                default_value_bits: 1.0_f64.to_bits(),
                resolution: GetOrDefaultResolution::Source,
            },
            GetOrDefaultConsumptionRecord {
                key: "beta".to_string(),
                default_value_bits: (-2.5_f64).to_bits(),
                resolution: GetOrDefaultResolution::Fallback,
            },
        ]);
        let expected_sha256 = get_or_default_consumption_tsv_sha256(&records);
        validate_get_or_default_consumption_capture_against(
            &GetOrDefaultConsumptionCapture {
                records: records.clone(),
                direct_records: BTreeSet::new(),
            },
            2,
            2,
            1,
            1,
            expected_sha256,
        )
        .expect("exact get_or_default consumption contract should validate");

        for mutated in [
            GetOrDefaultConsumptionRecord {
                key: "alpha".to_string(),
                default_value_bits: 1.5_f64.to_bits(),
                resolution: GetOrDefaultResolution::Source,
            },
            GetOrDefaultConsumptionRecord {
                key: "alpha".to_string(),
                default_value_bits: 1.0_f64.to_bits(),
                resolution: GetOrDefaultResolution::Fallback,
            },
        ] {
            let mut changed = records.clone();
            changed.retain(|record| record.key != "alpha");
            changed.insert(mutated);
            assert!(matches!(
                validate_get_or_default_consumption_capture_against(
                    &GetOrDefaultConsumptionCapture {
                        records: changed,
                        direct_records: BTreeSet::new(),
                    },
                    2,
                    2,
                    1,
                    1,
                    expected_sha256,
                ),
                Err(MatchedBaselineInputError::GetOrDefaultConsumptionContractMismatch { .. })
            ));
        }

        let mut omitted = records;
        omitted.retain(|record| record.key != "beta");
        assert!(matches!(
            validate_get_or_default_consumption_capture_against(
                &GetOrDefaultConsumptionCapture {
                    records: omitted,
                    direct_records: BTreeSet::new(),
                },
                2,
                2,
                1,
                1,
                expected_sha256,
            ),
            Err(MatchedBaselineInputError::GetOrDefaultConsumptionContractMismatch { .. })
        ));
    }

    #[test]
    fn direct_parameter_consumption_contract_rejects_source_and_transform_drift() {
        let records = BTreeSet::from([DirectParameterConsumptionRecord {
            kind: "derived",
            key: "alpha".to_string(),
            source_value_bits: Some(1.0_f64.to_bits()),
            fallback_value_bits: Some(2.0_f64.to_bits()),
            transform: "fallback_then_clamp",
        }]);
        let expected_sha256 = direct_parameter_consumption_tsv_sha256(&records);
        validate_direct_parameter_consumption_against(&records, 1, expected_sha256)
            .expect("exact direct-consumption contract should validate");

        for mutated in [
            DirectParameterConsumptionRecord {
                source_value_bits: Some(1.5_f64.to_bits()),
                ..records.iter().next().expect("fixture record").clone()
            },
            DirectParameterConsumptionRecord {
                transform: "different_transform",
                ..records.iter().next().expect("fixture record").clone()
            },
        ] {
            assert!(matches!(
                validate_direct_parameter_consumption_against(
                    &BTreeSet::from([mutated]),
                    1,
                    expected_sha256,
                ),
                Err(MatchedBaselineInputError::DirectParameterConsumptionContractMismatch { .. })
            ));
        }
    }

    #[test]
    fn editing_a_required_input_preserves_its_lookup_and_changes_its_identity() {
        let key = "background_mortality_baseline_log_odds";
        let original = parameter_store();
        let mut edited = PARAMETERS.clone();
        let value = original.required_numeric(key) - 0.01;
        edited.insert(key.to_owned(), value);
        let store = ParameterStore::from_parameter_map(&edited);

        assert_eq!(store.required_numeric(key), value);
        assert!(!store.official_v1_default_consumption_contract_bound());
        assert_ne!(
            store.matched_baseline_identity_sha256(),
            original.matched_baseline_identity_sha256()
        );
        assert_ne!(
            store.direct_parameter_consumption_sha256(),
            original.direct_parameter_consumption_sha256()
        );
    }

    #[test]
    fn matched_baseline_rejects_duplicate_unknown_and_missing_names() {
        let mut duplicate = canonical_numeric();
        duplicate.push(duplicate[0].clone());
        assert!(matches!(
            build(duplicate, canonical_strings(), canonical_introductions()),
            Err(MatchedBaselineInputError::Duplicate {
                destination: MatchedBaselineInputDestination::NumericParameter,
                ..
            })
        ));

        let mut unknown = canonical_numeric();
        unknown.push(("not_a_current_v1_parameter".to_string(), 1.0));
        assert!(matches!(
            build(unknown, canonical_strings(), canonical_introductions()),
            Err(MatchedBaselineInputError::Unknown {
                destination: MatchedBaselineInputDestination::NumericParameter,
                ..
            })
        ));

        let mut missing = canonical_numeric();
        missing.retain(|(name, _)| name != RUN_PATHWAY_HGT_MULTIPLIER_KEY);
        assert!(matches!(
            build(missing, canonical_strings(), canonical_introductions()),
            Err(MatchedBaselineInputError::Missing {
                destination: MatchedBaselineInputDestination::NumericParameter,
                name,
            }) if name == RUN_PATHWAY_HGT_MULTIPLIER_KEY
        ));

        let mut duplicate_string = canonical_strings();
        duplicate_string.push(duplicate_string[0].clone());
        assert!(matches!(
            build(
                canonical_numeric(),
                duplicate_string,
                canonical_introductions()
            ),
            Err(MatchedBaselineInputError::Duplicate {
                destination: MatchedBaselineInputDestination::StringParameter,
                ..
            })
        ));

        let mut unknown_introduction = canonical_introductions();
        unknown_introduction.push(("not_a_current_v1_drug".to_string(), 0));
        assert!(matches!(
            build(
                canonical_numeric(),
                canonical_strings(),
                unknown_introduction
            ),
            Err(MatchedBaselineInputError::Unknown {
                destination: MatchedBaselineInputDestination::DrugIntroductionDay,
                ..
            })
        ));

        let mut missing_introduction = canonical_introductions();
        let missing_name = missing_introduction[0].0.clone();
        missing_introduction.retain(|(name, _)| name != &missing_name);
        assert!(matches!(
            build(
                canonical_numeric(),
                canonical_strings(),
                missing_introduction
            ),
            Err(MatchedBaselineInputError::Missing {
                destination: MatchedBaselineInputDestination::DrugIntroductionDay,
                name,
            }) if name == missing_name
        ));
    }

    #[test]
    fn matched_baseline_fails_closed_on_pre_p2_reservoir_key_names() {
        // EQ-01 P2 adopts the original team's rename of
        // `{bacteria}_community_resistance_dilution_factor` (and its global
        // default) to `{bacteria}_community_human_reservoir_profile_probability`.
        // An input artifact still carrying an old name must be rejected, never
        // silently ignored while the reader falls back to a default.
        let adopted_name = "acinetobacter_baumannii_community_human_reservoir_profile_probability";
        let pre_p2_name = "acinetobacter_baumannii_community_resistance_dilution_factor";
        let mut renamed_back = canonical_numeric();
        renamed_back
            .iter_mut()
            .find(|(name, _)| name == adopted_name)
            .expect("the adopted map carries the renamed reservoir key")
            .0 = pre_p2_name.to_string();
        assert!(matches!(
            build(renamed_back, canonical_strings(), canonical_introductions()),
            Err(MatchedBaselineInputError::Unknown {
                destination: MatchedBaselineInputDestination::NumericParameter,
                name,
            }) if name == pre_p2_name
        ));

        let mut old_global_added = canonical_numeric();
        old_global_added.push(("community_resistance_dilution_factor".to_string(), 0.30));
        assert!(matches!(
            build(old_global_added, canonical_strings(), canonical_introductions()),
            Err(MatchedBaselineInputError::Unknown {
                destination: MatchedBaselineInputDestination::NumericParameter,
                name,
            }) if name == "community_resistance_dilution_factor"
        ));
    }

    #[test]
    fn matched_baseline_rejects_invalid_value_domains() {
        let mut non_finite = canonical_numeric();
        non_finite[0].1 = f64::NAN;
        assert!(matches!(
            build(non_finite, canonical_strings(), canonical_introductions()),
            Err(MatchedBaselineInputError::NonFiniteNumeric { .. })
        ));

        let mut negative_axis = canonical_numeric();
        negative_axis
            .iter_mut()
            .find(|(name, _)| name == RUN_PATHWAY_HGT_MULTIPLIER_KEY)
            .expect("HGT multiplier is mandatory")
            .1 = -0.1;
        assert!(matches!(
            build(
                negative_axis,
                canonical_strings(),
                canonical_introductions()
            ),
            Err(MatchedBaselineInputError::NumericDomainViolation {
                domain: MatchedBaselineInputDomain::NonNegativeFiniteF64,
                ..
            })
        ));

        let mut non_boolean_ratchet = canonical_numeric();
        non_boolean_ratchet
            .iter_mut()
            .find(|(name, _)| name == RUN_PATHWAY_RATCHET_ENABLED_KEY)
            .expect("ratchet switch is mandatory")
            .1 = 0.5;
        assert!(matches!(
            build(
                non_boolean_ratchet,
                canonical_strings(),
                canonical_introductions()
            ),
            Err(MatchedBaselineInputError::NumericDomainViolation {
                domain: MatchedBaselineInputDomain::BooleanF64,
                ..
            })
        ));

        let mut empty_string = canonical_strings();
        empty_string[0].1.clear();
        assert!(matches!(
            build(canonical_numeric(), empty_string, canonical_introductions()),
            Err(MatchedBaselineInputError::EmptyString { .. })
        ));

        let mut late_introduction = canonical_introductions();
        late_introduction[0].1 = u32::MAX as usize + 1;
        assert!(matches!(
            build(canonical_numeric(), canonical_strings(), late_introduction),
            Err(MatchedBaselineInputError::DrugIntroductionDayOutOfRange { .. })
        ));
    }

    #[test]
    fn reference_pathway_sensitivity_controls_are_neutral() {
        let reference = reference_inputs_for_test();
        for key in [
            RUN_PATHWAY_INFECTION_DE_NOVO_MULTIPLIER_KEY,
            RUN_PATHWAY_REVERSION_RATE_MULTIPLIER_KEY,
            RUN_PATHWAY_HGT_MULTIPLIER_KEY,
            RUN_PATHWAY_MICROBIOME_ACQUISITION_MULTIPLIER_KEY,
            RUN_PATHWAY_RATCHET_ENABLED_KEY,
        ] {
            assert_eq!(
                reference.required_numeric(key).to_bits(),
                1.0_f64.to_bits(),
                "{key}"
            );
        }
    }

    #[test]
    fn required_pathway_override_changes_only_the_supplied_artifact_identity() {
        let canonical = parameter_store();
        let canonical_identity = canonical.matched_baseline_identity_sha256();
        let original = canonical.required_numeric(RUN_PATHWAY_HGT_MULTIPLIER_KEY);
        let replacement = if original == 2.0 { 1.0 } else { 2.0 };
        let overridden = canonical
            .with_numeric_overrides_for_test(&[(RUN_PATHWAY_HGT_MULTIPLIER_KEY, replacement)]);
        assert_eq!(
            overridden.required_numeric(RUN_PATHWAY_HGT_MULTIPLIER_KEY),
            replacement
        );
        assert_ne!(
            overridden.matched_baseline_identity_sha256(),
            canonical_identity
        );
        assert_eq!(
            parameter_store()
                .required_numeric(RUN_PATHWAY_HGT_MULTIPLIER_KEY)
                .to_bits(),
            original.to_bits(),
            "building an override must not mutate the ambient canonical artifact"
        );
    }
}

// ---------------- 3) Global scalar defaults & helpers ----------------
#[derive(Debug)]
pub struct GlobalScalars {
    // Logistic model for antibiotic initiation probability
    // P(initiation) = 1 / (1 + exp(-log_odds)) where log_odds = base + sum of applicable effects
    pub antibiotic_initiation_base_log_odds: f64,
    pub antibiotic_initiation_log_odds_symptomatic_infection: f64,
    pub antibiotic_initiation_log_odds_test_identified: f64,
    pub antibiotic_initiation_log_odds_already_on_drug: f64,
    pub antibiotic_initiation_log_odds_immunodeficiency: f64,
    pub antibiotic_initiation_log_odds_sepsis: f64, // New parameter for sepsis cases
    pub antibiotic_initiation_log_odds_hospitalized: f64,
    pub antibiotic_initiation_log_odds_no_indication: f64, // negative effect when prescribing without infection/immunodeficiency
    // Drug activity parameters (still used for bacteria level effects)
    pub drug_activity_to_bacteria_level_multiplier: f64,
    pub drug_activity_slow_clearance_probability: f64,
    pub drug_activity_slow_clearance_multiplier: f64,
    pub double_dose_probability_if_identified_infection: f64,
    pub random_drug_cessation_probability: f64,
    pub random_drug_cessation_probability_if_no_active_infection: f64,
    pub microbiome_resistance_transfer_probability_per_day: f64,
    // Logistic model for hospitalization probability
    // P(hospitalization) = 1 / (1 + exp(-log_odds)) where log_odds = base + age_effect + sepsis_effect + symptomatic_infection_effect
    pub hospitalization_base_log_odds: f64,
    pub hospitalization_log_odds_per_age_year: f64,
    pub hospitalization_log_odds_sepsis: f64,
    pub hospitalization_log_odds_symptomatic_infection: f64,
    pub hospitalization_log_odds_serious_resistance_test_positive: f64,
    pub hospitalization_symptomatic_infection_level_threshold: f64,
    pub hospital_recovery_rate_per_day: f64,
    pub hospital_max_days: f64,
    pub hospital_prevent_discharge_with_sepsis: f64,
    pub travel_probability_per_day: f64,
    pub antibiotic_infection_prevention_efficacy: f64,
    pub max_resistance_level: f64,
    pub resistance_emergence_bacteria_level_multiplier: f64,
    pub resistance_emergence_low_exposure_half_saturation: f64,
    pub resistance_combination_minimum_site_effective_activity: f64,
    pub resistance_local_selection_minimum_site_activity: f64,
    pub multi_drug_penalty_threshold_num_drugs: f64,
    pub resistance_development_inhibition_single_drug: f64,
    pub resistance_development_inhibition_partial_cross: f64,
    pub mechanism_assignment_probability_on_any_r_gain: f64,
    pub treatment_failure_enabled: bool,
    pub treatment_failure_assessment_day: i32,
    pub treatment_failure_threshold: f64,
    pub drug_failure_memory_days: i32,
    pub minimal_potency_threshold_for_drug_selection: f64,
    pub drug_selection_temperature: f64,
    pub reserve_drug_score_penalty: f64,
    pub restart_window_enabled: bool,
    pub restart_window_days: i32,
    pub restart_bacteria_level_threshold: f64,
    pub restart_window_probability: f64,
    pub drug_evaluation_days_post_infection: i32,
    // Per-region sepsis onset log-odds for fine-grained regional differentiation
    pub log_odds_sepsis_onset_region_north_america: f64,
    pub log_odds_sepsis_onset_region_europe: f64,
    pub log_odds_sepsis_onset_region_oceania: f64,
    pub log_odds_sepsis_onset_region_asia: f64,
    pub log_odds_sepsis_onset_region_south_america: f64,
    pub log_odds_sepsis_onset_region_africa: f64,
    // Early/legacy pathogen-specific calibration toggles and cache controls
    pub community_profile_cache_retention: f64,
    pub local_mechanism_persistence_enabled: bool,
    pub local_mechanism_persistence_virtual_profile_mass: f64,
    pub local_mechanism_persistence_max_sampling_probability: f64,
    pub debug_seed_hospital_cache_resistant_profiles: bool,
    pub mdr_tb_pre_antibiotic_era_multiplier: f64,
    pub mdr_tb_early_antibiotic_era_multiplier: f64,
    pub mdr_tb_modern_era_multiplier: f64,
    pub neisseria_gonorrhoeae_pre_1980_acquisition_multiplier: f64,
    pub neisseria_gonorrhoeae_pre_2000_acquisition_multiplier: f64,
    pub neisseria_gonorrhoeae_modern_acquisition_multiplier: f64,
    pub default_toxicity_reservoir_half_life_days: f64,
    // Drug toxicity death multiplicative model parameters
    pub toxicity_age_multiplier_infant: f64,
    pub toxicity_age_multiplier_child: f64,
    pub toxicity_age_multiplier_adult: f64,
    pub toxicity_age_multiplier_elderly: f64,
    pub toxicity_immunosuppressed_multiplier: f64,
    pub toxicity_hospital_multiplier: f64,
    pub toxicity_discontinuation_threshold: f64,
    pub toxicity_discontinuation_avoidance_days: i32,
    pub regional_resistance_threshold_very_high: f64,
    pub regional_resistance_threshold_high: f64,
    pub regional_resistance_threshold_moderate: f64,
    pub regional_resistance_penalty_very_high: f64,
    pub regional_resistance_penalty_high: f64,
    pub regional_resistance_penalty_moderate: f64,
    pub targeted_therapy_narrow_spectrum_bonus: f64,
    pub targeted_therapy_broad_spectrum_penalty: f64,
    pub targeted_therapy_ineffective_drug_penalty: f64,
    pub effective_potency_threshold_for_targeted_therapy: f64,
    pub empiric_therapy_broad_spectrum_bonus: f64,
    pub empiric_therapy_ineffective_penalty: f64,
    pub sepsis_minimum_duration_days: i32,
    pub sepsis_recovery_base_log_odds_per_day: f64,
    pub sepsis_recovery_log_odds_bacteria_level: f64,
    pub sepsis_recovery_log_odds_in_hospital: f64,
    pub sepsis_recovery_log_odds_age_infant: f64,
    pub sepsis_recovery_log_odds_age_child: f64,
    pub sepsis_recovery_log_odds_age_adult: f64,
    pub sepsis_recovery_log_odds_age_elderly: f64,
    pub sepsis_recovery_log_odds_immunosuppressed: f64,
    pub infection_non_sepsis_base_log_odds: f64,
    pub infection_non_sepsis_log_odds_per_level: f64,
    pub infection_non_sepsis_log_odds_age_infant: f64,
    pub infection_non_sepsis_log_odds_age_child: f64,
    pub infection_non_sepsis_log_odds_age_adult: f64,
    pub infection_non_sepsis_log_odds_age_elderly: f64,
    pub infection_non_sepsis_log_odds_immunosuppressed: f64,
    pub infection_non_sepsis_log_odds_in_hospital: f64,
    pub infection_non_sepsis_minimum_bacteria_level: f64,
    pub background_mortality_baseline_log_odds: f64,
    pub mortality_baseline_1930_multiplier: f64,
    pub mortality_baseline_2035_multiplier: f64,
    pub mortality_improvement_half_life_years: f64,
    pub log_odds_mortality_per_year_of_age: f64,
    pub log_odds_mortality_per_year_of_age_squared: f64,
    pub log_odds_mortality_immunosuppressed: f64,
    pub log_odds_mortality_hospitalized: f64,
    // Sepsis onset additional factors
    pub log_odds_sepsis_onset_immunosuppressed: f64,
    pub log_odds_sepsis_onset_hospitalized: f64,
    pub log_odds_sepsis_onset_not_under_care: f64,
    // Sepsis death logistic model parameters (log-odds scale)
    // ^^^^
    pub sepsis_death_base_log_odds: f64,
    pub sepsis_death_log_odds_age_infant: f64,
    pub sepsis_death_log_odds_age_child: f64,
    pub sepsis_death_log_odds_age_adult: f64,
    pub sepsis_death_log_odds_age_elderly: f64,
    pub sepsis_death_log_odds_immunosuppressed: f64,
    pub sepsis_death_log_odds_bacteria_level: f64,
    pub sepsis_death_log_odds_duration: f64,
    pub sepsis_death_log_odds_early_phase: f64,
    pub sepsis_death_early_phase_days: f64,
    pub sepsis_death_log_odds_not_under_care: f64,
    // Bacteria growth rate multipliers (affect base_bacteria_level_change)
    pub bacteria_growth_age_multiplier_infant: f64,
    pub bacteria_growth_age_multiplier_child: f64,
    pub bacteria_growth_age_multiplier_adult: f64,
    pub bacteria_growth_age_multiplier_elderly: f64,
    pub bacteria_growth_immunodeficiency_multiplier: f64,
    // Enhanced microbiome/carriage model parameters
    #[allow(dead_code)]
    pub antibiotic_disruption_decay_half_life_days: f64,
    pub cdiff_carrier_progression_log_odds_per_disruption: f64,
    pub cdiff_carrier_progression_max_log_odds: f64,
    pub infection_from_microbiome_dampening: f64,
    pub carriage_duration_log_odds_coefficient: f64,
    pub carriage_duration_max_log_odds_effect: f64,
    pub antibiotic_clearance_log_odds_per_unit_activity: f64,
    pub carrier_resistance_inheritance_probability: f64,
    pub community_resistance_dilution_factor: f64,
    pub hospital_profile_cache_retention: f64,
    pub hgt_hospital_multiplier: f64,
    pub hgt_antibiotic_pressure_multiplier: f64,
    pub hgt_coinfection_multiplier: f64,
    pub hgt_microbiome_only_penalty: f64,
    pub hgt_gut_compartment_multiplier: f64,
    pub hgt_minority_donor_multiplier: f64,
}

/// Parse test inputs through `GlobalScalars` to check the enable threshold
/// and clamp boundaries without mutating the process-global store.
#[cfg(test)]
pub(crate) fn global_scalars_from_map_for_test(map: &HashMap<String, f64>) -> GlobalScalars {
    let capture = GetOrDefaultConsumptionCaptureGuard::start()
        .expect("test-only GlobalScalars construction requires an isolated consumption capture");
    let globals = GlobalScalars::from_map(map);
    let _ = capture.finish();
    globals
}

/// Exercise the production parameter-store constructor with a test map.
#[cfg(test)]
pub(crate) fn parameter_store_from_map_for_test(map: &HashMap<String, f64>) -> ParameterStore {
    ParameterStore::from_parameter_map(map)
}

impl GlobalScalars {
    fn from_map(map: &HashMap<String, f64>) -> Self {
        // Reads configuration values already present in `map`; the fallback literal only applies when no entry exists.
        GlobalScalars {
            // Logistic antibiotic initiation parameters
            // Defaults calibrated to produce similar rates to old multiplicative model
            // Base: P=0.001 -> log(0.001/0.999) =  -6.9
            // With symptomatic infection: P=0.26 -> need +5.85 log-odds
            antibiotic_initiation_base_log_odds: get_or_default(
                map,
                "antibiotic_initiation_base_log_odds",
                -6.5,
            ),
            antibiotic_initiation_log_odds_symptomatic_infection: get_or_default(
                map,
                "antibiotic_initiation_log_odds_symptomatic_infection",
                6.5,
            ),
            antibiotic_initiation_log_odds_sepsis: get_or_default(
                map,
                "antibiotic_initiation_log_odds_sepsis",
                6.0,
            ),
            antibiotic_initiation_log_odds_hospitalized: get_or_default(
                map,
                "antibiotic_initiation_log_odds_hospitalized",
                0.7,
            ),
            antibiotic_initiation_log_odds_test_identified: get_or_default(
                map,
                "antibiotic_initiation_log_odds_test_identified",
                0.92, // log(2.5) =  0.92
            ),
            antibiotic_initiation_log_odds_already_on_drug: get_or_default(
                map,
                "antibiotic_initiation_log_odds_already_on_drug",
                0.18, // log(1.2) =  0.18
            ),
            antibiotic_initiation_log_odds_immunodeficiency: get_or_default(
                map,
                "antibiotic_initiation_log_odds_immunodeficiency",
                2.08, // log(8.0) =  2.08
            ),
            antibiotic_initiation_log_odds_no_indication: get_or_default(
                map,
                "antibiotic_initiation_log_odds_no_indication",
                -1.05, // log(0.35) =  -1.05, reduces odds when no clinical indication
            ),
            // Drug activity parameters (still used for bacteria level effects)
            drug_activity_to_bacteria_level_multiplier: get_or_default(
                map,
                "drug_activity_to_bacteria_level_multiplier",
                0.75,
            ),
            drug_activity_slow_clearance_probability: get_or_default(
                map,
                "drug_activity_slow_clearance_probability",
                0.1,
            ),
            drug_activity_slow_clearance_multiplier: get_or_default(
                map,
                "drug_activity_slow_clearance_multiplier",
                0.2,
            ),
            double_dose_probability_if_identified_infection: get_or_default(
                map,
                "double_dose_probability_if_identified_infection",
                0.25,
            ),
            random_drug_cessation_probability: get_or_default(
                map,
                "random_drug_cessation_probability",
                0.0045,
            ),
            random_drug_cessation_probability_if_no_active_infection: get_or_default(
                map,
                "random_drug_cessation_probability_if_no_active_infection",
                0.15,
            ),
            microbiome_resistance_transfer_probability_per_day: get_or_default(
                map,
                "microbiome_resistance_transfer_probability_per_day",
                0.0,
            ),
            // Logistic hospitalization parameters
            // Calibrated to produce ~3-4% baseline hospitalization rate
            // Base: -5.0 gives ~0.67% daily admission, maintaining steady-state ~3-4% hospitalized
            hospitalization_base_log_odds: get_or_default(
                map,
                "hospitalization_base_log_odds",
                -5.0,
            ),
            hospitalization_log_odds_per_age_year: get_or_default(
                map,
                "hospitalization_log_odds_per_age_year",
                0.02, // ~2% increase in log-odds per year of age
            ),
            hospitalization_log_odds_sepsis: get_or_default(
                map,
                "hospitalization_log_odds_sepsis",
                4.4, // log(80) =  4.4, equivalent to 80x multiplier
            ),
            hospitalization_log_odds_symptomatic_infection: get_or_default(
                map,
                "hospitalization_log_odds_symptomatic_infection",
                2.5, // ~12x multiplier: severe symptomatic infection drives hospitalization
            ),
            hospitalization_log_odds_serious_resistance_test_positive: get_or_default(
                map,
                "hospitalization_log_odds_serious_resistance_test_positive",
                2.0, // ~7x multiplier once a serious-resistance marker is confirmed
            ),
            hospitalization_symptomatic_infection_level_threshold: get_or_default(
                map,
                "hospitalization_symptomatic_infection_level_threshold",
                3.0, // Only infections above this level contribute to hospitalization
            ),
            hospital_recovery_rate_per_day: get_or_default(
                map,
                "hospitalization_recovery_rate_per_day",
                0.25,
            ),
            hospital_max_days: get_or_default(map, "hospitalization_max_days", 30.0),
            hospital_prevent_discharge_with_sepsis: get_or_default(
                map,
                "hospitalization_prevent_discharge_with_sepsis",
                0.0,
            ),
            travel_probability_per_day: get_or_default(map, "travel_probability_per_day", 0.0005),
            antibiotic_infection_prevention_efficacy: get_or_default(
                map,
                "antibiotic_infection_prevention_efficacy",
                0.7,
            ),
            max_resistance_level: get_or_default(map, "max_resistance_level", 1.0),
            resistance_emergence_bacteria_level_multiplier: get_or_default(
                map,
                "resistance_emergence_bacteria_level_multiplier",
                0.0,
            ),
            resistance_emergence_low_exposure_half_saturation: get_or_default(
                map,
                "resistance_emergence_low_exposure_half_saturation",
                0.05,
            )
            .max(f64::EPSILON),
            resistance_combination_minimum_site_effective_activity: get_or_default(
                map,
                "resistance_combination_minimum_site_effective_activity",
                0.15,
            )
            .max(0.0),
            resistance_local_selection_minimum_site_activity: get_or_default(
                map,
                "resistance_local_selection_minimum_site_activity",
                0.05,
            )
            .max(0.0),
            multi_drug_penalty_threshold_num_drugs: get_or_default(
                map,
                "multi_drug_penalty_threshold_num_drugs",
                2.0,
            ),
            resistance_development_inhibition_single_drug: get_or_default(
                map,
                "resistance_development_inhibition_single_drug",
                0.05,
            ),
            resistance_development_inhibition_partial_cross: get_or_default(
                map,
                "resistance_development_inhibition_partial_cross",
                0.3,
            ),
            mechanism_assignment_probability_on_any_r_gain: get_or_default(
                map,
                "mechanism_assignment_probability_on_any_r_gain",
                0.8,
            ),
            community_profile_cache_retention: get_or_default(
                map,
                "community_profile_cache_retention",
                0.9,
            ),
            // Input domain from `13e99a3` with enabled = value > 0.5,
            // virtual mass `.max(0.0)`; cap `.clamp(0.0, 1.0)`.
            local_mechanism_persistence_enabled: get_or_default(
                map,
                "local_mechanism_persistence_enabled",
                1.0,
            ) > 0.5,
            local_mechanism_persistence_virtual_profile_mass: get_or_default(
                map,
                "local_mechanism_persistence_virtual_profile_mass",
                10.0,
            )
            .max(0.0),
            local_mechanism_persistence_max_sampling_probability: get_or_default(
                map,
                "local_mechanism_persistence_max_sampling_probability",
                0.10,
            )
            .clamp(0.0, 1.0),
            debug_seed_hospital_cache_resistant_profiles: get_or_default(
                map,
                "debug_seed_hospital_cache_resistant_profiles",
                1.0,
            ) > 0.5,
            treatment_failure_enabled: get_or_default(
                map,
                "enable_treatment_failure_assessment",
                1.0,
            ) > 0.5,
            treatment_failure_assessment_day: get_or_default(
                map,
                "treatment_failure_assessment_day",
                4.0,
            ) as i32,
            treatment_failure_threshold: get_or_default(map, "treatment_failure_threshold", 0.5),
            drug_failure_memory_days: get_or_default(map, "drug_failure_memory_days", 14.0) as i32,
            minimal_potency_threshold_for_drug_selection: get_or_default(
                map,
                "minimal_potency_threshold_for_drug_selection",
                0.15,
            ),
            drug_selection_temperature: get_or_default(map, "drug_selection_temperature", 0.70),
            reserve_drug_score_penalty: get_or_default(map, "reserve_drug_score_penalty", 0.00005),
            restart_window_enabled: get_or_default(map, "enable_restart_window", 1.0) > 0.5,
            restart_window_days: get_or_default(map, "restart_window_days", 5.0) as i32,
            restart_bacteria_level_threshold: get_or_default(
                map,
                "restart_bacteria_level_threshold",
                1.5,
            ),
            restart_window_probability: get_or_default(map, "restart_window_probability", 0.3),
            drug_evaluation_days_post_infection: get_or_default(
                map,
                "drug_evaluation_days_post_infection",
                7.0,
            ) as i32,
            // Per-region sepsis onset log-odds
            log_odds_sepsis_onset_region_north_america: get_or_default(
                map,
                "log_odds_sepsis_onset_region_north_america",
                -0.5,
            ),
            log_odds_sepsis_onset_region_europe: get_or_default(
                map,
                "log_odds_sepsis_onset_region_europe",
                -0.6,
            ),
            log_odds_sepsis_onset_region_oceania: get_or_default(
                map,
                "log_odds_sepsis_onset_region_oceania",
                -0.5,
            ),
            log_odds_sepsis_onset_region_asia: get_or_default(
                map,
                "log_odds_sepsis_onset_region_asia",
                -0.1,
            ),
            log_odds_sepsis_onset_region_south_america: get_or_default(
                map,
                "log_odds_sepsis_onset_region_south_america",
                0.0,
            ),
            log_odds_sepsis_onset_region_africa: get_or_default(
                map,
                "log_odds_sepsis_onset_region_africa",
                0.1,
            ),
            neisseria_gonorrhoeae_pre_1980_acquisition_multiplier: get_or_default(
                map,
                "neisseria_gonorrhoeae_pre_1980_acquisition_multiplier",
                1.2,
            ),
            neisseria_gonorrhoeae_pre_2000_acquisition_multiplier: get_or_default(
                map,
                "neisseria_gonorrhoeae_pre_2000_acquisition_multiplier",
                1.1,
            ),
            neisseria_gonorrhoeae_modern_acquisition_multiplier: get_or_default(
                map,
                "neisseria_gonorrhoeae_modern_acquisition_multiplier",
                1.0,
            ),
            mdr_tb_pre_antibiotic_era_multiplier: get_or_default(
                map,
                "mdr_tb_pre_antibiotic_era_multiplier",
                0.0001,
            ),
            mdr_tb_early_antibiotic_era_multiplier: get_or_default(
                map,
                "mdr_tb_early_antibiotic_era_multiplier",
                0.01,
            ),
            mdr_tb_modern_era_multiplier: get_or_default(map, "mdr_tb_modern_era_multiplier", 1.0),
            default_toxicity_reservoir_half_life_days: get_or_default(
                map,
                "default_toxicity_reservoir_half_life_days",
                1.5,
            )
            .max(0.0),
            // Drug toxicity death multiplicative model parameters
            toxicity_age_multiplier_infant: get_or_default(
                map,
                "toxicity_age_multiplier_infant",
                1.8, // Neonates more vulnerable to severe toxicity
            ),
            toxicity_age_multiplier_child: get_or_default(
                map,
                "toxicity_age_multiplier_child",
                1.2,
            ),
            toxicity_age_multiplier_adult: get_or_default(
                map,
                "toxicity_age_multiplier_adult",
                1.0,
            ),
            toxicity_age_multiplier_elderly: get_or_default(
                map,
                "toxicity_age_multiplier_elderly",
                2.2,
            ),
            toxicity_immunosuppressed_multiplier: get_or_default(
                map,
                "toxicity_immunosuppressed_multiplier",
                2.5,
            ),
            toxicity_hospital_multiplier: get_or_default(
                map,
                "toxicity_hospital_multiplier",
                1.3, // Hospitalized patients often sicker but also monitored
            ),
            toxicity_discontinuation_threshold: get_or_default(
                map,
                "toxicity_discontinuation_threshold",
                0.000_01, // Sub-lethal threshold: clinician stops most-toxic drug before death risk is significant
            ),
            toxicity_discontinuation_avoidance_days: get_or_default(
                map,
                "toxicity_discontinuation_avoidance_days",
                30.0, // Days to avoid re-prescribing the toxicity-stopped drug
            ) as i32,
            regional_resistance_threshold_very_high: get_or_default(
                map,
                "regional_resistance_threshold_very_high",
                0.5,
            ),
            regional_resistance_threshold_high: get_or_default(
                map,
                "regional_resistance_threshold_high",
                0.3,
            ),
            regional_resistance_threshold_moderate: get_or_default(
                map,
                "regional_resistance_threshold_moderate",
                0.1,
            ),
            regional_resistance_penalty_very_high: get_or_default(
                map,
                "regional_resistance_penalty_very_high",
                0.2,
            ),
            regional_resistance_penalty_high: get_or_default(
                map,
                "regional_resistance_penalty_high",
                0.4,
            ),
            regional_resistance_penalty_moderate: get_or_default(
                map,
                "regional_resistance_penalty_moderate",
                0.7,
            ),
            targeted_therapy_narrow_spectrum_bonus: get_or_default(
                map,
                "targeted_therapy_narrow_spectrum_bonus",
                3.0,
            ),
            targeted_therapy_broad_spectrum_penalty: get_or_default(
                map,
                "targeted_therapy_broad_spectrum_penalty",
                0.10,
            ),
            targeted_therapy_ineffective_drug_penalty: get_or_default(
                map,
                "targeted_therapy_ineffective_drug_penalty",
                0.1,
            ),
            effective_potency_threshold_for_targeted_therapy: get_or_default(
                map,
                "effective_potency_threshold_for_targeted_therapy",
                0.10,
            ),
            empiric_therapy_broad_spectrum_bonus: get_or_default(
                map,
                "empiric_therapy_broad_spectrum_bonus",
                0.85,
            ),
            empiric_therapy_ineffective_penalty: get_or_default(
                map,
                "empiric_therapy_ineffective_drug_penalty",
                0.02, // Fallback ineffective-drug score factor.
            ),
            sepsis_minimum_duration_days: get_or_default(map, "sepsis_minimum_duration_days", 1.0)
                as i32,
            sepsis_recovery_base_log_odds_per_day: get_required(
                map,
                "sepsis_recovery_base_log_odds_per_day",
            ),
            sepsis_recovery_log_odds_bacteria_level: get_required(
                map,
                "sepsis_recovery_log_odds_bacteria_level",
            ),
            sepsis_recovery_log_odds_in_hospital: get_required(
                map,
                "sepsis_recovery_log_odds_in_hospital",
            ),
            sepsis_recovery_log_odds_age_infant: get_required(
                map,
                "sepsis_recovery_log_odds_age_infant",
            ),
            sepsis_recovery_log_odds_age_child: get_required(
                map,
                "sepsis_recovery_log_odds_age_child",
            ),
            sepsis_recovery_log_odds_age_adult: get_required(
                map,
                "sepsis_recovery_log_odds_age_adult",
            ),
            sepsis_recovery_log_odds_age_elderly: get_required(
                map,
                "sepsis_recovery_log_odds_age_elderly",
            ),
            sepsis_recovery_log_odds_immunosuppressed: get_required(
                map,
                "sepsis_recovery_log_odds_immunosuppressed",
            ),
            infection_non_sepsis_base_log_odds: get_or_default(
                map,
                "infection_non_sepsis_base_log_odds",
                -9.0,
            ),
            infection_non_sepsis_log_odds_per_level: get_or_default(
                map,
                "infection_non_sepsis_log_odds_per_level",
                0.0,
            ),
            infection_non_sepsis_log_odds_age_infant: get_or_default(
                map,
                "infection_non_sepsis_log_odds_age_infant",
                0.0,
            ),
            infection_non_sepsis_log_odds_age_child: get_or_default(
                map,
                "infection_non_sepsis_log_odds_age_child",
                0.0,
            ),
            infection_non_sepsis_log_odds_age_adult: get_or_default(
                map,
                "infection_non_sepsis_log_odds_age_adult",
                0.0,
            ),
            infection_non_sepsis_log_odds_age_elderly: get_or_default(
                map,
                "infection_non_sepsis_log_odds_age_elderly",
                0.0,
            ),
            infection_non_sepsis_log_odds_immunosuppressed: get_or_default(
                map,
                "infection_non_sepsis_log_odds_immunosuppressed",
                0.0,
            ),
            infection_non_sepsis_log_odds_in_hospital: get_or_default(
                map,
                "infection_non_sepsis_log_odds_in_hospital",
                0.0,
            ),
            infection_non_sepsis_minimum_bacteria_level: get_or_default(
                map,
                "infection_non_sepsis_minimum_bacteria_level",
                0.5,
            ),
            background_mortality_baseline_log_odds: get_required(
                map,
                "background_mortality_baseline_log_odds",
            ),
            mortality_baseline_1930_multiplier: get_or_default(
                map,
                "mortality_baseline_1930_multiplier",
                3.0,
            ),
            mortality_baseline_2035_multiplier: get_or_default(
                map,
                "mortality_baseline_2035_multiplier",
                1.0,
            ),
            mortality_improvement_half_life_years: get_or_default(
                map,
                "mortality_improvement_half_life_years",
                35.0,
            ),
            log_odds_mortality_per_year_of_age: get_required(
                map,
                "log_odds_mortality_per_year_of_age",
            ),
            log_odds_mortality_per_year_of_age_squared: get_or_default(
                map,
                "log_odds_mortality_per_year_of_age_squared",
                0.0,
            ),
            log_odds_mortality_immunosuppressed: get_or_default(
                map,
                "log_odds_mortality_immunosuppressed",
                0.0,
            ),
            log_odds_mortality_hospitalized: get_or_default(
                map,
                "log_odds_mortality_hospitalized",
                0.0,
            ),
            log_odds_sepsis_onset_immunosuppressed: get_or_default(
                map,
                "log_odds_sepsis_onset_immunosuppressed",
                0.7,
            ),
            log_odds_sepsis_onset_hospitalized: get_or_default(
                map,
                "log_odds_sepsis_onset_hospitalized",
                0.5,
            ),
            log_odds_sepsis_onset_not_under_care: get_or_default(
                map,
                "log_odds_sepsis_onset_not_under_care",
                1.0,
            ),
            // Sepsis death logistic model parameters
            sepsis_death_base_log_odds: get_or_default(
                map,
                "sepsis_death_base_log_odds",
                -6.0, // ~1.5% baseline daily mortality
            ),
            sepsis_death_log_odds_age_infant: get_or_default(
                map,
                "sepsis_death_log_odds_age_infant",
                1.1, // ~3x baseline for infants
            ),
            sepsis_death_log_odds_age_child: get_or_default(
                map,
                "sepsis_death_log_odds_age_child",
                -0.7, // ~0.5x baseline for children
            ),
            sepsis_death_log_odds_age_adult: get_or_default(
                map,
                "sepsis_death_log_odds_age_adult",
                0.0, // Reference category
            ),
            sepsis_death_log_odds_age_elderly: get_or_default(
                map,
                "sepsis_death_log_odds_age_elderly",
                0.9, // ~2.5x baseline for elderly
            ),
            sepsis_death_log_odds_immunosuppressed: get_or_default(
                map,
                "sepsis_death_log_odds_immunosuppressed",
                1.5, // ~4.5x baseline for immunosuppressed
            ),
            sepsis_death_log_odds_bacteria_level: get_or_default(
                map,
                "sepsis_death_log_odds_bacteria_level",
                0.35, // Per unit bacteria level (0-5 scale), ~1.4x per unit
            ),
            sepsis_death_log_odds_duration: get_or_default(
                map,
                "sepsis_death_log_odds_duration",
                0.04, // Per day of sepsis (after early phase)
            ),
            sepsis_death_log_odds_early_phase: get_or_default(
                map,
                "sepsis_death_log_odds_early_phase",
                0.8, // Additional risk in first 72 hours (~2.2x)
            ),
            sepsis_death_early_phase_days: get_or_default(
                map,
                "sepsis_death_early_phase_days",
                3.0, // Early phase lasts 3 days
            ),
            sepsis_death_log_odds_not_under_care: get_or_default(
                map,
                "sepsis_death_log_odds_not_under_care",
                1.4, // ~4x mortality without treatment
            ),
            // Bacteria growth rate multipliers by age
            bacteria_growth_age_multiplier_infant: get_or_default(
                map,
                "bacteria_growth_age_multiplier_infant",
                1.3, // Immature immune system -> faster bacterial proliferation
            ),
            bacteria_growth_age_multiplier_child: get_or_default(
                map,
                "bacteria_growth_age_multiplier_child",
                1.0, // Baseline
            ),
            bacteria_growth_age_multiplier_adult: get_or_default(
                map,
                "bacteria_growth_age_multiplier_adult",
                1.0, // Baseline
            ),
            bacteria_growth_age_multiplier_elderly: get_or_default(
                map,
                "bacteria_growth_age_multiplier_elderly",
                1.2, // Immunosenescence -> reduced containment
            ),
            bacteria_growth_immunodeficiency_multiplier: get_or_default(
                map,
                "bacteria_growth_immunodeficiency_multiplier",
                1.5, // Compromised immunity -> faster bacterial proliferation
            ),
            antibiotic_disruption_decay_half_life_days: get_or_default(
                map,
                "antibiotic_disruption_decay_half_life_days",
                30.0,
            ),
            cdiff_carrier_progression_log_odds_per_disruption: get_or_default(
                map,
                "cdiff_carrier_progression_log_odds_per_disruption",
                0.25,
            )
            .max(0.0),
            cdiff_carrier_progression_max_log_odds: get_or_default(
                map,
                "cdiff_carrier_progression_max_log_odds",
                1.0,
            )
            .max(0.0),
            infection_from_microbiome_dampening: get_or_default(
                map,
                "infection_from_microbiome_dampening",
                0.85,
            ),
            carriage_duration_log_odds_coefficient: get_or_default(
                map,
                "carriage_duration_log_odds_coefficient",
                -0.01,
            ),
            carriage_duration_max_log_odds_effect: get_or_default(
                map,
                "carriage_duration_max_log_odds_effect",
                -2.0,
            ),
            antibiotic_clearance_log_odds_per_unit_activity: get_or_default(
                map,
                "antibiotic_clearance_log_odds_per_unit_activity",
                0.9,
            ),
            carrier_resistance_inheritance_probability: get_or_default(
                map,
                "carrier_resistance_inheritance_probability",
                0.32,
            ),
            community_resistance_dilution_factor: get_or_default(
                map,
                "community_human_reservoir_profile_probability",
                0.50,
            ),
            // --- Hospital profile cache retention: fraction of old profiles kept per step ---
            // Hospital ecology persists for months (surfaces, devices, HCW colonisation);
            // 0.995 =  139-day half-life vs community 0.9 =  6.6-day half-life.
            hospital_profile_cache_retention: get_or_default(
                map,
                "hospital_profile_cache_retention",
                0.995,
            ),

            hgt_hospital_multiplier: get_or_default(map, "hgt_hospital_multiplier", 4.0),
            hgt_antibiotic_pressure_multiplier: get_or_default(
                map,
                "hgt_antibiotic_pressure_multiplier",
                1.5,
            ),
            hgt_coinfection_multiplier: get_or_default(map, "hgt_coinfection_multiplier", 1.25),
            hgt_microbiome_only_penalty: get_or_default(map, "hgt_microbiome_only_penalty", 0.65),
            hgt_gut_compartment_multiplier: get_or_default(
                map,
                "hgt_gut_compartment_multiplier",
                2.0, // Gut has higher bacterial density and more conjugation opportunities
            ),
            hgt_minority_donor_multiplier: get_or_default(
                map,
                "hgt_minority_donor_multiplier",
                0.20,
            ),
        }
    }
}

// ---------------- 4) Immunodeficiency / region / syndrome / sex parameters ----------------
#[derive(Debug)]
pub struct ImmunodeficiencyParameters {
    startup_seed_fraction: f64,
    temporary_onset_rate_per_day: f64,
    temporary_recovery_rate_per_day: f64,
    chronic_onset_rate_per_day: f64,
    chronic_recovery_rate_per_day: f64,
    chronic_probability_age_bands: [f64; 4],
}

#[derive(Debug)]
pub struct RegionParameters {
    travel_multiplier: [f64; RegionParameters::REGION_COUNT],
    cessation_multiplier: [f64; RegionParameters::REGION_COUNT],
    mortality_log_odds: [f64; RegionParameters::REGION_COUNT],
    sepsis_recovery_log_odds: [f64; RegionParameters::REGION_COUNT],
    sepsis_mortality_multiplier: [f64; RegionParameters::REGION_COUNT],
    testing_multiplier: [f64; RegionParameters::REGION_COUNT],
    antibiotic_initiation_log_odds: [f64; RegionParameters::REGION_COUNT],
    hospitalization_log_odds: [f64; RegionParameters::REGION_COUNT],
}

impl RegionParameters {
    pub const REGION_COUNT: usize = REGION_VARIANTS.len();

    fn from_map(map: &HashMap<String, f64>) -> Self {
        let mut travel_multiplier = [1.0; RegionParameters::REGION_COUNT];
        let mut cessation_multiplier = [1.0; RegionParameters::REGION_COUNT];
        let mut mortality_log_odds = [0.0; RegionParameters::REGION_COUNT];
        let mut sepsis_recovery_log_odds = [0.0; RegionParameters::REGION_COUNT];
        let mut sepsis_mortality_multiplier = [1.0; RegionParameters::REGION_COUNT];
        let mut testing_multiplier = [1.0; RegionParameters::REGION_COUNT];
        let mut antibiotic_initiation_log_odds = [0.0; RegionParameters::REGION_COUNT];
        let mut hospitalization_log_odds = [0.0; RegionParameters::REGION_COUNT];

        for (idx, region) in REGION_VARIANTS.iter().enumerate() {
            let key_prefix = region.to_string();
            travel_multiplier[idx] =
                get_or_default(map, &format!("{}_travel_multiplier", key_prefix), 1.0);
            cessation_multiplier[idx] =
                get_or_default(map, &format!("{}_cessation_multiplier", key_prefix), 1.0);
            mortality_log_odds[idx] = get_or_default(
                map,
                &format!("log_odds_mortality_region_{}", key_prefix),
                0.0,
            );
            sepsis_recovery_log_odds[idx] = get_or_default(
                map,
                &format!("sepsis_recovery_log_odds_region_{}", key_prefix),
                0.0,
            );
            sepsis_mortality_multiplier[idx] = get_or_default(
                map,
                &format!("{}_sepsis_mortality_multiplier", key_prefix),
                1.0,
            );
            testing_multiplier[idx] =
                get_or_default(map, &format!("{}_testing_multiplier", key_prefix), 1.0);
            antibiotic_initiation_log_odds[idx] = get_or_default(
                map,
                &format!("{}_antibiotic_initiation_log_odds", key_prefix),
                0.0,
            );
            hospitalization_log_odds[idx] = get_or_default(
                map,
                &format!("{}_hospitalization_log_odds", key_prefix),
                0.0,
            );
        }

        RegionParameters {
            travel_multiplier,
            cessation_multiplier,
            mortality_log_odds,
            sepsis_recovery_log_odds,
            sepsis_mortality_multiplier,
            testing_multiplier,
            antibiotic_initiation_log_odds,
            hospitalization_log_odds,
        }
    }

    #[inline]
    pub fn travel_multiplier(&self, region: Region) -> f64 {
        self.travel_multiplier[Self::region_index(region)]
    }

    #[inline]
    pub fn cessation_multiplier(&self, region: Region) -> f64 {
        self.cessation_multiplier[Self::region_index(region)]
    }

    #[inline]
    pub fn mortality_log_odds(&self, region: Region) -> f64 {
        self.mortality_log_odds[Self::region_index(region)]
    }

    #[inline]
    pub fn sepsis_recovery_log_odds(&self, region: Region) -> f64 {
        self.sepsis_recovery_log_odds[Self::region_index(region)]
    }

    #[inline]
    pub fn sepsis_mortality_multiplier(&self, region: Region) -> f64 {
        self.sepsis_mortality_multiplier[Self::region_index(region)]
    }

    #[inline]
    pub fn testing_multiplier(&self, region: Region) -> f64 {
        self.testing_multiplier[Self::region_index(region)]
    }

    #[inline]
    pub fn antibiotic_initiation_log_odds(&self, region: Region) -> f64 {
        self.antibiotic_initiation_log_odds[Self::region_index(region)]
    }

    #[inline]
    pub fn hospitalization_log_odds(&self, region: Region) -> f64 {
        self.hospitalization_log_odds[Self::region_index(region)]
    }

    #[inline]
    pub fn region_index(region: Region) -> usize {
        match region {
            Region::NorthAmerica => 0,
            Region::SouthAmerica => 1,
            Region::Africa => 2,
            Region::Asia => 3,
            Region::Europe => 4,
            Region::Oceania => 5,
            Region::Home => 6,
        }
    }
}

#[derive(Debug)]
pub struct SexParameters {
    male_log_odds: f64,
    female_log_odds: f64,
}

impl SexParameters {
    fn from_map(map: &HashMap<String, f64>) -> Self {
        SexParameters {
            male_log_odds: get_or_default(map, "log_odds_mortality_sex_male", 0.0),
            female_log_odds: get_or_default(map, "log_odds_mortality_sex_female", 0.0),
        }
    }

    #[inline]
    pub fn mortality_log_odds(&self, sex_at_birth: &str) -> f64 {
        if sex_at_birth.eq_ignore_ascii_case("male") {
            self.male_log_odds
        } else if sex_at_birth.eq_ignore_ascii_case("female") {
            self.female_log_odds
        } else {
            0.0
        }
    }
}

// ---------------- 5) Vaccination & age category tables ----------------
#[derive(Debug)]
pub struct VaccinationParameters {
    birth_coverage_targets: Vec<f64>,
    availability_years: Vec<f64>,
    rollout_years: Vec<f64>,
}

impl VaccinationParameters {
    const VACCINES: &'static [&'static str] =
        &["pneumococcal", "meningococcal", "hib", "pertussis"];

    pub fn from_map(map: &HashMap<String, f64>) -> Self {
        let mut birth_coverage_targets = vec![0.0; Self::VACCINES.len()];
        let mut availability_years = vec![2100.0; Self::VACCINES.len()];
        let mut rollout_years = vec![0.0; Self::VACCINES.len()];

        for (vaccine_idx, &vaccine) in Self::VACCINES.iter().enumerate() {
            let availability_key = format!("vaccine_{}_availability_year", vaccine);
            availability_years[vaccine_idx] = get_or_default(map, &availability_key, 2100.0);

            let birth_coverage_key = format!("vaccine_{}_birth_coverage_target", vaccine);
            birth_coverage_targets[vaccine_idx] =
                get_or_default(map, &birth_coverage_key, 0.0).clamp(0.0, 1.0);

            let rollout_years_key = format!("vaccine_{}_rollout_years", vaccine);
            rollout_years[vaccine_idx] = get_or_default(map, &rollout_years_key, 0.0).max(0.0);
        }

        VaccinationParameters {
            birth_coverage_targets,
            availability_years,
            rollout_years,
        }
    }

    #[inline]
    pub fn vaccine_index(vaccine: &str) -> Option<usize> {
        match vaccine {
            "pneumococcal" => Some(0),
            "meningococcal" => Some(1),
            "hib" => Some(2),
            "pertussis" => Some(3),
            _ => None,
        }
    }

    #[inline]
    pub fn vaccine_index_for_bacteria(bacteria: &str) -> Option<usize> {
        match bacteria {
            "streptococcus_pneumoniae" => Self::vaccine_index("pneumococcal"),
            "neisseria_meningitidis" => Self::vaccine_index("meningococcal"),
            "haemophilus_influenzae" => Self::vaccine_index("hib"),
            "bordetella_pertussis" => Self::vaccine_index("pertussis"),
            _ => None,
        }
    }

    #[inline]
    pub fn availability_year(&self, vaccine_idx: usize) -> f64 {
        self.availability_years
            .get(vaccine_idx)
            .copied()
            .unwrap_or(2100.0)
    }

    #[inline]
    pub fn birth_coverage_target(&self, vaccine_idx: usize) -> f64 {
        self.birth_coverage_targets
            .get(vaccine_idx)
            .copied()
            .unwrap_or(0.0)
    }

    #[inline]
    pub fn rollout_years(&self, vaccine_idx: usize) -> f64 {
        self.rollout_years.get(vaccine_idx).copied().unwrap_or(0.0)
    }

    #[inline]
    pub fn rollout_progress(&self, vaccine_idx: usize, simulation_year: f64) -> f64 {
        let availability_year = self.availability_year(vaccine_idx);
        if simulation_year < availability_year {
            return 0.0;
        }

        let rollout_years = self.rollout_years(vaccine_idx);
        if rollout_years <= 0.0 {
            return 1.0;
        }

        ((simulation_year - availability_year) / rollout_years).clamp(0.0, 1.0)
    }

    #[inline]
    pub fn birth_coverage_probability(&self, vaccine_idx: usize, simulation_year: f64) -> f64 {
        self.birth_coverage_target(vaccine_idx)
            * self.rollout_progress(vaccine_idx, simulation_year)
    }
}

#[derive(Debug)]
pub struct SyndromeParameters {
    sepsis_log_odds: Vec<f64>,
    initiation_multiplier: Vec<f64>,
    non_sepsis_mortality_log_odds: Vec<f64>,
    empiric_drug_scores: Vec<Vec<f64>>,
    /// Time-varying overrides for empiric drug scores, keyed by syndrome_id * num_drugs + drug_idx.
    /// Populated from keys like `syndrome_{id}_empiric_drug_{drug}_score_before_{YYYY}`.
    empiric_drug_score_era_overrides: HashMap<usize, Vec<(f64, f64)>>,
    bacteria_growth_multiplier: Vec<f64>,
    /// Drug penetration multipliers by syndrome: [syndrome_id][drug_idx] -> penetration factor (0.0-1.0)
    /// Accounts for tissue/compartment-specific drug distribution
    drug_penetration: Vec<Vec<f64>>,
}

impl SyndromeParameters {
    const MAX_SYNDROME_ID: usize = 10;

    fn from_map(map: &HashMap<String, f64>) -> Self {
        let len = Self::MAX_SYNDROME_ID + 1;
        let num_drugs = DRUG_SHORT_NAMES.len();
        let mut sepsis_log_odds = vec![0.0; len];
        let mut initiation_multiplier = vec![1.0; len];
        let mut non_sepsis_mortality_log_odds = vec![0.0; len];
        let mut empiric_drug_scores = vec![vec![0.01; num_drugs]; len];
        let mut bacteria_growth_multiplier = vec![1.0; len];
        let mut drug_penetration = vec![vec![1.0; num_drugs]; len];

        // Initialize syndrome-specific defaults for drug penetration
        // Syndromes: 1=UTI, 2=Skin, 3=Respiratory, 4=Bloodstream, 5=Intra-abdominal,
        //           6=CNS, 7=GI, 8=Genital, 9=Bone/joint, 10=Other
        // Drug class-based penetration factors by syndrome
        Self::initialize_drug_penetration_defaults(&mut drug_penetration);

        for syndrome_id in 1..=Self::MAX_SYNDROME_ID {
            sepsis_log_odds[syndrome_id] = get_or_default(
                map,
                &format!("log_odds_syndrome_{}_sepsis", syndrome_id),
                0.0,
            );
            initiation_multiplier[syndrome_id] = get_or_default(
                map,
                &format!("syndrome_{}_initiation_multiplier", syndrome_id),
                1.0,
            );
            non_sepsis_mortality_log_odds[syndrome_id] = get_or_default(
                map,
                &format!(
                    "syndrome_{}_non_sepsis_infection_death_log_odds",
                    syndrome_id
                ),
                0.0,
            );
            bacteria_growth_multiplier[syndrome_id] = get_or_default(
                map,
                &format!("syndrome_{}_bacteria_growth_multiplier", syndrome_id),
                1.0,
            );

            for (drug_idx, &drug) in DRUG_SHORT_NAMES.iter().enumerate() {
                let key = format!("syndrome_{}_empiric_drug_{}_score", syndrome_id, drug);
                empiric_drug_scores[syndrome_id][drug_idx] = get_or_default(map, &key, 0.01);

                // Override drug penetration from config if specified
                let penetration_key = format!("syndrome_{}_drug_{}_penetration", syndrome_id, drug);
                drug_penetration[syndrome_id][drug_idx] = get_or_default(
                    map,
                    &penetration_key,
                    drug_penetration[syndrome_id][drug_idx],
                );
            }
        }

        // Syndrome 0 is the background/no-active-modelled-bacterial-infection
        // prescribing template. Scores are relative weights, not probabilities.
        // Values above 1.0 are treated as a positive empiric signal by drug selection
        // (v3: `empiric_score_is_signal` in engine_v3/treatment.rs); the configured
        // nitrofurantoin and fosfomycin scores currently cross that gate.
        for (drug_idx, &drug) in DRUG_SHORT_NAMES.iter().enumerate() {
            let key = format!("syndrome_0_empiric_drug_{}_score", drug);
            empiric_drug_scores[0][drug_idx] = get_or_default(map, &key, 0.01);
        }

        // Parse time-varying empiric syndrome-drug score overrides:
        //   syndrome_{id}_empiric_drug_{drug}_score_before_{YYYY}
        // These model historical syndromic prescribing before pathogen confirmation.
        let era_suffix = "_score_before_";
        let mut empiric_drug_score_era_overrides: HashMap<usize, Vec<(f64, f64)>> = HashMap::new();
        for (key, &value) in map.iter() {
            if let Some(pos) = key.find(era_suffix) {
                let prefix = &key[..pos];
                let year_str = &key[pos + era_suffix.len()..];
                let Ok(cutoff_year) = year_str.parse::<f64>() else {
                    continue;
                };
                let Some(rest) = prefix.strip_prefix("syndrome_") else {
                    continue;
                };
                let Some(drug_pos) = rest.find("_empiric_drug_") else {
                    continue;
                };
                let Ok(syndrome_id) = rest[..drug_pos].parse::<usize>() else {
                    continue;
                };
                if syndrome_id > Self::MAX_SYNDROME_ID {
                    continue;
                }
                let drug_name = &rest[drug_pos + "_empiric_drug_".len()..];
                if let Some(drug_idx) = DRUG_SHORT_NAMES.iter().position(|&d| d == drug_name) {
                    let flat_idx = syndrome_id * num_drugs + drug_idx;
                    record_pattern_parameter(key, value, "syndrome_drug_score_before_year");
                    empiric_drug_score_era_overrides
                        .entry(flat_idx)
                        .or_default()
                        .push((cutoff_year, value));
                }
            }
        }
        for entries in empiric_drug_score_era_overrides.values_mut() {
            entries.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        }

        // EQ-01 P2: the original team's construction-time check (upstream
        // 775ab76 src/config.rs:1394-1402).
        for (syndrome_id, penetration_by_drug) in drug_penetration.iter().enumerate() {
            for (drug_idx, &penetration) in penetration_by_drug.iter().enumerate() {
                assert!(
                    penetration.is_finite() && (0.0..=1.0).contains(&penetration),
                    "syndrome {syndrome_id} drug {} penetration must be finite and in [0, 1], got {penetration}",
                    DRUG_SHORT_NAMES[drug_idx]
                );
            }
        }

        SyndromeParameters {
            sepsis_log_odds,
            initiation_multiplier,
            non_sepsis_mortality_log_odds,
            empiric_drug_scores,
            empiric_drug_score_era_overrides,
            bacteria_growth_multiplier,
            drug_penetration,
        }
    }

    /// Initialize drug penetration defaults based on pharmacokinetic properties
    /// Values represent fraction of serum concentration achieved at infection site
    fn initialize_drug_penetration_defaults(drug_penetration: &mut Vec<Vec<f64>>) {
        // Drug indices (from DRUG_SHORT_NAMES):
        // 0=sulfanilamide, 1=penicillin_g, 2=ampicillin, 3=amoxicillin, 4=piperacillin, 5=ticarcillin
        // 6=cephalexin, 7=cefazolin, 8=cefuroxime, 9=ceftriaxone, 10=ceftazidime, 11=cefepime
        // 12=ceftaroline, 13=ceftolozane_tazobactam, 14=cefiderocol, 15=meropenem, 16=imipenem_c
        // 17=ertapenem, 18=aztreonam, 19=erythromycin, 20=azithromycin, 21=clarithromycin
        // 22=clindamycin, 23=gentamicin, 24=tobramycin, 25=amikacin
        // 26=ciprofloxacin, 27=levofloxacin, 28=moxifloxacin, 29=ofloxacin
        // 30=tetracycline, 31=doxycycline, 32=minocycline, 33=tigecycline
        // 34=vancomycin, 35=teicoplanin, 36=dalbavancin, 37=linezolid, 38=tedizolid
        // 39=daptomycin, 40=quinu_dalfo, 41=trim_sulf, 42=chloramphenicol, 43=nitrofurantoin
        // 44=fosfomycin, 45=retapamulin, 46=fusidic_a, 47=metronidazole, 48=fidaxomicin
        // 49=furazolidone, 50=rifampicin, 51=amoxicillin_clavulanate, 52=piperacillin_tazobactam
        // 53=ampicillin_sulbactam, 54=ticarcillin_clavulanate, 55=ceftazidime_avibactam
        // 56=meropenem_vaborbactam, 57=colistin, 58=flucloxacillin, 59=aztreonam_avibactam
        // 60=cefixime, 61=nalidixic_acid

        // Syndrome indices: 1=UTI, 2=Skin, 3=Resp, 4=BSI, 5=Intra-abd, 6=CNS, 7=GI, 8=Genital, 9=Bone, 10=Other

        // Define drug class groupings for easier assignment
        let penicillins = [1, 2, 3, 4, 5, 58]; // penicillin_g through flucloxacillin
        let oral_cephalosporins = [6]; // cephalexin
        let iv_cephalosporins = [7, 8, 9, 10, 11, 12, 13, 14]; // cefazolin through cefiderocol
        let carbapenems = [15, 16, 17, 56]; // meropenem, imipenem, ertapenem, meropenem_vaborbactam
        let aztreonam_idx = 18;
        let ceftriaxone_idx = 9;
        let meropenem_idx = 15;
        let macrolides = [19, 20, 21]; // erythromycin, azithromycin, clarithromycin
        let clindamycin_idx = 22;
        let aminoglycosides = [23, 24, 25]; // gentamicin, tobramycin, amikacin
        let fluoroquinolones = [26, 27, 28, 29, 61]; // cipro, levo, moxi, ofloxacin, nalidixic_acid (pre-1990 proxy)
        let moxifloxacin_idx = 28;
        let tetracyclines = [30, 31, 32, 33]; // tetracycline, doxycycline, minocycline, tigecycline
        let minocycline_idx = 32;
        let glycopeptides = [34, 35, 36]; // vancomycin, teicoplanin, dalbavancin
        let vancomycin_idx = 34;
        let oxazolidinones = [37, 38]; // linezolid, tedizolid
        let daptomycin_idx = 39;
        let trim_sulf_idx = 41;
        let chloramphenicol_idx = 42;
        let nitrofurantoin_idx = 43;
        let fosfomycin_idx = 44;
        let metronidazole_idx = 47;
        let fidaxomicin_idx = 48;
        let furazolidone_idx = 49;
        let rifampicin_idx = 50;
        let blbli_combinations = [51, 52, 53, 54, 55]; // beta-lactam/beta-lactamase inhibitor combos (excl. meropenem_vaborbactam which follows carbapenem PK)
        let colistin_idx = 57;
        let aztreonam_avibactam_idx = 59;
        let cefixime_idx = 60;

        // --- CNS (syndrome 6) - Blood-brain barrier severely limits most drugs ---
        for &d in &penicillins {
            drug_penetration[6][d] = 0.15;
        } // Poor unless meningeal inflammation
        for &d in &oral_cephalosporins {
            drug_penetration[6][d] = 0.05;
        } // Very poor
        for &d in &iv_cephalosporins {
            drug_penetration[6][d] = 0.20;
        } // Ceftriaxone better ~30%
        drug_penetration[6][ceftriaxone_idx] = 0.35; // Ceftriaxone - best CSF penetration among cephalosporins
        for &d in &carbapenems {
            drug_penetration[6][d] = 0.25;
        } // Meropenem preferred for CNS
        drug_penetration[6][meropenem_idx] = 0.35; // Meropenem - good CNS penetration
        drug_penetration[6][56] = 0.35; // meropenem_vaborbactam - identical CNS distribution to meropenem
        drug_penetration[6][aztreonam_idx] = 0.10; // Poor
        drug_penetration[6][aztreonam_avibactam_idx] = 0.10; // Similar tissue distribution to aztreonam
        drug_penetration[6][cefixime_idx] = 0.10; // Oral 3G cephalosporin - poor CNS penetration
        for &d in &macrolides {
            drug_penetration[6][d] = 0.15;
        } // Poor
        drug_penetration[6][clindamycin_idx] = 0.15; // Poor
        for &d in &aminoglycosides {
            drug_penetration[6][d] = 0.05;
        } // Very poor - aminoglycosides don't cross BBB
        for &d in &fluoroquinolones {
            drug_penetration[6][d] = 0.50;
        } // Good - lipophilic
        drug_penetration[6][moxifloxacin_idx] = 0.60; // Moxifloxacin - excellent CNS penetration
        for &d in &tetracyclines {
            drug_penetration[6][d] = 0.25;
        } // Moderate
        drug_penetration[6][minocycline_idx] = 0.40; // Minocycline - good lipophilicity
        for &d in &glycopeptides {
            drug_penetration[6][d] = 0.15;
        } // Poor unless inflamed meninges
        for &d in &oxazolidinones {
            drug_penetration[6][d] = 0.70;
        } // Linezolid excellent CNS
        drug_penetration[6][trim_sulf_idx] = 0.50; // Good - used for CNS toxoplasmosis
        drug_penetration[6][chloramphenicol_idx] = 0.70; // Excellent CNS penetration
        drug_penetration[6][nitrofurantoin_idx] = 0.05; // No CNS penetration
        drug_penetration[6][metronidazole_idx] = 0.80; // Excellent - used for brain abscess
        drug_penetration[6][rifampicin_idx] = 0.50; // Good
        for &d in &blbli_combinations {
            drug_penetration[6][d] = 0.15;
        } // Similar to parent beta-lactam
        drug_penetration[6][colistin_idx] = 0.05; // Very poor
        drug_penetration[6][daptomycin_idx] = 0.05;
        drug_penetration[6][fosfomycin_idx] = 0.3;
        drug_penetration[6][fidaxomicin_idx] = 0.0;

        // --- Bone/joint (syndrome 9) - Poor vascularity, biofilm ---
        for &d in &penicillins {
            drug_penetration[9][d] = 0.40;
        }
        for &d in &oral_cephalosporins {
            drug_penetration[9][d] = 0.30;
        }
        for &d in &iv_cephalosporins {
            drug_penetration[9][d] = 0.45;
        }
        for &d in &carbapenems {
            drug_penetration[9][d] = 0.50;
        }
        drug_penetration[9][aztreonam_idx] = 0.35;
        drug_penetration[9][aztreonam_avibactam_idx] = 0.35;
        drug_penetration[9][cefixime_idx] = 0.40;
        for &d in &macrolides {
            drug_penetration[9][d] = 0.40;
        }
        drug_penetration[9][clindamycin_idx] = 0.60; // Clindamycin good bone penetration
        for &d in &aminoglycosides {
            drug_penetration[9][d] = 0.25;
        } // Poor bone penetration
        for &d in &fluoroquinolones {
            drug_penetration[9][d] = 0.70;
        } // Excellent bone penetration
        for &d in &tetracyclines {
            drug_penetration[9][d] = 0.50;
        }
        for &d in &glycopeptides {
            drug_penetration[9][d] = 0.35;
        } // Vancomycin moderate
        for &d in &oxazolidinones {
            drug_penetration[9][d] = 0.75;
        } // Linezolid excellent
        drug_penetration[9][trim_sulf_idx] = 0.55;
        drug_penetration[9][chloramphenicol_idx] = 0.50;
        drug_penetration[9][nitrofurantoin_idx] = 0.10; // Poor systemic distribution
        drug_penetration[9][metronidazole_idx] = 0.55;
        drug_penetration[9][rifampicin_idx] = 0.80; // Excellent - key for osteomyelitis
        for &d in &blbli_combinations {
            drug_penetration[9][d] = 0.40;
        }
        drug_penetration[9][colistin_idx] = 0.20;
        drug_penetration[9][daptomycin_idx] = 0.5;
        drug_penetration[9][fosfomycin_idx] = 0.6;
        drug_penetration[9][fidaxomicin_idx] = 0.0;

        // --- Intra-abdominal (syndrome 5) - Abscess cavities, acidic pH ---
        for &d in &penicillins {
            drug_penetration[5][d] = 0.60;
        }
        for &d in &oral_cephalosporins {
            drug_penetration[5][d] = 0.45;
        }
        for &d in &iv_cephalosporins {
            drug_penetration[5][d] = 0.65;
        }
        for &d in &carbapenems {
            drug_penetration[5][d] = 0.75;
        }
        drug_penetration[5][aztreonam_idx] = 0.55;
        drug_penetration[5][aztreonam_avibactam_idx] = 0.55;
        drug_penetration[5][cefixime_idx] = 0.55;
        for &d in &macrolides {
            drug_penetration[5][d] = 0.50;
        }
        drug_penetration[5][clindamycin_idx] = 0.65;
        for &d in &aminoglycosides {
            drug_penetration[5][d] = 0.30;
        } // Inactivated at acidic pH
        for &d in &fluoroquinolones {
            drug_penetration[5][d] = 0.75;
        }
        for &d in &tetracyclines {
            drug_penetration[5][d] = 0.55;
        }
        for &d in &glycopeptides {
            drug_penetration[5][d] = 0.45;
        }
        for &d in &oxazolidinones {
            drug_penetration[5][d] = 0.70;
        }
        drug_penetration[5][trim_sulf_idx] = 0.60;
        drug_penetration[5][chloramphenicol_idx] = 0.60;
        drug_penetration[5][nitrofurantoin_idx] = 0.15;
        drug_penetration[5][metronidazole_idx] = 0.90; // Excellent for anaerobic abscesses
        drug_penetration[5][rifampicin_idx] = 0.65;
        for &d in &blbli_combinations {
            drug_penetration[5][d] = 0.65;
        }
        drug_penetration[5][colistin_idx] = 0.35;
        drug_penetration[5][daptomycin_idx] = 0.6;
        drug_penetration[5][fosfomycin_idx] = 0.5;
        drug_penetration[5][fidaxomicin_idx] = 0.05;

        // --- UTI (syndrome 1) - Renal excretion concentrates many drugs ---
        for &d in &penicillins {
            drug_penetration[1][d] = 0.80;
        }
        for &d in &oral_cephalosporins {
            drug_penetration[1][d] = 0.85;
        }
        for &d in &iv_cephalosporins {
            drug_penetration[1][d] = 0.85;
        }
        for &d in &carbapenems {
            drug_penetration[1][d] = 0.85;
        }
        drug_penetration[1][aztreonam_idx] = 0.80;
        drug_penetration[1][aztreonam_avibactam_idx] = 0.80;
        drug_penetration[1][cefixime_idx] = 0.90;
        for &d in &macrolides {
            drug_penetration[1][d] = 0.40;
        } // Poor urinary excretion
        drug_penetration[1][clindamycin_idx] = 0.30; // Poor for UTI
        for &d in &aminoglycosides {
            drug_penetration[1][d] = 0.75;
        } // Renally excreted
        for &d in &fluoroquinolones {
            drug_penetration[1][d] = 1.0;
        } // Excellent urinary concentration
        for &d in &tetracyclines {
            drug_penetration[1][d] = 0.50;
        }
        for &d in &glycopeptides {
            drug_penetration[1][d] = 0.60;
        }
        for &d in &oxazolidinones {
            drug_penetration[1][d] = 0.70;
        }
        drug_penetration[1][trim_sulf_idx] = 1.0; // Excellent - first-line UTI
        drug_penetration[1][chloramphenicol_idx] = 0.40;
        drug_penetration[1][nitrofurantoin_idx] = 1.0; // Concentrated in urine - first-line UTI
        drug_penetration[1][metronidazole_idx] = 0.50;
        drug_penetration[1][rifampicin_idx] = 0.40;
        for &d in &blbli_combinations {
            drug_penetration[1][d] = 0.80;
        }
        drug_penetration[1][colistin_idx] = 0.70;
        drug_penetration[1][daptomycin_idx] = 0.1;
        drug_penetration[1][fosfomycin_idx] = 1.0;
        drug_penetration[1][fidaxomicin_idx] = 0.0;

        // --- Skin/soft tissue (syndrome 2) - Generally good penetration ---
        for &d in &penicillins {
            drug_penetration[2][d] = 0.85;
        }
        for &d in &oral_cephalosporins {
            drug_penetration[2][d] = 0.80;
        }
        for &d in &iv_cephalosporins {
            drug_penetration[2][d] = 0.85;
        }
        for &d in &carbapenems {
            drug_penetration[2][d] = 0.85;
        }
        drug_penetration[2][aztreonam_idx] = 0.75;
        drug_penetration[2][aztreonam_avibactam_idx] = 0.75;
        drug_penetration[2][cefixime_idx] = 0.75;
        for &d in &macrolides {
            drug_penetration[2][d] = 0.80;
        }
        drug_penetration[2][clindamycin_idx] = 0.85; // Excellent skin penetration
        for &d in &aminoglycosides {
            drug_penetration[2][d] = 0.60;
        }
        for &d in &fluoroquinolones {
            drug_penetration[2][d] = 0.90;
        }
        for &d in &tetracyclines {
            drug_penetration[2][d] = 0.80;
        }
        for &d in &glycopeptides {
            drug_penetration[2][d] = 0.75;
        }
        for &d in &oxazolidinones {
            drug_penetration[2][d] = 0.90;
        }
        drug_penetration[2][trim_sulf_idx] = 0.80;
        drug_penetration[2][chloramphenicol_idx] = 0.70;
        drug_penetration[2][nitrofurantoin_idx] = 0.20; // Poor systemic distribution
        drug_penetration[2][metronidazole_idx] = 0.75;
        drug_penetration[2][rifampicin_idx] = 0.80;
        for &d in &blbli_combinations {
            drug_penetration[2][d] = 0.85;
        }
        drug_penetration[2][colistin_idx] = 0.50;
        drug_penetration[2][daptomycin_idx] = 0.95;
        drug_penetration[2][fosfomycin_idx] = 0.5;
        drug_penetration[2][fidaxomicin_idx] = 0.0;

        // --- Respiratory (syndrome 3) - ELF penetration varies significantly ---
        for &d in &penicillins {
            drug_penetration[3][d] = 0.65;
        }
        for &d in &oral_cephalosporins {
            drug_penetration[3][d] = 0.55;
        }
        for &d in &iv_cephalosporins {
            drug_penetration[3][d] = 0.70;
        }
        for &d in &carbapenems {
            drug_penetration[3][d] = 0.75;
        }
        drug_penetration[3][aztreonam_idx] = 0.60;
        drug_penetration[3][aztreonam_avibactam_idx] = 0.60;
        drug_penetration[3][cefixime_idx] = 0.60;
        for &d in &macrolides {
            drug_penetration[3][d] = 0.95;
        } // Excellent lung tissue concentration
        drug_penetration[3][clindamycin_idx] = 0.75;
        for &d in &aminoglycosides {
            drug_penetration[3][d] = 0.40;
        } // Poor ELF penetration
        for &d in &fluoroquinolones {
            drug_penetration[3][d] = 0.95;
        } // Excellent respiratory penetration
        for &d in &tetracyclines {
            drug_penetration[3][d] = 0.70;
        }
        for &d in &glycopeptides {
            drug_penetration[3][d] = 0.50;
        } // Vancomycin poor ELF
        for &d in &oxazolidinones {
            drug_penetration[3][d] = 0.90;
        } // Excellent
        drug_penetration[3][trim_sulf_idx] = 0.80;
        drug_penetration[3][chloramphenicol_idx] = 0.70;
        drug_penetration[3][nitrofurantoin_idx] = 0.15;
        drug_penetration[3][metronidazole_idx] = 0.60;
        drug_penetration[3][rifampicin_idx] = 0.85; // Excellent - TB treatment
        for &d in &blbli_combinations {
            drug_penetration[3][d] = 0.65;
        }
        drug_penetration[3][colistin_idx] = 0.30; // Poor systemic, but used inhaled
        drug_penetration[3][daptomycin_idx] = 0.0; // Inactivated by pulmonary surfactant
        drug_penetration[3][fosfomycin_idx] = 0.4;
        drug_penetration[3][fidaxomicin_idx] = 0.0;

        // --- Bloodstream (syndrome 4) - Direct access, reference compartment ---
        // All drugs get 1.0 (full serum concentration) by default initialization

        // --- GI (syndrome 7) - Luminal vs systemic varies ---
        for &d in &penicillins {
            drug_penetration[7][d] = 0.55;
        }
        for &d in &oral_cephalosporins {
            drug_penetration[7][d] = 0.50;
        }
        for &d in &iv_cephalosporins {
            drug_penetration[7][d] = 0.60;
        }
        for &d in &carbapenems {
            drug_penetration[7][d] = 0.65;
        }
        drug_penetration[7][aztreonam_idx] = 0.50;
        drug_penetration[7][aztreonam_avibactam_idx] = 0.50;
        drug_penetration[7][cefixime_idx] = 0.55;
        for &d in &macrolides {
            drug_penetration[7][d] = 0.70;
        } // Good GI tissue penetration
        drug_penetration[7][clindamycin_idx] = 0.65;
        for &d in &aminoglycosides {
            drug_penetration[7][d] = 0.40;
        }
        for &d in &fluoroquinolones {
            drug_penetration[7][d] = 0.85;
        } // Excellent
        for &d in &tetracyclines {
            drug_penetration[7][d] = 0.60;
        }
        for &d in &glycopeptides {
            drug_penetration[7][d] = 0.35;
        } // Poor oral absorption but good for C.diff
        drug_penetration[7][vancomycin_idx] = 0.90; // Oral vancomycin excellent for C.diff (luminal)
        for &d in &oxazolidinones {
            drug_penetration[7][d] = 0.75;
        }
        drug_penetration[7][trim_sulf_idx] = 0.70;
        drug_penetration[7][chloramphenicol_idx] = 0.65;
        drug_penetration[7][nitrofurantoin_idx] = 0.25;
        drug_penetration[7][metronidazole_idx] = 0.95; // Excellent - C.diff, amebiasis
        drug_penetration[7][furazolidone_idx] = 0.90; // Furazolidone - GI specific
        drug_penetration[7][rifampicin_idx] = 0.60;
        for &d in &blbli_combinations {
            drug_penetration[7][d] = 0.55;
        }
        drug_penetration[7][colistin_idx] = 0.40;
        drug_penetration[7][daptomycin_idx] = 0.3;
        drug_penetration[7][fosfomycin_idx] = 0.4;
        drug_penetration[7][fidaxomicin_idx] = 1.0; // Excellent - C.diff specific (luminal)

        // --- Genital (syndrome 8) - Prostate barrier significant for males ---
        for &d in &penicillins {
            drug_penetration[8][d] = 0.55;
        }
        for &d in &oral_cephalosporins {
            drug_penetration[8][d] = 0.45;
        }
        for &d in &iv_cephalosporins {
            drug_penetration[8][d] = 0.55;
        }
        for &d in &carbapenems {
            drug_penetration[8][d] = 0.60;
        }
        drug_penetration[8][aztreonam_idx] = 0.45;
        drug_penetration[8][aztreonam_avibactam_idx] = 0.45;
        drug_penetration[8][cefixime_idx] = 0.50;
        for &d in &macrolides {
            drug_penetration[8][d] = 0.75;
        } // Good tissue penetration
        drug_penetration[8][clindamycin_idx] = 0.60;
        for &d in &aminoglycosides {
            drug_penetration[8][d] = 0.35;
        } // Poor prostate
        for &d in &fluoroquinolones {
            drug_penetration[8][d] = 0.90;
        } // Excellent prostatic penetration
        for &d in &tetracyclines {
            drug_penetration[8][d] = 0.75;
        } // Good - used for STIs
        for &d in &glycopeptides {
            drug_penetration[8][d] = 0.40;
        }
        for &d in &oxazolidinones {
            drug_penetration[8][d] = 0.70;
        }
        drug_penetration[8][trim_sulf_idx] = 0.80; // Good prostatic penetration
        drug_penetration[8][chloramphenicol_idx] = 0.55;
        drug_penetration[8][nitrofurantoin_idx] = 0.30;
        drug_penetration[8][metronidazole_idx] = 0.80; // Good - trichomoniasis, BV
        drug_penetration[8][rifampicin_idx] = 0.60;
        for &d in &blbli_combinations {
            drug_penetration[8][d] = 0.55;
        }
        drug_penetration[8][colistin_idx] = 0.30;
        drug_penetration[8][daptomycin_idx] = 0.4;
        drug_penetration[8][fosfomycin_idx] = 0.5;
        drug_penetration[8][fidaxomicin_idx] = 0.0;

        // --- Other (syndrome 10) - Use moderate defaults ---
        // Keep at 1.0 (default) or slightly reduced
        for &d in &aminoglycosides {
            drug_penetration[10][d] = 0.70;
        }
        drug_penetration[10][nitrofurantoin_idx] = 0.30;
        // Nalidixic acid (index 61) penetration overrides: correct the FQ-group defaults for this UTI/GI-only drug
        let nalidixic_acid_idx: usize = 61;
        drug_penetration[6][nalidixic_acid_idx] = 0.05; // CNS: not used; poor BBB penetration
        drug_penetration[9][nalidixic_acid_idx] = 0.15; // Bone: poor; not used for osteomyelitis
        drug_penetration[3][nalidixic_acid_idx] = 0.20; // Respiratory: not used for pneumonia/RTIs
        drug_penetration[8][nalidixic_acid_idx] = 0.50; // Genital: some historical use for gonorrhoea
    }

    #[inline]
    pub fn sepsis_log_odds(&self, syndrome_id: usize) -> f64 {
        self.sepsis_log_odds
            .get(syndrome_id)
            .copied()
            .unwrap_or(0.0)
    }

    #[inline]
    pub fn initiation_multiplier(&self, syndrome_id: usize) -> f64 {
        self.initiation_multiplier
            .get(syndrome_id)
            .copied()
            .unwrap_or(1.0)
    }

    #[inline]
    pub fn non_sepsis_mortality_log_odds(&self, syndrome_id: usize) -> f64 {
        self.non_sepsis_mortality_log_odds
            .get(syndrome_id)
            .copied()
            .unwrap_or(0.0)
    }

    #[inline]
    pub fn empiric_drug_score(&self, syndrome_id: usize, drug_idx: usize) -> f64 {
        self.empiric_drug_scores
            .get(syndrome_id)
            .and_then(|scores| scores.get(drug_idx))
            .copied()
            .unwrap_or(0.1)
    }

    /// Returns the empiric drug score appropriate for the simulation year.
    /// `_score_before_YYYY` overrides are used for historical syndromic prescribing.
    pub fn empiric_drug_score_at_year(
        &self,
        syndrome_id: usize,
        drug_idx: usize,
        simulation_year: f64,
    ) -> f64 {
        let flat_idx = syndrome_id * DRUG_SHORT_NAMES.len() + drug_idx;
        if let Some(overrides) = self.empiric_drug_score_era_overrides.get(&flat_idx) {
            for &(cutoff_year, score) in overrides.iter() {
                if simulation_year < cutoff_year {
                    return score;
                }
            }
        }
        self.empiric_drug_score(syndrome_id, drug_idx)
    }

    /// Sorted time-varying overrides used by compiled engines. The returned
    /// slice has the same first-cutoff-greater-than-year semantics as
    /// [`Self::empiric_drug_score_at_year`].
    #[inline]
    pub fn empiric_drug_score_era_overrides(
        &self,
        syndrome_id: usize,
        drug_idx: usize,
    ) -> &[(f64, f64)] {
        let flat_idx = syndrome_id * DRUG_SHORT_NAMES.len() + drug_idx;
        self.empiric_drug_score_era_overrides
            .get(&flat_idx)
            .map_or(&[], Vec::as_slice)
    }

    #[inline]
    pub fn bacteria_growth_multiplier(&self, syndrome_id: usize) -> f64 {
        self.bacteria_growth_multiplier
            .get(syndrome_id)
            .copied()
            .unwrap_or(1.0)
    }

    /// Get drug penetration factor for a specific syndrome and drug
    /// Returns value between 0.0 and 1.0 representing fraction of serum concentration
    /// achieved at the infection site
    #[inline]
    pub fn drug_penetration(&self, syndrome_id: usize, drug_idx: usize) -> f64 {
        self.drug_penetration
            .get(syndrome_id)
            .and_then(|drugs| drugs.get(drug_idx))
            .copied()
            .unwrap_or(1.0)
    }
}

impl ImmunodeficiencyParameters {
    fn from_map(map: &HashMap<String, f64>) -> Self {
        let startup_seed_fraction =
            get_or_default(map, "immunosuppression_startup_seed_fraction", 0.05);
        let temporary_onset_rate_per_day = get_or_default(
            map,
            "temporary_immunosuppression_onset_rate_per_day",
            0.00005,
        );
        let temporary_recovery_rate_per_day = get_or_default(
            map,
            "temporary_immunosuppression_recovery_rate_per_day",
            0.01,
        );
        let chronic_onset_rate_per_day =
            get_or_default(map, "chronic_immunosuppression_onset_rate_per_day", 0.00006);
        let chronic_recovery_rate_per_day = get_or_default(
            map,
            "chronic_immunosuppression_recovery_rate_per_day",
            0.0012,
        );

        let chronic_probability_age_bands = [
            get_or_default(map, "chronic_immunodeficiency_probability_age_0_1", 0.3),
            get_or_default(map, "chronic_immunodeficiency_probability_age_1_18", 0.2),
            get_or_default(map, "chronic_immunodeficiency_probability_age_18_65", 0.4),
            get_or_default(map, "chronic_immunodeficiency_probability_age_65_plus", 0.6),
        ];

        ImmunodeficiencyParameters {
            startup_seed_fraction,
            temporary_onset_rate_per_day,
            temporary_recovery_rate_per_day,
            chronic_onset_rate_per_day,
            chronic_recovery_rate_per_day,
            chronic_probability_age_bands,
        }
    }

    #[inline]
    pub fn startup_seed_fraction(&self) -> f64 {
        self.startup_seed_fraction
    }

    #[inline]
    pub fn temporary_onset_rate(&self) -> f64 {
        self.temporary_onset_rate_per_day
    }

    #[inline]
    pub fn temporary_recovery_rate(&self) -> f64 {
        self.temporary_recovery_rate_per_day
    }

    #[inline]
    pub fn chronic_onset_rate(&self) -> f64 {
        self.chronic_onset_rate_per_day
    }

    #[inline]
    pub fn chronic_recovery_rate(&self) -> f64 {
        self.chronic_recovery_rate_per_day
    }

    #[inline]
    pub fn chronic_probability(&self, age_days: i32) -> f64 {
        let age_days = age_days.max(0);
        if age_days <= 365 {
            self.chronic_probability_age_bands[0]
        } else if age_days <= 6570 {
            self.chronic_probability_age_bands[1]
        } else if age_days <= 23725 {
            self.chronic_probability_age_bands[2]
        } else {
            self.chronic_probability_age_bands[3]
        }
    }
}

// ---------------- 6) Drug parameter blocks (initiation, failure, restart) ----------------
#[derive(Debug)]
pub struct DrugParameters {
    pub initial_level: Vec<f64>,
    pub double_dose_multiplier: Vec<f64>,
    pub spectrum_breadth: Vec<f64>,
    pub half_life_days: Vec<f64>,
    pub toxicity_death_hazard_per_unit_level: Vec<f64>,
    pub toxicity_reservoir_half_life_days: Vec<f64>,
    pub microbiome_disruption_log_odds: Vec<f64>,
}

impl DrugParameters {
    fn from_map(map: &HashMap<String, f64>, num_drugs: usize) -> Self {
        let mut initial_level = Vec::with_capacity(num_drugs);
        let mut double_dose_multiplier = Vec::with_capacity(num_drugs);
        let mut spectrum_breadth = Vec::with_capacity(num_drugs);
        let mut half_life_days = Vec::with_capacity(num_drugs);
        let mut toxicity_death_hazard_per_unit_level = Vec::with_capacity(num_drugs);
        let mut toxicity_reservoir_half_life_days = Vec::with_capacity(num_drugs);
        let mut microbiome_disruption_log_odds = Vec::with_capacity(num_drugs);

        for &drug in DRUG_SHORT_NAMES.iter() {
            let prefix = format!("drug_{}", drug);
            let configured_initial_level =
                get_or_default(map, &format!("{}_initial_level", prefix), 10.0);
            // EQ-01 P2: the original team's construction-time check (upstream
            // 775ab76 src/config.rs:2052-2058).
            assert!(
                configured_initial_level.is_finite() && configured_initial_level > 0.0,
                "{prefix}_initial_level must be finite and > 0, got {configured_initial_level}"
            );
            initial_level.push(configured_initial_level);
            double_dose_multiplier.push(get_or_default(
                map,
                &format!("{}_double_dose_multiplier", prefix),
                2.0,
            ));
            spectrum_breadth.push(get_or_default(
                map,
                &format!("{}_spectrum_breadth", prefix),
                3.0,
            ));
            half_life_days.push(get_or_default(
                map,
                &format!("{}_half_life_days", prefix),
                0.25,
            ));
            let hazard = get_or_default(
                map,
                &format!("{}_toxicity_death_hazard_per_unit_level", prefix),
                get_or_default(
                    map,
                    "default_drug_toxicity_death_hazard_per_unit_level",
                    0.0,
                ),
            );
            toxicity_death_hazard_per_unit_level.push(hazard.max(0.0));
            let half_life = get_or_default(
                map,
                &format!("{}_toxicity_reservoir_half_life_days", prefix),
                get_or_default(map, "default_toxicity_reservoir_half_life_days", 1.5),
            );
            toxicity_reservoir_half_life_days.push(half_life.max(0.0));
            microbiome_disruption_log_odds.push(get_or_default(
                map,
                &format!("{}_microbiome_disruption_log_odds", prefix),
                get_or_default(map, "default_microbiome_disruption_log_odds", 0.0),
            ));
        }

        DrugParameters {
            initial_level,
            double_dose_multiplier,
            spectrum_breadth,
            half_life_days,
            toxicity_death_hazard_per_unit_level,
            toxicity_reservoir_half_life_days,
            microbiome_disruption_log_odds,
        }
    }

    #[inline]
    pub fn initial_level(&self, drug_idx: usize) -> f64 {
        self.initial_level[drug_idx]
    }

    #[inline]
    pub fn double_dose_multiplier(&self, drug_idx: usize) -> f64 {
        self.double_dose_multiplier[drug_idx]
    }

    #[inline]
    pub fn spectrum_breadth(&self, drug_idx: usize) -> f64 {
        self.spectrum_breadth[drug_idx]
    }

    #[inline]
    pub fn half_life_days(&self, drug_idx: usize) -> f64 {
        self.half_life_days[drug_idx]
    }

    #[inline]
    pub fn toxicity_death_hazard_per_unit_level(&self, drug_idx: usize) -> f64 {
        self.toxicity_death_hazard_per_unit_level[drug_idx]
    }

    #[inline]
    pub fn toxicity_reservoir_half_life_days(&self, drug_idx: usize) -> f64 {
        self.toxicity_reservoir_half_life_days[drug_idx]
    }

    #[inline]
    pub fn microbiome_disruption_log_odds(&self, drug_idx: usize) -> f64 {
        self.microbiome_disruption_log_odds[drug_idx]
    }
}

// ---------------- 7) Bacteria-level parameters & microbiome logic ----------------
#[derive(Debug)]
#[allow(dead_code)]
pub struct BacteriaParameters {
    pub acquisition_log_odds_baseline: Vec<f64>,
    pub log_odds_vaccinated: Vec<f64>,
    pub log_odds_microbiome_present: Vec<f64>,
    pub log_odds_hospital_acquired: Vec<f64>,
    pub microbiome_clearance_probability_per_day: Vec<f64>,
    pub initial_infection_level: Vec<f64>,
    pub base_bacteria_level_change: Vec<f64>,
    pub max_level: Vec<f64>,
    // Logistic model for symptom onset probability
    // P(symptoms) = 1 / (1 + exp(-log_odds)) where log_odds = base + level_effect
    pub symptom_onset_base_log_odds: Vec<f64>,
    pub symptom_onset_threshold_level: Vec<f64>,
    pub symptom_onset_delay_days: Vec<f64>,
    pub symptom_onset_log_odds_per_level_unit: Vec<f64>,
    pub mechanismless_resistance_reversion_rate: Vec<f64>,
    pub microbiome_vs_infection_log_odds: Vec<f64>,
    pub drug_cessation_probability: Vec<f64>,
    pub treatment_recognition_year: Vec<Option<f64>>,
    // ^^^^
    pub sepsis_baseline_log_odds: Vec<f64>,
    pub sepsis_log_odds_infection_level: Vec<f64>,
    pub sepsis_log_odds_infection_duration: Vec<f64>,
    pub infection_non_sepsis_mortality_log_odds: Vec<f64>,
    /// Additive log-odds adjustment to the *global* sepsis death probability for this organism.
    /// Positive = higher CFR given sepsis (e.g. N. meningitidis purpura fulminans).
    /// Negative = lower CFR given sepsis.  Default 0.0 (no adjustment).
    pub sepsis_death_log_odds_override: Vec<f64>,
    /// Per-bacteria community resistance dilution factor.
    /// Probability that a community-acquired infection (or microbiome acquisition) draws its
    /// resistance profile from the human circulating-strain pool rather than being wild-type.
    /// Lower values for environmental / waterborne organisms whose community reservoir is
    /// overwhelmingly susceptible; higher for endogenous flora (E. coli, S. aureus) whose
    /// community reservoir closely reflects recent human-to-human transmission.
    pub community_resistance_dilution_factor: Vec<f64>,
    /// Per-bacteria hospital cache prune percentage for mechanism-free profiles.
    /// Before sampling a hospital acquisition profile, this percentage of all-zero
    /// profiles is temporarily removed from the candidate pool.
    pub hospital_resistance_prune_susceptible_percent: Vec<f64>,
    /// Per-bacteria multiplier applied to mechanism reversion rates when the individual
    /// is NOT hospitalised.  Default 1.0 (no effect).  Set >> 1 for predominantly
    /// nosocomial organisms (e.g. MDR Acinetobacter, Stenotrophomonas, E. faecium)
    /// where hospital-adapted resistance mechanisms are biologically unstable outside
    /// the selective pressure of an acute-care environment and revert within days in
    /// community carriers in the absence of ongoing antibiotic pressure.
    pub community_mechanism_reversion_multiplier: Vec<f64>,
    /// Per-bacteria probability that a first-line treatment failure does NOT receive
    /// second-line ("rescue") therapy.  Default 0.0 (all failures receive second-line).
    /// When this fires the current (failed) drugs are stopped but no substitute is
    /// started, leaving the patient chronically infected.  The persistent infection
    /// contributes its mechanism_majority profile to the community mechanism cache
    /// over subsequent time-steps, building up the circulating resistant-strain pool.
    /// Calibrated primarily for *H. pylori*: bismuth quadruple therapy following
    /// clarithromycin-triple failure is often not prescribed or completed due to
    /// side-effects, cost, or loss to follow-up - the dominant driver of high community
    /// clarithromycin and metronidazole resistance without HGT or microbiome carriage.
    pub treatment_failure_no_second_line_probability: Vec<f64>,
}

impl BacteriaParameters {
    fn from_map(map: &HashMap<String, f64>, num_bacteria: usize) -> Self {
        let mut acquisition_log_odds_baseline = Vec::with_capacity(num_bacteria);
        let mut log_odds_vaccinated = Vec::with_capacity(num_bacteria);
        let mut log_odds_microbiome_present = Vec::with_capacity(num_bacteria);
        let mut log_odds_hospital_acquired = Vec::with_capacity(num_bacteria);
        let mut microbiome_clearance_probability_per_day = Vec::with_capacity(num_bacteria);
        let mut initial_infection_level = Vec::with_capacity(num_bacteria);
        let mut base_bacteria_level_change = Vec::with_capacity(num_bacteria);
        let mut max_level = Vec::with_capacity(num_bacteria);
        let mut symptom_onset_base_log_odds = Vec::with_capacity(num_bacteria);
        let mut symptom_onset_threshold_level = Vec::with_capacity(num_bacteria);
        let mut symptom_onset_delay_days = Vec::with_capacity(num_bacteria);
        let mut symptom_onset_log_odds_per_level_unit = Vec::with_capacity(num_bacteria);
        let mut mechanismless_resistance_reversion_rate = Vec::with_capacity(num_bacteria);
        let mut microbiome_vs_infection_log_odds = Vec::with_capacity(num_bacteria);
        let mut drug_cessation_probability = Vec::with_capacity(num_bacteria);
        let mut treatment_recognition_year = Vec::with_capacity(num_bacteria);
        let mut sepsis_baseline_log_odds = Vec::with_capacity(num_bacteria);
        let mut sepsis_log_odds_infection_level = Vec::with_capacity(num_bacteria);
        let mut sepsis_log_odds_infection_duration = Vec::with_capacity(num_bacteria);
        let mut infection_non_sepsis_mortality_log_odds = Vec::with_capacity(num_bacteria);
        let mut sepsis_death_log_odds_override = Vec::with_capacity(num_bacteria);
        let mut community_resistance_dilution_factor = Vec::with_capacity(num_bacteria);
        let mut hospital_resistance_prune_susceptible_percent = Vec::with_capacity(num_bacteria);
        let mut community_mechanism_reversion_multiplier = Vec::with_capacity(num_bacteria);
        let mut treatment_failure_no_second_line_probability = Vec::with_capacity(num_bacteria);

        for &bacteria in BACTERIA_LIST.iter() {
            let prefix = bacteria;
            acquisition_log_odds_baseline.push(get_or_default(
                map,
                &format!("{}_acquisition_log_odds_baseline", prefix),
                get_or_default(map, "acquisition_log_odds_baseline", -30.0),
            ));
            log_odds_vaccinated.push(get_or_default(
                map,
                &format!("{}_log_odds_vaccinated", prefix),
                get_or_default(map, "log_odds_vaccinated", 0.0),
            ));
            log_odds_microbiome_present.push(get_or_default(
                map,
                &format!("{}_log_odds_microbiome_present", prefix),
                get_or_default(map, "log_odds_microbiome_present", 0.0),
            ));
            log_odds_hospital_acquired.push(get_or_default(
                map,
                &format!("{}_log_odds_hospital_acquired", prefix),
                get_or_default(map, "log_odds_hospital_acquired", 0.0),
            ));
            microbiome_clearance_probability_per_day.push(get_or_default(
                map,
                &format!("{}_microbiome_clearance_probability_per_day", prefix),
                get_or_default(
                    map,
                    "default_microbiome_clearance_probability_per_day",
                    0.075,
                ),
            ));
            initial_infection_level.push(get_or_default(
                map,
                &format!("{}_initial_infection_level", prefix),
                0.01,
            ));
            base_bacteria_level_change.push(get_or_default(
                map,
                &format!("{}_base_bacteria_level_change", prefix),
                0.5,
            ));
            max_level.push(get_or_default(map, &format!("{}_max_level", prefix), 5.0));
            // Symptom onset logistic parameters
            // Default base log-odds: log(0.15/0.85) =  -1.73 (equivalent to 15% daily probability)
            symptom_onset_base_log_odds.push(get_or_default(
                map,
                &format!("{}_symptom_onset_base_log_odds", prefix),
                -1.73,
            ));
            symptom_onset_threshold_level.push(get_or_default(
                map,
                &format!("{}_symptom_onset_threshold_level", prefix),
                0.5,
            ));
            symptom_onset_delay_days.push(get_or_default(
                map,
                &format!("{}_symptom_onset_delay_days", prefix),
                1.0,
            ));
            // Log-odds increase per unit of bacteria level above threshold
            symptom_onset_log_odds_per_level_unit.push(get_or_default(
                map,
                &format!("{}_symptom_onset_log_odds_per_level_unit", prefix),
                0.5, // Each unit above threshold adds 0.5 log-odds (~1.6x odds multiplier)
            ));
            mechanismless_resistance_reversion_rate.push(get_or_default(
                map,
                &format!("{}_mechanismless_resistance_reversion_rate", prefix),
                get_or_default(map, "mechanismless_resistance_reversion_rate", 0.0004),
            ));
            microbiome_vs_infection_log_odds.push(get_or_default(
                map,
                &format!("{}_log_odds_microbiome_vs_infection", prefix),
                get_or_default(map, "log_odds_microbiome_vs_infection", 3.0),
            ));
            let cessation_key = format!("{}_drug_cessation_probability", prefix.to_lowercase());
            let default_cessation = get_or_default(map, "random_drug_cessation_probability", 0.001);
            drug_cessation_probability.push(get_or_default(map, &cessation_key, default_cessation));
            let recognition_key = format!("{}_treatment_recognition_year", prefix);
            treatment_recognition_year.push(get_optional_declared(
                map,
                &recognition_key,
                "optional_calendar_year",
            ));
            sepsis_baseline_log_odds.push(get_or_default(
                map,
                &format!("{}_sepsis_baseline_log_odds", prefix),
                get_or_default(map, "sepsis_baseline_log_odds", -13.0), // Global fallback when no organism-specific intercept exists.
            ));
            sepsis_log_odds_infection_level.push(get_or_default(
                map,
                &format!("{}_log_odds_sepsis_infection_level", prefix),
                get_or_default(map, "log_odds_sepsis_infection_level", 0.1),
            ));
            sepsis_log_odds_infection_duration.push(get_or_default(
                map,
                &format!("{}_log_odds_sepsis_infection_duration", prefix),
                get_or_default(map, "log_odds_sepsis_infection_duration", 0.01),
            ));
            infection_non_sepsis_mortality_log_odds.push(get_or_default(
                map,
                &format!("{}_non_sepsis_infection_death_log_odds", prefix),
                0.0,
            ));
            sepsis_death_log_odds_override.push(get_or_default(
                map,
                &format!("{}_sepsis_death_log_odds_override", prefix),
                0.0,
            ));
            community_resistance_dilution_factor.push(get_or_default(
                map,
                &format!("{}_community_human_reservoir_profile_probability", prefix),
                get_or_default(map, "community_human_reservoir_profile_probability", 0.30),
            ));
            hospital_resistance_prune_susceptible_percent.push(get_or_default(
                map,
                &format!("{}_hospital_resistance_prune_susceptible_percent", prefix),
                get_or_default(map, "hospital_resistance_prune_susceptible_percent", 0.0),
            ));
            community_mechanism_reversion_multiplier.push(get_or_default(
                map,
                &format!("{}_community_mechanism_reversion_multiplier", prefix),
                get_or_default(map, "community_mechanism_reversion_multiplier", 1.0),
            ));
            treatment_failure_no_second_line_probability.push(get_or_default(
                map,
                &format!("{}_treatment_failure_no_second_line_probability", prefix),
                0.0,
            ));
        }

        BacteriaParameters {
            acquisition_log_odds_baseline,
            log_odds_vaccinated,
            log_odds_microbiome_present,
            log_odds_hospital_acquired,
            microbiome_clearance_probability_per_day,
            initial_infection_level,
            base_bacteria_level_change,
            max_level,
            symptom_onset_base_log_odds,
            symptom_onset_threshold_level,
            symptom_onset_delay_days,
            symptom_onset_log_odds_per_level_unit,
            mechanismless_resistance_reversion_rate,
            microbiome_vs_infection_log_odds,
            drug_cessation_probability,
            treatment_recognition_year,
            sepsis_baseline_log_odds,
            sepsis_log_odds_infection_level,
            sepsis_log_odds_infection_duration,
            infection_non_sepsis_mortality_log_odds,
            sepsis_death_log_odds_override,
            community_resistance_dilution_factor,
            hospital_resistance_prune_susceptible_percent,
            community_mechanism_reversion_multiplier,
            treatment_failure_no_second_line_probability,
        }
    }

    #[inline]
    #[allow(dead_code)]
    pub fn base_level_change(&self, bacteria_idx: usize) -> f64 {
        self.base_bacteria_level_change[bacteria_idx]
    }

    #[inline]
    pub fn sepsis_baseline_log_odds(&self, bacteria_idx: usize) -> f64 {
        self.sepsis_baseline_log_odds[bacteria_idx]
    }

    #[inline]
    pub fn sepsis_log_odds_infection_level(&self, bacteria_idx: usize) -> f64 {
        self.sepsis_log_odds_infection_level[bacteria_idx]
    }

    #[inline]
    pub fn sepsis_log_odds_infection_duration(&self, bacteria_idx: usize) -> f64 {
        self.sepsis_log_odds_infection_duration[bacteria_idx]
    }

    #[inline]
    pub fn infection_non_sepsis_mortality_log_odds(&self, bacteria_idx: usize) -> f64 {
        self.infection_non_sepsis_mortality_log_odds[bacteria_idx]
    }

    #[inline]
    pub fn sepsis_death_log_odds_override(&self, bacteria_idx: usize) -> f64 {
        self.sepsis_death_log_odds_override[bacteria_idx]
    }

    #[inline]
    pub fn microbiome_vs_infection_log_odds(&self, bacteria_idx: usize) -> f64 {
        self.microbiome_vs_infection_log_odds[bacteria_idx]
    }

    #[inline]
    pub fn treatment_recognition_year(&self, bacteria_idx: usize) -> Option<f64> {
        self.treatment_recognition_year[bacteria_idx]
    }

    #[inline]
    pub fn microbiome_clearance_probability_per_day(&self, bacteria_idx: usize) -> f64 {
        self.microbiome_clearance_probability_per_day[bacteria_idx]
    }

    #[inline]
    pub fn initial_infection_level(&self, bacteria_idx: usize) -> f64 {
        self.initial_infection_level[bacteria_idx]
    }

    #[inline]
    pub fn max_level(&self, bacteria_idx: usize) -> f64 {
        self.max_level[bacteria_idx]
    }

    #[inline]
    pub fn symptom_onset_base_log_odds(&self, bacteria_idx: usize) -> f64 {
        self.symptom_onset_base_log_odds[bacteria_idx]
    }

    #[inline]
    pub fn symptom_onset_threshold_level(&self, bacteria_idx: usize) -> f64 {
        self.symptom_onset_threshold_level[bacteria_idx]
    }

    #[inline]
    pub fn mechanismless_resistance_reversion_rate(&self, bacteria_idx: usize) -> f64 {
        self.mechanismless_resistance_reversion_rate[bacteria_idx]
    }

    #[inline]
    pub fn symptom_onset_delay_days(&self, bacteria_idx: usize) -> f64 {
        self.symptom_onset_delay_days[bacteria_idx]
    }

    #[inline]
    pub fn symptom_onset_log_odds_per_level_unit(&self, bacteria_idx: usize) -> f64 {
        self.symptom_onset_log_odds_per_level_unit[bacteria_idx]
    }

    #[inline]
    pub fn community_mechanism_reversion_multiplier(&self, bacteria_idx: usize) -> f64 {
        self.community_mechanism_reversion_multiplier[bacteria_idx]
    }
}

// ---------------- 8) Clearance, acquisition, and age tables ----------------
// immune_clearance
// ClearanceParameters encodes immune-mediated clearance of active infections.
// Logistic model: P(clearance) = 1 / (1 + exp(-log_odds))
// log_odds = base + bacteria_effect + age_effect + immuno_effect + level_effect
#[derive(Debug)]
pub struct ClearanceParameters {
    _base_delay_days: f64,
    // Logistic model parameters
    base_clearance_log_odds: f64,
    _per_bacteria_delay_days: Vec<Option<f64>>,
    per_bacteria_log_odds_adjustment: Vec<f64>,
    age_log_odds_adjustments: [f64; AGE_BUCKET_COUNT],
    immunodeficient_log_odds_adjustment: f64,
    level_log_odds_per_unit: f64, // negative: higher level -> lower clearance
}

impl ClearanceParameters {
    fn from_map(map: &HashMap<String, f64>, num_bacteria: usize) -> Self {
        // Base post-infection delay before clearance can occur
        let base_delay_days = get_or_default(map, "default_clearance_delay_days", 3.0);
        // Logistic model: base log-odds for clearance probability
        // Default: log(0.015/0.985) =  -4.2 (equivalent to 1.5% daily clearance)
        let base_clearance_log_odds = get_or_default(map, "default_clearance_base_log_odds", -4.2);

        // Age-specific log-odds adjustments (additive in log-odds space)
        let mut age_log_odds_adjustments = [0.0; AGE_BUCKET_COUNT];
        for (idx, category) in AGE_BUCKETS.iter().enumerate() {
            let key = format!("clearance_age_log_odds_{}", category.label());
            age_log_odds_adjustments[idx] = get_or_default(map, &key, 0.0);
        }

        let mut per_bacteria_delay_days = Vec::with_capacity(num_bacteria);
        let mut per_bacteria_log_odds_adjustment = Vec::with_capacity(num_bacteria);
        for &bacteria in BACTERIA_LIST.iter() {
            per_bacteria_delay_days.push(get_optional_declared(
                map,
                &format!("{}_clearance_delay_days", bacteria),
                "optional_days_f64",
            ));
            // Bacteria-specific log-odds adjustment (additive)
            per_bacteria_log_odds_adjustment.push(get_or_default(
                map,
                &format!("{}_clearance_log_odds_adjustment", bacteria),
                0.0,
            ));
        }

        // Immunodeficiency effect: negative log-odds adjustment (harder to clear)
        // Default: log(0.5) =  -0.69, equivalent to 50% multiplier
        let immunodeficient_log_odds_adjustment =
            get_or_default(map, "clearance_immunodeficient_log_odds", -0.69);
        // Level effect: higher bacteria level -> harder to clear (negative coefficient)
        let level_log_odds_per_unit =
            get_or_default(map, "clearance_level_log_odds_per_unit", -0.3);

        ClearanceParameters {
            _base_delay_days: base_delay_days,
            base_clearance_log_odds,
            _per_bacteria_delay_days: per_bacteria_delay_days,
            per_bacteria_log_odds_adjustment: per_bacteria_log_odds_adjustment,
            age_log_odds_adjustments,
            immunodeficient_log_odds_adjustment,
            level_log_odds_per_unit,
        }
    }

    #[inline]
    #[allow(dead_code)]
    pub fn delay_days(&self, bacteria_idx: usize) -> f64 {
        self._per_bacteria_delay_days[bacteria_idx]
            .unwrap_or(self._base_delay_days)
            .max(0.0)
    }

    #[inline]
    #[allow(dead_code)]
    pub fn base_log_odds(&self) -> f64 {
        self.base_clearance_log_odds
    }

    #[inline]
    pub fn bacteria_log_odds_adjustment(&self, bacteria_idx: usize) -> f64 {
        self.per_bacteria_log_odds_adjustment[bacteria_idx]
    }

    #[inline]
    pub fn age_log_odds_adjustment(&self, age_days: i32) -> f64 {
        let idx = AgeCategoryParameters::age_category_index(age_days)
            .min(self.age_log_odds_adjustments.len() - 1);
        self.age_log_odds_adjustments[idx]
    }

    #[inline]
    #[allow(dead_code)]
    pub fn immunodeficient_log_odds_adjustment(&self) -> f64 {
        self.immunodeficient_log_odds_adjustment
    }

    #[inline]
    pub fn level_log_odds_effect(&self, level: f64) -> f64 {
        // Higher level -> more negative log-odds (harder to clear)
        level.max(0.0) * self.level_log_odds_per_unit
    }

    #[inline]
    pub fn hazard_for(
        &self,
        bacteria_idx: usize,
        age_days: i32,
        is_immunodeficient: bool,
        level: f64,
        duration_days: u32,
    ) -> f64 {
        // Logistic model: P(clearance) = 1 / (1 + exp(-log_odds))
        // log_odds = base + bacteria + age + immuno + level
        let mut log_odds = self.base_clearance_log_odds;
        log_odds += self.bacteria_log_odds_adjustment(bacteria_idx);
        log_odds += self.age_log_odds_adjustment(age_days);

        if is_immunodeficient {
            log_odds += self.immunodeficient_log_odds_adjustment;
        }

        log_odds += self.level_log_odds_effect(level);

        // --- immune_clearance ---
        // Basic innate immunity is the baseline.
        // As infection persists, adaptive immunity recruits (T-cells, antibodies),
        // increasing the clearance log-odds linearly over time, which creates a sigmoidal
        // rise in clearance probability.
        let adaptive_recruit_slope = 0.25;
        log_odds += (duration_days as f64) * adaptive_recruit_slope;

        // Logistic transformation
        1.0 / (1.0 + (-log_odds).exp())
    }
}

#[derive(Debug)]
#[allow(dead_code)]
pub struct DrugBacteriaMatrix {
    pub potency_when_no_r: Vec<f64>,
    pub initiation_multiplier: Vec<f64>,
    /// Time-varying overrides for initiation_multiplier, keyed by flat matrix index.
    /// Each entry is a list of (cutoff_year, multiplier) sorted ascending by cutoff_year.
    /// Semantics: if simulation_year < cutoff_year for the first matching entry, that
    /// multiplier is used instead of the base.  Populated from config keys of the form
    /// `drug_{drug}_for_bacteria_{bacteria}_initiation_multiplier_before_{YYYY}`.
    initiation_multiplier_era_overrides: HashMap<usize, Vec<(f64, f64)>>,
    pub mic_lt2_threshold: Vec<f64>,
    num_bacteria: usize,
    num_drugs: usize,
}

impl DrugBacteriaMatrix {
    fn from_map(map: &HashMap<String, f64>, num_bacteria: usize, num_drugs: usize) -> Self {
        let mut potency_when_no_r = Vec::with_capacity(num_bacteria * num_drugs);
        let mut initiation_multiplier = Vec::with_capacity(num_bacteria * num_drugs);
        let mut mic_lt2_threshold = Vec::with_capacity(num_bacteria * num_drugs);

        for &bacteria in BACTERIA_LIST.iter() {
            for &drug in DRUG_SHORT_NAMES.iter() {
                // Bacteria names now use underscores consistently
                let key_prefix = format!("drug_{}_for_bacteria_{}", drug, bacteria);
                // Simulation-facing potency is normalized to [0.0, 1.0]. A small number of
                // reviewed raw values exceed 1.0 to preserve their explicit calibration input.
                let potency =
                    get_or_default(map, &format!("{}_potency_when_no_r", key_prefix), 0.1)
                        .clamp(0.0, 1.0);
                potency_when_no_r.push(potency);
                initiation_multiplier.push(get_or_default(
                    map,
                    &format!("{}_initiation_multiplier", key_prefix),
                    1.0,
                ));
                let threshold = 2.0 * potency - 1.0;
                mic_lt2_threshold.push(threshold);
            }
        }

        // Parse time-varying era overrides: keys of the form
        //   drug_{drug}_for_bacteria_{bacteria}_initiation_multiplier_before_{YYYY}
        // Each such key replaces the base multiplier for all simulation years before YYYY.
        let era_suffix = "_initiation_multiplier_before_";
        let mut era_overrides: HashMap<usize, Vec<(f64, f64)>> = HashMap::new();
        for (key, &value) in map.iter() {
            if let Some(pos) = key.find(era_suffix) {
                let prefix = &key[..pos];
                let year_str = &key[pos + era_suffix.len()..];
                if let Ok(cutoff_year) = year_str.parse::<f64>() {
                    // prefix is "drug_{drug}_for_bacteria_{bacteria}"
                    if let Some(rest) = prefix.strip_prefix("drug_") {
                        if let Some(for_pos) = rest.find("_for_bacteria_") {
                            let drug_name = &rest[..for_pos];
                            let bacteria_name = &rest[for_pos + "_for_bacteria_".len()..];
                            if let (Some(drug_idx), Some(bacteria_idx)) = (
                                DRUG_SHORT_NAMES.iter().position(|&d| d == drug_name),
                                BACTERIA_LIST.iter().position(|&b| b == bacteria_name),
                            ) {
                                let flat_idx = bacteria_idx * num_drugs + drug_idx;
                                record_pattern_parameter(
                                    key,
                                    value,
                                    "drug_bacteria_initiation_multiplier_before_year",
                                );
                                era_overrides
                                    .entry(flat_idx)
                                    .or_default()
                                    .push((cutoff_year, value));
                            }
                        }
                    }
                }
            }
        }
        // Sort each list ascending by cutoff_year so earliest applicable cutoff is found first
        for entries in era_overrides.values_mut() {
            entries.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        }

        DrugBacteriaMatrix {
            potency_when_no_r,
            initiation_multiplier,
            initiation_multiplier_era_overrides: era_overrides,
            mic_lt2_threshold,
            num_bacteria,
            num_drugs,
        }
    }

    #[inline]
    fn index(&self, bacteria_idx: usize, drug_idx: usize) -> usize {
        bacteria_idx * self.num_drugs + drug_idx
    }

    #[inline]
    pub fn potency(&self, bacteria_idx: usize, drug_idx: usize) -> f64 {
        let idx = self.index(bacteria_idx, drug_idx);
        self.potency_when_no_r[idx]
    }

    #[inline]
    pub fn initiation_multiplier(&self, bacteria_idx: usize, drug_idx: usize) -> f64 {
        self.initiation_multiplier[self.index(bacteria_idx, drug_idx)]
    }

    /// Returns the initiation multiplier appropriate for the given simulation year.
    /// If `_before_YYYY` era overrides exist for this (bacteria, drug) pair, the
    /// smallest cutoff year that is still > `simulation_year` wins; otherwise the
    /// base multiplier is returned.
    pub fn initiation_multiplier_at_year(
        &self,
        bacteria_idx: usize,
        drug_idx: usize,
        simulation_year: f64,
    ) -> f64 {
        let idx = self.index(bacteria_idx, drug_idx);
        if let Some(overrides) = self.initiation_multiplier_era_overrides.get(&idx) {
            // Entries are sorted ascending by cutoff_year; the first entry whose
            // cutoff_year > simulation_year is the tightest applicable constraint.
            for &(cutoff_year, multiplier) in overrides.iter() {
                if simulation_year < cutoff_year {
                    return multiplier;
                }
            }
        }
        self.initiation_multiplier[idx]
    }

    /// Sorted time-varying overrides used by compiled engines. The returned
    /// slice has the same first-cutoff-greater-than-year semantics as
    /// [`Self::initiation_multiplier_at_year`].
    #[inline]
    pub fn initiation_multiplier_era_overrides(
        &self,
        bacteria_idx: usize,
        drug_idx: usize,
    ) -> &[(f64, f64)] {
        let idx = self.index(bacteria_idx, drug_idx);
        self.initiation_multiplier_era_overrides
            .get(&idx)
            .map_or(&[], Vec::as_slice)
    }

    #[inline]
    #[allow(dead_code)]
    pub fn mic_lt2_threshold(&self, bacteria_idx: usize, drug_idx: usize) -> f64 {
        self.mic_lt2_threshold[self.index(bacteria_idx, drug_idx)]
    }
}

#[derive(Debug)]
pub struct RegionBacteriaAcquisition {
    values: Vec<f64>,
    num_bacteria: usize,
}

impl RegionBacteriaAcquisition {
    fn from_map(map: &HashMap<String, f64>, num_bacteria: usize) -> Self {
        let mut values = Vec::with_capacity(REGION_NAMES.len() * num_bacteria);

        for &region in REGION_NAMES
            .iter()
            .chain(std::iter::once(&HOME_REGION_NAME))
        {
            for &bacteria in BACTERIA_LIST.iter() {
                let key = format!("{}_{}_acquisition_log_odds", region, bacteria);
                let default_key = format!("{}_acquisition_log_odds_default", region);
                let val = get_optional_declared(map, &key, "fallback_region_acquisition_default")
                    .unwrap_or_else(|| get_or_default(map, &default_key, 0.0));
                values.push(val);
            }
        }

        RegionBacteriaAcquisition {
            values,
            num_bacteria,
        }
    }

    fn region_index(region: Region) -> usize {
        match region {
            Region::NorthAmerica => 0,
            Region::SouthAmerica => 1,
            Region::Africa => 2,
            Region::Asia => 3,
            Region::Europe => 4,
            Region::Oceania => 5,
            Region::Home => 6,
        }
    }

    #[inline]
    fn index(region_idx: usize, bacteria_idx: usize, num_bacteria: usize) -> usize {
        region_idx * num_bacteria + bacteria_idx
    }

    #[inline]
    pub fn acquisition_log_odds(&self, region: Region, bacteria_idx: usize) -> f64 {
        let idx = Self::index(Self::region_index(region), bacteria_idx, self.num_bacteria);
        self.values[idx]
    }
}

#[derive(Debug)]
#[allow(dead_code)]
pub struct AgeTables {
    pub bacteria_age_log_odds: Vec<f64>,
    pub region_age_log_odds: Vec<f64>,
    pub default_age_log_odds: Vec<f64>,
    num_bacteria: usize,
}

impl AgeTables {
    fn from_map(map: &HashMap<String, f64>, num_bacteria: usize) -> Self {
        let mut bacteria_age_log_odds = Vec::with_capacity(num_bacteria * AGE_BUCKETS.len());
        let mut region_age_log_odds =
            Vec::with_capacity((REGION_NAMES.len() + 1) * AGE_BUCKETS.len());
        let mut default_age_log_odds = Vec::with_capacity(AGE_BUCKETS.len());

        for &bacteria in BACTERIA_LIST.iter() {
            for &category in AGE_BUCKETS.iter() {
                let age_slug = category.bucket_slug();
                let key = format!("{}_log_odds_{}", bacteria, age_slug);
                let default_key = format!("default_log_odds_{}", age_slug);
                let value =
                    get_optional_declared(map, &key, "fallback_default_age_log_odds_bucket_slug")
                        .unwrap_or_else(|| get_or_default(map, &default_key, 0.0));
                bacteria_age_log_odds.push(value);
            }
        }

        for &region in REGION_NAMES
            .iter()
            .chain(std::iter::once(&HOME_REGION_NAME))
        {
            for &category in AGE_BUCKETS.iter() {
                let age_slug = category.bucket_slug();
                let key = format!("{}_log_odds_{}", region, age_slug);
                region_age_log_odds.push(get_or_default(map, &key, 0.0));
            }
        }

        for &category in AGE_BUCKETS.iter() {
            default_age_log_odds.push(get_or_default(
                map,
                &format!("default_log_odds_{}", category.bucket_slug()),
                0.0,
            ));
        }

        AgeTables {
            bacteria_age_log_odds,
            region_age_log_odds,
            default_age_log_odds,
            num_bacteria,
        }
    }

    #[inline]
    #[allow(dead_code)]
    pub fn bacteria_age_log_odds(&self, bacteria_idx: usize, age_bucket: usize) -> f64 {
        self.bacteria_age_log_odds[bacteria_idx * AGE_BUCKETS.len() + age_bucket]
    }

    #[inline]
    #[allow(dead_code)]
    pub fn region_age_log_odds(&self, region_idx: usize, age_bucket: usize) -> f64 {
        self.region_age_log_odds[region_idx * AGE_BUCKETS.len() + age_bucket]
    }

    #[inline]
    #[allow(dead_code)]
    pub fn default_log_odds(&self, age_bucket: usize) -> f64 {
        self.default_age_log_odds[age_bucket]
    }
}

#[derive(Debug)]
#[allow(dead_code)]
pub struct AgeCategoryParameters {
    bacteria_age_log_odds: Vec<f64>,
    region_age_log_odds: Vec<f64>,
    bacteria_region_age_log_odds: Vec<f64>,
    default_age_log_odds: [f64; AGE_BUCKET_COUNT],
    num_bacteria: usize,
}

impl AgeCategoryParameters {
    const AGE_CATEGORY_COUNT: usize = AGE_BUCKET_COUNT;

    fn from_map(map: &HashMap<String, f64>, num_bacteria: usize) -> Self {
        let age_count = Self::AGE_CATEGORY_COUNT;

        let mut default_age_log_odds = [0.0; AGE_BUCKET_COUNT];
        for (idx, category) in AGE_BUCKETS.iter().enumerate() {
            default_age_log_odds[idx] =
                get_or_default(map, &format!("default_log_odds_{}", category.label()), 0.0);
        }

        let mut bacteria_age_log_odds = Vec::with_capacity(num_bacteria * age_count);
        for &bacteria in BACTERIA_LIST.iter() {
            for (age_idx, category) in AGE_BUCKETS.iter().enumerate() {
                let key = format!("{}_log_odds_{}", bacteria, category.label());
                let value = get_or_derived_declared(
                    map,
                    &key,
                    default_age_log_odds[age_idx],
                    "fallback_default_age_log_odds_label",
                );
                bacteria_age_log_odds.push(value);
            }
        }

        let mut region_age_log_odds =
            Vec::with_capacity(RegionParameters::REGION_COUNT * age_count);
        for region in REGION_VARIANTS.iter() {
            let region_key = region.to_string();
            for category in AGE_BUCKETS.iter() {
                region_age_log_odds.push(get_or_default(
                    map,
                    &format!("{}_log_odds_{}", region_key, category.label()),
                    0.0,
                ));
            }
        }

        let mut bacteria_region_age_log_odds =
            Vec::with_capacity(RegionParameters::REGION_COUNT * num_bacteria * age_count);
        for region in REGION_VARIANTS.iter() {
            let region_key = region.to_string();
            let region_idx = RegionParameters::region_index(*region);
            for (_bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
                for (age_idx, category) in AGE_BUCKETS.iter().enumerate() {
                    let fallback = region_age_log_odds[region_idx * age_count + age_idx];
                    let key = format!("{}_{}_log_odds_{}", bacteria, region_key, category.label());
                    let value = get_or_derived_declared(
                        map,
                        &key,
                        fallback,
                        "fallback_region_age_log_odds",
                    );
                    bacteria_region_age_log_odds.push(value);
                }
            }
        }

        AgeCategoryParameters {
            bacteria_age_log_odds,
            region_age_log_odds,
            bacteria_region_age_log_odds,
            default_age_log_odds,
            num_bacteria,
        }
    }

    #[inline]
    fn age_count() -> usize {
        Self::AGE_CATEGORY_COUNT
    }

    #[inline]
    pub fn age_category_index(age_days: i32) -> usize {
        match AgeCategory::from_age_days(age_days) {
            AgeCategory::Prenatal => 0,
            category => category.order(),
        }
    }

    #[inline]
    #[allow(dead_code)]
    pub fn age_category_name(age_idx: usize) -> &'static str {
        AGE_BUCKETS[age_idx].label()
    }

    #[inline]
    #[allow(dead_code)]
    pub fn default_log_odds(&self, age_idx: usize) -> f64 {
        self.default_age_log_odds[age_idx]
    }

    #[inline]
    pub fn bacteria_age_log_odds(&self, bacteria_idx: usize, age_idx: usize) -> f64 {
        self.bacteria_age_log_odds[bacteria_idx * Self::age_count() + age_idx]
    }

    #[inline]
    #[allow(dead_code)]
    pub fn region_age_log_odds(&self, region: Region, age_idx: usize) -> f64 {
        let region_idx = RegionParameters::region_index(region);
        self.region_age_log_odds[region_idx * Self::age_count() + age_idx]
    }

    #[inline]
    pub fn bacteria_region_age_log_odds(
        &self,
        region: Region,
        bacteria_idx: usize,
        age_idx: usize,
    ) -> f64 {
        let region_idx = RegionParameters::region_index(region);
        let age_count = Self::age_count();
        let idx = (region_idx * self.num_bacteria + bacteria_idx) * age_count + age_idx;
        self.bacteria_region_age_log_odds[idx]
    }
}

/// Donor-major table of configured probabilities. The diagonal and absent entries are zero.
#[derive(Debug)]
pub struct HgtMatrix {
    values: Vec<f64>,
    num_bacteria: usize,
}

impl HgtMatrix {
    fn from_map(map: &HashMap<String, f64>, num_bacteria: usize) -> Self {
        let mut values = Vec::with_capacity(num_bacteria * num_bacteria);
        for &donor in BACTERIA_LIST.iter() {
            for &recipient in BACTERIA_LIST.iter() {
                if donor == recipient {
                    values.push(0.0);
                    continue;
                }
                let key = format!("hgt_prob_{}_to_{}", donor, recipient);
                values.push(get_or_default(map, &key, 0.0));
            }
        }

        HgtMatrix {
            values,
            num_bacteria,
        }
    }

    #[inline]
    pub fn probability(&self, donor_idx: usize, recipient_idx: usize) -> f64 {
        self.values[donor_idx * self.num_bacteria + recipient_idx]
    }
}

#[derive(Debug)]
pub struct ResistanceMechanismParameters {
    /// Per-mechanism per-drug-class enhancement multipliers.
    /// Indexed as [mechanism_idx * DrugClass::NUM_CLASSES + drug_class_idx].
    /// Represents how much resistance a given mechanism confers against each drug class.
    pub enhancement_multiplier: Vec<f64>,
    pub reversion_rate: Vec<f64>,
}

impl ResistanceMechanismParameters {
    fn from_map(map: &HashMap<String, f64>) -> Self {
        use crate::simulation::population::DrugClass;

        let num_mechanisms = ResistanceMechanism::all().len();
        let num_classes = DrugClass::NUM_CLASSES;
        let mut enhancement_multiplier = vec![0.0; num_mechanisms * num_classes];
        let mut reversion_rate = Vec::with_capacity(num_mechanisms);

        for (mech_idx, mechanism) in ResistanceMechanism::all().iter().enumerate() {
            let name = mechanism.as_str();

            // Load the legacy single-value as fallback default
            let legacy_value = get_or_default(
                map,
                &format!("resistance_mechanism_{}_enhancement_multiplier", name),
                0.0,
            );

            // For each drug class, look for a class-specific key first, fall back to legacy
            for drug_class in DrugClass::all() {
                let class_key = format!(
                    "resistance_mechanism_{}_enhancement_{}",
                    name,
                    drug_class.as_str()
                );
                let value = get_or_derived_declared(
                    map,
                    &class_key,
                    legacy_value,
                    "fallback_legacy_mechanism_enhancement",
                );
                enhancement_multiplier[mech_idx * num_classes + drug_class.index()] = value;
            }

            reversion_rate.push(get_or_default(
                map,
                &format!("resistance_mechanism_{}_reversion_rate", name),
                0.0001,
            ));
        }

        ResistanceMechanismParameters {
            enhancement_multiplier,
            reversion_rate,
        }
    }

    /// Get the enhancement multiplier for a specific mechanism against a specific drug class
    #[inline]
    pub fn enhancement_multiplier(&self, mechanism_idx: usize, drug_class_idx: usize) -> f64 {
        self.enhancement_multiplier
            [mechanism_idx * crate::simulation::population::DrugClass::NUM_CLASSES + drug_class_idx]
    }

    #[inline]
    pub fn reversion_rate(&self, mechanism_idx: usize) -> f64 {
        self.reversion_rate[mechanism_idx]
    }
}

#[derive(Debug)]
pub struct BacteriaMechanismEmergenceRates {
    values: Vec<f64>,
    num_mechanisms: usize,
}

impl BacteriaMechanismEmergenceRates {
    fn from_map(map: &HashMap<String, f64>, num_bacteria: usize) -> Self {
        let mechanisms = ResistanceMechanism::all();
        let num_mechanisms = mechanisms.len();
        let mut values = Vec::with_capacity(num_bacteria * num_mechanisms);

        for &bacteria in BACTERIA_LIST.iter() {
            for mechanism in mechanisms {
                let key = format!(
                    "bacteria_{}_mechanism_{}_emergence_rate",
                    bacteria,
                    mechanism.as_str()
                );
                values.push(get_or_default(map, &key, 0.0));
            }
        }

        Self {
            values,
            num_mechanisms,
        }
    }

    #[inline]
    pub fn rate(&self, bacteria_idx: usize, mechanism_idx: usize) -> f64 {
        let offset = bacteria_idx * self.num_mechanisms + mechanism_idx;
        self.values[offset]
    }
}

/// Executable status for one bacterium-mechanism pair.
///
/// A zero emergence rate is not itself a host exclusion: transferable mechanisms can still
/// arrive by HGT, while non-transferable mechanisms can be inherited in an already-circulating
/// profile or assigned by an explicit exogenous rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BacteriumMechanismStatus {
    ExcludedHost,
    EligibleNoDeNovo,
    HgtOnly,
    DeNovo,
}

impl BacteriumMechanismStatus {
    #[inline]
    pub const fn host_is_eligible(self) -> bool {
        !matches!(self, Self::ExcludedHost)
    }

    #[inline]
    pub const fn allows_de_novo(self) -> bool {
        matches!(self, Self::DeNovo)
    }
}

/// Typed bacterium-mechanism status matrix shared by every mechanism pathway.
#[derive(Debug)]
pub struct BacteriaMechanismStatuses {
    values: Vec<BacteriumMechanismStatus>,
    host_eligible_masks: Vec<u64>,
    de_novo_masks: Vec<u64>,
    hgt_recipient_masks: Vec<u64>,
    num_mechanisms: usize,
}

impl BacteriaMechanismStatuses {
    fn from_emergence(emergence: &BacteriaMechanismEmergenceRates) -> Self {
        let mechanisms = ResistanceMechanism::all();
        let num_mechanisms = mechanisms.len();
        assert!(
            num_mechanisms <= 64,
            "bacterium-mechanism status masks require at most 64 mechanisms"
        );

        let mut values = Vec::with_capacity(BACTERIA_LIST.len() * num_mechanisms);
        let mut host_eligible_masks = vec![0u64; BACTERIA_LIST.len()];
        let mut de_novo_masks = vec![0u64; BACTERIA_LIST.len()];
        let mut hgt_recipient_masks = vec![0u64; BACTERIA_LIST.len()];

        for bacteria_idx in 0..BACTERIA_LIST.len() {
            for (mechanism_idx, &mechanism) in mechanisms.iter().enumerate() {
                let host_is_eligible =
                    bacterium_mechanism_host_is_eligible(bacteria_idx, mechanism);
                let status = if !host_is_eligible {
                    BacteriumMechanismStatus::ExcludedHost
                } else if emergence.rate(bacteria_idx, mechanism_idx) > 0.0 {
                    BacteriumMechanismStatus::DeNovo
                } else if mechanism_is_hgt_transferable(mechanism) {
                    BacteriumMechanismStatus::HgtOnly
                } else {
                    BacteriumMechanismStatus::EligibleNoDeNovo
                };

                let bit = 1u64 << mechanism_idx;
                if status.host_is_eligible() {
                    host_eligible_masks[bacteria_idx] |= bit;
                }
                if status.allows_de_novo() {
                    de_novo_masks[bacteria_idx] |= bit;
                }
                if status.host_is_eligible() && mechanism_is_hgt_transferable(mechanism) {
                    hgt_recipient_masks[bacteria_idx] |= bit;
                }
                values.push(status);
            }
        }

        Self {
            values,
            host_eligible_masks,
            de_novo_masks,
            hgt_recipient_masks,
            num_mechanisms,
        }
    }

    #[inline]
    pub fn status(&self, bacteria_idx: usize, mechanism_idx: usize) -> BacteriumMechanismStatus {
        self.values[bacteria_idx * self.num_mechanisms + mechanism_idx]
    }

    #[inline]
    pub fn host_eligible_mask(&self, bacteria_idx: usize) -> u64 {
        self.host_eligible_masks[bacteria_idx]
    }

    #[inline]
    pub fn de_novo_mask(&self, bacteria_idx: usize) -> u64 {
        self.de_novo_masks[bacteria_idx]
    }

    #[inline]
    pub fn hgt_recipient_mask(&self, bacteria_idx: usize) -> u64 {
        self.hgt_recipient_masks[bacteria_idx]
    }
}

/// Per-bacteria, per-mechanism background resistance floor applied to the exogenous fraction
/// of community acquisitions.
///
/// When a community infection is acquired from the "non-cache" fraction of the reservoir
/// (the `1 - community_resistance_dilution_factor` draw that does not sample the local human
/// profile cache), each mechanism is independently rolled against this floor probability.
///
/// This models resistance maintained outside the local human profile cache, including
/// animal/food-chain reservoirs, global importation, and explicitly represented off-model
/// selection pathways.
///
/// Configuration uses `_environmental_floor` keys, with optional `_before_{YYYY}` era overrides.
/// Default = 0.0 - no probability is added by this static-floor source.
#[derive(Debug)]
pub struct EnvironmentalMechanismFloors {
    base: Vec<f64>,
    era_overrides: HashMap<usize, Vec<(f64, f64)>>,
    num_mechanisms: usize,
}

impl EnvironmentalMechanismFloors {
    pub fn from_map(map: &HashMap<String, f64>, num_bacteria: usize) -> Self {
        let mechanisms = ResistanceMechanism::all();
        let num_mechanisms = mechanisms.len();

        let base_suffix = "_environmental_floor";
        let era_suffix = "_environmental_floor_before_";

        let mut base = vec![0.0f64; num_bacteria * num_mechanisms];
        for (b_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
            for (m_idx, mechanism) in mechanisms.iter().enumerate() {
                let key = format!(
                    "bacteria_{}_mechanism_{}{}",
                    bacteria,
                    mechanism.as_str(),
                    base_suffix,
                );
                base[b_idx * num_mechanisms + m_idx] =
                    get_or_derived_declared(map, &key, 0.0, "fallback_zero_then_clamp_0_1")
                        .clamp(0.0, 1.0);
            }
        }

        let mut era_overrides: HashMap<usize, Vec<(f64, f64)>> = HashMap::new();
        for (key, &value) in map.iter() {
            if let Some(pos) = key.find(era_suffix) {
                let prefix = &key[..pos];
                let year_str = &key[pos + era_suffix.len()..];
                if let Ok(cutoff_year) = year_str.parse::<f64>() {
                    if let Some(rest) = prefix.strip_prefix("bacteria_") {
                        if let Some(mech_pos) = rest.find("_mechanism_") {
                            let bacteria_name = &rest[..mech_pos];
                            let mech_name = &rest[mech_pos + "_mechanism_".len()..];
                            if let (Some(bacteria_idx), Some(mechanism_idx)) = (
                                BACTERIA_LIST.iter().position(|&b| b == bacteria_name),
                                mechanisms.iter().position(|m| m.as_str() == mech_name),
                            ) {
                                let flat_idx = bacteria_idx * num_mechanisms + mechanism_idx;
                                record_pattern_parameter(
                                    key,
                                    value,
                                    "environmental_floor_before_year_clamp_0_1",
                                );
                                era_overrides
                                    .entry(flat_idx)
                                    .or_default()
                                    .push((cutoff_year, value.clamp(0.0, 1.0)));
                            }
                        }
                    }
                }
            }
        }
        // Sort ascending by cutoff_year so first entry with cutoff_year > simulation_year wins
        for entries in era_overrides.values_mut() {
            entries.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        }

        Self {
            base,
            era_overrides,
            num_mechanisms,
        }
    }

    /// Returns the floor probability for the given bacteria, mechanism, and simulation year.
    #[inline]
    pub fn floor_at_year(
        &self,
        bacteria_idx: usize,
        mechanism_idx: usize,
        simulation_year: f64,
    ) -> f64 {
        let flat_idx = bacteria_idx * self.num_mechanisms + mechanism_idx;
        if let Some(overrides) = self.era_overrides.get(&flat_idx) {
            for &(cutoff_year, value) in overrides.iter() {
                if simulation_year < cutoff_year {
                    return value;
                }
            }
        }
        self.base[flat_idx]
    }

    pub fn export_flat_schedule(&self) -> (Vec<f64>, Vec<Vec<(f64, f64)>>) {
        let mut overrides = vec![Vec::new(); self.base.len()];
        for (&flat_idx, entries) in &self.era_overrides {
            if flat_idx < overrides.len() {
                overrides[flat_idx] = entries.clone();
            }
        }
        (self.base.clone(), overrides)
    }
}

fn get_or_default(map: &HashMap<String, f64>, key: &str, default: f64) -> f64 {
    let source = map.get(key).copied();
    record_get_or_default_consumption(
        key,
        default.to_bits(),
        if source.is_some() {
            GetOrDefaultResolution::Source
        } else {
            GetOrDefaultResolution::Fallback
        },
    );
    source.unwrap_or(default)
}

fn get_optional_declared(
    map: &HashMap<String, f64>,
    key: &str,
    transform: &'static str,
) -> Option<f64> {
    let source = map.get(key).copied();
    record_direct_parameter_consumption("optional", key, source, None, transform);
    source
}

fn get_or_derived_declared(
    map: &HashMap<String, f64>,
    key: &str,
    fallback: f64,
    transform: &'static str,
) -> f64 {
    let source = map.get(key).copied();
    record_direct_parameter_consumption("derived", key, source, Some(fallback), transform);
    source.unwrap_or(fallback)
}

fn record_pattern_parameter(key: &str, value: f64, transform: &'static str) {
    record_direct_parameter_consumption("pattern", key, Some(value), None, transform);
}

fn get_required(map: &HashMap<String, f64>, key: &str) -> f64 {
    let value = map
        .get(key)
        .copied()
        .unwrap_or_else(|| panic!("Missing {} in config", key));
    record_direct_parameter_consumption("required", key, Some(value), None, "identity_f64");
    value
}

lazy_static! {
    pub static ref PARAMETER_STORE: ParameterStore =
        ParameterStore::from_parameter_map(&PARAMETERS);
}

/// Indexed parameters built once from the committed input tables.
pub fn parameter_store() -> &'static ParameterStore {
    &PARAMETER_STORE
}

/// The same store as `parameter_store`, including the identity of the supplied inputs.
pub fn matched_baseline_inputs() -> &'static MatchedBaselineInputs {
    &PARAMETER_STORE
}

/// Retrieves a global simulation parameter.
/// Returns `Some(value)` if found, `None` otherwise.
pub fn get_global_param(key: &str) -> Option<f64> {
    parameter_store().numeric_value(key)
}

/// Regional availability before applying date-specific adjustments.
pub fn get_drug_availability(drug_name: &str, region: &str, region_living: Option<&str>) -> f64 {
    parameter_store().drug_availability(drug_name, region, region_living)
}

/// Time-aware drug availability that accounts for historical discontinuation periods.
/// Currently handles colistin's abandonment (1970-1995) and reintroduction.
pub fn get_drug_availability_time_aware(
    drug_name: &str,
    region: &str,
    region_living: Option<&str>,
    time_step: usize,
) -> f64 {
    // Calculate simulation year (assuming time_step 0 = year 1930, one step per day)
    let simulation_year = 1930.0 + (time_step as f64 / 365.0);

    // Special case for colistin's historical discontinuation
    if drug_name == "colistin" {
        // Colistin timeline:
        // 1952-1970: Active use (18 years)
        // 1970-1995: Largely abandoned due to toxicity (25 years)
        // 1995+: Reintroduced as last resort for MDR infections

        if simulation_year < 1952.0 {
            return 0.0; // Not yet introduced
        } else if simulation_year >= 1952.0 && simulation_year < 1970.0 {
            // Active use period - full availability
            return get_drug_availability(drug_name, region, region_living);
        } else if simulation_year >= 1970.0 && simulation_year < 1995.0 {
            // Discontinuation period - very limited availability (research/compassionate use only)
            return get_drug_availability(drug_name, region, region_living) * 0.05;
        // 5% of normal availability
        } else {
            // Reintroduction period - available but as last resort
            return get_drug_availability(drug_name, region, region_living);
        }
    }

    // --- Early-era drugs: gradual regional ramp from introduction to full availability ---
    // Captures the reality that mass production, supply chains, and prescriber uptake
    // took years to reach full penetration, especially outside HICs.
    if drug_name == "sulfanilamide" || drug_name == "penicillin_g" {
        let effective_region = if region == "home" {
            region_living.unwrap_or("north_america")
        } else {
            region
        };
        let (intro_year, ramp_hic, ramp_mid, ramp_lmic): (f64, f64, f64, f64) = match drug_name {
            "sulfanilamide" => (1937.0, 6.0, 10.0, 18.0),
            _ => (1942.0, 6.0, 10.0, 18.0), // penicillin_g
        };
        let ramp_years = match effective_region {
            "north_america" | "europe" => ramp_hic,
            "africa" => ramp_lmic,
            _ => ramp_mid, // asia, south_america, oceania
        };
        let ramp = if simulation_year <= intro_year {
            0.0
        } else {
            ((simulation_year - intro_year) / ramp_years).min(1.0)
        };
        return get_drug_availability(drug_name, region, region_living) * ramp;
    }

    // For all other drugs, use standard availability
    get_drug_availability(drug_name, region, region_living)
}

/// Gets age-dependent sepsis risk log-odds for a specific bacteria and age.
/// Accounts for clinically important age-bacteria interactions (e.g., GBS in neonates, pneumococcus in elderly).
pub fn get_age_dependent_bacteria_sepsis_risk_log_odds(bacteria_name: &str, age_days: u32) -> f64 {
    parameter_store().age_dependent_bacteria_sepsis_risk_log_odds(bacteria_name, age_days)
}

/// Return the introduction time step measured from the model origin in 1930.
pub fn get_drug_introduction_time_step(drug_name: &str) -> Option<usize> {
    parameter_store().drug_introduction_day(drug_name)
}

/// The same internal class code used by the simulation and Appendix A.3.
pub fn get_drug_class(drug: &str) -> Option<&'static str> {
    DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == drug)
        .map(|index| crate::simulation::population::drug_class_for_drug(index).as_str())
}
