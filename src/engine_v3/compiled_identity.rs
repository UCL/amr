//! Canonical, implementation-neutral identity records for compiled science.
//!
//! The identity surface names logical consumer-visible values and dimensions;
//! it never hashes Rust layout, pointer identity, allocation capacity, debug
//! formatting, scheduler caches, or other replaceable implementation details.

use sha2::{Digest, Sha256};
use std::collections::BTreeMap;

const COMPONENT_SCHEMA: &[u8] = b"amr.compiled-science-component.v1";
const TREE_SCHEMA: &[u8] = b"amr.compiled-science-digest-tree.v1";

#[derive(Clone, Debug, PartialEq, Eq)]
struct CanonicalValue {
    encoding: &'static str,
    count: u64,
    bytes: Vec<u8>,
}

/// Builder for one logical compiled-science component.
///
/// Paths are sorted before encoding, so constructor order and field layout do
/// not affect the artifact. A duplicate logical path is always a defect.
#[derive(Debug, Default)]
pub(crate) struct CanonicalComponentBuilder {
    values: BTreeMap<String, CanonicalValue>,
}

impl CanonicalComponentBuilder {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    fn insert(
        &mut self,
        path: impl Into<String>,
        encoding: &'static str,
        count: usize,
        bytes: Vec<u8>,
    ) {
        let path = path.into();
        assert!(!path.is_empty(), "compiled identity path must not be empty");
        let count = u64::try_from(count).expect("compiled identity value count exceeds u64");
        let previous = self.values.insert(
            path.clone(),
            CanonicalValue {
                encoding,
                count,
                bytes,
            },
        );
        assert!(
            previous.is_none(),
            "duplicate compiled identity path: {path}"
        );
    }

    pub(crate) fn bool(&mut self, path: impl Into<String>, value: bool) {
        self.insert(path, "bool-u8", 1, vec![u8::from(value)]);
    }

    #[cfg(test)]
    pub(crate) fn u8(&mut self, path: impl Into<String>, value: u8) {
        self.insert(path, "u8", 1, vec![value]);
    }

    pub(crate) fn u8_slice(&mut self, path: impl Into<String>, values: &[u8]) {
        self.insert(path, "u8", values.len(), values.to_vec());
    }

    pub(crate) fn u16_slice(&mut self, path: impl Into<String>, values: &[u16]) {
        let mut bytes = Vec::with_capacity(values.len() * size_of::<u16>());
        for value in values {
            bytes.extend_from_slice(&value.to_be_bytes());
        }
        self.insert(path, "u16-be", values.len(), bytes);
    }

    pub(crate) fn i32(&mut self, path: impl Into<String>, value: i32) {
        self.insert(path, "i32-be", 1, value.to_be_bytes().to_vec());
    }

    pub(crate) fn i32_slice(&mut self, path: impl Into<String>, values: &[i32]) {
        let mut bytes = Vec::with_capacity(values.len() * size_of::<i32>());
        for value in values {
            bytes.extend_from_slice(&value.to_be_bytes());
        }
        self.insert(path, "i32-be", values.len(), bytes);
    }

    pub(crate) fn u32(&mut self, path: impl Into<String>, value: u32) {
        self.insert(path, "u32-be", 1, value.to_be_bytes().to_vec());
    }

    pub(crate) fn u32_slice(&mut self, path: impl Into<String>, values: &[u32]) {
        let mut bytes = Vec::with_capacity(values.len() * size_of::<u32>());
        for value in values {
            bytes.extend_from_slice(&value.to_be_bytes());
        }
        self.insert(path, "u32-be", values.len(), bytes);
    }

    pub(crate) fn u64(&mut self, path: impl Into<String>, value: u64) {
        self.insert(path, "u64-be", 1, value.to_be_bytes().to_vec());
    }

    pub(crate) fn u64_slice(&mut self, path: impl Into<String>, values: &[u64]) {
        let mut bytes = Vec::with_capacity(values.len() * size_of::<u64>());
        for value in values {
            bytes.extend_from_slice(&value.to_be_bytes());
        }
        self.insert(path, "u64-be", values.len(), bytes);
    }

    pub(crate) fn usize(&mut self, path: impl Into<String>, value: usize) {
        self.u64(
            path,
            u64::try_from(value).expect("compiled identity usize exceeds u64"),
        );
    }

    pub(crate) fn usize_slice(&mut self, path: impl Into<String>, values: &[usize]) {
        let values = values
            .iter()
            .copied()
            .map(|value| u64::try_from(value).expect("compiled identity usize exceeds u64"))
            .collect::<Vec<_>>();
        self.u64_slice(path, &values);
    }

    pub(crate) fn optional_usize(&mut self, path: impl Into<String>, value: Option<usize>) {
        let mut bytes = Vec::with_capacity(1 + size_of::<u64>());
        bytes.push(u8::from(value.is_some()));
        if let Some(value) = value {
            bytes.extend_from_slice(
                &u64::try_from(value)
                    .expect("compiled identity usize exceeds u64")
                    .to_be_bytes(),
            );
        }
        self.insert(path, "optional-u64-be", 1, bytes);
    }

    pub(crate) fn optional_u8(&mut self, path: impl Into<String>, value: Option<u8>) {
        let mut bytes = Vec::with_capacity(2);
        bytes.push(u8::from(value.is_some()));
        if let Some(value) = value {
            bytes.push(value);
        }
        self.insert(path, "optional-u8", 1, bytes);
    }

    pub(crate) fn f64(&mut self, path: impl Into<String>, value: f64) {
        assert!(value.is_finite(), "compiled identity f64 must be finite");
        self.insert(
            path,
            "f64-ieee754-be",
            1,
            value.to_bits().to_be_bytes().to_vec(),
        );
    }

    pub(crate) fn f64_slice(&mut self, path: impl Into<String>, values: &[f64]) {
        let mut bytes = Vec::with_capacity(values.len() * size_of::<f64>());
        for value in values {
            assert!(value.is_finite(), "compiled identity f64 must be finite");
            bytes.extend_from_slice(&value.to_bits().to_be_bytes());
        }
        self.insert(path, "f64-ieee754-be", values.len(), bytes);
    }

    pub(crate) fn optional_f64(&mut self, path: impl Into<String>, value: Option<f64>) {
        let mut bytes = Vec::with_capacity(1 + size_of::<f64>());
        bytes.push(u8::from(value.is_some()));
        if let Some(value) = value {
            assert!(value.is_finite(), "compiled identity f64 must be finite");
            bytes.extend_from_slice(&value.to_bits().to_be_bytes());
        }
        self.insert(path, "optional-f64-ieee754-be", 1, bytes);
    }

    pub(crate) fn optional_f64_slice(&mut self, path: impl Into<String>, values: &[Option<f64>]) {
        let mut bytes = Vec::with_capacity(values.len() * (1 + size_of::<f64>()));
        for value in values {
            bytes.push(u8::from(value.is_some()));
            if let Some(value) = value {
                assert!(value.is_finite(), "compiled identity f64 must be finite");
                bytes.extend_from_slice(&value.to_bits().to_be_bytes());
            }
        }
        self.insert(path, "optional-f64-ieee754-be", values.len(), bytes);
    }

    pub(crate) fn strings(&mut self, path: impl Into<String>, values: &[&str]) {
        let mut bytes = Vec::new();
        for value in values {
            append_bytes(&mut bytes, value.as_bytes());
        }
        self.insert(path, "utf8-length-prefixed-u64-be", values.len(), bytes);
    }

    pub(crate) fn finish(self, component: impl Into<String>) -> CompiledProgramArtifact {
        let component = component.into();
        assert!(
            !component.is_empty(),
            "compiled identity component must not be empty"
        );
        let record_count =
            u64::try_from(self.values.len()).expect("compiled identity record count exceeds u64");
        let value_count = self
            .values
            .values()
            .try_fold(0u64, |total, value| total.checked_add(value.count))
            .expect("compiled identity value count overflow");

        let mut canonical_bytes = Vec::new();
        append_bytes(&mut canonical_bytes, COMPONENT_SCHEMA);
        append_bytes(&mut canonical_bytes, component.as_bytes());
        canonical_bytes.extend_from_slice(&record_count.to_be_bytes());
        canonical_bytes.extend_from_slice(&value_count.to_be_bytes());
        for (path, value) in self.values {
            append_bytes(&mut canonical_bytes, path.as_bytes());
            append_bytes(&mut canonical_bytes, value.encoding.as_bytes());
            canonical_bytes.extend_from_slice(&value.count.to_be_bytes());
            append_bytes(&mut canonical_bytes, &value.bytes);
        }
        let sha256 = sha256(&canonical_bytes);
        CompiledProgramArtifact {
            component,
            record_count,
            value_count,
            canonical_bytes,
            sha256,
        }
    }
}

/// One canonical logical compiled-program artifact and its digest.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CompiledProgramArtifact {
    component: String,
    record_count: u64,
    value_count: u64,
    canonical_bytes: Vec<u8>,
    sha256: [u8; 32],
}

impl CompiledProgramArtifact {
    pub fn component(&self) -> &str {
        &self.component
    }

    pub fn record_count(&self) -> u64 {
        self.record_count
    }

    pub fn value_count(&self) -> u64 {
        self.value_count
    }

    pub fn canonical_bytes(&self) -> &[u8] {
        &self.canonical_bytes
    }

    pub fn sha256(&self) -> [u8; 32] {
        self.sha256
    }

    pub fn sha256_hex(&self) -> String {
        hex_sha256(&self.sha256)
    }
}

/// Complete digest tree for the semantically classified compiled program.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CompiledScientificProgramDigestTree {
    source_identity_sha256: [u8; 32],
    leaves: Vec<CompiledProgramArtifact>,
    canonical_manifest_bytes: Vec<u8>,
    root_sha256: [u8; 32],
}

impl CompiledScientificProgramDigestTree {
    pub(crate) fn new(
        source_identity_sha256: [u8; 32],
        mut leaves: Vec<CompiledProgramArtifact>,
    ) -> Self {
        leaves.sort_by(|left, right| left.component.cmp(&right.component));
        for pair in leaves.windows(2) {
            assert_ne!(
                pair[0].component, pair[1].component,
                "duplicate compiled identity component"
            );
        }
        assert!(
            !leaves.is_empty(),
            "compiled identity tree must not be empty"
        );

        let mut canonical_manifest_bytes = Vec::new();
        append_bytes(&mut canonical_manifest_bytes, TREE_SCHEMA);
        canonical_manifest_bytes.extend_from_slice(&source_identity_sha256);
        canonical_manifest_bytes.extend_from_slice(
            &u64::try_from(leaves.len())
                .expect("compiled identity leaf count exceeds u64")
                .to_be_bytes(),
        );
        for leaf in &leaves {
            append_bytes(&mut canonical_manifest_bytes, leaf.component.as_bytes());
            canonical_manifest_bytes.extend_from_slice(&leaf.record_count.to_be_bytes());
            canonical_manifest_bytes.extend_from_slice(&leaf.value_count.to_be_bytes());
            canonical_manifest_bytes.extend_from_slice(&leaf.sha256);
        }
        let root_sha256 = sha256(&canonical_manifest_bytes);
        Self {
            source_identity_sha256,
            leaves,
            canonical_manifest_bytes,
            root_sha256,
        }
    }

    pub fn source_identity_sha256(&self) -> [u8; 32] {
        self.source_identity_sha256
    }

    pub fn leaves(&self) -> &[CompiledProgramArtifact] {
        &self.leaves
    }

    pub fn canonical_manifest_bytes(&self) -> &[u8] {
        &self.canonical_manifest_bytes
    }

    pub fn root_sha256(&self) -> [u8; 32] {
        self.root_sha256
    }

    pub fn root_sha256_hex(&self) -> String {
        hex_sha256(&self.root_sha256)
    }

    #[cfg(test)]
    pub(crate) fn write_new_artifact_directory_for_test(&self, output: &std::path::Path) {
        use std::fmt::Write as _;
        use std::io::Write as _;

        std::fs::create_dir(output)
            .expect("compiled-program artifact directory must be new and creatable");
        let write_new = |path: &std::path::Path, bytes: &[u8]| {
            let mut file = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .unwrap_or_else(|error| panic!("cannot create {}: {error}", path.display()));
            file.write_all(bytes)
                .unwrap_or_else(|error| panic!("cannot write {}: {error}", path.display()));
            file.sync_all()
                .unwrap_or_else(|error| panic!("cannot sync {}: {error}", path.display()));
        };

        write_new(
            &output.join("compiled-program-tree.bin"),
            self.canonical_manifest_bytes(),
        );
        let mut attestation = format!(
            concat!(
                "schema\tamr.compiled-science-export.v1\n",
                "source_identity_sha256\t{}\n",
                "root_sha256\t{}\n",
                "leaf_count\t{}\n"
            ),
            hex_sha256(&self.source_identity_sha256),
            self.root_sha256_hex(),
            self.leaves.len(),
        );
        for leaf in &self.leaves {
            assert!(
                leaf.component
                    .bytes()
                    .all(|byte| byte.is_ascii_lowercase() || byte == b'_'),
                "compiled-program component is not a safe canonical filename"
            );
            write_new(
                &output.join(format!("{}.bin", leaf.component)),
                leaf.canonical_bytes(),
            );
            writeln!(
                attestation,
                "leaf\t{}\t{}\t{}\t{}\t{}",
                leaf.component,
                leaf.record_count,
                leaf.value_count,
                leaf.canonical_bytes.len(),
                leaf.sha256_hex(),
            )
            .expect("writing to String cannot fail");
        }
        write_new(&output.join("attestation.tsv"), attestation.as_bytes());
    }
}

fn append_bytes(destination: &mut Vec<u8>, value: &[u8]) {
    destination.extend_from_slice(
        &u64::try_from(value.len())
            .expect("compiled identity byte length exceeds u64")
            .to_be_bytes(),
    );
    destination.extend_from_slice(value);
}

fn sha256(bytes: &[u8]) -> [u8; 32] {
    Sha256::digest(bytes).into()
}

fn hex_sha256(bytes: &[u8; 32]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut encoded = [0u8; 64];
    for (idx, value) in bytes.iter().copied().enumerate() {
        encoded[idx * 2] = HEX[(value >> 4) as usize];
        encoded[idx * 2 + 1] = HEX[(value & 0x0f) as usize];
    }
    String::from_utf8(encoded.to_vec()).expect("hex is UTF-8")
}

#[cfg(test)]
mod tests {
    use super::*;

    impl CompiledScientificProgramDigestTree {
        // Compare the two reviewed encodings on a copy of the serialized
        // artifact. This never modifies a program or supplies a runtime input.
        pub(crate) fn with_test_allergy_mask(&self, expected: u64, replacement: u64) -> Self {
            let mut leaves = self.leaves.clone();
            let treatment = leaves
                .iter_mut()
                .find(|leaf| leaf.component == "treatment")
                .expect("missing treatment leaf");
            let mut record = Vec::new();
            append_bytes(&mut record, b"drug.mask_penicillin");
            append_bytes(&mut record, b"u64-be");
            record.extend_from_slice(&1u64.to_be_bytes());
            append_bytes(&mut record, &expected.to_be_bytes());
            let bytes = &mut treatment.canonical_bytes;
            let mut matches = bytes
                .windows(record.len())
                .enumerate()
                .filter(|(_, window)| *window == record.as_slice());
            let (start, _) = matches.next().expect("missing reviewed allergy mask");
            assert!(matches.next().is_none(), "ambiguous allergy mask");
            let end = start + record.len();
            bytes[end - 8..end].copy_from_slice(&replacement.to_be_bytes());
            treatment.sha256 = sha256(bytes);
            Self::new(self.source_identity_sha256, leaves)
        }
    }

    #[test]
    fn component_identity_is_insertion_order_independent_and_mutation_sensitive() {
        let mut first = CanonicalComponentBuilder::new();
        first.u32_slice("grid.value[bacteria]", &[1, 2, 3]);
        first.f64("scalar.rate", 0.25);
        let first = first.finish("example");

        let mut reordered = CanonicalComponentBuilder::new();
        reordered.f64("scalar.rate", 0.25);
        reordered.u32_slice("grid.value[bacteria]", &[1, 2, 3]);
        let reordered = reordered.finish("example");
        assert_eq!(first, reordered);

        let mut mutated = CanonicalComponentBuilder::new();
        mutated.f64("scalar.rate", 0.25);
        mutated.u32_slice("grid.value[bacteria]", &[1, 2, 4]);
        let mutated = mutated.finish("example");
        assert_ne!(first.sha256(), mutated.sha256());
    }

    #[test]
    fn tree_identity_binds_source_and_sorted_leaf_digests() {
        let leaf = |component: &str, value| {
            let mut builder = CanonicalComponentBuilder::new();
            builder.u64("value", value);
            builder.finish(component)
        };
        let first =
            CompiledScientificProgramDigestTree::new([1; 32], vec![leaf("z", 2), leaf("a", 1)]);
        let reordered =
            CompiledScientificProgramDigestTree::new([1; 32], vec![leaf("a", 1), leaf("z", 2)]);
        assert_eq!(first, reordered);
        assert_eq!(
            first
                .leaves()
                .iter()
                .map(|leaf| leaf.component())
                .collect::<Vec<_>>(),
            ["a", "z"]
        );

        let other_source =
            CompiledScientificProgramDigestTree::new([2; 32], vec![leaf("a", 1), leaf("z", 2)]);
        assert_ne!(first.root_sha256(), other_source.root_sha256());
    }

    #[test]
    #[should_panic(expected = "duplicate compiled identity path")]
    fn duplicate_logical_path_is_rejected() {
        let mut builder = CanonicalComponentBuilder::new();
        builder.u8("value", 1);
        builder.u8("value", 2);
    }

    #[test]
    #[should_panic(expected = "compiled identity f64 must be finite")]
    fn non_finite_compiled_value_is_rejected() {
        let mut builder = CanonicalComponentBuilder::new();
        builder.f64("value", f64::NAN);
    }
}
