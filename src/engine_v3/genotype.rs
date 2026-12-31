use crate::engine_v3::science::{compress_selected_bits, V3ScientificProgram};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::Arc;
#[cfg(test)]
use std::sync::Mutex;

const SIMPLE_CANONICAL_MASK_SLOTS: usize = 1 + u64::BITS as usize;
const MIC_POTENCY_EPSILON: f64 = 1.0e-9;
const MIC_SUSCEPTIBLE_FLOOR: f64 = 1.0e-6;
const MIC_UNBOUNDED_VALUE: f64 = 1.0e12;

// Both maps contain trusted model-generated u64 keys, so a fixed mixer avoids
// general-purpose randomized hashing without weakening profile equality checks.
type FastU64Map<V> = HashMap<u64, V, BuildHasherDefault<FastU64Hasher>>;

#[derive(Debug, Default)]
enum InlineBucket<T> {
    #[default]
    Empty,
    One(T),
    Many(Vec<T>),
}

impl<T> InlineBucket<T> {
    #[inline]
    fn as_slice(&self) -> &[T] {
        match self {
            Self::Empty => &[],
            Self::One(value) => std::slice::from_ref(value),
            Self::Many(values) => values,
        }
    }

    #[inline]
    fn is_empty(&self) -> bool {
        matches!(self, Self::Empty)
    }

    #[inline]
    fn push(&mut self, value: T) {
        match std::mem::take(self) {
            Self::Empty => *self = Self::One(value),
            Self::One(first) => *self = Self::Many(vec![first, value]),
            Self::Many(mut values) => {
                values.push(value);
                *self = Self::Many(values);
            }
        }
    }
}

impl<T: Copy + PartialEq> InlineBucket<T> {
    fn remove(&mut self, value: T) {
        match std::mem::take(self) {
            Self::Empty => {}
            Self::One(current) if current != value => *self = Self::One(current),
            Self::One(_) => {}
            Self::Many(mut values) => {
                values.retain(|&current| current != value);
                *self = match values.len() {
                    0 => Self::Empty,
                    1 => Self::One(values[0]),
                    _ => Self::Many(values),
                };
            }
        }
    }
}

#[derive(Debug, Default)]
struct FastU64Hasher(u64);

impl Hasher for FastU64Hasher {
    #[inline(always)]
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, bytes: &[u8]) {
        let mut value = 0x9E37_79B9_7F4A_7C15u64 ^ bytes.len() as u64;
        for &byte in bytes {
            value = value.rotate_left(5) ^ u64::from(byte);
            value = value.wrapping_mul(0xD6E8_FEB8_6659_FD93);
        }
        self.0 = mix_u64(value);
    }

    #[inline(always)]
    fn write_u64(&mut self, value: u64) {
        self.0 = mix_u64(value);
    }
}

#[inline(always)]
fn mix_u64(mut value: u64) -> u64 {
    value ^= value >> 30;
    value = value.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94D0_49BB_1331_11EB);
    value ^ (value >> 31)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ResistanceCompartment {
    Infection,
    Microbiome,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct InfectionProfileContext {
    pub hospital_acquired: bool,
    pub hospitalized: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct GenotypeProfileId(u32);

impl GenotypeProfileId {
    pub const INVALID: Self = Self(u32::MAX);

    #[inline]
    pub(crate) const fn from_u32(value: u32) -> Self {
        Self(value)
    }

    #[inline]
    pub const fn as_u32(self) -> u32 {
        self.0
    }

    #[inline]
    pub const fn is_valid(self) -> bool {
        self.0 != u32::MAX
    }

    #[inline]
    fn as_usize(self) -> usize {
        self.0 as usize
    }
}

#[derive(Debug)]
struct BacteriaGenotypes {
    canonical_by_mask: FastU64Map<GenotypeProfileId>,
    canonical_simple_by_mask: [GenotypeProfileId; SIMPLE_CANONICAL_MASK_SLOTS],
    profile_ids_by_hash: FastU64Map<InlineBucket<GenotypeProfileId>>,
    profiles: Vec<f64>,
    counts: Vec<u64>,
    retained_refs: Vec<u64>,
    occupied: Vec<bool>,
    nonzero_lanes_by_id: Vec<u64>,
    free_ids: Vec<GenotypeProfileId>,
    canonical_masks_by_id: Vec<InlineBucket<u64>>,
    sum_by_drug: Vec<f64>,
    positive_by_drug: Vec<u64>,
    records: u64,
    maintain_incremental_summary: bool,
}

impl BacteriaGenotypes {
    fn new(drug_count: usize, maintain_incremental_summary: bool) -> Self {
        Self {
            canonical_by_mask: HashMap::default(),
            canonical_simple_by_mask: [GenotypeProfileId::INVALID; SIMPLE_CANONICAL_MASK_SLOTS],
            profile_ids_by_hash: HashMap::default(),
            profiles: Vec::new(),
            counts: Vec::new(),
            retained_refs: Vec::new(),
            occupied: Vec::new(),
            nonzero_lanes_by_id: Vec::new(),
            free_ids: Vec::new(),
            canonical_masks_by_id: Vec::new(),
            sum_by_drug: vec![0.0; drug_count],
            positive_by_drug: vec![0; drug_count],
            records: 0,
            maintain_incremental_summary,
        }
    }

    fn profile(&self, id: GenotypeProfileId, drug_count: usize) -> &[f64] {
        debug_assert!(self.occupied[id.as_usize()]);
        let start = id.as_usize() * drug_count;
        &self.profiles[start..start + drug_count]
    }

    fn intern_profile(&mut self, profile: &[f64], drug_count: usize) -> GenotypeProfileId {
        debug_assert_eq!(profile.len(), drug_count);
        let hash = profile_hash(profile);
        if let Some(candidates) = self.profile_ids_by_hash.get(&hash) {
            for &candidate in candidates.as_slice() {
                if profiles_equal(self.profile(candidate, drug_count), profile) {
                    return candidate;
                }
            }
        }

        let id = if let Some(id) = self.free_ids.pop() {
            let start = id.as_usize() * drug_count;
            self.profiles[start..start + drug_count].copy_from_slice(profile);
            self.counts[id.as_usize()] = 0;
            self.retained_refs[id.as_usize()] = 0;
            self.occupied[id.as_usize()] = true;
            self.nonzero_lanes_by_id[id.as_usize()] = profile_nonzero_lanes(profile);
            debug_assert!(self.canonical_masks_by_id[id.as_usize()].is_empty());
            id
        } else {
            let id = GenotypeProfileId(
                self.counts
                    .len()
                    .try_into()
                    .expect("v3 genotype profile id overflow"),
            );
            self.profiles.extend_from_slice(profile);
            self.counts.push(0);
            self.retained_refs.push(0);
            self.occupied.push(true);
            self.nonzero_lanes_by_id
                .push(profile_nonzero_lanes(profile));
            self.canonical_masks_by_id.push(InlineBucket::Empty);
            id
        };
        self.profile_ids_by_hash.entry(hash).or_default().push(id);
        id
    }

    fn activate_count(&mut self, id: GenotypeProfileId, count: u64, drug_count: usize) {
        increment_bacteria_count(self, id, count);
        self.records = self
            .records
            .checked_add(count)
            .expect("v3 record count overflow");
        if !self.maintain_incremental_summary {
            return;
        }
        let start = id.as_usize() * drug_count;
        let mut lanes = self.nonzero_lanes_by_id[id.as_usize()];
        while lanes != 0 {
            let drug_idx = lanes.trailing_zeros() as usize;
            lanes &= lanes - 1;
            let value = self.profiles[start + drug_idx];
            self.sum_by_drug[drug_idx] += value * count as f64;
            self.positive_by_drug[drug_idx] += u64::from(value > 0.0) * count;
        }
    }

    fn deactivate(&mut self, id: GenotypeProfileId, drug_count: usize) {
        assert_profile(self, id);
        assert!(
            self.counts[id.as_usize()] > 0,
            "cannot deactivate an empty genotype profile"
        );
        self.counts[id.as_usize()] -= 1;
        self.records -= 1;
        if !self.maintain_incremental_summary {
            return;
        }
        let start = id.as_usize() * drug_count;
        let mut lanes = self.nonzero_lanes_by_id[id.as_usize()];
        while lanes != 0 {
            let drug_idx = lanes.trailing_zeros() as usize;
            lanes &= lanes - 1;
            let value = self.profiles[start + drug_idx];
            self.sum_by_drug[drug_idx] -= value;
            self.positive_by_drug[drug_idx] -= u64::from(value > 0.0);
        }
    }

    fn transition(
        &mut self,
        old_id: GenotypeProfileId,
        next_id: GenotypeProfileId,
        drug_count: usize,
    ) {
        if next_id == old_id {
            return;
        }
        self.counts[old_id.as_usize()] -= 1;
        increment_bacteria_count(self, next_id, 1);
        if !self.maintain_incremental_summary {
            return;
        }
        let old_start = old_id.as_usize() * drug_count;
        let next_start = next_id.as_usize() * drug_count;
        let mut lanes = self.nonzero_lanes_by_id[old_id.as_usize()]
            | self.nonzero_lanes_by_id[next_id.as_usize()];
        while lanes != 0 {
            let drug_idx = lanes.trailing_zeros() as usize;
            lanes &= lanes - 1;
            let old = self.profiles[old_start + drug_idx];
            let new = self.profiles[next_start + drug_idx];
            self.sum_by_drug[drug_idx] += new - old;
            match (old > 0.0, new > 0.0) {
                (false, true) => self.positive_by_drug[drug_idx] += 1,
                (true, false) => self.positive_by_drug[drug_idx] -= 1,
                _ => {}
            }
        }
    }

    fn release_if_unused(&mut self, id: GenotypeProfileId, drug_count: usize) {
        let id_idx = id.as_usize();
        if self.counts[id_idx] != 0 || self.retained_refs[id_idx] != 0 || !self.occupied[id_idx] {
            return;
        }
        let hash = profile_hash(self.profile(id, drug_count));
        let remove_hash_entry = if let Some(candidates) = self.profile_ids_by_hash.get_mut(&hash) {
            candidates.remove(id);
            candidates.is_empty()
        } else {
            false
        };
        if remove_hash_entry {
            self.profile_ids_by_hash.remove(&hash);
        }
        let canonical_masks = std::mem::take(&mut self.canonical_masks_by_id[id_idx]);
        for &mask in canonical_masks.as_slice() {
            if let Some(slot) = simple_canonical_mask_slot(mask) {
                if self.canonical_simple_by_mask[slot] == id {
                    self.canonical_simple_by_mask[slot] = GenotypeProfileId::INVALID;
                }
            }
            if self.canonical_by_mask.get(&mask) == Some(&id) {
                self.canonical_by_mask.remove(&mask);
            }
        }
        self.occupied[id_idx] = false;
        self.free_ids.push(id);
    }
}

fn collect_bacteria_profile_summary_scalar(
    bacteria: &BacteriaGenotypes,
    drug_count: usize,
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
) -> u64 {
    debug_assert_eq!(sum_by_drug.len(), drug_count);
    debug_assert_eq!(positive_by_drug.len(), drug_count);
    let mut positive_records = 0u64;
    for (id_idx, &count) in bacteria.counts.iter().enumerate() {
        if count == 0 {
            continue;
        }
        let start = id_idx * drug_count;
        let mut lanes = bacteria.nonzero_lanes_by_id[id_idx];
        let mut profile_positive = false;
        while lanes != 0 {
            let drug_idx = lanes.trailing_zeros() as usize;
            lanes &= lanes - 1;
            let value = bacteria.profiles[start + drug_idx];
            sum_by_drug[drug_idx] += value * count as f64;
            positive_by_drug[drug_idx] += u64::from(value > 0.0) * count;
            profile_positive |= value > 0.0;
        }
        positive_records += u64::from(profile_positive) * count;
    }
    positive_records
}

#[inline]
fn mic_baseline(potency: f64) -> f64 {
    if potency <= MIC_POTENCY_EPSILON {
        MIC_UNBOUNDED_VALUE
    } else {
        1.0 / potency
    }
}

#[inline]
pub(crate) fn mic_lt2_threshold(potency: f64) -> f64 {
    1.0 - 0.5 / potency
}

#[inline]
pub(crate) fn standardized_mic(any_r: f64, potency: f64) -> f64 {
    if potency <= MIC_POTENCY_EPSILON {
        MIC_UNBOUNDED_VALUE
    } else {
        let susceptible_fraction = (1.0 - any_r).clamp(MIC_SUSCEPTIBLE_FLOOR, 1.0);
        1.0 / (susceptible_fraction * potency)
    }
}

fn collect_bacteria_profile_detail_scalar(
    bacteria: &BacteriaGenotypes,
    drug_count: usize,
    potency_by_drug: &[f64],
    mic_baseline_by_drug: &[f64],
    mic_lt2_threshold_by_drug: &[f64],
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
    mic_sum_by_drug: &mut [f64],
    mic_lt2_by_drug: &mut [u64],
) -> u64 {
    debug_assert_eq!(potency_by_drug.len(), drug_count);
    debug_assert_eq!(mic_baseline_by_drug.len(), drug_count);
    debug_assert_eq!(mic_lt2_threshold_by_drug.len(), drug_count);
    debug_assert_eq!(sum_by_drug.len(), drug_count);
    debug_assert_eq!(positive_by_drug.len(), drug_count);
    debug_assert_eq!(mic_sum_by_drug.len(), drug_count);
    debug_assert_eq!(mic_lt2_by_drug.len(), drug_count);
    let records = bacteria.records;
    for drug in 0..drug_count {
        mic_sum_by_drug[drug] = mic_baseline_by_drug[drug] * records as f64;
        mic_lt2_by_drug[drug] = u64::from(0.0 < mic_lt2_threshold_by_drug[drug]) * records;
    }

    let mut positive_records = 0u64;
    for (id_idx, &count) in bacteria.counts.iter().enumerate() {
        if count == 0 {
            continue;
        }
        let start = id_idx * drug_count;
        let mut lanes = bacteria.nonzero_lanes_by_id[id_idx];
        let profile_positive = lanes != 0;
        while lanes != 0 {
            let drug_idx = lanes.trailing_zeros() as usize;
            lanes &= lanes - 1;
            let value = bacteria.profiles[start + drug_idx];
            sum_by_drug[drug_idx] += value * count as f64;
            positive_by_drug[drug_idx] += u64::from(value > 0.0) * count;

            let mic = standardized_mic(value, potency_by_drug[drug_idx]);
            mic_sum_by_drug[drug_idx] += (mic - mic_baseline_by_drug[drug_idx]) * count as f64;
            let baseline_lt2 = 0.0 < mic_lt2_threshold_by_drug[drug_idx];
            let current_lt2 = value < mic_lt2_threshold_by_drug[drug_idx];
            match (baseline_lt2, current_lt2) {
                (false, true) => mic_lt2_by_drug[drug_idx] += count,
                (true, false) => mic_lt2_by_drug[drug_idx] -= count,
                _ => {}
            }
        }
        positive_records += u64::from(profile_positive) * count;
    }
    positive_records
}

fn count_bacteria_positive_records(bacteria: &BacteriaGenotypes, drug_count: usize) -> u64 {
    bacteria
        .counts
        .iter()
        .enumerate()
        .filter_map(|(id_idx, &count)| {
            (count != 0
                && bacteria
                    .profile(GenotypeProfileId::from_u32(id_idx as u32), drug_count)
                    .iter()
                    .any(|&value| value > 0.0))
            .then_some(count)
        })
        .sum()
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[inline]
fn genotype_profile_summary_avx512_available() -> bool {
    std::is_x86_feature_detected!("avx512f")
}

#[cfg(not(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
)))]
#[inline]
fn genotype_profile_summary_avx512_available() -> bool {
    false
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
unsafe extern "C" {
    fn amr_v3_collect_genotype_profile_summary_avx512(
        profiles: *const f64,
        counts: *const u64,
        profile_count: usize,
        drug_count: usize,
        sum_by_drug: *mut f64,
        positive_by_drug: *mut u64,
    ) -> u64;
    fn amr_v3_collect_genotype_profile_detail_avx512(
        profiles: *const f64,
        counts: *const u64,
        nonzero_lanes: *const u64,
        profile_count: usize,
        drug_count: usize,
        record_count: u64,
        potency_by_drug: *const f64,
        mic_baseline_by_drug: *const f64,
        mic_lt2_threshold_by_drug: *const f64,
        sum_by_drug: *mut f64,
        positive_by_drug: *mut u64,
        mic_sum_by_drug: *mut f64,
        mic_lt2_by_drug: *mut u64,
    ) -> u64;
    fn amr_v3_collect_compact_microbiome_profile_summary_avx512(
        compact_profiles: *const u16,
        lookup_offsets: *const u32,
        lookup_values: *const f64,
        counts: *const u64,
        profile_count: usize,
        drug_count: usize,
        sum_by_drug: *mut f64,
        positive_by_drug: *mut u64,
    ) -> u64;
    fn amr_v3_collect_compact_microbiome_profile_detail_avx512(
        compact_profiles: *const u16,
        lookup_offsets: *const u32,
        lookup_values: *const f64,
        counts: *const u64,
        profile_count: usize,
        drug_count: usize,
        majority_threshold_normalized: f64,
        sum_by_drug: *mut f64,
        positive_by_drug: *mut u64,
        majority_records: *mut u64,
    ) -> u64;
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
fn collect_bacteria_profile_detail_avx512(
    bacteria: &BacteriaGenotypes,
    drug_count: usize,
    potency_by_drug: &[f64],
    mic_baseline_by_drug: &[f64],
    mic_lt2_threshold_by_drug: &[f64],
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
    mic_sum_by_drug: &mut [f64],
    mic_lt2_by_drug: &mut [u64],
) -> u64 {
    debug_assert_eq!(bacteria.profiles.len(), bacteria.counts.len() * drug_count);
    debug_assert_eq!(bacteria.nonzero_lanes_by_id.len(), bacteria.counts.len());
    debug_assert_eq!(potency_by_drug.len(), drug_count);
    debug_assert_eq!(mic_baseline_by_drug.len(), drug_count);
    debug_assert_eq!(mic_lt2_threshold_by_drug.len(), drug_count);
    debug_assert_eq!(sum_by_drug.len(), drug_count);
    debug_assert_eq!(positive_by_drug.len(), drug_count);
    debug_assert_eq!(mic_sum_by_drug.len(), drug_count);
    debug_assert_eq!(mic_lt2_by_drug.len(), drug_count);
    unsafe {
        amr_v3_collect_genotype_profile_detail_avx512(
            bacteria.profiles.as_ptr(),
            bacteria.counts.as_ptr(),
            bacteria.nonzero_lanes_by_id.as_ptr(),
            bacteria.counts.len(),
            drug_count,
            bacteria.records,
            potency_by_drug.as_ptr(),
            mic_baseline_by_drug.as_ptr(),
            mic_lt2_threshold_by_drug.as_ptr(),
            sum_by_drug.as_mut_ptr(),
            positive_by_drug.as_mut_ptr(),
            mic_sum_by_drug.as_mut_ptr(),
            mic_lt2_by_drug.as_mut_ptr(),
        )
    }
}

#[cfg(not(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
)))]
fn collect_bacteria_profile_detail_avx512(
    bacteria: &BacteriaGenotypes,
    drug_count: usize,
    potency_by_drug: &[f64],
    mic_baseline_by_drug: &[f64],
    mic_lt2_threshold_by_drug: &[f64],
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
    mic_sum_by_drug: &mut [f64],
    mic_lt2_by_drug: &mut [u64],
) -> u64 {
    collect_bacteria_profile_detail_scalar(
        bacteria,
        drug_count,
        potency_by_drug,
        mic_baseline_by_drug,
        mic_lt2_threshold_by_drug,
        sum_by_drug,
        positive_by_drug,
        mic_sum_by_drug,
        mic_lt2_by_drug,
    )
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
fn collect_bacteria_profile_summary_avx512(
    bacteria: &BacteriaGenotypes,
    drug_count: usize,
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
) -> u64 {
    debug_assert_eq!(bacteria.profiles.len(), bacteria.counts.len() * drug_count);
    debug_assert_eq!(sum_by_drug.len(), drug_count);
    debug_assert_eq!(positive_by_drug.len(), drug_count);
    unsafe {
        amr_v3_collect_genotype_profile_summary_avx512(
            bacteria.profiles.as_ptr(),
            bacteria.counts.as_ptr(),
            bacteria.counts.len(),
            drug_count,
            sum_by_drug.as_mut_ptr(),
            positive_by_drug.as_mut_ptr(),
        )
    }
}

#[cfg(not(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
)))]
fn collect_bacteria_profile_summary_avx512(
    bacteria: &BacteriaGenotypes,
    drug_count: usize,
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
) -> u64 {
    collect_bacteria_profile_summary_scalar(bacteria, drug_count, sum_by_drug, positive_by_drug)
}

fn collect_compact_microbiome_profile_summary_scalar(
    compact_profiles: &[u16],
    lookup_offsets: &[u32],
    lookup_values: &[f64],
    counts: &[u64],
    drug_count: usize,
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
) -> u64 {
    debug_assert_eq!(compact_profiles.len(), counts.len() * drug_count);
    debug_assert_eq!(lookup_offsets.len(), drug_count);
    debug_assert_eq!(sum_by_drug.len(), drug_count);
    debug_assert_eq!(positive_by_drug.len(), drug_count);
    let mut positive_records = 0u64;
    for (profile_idx, &count) in counts.iter().enumerate() {
        if count == 0 {
            continue;
        }
        let compact = &compact_profiles[profile_idx * drug_count..(profile_idx + 1) * drug_count];
        let mut profile_positive = false;
        for drug in 0..drug_count {
            let value = lookup_values[lookup_offsets[drug] as usize + compact[drug] as usize];
            sum_by_drug[drug] += value * count as f64;
            positive_by_drug[drug] += u64::from(value > 0.0) * count;
            profile_positive |= value > 0.0;
        }
        positive_records += u64::from(profile_positive) * count;
    }
    positive_records
}

fn collect_compact_microbiome_profile_detail_scalar(
    compact_profiles: &[u16],
    lookup_offsets: &[u32],
    lookup_values: &[f64],
    counts: &[u64],
    drug_count: usize,
    majority_threshold_normalized: f64,
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
) -> [u64; 2] {
    debug_assert_eq!(compact_profiles.len(), counts.len() * drug_count);
    debug_assert_eq!(lookup_offsets.len(), drug_count);
    debug_assert_eq!(sum_by_drug.len(), drug_count);
    debug_assert_eq!(positive_by_drug.len(), drug_count);
    let mut positive_records = 0u64;
    let mut majority_records = 0u64;
    for (profile_idx, &count) in counts.iter().enumerate() {
        if count == 0 {
            continue;
        }
        let compact = &compact_profiles[profile_idx * drug_count..(profile_idx + 1) * drug_count];
        let mut profile_positive = false;
        let mut profile_majority = false;
        for drug in 0..drug_count {
            let value = lookup_values[lookup_offsets[drug] as usize + compact[drug] as usize];
            sum_by_drug[drug] += value * count as f64;
            positive_by_drug[drug] += u64::from(value > 0.0) * count;
            profile_positive |= value > 0.0;
            profile_majority |= value > 0.0 && value >= majority_threshold_normalized;
        }
        positive_records += u64::from(profile_positive) * count;
        majority_records += u64::from(profile_majority) * count;
    }
    [positive_records, majority_records]
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
fn collect_compact_microbiome_profile_summary_avx512(
    compact_profiles: &[u16],
    lookup_offsets: &[u32],
    lookup_values: &[f64],
    counts: &[u64],
    drug_count: usize,
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
) -> u64 {
    debug_assert_eq!(compact_profiles.len(), counts.len() * drug_count);
    debug_assert_eq!(lookup_offsets.len(), drug_count);
    debug_assert_eq!(sum_by_drug.len(), drug_count);
    debug_assert_eq!(positive_by_drug.len(), drug_count);
    unsafe {
        amr_v3_collect_compact_microbiome_profile_summary_avx512(
            compact_profiles.as_ptr(),
            lookup_offsets.as_ptr(),
            lookup_values.as_ptr(),
            counts.as_ptr(),
            counts.len(),
            drug_count,
            sum_by_drug.as_mut_ptr(),
            positive_by_drug.as_mut_ptr(),
        )
    }
}

#[cfg(not(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
)))]
fn collect_compact_microbiome_profile_summary_avx512(
    compact_profiles: &[u16],
    lookup_offsets: &[u32],
    lookup_values: &[f64],
    counts: &[u64],
    drug_count: usize,
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
) -> u64 {
    collect_compact_microbiome_profile_summary_scalar(
        compact_profiles,
        lookup_offsets,
        lookup_values,
        counts,
        drug_count,
        sum_by_drug,
        positive_by_drug,
    )
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
fn collect_compact_microbiome_profile_detail_avx512(
    compact_profiles: &[u16],
    lookup_offsets: &[u32],
    lookup_values: &[f64],
    counts: &[u64],
    drug_count: usize,
    majority_threshold_normalized: f64,
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
) -> [u64; 2] {
    debug_assert_eq!(compact_profiles.len(), counts.len() * drug_count);
    debug_assert_eq!(lookup_offsets.len(), drug_count);
    debug_assert_eq!(sum_by_drug.len(), drug_count);
    debug_assert_eq!(positive_by_drug.len(), drug_count);
    let mut majority_records = 0u64;
    let positive_records = unsafe {
        amr_v3_collect_compact_microbiome_profile_detail_avx512(
            compact_profiles.as_ptr(),
            lookup_offsets.as_ptr(),
            lookup_values.as_ptr(),
            counts.as_ptr(),
            counts.len(),
            drug_count,
            majority_threshold_normalized,
            sum_by_drug.as_mut_ptr(),
            positive_by_drug.as_mut_ptr(),
            &mut majority_records,
        )
    };
    [positive_records, majority_records]
}

#[cfg(not(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
)))]
fn collect_compact_microbiome_profile_detail_avx512(
    compact_profiles: &[u16],
    lookup_offsets: &[u32],
    lookup_values: &[f64],
    counts: &[u64],
    drug_count: usize,
    majority_threshold_normalized: f64,
    sum_by_drug: &mut [f64],
    positive_by_drug: &mut [u64],
) -> [u64; 2] {
    collect_compact_microbiome_profile_detail_scalar(
        compact_profiles,
        lookup_offsets,
        lookup_values,
        counts,
        drug_count,
        majority_threshold_normalized,
        sum_by_drug,
        positive_by_drug,
    )
}

#[derive(Debug)]
pub struct ResistanceGenotypeTable {
    compartment: ResistanceCompartment,
    drug_count: usize,
    profile_scale: f64,
    bacteria: Vec<BacteriaGenotypes>,
    track_infection_context: bool,
    collect_genotype_detail: bool,
    pair_potency: Vec<f64>,
    mic_baseline_by_pair: Vec<f64>,
    mic_lt2_threshold_by_pair: Vec<f64>,
    // Hospital-acquired acquisition-context plane: each lane contributes its
    // exact u16-grid stored-value numerator (`current_v1_resistance_numerator`)
    // and the plane sums checked integer numerators, so the stock is exact
    // under every history, partition, and reduction order, mirroring the S67
    // pattern. Membership is the acquisition context
    // (hospital-acquired flag), above-epsilon records only — not the S67
    // current-hospitalized location rule. Conversion to f64 happens once at
    // the publication boundary.
    hospital_acquired_sum_q_by_pair: Vec<u64>,
    hospitalized_positive_by_pair: Vec<u64>,
    // Official v1 `ed0243b4` `any_r_sum_by_bacteria_drug_hospital` (S67): each
    // lane contributes its exact u16-grid stored `any_r` numerator, and the
    // plane sums checked integer numerators, so the stock is exact under
    // every history, partition, and reduction order.
    // Membership is the current hospitalized location (not acquisition
    // context), above-epsilon records only. S67 is a required retained plane
    // tracked independently of the optional contextual planes.
    hospitalized_sum_q_by_pair: Vec<u64>,
    hospital_acquired_sum_q_delta_by_pair: Vec<i64>,
    hospitalized_positive_delta_by_pair: Vec<i64>,
    hospitalized_sum_q_delta_by_pair: Vec<i64>,
    context_dirty_words: Vec<u64>,
    track_hospitalized_sum: bool,
}

// A snapshot borrows the table immutably, so an ID cannot be reclaimed
// or rebound while its projection is cached. Collisions only cost a refill.
// All profile masks in this table are bounded to 64 drugs.
pub(crate) struct InfectionSnapshot<'a> {
    table: &'a ResistanceGenotypeTable,
    detail: bool,
    slots: [StoredProfile; 8],
}

#[derive(Clone, Copy)]
pub(crate) struct StoredProfile {
    key: Option<(usize, GenotypeProfileId)>,
    pub(crate) positive: u64,
    pub(crate) numerators: [u16; 64],
    mic: [f64; 64],
    lt2: [u64; 64],
}

impl StoredProfile {
    // Add once per record in original slab order. Weighting by counts
    // would change rounding, even for a repeated all-zero profile.
    #[inline]
    pub(crate) fn add_detail(&self, sums: &mut [f64], counts: &mut [u64]) {
        for (sum, &mic) in sums.iter_mut().zip(&self.mic) {
            *sum += mic;
        }
        for (count, &lt2) in counts.iter_mut().zip(&self.lt2) {
            *count += lt2;
        }
    }
}

impl<'a> InfectionSnapshot<'a> {
    pub(crate) fn new(table: &'a ResistanceGenotypeTable, detail: bool) -> Self {
        Self {
            table,
            detail,
            slots: [StoredProfile {
                key: None,
                positive: 0,
                numerators: [0; 64],
                mic: [0.0; 64],
                lt2: [0; 64],
            }; 8],
        }
    }

    #[inline]
    pub(crate) fn get(&mut self, bacteria: usize, id: GenotypeProfileId) -> &StoredProfile {
        let index = id.as_usize() % self.slots.len();
        let slot = &mut self.slots[index];
        if slot.key != Some((bacteria, id)) {
            let table = self.table;
            let profile = table.profile(bacteria, id);
            let width = table.drug_count;
            let start = bacteria * width;
            slot.key = Some((bacteria, id));
            // Numerators are read only through this mask. A stale lane
            // from a previous key can never be selected.
            slot.positive = 0;
            if self.detail {
                slot.mic[..width]
                    .copy_from_slice(&table.mic_baseline_by_pair[start..start + width]);
                for (drug, lt2) in slot.lt2[..width].iter_mut().enumerate() {
                    let pair = start + drug;
                    *lt2 = u64::from(
                        table.pair_potency[pair] > 0.5
                            && table.mic_lt2_threshold_by_pair[pair] > 0.0,
                    );
                }
            }
            let mut lanes = table.bacteria[bacteria].nonzero_lanes_by_id[id.as_usize()];
            while lanes != 0 {
                let drug = lanes.trailing_zeros() as usize;
                lanes &= lanes - 1;
                let q = current_v1_resistance_numerator(profile[drug]);
                if q == 0 {
                    continue;
                }
                slot.positive |= 1u64 << drug;
                slot.numerators[drug] = q;
                if self.detail {
                    let pair = start + drug;
                    let potency = table.pair_potency[pair];
                    let value = f64::from(q) / f64::from(u16::MAX);
                    slot.mic[drug] = standardized_mic(value, potency);
                    slot.lt2[drug] =
                        u64::from(potency > 0.5 && value < table.mic_lt2_threshold_by_pair[pair]);
                }
            }
        }
        slot
    }
}

impl ResistanceGenotypeTable {
    pub fn new(program: &V3ScientificProgram, compartment: ResistanceCompartment) -> Self {
        let recompute_summary = std::env::var("AMR_V3_GENOTYPE_RECOMPUTE_SUMMARY")
            .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
            .unwrap_or(true);
        Self::new_with_summary_mode(program, compartment, !recompute_summary)
    }

    fn new_with_summary_mode(
        program: &V3ScientificProgram,
        compartment: ResistanceCompartment,
        maintain_incremental_summary: bool,
    ) -> Self {
        let pair_count = program
            .bacteria_count()
            .checked_mul(program.drug_count())
            .expect("v3 contextual resistance pair count overflowed");
        let context_pair_count = if compartment == ResistanceCompartment::Infection {
            pair_count
        } else {
            0
        };
        let pair_potency = if compartment == ResistanceCompartment::Infection {
            program.pair_potency().to_vec()
        } else {
            Vec::new()
        };
        let mic_baseline_by_pair = pair_potency.iter().copied().map(mic_baseline).collect();
        let mic_lt2_threshold_by_pair = pair_potency
            .iter()
            .copied()
            .map(mic_lt2_threshold)
            .collect();
        let mut table = Self {
            compartment,
            drug_count: program.drug_count(),
            profile_scale: if compartment == ResistanceCompartment::Microbiome {
                program.max_resistance_level()
            } else {
                1.0
            },
            bacteria: (0..program.bacteria_count())
                .map(|_| BacteriaGenotypes::new(program.drug_count(), maintain_incremental_summary))
                .collect(),
            track_infection_context: compartment == ResistanceCompartment::Infection,
            collect_genotype_detail: false,
            pair_potency,
            mic_baseline_by_pair,
            mic_lt2_threshold_by_pair,
            hospital_acquired_sum_q_by_pair: vec![0; context_pair_count],
            hospitalized_positive_by_pair: vec![0; context_pair_count],
            hospitalized_sum_q_by_pair: vec![0; context_pair_count],
            hospital_acquired_sum_q_delta_by_pair: vec![0; context_pair_count],
            hospitalized_positive_delta_by_pair: vec![0; context_pair_count],
            hospitalized_sum_q_delta_by_pair: vec![0; context_pair_count],
            context_dirty_words: vec![0; context_pair_count.div_ceil(u64::BITS as usize)],
            track_hospitalized_sum: compartment == ResistanceCompartment::Infection,
        };
        for bacteria_idx in 0..program.bacteria_count() {
            table.intern_canonical_mask(program, bacteria_idx, 0);
        }
        table
    }

    pub(crate) fn set_infection_context_tracking(&mut self, enabled: bool) {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Infection);
        debug_assert_eq!(self.record_count(), 0);
        self.track_infection_context = enabled;
    }

    /// S67 tracking follows the retained resistance-output
    /// requirement, independently of the optional contextual planes.
    pub(crate) fn set_hospitalized_sum_tracking(&mut self, enabled: bool) {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Infection);
        debug_assert_eq!(self.record_count(), 0);
        self.track_hospitalized_sum = enabled;
    }

    pub(crate) fn set_genotype_detail_collection(&mut self, enabled: bool) {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Infection);
        self.collect_genotype_detail = enabled;
    }

    #[inline]
    pub fn compartment(&self) -> ResistanceCompartment {
        self.compartment
    }

    #[inline]
    pub fn drug_count(&self) -> usize {
        self.drug_count
    }

    #[inline]
    pub fn bacteria_count(&self) -> usize {
        self.bacteria.len()
    }

    #[inline]
    fn mark_context_pair_dirty(&mut self, pair: usize) {
        self.context_dirty_words[pair / u64::BITS as usize] |= 1u64 << (pair % u64::BITS as usize);
    }

    fn update_context_profile(
        &mut self,
        bacteria_idx: usize,
        id: GenotypeProfileId,
        context: InfectionProfileContext,
        add: bool,
    ) {
        // The optional acquisition and location planes
        // follow `track_infection_context`; the required S67 numerator plane
        // follows `track_hospitalized_sum` independently.
        let track_optional_hospitalized = context.hospitalized && self.track_infection_context;
        let track_s67 = context.hospitalized && self.track_hospitalized_sum;
        if !((context.hospital_acquired && self.track_infection_context)
            || track_optional_hospitalized
            || track_s67)
        {
            return;
        }
        let profile_start = id.as_usize() * self.drug_count;
        let mut lanes = self.bacteria[bacteria_idx].nonzero_lanes_by_id[id.as_usize()];
        while lanes != 0 {
            let drug = lanes.trailing_zeros() as usize;
            lanes &= lanes - 1;
            let value = self.bacteria[bacteria_idx].profiles[profile_start + drug];
            let pair = bacteria_idx * self.drug_count + drug;
            let mut changed = false;
            if context.hospital_acquired && self.track_infection_context {
                // Exact u16-grid stored-value numerator, mirroring the S67
                // checked-integer pattern: the stock can
                // never drift negative or fractional by cancellation.
                let numerator = i64::from(current_v1_resistance_numerator(value));
                if add {
                    self.hospital_acquired_sum_q_by_pair[pair] = self
                        .hospital_acquired_sum_q_by_pair[pair]
                        .checked_add(numerator as u64)
                        .expect("v3 hospital-acquired numerator stock overflow");
                    self.hospital_acquired_sum_q_delta_by_pair[pair] = self
                        .hospital_acquired_sum_q_delta_by_pair[pair]
                        .checked_add(numerator)
                        .expect("v3 hospital-acquired numerator delta overflow");
                } else {
                    self.hospital_acquired_sum_q_by_pair[pair] = self
                        .hospital_acquired_sum_q_by_pair[pair]
                        .checked_sub(numerator as u64)
                        .expect("v3 hospital-acquired numerator stock underflow");
                    self.hospital_acquired_sum_q_delta_by_pair[pair] = self
                        .hospital_acquired_sum_q_delta_by_pair[pair]
                        .checked_sub(numerator)
                        .expect("v3 hospital-acquired numerator delta underflow");
                }
                changed |= numerator != 0;
            }
            if track_optional_hospitalized && value > 0.0 {
                if add {
                    self.hospitalized_positive_by_pair[pair] = self.hospitalized_positive_by_pair
                        [pair]
                        .checked_add(1)
                        .expect("v3 hospitalized resistance stock overflow");
                    self.hospitalized_positive_delta_by_pair[pair] = self
                        .hospitalized_positive_delta_by_pair[pair]
                        .checked_add(1)
                        .expect("v3 hospitalized resistance delta overflow");
                } else {
                    self.hospitalized_positive_by_pair[pair] = self.hospitalized_positive_by_pair
                        [pair]
                        .checked_sub(1)
                        .expect("v3 hospitalized resistance stock underflow");
                    self.hospitalized_positive_delta_by_pair[pair] = self
                        .hospitalized_positive_delta_by_pair[pair]
                        .checked_sub(1)
                        .expect("v3 hospitalized resistance delta underflow");
                }
                changed = true;
            }
            if track_s67 && value > 0.0 {
                // Exact u16-grid stored-value numerator; a zero lane would
                // contribute 0 and is already excluded by the guard.
                let numerator = i64::from(current_v1_resistance_numerator(value));
                if add {
                    self.hospitalized_sum_q_by_pair[pair] = self.hospitalized_sum_q_by_pair[pair]
                        .checked_add(numerator as u64)
                        .expect("v3 S67 numerator stock overflow");
                    self.hospitalized_sum_q_delta_by_pair[pair] = self
                        .hospitalized_sum_q_delta_by_pair[pair]
                        .checked_add(numerator)
                        .expect("v3 S67 numerator delta overflow");
                } else {
                    self.hospitalized_sum_q_by_pair[pair] = self.hospitalized_sum_q_by_pair[pair]
                        .checked_sub(numerator as u64)
                        .expect("v3 S67 numerator stock underflow");
                    self.hospitalized_sum_q_delta_by_pair[pair] = self
                        .hospitalized_sum_q_delta_by_pair[pair]
                        .checked_sub(numerator)
                        .expect("v3 S67 numerator delta underflow");
                }
                changed = true;
            }
            if changed {
                self.mark_context_pair_dirty(pair);
            }
        }
    }

    fn update_context_transition(
        &mut self,
        bacteria_idx: usize,
        old_id: GenotypeProfileId,
        next_id: GenotypeProfileId,
        context: InfectionProfileContext,
    ) {
        // Keep the two tracking flags independent, as in `update_context_profile`.
        let track_optional_hospitalized = context.hospitalized && self.track_infection_context;
        let track_s67 = context.hospitalized && self.track_hospitalized_sum;
        if old_id == next_id
            || !((context.hospital_acquired && self.track_infection_context)
                || track_optional_hospitalized
                || track_s67)
        {
            return;
        }
        let old_start = old_id.as_usize() * self.drug_count;
        let next_start = next_id.as_usize() * self.drug_count;
        let mut lanes = self.bacteria[bacteria_idx].nonzero_lanes_by_id[old_id.as_usize()]
            | self.bacteria[bacteria_idx].nonzero_lanes_by_id[next_id.as_usize()];
        while lanes != 0 {
            let drug = lanes.trailing_zeros() as usize;
            lanes &= lanes - 1;
            let old = self.bacteria[bacteria_idx].profiles[old_start + drug];
            let new = self.bacteria[bacteria_idx].profiles[next_start + drug];
            let pair = bacteria_idx * self.drug_count + drug;
            let mut changed = false;
            if context.hospital_acquired && self.track_infection_context {
                // Exact integer transition: q(new) - q(old) on the u16 grid,
                // mirroring the S67 transition.
                let sum_delta = i64::from(current_v1_resistance_numerator(new))
                    - i64::from(current_v1_resistance_numerator(old));
                if sum_delta >= 0 {
                    self.hospital_acquired_sum_q_by_pair[pair] = self
                        .hospital_acquired_sum_q_by_pair[pair]
                        .checked_add(sum_delta as u64)
                        .expect("v3 hospital-acquired numerator stock overflow");
                } else {
                    self.hospital_acquired_sum_q_by_pair[pair] = self
                        .hospital_acquired_sum_q_by_pair[pair]
                        .checked_sub(sum_delta.unsigned_abs())
                        .expect("v3 hospital-acquired numerator stock underflow");
                }
                self.hospital_acquired_sum_q_delta_by_pair[pair] = self
                    .hospital_acquired_sum_q_delta_by_pair[pair]
                    .checked_add(sum_delta)
                    .expect("v3 hospital-acquired numerator delta overflow");
                changed |= sum_delta != 0;
            }
            if track_optional_hospitalized {
                let delta = i64::from(new > 0.0) - i64::from(old > 0.0);
                if delta > 0 {
                    self.hospitalized_positive_by_pair[pair] = self.hospitalized_positive_by_pair
                        [pair]
                        .checked_add(delta as u64)
                        .expect("v3 hospitalized resistance stock overflow");
                } else if delta < 0 {
                    self.hospitalized_positive_by_pair[pair] = self.hospitalized_positive_by_pair
                        [pair]
                        .checked_sub(delta.unsigned_abs())
                        .expect("v3 hospitalized resistance stock underflow");
                }
                self.hospitalized_positive_delta_by_pair[pair] = self
                    .hospitalized_positive_delta_by_pair[pair]
                    .checked_add(delta)
                    .expect("v3 hospitalized resistance delta overflow");
                changed |= delta != 0;
            }
            if track_s67 {
                // Exact integer transition: q(new) - q(old) on the u16 grid.
                // Per-pair per-day deltas are bounded by (records per pair)
                // x 65535 << i64::MAX, so the checked i64 delta is exact.
                let sum_delta = i64::from(current_v1_resistance_numerator(new))
                    - i64::from(current_v1_resistance_numerator(old));
                if sum_delta >= 0 {
                    self.hospitalized_sum_q_by_pair[pair] = self.hospitalized_sum_q_by_pair[pair]
                        .checked_add(sum_delta as u64)
                        .expect("v3 S67 numerator stock overflow");
                } else {
                    self.hospitalized_sum_q_by_pair[pair] = self.hospitalized_sum_q_by_pair[pair]
                        .checked_sub(sum_delta.unsigned_abs())
                        .expect("v3 S67 numerator stock underflow");
                }
                self.hospitalized_sum_q_delta_by_pair[pair] = self.hospitalized_sum_q_delta_by_pair
                    [pair]
                    .checked_add(sum_delta)
                    .expect("v3 S67 numerator delta overflow");
                changed |= sum_delta != 0;
            }
            if changed {
                self.mark_context_pair_dirty(pair);
            }
        }
    }

    pub fn activate_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
    ) -> GenotypeProfileId {
        let id = self.intern_canonical_mask(program, bacteria_idx, mask);
        self.bacteria[bacteria_idx].activate_count(id, 1, self.drug_count);
        id
    }

    pub(crate) fn activate_mask_with_context(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
        context: InfectionProfileContext,
    ) -> GenotypeProfileId {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Infection);
        let id = self.activate_mask(program, bacteria_idx, mask);
        self.update_context_profile(bacteria_idx, id, context, true);
        id
    }

    /// Register the canonical profile owned by a newly created infection
    /// record in the reference class implied by its initial level.
    ///
    /// Above-EPS records drive the active summary and context planes.
    /// Lingering records own only a retained lifetime reference; they remain
    /// addressable without entering any active observation plane.
    pub(crate) fn register_new_infection_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
        active: bool,
        context: InfectionProfileContext,
    ) -> GenotypeProfileId {
        assert_eq!(
            self.compartment,
            ResistanceCompartment::Infection,
            "new infection profiles require the infection genotype table"
        );
        if active {
            self.activate_mask_with_context(program, bacteria_idx, mask, context)
        } else {
            let id = self.intern_canonical_mask(program, bacteria_idx, mask);
            self.retain_profile(bacteria_idx, id);
            id
        }
    }

    pub fn activate_mask_count(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
        count: u64,
    ) -> GenotypeProfileId {
        let id = self.intern_canonical_mask(program, bacteria_idx, mask);
        self.bacteria[bacteria_idx].activate_count(id, count, self.drug_count);
        id
    }

    pub fn activate_profile(&mut self, bacteria_idx: usize, profile: &[f64]) -> GenotypeProfileId {
        self.assert_bacteria(bacteria_idx);
        let id = self.bacteria[bacteria_idx].intern_profile(profile, self.drug_count);
        self.bacteria[bacteria_idx].activate_count(id, 1, self.drug_count);
        id
    }

    pub fn deactivate(&mut self, bacteria_idx: usize, id: GenotypeProfileId) {
        self.assert_profile(bacteria_idx, id);
        self.bacteria[bacteria_idx].deactivate(id, self.drug_count);
    }

    pub(crate) fn deactivate_with_context(
        &mut self,
        bacteria_idx: usize,
        id: GenotypeProfileId,
        context: InfectionProfileContext,
    ) {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Infection);
        self.assert_profile(bacteria_idx, id);
        self.update_context_profile(bacteria_idx, id, context, false);
        self.bacteria[bacteria_idx].deactivate(id, self.drug_count);
    }

    pub(crate) fn set_profile_hospitalized(
        &mut self,
        bacteria_idx: usize,
        id: GenotypeProfileId,
        hospitalized: bool,
    ) {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Infection);
        self.assert_profile(bacteria_idx, id);
        self.update_context_profile(
            bacteria_idx,
            id,
            InfectionProfileContext {
                hospital_acquired: false,
                hospitalized: true,
            },
            hospitalized,
        );
    }

    /// Keeps a profile addressable for a cold scientific snapshot without
    /// counting that snapshot as an active infection or calibration record.
    pub fn retain_profile(&mut self, bacteria_idx: usize, id: GenotypeProfileId) {
        self.assert_profile(bacteria_idx, id);
        let retained = &mut self.bacteria[bacteria_idx].retained_refs[id.as_usize()];
        *retained = retained
            .checked_add(1)
            .expect("v3 retained genotype reference overflow");
    }

    /// Test helper for the profile's active and retained reference counts.
    #[cfg(test)]
    pub(crate) fn active_and_retained_counts(
        &self,
        bacteria_idx: usize,
        id: GenotypeProfileId,
    ) -> (u64, u64) {
        self.assert_profile(bacteria_idx, id);
        (
            self.bacteria[bacteria_idx].counts[id.as_usize()],
            self.bacteria[bacteria_idx].retained_refs[id.as_usize()],
        )
    }

    /// Activate the existing ID with its stored resistance vector. Update the active
    /// count, records, incremental resistance and MIC summaries, and membership
    /// in the hospital and acquisition contexts.
    pub(crate) fn activate_id_with_context(
        &mut self,
        bacteria_idx: usize,
        id: GenotypeProfileId,
        context: InfectionProfileContext,
    ) {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Infection);
        self.assert_profile(bacteria_idx, id);
        self.bacteria[bacteria_idx].activate_count(id, 1, self.drug_count);
        self.update_context_profile(bacteria_idx, id, context, true);
    }

    /// Retain the existing profile ID before removing its active count, records,
    /// incremental summary and hospital and acquisition context membership.
    /// The slab keeps a valid reference even when it was the last active owner.
    pub(crate) fn demote_active_to_retained(
        &mut self,
        bacteria_idx: usize,
        id: GenotypeProfileId,
        context: InfectionProfileContext,
    ) {
        self.retain_profile(bacteria_idx, id);
        self.deactivate_with_context(bacteria_idx, id, context);
    }

    /// Activate the retained profile with its stored vector under the current
    /// context before releasing the slab's retained reference. Restore count,
    /// records, summary and context membership. Callers assert the ID is unchanged.
    pub(crate) fn promote_retained_to_active(
        &mut self,
        bacteria_idx: usize,
        id: GenotypeProfileId,
        context: InfectionProfileContext,
    ) {
        self.activate_id_with_context(bacteria_idx, id, context);
        self.release_profile(bacteria_idx, id);
    }

    /// Apply the active `transition_mask` derivation to a lingering record.
    /// Use the canonical ID or the raise-only `max(old, canonical)` profile,
    /// keeping the old ID if it already dominates. Retain the result before
    /// releasing the old slab reference. Active counts, records, sums, MIC,
    /// context and mechanism planes stay unchanged.
    pub(crate) fn transition_retained_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        old_id: GenotypeProfileId,
        next_mask: u64,
        raise_only: bool,
    ) -> GenotypeProfileId {
        let next_id =
            self.derive_transition_id(program, bacteria_idx, old_id, next_mask, raise_only);
        if next_id != old_id {
            self.retain_profile(bacteria_idx, next_id);
            self.release_profile(bacteria_idx, old_id);
        }
        next_id
    }

    pub fn release_profile(&mut self, bacteria_idx: usize, id: GenotypeProfileId) {
        self.assert_profile(bacteria_idx, id);
        let retained = &mut self.bacteria[bacteria_idx].retained_refs[id.as_usize()];
        assert!(
            *retained != 0,
            "cannot release an unretained genotype profile"
        );
        *retained -= 1;
    }

    pub fn transition_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        old_id: GenotypeProfileId,
        next_mask: u64,
        raise_only: bool,
    ) -> GenotypeProfileId {
        self.assert_profile(bacteria_idx, old_id);
        assert!(
            self.bacteria[bacteria_idx].counts[old_id.as_usize()] > 0,
            "cannot transition an empty genotype profile"
        );
        let next_id =
            self.derive_transition_id(program, bacteria_idx, old_id, next_mask, raise_only);
        self.bacteria[bacteria_idx].transition(old_id, next_id, self.drug_count);
        next_id
    }

    /// Both active and retained records use this derivation without changing
    /// reference counts. Use the canonical ID for `next_mask` if `raise_only` is
    /// false or the canonical vector dominates every old lane. Otherwise intern
    /// the component-wise `max(old, canonical)`. This may return the old ID
    /// when its vector already dominates.
    fn derive_transition_id(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        old_id: GenotypeProfileId,
        next_mask: u64,
        raise_only: bool,
    ) -> GenotypeProfileId {
        let canonical_id = self.intern_canonical_mask(program, bacteria_idx, next_mask);
        if !raise_only {
            return canonical_id;
        }
        let old_profile = self.profile(bacteria_idx, old_id);
        let canonical_profile = self.profile(bacteria_idx, canonical_id);
        if old_profile
            .iter()
            .zip(canonical_profile)
            .all(|(&old, &new)| old <= new)
        {
            canonical_id
        } else {
            let mut raised = Vec::with_capacity(self.drug_count);
            raised.extend(
                old_profile
                    .iter()
                    .zip(canonical_profile)
                    .map(|(&old, &new)| old.max(new)),
            );
            self.bacteria[bacteria_idx].intern_profile(&raised, self.drug_count)
        }
    }

    pub(crate) fn transition_mask_with_context(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        old_id: GenotypeProfileId,
        next_mask: u64,
        raise_only: bool,
        context: InfectionProfileContext,
    ) -> GenotypeProfileId {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Infection);
        let next_id = self.transition_mask(program, bacteria_idx, old_id, next_mask, raise_only);
        self.update_context_transition(bacteria_idx, old_id, next_id, context);
        next_id
    }

    pub fn transition_canonical_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        old_id: GenotypeProfileId,
        old_mask: u64,
        next_mask: u64,
    ) -> GenotypeProfileId {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Microbiome);
        debug_assert_eq!(
            old_id,
            self.intern_canonical_mask(program, bacteria_idx, old_mask)
        );
        let next_id = self.intern_canonical_mask(program, bacteria_idx, next_mask);
        self.bacteria[bacteria_idx].transition(old_id, next_id, self.drug_count);
        next_id
    }

    pub fn intern_canonical_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
    ) -> GenotypeProfileId {
        self.assert_program(program);
        self.assert_bacteria(bacteria_idx);
        intern_canonical_mask(
            &mut self.bacteria[bacteria_idx],
            program,
            bacteria_idx,
            mask,
            self.compartment,
            self.drug_count,
        )
    }

    #[inline]
    pub fn profile(&self, bacteria_idx: usize, id: GenotypeProfileId) -> &[f64] {
        self.assert_profile(bacteria_idx, id);
        self.bacteria[bacteria_idx].profile(id, self.drug_count)
    }

    #[inline]
    pub fn count(&self, bacteria_idx: usize, id: GenotypeProfileId) -> u64 {
        self.assert_profile(bacteria_idx, id);
        self.bacteria[bacteria_idx].counts[id.as_usize()]
    }

    #[inline]
    pub(crate) fn profile_has_any_positive(
        &self,
        bacteria_idx: usize,
        id: GenotypeProfileId,
    ) -> bool {
        self.profile(bacteria_idx, id)
            .iter()
            .any(|&value| value > 0.0)
    }

    /// Official v1 `ed0243b4` stored-resistance predicate for B10
    /// (`total_with_resistance`): a lane counts only when its STORED
    /// `BoundedResistanceU16` value loads positive — the exact
    /// `load_float(any_r) > 0.0` test at simulation.rs:5532, which is a
    /// nonzero u16-grid numerator, not merely a positive raw lane.
    pub(crate) fn profile_has_any_stored_positive(
        &self,
        bacteria_idx: usize,
        id: GenotypeProfileId,
    ) -> bool {
        self.profile(bacteria_idx, id)
            .iter()
            .any(|&value| current_v1_resistance_numerator(value) > 0)
    }

    pub fn collect_summary(&self) -> ResistanceGenotypeSummary {
        let mut summary = ResistanceGenotypeSummary::new(self.bacteria.len(), self.drug_count);
        self.collect_summary_into(&mut summary);
        summary
    }

    pub fn collect_summary_into(&self, summary: &mut ResistanceGenotypeSummary) {
        self.collect_base_summary_into(summary);
        if self.compartment == ResistanceCompartment::Infection {
            summary
                .hospital_acquired_sum_q_by_pair
                .copy_from_slice(&self.hospital_acquired_sum_q_by_pair);
            summary
                .hospitalized_positive_by_pair
                .copy_from_slice(&self.hospitalized_positive_by_pair);
            summary
                .hospitalized_sum_q_by_pair
                .copy_from_slice(&self.hospitalized_sum_q_by_pair);
        }
    }

    // The checksum observes the raw weighted profile sums in ID order.
    // Schema 6 rebuilds every other lane from stored values in slab order,
    // with its own location tags. Leave those lanes clear for the slab pass.
    pub(crate) fn prepare_infection_snapshot(&mut self, summary: &mut ResistanceGenotypeSummary) {
        debug_assert_eq!(self.compartment, ResistanceCompartment::Infection);
        summary.clear();
        let detail = self.collect_genotype_detail && summary.collects_detail();
        let width = self.drug_count;
        for (index, bacteria) in self.bacteria.iter().enumerate() {
            let sums = &mut summary.sum_by_pair[index * width..(index + 1) * width];
            if !detail && bacteria.maintain_incremental_summary {
                sums.copy_from_slice(&bacteria.sum_by_drug);
            } else {
                for (id, &count) in bacteria.counts.iter().enumerate() {
                    if count == 0 {
                        continue;
                    }
                    let mut lanes = bacteria.nonzero_lanes_by_id[id];
                    while lanes != 0 {
                        let drug = lanes.trailing_zeros() as usize;
                        lanes &= lanes - 1;
                        sums[drug] += bacteria.profiles[id * width + drug] * count as f64;
                    }
                }
            }
            summary.records = summary.records.wrapping_add(bacteria.records);
            summary.profile_cells += width as u64;
        }
        // The previous output row, not the live tracking deltas, defines
        // schema 6 context changes. Consume dirty entries without publishing.
        self.drain_context_deltas(|_| {});
    }

    #[cfg(test)]
    pub(crate) fn collect_runtime_summary_into(&mut self, summary: &mut ResistanceGenotypeSummary) {
        self.collect_summary_into(summary);
        self.drain_context_deltas(|delta| summary.context_deltas.push(delta));
    }

    fn drain_context_deltas(&mut self, mut publish: impl FnMut(ResistanceContextDelta)) {
        if !self.track_infection_context && !self.track_hospitalized_sum {
            return;
        }
        for word_index in 0..self.context_dirty_words.len() {
            let mut dirty = self.context_dirty_words[word_index];
            while dirty != 0 {
                let bit = dirty.trailing_zeros() as usize;
                dirty &= dirty - 1;
                let pair = word_index * u64::BITS as usize + bit;
                if pair >= self.hospital_acquired_sum_q_delta_by_pair.len() {
                    break;
                }
                let hospital_acquired_sum_q =
                    std::mem::replace(&mut self.hospital_acquired_sum_q_delta_by_pair[pair], 0);
                let hospitalized_positive =
                    std::mem::replace(&mut self.hospitalized_positive_delta_by_pair[pair], 0);
                let hospitalized_sum_q =
                    std::mem::replace(&mut self.hospitalized_sum_q_delta_by_pair[pair], 0);
                if hospital_acquired_sum_q != 0
                    || hospitalized_positive != 0
                    || hospitalized_sum_q != 0
                {
                    publish(ResistanceContextDelta {
                        pair: pair
                            .try_into()
                            .expect("v3 contextual resistance pair index overflowed"),
                        hospital_acquired_sum_q,
                        hospitalized_positive,
                        hospitalized_sum_q,
                    });
                }
            }
            self.context_dirty_words[word_index] = 0;
        }
    }

    /// S15/S16 post-rule projection over active infection profiles.
    ///
    /// Active profile counts are the maintained strict-`INFECTION_EPS`
    /// membership, so this avoids a second infection-slab traversal. Only
    /// drugs introduced by `timestep` and meeting the v1 selection-potency
    /// threshold contribute. Resistance is observed through the exact v1
    /// bounded-u16 round trip before the retained fraction is calculated.
    pub(crate) fn collect_potential_activity_into(
        &self,
        program: &V3ScientificProgram,
        timestep: u64,
        minimal_potency_threshold: f64,
        potential: &mut [f64],
        maximum: &mut [f64],
    ) {
        assert_eq!(self.compartment, ResistanceCompartment::Infection);
        assert_eq!(self.bacteria.len(), program.bacteria_count());
        assert_eq!(self.drug_count, program.drug_count());
        assert_eq!(potential.len(), self.bacteria.len());
        assert_eq!(maximum.len(), self.bacteria.len());
        potential.fill(0.0);
        maximum.fill(0.0);
        let max_resistance = program.max_resistance_level();
        for (bacteria_idx, bacteria) in self.bacteria.iter().enumerate() {
            let pair_base = bacteria_idx * self.drug_count;
            for (profile_idx, &count) in bacteria.counts.iter().enumerate() {
                if count == 0 {
                    continue;
                }
                let profile_start = profile_idx * self.drug_count;
                let profile = &bacteria.profiles[profile_start..profile_start + self.drug_count];
                for (drug, &raw_any_r) in profile.iter().enumerate() {
                    let potency = program.pair_potency()[pair_base + drug];
                    if u64::from(program.drug_introduction_day()[drug]) > timestep
                        || potency < minimal_potency_threshold
                    {
                        continue;
                    }
                    let stored_any_r = current_v1_bounded_resistance(raw_any_r);
                    let retained = if max_resistance > 0.0 {
                        (1.0 - stored_any_r / max_resistance).clamp(0.0, 1.0)
                    } else {
                        1.0
                    };
                    let multiplicity = count as f64;
                    potential[bacteria_idx] += potency * retained * multiplicity;
                    maximum[bacteria_idx] += potency * multiplicity;
                }
            }
        }
    }

    fn collect_base_summary_into(&self, summary: &mut ResistanceGenotypeSummary) {
        let pair_count = self.bacteria.len() * self.drug_count;
        assert_eq!(summary.sum_by_pair.len(), pair_count);
        assert_eq!(summary.positive_by_pair.len(), pair_count);
        assert_eq!(summary.hospital_acquired_sum_q_by_pair.len(), pair_count);
        assert_eq!(summary.hospitalized_positive_by_pair.len(), pair_count);
        assert_eq!(summary.hospitalized_sum_q_by_pair.len(), pair_count);
        assert_eq!(
            summary.positive_records_by_bacteria.len(),
            self.bacteria.len()
        );
        assert_eq!(
            summary.majority_records_by_bacteria.len(),
            self.bacteria.len()
        );
        let collect_detail = self.compartment == ResistanceCompartment::Infection
            && self.collect_genotype_detail
            && summary.collects_detail();
        assert_eq!(
            summary.mic_sum_by_pair.len(),
            usize::from(summary.collects_detail()) * pair_count
        );
        assert_eq!(
            summary.mic_lt2_by_pair.len(),
            usize::from(summary.collects_detail()) * pair_count
        );
        summary.clear();
        for (bacteria_idx, bacteria) in self.bacteria.iter().enumerate() {
            let pair_base = bacteria_idx * self.drug_count;
            let positive_records = if collect_detail {
                let range = pair_base..pair_base + self.drug_count;
                let sum_by_drug = &mut summary.sum_by_pair[range.clone()];
                let positive_by_drug = &mut summary.positive_by_pair[range.clone()];
                let mic_sum_by_drug = &mut summary.mic_sum_by_pair[range.clone()];
                let mic_lt2_by_drug = &mut summary.mic_lt2_by_pair[range.clone()];
                let potency_by_drug = &self.pair_potency[range.clone()];
                let mic_baseline_by_drug = &self.mic_baseline_by_pair[range.clone()];
                let mic_lt2_threshold_by_drug = &self.mic_lt2_threshold_by_pair[range];
                if genotype_profile_summary_avx512_available() {
                    collect_bacteria_profile_detail_avx512(
                        bacteria,
                        self.drug_count,
                        potency_by_drug,
                        mic_baseline_by_drug,
                        mic_lt2_threshold_by_drug,
                        sum_by_drug,
                        positive_by_drug,
                        mic_sum_by_drug,
                        mic_lt2_by_drug,
                    )
                } else {
                    collect_bacteria_profile_detail_scalar(
                        bacteria,
                        self.drug_count,
                        potency_by_drug,
                        mic_baseline_by_drug,
                        mic_lt2_threshold_by_drug,
                        sum_by_drug,
                        positive_by_drug,
                        mic_sum_by_drug,
                        mic_lt2_by_drug,
                    )
                }
            } else if bacteria.maintain_incremental_summary {
                summary.sum_by_pair[pair_base..pair_base + self.drug_count]
                    .copy_from_slice(&bacteria.sum_by_drug);
                summary.positive_by_pair[pair_base..pair_base + self.drug_count]
                    .copy_from_slice(&bacteria.positive_by_drug);
                count_bacteria_positive_records(bacteria, self.drug_count)
            } else {
                let sum_by_drug = &mut summary.sum_by_pair[pair_base..pair_base + self.drug_count];
                let positive_by_drug =
                    &mut summary.positive_by_pair[pair_base..pair_base + self.drug_count];
                if genotype_profile_summary_avx512_available() {
                    collect_bacteria_profile_summary_avx512(
                        bacteria,
                        self.drug_count,
                        sum_by_drug,
                        positive_by_drug,
                    )
                } else {
                    collect_bacteria_profile_summary_scalar(
                        bacteria,
                        self.drug_count,
                        sum_by_drug,
                        positive_by_drug,
                    )
                }
            };
            summary.positive_records_by_bacteria[bacteria_idx] = positive_records;
            if self.profile_scale != 1.0 {
                for value in &mut summary.sum_by_pair[pair_base..pair_base + self.drug_count] {
                    *value *= self.profile_scale;
                }
                if self.profile_scale <= f64::EPSILON {
                    summary.positive_by_pair[pair_base..pair_base + self.drug_count].fill(0);
                    summary.positive_records_by_bacteria[bacteria_idx] = 0;
                }
            }
            summary.records = summary.records.wrapping_add(bacteria.records);
            summary.profile_cells += self.drug_count as u64;
        }
    }

    pub fn unique_profile_count(&self) -> usize {
        self.bacteria
            .iter()
            .map(|bacteria| {
                bacteria
                    .occupied
                    .iter()
                    .filter(|&&occupied| occupied)
                    .count()
            })
            .sum()
    }

    pub fn active_profile_count(&self) -> usize {
        self.bacteria
            .iter()
            .map(|bacteria| bacteria.counts.iter().filter(|&&count| count != 0).count())
            .sum()
    }

    pub fn record_count(&self) -> u64 {
        self.bacteria.iter().map(|bacteria| bacteria.records).sum()
    }

    pub(crate) fn resistant_record_count(&self) -> u64 {
        self.bacteria
            .iter()
            .map(|bacteria| count_bacteria_positive_records(bacteria, self.drug_count))
            .sum()
    }

    pub fn resident_profile_bytes(&self) -> usize {
        self.bacteria
            .iter()
            .map(|bacteria| bacteria.profiles.len() * std::mem::size_of::<f64>())
            .sum()
    }

    pub fn reclaim_inactive_profiles(&mut self) -> usize {
        let mut reclaimed = 0usize;
        for bacteria in &mut self.bacteria {
            for id_idx in 0..bacteria.counts.len() {
                if bacteria.occupied[id_idx]
                    && bacteria.counts[id_idx] == 0
                    && bacteria.retained_refs[id_idx] == 0
                {
                    bacteria.release_if_unused(GenotypeProfileId(id_idx as u32), self.drug_count);
                    reclaimed += 1;
                }
            }
        }
        reclaimed
    }

    fn assert_program(&self, program: &V3ScientificProgram) {
        assert_eq!(self.bacteria.len(), program.bacteria_count());
        assert_eq!(self.drug_count, program.drug_count());
    }

    fn assert_bacteria(&self, bacteria_idx: usize) {
        assert!(bacteria_idx < self.bacteria.len());
    }

    fn assert_profile(&self, bacteria_idx: usize, id: GenotypeProfileId) {
        self.assert_bacteria(bacteria_idx);
        assert!(id.as_usize() < self.bacteria[bacteria_idx].counts.len());
        assert!(self.bacteria[bacteria_idx].occupied[id.as_usize()]);
    }
}

#[derive(Debug)]
struct CanonicalMicrobiomeBacteria {
    canonical_by_mask: FastU64Map<GenotypeProfileId>,
    canonical_simple_by_mask: [GenotypeProfileId; SIMPLE_CANONICAL_MASK_SLOTS],
    profile_ids_by_hash: FastU64Map<InlineBucket<GenotypeProfileId>>,
    representative_masks: Vec<u64>,
    compact_profiles: Vec<u16>,
    // One bit per drug whose compact code is nonzero. Rebuilt when a free
    // slot is reused. Counts and all observations stay outside this index.
    coded_drugs: Vec<u64>,
    resistant_by_profile: Vec<bool>,
    // Whether any drug is positive on the stored u16 grid, and whether any
    // reaches the majority threshold. Both follow from the interned values, so
    // the daily capture sums counts by flag instead of testing rows again.
    stored_positive_by_profile: Vec<bool>,
    majority_by_profile: Vec<bool>,
    counts: Vec<u64>,
    occupied: Vec<bool>,
    free_ids: Vec<GenotypeProfileId>,
    canonical_masks_by_id: Vec<InlineBucket<u64>>,
    sum_by_drug: Vec<f64>,
    positive_by_drug: Vec<u64>,
    records: u64,
    resistant_records: u64,
    maintain_incremental_summary: bool,
}

impl CanonicalMicrobiomeBacteria {
    fn new(drug_count: usize, maintain_incremental_summary: bool) -> Self {
        Self {
            canonical_by_mask: HashMap::default(),
            canonical_simple_by_mask: [GenotypeProfileId::INVALID; SIMPLE_CANONICAL_MASK_SLOTS],
            profile_ids_by_hash: HashMap::default(),
            representative_masks: Vec::new(),
            compact_profiles: Vec::new(),
            coded_drugs: Vec::new(),
            resistant_by_profile: Vec::new(),
            stored_positive_by_profile: Vec::new(),
            majority_by_profile: Vec::new(),
            counts: Vec::new(),
            occupied: Vec::new(),
            free_ids: Vec::new(),
            canonical_masks_by_id: Vec::new(),
            sum_by_drug: vec![0.0; drug_count],
            positive_by_drug: vec![0; drug_count],
            records: 0,
            resistant_records: 0,
            maintain_incremental_summary,
        }
    }

    fn count_positive_records(&self, offsets: &[u32], positive: impl Fn(usize) -> bool) -> u64 {
        self.counts
            .iter()
            .enumerate()
            .filter_map(|(profile, &count)| {
                if count == 0 {
                    return None;
                }
                let start = profile * offsets.len();
                let compact = &self.compact_profiles[start..start + offsets.len()];
                offsets
                    .iter()
                    .zip(compact)
                    .any(|(&offset, &lane)| positive(offset as usize + usize::from(lane)))
                    .then_some(count)
            })
            .sum()
    }

    /// Current records whose profile is flagged. Reads no resistance row.
    fn count_flagged_records(&self, flags: &[bool]) -> u64 {
        assert_eq!(
            flags.len(),
            self.counts.len(),
            "profile flag count mismatch"
        );
        self.counts
            .iter()
            .zip(flags)
            .map(|(&count, &flagged)| u64::from(flagged) * count)
            .sum()
    }

    fn intern_profile(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
        flag_owner: &mut Option<Arc<()>>,
    ) -> GenotypeProfileId {
        let drug_count = program.drug_count();
        assert!(drug_count <= u64::BITS as usize);
        let mut compact_profile = [0u16; u64::BITS as usize];
        let coded_drugs = fill_canonical_microbiome_compact_profile(
            program,
            bacteria_idx,
            mask,
            &mut compact_profile[..drug_count],
        );
        let hash = canonical_microbiome_compact_profile_hash(
            program,
            bacteria_idx,
            &compact_profile[..drug_count],
        );
        if let Some(candidates) = self.profile_ids_by_hash.get(&hash) {
            for &candidate in candidates.as_slice() {
                let start = candidate.as_usize() * drug_count;
                if canonical_microbiome_compact_profiles_equal(
                    program,
                    bacteria_idx,
                    &self.compact_profiles[start..start + drug_count],
                    &compact_profile[..drug_count],
                ) {
                    return candidate;
                }
            }
        }

        // Only a new or recycled slot writes flags. Once another program
        // supplies one, a table-wide owner cannot certify all slots.
        if flag_owner
            .as_ref()
            .is_some_and(|owner| !Arc::ptr_eq(owner, program.microbiome_report_key()))
        {
            *flag_owner = None;
        }
        let scale = program.max_resistance_level();
        let majority_threshold = normalized_majority_threshold(program);
        let mut resistant = false;
        let mut stored_positive = false;
        let mut majority = false;
        for drug in 0..drug_count {
            let value = program.canonical_microbiome_resistance(bacteria_idx, drug, mask);
            resistant |= value > 0.0;
            stored_positive |= current_v1_resistance_numerator(value * scale) != 0;
            majority |= value > 0.0 && value >= majority_threshold;
        }

        let id = if let Some(id) = self.free_ids.pop() {
            let id_idx = id.as_usize();
            self.representative_masks[id_idx] = mask;
            let start = id_idx * drug_count;
            self.compact_profiles[start..start + drug_count]
                .copy_from_slice(&compact_profile[..drug_count]);
            self.coded_drugs[id_idx] = coded_drugs;
            self.resistant_by_profile[id_idx] = resistant;
            self.stored_positive_by_profile[id_idx] = stored_positive;
            self.majority_by_profile[id_idx] = majority;
            self.counts[id_idx] = 0;
            self.occupied[id_idx] = true;
            debug_assert!(self.canonical_masks_by_id[id_idx].is_empty());
            id
        } else {
            let id = GenotypeProfileId(
                self.counts
                    .len()
                    .try_into()
                    .expect("v3 microbiome genotype profile id overflow"),
            );
            self.representative_masks.push(mask);
            self.compact_profiles
                .extend_from_slice(&compact_profile[..drug_count]);
            self.coded_drugs.push(coded_drugs);
            self.resistant_by_profile.push(resistant);
            self.stored_positive_by_profile.push(stored_positive);
            self.majority_by_profile.push(majority);
            self.counts.push(0);
            self.occupied.push(true);
            self.canonical_masks_by_id.push(InlineBucket::Empty);
            id
        };
        self.profile_ids_by_hash.entry(hash).or_default().push(id);
        id
    }

    fn intern_canonical_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
        flag_owner: &mut Option<Arc<()>>,
    ) -> GenotypeProfileId {
        let simple_slot = simple_canonical_mask_slot(mask);
        if let Some(slot) = simple_slot {
            let id = self.canonical_simple_by_mask[slot];
            if id.is_valid() {
                return id;
            }
        }
        if let Some(&id) = self.canonical_by_mask.get(&mask) {
            if let Some(slot) = simple_slot {
                self.canonical_simple_by_mask[slot] = id;
            }
            return id;
        }

        let id = self.intern_profile(program, bacteria_idx, mask, flag_owner);
        self.canonical_by_mask.insert(mask, id);
        if let Some(slot) = simple_slot {
            self.canonical_simple_by_mask[slot] = id;
        }
        self.canonical_masks_by_id[id.as_usize()].push(mask);
        id
    }

    fn activate_count(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        id: GenotypeProfileId,
        count: u64,
    ) {
        let id_idx = id.as_usize();
        self.counts[id_idx] = self.counts[id_idx]
            .checked_add(count)
            .expect("v3 microbiome genotype count overflow");
        self.records = self
            .records
            .checked_add(count)
            .expect("v3 microbiome record count overflow");
        if self.resistant_by_profile[id_idx] {
            self.resistant_records = self
                .resistant_records
                .checked_add(count)
                .expect("v3 resistant microbiome record count overflow");
        }
        if !self.maintain_incremental_summary {
            return;
        }
        let mask = self.representative_masks[id_idx];
        for drug in 0..program.drug_count() {
            let value = program.canonical_microbiome_resistance(bacteria_idx, drug, mask);
            self.sum_by_drug[drug] += value * count as f64;
            self.positive_by_drug[drug] += u64::from(value > 0.0) * count;
        }
    }

    fn deactivate(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        id: GenotypeProfileId,
    ) {
        let id_idx = id.as_usize();
        assert!(self.occupied[id_idx]);
        assert!(
            self.counts[id_idx] != 0,
            "cannot deactivate an empty microbiome genotype profile"
        );
        self.counts[id_idx] -= 1;
        self.records -= 1;
        if self.resistant_by_profile[id_idx] {
            self.resistant_records = self
                .resistant_records
                .checked_sub(1)
                .expect("v3 resistant microbiome record count underflow");
        }
        if !self.maintain_incremental_summary {
            return;
        }
        let mask = self.representative_masks[id_idx];
        for drug in 0..program.drug_count() {
            let value = program.canonical_microbiome_resistance(bacteria_idx, drug, mask);
            self.sum_by_drug[drug] -= value;
            self.positive_by_drug[drug] -= u64::from(value > 0.0);
        }
    }

    fn transition(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        old_id: GenotypeProfileId,
        next_id: GenotypeProfileId,
    ) {
        if old_id == next_id {
            return;
        }
        let old_idx = old_id.as_usize();
        let next_idx = next_id.as_usize();
        self.counts[old_idx] -= 1;
        self.counts[next_idx] = self.counts[next_idx]
            .checked_add(1)
            .expect("v3 microbiome genotype count overflow");
        match (
            self.resistant_by_profile[old_idx],
            self.resistant_by_profile[next_idx],
        ) {
            (false, true) => {
                self.resistant_records = self
                    .resistant_records
                    .checked_add(1)
                    .expect("v3 resistant microbiome record count overflow");
            }
            (true, false) => {
                self.resistant_records = self
                    .resistant_records
                    .checked_sub(1)
                    .expect("v3 resistant microbiome record count underflow");
            }
            _ => {}
        }
        if !self.maintain_incremental_summary {
            return;
        }
        let old_mask = self.representative_masks[old_idx];
        let next_mask = self.representative_masks[next_idx];
        for drug in 0..program.drug_count() {
            let old = program.canonical_microbiome_resistance(bacteria_idx, drug, old_mask);
            let new = program.canonical_microbiome_resistance(bacteria_idx, drug, next_mask);
            self.sum_by_drug[drug] += new - old;
            match (old > 0.0, new > 0.0) {
                (false, true) => self.positive_by_drug[drug] += 1,
                (true, false) => self.positive_by_drug[drug] -= 1,
                _ => {}
            }
        }
    }

    fn release_if_unused(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        id: GenotypeProfileId,
    ) {
        let id_idx = id.as_usize();
        if self.counts[id_idx] != 0 || !self.occupied[id_idx] {
            return;
        }
        let profile_start = id_idx * program.drug_count();
        let hash = canonical_microbiome_compact_profile_hash(
            program,
            bacteria_idx,
            &self.compact_profiles[profile_start..profile_start + program.drug_count()],
        );
        let remove_hash_entry = if let Some(candidates) = self.profile_ids_by_hash.get_mut(&hash) {
            candidates.remove(id);
            candidates.is_empty()
        } else {
            false
        };
        if remove_hash_entry {
            self.profile_ids_by_hash.remove(&hash);
        }
        let canonical_masks = std::mem::take(&mut self.canonical_masks_by_id[id_idx]);
        for &mask in canonical_masks.as_slice() {
            if let Some(slot) = simple_canonical_mask_slot(mask) {
                if self.canonical_simple_by_mask[slot] == id {
                    self.canonical_simple_by_mask[slot] = GenotypeProfileId::INVALID;
                }
            }
            if self.canonical_by_mask.get(&mask) == Some(&id) {
                self.canonical_by_mask.remove(&mask);
            }
        }
        self.occupied[id_idx] = false;
        self.free_ids.push(id);
    }
}

/// Majority threshold on the normalized scale of the resistance lookup.
fn normalized_majority_threshold(program: &V3ScientificProgram) -> f64 {
    let scale = program.max_resistance_level();
    if scale <= f64::EPSILON {
        f64::INFINITY
    } else {
        program.microbiome_majority_threshold() / scale
    }
}

#[derive(Debug)]
pub(crate) struct CanonicalMicrobiomeGenotypeTable {
    drug_count: usize,
    profile_scale: f64,
    // Keep the allocation alive even if its program is moved or dropped.
    flag_owner: Option<Arc<()>>,
    majority_threshold_normalized: f64,
    compact_summary_avx512: bool,
    bacteria: Vec<CanonicalMicrobiomeBacteria>,
}

impl CanonicalMicrobiomeGenotypeTable {
    pub(crate) fn new(program: &V3ScientificProgram) -> Self {
        let recompute_summary = std::env::var("AMR_V3_GENOTYPE_RECOMPUTE_SUMMARY")
            .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
            .unwrap_or(true);
        let mut table = Self {
            drug_count: program.drug_count(),
            profile_scale: program.max_resistance_level(),
            flag_owner: Some(Arc::clone(program.microbiome_report_key())),
            majority_threshold_normalized: normalized_majority_threshold(program),
            compact_summary_avx512: genotype_profile_summary_avx512_available()
                && std::env::var("AMR_V3_GENOTYPE_COMPACT_SUMMARY_SCALAR")
                    .map(|value| matches!(value.as_str(), "" | "0" | "false" | "off"))
                    .unwrap_or(true),
            bacteria: (0..program.bacteria_count())
                .map(|_| CanonicalMicrobiomeBacteria::new(program.drug_count(), !recompute_summary))
                .collect(),
        };
        for bacteria in 0..program.bacteria_count() {
            table.intern_canonical_mask(program, bacteria, 0);
        }
        table
    }

    pub(crate) fn activate_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
    ) -> GenotypeProfileId {
        let id = self.intern_canonical_mask(program, bacteria_idx, mask);
        self.bacteria[bacteria_idx].activate_count(program, bacteria_idx, id, 1);
        id
    }

    pub(crate) fn deactivate(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        id: GenotypeProfileId,
    ) {
        self.bacteria[bacteria_idx].deactivate(program, bacteria_idx, id);
    }

    pub(crate) fn transition_canonical_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        old_id: GenotypeProfileId,
        old_mask: u64,
        next_mask: u64,
    ) -> GenotypeProfileId {
        debug_assert_eq!(
            old_id,
            self.intern_canonical_mask(program, bacteria_idx, old_mask)
        );
        let next_id = self.intern_canonical_mask(program, bacteria_idx, next_mask);
        self.bacteria[bacteria_idx].transition(program, bacteria_idx, old_id, next_id);
        next_id
    }

    pub(crate) fn collect_summary_into(
        &self,
        program: &V3ScientificProgram,
        summary: &mut ResistanceGenotypeSummary,
    ) {
        let pair_count = self.bacteria.len() * self.drug_count;
        assert_eq!(summary.sum_by_pair.len(), pair_count);
        assert_eq!(summary.positive_by_pair.len(), pair_count);
        assert_eq!(
            summary.positive_records_by_bacteria.len(),
            self.bacteria.len()
        );
        assert_eq!(
            summary.majority_records_by_bacteria.len(),
            self.bacteria.len()
        );
        summary.clear();
        let (_, lookup_offsets, lookup_values) = program.canonical_microbiome_resistance_lookup();
        for (bacteria_idx, bacteria) in self.bacteria.iter().enumerate() {
            let pair_base = bacteria_idx * self.drug_count;
            let [positive_records, majority_records] = if summary.collects_detail() {
                let offsets = &lookup_offsets[pair_base..pair_base + self.drug_count];
                let sum_by_drug = &mut summary.sum_by_pair[pair_base..pair_base + self.drug_count];
                let positive_by_drug =
                    &mut summary.positive_by_pair[pair_base..pair_base + self.drug_count];
                if self.compact_summary_avx512 {
                    collect_compact_microbiome_profile_detail_avx512(
                        &bacteria.compact_profiles,
                        offsets,
                        lookup_values,
                        &bacteria.counts,
                        self.drug_count,
                        self.majority_threshold_normalized,
                        sum_by_drug,
                        positive_by_drug,
                    )
                } else {
                    collect_compact_microbiome_profile_detail_scalar(
                        &bacteria.compact_profiles,
                        offsets,
                        lookup_values,
                        &bacteria.counts,
                        self.drug_count,
                        self.majority_threshold_normalized,
                        sum_by_drug,
                        positive_by_drug,
                    )
                }
            } else if bacteria.maintain_incremental_summary {
                summary.sum_by_pair[pair_base..pair_base + self.drug_count]
                    .copy_from_slice(&bacteria.sum_by_drug);
                summary.positive_by_pair[pair_base..pair_base + self.drug_count]
                    .copy_from_slice(&bacteria.positive_by_drug);
                [
                    bacteria.count_positive_records(
                        &lookup_offsets[pair_base..pair_base + self.drug_count],
                        |index| lookup_values[index] > 0.0,
                    ),
                    0,
                ]
            } else {
                let offsets = &lookup_offsets[pair_base..pair_base + self.drug_count];
                let sum_by_drug = &mut summary.sum_by_pair[pair_base..pair_base + self.drug_count];
                let positive_by_drug =
                    &mut summary.positive_by_pair[pair_base..pair_base + self.drug_count];
                if self.compact_summary_avx512 {
                    [
                        collect_compact_microbiome_profile_summary_avx512(
                            &bacteria.compact_profiles,
                            offsets,
                            lookup_values,
                            &bacteria.counts,
                            self.drug_count,
                            sum_by_drug,
                            positive_by_drug,
                        ),
                        0,
                    ]
                } else {
                    [
                        collect_compact_microbiome_profile_summary_scalar(
                            &bacteria.compact_profiles,
                            offsets,
                            lookup_values,
                            &bacteria.counts,
                            self.drug_count,
                            sum_by_drug,
                            positive_by_drug,
                        ),
                        0,
                    ]
                }
            };
            // The stock tracks native profiles, before a zero scale clears the output.
            debug_assert_eq!(
                positive_records, bacteria.resistant_records,
                "v3 resistant microbiome stock diverged from profile reduction"
            );
            summary.positive_records_by_bacteria[bacteria_idx] = positive_records;
            summary.majority_records_by_bacteria[bacteria_idx] = majority_records;
            if self.profile_scale != 1.0 {
                for value in &mut summary.sum_by_pair[pair_base..pair_base + self.drug_count] {
                    *value *= self.profile_scale;
                }
                if self.profile_scale <= f64::EPSILON {
                    summary.positive_by_pair[pair_base..pair_base + self.drug_count].fill(0);
                    summary.positive_records_by_bacteria[bacteria_idx] = 0;
                    summary.majority_records_by_bacteria[bacteria_idx] = 0;
                }
            }
            summary.records = summary.records.wrapping_add(bacteria.records);
            summary.profile_cells += self.drug_count as u64;
        }
    }

    pub(crate) fn resistant_record_counts(&self) -> impl ExactSizeIterator<Item = u64> + '_ {
        self.bacteria
            .iter()
            .map(|bacteria| bacteria.resistant_records)
    }

    fn can_reuse_record_flags(&self, program: &V3ScientificProgram) -> bool {
        self.flag_owner
            .as_ref()
            .is_some_and(|owner| Arc::ptr_eq(owner, program.microbiome_report_key()))
    }

    /// Reporting-only stored-grid projection. Native profiles and flags are
    /// untouched; profile multiplicities avoid a second person traversal.
    pub(crate) fn collect_stored_summary_into(
        &self,
        program: &V3ScientificProgram,
        summary: &mut ResistanceGenotypeSummary,
    ) {
        // With a positive scale the lookup builder assigns exactly +0.0
        // to code zero. A single traversal can produce both representations
        // without adding a zero to any initially positive-zero or positive sum.
        // Preserve the incremental floating stock and cross-program fallbacks.
        if self.profile_scale > f64::EPSILON
            && (summary.collects_detail()
                || self
                    .bacteria
                    .iter()
                    .all(|b| !b.maintain_incremental_summary))
        {
            if let Some(q) = self.stored_numerators(program) {
                if self.can_reuse_record_flags(program) {
                    self.collect_sparse_stored_into::<true>(program, summary, q);
                } else {
                    self.collect_sparse_stored_into::<false>(program, summary, q);
                }
                return;
            }
        }
        self.collect_summary_into(program, summary);
        summary.positive_by_pair.fill(0);
        summary.sum_q_by_pair.fill(0);
        summary.positive_records_by_bacteria.fill(0);
        let (_, offsets, values) = program.canonical_microbiome_resistance_lookup();
        if let Some(numerators) = self.stored_numerators(program) {
            self.add_stored_counts(summary, offsets, |index| numerators[index]);
        } else {
            self.add_stored_counts(summary, offsets, |index| {
                current_v1_resistance_numerator(values[index] * self.profile_scale)
            });
        }
    }

    fn collect_sparse_stored_into<const SAME_LOOKUP: bool>(
        &self,
        program: &V3ScientificProgram,
        summary: &mut ResistanceGenotypeSummary,
        numerators: &[u16],
    ) {
        let (selectors, offsets, values) = program.canonical_microbiome_resistance_lookup();
        let detail = summary.collects_detail();
        let width = self.drug_count;
        assert_eq!(summary.sum_by_pair.len(), self.bacteria.len() * width);
        assert_eq!(summary.positive_by_pair.len(), self.bacteria.len() * width);
        assert_eq!(
            summary.positive_records_by_bacteria.len(),
            self.bacteria.len()
        );
        assert_eq!(
            summary.majority_records_by_bacteria.len(),
            self.bacteria.len()
        );
        summary.clear();
        for (bacteria, profiles) in self.bacteria.iter().enumerate() {
            let start = bacteria * width;
            let range = start..start + width;
            let offsets = &offsets[range.clone()];
            // Independently scan every compact code in test/debug builds.
            // This stock describes native positivity, even where storage
            // rounds a small nonzero value down to zero.
            #[cfg(any(test, debug_assertions))]
            assert_eq!(
                profiles.count_positive_records(offsets, |index| values[index] > 0.0),
                profiles.resistant_records,
                "resistant microbiome stock diverged from profile reduction"
            );
            let sums = &mut summary.sum_by_pair[range.clone()];
            let stored = &mut summary.sum_q_by_pair[range.clone()];
            let positives = &mut summary.positive_by_pair[range];
            let mut positive_records = 0;
            let mut majority_records = 0;
            // Each drug sees the same profile order as the dense native
            // reduction. Quantization affects only the stored-grid fields.
            for (profile, &count) in profiles.counts.iter().enumerate() {
                let mut drugs = profiles.coded_drugs[profile];
                if count == 0 || drugs == 0 {
                    continue;
                }
                let compact = &profiles.compact_profiles[profile * width..(profile + 1) * width];
                let mut positive = false;
                let mut majority = false;
                while drugs != 0 {
                    let drug = drugs.trailing_zeros() as usize;
                    drugs &= drugs - 1;
                    // The native extractor reconstructs the compact lane
                    // from the original mask. Its selector must be the one
                    // used at insertion. A foreign reader uses stored codes.
                    let code = if SAME_LOOKUP
                        && cfg!(all(feature = "native-c-kernels", target_arch = "x86_64"))
                    {
                        let code = compress_selected_bits(
                            profiles.representative_masks[profile],
                            selectors[start + drug],
                        );
                        #[cfg(any(test, debug_assertions))]
                        assert_eq!(
                            code,
                            usize::from(compact[drug]),
                            "report code differs from stored lane"
                        );
                        code
                    } else {
                        usize::from(compact[drug])
                    };
                    let index = offsets[drug] as usize + code;
                    let value = values[index];
                    let q = u64::from(numerators[index]);
                    sums[drug] += value * count as f64;
                    stored[drug] += q * count;
                    positives[drug] += u64::from(q != 0) * count;
                    // A foreign lookup uses the same single pass as the uncached report.
                    if !SAME_LOOKUP {
                        positive |= q != 0;
                        majority |=
                            detail && value > 0.0 && value >= self.majority_threshold_normalized;
                    }
                }
                if !SAME_LOOKUP {
                    positive_records += u64::from(positive) * count;
                    majority_records += u64::from(majority) * count;
                }
            }

            if SAME_LOOKUP {
                positive_records =
                    profiles.count_flagged_records(&profiles.stored_positive_by_profile);
                if detail {
                    majority_records =
                        profiles.count_flagged_records(&profiles.majority_by_profile);
                }
                #[cfg(any(test, debug_assertions))]
                {
                    assert_eq!(
                        profiles.count_positive_records(offsets, |index| numerators[index] != 0),
                        positive_records,
                        "stored-positive microbiome flags diverged from profile reduction"
                    );
                    if detail {
                        assert_eq!(
                            profiles.count_positive_records(offsets, |index| {
                                values[index] > 0.0
                                    && values[index] >= self.majority_threshold_normalized
                            }),
                            majority_records,
                            "majority microbiome flags diverged from profile reduction"
                        );
                    }
                }
            }
            if self.profile_scale != 1.0 {
                for sum in sums {
                    *sum *= self.profile_scale;
                }
            }
            summary.positive_records_by_bacteria[bacteria] = positive_records;
            if detail {
                summary.majority_records_by_bacteria[bacteria] = majority_records;
            }
            summary.records = summary.records.wrapping_add(profiles.records);
            summary.profile_cells += width as u64;
        }
    }

    // A table from another program still uses its own scale on the supplied lookup.
    fn stored_numerators<'a>(&self, program: &'a V3ScientificProgram) -> Option<&'a [u16]> {
        (self.profile_scale.to_bits() == program.max_resistance_level().to_bits())
            .then(|| program.stored_microbiome_numerators())
    }

    fn add_stored_counts(
        &self,
        summary: &mut ResistanceGenotypeSummary,
        offsets: &[u32],
        numerator: impl Fn(usize) -> u16,
    ) {
        for (bacteria, profiles) in self.bacteria.iter().enumerate() {
            for (profile, &count) in profiles.counts.iter().enumerate() {
                if count == 0 {
                    continue;
                }
                let mut positive = false;
                for drug in 0..self.drug_count {
                    let pair = bacteria * self.drug_count + drug;
                    let lane = profiles.compact_profiles[profile * self.drug_count + drug];
                    let q = u64::from(numerator(offsets[pair] as usize + usize::from(lane)));
                    summary.sum_q_by_pair[pair] += q * count;
                    summary.positive_by_pair[pair] += u64::from(q != 0) * count;
                    positive |= q != 0;
                }
                summary.positive_records_by_bacteria[bacteria] += u64::from(positive) * count;
            }
        }
    }

    /// Post-rule counts must use the current profile multiplicities, even
    /// when the immutable lookup is shared with the pre-rule snapshot.
    pub(crate) fn stored_resistant_record_counts<'a>(
        &'a self,
        program: &'a V3ScientificProgram,
    ) -> impl ExactSizeIterator<Item = u64> + 'a {
        let (_, offsets, values) = program.canonical_microbiome_resistance_lookup();
        let use_flags = self.can_reuse_record_flags(program);
        let numerators = if use_flags {
            None
        } else {
            self.stored_numerators(program)
        };
        self.bacteria
            .iter()
            .enumerate()
            .map(move |(idx, bacteria)| {
                let start = idx * self.drug_count;
                let offsets = &offsets[start..start + self.drug_count];
                let recount = || {
                    bacteria.count_positive_records(offsets, |index| {
                        current_v1_resistance_numerator(values[index] * self.profile_scale) != 0
                    })
                };
                if use_flags {
                    let records =
                        bacteria.count_flagged_records(&bacteria.stored_positive_by_profile);
                    #[cfg(any(test, debug_assertions))]
                    assert_eq!(
                        recount(),
                        records,
                        "stored-positive microbiome flags diverged from profile reduction"
                    );
                    return records;
                }
                if let Some(q) = numerators {
                    // A stored positive requires at least one nonzero compact
                    // code. Zero scale cannot produce a positive numerator.
                    let mut records = 0;
                    for (profile, &count) in bacteria.counts.iter().enumerate() {
                        if count == 0 {
                            continue;
                        }
                        let mut drugs = bacteria.coded_drugs[profile];
                        while drugs != 0 {
                            let drug = drugs.trailing_zeros() as usize;
                            drugs &= drugs - 1;
                            let lane = bacteria.compact_profiles[profile * self.drug_count + drug];
                            if q[offsets[drug] as usize + usize::from(lane)] != 0 {
                                records += count;
                                break;
                            }
                        }
                    }
                    records
                } else {
                    recount()
                }
            })
    }

    pub(crate) fn recomputed_resistant_record_count(&self, program: &V3ScientificProgram) -> u64 {
        let (_, lookup_offsets, lookup_values) = program.canonical_microbiome_resistance_lookup();
        self.bacteria
            .iter()
            .enumerate()
            .map(|(bacteria_idx, bacteria)| {
                let pair_base = bacteria_idx * self.drug_count;
                bacteria.count_positive_records(
                    &lookup_offsets[pair_base..pair_base + self.drug_count],
                    |index| lookup_values[index] > 0.0,
                )
            })
            .sum()
    }

    pub(crate) fn unique_profile_count(&self) -> usize {
        self.bacteria
            .iter()
            .map(|bacteria| {
                bacteria
                    .occupied
                    .iter()
                    .filter(|&&occupied| occupied)
                    .count()
            })
            .sum()
    }

    pub(crate) fn active_profile_count(&self) -> usize {
        self.bacteria
            .iter()
            .map(|bacteria| bacteria.counts.iter().filter(|&&count| count != 0).count())
            .sum()
    }

    pub(crate) fn resident_profile_bytes(&self) -> usize {
        self.bacteria
            .iter()
            .map(|bacteria| bacteria.compact_profiles.len() * std::mem::size_of::<u16>())
            .sum()
    }

    pub(crate) fn reclaim_inactive_profiles(&mut self, program: &V3ScientificProgram) -> usize {
        let mut reclaimed = 0usize;
        for (bacteria_idx, bacteria) in self.bacteria.iter_mut().enumerate() {
            for id_idx in 0..bacteria.counts.len() {
                if bacteria.occupied[id_idx] && bacteria.counts[id_idx] == 0 {
                    bacteria.release_if_unused(
                        program,
                        bacteria_idx,
                        GenotypeProfileId(id_idx as u32),
                    );
                    reclaimed += 1;
                }
            }
        }
        reclaimed
    }

    fn intern_canonical_mask(
        &mut self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
    ) -> GenotypeProfileId {
        assert_eq!(self.bacteria.len(), program.bacteria_count());
        assert_eq!(self.drug_count, program.drug_count());
        self.bacteria[bacteria_idx].intern_canonical_mask(
            program,
            bacteria_idx,
            mask,
            &mut self.flag_owner,
        )
    }
}

/// A globally canonical profile catalog with counts shared by all owner shards.
///
/// State mutation remains partitioned by person. Only the compact genotype count
/// transition crosses shards, under a per-bacterium lock. Calibration can then
/// expand each distinct profile once instead of once per worker.
#[derive(Debug)]
#[cfg(test)]
struct SharedBacteriaGenotypes {
    genotypes: BacteriaGenotypes,
    sum_by_drug: Vec<f64>,
    positive_by_drug: Vec<u64>,
    records: u64,
}

#[cfg(test)]
impl SharedBacteriaGenotypes {
    fn new(drug_count: usize) -> Self {
        Self {
            genotypes: BacteriaGenotypes::new(drug_count, true),
            sum_by_drug: vec![0.0; drug_count],
            positive_by_drug: vec![0; drug_count],
            records: 0,
        }
    }

    fn activate(&mut self, id: GenotypeProfileId, drug_count: usize) {
        increment_bacteria_count(&mut self.genotypes, id, 1);
        self.records = self
            .records
            .checked_add(1)
            .expect("v3 record count overflow");
        let profile = self.genotypes.profile(id, drug_count);
        for (drug_idx, &value) in profile.iter().enumerate() {
            self.sum_by_drug[drug_idx] += value;
            self.positive_by_drug[drug_idx] += u64::from(value > 0.0);
        }
    }

    fn transition(
        &mut self,
        old_id: GenotypeProfileId,
        next_id: GenotypeProfileId,
        drug_count: usize,
    ) {
        if next_id == old_id {
            return;
        }
        self.genotypes.counts[old_id.as_usize()] -= 1;
        increment_bacteria_count(&mut self.genotypes, next_id, 1);
        let old_start = old_id.as_usize() * drug_count;
        let next_start = next_id.as_usize() * drug_count;
        for drug_idx in 0..drug_count {
            let old = self.genotypes.profiles[old_start + drug_idx];
            let new = self.genotypes.profiles[next_start + drug_idx];
            self.sum_by_drug[drug_idx] += new - old;
            match (old > 0.0, new > 0.0) {
                (false, true) => self.positive_by_drug[drug_idx] += 1,
                (true, false) => self.positive_by_drug[drug_idx] -= 1,
                _ => {}
            }
        }
    }
}

#[derive(Debug)]
#[cfg(test)]
pub struct SharedResistanceGenotypeTable {
    compartment: ResistanceCompartment,
    drug_count: usize,
    profile_scale: f64,
    bacteria: Vec<Mutex<SharedBacteriaGenotypes>>,
}

#[cfg(test)]
impl SharedResistanceGenotypeTable {
    pub fn new(program: &V3ScientificProgram, compartment: ResistanceCompartment) -> Self {
        let table = Self {
            compartment,
            drug_count: program.drug_count(),
            profile_scale: if compartment == ResistanceCompartment::Microbiome {
                program.max_resistance_level()
            } else {
                1.0
            },
            bacteria: (0..program.bacteria_count())
                .map(|_| Mutex::new(SharedBacteriaGenotypes::new(program.drug_count())))
                .collect(),
        };
        for bacteria_idx in 0..program.bacteria_count() {
            let mut bacteria = table.bacteria[bacteria_idx]
                .lock()
                .expect("v3 shared genotype table should not be poisoned");
            intern_canonical_mask(
                &mut bacteria.genotypes,
                program,
                bacteria_idx,
                0,
                compartment,
                table.drug_count,
            );
        }
        table
    }

    #[inline]
    pub fn bacteria_count(&self) -> usize {
        self.bacteria.len()
    }

    #[inline]
    pub fn drug_count(&self) -> usize {
        self.drug_count
    }

    pub fn activate_mask(
        &self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        mask: u64,
    ) -> GenotypeProfileId {
        self.assert_program(program);
        let mut bacteria = self.lock_bacteria(bacteria_idx);
        let id = intern_canonical_mask(
            &mut bacteria.genotypes,
            program,
            bacteria_idx,
            mask,
            self.compartment,
            self.drug_count,
        );
        bacteria.activate(id, self.drug_count);
        id
    }

    pub fn transition_mask(
        &self,
        program: &V3ScientificProgram,
        bacteria_idx: usize,
        old_id: GenotypeProfileId,
        next_mask: u64,
        raise_only: bool,
    ) -> GenotypeProfileId {
        self.assert_program(program);
        let mut bacteria = self.lock_bacteria(bacteria_idx);
        assert_profile(&bacteria.genotypes, old_id);
        assert!(
            bacteria.genotypes.counts[old_id.as_usize()] > 0,
            "cannot transition an empty shared genotype profile"
        );
        let canonical_id = intern_canonical_mask(
            &mut bacteria.genotypes,
            program,
            bacteria_idx,
            next_mask,
            self.compartment,
            self.drug_count,
        );
        let next_id = if raise_only {
            let old_profile = bacteria.genotypes.profile(old_id, self.drug_count);
            let canonical_profile = bacteria.genotypes.profile(canonical_id, self.drug_count);
            if old_profile
                .iter()
                .zip(canonical_profile)
                .all(|(&old, &new)| old <= new)
            {
                canonical_id
            } else {
                let mut raised = Vec::with_capacity(self.drug_count);
                raised.extend(
                    old_profile
                        .iter()
                        .zip(canonical_profile)
                        .map(|(&old, &new)| old.max(new)),
                );
                bacteria.genotypes.intern_profile(&raised, self.drug_count)
            }
        } else {
            canonical_id
        };

        bacteria.transition(old_id, next_id, self.drug_count);
        next_id
    }

    /// Copies one bacterium's incrementally maintained output range.
    pub fn collect_bacteria_into(
        &self,
        bacteria_idx: usize,
        summary: &mut ResistanceGenotypeSummary,
    ) {
        let pair_count = self.bacteria.len() * self.drug_count;
        assert_eq!(summary.sum_by_pair.len(), pair_count);
        assert_eq!(summary.positive_by_pair.len(), pair_count);
        assert_eq!(
            summary.positive_records_by_bacteria.len(),
            self.bacteria.len()
        );
        let bacteria = self.lock_bacteria(bacteria_idx);
        let pair_base = bacteria_idx * self.drug_count;
        summary.sum_by_pair[pair_base..pair_base + self.drug_count]
            .copy_from_slice(&bacteria.sum_by_drug);
        if self.profile_scale != 1.0 {
            for value in &mut summary.sum_by_pair[pair_base..pair_base + self.drug_count] {
                *value *= self.profile_scale;
            }
        }
        summary.positive_by_pair[pair_base..pair_base + self.drug_count]
            .copy_from_slice(&bacteria.positive_by_drug);
        summary.positive_records_by_bacteria[bacteria_idx] =
            count_bacteria_positive_records(&bacteria.genotypes, self.drug_count);
        if self.profile_scale <= f64::EPSILON {
            summary.positive_by_pair[pair_base..pair_base + self.drug_count].fill(0);
            summary.positive_records_by_bacteria[bacteria_idx] = 0;
        }
        summary.records = summary.records.wrapping_add(bacteria.records);
        summary.profile_cells += self.drug_count as u64;
    }

    pub fn collect_summary_into(&self, summary: &mut ResistanceGenotypeSummary) {
        let pair_count = self.bacteria.len() * self.drug_count;
        assert_eq!(summary.sum_by_pair.len(), pair_count);
        assert_eq!(summary.positive_by_pair.len(), pair_count);
        assert_eq!(
            summary.positive_records_by_bacteria.len(),
            self.bacteria.len()
        );
        summary.clear();
        for bacteria_idx in 0..self.bacteria.len() {
            self.collect_bacteria_into(bacteria_idx, summary);
        }
    }

    pub fn unique_profile_count(&self) -> usize {
        self.bacteria
            .iter()
            .map(|bacteria| {
                bacteria
                    .lock()
                    .expect("v3 shared genotype table should not be poisoned")
                    .genotypes
                    .counts
                    .len()
            })
            .sum()
    }

    pub fn active_profile_count(&self) -> usize {
        self.bacteria
            .iter()
            .map(|bacteria| {
                bacteria
                    .lock()
                    .expect("v3 shared genotype table should not be poisoned")
                    .genotypes
                    .counts
                    .iter()
                    .filter(|&&count| count != 0)
                    .count()
            })
            .sum()
    }

    pub fn record_count(&self) -> u64 {
        self.bacteria
            .iter()
            .map(|bacteria| {
                bacteria
                    .lock()
                    .expect("v3 shared genotype table should not be poisoned")
                    .records
            })
            .sum()
    }

    pub fn resident_profile_bytes(&self) -> usize {
        self.bacteria
            .iter()
            .map(|bacteria| {
                bacteria
                    .lock()
                    .expect("v3 shared genotype table should not be poisoned")
                    .genotypes
                    .profiles
                    .len()
                    * std::mem::size_of::<f64>()
            })
            .sum()
    }

    fn lock_bacteria(
        &self,
        bacteria_idx: usize,
    ) -> std::sync::MutexGuard<'_, SharedBacteriaGenotypes> {
        self.bacteria
            .get(bacteria_idx)
            .expect("v3 shared genotype bacteria index out of bounds")
            .lock()
            .expect("v3 shared genotype table should not be poisoned")
    }

    fn assert_program(&self, program: &V3ScientificProgram) {
        assert_eq!(self.bacteria.len(), program.bacteria_count());
        assert_eq!(self.drug_count, program.drug_count());
    }
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct ResistanceContextDelta {
    pub pair: u32,
    /// Hospital-acquired exact per-pair numerator delta (sum of u16-grid
    /// stored-value numerators), checked i64, mirroring the S67 numerator
    /// plane: per-day per-pair magnitudes are bounded by (records per pair)
    /// x 65535 << i64::MAX.
    pub hospital_acquired_sum_q: i64,
    pub hospitalized_positive: i64,
    /// S67 exact per-pair numerator delta (sum of u16-grid stored-value
    /// numerators), checked i64: per-day per-pair magnitudes are bounded by
    /// (records per pair) x 65535 << i64::MAX.
    pub hospitalized_sum_q: i64,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct MechanismCountDelta {
    pub cell: u32,
    pub change: i64,
}

#[derive(Debug, Clone)]
pub struct ResistanceGenotypeSummary {
    pub sum_by_pair: Vec<f64>,
    /// Exact reporting numerators, reduced before one division at publication.
    pub(crate) sum_q_by_pair: Vec<u64>,
    pub positive_by_pair: Vec<u64>,
    // For hospital-acquired records above epsilon, sum stored u16-grid
    // numerators with checked integer arithmetic. Convert to f64 only at
    // publication.
    pub hospital_acquired_sum_q_by_pair: Vec<u64>,
    pub hospitalized_positive_by_pair: Vec<u64>,
    // Official v1 `ed0243b4` `any_r_sum_by_bacteria_drug_hospital` (S67): the
    // exact u16-grid stored `any_r` numerators summed over above-epsilon
    // records whose current care location is hospitalized.
    pub hospitalized_sum_q_by_pair: Vec<u64>,
    pub positive_records_by_bacteria: Vec<u64>,
    pub majority_records_by_bacteria: Vec<u64>,
    pub mic_sum_by_pair: Vec<f64>,
    pub mic_lt2_by_pair: Vec<u64>,
    pub(crate) context_deltas: Vec<ResistanceContextDelta>,
    pub(crate) mechanism_deltas: Vec<MechanismCountDelta>,
    pub records: u64,
    pub profile_cells: u64,
    collect_detail: bool,
}

impl ResistanceGenotypeSummary {
    pub fn new(bacteria_count: usize, drug_count: usize) -> Self {
        Self::new_with_detail(bacteria_count, drug_count, false)
    }

    pub(crate) fn new_with_detail(
        bacteria_count: usize,
        drug_count: usize,
        collect_detail: bool,
    ) -> Self {
        let pair_count = bacteria_count
            .checked_mul(drug_count)
            .expect("v3 genotype summary pair count overflowed");
        Self {
            sum_by_pair: vec![0.0; pair_count],
            sum_q_by_pair: vec![0; pair_count],
            positive_by_pair: vec![0; pair_count],
            hospital_acquired_sum_q_by_pair: vec![0; pair_count],
            hospitalized_positive_by_pair: vec![0; pair_count],
            hospitalized_sum_q_by_pair: vec![0; pair_count],
            positive_records_by_bacteria: vec![0; bacteria_count],
            majority_records_by_bacteria: vec![0; bacteria_count],
            mic_sum_by_pair: vec![0.0; usize::from(collect_detail) * pair_count],
            mic_lt2_by_pair: vec![0; usize::from(collect_detail) * pair_count],
            context_deltas: Vec::new(),
            mechanism_deltas: Vec::new(),
            records: 0,
            profile_cells: 0,
            collect_detail,
        }
    }

    #[inline]
    pub(crate) fn collects_detail(&self) -> bool {
        self.collect_detail
    }

    pub fn clear(&mut self) {
        self.sum_by_pair.fill(0.0);
        self.sum_q_by_pair.fill(0);
        self.positive_by_pair.fill(0);
        self.hospital_acquired_sum_q_by_pair.fill(0);
        self.hospitalized_positive_by_pair.fill(0);
        self.hospitalized_sum_q_by_pair.fill(0);
        self.positive_records_by_bacteria.fill(0);
        self.majority_records_by_bacteria.fill(0);
        self.mic_sum_by_pair.fill(0.0);
        self.mic_lt2_by_pair.fill(0);
        self.context_deltas.clear();
        self.mechanism_deltas.clear();
        self.records = 0;
        self.profile_cells = 0;
    }

    pub(crate) fn assert_zero(&self) {
        assert!(self.sum_by_pair.iter().all(|&value| value == 0.0));
        assert!(self.positive_by_pair.iter().all(|&value| value == 0));
        assert!(self
            .hospital_acquired_sum_q_by_pair
            .iter()
            .all(|&value| value == 0));
        assert!(self
            .hospitalized_positive_by_pair
            .iter()
            .all(|&value| value == 0));
        assert!(self
            .hospitalized_sum_q_by_pair
            .iter()
            .all(|&value| value == 0));
        assert!(self
            .positive_records_by_bacteria
            .iter()
            .all(|&value| value == 0));
        assert!(self
            .majority_records_by_bacteria
            .iter()
            .all(|&value| value == 0));
        assert!(self.mic_sum_by_pair.iter().all(|&value| value == 0.0));
        assert!(self.mic_lt2_by_pair.iter().all(|&value| value == 0));
        assert!(self.context_deltas.is_empty());
        assert!(self.mechanism_deltas.is_empty());
        assert_eq!(self.records, 0);
        assert_eq!(self.profile_cells, 0);
    }
}

/// Official v1 `BoundedResistanceU16` store (`ed0243b4` population.rs): finite
/// values clamp to [0, 1] and quantize onto the u16 grid
/// (`round(bounded * 65535)`); non-finite values store as 0. This is the exact
/// per-lane S67 contribution, expressed as the stored-value numerator.
pub(crate) fn current_v1_resistance_numerator(value: f64) -> u16 {
    let bounded = if value.is_finite() {
        value.clamp(0.0, 1.0)
    } else {
        0.0
    };
    (bounded * u16::MAX as f64).round() as u16
}

/// Official v1 `BoundedResistanceU16` round trip: the stored u16 numerator
/// reloaded as `q / 65535.0`, matching `load_float`.
pub(crate) fn current_v1_bounded_resistance(value: f64) -> f64 {
    f64::from(current_v1_resistance_numerator(value)) / u16::MAX as f64
}

fn derive_canonical_profile(
    program: &V3ScientificProgram,
    bacteria_idx: usize,
    mask: u64,
    compartment: ResistanceCompartment,
) -> Vec<f64> {
    let drug_count = program.drug_count();
    let bacteria_count = program.bacteria_count();
    let mechanism_count = program.mechanism_count();
    let mut profile = vec![0.0; drug_count];
    for (drug_idx, value) in profile.iter_mut().enumerate() {
        let mut susceptibility = 1.0f64;
        let mut remaining = mask;
        while remaining != 0 {
            let mechanism_idx = remaining.trailing_zeros() as usize;
            remaining &= remaining - 1;
            if mechanism_idx >= mechanism_count {
                continue;
            }
            let applicability_idx =
                ((mechanism_idx * bacteria_count + bacteria_idx) * drug_count) + drug_idx;
            if program.mechanism_applicability()[applicability_idx] == 0 {
                continue;
            }
            susceptibility *= 1.0
                - program.mechanism_enhancement_by_drug()[mechanism_idx * drug_count + drug_idx];
        }
        let normalized_resistance = (1.0 - susceptibility).clamp(0.0, 1.0);
        *value = if compartment == ResistanceCompartment::Microbiome {
            if program.max_resistance_level() <= f64::EPSILON {
                1.0
            } else {
                normalized_resistance
            }
        } else {
            (normalized_resistance * program.max_resistance_level())
                .min(program.max_resistance_level())
                .max(0.0)
        };
    }

    profile
}

fn intern_canonical_mask(
    bacteria: &mut BacteriaGenotypes,
    program: &V3ScientificProgram,
    bacteria_idx: usize,
    mask: u64,
    compartment: ResistanceCompartment,
    drug_count: usize,
) -> GenotypeProfileId {
    let simple_slot = simple_canonical_mask_slot(mask);
    if let Some(slot) = simple_slot {
        let id = bacteria.canonical_simple_by_mask[slot];
        if id.is_valid() {
            return id;
        }
    }
    if let Some(&id) = bacteria.canonical_by_mask.get(&mask) {
        if let Some(slot) = simple_slot {
            bacteria.canonical_simple_by_mask[slot] = id;
        }
        return id;
    }
    let profile = derive_canonical_profile(program, bacteria_idx, mask, compartment);
    let id = bacteria.intern_profile(&profile, drug_count);
    bacteria.canonical_by_mask.insert(mask, id);
    if let Some(slot) = simple_slot {
        bacteria.canonical_simple_by_mask[slot] = id;
    }
    bacteria.canonical_masks_by_id[id.as_usize()].push(mask);
    id
}

#[inline(always)]
fn simple_canonical_mask_slot(mask: u64) -> Option<usize> {
    if mask == 0 {
        Some(0)
    } else if mask.is_power_of_two() {
        Some(1 + mask.trailing_zeros() as usize)
    } else {
        None
    }
}

fn increment_bacteria_count(bacteria: &mut BacteriaGenotypes, id: GenotypeProfileId, count: u64) {
    assert_profile(bacteria, id);
    bacteria.counts[id.as_usize()] = bacteria.counts[id.as_usize()]
        .checked_add(count)
        .expect("v3 genotype count overflow");
}

fn assert_profile(bacteria: &BacteriaGenotypes, id: GenotypeProfileId) {
    assert!(id.as_usize() < bacteria.counts.len());
    assert!(bacteria.occupied[id.as_usize()]);
}

fn profile_hash(profile: &[f64]) -> u64 {
    let mut hash = 0x9E37_79B9_7F4A_7C15u64 ^ profile.len() as u64;
    for (idx, value) in profile.iter().copied().enumerate() {
        hash ^= value.to_bits().rotate_left((idx % 63) as u32);
        hash = hash.wrapping_mul(0xD6E8_FEB8_6659_FD93u64);
    }
    hash
}

fn fill_canonical_microbiome_compact_profile(
    program: &V3ScientificProgram,
    bacteria_idx: usize,
    mask: u64,
    compact_profile: &mut [u16],
) -> u64 {
    assert_eq!(compact_profile.len(), program.drug_count());
    let mut coded_drugs = 0u64;
    let (selectors, _, _) = program.canonical_microbiome_resistance_lookup();
    let pair_base = bacteria_idx * program.drug_count();
    for (drug_idx, compact) in compact_profile.iter_mut().enumerate() {
        let selector = selectors[pair_base + drug_idx];
        *compact = compress_selected_bits(mask & selector, selector)
            .try_into()
            .expect("v3 compact microbiome resistance index exceeds u16");
        coded_drugs |= u64::from(*compact != 0) << drug_idx;
    }
    coded_drugs
}

fn canonical_microbiome_compact_profile_hash(
    program: &V3ScientificProgram,
    bacteria_idx: usize,
    compact_profile: &[u16],
) -> u64 {
    assert_eq!(compact_profile.len(), program.drug_count());
    let (_, offsets, values) = program.canonical_microbiome_resistance_lookup();
    let pair_base = bacteria_idx * program.drug_count();
    let mut hash = 0x9E37_79B9_7F4A_7C15u64 ^ compact_profile.len() as u64;
    for (drug_idx, &compact) in compact_profile.iter().enumerate() {
        let value = values[offsets[pair_base + drug_idx] as usize + compact as usize];
        hash ^= value.to_bits().rotate_left((drug_idx % 63) as u32);
        hash = hash.wrapping_mul(0xD6E8_FEB8_6659_FD93u64);
    }
    hash
}

fn canonical_microbiome_compact_profiles_equal(
    program: &V3ScientificProgram,
    bacteria_idx: usize,
    left: &[u16],
    right: &[u16],
) -> bool {
    if left.len() != program.drug_count() || right.len() != program.drug_count() {
        return false;
    }
    let (_, offsets, values) = program.canonical_microbiome_resistance_lookup();
    let pair_base = bacteria_idx * program.drug_count();
    left.iter()
        .zip(right)
        .enumerate()
        .all(|(drug_idx, (&left, &right))| {
            let offset = offsets[pair_base + drug_idx] as usize;
            values[offset + left as usize].to_bits() == values[offset + right as usize].to_bits()
        })
}

#[inline]
fn profile_nonzero_lanes(profile: &[f64]) -> u64 {
    assert!(profile.len() <= u64::BITS as usize);
    profile
        .iter()
        .enumerate()
        .fold(0u64, |lanes, (idx, value)| {
            lanes | (u64::from(value.to_bits() != 0) << idx)
        })
}

fn profiles_equal(left: &[f64], right: &[f64]) -> bool {
    left.len() == right.len()
        && left
            .iter()
            .zip(right)
            .all(|(&left, &right)| left.to_bits() == right.to_bits())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::parameter_store;
    use crate::rules::ParameterKeyCache;
    use crate::simulation::population::{ResistanceMechanism, DRUG_CLASS_LOOKUP};
    use std::mem::size_of;

    #[test]
    fn genotype_profiles_match_canonical_resistance_formula() {
        let program = V3ScientificProgram::from_default_store();
        let cache = ParameterKeyCache::new();
        for bacteria_idx in 0..program.bacteria_count() {
            for mask in [
                0,
                1,
                1 << (bacteria_idx % program.mechanism_count()),
                0x0000_0000_0001_8421,
                0x0000_2345_6789_ABCD,
            ] {
                for compartment in [
                    ResistanceCompartment::Infection,
                    ResistanceCompartment::Microbiome,
                ] {
                    let actual =
                        derive_canonical_profile(&program, bacteria_idx, mask, compartment);
                    let expected = source_profile(&program, &cache, bacteria_idx, mask);
                    if compartment == ResistanceCompartment::Infection {
                        assert!(profiles_equal(&actual, &expected));
                    } else {
                        for (&normalized, &expected) in actual.iter().zip(&expected) {
                            assert_eq!(
                                (normalized * program.max_resistance_level()).to_bits(),
                                expected.to_bits()
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn genotype_counts_reproduce_dense_summary() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Microbiome);
        let cases = [
            (2usize, 0u64, 11u64),
            (2, 0x81, 7),
            (5, 0x0000_2345_6789_ABCD, 13),
            (5, 0x1020_4080, 3),
        ];
        let mut expected_sum = vec![0.0; program.pair_count()];
        let mut expected_positive = vec![0u64; program.pair_count()];
        let mut expected_positive_records = vec![0u64; program.bacteria_count()];
        for &(bacteria_idx, mask, count) in &cases {
            let id = table.activate_mask_count(&program, bacteria_idx, mask, count);
            let profile = table.profile(bacteria_idx, id);
            let pair_base = bacteria_idx * program.drug_count();
            expected_positive_records[bacteria_idx] +=
                u64::from(profile.iter().any(|&value| value > 0.0)) * count;
            for _ in 0..count {
                for (drug_idx, &value) in profile.iter().enumerate() {
                    expected_sum[pair_base + drug_idx] += value * table.profile_scale;
                    expected_positive[pair_base + drug_idx] += u64::from(value > 0.0);
                }
            }
        }
        let actual = table.collect_summary();
        assert_eq!(actual.positive_by_pair, expected_positive);
        assert_eq!(
            actual.positive_records_by_bacteria,
            expected_positive_records
        );
        for (actual, expected) in actual.sum_by_pair.iter().zip(expected_sum) {
            assert!((actual - expected).abs() <= 1e-12);
        }
        assert_eq!(actual.records, cases.iter().map(|case| case.2).sum());
    }

    #[test]
    fn potential_activity_uses_active_profile_counts_and_v1_stored_values() {
        let program = V3ScientificProgram::from_default_store();
        let bacteria = 0usize;
        let row = &program.pair_potency()
            [bacteria * program.drug_count()..(bacteria + 1) * program.drug_count()];
        let threshold = row.iter().copied().fold(0.0f64, f64::max);
        assert!(threshold > 0.0);
        let mut profile = (0..program.drug_count())
            .map(|drug| (drug % 7) as f64 / 8.0)
            .collect::<Vec<_>>();
        profile[0] = f64::from_bits(0.25f64.to_bits() + 1);
        let mut table = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
        let first = table.activate_profile(bacteria, &profile);
        let second = table.activate_profile(bacteria, &profile);
        assert_eq!(first, second);
        assert_eq!(table.count(bacteria, first), 2);

        let timestep = u64::from(u32::MAX - 1);
        let mut actual = vec![0.0; program.bacteria_count()];
        let mut actual_max = vec![0.0; program.bacteria_count()];
        table.collect_potential_activity_into(
            &program,
            timestep,
            threshold,
            &mut actual,
            &mut actual_max,
        );
        let mut expected = 0.0;
        let mut expected_max = 0.0;
        for (drug, &raw_any_r) in profile.iter().enumerate() {
            let potency = row[drug];
            if u64::from(program.drug_introduction_day()[drug]) > timestep || potency < threshold {
                continue;
            }
            let stored = current_v1_bounded_resistance(raw_any_r);
            let retained = if program.max_resistance_level() > 0.0 {
                (1.0 - stored / program.max_resistance_level()).clamp(0.0, 1.0)
            } else {
                1.0
            };
            expected += potency * retained * 2.0;
            expected_max += potency * 2.0;
        }
        assert_eq!(actual[bacteria].to_bits(), expected.to_bits());
        assert_eq!(actual_max[bacteria].to_bits(), expected_max.to_bits());
        assert!(actual
            .iter()
            .enumerate()
            .all(|(idx, &value)| idx == bacteria || value == 0.0));
        assert!(actual_max
            .iter()
            .enumerate()
            .all(|(idx, &value)| idx == bacteria || value == 0.0));
    }

    #[test]
    fn infection_snapshot_preserves_checksum_and_drains_live_context() {
        let program = V3ScientificProgram::from_default_store();
        let width = program.drug_count();
        for incremental in [false, true] {
            for detail in [false, true] {
                let mut table = ResistanceGenotypeTable::new_with_summary_mode(
                    &program,
                    ResistanceCompartment::Infection,
                    incremental,
                );
                table.set_genotype_detail_collection(detail);
                let mut profile = vec![0.0; width];
                for i in 1..=19 {
                    profile[0] = 0.1 * (i % 7) as f64;
                    profile[width - 1] = i as f64 / 19.0;
                    let id = table.activate_profile(0, &profile);
                    table.set_profile_hospitalized(0, id, true);
                    for _ in 0..i {
                        table.activate_profile(0, &profile);
                    }
                }
                let mut expected = ResistanceGenotypeSummary::new_with_detail(
                    program.bacteria_count(),
                    width,
                    detail,
                );
                table.collect_summary_into(&mut expected);
                assert!(table.context_dirty_words.iter().any(|&word| word != 0));
                let mut actual = expected.clone();
                table.prepare_infection_snapshot(&mut actual);
                assert_eq!(actual.records, expected.records);
                assert_eq!(actual.profile_cells, expected.profile_cells);
                for (a, b) in actual.sum_by_pair.iter().zip(&expected.sum_by_pair) {
                    assert_eq!(a.to_bits(), b.to_bits());
                }
                actual.records = 0;
                actual.profile_cells = 0;
                actual.sum_by_pair.fill(0.0);
                actual.assert_zero();
                table.collect_runtime_summary_into(&mut actual);
                assert!(actual.context_deltas.is_empty());
                assert_eq!(
                    actual.hospitalized_sum_q_by_pair,
                    expected.hospitalized_sum_q_by_pair
                );
            }
        }
    }

    #[test]
    fn infection_snapshot_rebuilds_projections_after_profile_id_reuse() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
        let mut profile = vec![0.0; program.drug_count()];
        profile[1] = 1.0;
        let old = table.activate_profile(0, &profile);
        assert_eq!(InfectionSnapshot::new(&table, true).get(0, old).positive, 2);
        table.deactivate(0, old);
        table.reclaim_inactive_profiles();
        profile[1] = 0.4 / 65535.0;
        profile[2] = 0.5 / 65535.0;
        let new = table.activate_profile(0, &profile);
        assert_eq!(old, new);
        let mut snapshot = InfectionSnapshot::new(&table, false);
        let stored = snapshot.get(0, new);
        assert_eq!(stored.positive, 4);
        assert_eq!(stored.numerators[2], 1);
    }

    #[test]
    fn infection_genotype_detail_matches_expanded_record_oracle() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = ResistanceGenotypeTable::new_with_summary_mode(
            &program,
            ResistanceCompartment::Infection,
            false,
        );
        table.set_genotype_detail_collection(true);
        for &(bacteria, mask, count) in &[
            (0usize, 0u64, 17u64),
            (0, 0x0000_0000_0001_8421, 11),
            (5, 0, 19),
            (5, 0x0000_2345_6789_ABCD, 23),
            (11, 0x0000_0000_1020_4080, 7),
        ] {
            table.activate_mask_count(&program, bacteria, mask, count);
        }

        let mut actual = ResistanceGenotypeSummary::new_with_detail(
            program.bacteria_count(),
            program.drug_count(),
            true,
        );
        table.collect_runtime_summary_into(&mut actual);
        let mut expected_sum = vec![0.0f64; program.pair_count()];
        let mut expected_positive = vec![0u64; program.pair_count()];
        let mut expected_mic_sum = vec![0.0f64; program.pair_count()];
        let mut expected_mic_lt2 = vec![0u64; program.pair_count()];
        for (bacteria, profiles) in table.bacteria.iter().enumerate() {
            let pair_base = bacteria * program.drug_count();
            for (profile_id, &count) in profiles.counts.iter().enumerate() {
                if count == 0 {
                    continue;
                }
                let profile_start = profile_id * program.drug_count();
                for drug in 0..program.drug_count() {
                    let pair = pair_base + drug;
                    let any_r = profiles.profiles[profile_start + drug];
                    let potency = program.pair_potency()[pair];
                    expected_sum[pair] += any_r * count as f64;
                    expected_positive[pair] += u64::from(any_r > 0.0) * count;
                    let mic = if potency <= 1.0e-9 {
                        1.0e12
                    } else {
                        1.0 / ((1.0 - any_r).clamp(1.0e-6, 1.0) * potency)
                    };
                    expected_mic_sum[pair] += mic * count as f64;
                    expected_mic_lt2[pair] += u64::from(any_r < 1.0 - 0.5 / potency) * count;
                }
            }
        }

        assert_eq!(actual.positive_by_pair, expected_positive);
        assert_eq!(actual.mic_lt2_by_pair, expected_mic_lt2);
        for (cell, (&actual, &expected)) in actual.sum_by_pair.iter().zip(&expected_sum).enumerate()
        {
            assert!(
                (actual - expected).abs() <= 1e-12 * expected.abs().max(1.0),
                "infection resistance sum differs at cell {cell}: {actual} vs {expected}"
            );
        }
        for (cell, (&actual, &expected)) in actual
            .mic_sum_by_pair
            .iter()
            .zip(&expected_mic_sum)
            .enumerate()
        {
            assert!(
                (actual - expected).abs() <= 1e-12 * expected.abs().max(1.0),
                "standardized MIC sum differs at cell {cell}: {actual} vs {expected}"
            );
        }
    }

    #[test]
    fn sparse_lane_summary_updates_match_profile_count_reduction() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Microbiome);
        let bacteria_idx = 5usize;
        let mut ids = Vec::new();
        for record in 0..512usize {
            let mask = (1u64 << (record % program.mechanism_count()))
                | (1u64 << ((record * 13 + 7) % program.mechanism_count()));
            ids.push(table.activate_mask(&program, bacteria_idx, mask));
        }
        for record in (0..ids.len()).step_by(3) {
            let next_mask = 1u64 << ((record * 17 + 11) % program.mechanism_count());
            ids[record] =
                table.transition_mask(&program, bacteria_idx, ids[record], next_mask, false);
        }
        for record in (0..ids.len()).step_by(5) {
            table.deactivate(bacteria_idx, ids[record]);
        }

        let actual = table.collect_summary();
        let bacteria = &table.bacteria[bacteria_idx];
        let mut expected_sum = vec![0.0; program.drug_count()];
        let mut expected_positive = vec![0u64; program.drug_count()];
        let mut expected_records = 0u64;
        for (id_idx, &count) in bacteria.counts.iter().enumerate() {
            if count == 0 {
                continue;
            }
            expected_records += count;
            let start = id_idx * program.drug_count();
            for drug_idx in 0..program.drug_count() {
                let value = bacteria.profiles[start + drug_idx];
                expected_sum[drug_idx] += value * table.profile_scale * count as f64;
                expected_positive[drug_idx] += u64::from(value > 0.0) * count;
            }
        }

        let pair_base = bacteria_idx * program.drug_count();
        assert_eq!(actual.records, expected_records);
        assert_eq!(
            &actual.positive_by_pair[pair_base..pair_base + program.drug_count()],
            expected_positive
        );
        for (&actual, expected) in actual.sum_by_pair[pair_base..pair_base + program.drug_count()]
            .iter()
            .zip(expected_sum)
        {
            assert!((actual - expected).abs() <= 1e-9);
        }
    }

    #[test]
    fn deferred_summary_matches_incremental_profile_totals() {
        let program = V3ScientificProgram::from_default_store();
        let compartment = ResistanceCompartment::Microbiome;
        let mut incremental =
            ResistanceGenotypeTable::new_with_summary_mode(&program, compartment, true);
        let mut deferred =
            ResistanceGenotypeTable::new_with_summary_mode(&program, compartment, false);
        let bacteria_idx = 5usize;
        let mut incremental_ids = Vec::new();
        let mut deferred_ids = Vec::new();
        for record in 0..1_024usize {
            let mask = (1u64 << (record % program.mechanism_count()))
                | (1u64 << ((record * 13 + 7) % program.mechanism_count()));
            incremental_ids.push(incremental.activate_mask(&program, bacteria_idx, mask));
            deferred_ids.push(deferred.activate_mask(&program, bacteria_idx, mask));
        }
        assert_eq!(incremental_ids, deferred_ids);
        for record in (0..incremental_ids.len()).step_by(3) {
            let next_mask = 1u64 << ((record * 17 + 11) % program.mechanism_count());
            incremental_ids[record] = incremental.transition_mask(
                &program,
                bacteria_idx,
                incremental_ids[record],
                next_mask,
                false,
            );
            deferred_ids[record] = deferred.transition_mask(
                &program,
                bacteria_idx,
                deferred_ids[record],
                next_mask,
                false,
            );
        }
        assert_eq!(incremental_ids, deferred_ids);
        for record in (0..incremental_ids.len()).step_by(5) {
            incremental.deactivate(bacteria_idx, incremental_ids[record]);
            deferred.deactivate(bacteria_idx, deferred_ids[record]);
        }

        let incremental_summary = incremental.collect_summary();
        let deferred_summary = deferred.collect_summary();
        assert_eq!(incremental_summary.records, deferred_summary.records);
        assert_eq!(
            incremental_summary.positive_records_by_bacteria,
            deferred_summary.positive_records_by_bacteria
        );
        assert_eq!(
            incremental_summary.positive_by_pair,
            deferred_summary.positive_by_pair
        );
        for (&incremental, &deferred) in incremental_summary
            .sum_by_pair
            .iter()
            .zip(&deferred_summary.sum_by_pair)
        {
            assert!((incremental - deferred).abs() <= 1e-9);
        }
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn avx512_profile_summary_matches_scalar_reduction_bitwise() {
        if !genotype_profile_summary_avx512_available() {
            eprintln!(
                "skipping native genotype profile summary test because AVX-512 is unavailable"
            );
            return;
        }

        let program = V3ScientificProgram::from_default_store();
        let drug_count = program.drug_count();
        let bacteria_idx = 5usize;
        let mut table = ResistanceGenotypeTable::new_with_summary_mode(
            &program,
            ResistanceCompartment::Microbiome,
            false,
        );
        for profile_idx in 0..257usize {
            let mut profile = vec![0.0; drug_count];
            for (drug_idx, value) in profile.iter_mut().enumerate() {
                if (profile_idx + drug_idx * 3) % 5 != 0 {
                    *value = ((profile_idx * 17 + drug_idx * 11) % 101) as f64 / 17.0;
                }
            }
            let id = table.bacteria[bacteria_idx].intern_profile(&profile, drug_count);
            let count = ((profile_idx * 37) % 997 + 1) as u64;
            table.bacteria[bacteria_idx].activate_count(id, count, drug_count);
        }
        let inactive_profile = vec![1.25; drug_count];
        table.bacteria[bacteria_idx].intern_profile(&inactive_profile, drug_count);

        let bacteria = &table.bacteria[bacteria_idx];
        let mut scalar_sum = vec![0.0; drug_count];
        let mut scalar_positive = vec![0u64; drug_count];
        let scalar_positive_records = collect_bacteria_profile_summary_scalar(
            bacteria,
            drug_count,
            &mut scalar_sum,
            &mut scalar_positive,
        );
        let mut native_sum = vec![0.0; drug_count];
        let mut native_positive = vec![0u64; drug_count];
        let native_positive_records = collect_bacteria_profile_summary_avx512(
            bacteria,
            drug_count,
            &mut native_sum,
            &mut native_positive,
        );

        assert_eq!(native_positive, scalar_positive);
        assert_eq!(native_positive_records, scalar_positive_records);
        for (drug_idx, (&native, &scalar)) in native_sum.iter().zip(&scalar_sum).enumerate() {
            assert_eq!(
                native.to_bits(),
                scalar.to_bits(),
                "genotype summary differs at drug lane {drug_idx}"
            );
        }
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn avx512_infection_detail_matches_scalar_reduction_bitwise() {
        if !genotype_profile_summary_avx512_available() {
            eprintln!("skipping native genotype detail test because AVX-512 is unavailable");
            return;
        }

        let program = V3ScientificProgram::from_default_store();
        let drug_count = program.drug_count();
        let bacteria_idx = 5usize;
        let mut table = ResistanceGenotypeTable::new_with_summary_mode(
            &program,
            ResistanceCompartment::Infection,
            false,
        );
        for profile_idx in 0..257usize {
            let mask = (1u64 << (profile_idx % program.mechanism_count()))
                | (1u64 << ((profile_idx * 17 + 3) % program.mechanism_count()))
                | (1u64 << ((profile_idx * 31 + 11) % program.mechanism_count()));
            table.activate_mask_count(
                &program,
                bacteria_idx,
                mask,
                ((profile_idx * 37) % 997 + 1) as u64,
            );
        }
        table.activate_mask_count(&program, bacteria_idx, 0, 1_003);

        let range = bacteria_idx * drug_count..(bacteria_idx + 1) * drug_count;
        let bacteria = &table.bacteria[bacteria_idx];
        let mut scalar_sum = vec![0.0; drug_count];
        let mut scalar_positive = vec![0; drug_count];
        let mut scalar_mic = vec![0.0; drug_count];
        let mut scalar_lt2 = vec![0; drug_count];
        let scalar_positive_records = collect_bacteria_profile_detail_scalar(
            bacteria,
            drug_count,
            &table.pair_potency[range.clone()],
            &table.mic_baseline_by_pair[range.clone()],
            &table.mic_lt2_threshold_by_pair[range.clone()],
            &mut scalar_sum,
            &mut scalar_positive,
            &mut scalar_mic,
            &mut scalar_lt2,
        );
        let mut native_sum = vec![0.0; drug_count];
        let mut native_positive = vec![0; drug_count];
        let mut native_mic = vec![0.0; drug_count];
        let mut native_lt2 = vec![0; drug_count];
        let native_positive_records = collect_bacteria_profile_detail_avx512(
            bacteria,
            drug_count,
            &table.pair_potency[range.clone()],
            &table.mic_baseline_by_pair[range.clone()],
            &table.mic_lt2_threshold_by_pair[range],
            &mut native_sum,
            &mut native_positive,
            &mut native_mic,
            &mut native_lt2,
        );

        assert_eq!(native_positive_records, scalar_positive_records);
        assert_eq!(native_positive, scalar_positive);
        assert_eq!(native_lt2, scalar_lt2);
        for drug in 0..drug_count {
            assert_eq!(native_sum[drug].to_bits(), scalar_sum[drug].to_bits());
            assert_eq!(native_mic[drug].to_bits(), scalar_mic[drug].to_bits());
        }
    }

    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    #[test]
    fn avx512_compact_microbiome_detail_matches_scalar_reduction_bitwise() {
        if !genotype_profile_summary_avx512_available() {
            eprintln!("skipping native compact detail test because AVX-512 is unavailable");
            return;
        }

        let drug_count = 13usize;
        let profile_count = 131usize;
        let lookup_offsets = (0..drug_count)
            .map(|drug| (drug * 7) as u32)
            .collect::<Vec<_>>();
        let lookup_values = (0..drug_count * 7)
            .map(|cell| (cell % 7) as f64 * 0.125)
            .collect::<Vec<_>>();
        let compact_profiles = (0..profile_count * drug_count)
            .map(|cell| ((cell * 11 + cell / drug_count * 3) % 7) as u16)
            .collect::<Vec<_>>();
        let counts = (0..profile_count)
            .map(|profile| ((profile * 37) % 1_009 + 1) as u64)
            .collect::<Vec<_>>();
        let mut scalar_sum = vec![0.0; drug_count];
        let mut scalar_positive = vec![0; drug_count];
        let scalar_records = collect_compact_microbiome_profile_detail_scalar(
            &compact_profiles,
            &lookup_offsets,
            &lookup_values,
            &counts,
            drug_count,
            0.5,
            &mut scalar_sum,
            &mut scalar_positive,
        );
        let mut native_sum = vec![0.0; drug_count];
        let mut native_positive = vec![0; drug_count];
        let native_records = collect_compact_microbiome_profile_detail_avx512(
            &compact_profiles,
            &lookup_offsets,
            &lookup_values,
            &counts,
            drug_count,
            0.5,
            &mut native_sum,
            &mut native_positive,
        );

        assert_eq!(native_records, scalar_records);
        assert_eq!(native_positive, scalar_positive);
        for drug in 0..drug_count {
            assert_eq!(native_sum[drug].to_bits(), scalar_sum[drug].to_bits());
        }
    }

    #[test]
    fn infection_profile_context_follows_profile_and_location_transitions() {
        let program = V3ScientificProgram::from_default_store();
        let bacteria_idx = 5;
        let mut table = ResistanceGenotypeTable::new_with_summary_mode(
            &program,
            ResistanceCompartment::Infection,
            false,
        );
        let resistant_mask = (0..program.mechanism_count())
            .map(|mechanism| 1u64 << mechanism)
            .find(|&mask| {
                let id = table.intern_canonical_mask(&program, bacteria_idx, mask);
                table
                    .profile(bacteria_idx, id)
                    .iter()
                    .any(|&value| value > 0.0)
            })
            .expect("test bacterium must have a positive resistance profile");
        let context = InfectionProfileContext {
            hospital_acquired: true,
            hospitalized: true,
        };
        let profile =
            table.activate_mask_with_context(&program, bacteria_idx, resistant_mask, context);
        let expected = table.profile(bacteria_idx, profile).to_vec();

        let summary = table.collect_summary();
        let base = bacteria_idx * program.drug_count();
        let expected_q: Vec<u64> = expected
            .iter()
            .map(|&value| u64::from(current_v1_resistance_numerator(value)))
            .collect();
        assert_eq!(
            &summary.hospital_acquired_sum_q_by_pair[base..base + program.drug_count()],
            expected_q.as_slice()
        );
        assert!(
            summary.hospitalized_positive_by_pair[base..base + program.drug_count()]
                .iter()
                .zip(&expected)
                .all(|(&count, &value)| count == u64::from(value > 0.0))
        );

        table.set_profile_hospitalized(bacteria_idx, profile, false);
        let summary = table.collect_summary();
        assert!(
            summary.hospitalized_positive_by_pair[base..base + program.drug_count()]
                .iter()
                .all(|&count| count == 0)
        );
        assert_eq!(
            &summary.hospital_acquired_sum_q_by_pair[base..base + program.drug_count()],
            expected_q.as_slice()
        );

        table.deactivate_with_context(
            bacteria_idx,
            profile,
            InfectionProfileContext {
                hospitalized: false,
                ..context
            },
        );
        let summary = table.collect_summary();
        assert!(
            summary.hospital_acquired_sum_q_by_pair[base..base + program.drug_count()]
                .iter()
                .all(|&value| value == 0)
        );
    }

    #[test]
    fn current_v1_bounded_resistance_matches_u16_round_trip() {
        assert_eq!(current_v1_bounded_resistance(0.0), 0.0);
        assert_eq!(current_v1_bounded_resistance(1.0), 1.0);
        assert_eq!(
            current_v1_bounded_resistance(0.5),
            (0.5 * u16::MAX as f64).round() / u16::MAX as f64
        );
        assert_eq!(current_v1_bounded_resistance(1.7), 1.0);
        assert_eq!(current_v1_bounded_resistance(-0.2), 0.0);
        assert_eq!(current_v1_bounded_resistance(f64::NAN), 0.0);
        assert_eq!(current_v1_bounded_resistance(f64::INFINITY), 0.0);
        for value in [1.0e-9, 0.1, 0.25, 1.0 / 3.0, 0.618_033_988_75, 0.999_999] {
            assert_eq!(
                current_v1_bounded_resistance(value).to_bits(),
                ((value.clamp(0.0, 1.0) * u16::MAX as f64).round() / u16::MAX as f64).to_bits()
            );
        }
    }

    #[test]
    fn current_v1_resistance_numerator_is_the_exact_u16_grid_store() {
        // Match the original V1 `BoundedResistanceU16::store`. Clamp finite
        // values to [0, 1] and use `round(x * 65535)`. Non-finite values store as zero.
        for q in [0u64, 1, 2, 31, 41, 32_767, 32_768, 65_534, 65_535] {
            assert_eq!(
                current_v1_resistance_numerator(q as f64 / u16::MAX as f64),
                q as u16,
                "grid round trip for numerator {q}"
            );
        }
        // Half-way rounds away from zero (Rust f64::round), matching v1.
        assert_eq!(current_v1_resistance_numerator(0.5), 32_768);
        // Finite clamp to the [0, 1] store bounds.
        assert_eq!(current_v1_resistance_numerator(1.7), u16::MAX);
        assert_eq!(current_v1_resistance_numerator(-0.2), 0);
        assert_eq!(current_v1_resistance_numerator(-1.0), 0);
        // Non-finite stores as zero.
        assert_eq!(current_v1_resistance_numerator(f64::NAN), 0);
        assert_eq!(current_v1_resistance_numerator(f64::INFINITY), 0);
        assert_eq!(current_v1_resistance_numerator(f64::NEG_INFINITY), 0);
    }

    #[test]
    fn b10_profile_predicate_uses_stored_u16_positivity_not_raw_f64() {
        let program = V3ScientificProgram::from_default_store();
        let bacteria = 0;
        let mut table = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
        let mut profile = vec![0.0; program.drug_count()];

        // Raw-positive but below the first quantized numerator: official v1
        // stores and reloads zero, so B10 must remain false.
        profile[0] = 0.49 / u16::MAX as f64;
        let below = table.activate_profile(bacteria, &profile);
        assert!(table.profile_has_any_positive(bacteria, below));
        assert!(!table.profile_has_any_stored_positive(bacteria, below));
        table.deactivate(bacteria, below);

        // Exactly one stored numerator is positive; other negative and
        // non-finite lanes never create membership.
        profile.fill(0.0);
        profile[0] = 1.0 / u16::MAX as f64;
        profile[1] = -1.0;
        profile[2] = f64::NAN;
        let one = table.activate_profile(bacteria, &profile);
        assert!(table.profile_has_any_stored_positive(bacteria, one));
        table.deactivate(bacteria, one);
    }

    #[test]
    fn s67_integer_numerators_are_order_and_history_exact_floats_are_not() {
        // Adding q/65535 values in binary f64 is order-dependent.
        let x = |q: u64| q as f64 / u16::MAX as f64;
        let left = (x(1) + x(2)) + x(31);
        let right = x(1) + (x(2) + x(31));
        assert_ne!(
            left.to_bits(),
            right.to_bits(),
            "legacy float association witness must differ in bits"
        );
        // ...while the integer numerators are exact under every association.
        assert_eq!((1u64 + 2) + 31, 1 + (2 + 31));

        // Counterexample 2: the legacy float-delta transition path is
        // history-dependent — a direct q=1 stock differs in bits from the
        // q=1 -> q=65535 -> q=1 float-delta transition...
        let direct = x(1);
        let mut transitioned = x(1);
        transitioned += x(65_535) - x(1);
        transitioned += x(1) - x(65_535);
        assert_ne!(
            direct.to_bits(),
            transitioned.to_bits(),
            "legacy float transition witness must differ in bits"
        );
        // ...while the integer numerator stock is exact under the same
        // transition history.
        let mut stock = 1u64;
        stock = stock
            .checked_add(65_535 - 1)
            .and_then(|value| value.checked_sub(65_535 - 1))
            .expect("integer transition is exact");
        assert_eq!(stock, 1);
        // The single external-boundary conversion of both integer states is
        // identical.
        assert_eq!(
            (34u64 as f64 / u16::MAX as f64).to_bits(),
            ((1u64 + 2 + 31) as f64 / u16::MAX as f64).to_bits()
        );
    }

    #[test]
    fn hospitalized_sum_follows_profile_and_location_transitions() {
        let program = V3ScientificProgram::from_default_store();
        let bacteria_idx = 5;
        let mut table = ResistanceGenotypeTable::new_with_summary_mode(
            &program,
            ResistanceCompartment::Infection,
            false,
        );
        let resistant_mask = (0..program.mechanism_count())
            .map(|mechanism| 1u64 << mechanism)
            .find(|&mask| {
                let id = table.intern_canonical_mask(&program, bacteria_idx, mask);
                table
                    .profile(bacteria_idx, id)
                    .iter()
                    .any(|&value| value > 0.0)
            })
            .expect("test bacterium must have a positive resistance profile");
        let context = InfectionProfileContext {
            hospital_acquired: false,
            hospitalized: true,
        };
        let profile =
            table.activate_mask_with_context(&program, bacteria_idx, resistant_mask, context);
        let expected: Vec<u64> = table
            .profile(bacteria_idx, profile)
            .iter()
            .map(|&value| u64::from(current_v1_resistance_numerator(value)))
            .collect();

        let summary = table.collect_summary();
        let base = bacteria_idx * program.drug_count();
        assert_eq!(
            &summary.hospitalized_sum_q_by_pair[base..base + program.drug_count()],
            expected.as_slice()
        );

        table.set_profile_hospitalized(bacteria_idx, profile, false);
        let summary = table.collect_summary();
        assert!(
            summary.hospitalized_sum_q_by_pair[base..base + program.drug_count()]
                .iter()
                .all(|&value| value == 0)
        );
        assert!(
            summary.hospitalized_positive_by_pair[base..base + program.drug_count()]
                .iter()
                .all(|&count| count == 0)
        );

        table.set_profile_hospitalized(bacteria_idx, profile, true);
        let summary = table.collect_summary();
        assert_eq!(
            &summary.hospitalized_sum_q_by_pair[base..base + program.drug_count()],
            expected.as_slice()
        );

        table.deactivate_with_context(bacteria_idx, profile, context);
        let summary = table.collect_summary();
        assert!(
            summary.hospitalized_sum_q_by_pair[base..base + program.drug_count()]
                .iter()
                .all(|&value| value == 0)
        );
    }

    #[test]
    fn hospitalized_sum_ignores_acquisition_context_only_records() {
        // S67 keys on CURRENT hospital location, never the acquisition
        // context: a hospital-acquired but currently community record feeds
        // `hospital_acquired_sum_q_by_pair` only.
        let program = V3ScientificProgram::from_default_store();
        let bacteria_idx = 5;
        let mut table = ResistanceGenotypeTable::new_with_summary_mode(
            &program,
            ResistanceCompartment::Infection,
            false,
        );
        let resistant_mask = (0..program.mechanism_count())
            .map(|mechanism| 1u64 << mechanism)
            .find(|&mask| {
                let id = table.intern_canonical_mask(&program, bacteria_idx, mask);
                table
                    .profile(bacteria_idx, id)
                    .iter()
                    .any(|&value| value > 0.0)
            })
            .expect("test bacterium must have a positive resistance profile");
        let profile = table.activate_mask_with_context(
            &program,
            bacteria_idx,
            resistant_mask,
            InfectionProfileContext {
                hospital_acquired: true,
                hospitalized: false,
            },
        );
        let summary = table.collect_summary();
        let base = bacteria_idx * program.drug_count();
        assert!(
            summary.hospitalized_sum_q_by_pair[base..base + program.drug_count()]
                .iter()
                .all(|&value| value == 0),
            "acquisition context must not feed the current-location sum"
        );
        assert!(
            summary.hospital_acquired_sum_q_by_pair[base..base + program.drug_count()]
                .iter()
                .any(|&value| value != 0),
            "the acquisition plane must carry the same record"
        );
        // Admission moves the record onto the S67 plane with the exact
        // u16-grid numerator profile values.
        table.set_profile_hospitalized(bacteria_idx, profile, true);
        let summary = table.collect_summary();
        let expected: Vec<u64> = table
            .profile(bacteria_idx, profile)
            .iter()
            .map(|&value| u64::from(current_v1_resistance_numerator(value)))
            .collect();
        assert_eq!(
            &summary.hospitalized_sum_q_by_pair[base..base + program.drug_count()],
            expected.as_slice()
        );
    }

    #[test]
    fn hospitalized_sum_tracks_mask_transitions() {
        let program = V3ScientificProgram::from_default_store();
        let bacteria_idx = 5;
        let mut table = ResistanceGenotypeTable::new_with_summary_mode(
            &program,
            ResistanceCompartment::Infection,
            false,
        );
        let context = InfectionProfileContext {
            hospital_acquired: false,
            hospitalized: true,
        };
        let old_id = table.activate_mask_with_context(&program, bacteria_idx, 0, context);
        let next_mask = (0..program.mechanism_count())
            .map(|mechanism| 1u64 << mechanism)
            .find(|&mask| {
                let id = table.intern_canonical_mask(&program, bacteria_idx, mask);
                table
                    .profile(bacteria_idx, id)
                    .iter()
                    .any(|&value| value > 0.0)
            })
            .expect("test bacterium must have a positive resistance profile");
        let base = bacteria_idx * program.drug_count();
        let plane = table.collect_summary().hospitalized_sum_q_by_pair;
        let before = plane[base..base + program.drug_count()].to_vec();
        let old_profile = table.profile(bacteria_idx, old_id).to_vec();

        let next_id = table.transition_mask_with_context(
            &program,
            bacteria_idx,
            old_id,
            next_mask,
            false,
            context,
        );
        assert_ne!(next_id, old_id);
        let next_profile = table.profile(bacteria_idx, next_id).to_vec();
        let summary = table.collect_summary();
        for (drug, ((&prior, &old), &new)) in before
            .iter()
            .zip(old_profile.iter())
            .zip(next_profile.iter())
            .enumerate()
        {
            let expected = prior
                .checked_add(u64::from(current_v1_resistance_numerator(new)))
                .and_then(|value| {
                    value.checked_sub(u64::from(current_v1_resistance_numerator(old)))
                })
                .expect("exact S67 numerator transition");
            assert_eq!(
                summary.hospitalized_sum_q_by_pair[base + drug],
                expected,
                "hospitalized any_r numerator sum must track the mask transition at drug {drug}"
            );
        }

        let snapshot =
            summary.hospitalized_sum_q_by_pair[base..base + program.drug_count()].to_vec();
        let unchanged = table.transition_mask_with_context(
            &program,
            bacteria_idx,
            next_id,
            next_mask,
            false,
            context,
        );
        assert_eq!(unchanged, next_id);
        let summary = table.collect_summary();
        assert_eq!(
            &summary.hospitalized_sum_q_by_pair[base..base + program.drug_count()],
            snapshot.as_slice(),
            "an unchanged-mask transition must leave the hospitalized any_r sum untouched"
        );
    }

    #[test]
    fn hospitalized_sum_delta_drains_at_runtime_summary() {
        let program = V3ScientificProgram::from_default_store();
        let bacteria_idx = 5;
        let mut table = ResistanceGenotypeTable::new_with_summary_mode(
            &program,
            ResistanceCompartment::Infection,
            false,
        );
        let resistant_mask = (0..program.mechanism_count())
            .map(|mechanism| 1u64 << mechanism)
            .find(|&mask| {
                let id = table.intern_canonical_mask(&program, bacteria_idx, mask);
                table
                    .profile(bacteria_idx, id)
                    .iter()
                    .any(|&value| value > 0.0)
            })
            .expect("test bacterium must have a positive resistance profile");
        let context = InfectionProfileContext {
            hospital_acquired: false,
            hospitalized: true,
        };
        let profile =
            table.activate_mask_with_context(&program, bacteria_idx, resistant_mask, context);
        let raw = table.profile(bacteria_idx, profile).to_vec();
        let expected: Vec<u64> = raw
            .iter()
            .map(|&value| u64::from(current_v1_resistance_numerator(value)))
            .collect();
        let base = bacteria_idx * program.drug_count();
        let drug_count = program.drug_count();

        let mut summary = ResistanceGenotypeSummary::new(program.bacteria_count(), drug_count);
        table.collect_runtime_summary_into(&mut summary);
        assert_eq!(
            &summary.hospitalized_sum_q_by_pair[base..base + drug_count],
            expected.as_slice()
        );
        for (drug, (&raw, &numerator)) in raw.iter().zip(&expected).enumerate() {
            let delta = summary
                .context_deltas
                .iter()
                .find(|delta| delta.pair as usize == base + drug);
            if raw > 0.0 {
                let delta = delta.expect("changed pair must emit a context delta");
                assert_eq!(delta.hospitalized_sum_q, numerator as i64);
                assert_eq!(delta.hospitalized_positive, 1);
                assert_eq!(delta.hospital_acquired_sum_q, 0);
            } else {
                assert!(
                    delta.is_none(),
                    "untouched pair must not emit a context delta"
                );
            }
        }

        table.collect_runtime_summary_into(&mut summary);
        assert!(
            summary.context_deltas.is_empty(),
            "a runtime drain without intervening mutation must not emit context deltas"
        );

        table.set_profile_hospitalized(bacteria_idx, profile, false);
        table.collect_runtime_summary_into(&mut summary);
        for (drug, (&raw, &numerator)) in raw.iter().zip(&expected).enumerate() {
            if raw <= 0.0 {
                continue;
            }
            let delta = summary
                .context_deltas
                .iter()
                .find(|delta| delta.pair as usize == base + drug)
                .expect("removed hospitalized membership must emit a context delta");
            assert_eq!(delta.hospitalized_sum_q, -(numerator as i64));
            assert_eq!(delta.hospitalized_positive, -1);
        }
        assert!(summary.hospitalized_sum_q_by_pair[base..base + drug_count]
            .iter()
            .all(|&value| value == 0));
    }

    #[test]
    fn raise_only_canonical_dominance_reuses_canonical_profile() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Microbiome);
        let bacteria_idx = 5;
        let old_id = table.activate_mask(&program, bacteria_idx, 0);
        let (next_mask, canonical_next) = (0..program.mechanism_count())
            .find_map(|mechanism| {
                let next_mask = 1u64 << mechanism;
                let next = table.intern_canonical_mask(&program, bacteria_idx, next_mask);
                (next != old_id).then_some((next_mask, next))
            })
            .expect("test bacterium must have an applicable resistance mechanism");
        assert!(table
            .profile(bacteria_idx, old_id)
            .iter()
            .zip(table.profile(bacteria_idx, canonical_next))
            .all(|(&old, &new)| old <= new));

        let next = table.transition_mask(&program, bacteria_idx, old_id, next_mask, true);
        assert_eq!(next, canonical_next);
        assert_eq!(table.count(bacteria_idx, old_id), 0);
        assert_eq!(table.count(bacteria_idx, canonical_next), 1);
    }

    #[test]
    fn stored_snapshot_matches_per_record_quantization_across_programs() {
        fn program_at_scale(scale: f64) -> V3ScientificProgram {
            let mut map = crate::config::PARAMETERS.clone();
            map.insert("max_resistance_level".to_owned(), scale);
            let store = crate::config::parameter_store_from_map_for_test(&map);
            V3ScientificProgram::from_parameter_store(&store)
        }

        let full = program_at_scale(1.0);
        let fractional = program_at_scale(0.375);
        let tiny = program_at_scale(0.49 / f64::from(u16::MAX));
        let zero = program_at_scale(0.0);
        for program in [&full, &tiny, &fractional, &zero, &full] {
            let (_, _, values) = program.canonical_microbiome_resistance_lookup();
            let numerators = program.stored_microbiome_numerators();
            assert_eq!(numerators.len(), values.len());
            for (&actual, &value) in numerators.iter().zip(values) {
                assert_eq!(
                    actual,
                    current_v1_resistance_numerator(value * program.max_resistance_level())
                );
            }
        }

        // The nonzero scales share the same compact codes while producing
        // different stored counts. Also exercise a table with a different scale.
        for (owner, program) in [
            (&full, &full),
            (&tiny, &tiny),
            (&zero, &zero),
            (&fractional, &fractional),
            (&tiny, &full),
            (&full, &tiny),
        ] {
            let mut table = CanonicalMicrobiomeGenotypeTable::new(owner);
            let bacteria_count = program.bacteria_count();
            let width = program.drug_count();
            let mask = (0..program.mechanism_count()).fold(0u64, |bits, i| bits | (1u64 << i));
            let mut sums = vec![0u64; program.pair_count()];
            let mut positives = vec![0u64; program.pair_count()];
            let mut records = vec![0u64; bacteria_count];
            for (bacteria, total) in records.iter_mut().enumerate() {
                for code in [0, mask, mask, mask] {
                    table.activate_mask(owner, bacteria, code);
                    let mut positive = false;
                    for drug in 0..width {
                        let pair = bacteria * width + drug;
                        let value = program.canonical_microbiome_resistance(bacteria, drug, code);
                        let q =
                            current_v1_resistance_numerator(value * owner.max_resistance_level());
                        sums[pair] += u64::from(q);
                        positives[pair] += u64::from(q != 0);
                        positive |= q != 0;
                    }
                    *total += u64::from(positive);
                }
            }

            for detail in [false, true] {
                let mut native =
                    ResistanceGenotypeSummary::new_with_detail(bacteria_count, width, detail);
                table.collect_summary_into(program, &mut native);
                let mut actual = native.clone();
                actual.sum_q_by_pair.fill(u64::MAX);
                table.collect_stored_summary_into(program, &mut actual);
                assert_eq!(actual.sum_q_by_pair, sums);
                assert_eq!(actual.positive_by_pair, positives);
                assert_eq!(actual.positive_records_by_bacteria, records);
                assert_eq!(
                    actual.majority_records_by_bacteria,
                    native.majority_records_by_bacteria
                );
                assert_eq!(actual.records, native.records);
                assert_eq!(actual.profile_cells, native.profile_cells);
                assert_eq!(
                    actual.hospital_acquired_sum_q_by_pair,
                    native.hospital_acquired_sum_q_by_pair
                );
                assert_eq!(
                    actual.hospitalized_positive_by_pair,
                    native.hospitalized_positive_by_pair
                );
                assert_eq!(
                    actual.hospitalized_sum_q_by_pair,
                    native.hospitalized_sum_q_by_pair
                );
                assert_eq!(actual.mic_lt2_by_pair, native.mic_lt2_by_pair);
                assert!(actual.context_deltas.is_empty() && actual.mechanism_deltas.is_empty());
                for (left, right) in [
                    (&actual.sum_by_pair, &native.sum_by_pair),
                    (&actual.mic_sum_by_pair, &native.mic_sum_by_pair),
                ] {
                    assert!(left
                        .iter()
                        .map(|v| v.to_bits())
                        .eq(right.iter().map(|v| v.to_bits())));
                }
                if owner.max_resistance_level() <= f64::EPSILON {
                    assert!(native.positive_by_pair.iter().all(|&count| count == 0));
                    assert!(actual.sum_q_by_pair.iter().all(|&q| q == 0));
                } else if owner.max_resistance_level() == tiny.max_resistance_level() {
                    assert!(native.positive_by_pair.iter().any(|&count| count != 0));
                    assert!(actual.positive_by_pair.iter().all(|&count| count == 0));
                } else {
                    assert!(actual.sum_q_by_pair.iter().any(|&q| q != 0));
                }
            }
            assert!(table.stored_resistant_record_counts(program).eq(records));

            // Leave one of the three nonzero masks active after the snapshot.
            for bacteria in 0..bacteria_count {
                let id = table.intern_canonical_mask(owner, bacteria, mask);
                table.transition_canonical_mask(owner, bacteria, id, mask, 0);
                table.deactivate(owner, bacteria, id);
            }
            let expected = (0..bacteria_count).map(|bacteria| {
                u64::from((0..width).any(|drug| {
                    let value = program.canonical_microbiome_resistance(bacteria, drug, mask);
                    current_v1_resistance_numerator(value * owner.max_resistance_level()) != 0
                }))
            });
            assert!(table.stored_resistant_record_counts(program).eq(expected));
        }
    }

    #[test]
    #[should_panic(expected = "resistant microbiome stock diverged from profile reduction")]
    fn sparse_stored_snapshot_detects_corrupt_native_stock() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&program);
        let mut summary = ResistanceGenotypeSummary::new_with_detail(
            program.bacteria_count(),
            program.drug_count(),
            true,
        );
        table.bacteria[0].resistant_records = 1;
        table.collect_stored_summary_into(&program, &mut summary);
    }

    #[test]
    #[should_panic(expected = "resistant microbiome stock diverged from profile reduction")]
    fn sparse_stored_snapshot_checks_native_stock_with_a_foreign_reader() {
        let owner = V3ScientificProgram::from_default_store();
        let reader = V3ScientificProgram::from_default_store();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&owner);
        assert!(!table.can_reuse_record_flags(&reader));
        let mut summary = ResistanceGenotypeSummary::new_with_detail(
            owner.bacteria_count(),
            owner.drug_count(),
            true,
        );
        table.bacteria[0].resistant_records = 1;
        table.collect_stored_summary_into(&reader, &mut summary);
    }

    #[test]
    #[should_panic(expected = "profile flag count mismatch")]
    fn report_flags_reject_truncated_columns() {
        let owner = V3ScientificProgram::from_default_store();
        let table = CanonicalMicrobiomeGenotypeTable::new(&owner);
        table.bacteria[0].count_flagged_records(&[]);
    }

    #[test]
    fn report_flags_direct_slot_insertion_revokes_owner() {
        let owner = V3ScientificProgram::from_default_store();
        let writer = V3ScientificProgram::from_default_store();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&owner);
        let b = (0..owner.bacteria_count())
            .find(|&b| {
                (0..owner.drug_count())
                    .any(|d| owner.canonical_microbiome_resistance(b, d, u64::MAX) > 0.0)
            })
            .unwrap();
        let count = table.bacteria[b].counts.len();
        table.bacteria[b].intern_profile(&writer, b, u64::MAX, &mut table.flag_owner);
        assert_eq!(table.bacteria[b].counts.len(), count + 1);
        assert!(!table.can_reuse_record_flags(&owner));
        assert!(!table.can_reuse_record_flags(&writer));
    }

    #[test]
    fn record_flags_follow_the_program_across_moves_but_not_recompilation() {
        let program = V3ScientificProgram::from_default_store();
        let table = CanonicalMicrobiomeGenotypeTable::new(&program);
        let shared = Arc::new(program);
        let alias = Arc::clone(&shared);
        drop(shared);
        assert!(table.can_reuse_record_flags(&alias));
        drop(alias);

        let replay = V3ScientificProgram::from_default_store();
        assert!(!table.can_reuse_record_flags(&replay));
        let fresh = CanonicalMicrobiomeGenotypeTable::new(&replay);
        assert!(fresh.can_reuse_record_flags(&replay));
    }

    #[test]
    fn sparse_stored_snapshot_matches_dense_after_reusing_profile_ids() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&program);
        let (bacteria, width) = (program.bacteria_count(), program.drug_count());
        let (_, offsets, values) = program.canonical_microbiome_resistance_lookup();
        let mut active = Vec::new();
        for round in 0..3u64 {
            for b in 0..bacteria {
                for i in 0..36u64 {
                    let bits = mix_u64((b as u64) << 32 | i | (round << 8));
                    let mask = match round {
                        0 => bits,
                        1 => 1 << (i as usize % program.mechanism_count()),
                        _ => bits & bits.rotate_left(7),
                    };
                    let id = table.activate_mask(&program, b, mask);
                    active.push((b, id));
                }
            }
            for detail in [true, false] {
                let mut dense = ResistanceGenotypeSummary::new_with_detail(bacteria, width, detail);
                table.collect_summary_into(&program, &mut dense);
                dense.positive_by_pair.fill(0);
                dense.positive_records_by_bacteria.fill(0);
                table.add_stored_counts(&mut dense, offsets, |i| {
                    current_v1_resistance_numerator(values[i] * program.max_resistance_level())
                });
                let mut actual =
                    ResistanceGenotypeSummary::new_with_detail(bacteria, width, detail);
                table.collect_stored_summary_into(&program, &mut actual);
                assert_eq!(actual.sum_q_by_pair, dense.sum_q_by_pair);
                assert_eq!(actual.positive_by_pair, dense.positive_by_pair);
                assert_eq!(
                    actual.positive_records_by_bacteria,
                    dense.positive_records_by_bacteria
                );
                assert_eq!(
                    actual.majority_records_by_bacteria,
                    dense.majority_records_by_bacteria
                );
                assert!(table
                    .stored_resistant_record_counts(&program)
                    .eq(dense.positive_records_by_bacteria));
                for (a, b) in actual.sum_by_pair.iter().zip(dense.sum_by_pair) {
                    assert_eq!(a.to_bits(), b.to_bits());
                }
            }
            for (b, id) in active.drain(..) {
                table.deactivate(&program, b, id);
            }
            assert!(table.reclaim_inactive_profiles(&program) > 0);
        }
    }

    #[test]
    fn projected_report_codes_match_the_stored_rows() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&program);
        let (bacteria, width) = (program.bacteria_count(), program.drug_count());
        for b in 0..bacteria {
            for i in 0..32u64 {
                table.activate_mask(&program, b, mix_u64((b as u64) << 32 | i));
            }
        }
        assert!(table.can_reuse_record_flags(&program));
        let mut projected = ResistanceGenotypeSummary::new_with_detail(bacteria, width, true);
        let mut stored = ResistanceGenotypeSummary::new_with_detail(bacteria, width, true);
        table.collect_stored_summary_into(&program, &mut projected);
        table.collect_sparse_stored_into::<false>(
            &program,
            &mut stored,
            program.stored_microbiome_numerators(),
        );
        assert_eq!(projected.sum_q_by_pair, stored.sum_q_by_pair);
        assert_eq!(projected.positive_by_pair, stored.positive_by_pair);
        assert_eq!(
            projected.positive_records_by_bacteria,
            stored.positive_records_by_bacteria
        );
        assert_eq!(
            projected.majority_records_by_bacteria,
            stored.majority_records_by_bacteria
        );
        for (a, b) in projected.sum_by_pair.iter().zip(&stored.sum_by_pair) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }

    #[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
    #[test]
    #[should_panic(expected = "report code differs from stored lane")]
    fn report_selector_checks_native_extraction_against_the_stored_lane() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = CanonicalMicrobiomeGenotypeTable::new(&program);
        let b = (0..program.bacteria_count())
            .find(|&b| {
                (0..program.drug_count())
                    .any(|d| program.canonical_microbiome_resistance(b, d, u64::MAX) > 0.0)
            })
            .unwrap();
        let id = table.activate_mask(&program, b, u64::MAX);
        // The compact row is correct. A damaged representative must
        // therefore trip the independent native extraction check.
        table.bacteria[b].representative_masks[id.as_usize()] = 0;
        let mut summary = ResistanceGenotypeSummary::new_with_detail(
            program.bacteria_count(),
            program.drug_count(),
            true,
        );
        table.collect_stored_summary_into(&program, &mut summary);
    }

    #[test]
    fn interned_record_flags_separate_resistant_profiles_in_one_table() {
        // Single mechanisms span weak and strong resistance. At full scale
        // they split on the majority threshold. At one grid step, a value below
        // one half is stored as zero, so they split on stored positivity.
        for scale in [1.0, 1.0 / f64::from(u16::MAX)] {
            let mut map = crate::config::PARAMETERS.clone();
            map.insert("max_resistance_level".to_owned(), scale);
            let store = crate::config::parameter_store_from_map_for_test(&map);
            let program = V3ScientificProgram::from_parameter_store(&store);
            let (bacteria, width) = (program.bacteria_count(), program.drug_count());
            let threshold = program.microbiome_majority_threshold() / scale;
            let mut table = CanonicalMicrobiomeGenotypeTable::new(&program);
            // The second round reuses reclaimed IDs for different masks.
            for _ in 0..2 {
                let mut positive = vec![0u64; bacteria];
                let mut majority = vec![0u64; bacteria];
                let mut split = [false; 2];
                let mut active = Vec::new();
                for b in 0..bacteria {
                    for mechanism in 0..program.mechanism_count() {
                        let mask = 1u64 << mechanism;
                        let row = (0..width)
                            .map(|drug| program.canonical_microbiome_resistance(b, drug, mask))
                            .collect::<Vec<_>>();
                        let is_positive = row
                            .iter()
                            .any(|&v| current_v1_resistance_numerator(v * scale) != 0);
                        let is_majority = row.iter().any(|&v| v > 0.0 && v >= threshold);
                        if row.iter().any(|&v| v > 0.0) {
                            let flag = if scale == 1.0 {
                                is_majority
                            } else {
                                is_positive
                            };
                            split[usize::from(flag)] = true;
                        }
                        let records = 1 + mechanism as u64 % 3;
                        positive[b] += u64::from(is_positive) * records;
                        majority[b] += u64::from(is_majority) * records;
                        for _ in 0..records {
                            active.push((b, table.activate_mask(&program, b, mask)));
                        }
                    }
                }
                assert_eq!(
                    split, [true; 2],
                    "fixture needs both kinds of resistant profile"
                );

                let mut summary = ResistanceGenotypeSummary::new_with_detail(bacteria, width, true);
                table.collect_stored_summary_into(&program, &mut summary);
                assert_eq!(summary.positive_records_by_bacteria, positive);
                assert_eq!(summary.majority_records_by_bacteria, majority);
                assert!(table.stored_resistant_record_counts(&program).eq(positive));

                for (b, id) in active {
                    table.deactivate(&program, b, id);
                }
                assert!(table.reclaim_inactive_profiles(&program) > 0);
            }
        }
    }

    #[test]
    fn canonical_microbiome_transition_matches_generic_profile_path() {
        let program = V3ScientificProgram::from_default_store();
        let bacteria_idx = 5;
        let mut generic = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Microbiome);
        let mut specialized = CanonicalMicrobiomeGenotypeTable::new(&program);
        let generic_old = generic.activate_mask(&program, bacteria_idx, 0);
        let specialized_old = specialized.activate_mask(&program, bacteria_idx, 0);
        assert_eq!(generic_old, specialized_old);
        let next_mask = (0..program.mechanism_count())
            .map(|mechanism| 1u64 << mechanism)
            .find(|&mask| {
                (0..program.drug_count()).any(|drug_idx| {
                    program
                        .canonical_microbiome_resistance(bacteria_idx, drug_idx, mask)
                        .to_bits()
                        != program
                            .canonical_microbiome_resistance(bacteria_idx, drug_idx, 0)
                            .to_bits()
                })
            })
            .expect("test bacterium must have an applicable resistance mechanism");

        let generic_next =
            generic.transition_canonical_mask(&program, bacteria_idx, generic_old, 0, next_mask);
        let specialized_next = specialized.transition_canonical_mask(
            &program,
            bacteria_idx,
            specialized_old,
            0,
            next_mask,
        );
        assert_eq!(generic_next, specialized_next);
        for (drug_idx, &value) in generic
            .profile(bacteria_idx, generic_next)
            .iter()
            .enumerate()
        {
            assert_eq!(
                value.to_bits(),
                program
                    .canonical_microbiome_resistance(bacteria_idx, drug_idx, next_mask)
                    .to_bits()
            );
        }

        let generic_final =
            generic.transition_canonical_mask(&program, bacteria_idx, generic_next, next_mask, 0);
        let specialized_final = specialized.transition_canonical_mask(
            &program,
            bacteria_idx,
            specialized_next,
            next_mask,
            0,
        );
        assert_eq!(generic_final, specialized_final);
        let generic_summary = generic.collect_summary();
        let mut specialized_summary =
            ResistanceGenotypeSummary::new(program.bacteria_count(), program.drug_count());
        specialized.collect_summary_into(&program, &mut specialized_summary);
        assert_eq!(generic_summary.records, specialized_summary.records);
        assert_eq!(
            generic_summary.profile_cells,
            specialized_summary.profile_cells
        );
        assert_eq!(
            generic_summary.positive_by_pair,
            specialized_summary.positive_by_pair
        );
        assert_eq!(
            generic_summary.positive_records_by_bacteria,
            specialized_summary.positive_records_by_bacteria
        );
        assert_eq!(
            specialized.resistant_record_counts().collect::<Vec<_>>(),
            specialized_summary.positive_records_by_bacteria
        );
        assert_eq!(generic_summary.sum_by_pair, specialized_summary.sum_by_pair);
        assert_eq!(
            generic.unique_profile_count(),
            specialized.unique_profile_count()
        );
        assert_eq!(
            generic.active_profile_count(),
            specialized.active_profile_count()
        );
        assert_eq!(
            specialized.resident_profile_bytes(),
            specialized.unique_profile_count() * program.drug_count() * std::mem::size_of::<u16>()
        );

        generic.deactivate(bacteria_idx, generic_final);
        specialized.deactivate(&program, bacteria_idx, specialized_final);
        assert_eq!(
            generic.reclaim_inactive_profiles(),
            specialized.reclaim_inactive_profiles(&program)
        );

        let generic_reused = generic.activate_mask(&program, bacteria_idx, next_mask);
        let specialized_reused = specialized.activate_mask(&program, bacteria_idx, next_mask);
        assert_eq!(generic_reused, specialized_reused);
    }

    #[test]
    fn canonical_microbiome_catalog_matches_generic_for_sampled_masks() {
        let program = V3ScientificProgram::from_default_store();
        let valid_mask = if program.mechanism_count() == u64::BITS as usize {
            u64::MAX
        } else {
            (1u64 << program.mechanism_count()) - 1
        };
        let mut generic = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Microbiome);
        let mut specialized = CanonicalMicrobiomeGenotypeTable::new(&program);
        let mut active_profiles = Vec::with_capacity(program.bacteria_count() * 64);

        for bacteria_idx in 0..program.bacteria_count() {
            for sample in 0..64u64 {
                let mask =
                    mix_u64(sample ^ (bacteria_idx as u64).rotate_left(29) ^ 0xA54F_F53A_5F1D_36F1)
                        & valid_mask;
                let generic_id = generic.activate_mask(&program, bacteria_idx, mask);
                let specialized_id = specialized.activate_mask(&program, bacteria_idx, mask);
                assert_eq!(
                    generic_id, specialized_id,
                    "profile ID differs for bacteria {bacteria_idx}, mask {mask:#018x}"
                );
                active_profiles.push((bacteria_idx, generic_id));
            }
        }

        let generic_summary = generic.collect_summary();
        let mut specialized_summary =
            ResistanceGenotypeSummary::new(program.bacteria_count(), program.drug_count());
        specialized.collect_summary_into(&program, &mut specialized_summary);
        assert_eq!(generic_summary.records, specialized_summary.records);
        assert_eq!(
            generic_summary.profile_cells,
            specialized_summary.profile_cells
        );
        assert_eq!(
            generic_summary.positive_by_pair,
            specialized_summary.positive_by_pair
        );
        assert_eq!(
            generic_summary.positive_records_by_bacteria,
            specialized_summary.positive_records_by_bacteria
        );
        for (pair_idx, (&generic_sum, &specialized_sum)) in generic_summary
            .sum_by_pair
            .iter()
            .zip(&specialized_summary.sum_by_pair)
            .enumerate()
        {
            assert_eq!(
                generic_sum.to_bits(),
                specialized_sum.to_bits(),
                "summary differs at pair {pair_idx}"
            );
        }
        assert_eq!(
            generic.unique_profile_count(),
            specialized.unique_profile_count()
        );
        assert_eq!(
            generic.active_profile_count(),
            specialized.active_profile_count()
        );

        for (bacteria_idx, profile) in active_profiles {
            generic.deactivate(bacteria_idx, profile);
            specialized.deactivate(&program, bacteria_idx, profile);
        }
        assert_eq!(
            generic.reclaim_inactive_profiles(),
            specialized.reclaim_inactive_profiles(&program)
        );
        assert_eq!(
            generic.unique_profile_count(),
            specialized.unique_profile_count()
        );
    }

    #[test]
    fn raise_only_transition_preserves_arbitrary_profile_state() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
        let bacteria_idx = 5;
        let canonical_next =
            table.intern_canonical_mask(&program, bacteria_idx, 0x0000_0000_0040_0002);
        let canonical_profile = table.profile(bacteria_idx, canonical_next).to_vec();
        let mut old_profile = canonical_profile.clone();
        let override_idx = old_profile
            .iter()
            .position(|&value| value < program.max_resistance_level())
            .expect("test profile must contain a non-maximum drug lane");
        old_profile[override_idx] = program.max_resistance_level();
        let old_id = table.activate_profile(bacteria_idx, &old_profile);
        let raised_id =
            table.transition_mask(&program, bacteria_idx, old_id, 0x0000_0000_0040_0002, true);
        for ((&actual, &old), &new) in table
            .profile(bacteria_idx, raised_id)
            .iter()
            .zip(&old_profile)
            .zip(&canonical_profile)
        {
            assert_eq!(actual.to_bits(), old.max(new).to_bits());
        }
        assert_eq!(raised_id, old_id);
        assert_eq!(table.count(bacteria_idx, raised_id), 1);

        let reset_id = table.transition_mask(
            &program,
            bacteria_idx,
            raised_id,
            0x0000_0000_0040_0002,
            false,
        );
        assert_eq!(reset_id, canonical_next);
        assert_eq!(table.count(bacteria_idx, canonical_next), 1);
    }

    #[test]
    fn shared_genotypes_deduplicate_profiles_and_preserve_global_counts() {
        let program = V3ScientificProgram::from_default_store();
        let table = SharedResistanceGenotypeTable::new(&program, ResistanceCompartment::Microbiome);
        let bacteria_idx = 5;
        let mask = 0x0000_0000_0040_0002;
        let first = table.activate_mask(&program, bacteria_idx, mask);
        let second = table.activate_mask(&program, bacteria_idx, mask);
        assert_eq!(first, second);

        let mut summary =
            ResistanceGenotypeSummary::new(program.bacteria_count(), program.drug_count());
        table.collect_bacteria_into(bacteria_idx, &mut summary);
        assert_eq!(summary.records, 2);
        assert_eq!(summary.profile_cells, program.drug_count() as u64);
        assert_eq!(table.active_profile_count(), 1);

        let base_profile = derive_canonical_profile(
            &program,
            bacteria_idx,
            mask,
            ResistanceCompartment::Microbiome,
        );
        let next_mask = (0..program.mechanism_count())
            .map(|mechanism_idx| mask | (1u64 << mechanism_idx))
            .find(|&candidate| {
                !profiles_equal(
                    &base_profile,
                    &derive_canonical_profile(
                        &program,
                        bacteria_idx,
                        candidate,
                        ResistanceCompartment::Microbiome,
                    ),
                )
            })
            .expect("test bacterium should have an applicable resistance mechanism");
        let next = table.transition_mask(&program, bacteria_idx, first, next_mask, false);
        assert_ne!(next, first);
        summary.clear();
        table.collect_bacteria_into(bacteria_idx, &mut summary);
        assert_eq!(summary.records, 2);
        assert_eq!(table.record_count(), 2);
    }

    #[test]
    fn incremental_shared_summary_matches_profile_count_reduction() {
        let program = V3ScientificProgram::from_default_store();
        let mut reduced = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
        let shared = SharedResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
        let bacteria_idx = 5;
        let mut reduced_ids = Vec::new();
        let mut shared_ids = Vec::new();
        let mut masks = Vec::new();
        for record in 0..256usize {
            let mask = (1u64 << (record % program.mechanism_count()))
                | (1u64 << ((record * 11 + 7) % program.mechanism_count()));
            reduced_ids.push(reduced.activate_mask(&program, bacteria_idx, mask));
            shared_ids.push(shared.activate_mask(&program, bacteria_idx, mask));
            masks.push(mask);
        }
        for record in (0..256usize).step_by(3) {
            let next_mask =
                masks[record] ^ (1u64 << ((record * 17 + 3) % program.mechanism_count()));
            reduced_ids[record] = reduced.transition_mask(
                &program,
                bacteria_idx,
                reduced_ids[record],
                next_mask,
                true,
            );
            shared_ids[record] =
                shared.transition_mask(&program, bacteria_idx, shared_ids[record], next_mask, true);
        }

        let expected = reduced.collect_summary();
        let mut actual =
            ResistanceGenotypeSummary::new(program.bacteria_count(), program.drug_count());
        shared.collect_summary_into(&mut actual);
        assert_eq!(actual.records, expected.records);
        assert_eq!(actual.positive_by_pair, expected.positive_by_pair);
        assert_eq!(
            actual.positive_records_by_bacteria,
            expected.positive_records_by_bacteria
        );
        for (&actual, &expected) in actual.sum_by_pair.iter().zip(&expected.sum_by_pair) {
            assert!((actual - expected).abs() <= 1e-10);
        }
    }

    #[test]
    fn retained_snapshot_survives_reclaim_without_entering_active_summary() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
        let bacteria_idx = 5usize;
        let id = table.activate_mask(&program, bacteria_idx, 0x0000_0000_0040_0002);
        let expected = table.profile(bacteria_idx, id).to_vec();
        table.retain_profile(bacteria_idx, id);
        table.deactivate(bacteria_idx, id);

        assert_eq!(table.record_count(), 0);
        assert_eq!(table.collect_summary().records, 0);
        table.reclaim_inactive_profiles();
        assert_eq!(table.profile(bacteria_idx, id), expected);

        let occupied_before_release = table.unique_profile_count();
        table.release_profile(bacteria_idx, id);
        assert!(table.reclaim_inactive_profiles() >= 1);
        assert!(table.unique_profile_count() < occupied_before_release);
    }

    #[test]
    fn inactive_genotype_slots_are_recycled_under_high_churn() {
        let program = V3ScientificProgram::from_default_store();
        let mut table = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Microbiome);
        let bacteria_idx = 5usize;
        let initial_bytes = table.resident_profile_bytes();
        let mut peak_bytes = initial_bytes;
        for cycle in 0..2_000usize {
            let mut active = Vec::new();
            for record in 0..64usize {
                let first = (cycle * 17 + record * 7) % program.mechanism_count();
                let second = (cycle * 29 + record * 11 + 3) % program.mechanism_count();
                let mask = (1u64 << first) | (1u64 << second);
                active.push(table.activate_mask(&program, bacteria_idx, mask));
            }
            for id in active {
                table.deactivate(bacteria_idx, id);
            }
            table.reclaim_inactive_profiles();
            peak_bytes = peak_bytes.max(table.resident_profile_bytes());
            assert_eq!(table.record_count(), 0);
            let summary = table.collect_summary();
            assert!(
                summary.sum_by_pair.iter().all(|&value| value.abs() <= 1e-9),
                "floating add/remove drift must remain numerically negligible"
            );
            assert!(summary.positive_by_pair.iter().all(|&value| value == 0));
            assert!(summary
                .positive_records_by_bacteria
                .iter()
                .all(|&value| value == 0));
        }
        assert!(table.unique_profile_count() <= program.bacteria_count());
        assert!(
            peak_bytes <= initial_bytes + 64 * program.drug_count() * size_of::<f64>(),
            "profile storage should plateau at peak concurrent state"
        );
    }

    fn source_profile(
        program: &V3ScientificProgram,
        cache: &ParameterKeyCache,
        bacteria_idx: usize,
        mask: u64,
    ) -> Vec<f64> {
        let store = parameter_store();
        let mut profile = vec![0.0; program.drug_count()];
        for (drug_idx, value) in profile.iter_mut().enumerate() {
            let mut susceptibility = 1.0f64;
            for mechanism_idx in 0..ResistanceMechanism::all().len() {
                if mask & (1u64 << mechanism_idx) == 0
                    || !cache.mechanism_applicable(mechanism_idx, bacteria_idx, drug_idx)
                {
                    continue;
                }
                susceptibility *= 1.0
                    - store
                        .resistance_mechanism
                        .enhancement_multiplier(mechanism_idx, DRUG_CLASS_LOOKUP[drug_idx]);
            }
            *value = ((1.0 - susceptibility) * store.globals.max_resistance_level)
                .min(store.globals.max_resistance_level)
                .max(0.0);
        }
        profile
    }
}
