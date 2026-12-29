use crate::engine_v3::rng::splitmix64;
use std::cell::UnsafeCell;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

pub const PROFILE_RESERVOIR_REGION_COUNT: usize = 7;
pub const MAX_PROFILES_PER_RESERVOIR_SLOT: usize = 1_000;
const MIN_COMMUNITY_PROFILES_FOR_RATCHET_PEAK: usize = 100;

#[derive(Debug, Clone, Copy)]
pub(crate) struct UniformProfileSamplingView {
    pub(crate) lengths: *const usize,
    pub(crate) masks: *const u64,
    pub(crate) row_capacity: usize,
    pub(crate) bacteria_count: usize,
    pub(crate) region_count: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ProfileObservation {
    pub region: u8,
    pub bacteria: u8,
    pub hospital: bool,
    pub mask: u64,
}

/// One archive cell per u64 mechanism bit.
pub const LOCAL_PERSISTENCE_MECHANISM_CELLS: usize = 64;

const PERSISTENCE_GATE_DOMAIN: u64 = 0xC2B2_AE3D_27D4_EB4F;
const PERSISTENCE_SELECT_DOMAIN: u64 = 0x1656_67B1_9E37_79F9;

/// Typed local-persistence configuration bound once from the scientific
/// program at exchange construction. The sampling hot path
/// reads only these frozen typed fields, never a process-global
/// configuration value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LocalPersistenceParams {
    pub enabled: bool,
    pub virtual_profile_mass: f64,
    pub max_sampling_probability: f64,
}

impl LocalPersistenceParams {
    /// Persistence fully off: the gate probability is exactly zero and
    /// sampling is bit-identical to the pre-persistence surface.
    pub const DISABLED: Self = Self {
        enabled: false,
        virtual_profile_mass: 0.0,
        max_sampling_probability: 0.0,
    };
    /// Official `13e99a3` defaults (`config.rs`: enabled = `1.0 > 0.5`,
    /// virtual mass `10.0.max(0.0)`, cap `0.10.clamp(0.0, 1.0)`).
    pub const OFFICIAL_DEFAULT: Self = Self {
        enabled: true,
        virtual_profile_mass: 10.0,
        max_sampling_probability: 0.10,
    };
}

/// One sampled profile with typed provenance (official `13e99a3`
/// `MechanismProfileSample`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ProfileSample {
    pub mask: u64,
    pub from_local_persistence: bool,
}

/// Each local slot archives distinct complete genotypes. Establishment is
/// monotone, so the candidate set can only grow. The row is extended
/// incrementally at the merge boundary only when a newly established
/// genotype appears, and is never scanned per acquisition sample.
#[derive(Debug, Clone, Copy)]
struct PersistenceCandidateRow {
    masks: [u64; LOCAL_PERSISTENCE_MECHANISM_CELLS],
    len: u8,
}

impl Default for PersistenceCandidateRow {
    fn default() -> Self {
        Self {
            masks: [0; LOCAL_PERSISTENCE_MECHANISM_CELLS],
            len: 0,
        }
    }
}

/// Each slot stores an established-mechanism bitset and an append-only
/// row of distinct complete genotypes. This uses 528 bytes per slot versus 1,032 for
/// the literal 64-cell layout. Exactly preserves the official first-winner
/// and dedup behavior: a profile carrying any not-yet-established
/// mechanism is that mechanism's first carrier and joins the candidate
/// row at most once; a profile carrying only established mechanisms
/// changes nothing.
#[derive(Debug, Clone, Copy, Default)]
struct PersistenceArchiveRow {
    established_mask: u64,
    candidates: PersistenceCandidateRow,
}

/// Official `13e99a3` archive cell law in compact form: the
/// first complete nonzero genotype observed carrying each mechanism is
/// established permanently and never replaced; one complete genotype may
/// establish several mechanisms but receives exactly one deduplicated
/// candidate entry.
fn archive_observed_profile(row: &mut PersistenceArchiveRow, profile: u64) {
    let mut mechanisms = profile & !row.established_mask;
    while mechanisms != 0 {
        let mechanism_idx = mechanisms.trailing_zeros() as usize;
        mechanisms &= mechanisms - 1;
        row.established_mask |= 1 << mechanism_idx;
        let candidates = &mut row.candidates;
        let existing = &candidates.masks[..candidates.len as usize];
        if !existing.contains(&profile) {
            debug_assert!((candidates.len as usize) < LOCAL_PERSISTENCE_MECHANISM_CELLS);
            candidates.masks[candidates.len as usize] = profile;
            candidates.len += 1;
        }
    }
}

/// Exact uniform bounded selection via Lemire multiply-high with
/// rejection, the same construction as
/// `keyed_bounded_index`. Returns `None` when the draw falls in the
/// rejection zone; the caller retries with a retry-keyed draw, so a
/// rejection in one event cannot perturb another event's stream and every
/// candidate has exactly `1/len` probability.
#[inline]
fn bounded_index_exact(draw: u64, len: usize) -> Option<usize> {
    debug_assert!(len > 0);
    let threshold = (0u64.wrapping_sub(len as u64)) % (len as u64);
    let product = (draw as u128) * (len as u128);
    ((product as u64) >= threshold).then(|| (product >> 64) as usize)
}

/// Selects one archived candidate uniformly with exact rejection-based
/// bounded indexing; retries rekey with the retry ordinal so a rejection
/// never shifts any other decision's stream. The single-candidate
/// shortcut consumes no draw, as official `13e99a3`.
fn select_archive_candidate(draw: u64, candidates: &PersistenceCandidateRow) -> u64 {
    let len = candidates.len as usize;
    debug_assert!(len > 0);
    if len == 1 {
        return candidates.masks[0];
    }
    for retry in 0u64.. {
        let keyed = splitmix64(
            draw ^ PERSISTENCE_SELECT_DOMAIN ^ retry.wrapping_mul(0x9E37_79B9_7F4A_7C15),
        );
        if let Some(index) = bounded_index_exact(keyed, len) {
            return candidates.masks[index];
        }
    }
    unreachable!("rekeyed Lemire rejection cannot loop forever")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct PriorityProfile {
    priority: u64,
    tie_break: u64,
    mask: u64,
}

#[derive(Debug, Default)]
struct LocalReservoirSlot {
    profiles: Vec<PriorityProfile>,
}

#[derive(Debug, Default)]
struct WorkerProfileScratch {
    bacteria_count: usize,
    slots: Vec<LocalReservoirSlot>,
    touched_slots: Vec<usize>,
}

impl WorkerProfileScratch {
    fn new(bacteria_count: usize) -> Self {
        let slot_count = PROFILE_RESERVOIR_REGION_COUNT * 2 * bacteria_count;
        Self {
            bacteria_count,
            slots: (0..slot_count)
                .map(|_| LocalReservoirSlot::default())
                .collect(),
            touched_slots: Vec::with_capacity(slot_count),
        }
    }

    fn prepare(
        &mut self,
        worker_id: usize,
        observations: impl IntoIterator<Item = ProfileObservation>,
        seed: u64,
    ) {
        for &slot in &self.touched_slots {
            self.slots[slot].profiles.clear();
        }
        self.touched_slots.clear();

        for (observation_idx, observation) in observations.into_iter().enumerate() {
            if observation.region as usize >= PROFILE_RESERVOIR_REGION_COUNT
                || observation.bacteria as usize >= self.bacteria_count
            {
                continue;
            }
            let slot = slot_index(
                observation.region as usize,
                observation.bacteria as usize,
                observation.hospital,
                self.bacteria_count,
            );
            let identity = seed
                ^ (worker_id as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                ^ (observation_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ (slot as u64).wrapping_mul(0x94D0_49BB_1331_11EB);
            if self.slots[slot].profiles.is_empty() {
                self.touched_slots.push(slot);
            }
            let priority = splitmix64(identity);
            let tie_break = splitmix64(identity ^ 0xA076_1D64_78BD_642F);
            // For the R9 negative control, test builds can bias selection by local
            // ordinal and worker for synthetic high-bit IDs. The independent checker
            // must detect this bias.
            #[cfg(test)]
            let (priority, tie_break) = if observation.mask & (1u64 << 63) != 0
                && std::env::var("AMR_R9_MUTATE_FRESH_PRIORITY").as_deref() == Ok("local-ordinal")
            {
                (
                    u64::MAX - observation_idx as u64,
                    u64::MAX - worker_id as u64,
                )
            } else {
                (priority, tie_break)
            };
            self.slots[slot].profiles.push(PriorityProfile {
                priority,
                tie_break,
                mask: observation.mask,
            });
        }

        for &slot in &self.touched_slots {
            retain_highest_priorities_unordered(
                &mut self.slots[slot].profiles,
                MAX_PROFILES_PER_RESERVOIR_SLOT,
            );
        }
    }
}

#[derive(Debug, Default)]
struct GlobalReservoirSlot {
    present_mechanisms: u64,
    susceptible_indices: Vec<u16>,
    resistant_indices: Vec<u16>,
    resistant_weight_total: f64,
}

#[derive(Debug)]
struct ReservoirMaskPlane {
    lengths: Vec<UnsafeCell<usize>>,
    masks: Vec<UnsafeCell<u64>>,
}

// Slot owners write disjoint rows before the merge barrier. Acquisition workers only read the
// published rows after that barrier and stop before the next merge.
unsafe impl Sync for ReservoirMaskPlane {}

impl ReservoirMaskPlane {
    fn new(slot_count: usize) -> Self {
        Self {
            lengths: (0..slot_count).map(|_| UnsafeCell::new(0)).collect(),
            masks: (0..slot_count * MAX_PROFILES_PER_RESERVOIR_SLOT)
                .map(|_| UnsafeCell::new(0))
                .collect(),
        }
    }

    unsafe fn row_mut(&self, slot: usize) -> (&mut [u64], &mut usize) {
        debug_assert!(slot < self.lengths.len());
        let base = slot * MAX_PROFILES_PER_RESERVOIR_SLOT;
        let row = std::slice::from_raw_parts_mut(
            self.masks.as_ptr().add(base).cast::<u64>() as *mut u64,
            MAX_PROFILES_PER_RESERVOIR_SLOT,
        );
        let len = &mut *self.lengths.get_unchecked(slot).get();
        (row, len)
    }

    #[inline]
    fn row(&self, slot: usize) -> &[u64] {
        // SAFETY: callers use valid slots and read only after all merge owners publish.
        let len = unsafe { *self.lengths.get_unchecked(slot).get() };
        let base = slot * MAX_PROFILES_PER_RESERVOIR_SLOT;
        // SAFETY: each row has fixed capacity and the owner initialized its first `len` entries.
        unsafe { std::slice::from_raw_parts(self.masks.as_ptr().add(base).cast::<u64>(), len) }
    }

    #[inline(always)]
    fn sample(&self, slot: usize, draw: u64) -> Option<u64> {
        // SAFETY: callers validate the slot and sample only during the immutable read epoch.
        let len = unsafe { *self.lengths.get_unchecked(slot).get() };
        if len == 0 {
            return None;
        }
        let index = slot * MAX_PROFILES_PER_RESERVOIR_SLOT + bounded_index(draw, len);
        // SAFETY: the slot owner initialized its first `len` entries before the merge barrier.
        Some(unsafe { *self.masks.get_unchecked(index).get() })
    }
}

/// Domain separator for profile-retention draws, the v3 analogue of
/// official `13e99a3`'s `RngStream::ProfileRetention`. It keeps retention
/// draws independent of the fresh-candidate priority identities that share
/// the same epoch seed.
const PROFILE_RETENTION_DOMAIN: u64 = 0x5B51_7A2E_C93D_F806;
const RETENTION_PURPOSE_ROUND: u64 = 0x726F_756E_6400_0001;
const RETENTION_PURPOSE_REMOVE: u64 = 0x7265_6D6F_7665_0002;

/// Build one immutable seed record per pass. The fresh-candidate priority
/// seed mixes in the invocation, while the retention key uses the absolute
/// epoch. Ordinary, pipelined and direct-collective execution pass the
/// record by value. Direct participants validate the whole record before use.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ProfileExchangePhase {
    pub fresh_seed: u64,
    pub retention_key: u64,
}

/// Each worker alone writes its cache-line-padded cell before publication.
/// Interior mutability allows the write through the shared exchange. Never
/// implement `Clone` or `Copy` here, as that would fork shared writer state.
#[cfg(test)]
#[repr(align(64))]
#[derive(Debug, Default)]
struct PaddedDirectPhase(UnsafeCell<ProfileExchangePhase>);

// A padded entry is exactly one cache line.
#[cfg(test)]
const _: () = assert!(std::mem::size_of::<PaddedDirectPhase>() == 64);

/// A read-only census of published state taken at quiescence. It needs no
/// production counters or instrumentation.
#[cfg(test)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ProfileCoverageCensus {
    pub community_profiles: u64,
    pub hospital_profiles: u64,
    pub community_resistant_records: u64,
    pub hospital_resistant_records: u64,
    pub nonempty_enriched_pairs: u64,
    pub positive_resistant_probability_pairs: u64,
    pub positive_prevalence_cells: u64,
    pub positive_empiric_max_cells: u64,
    /// Nonzero local-persistence archive cells and total
    /// deduplicated candidate records across all slots.
    pub established_mechanism_cells: u64,
    pub persistence_candidate_records: u64,
}

/// Observable outcome of one slot's old-record retention step. Scoped to the
/// old-retention selection path only; the fresh fill and metadata rebuild are
/// separate stages.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct RetentionReport {
    pub old_len: usize,
    pub kept: usize,
    pub deletions: usize,
}

/// Keyed draw for one retention decision. Keyed with the epoch retention
/// seed, slot, purpose, deletion ordinal, and rejection retry so no slot or
/// retry can perturb another slot's stream and no dynamic merge owner can
/// influence the result.
#[inline]
fn retention_draw_key(seed: u64, slot: usize, purpose: u64, ordinal: u64, retry: u64) -> u64 {
    splitmix64(
        seed ^ PROFILE_RETENTION_DOMAIN
            ^ (slot as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ purpose.wrapping_mul(0xC2B2_AE3D_27D4_EB4F)
            ^ ordinal.wrapping_mul(0x1656_67B1_9E37_79F9)
            ^ retry.wrapping_mul(0xD6E8_FEB8_6659_FD93),
    )
}

/// Exact Lemire bounded index with rejection: demonstrably uniform over
/// `0..len` with no modulo bias. Rejection retries rekey through
/// `retention_draw_key`, so a retry never shifts any other decision's stream.
#[inline]
fn keyed_bounded_index(seed: u64, slot: usize, purpose: u64, ordinal: u64, len: usize) -> usize {
    debug_assert!(len > 0);
    let threshold = (0u64.wrapping_sub(len as u64)) % (len as u64);
    for retry in 0u64.. {
        let draw = retention_draw_key(seed, slot, purpose, ordinal, retry);
        let product = (draw as u128) * (len as u128);
        if (product as u64) >= threshold {
            return (product >> 64) as usize;
        }
    }
    unreachable!("rekeyed Lemire rejection cannot loop forever")
}

/// Official `13e99a3` stochastic rounding: `floor(n*r)` plus a Bernoulli at
/// the fractional part, drawn only when it can change the outcome. The
/// Bernoulli comparison matches `Rng::gen_bool`'s threshold construction.
#[inline]
fn retention_keep_count(old_len: usize, retention: f64, seed: u64, slot: usize) -> usize {
    let expected = old_len as f64 * retention.clamp(0.0, 1.0);
    let floor = expected.floor() as usize;
    if floor >= old_len {
        return old_len;
    }
    let fraction = expected - floor as f64;
    if fraction > 0.0 {
        let threshold = (fraction * 18_446_744_073_709_551_616.0) as u64;
        let draw = retention_draw_key(seed, slot, RETENTION_PURPOSE_ROUND, 0, 0);
        if draw < threshold {
            return floor + 1;
        }
    }
    floor
}

/// The complete old-record retention step of official `13e99a3`
/// `blend_with_new`: stochastic rounding, then repeated uniform
/// in-place deletion until exactly the rounded count of OLD records remains.
/// Work is proportional to old-record losses, with no old-row clone,
/// shuffle, allocation, or scan. The caller fills fresh records and rebuilds
/// metadata separately.
fn retain_old_records(
    masks: &mut [u64],
    mask_count: &mut usize,
    retention: f64,
    retention_seed: u64,
    slot: usize,
) -> RetentionReport {
    // Retention is neutral to resistance and reservoir position: there is no
    // forced resistant survivor and no prefix truncation.
    let old_len = *mask_count;
    let keep = retention_keep_count(old_len, retention, retention_seed, slot);
    let mut deletions = 0usize;
    let mut ordinal = 0u64;
    while *mask_count > keep {
        let removed = keyed_bounded_index(
            retention_seed,
            slot,
            RETENTION_PURPOSE_REMOVE,
            ordinal,
            *mask_count,
        );
        masks[removed] = masks[*mask_count - 1];
        *mask_count -= 1;
        deletions += 1;
        ordinal += 1;
    }
    RetentionReport {
        old_len,
        kept: keep,
        deletions,
    }
}

impl GlobalReservoirSlot {
    /// Blends the retained old subset with the globally merged fresh
    /// reservoir: official `13e99a3`
    /// `blend_with_new` law — retain the old subset first, then fill only
    /// the remaining capacity from the canonical descending top of the
    /// same globally merged fresh reservoir the archive observed.
    fn blend_from_global_fresh(
        &mut self,
        masks: &mut [u64],
        mask_count: &mut usize,
        fresh: &[PriorityProfile],
        retention: f64,
        retention_seed: u64,
        slot: usize,
    ) -> RetentionReport {
        let report = retain_old_records(masks, mask_count, retention, retention_seed, slot);
        let available = MAX_PROFILES_PER_RESERVOIR_SLOT - *mask_count;
        for profile in fresh.iter().take(available) {
            masks[*mask_count] = profile.mask;
            *mask_count += 1;
        }
        report
    }

    fn rebuild_sampling_metadata(&mut self, masks: &[u64]) {
        self.rebuild_sampling_metadata_with_resistance(masks, &[], &mut []);
    }

    fn rebuild_sampling_metadata_with_resistance(
        &mut self,
        masks: &[u64],
        applicable_drugs_by_mechanism: &[u64],
        resistant_counts: &mut [u16],
    ) {
        debug_assert!(
            applicable_drugs_by_mechanism.is_empty() || applicable_drugs_by_mechanism.len() == 64
        );
        debug_assert!(resistant_counts.len() <= u64::BITS as usize);
        self.susceptible_indices.clear();
        self.resistant_indices.clear();
        self.resistant_weight_total = 0.0;
        self.present_mechanisms = 0;
        resistant_counts.fill(0);
        for (index, &mask) in masks.iter().enumerate() {
            self.present_mechanisms |= mask;
            let index = index as u16;
            if mask == 0 {
                self.susceptible_indices.push(index);
            } else {
                self.resistant_indices.push(index);
                // Resistant profiles carry unit weight: tip sampling is uniform.
                self.resistant_weight_total += 1.0;
            }
            if !applicable_drugs_by_mechanism.is_empty() {
                let mut mechanisms = mask;
                let mut resistant_drugs = 0u64;
                while mechanisms != 0 {
                    let mechanism = mechanisms.trailing_zeros() as usize;
                    mechanisms &= mechanisms - 1;
                    resistant_drugs |= applicable_drugs_by_mechanism[mechanism];
                }
                while resistant_drugs != 0 {
                    let drug = resistant_drugs.trailing_zeros() as usize;
                    resistant_drugs &= resistant_drugs - 1;
                    resistant_counts[drug] += 1;
                }
            }
        }
    }

    fn sample_resistant(&self, masks: &[u64], draw: u64) -> Option<u64> {
        if self.resistant_indices.is_empty() {
            return None;
        }
        let index =
            self.resistant_indices[bounded_index(draw, self.resistant_indices.len())] as usize;
        Some(masks[index])
    }

    fn sample_susceptible(&self, masks: &[u64], draw: u64) -> Option<u64> {
        (!self.susceptible_indices.is_empty()).then(|| {
            let index = self.susceptible_indices
                [bounded_index(draw, self.susceptible_indices.len())]
                as usize;
            masks[index]
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
enum HospitalEnrichedSource {
    #[default]
    Empty,
    Hospital,
    Community,
    Pooled,
}

#[derive(Debug, Clone, Copy, Default)]
struct HospitalEnrichedSampler {
    source: HospitalEnrichedSource,
    resistant_probability: f64,
}

impl HospitalEnrichedSampler {
    fn rebuild(
        &mut self,
        community: &GlobalReservoirSlot,
        community_masks: &[u64],
        hospital: &GlobalReservoirSlot,
        hospital_masks: &[u64],
        prune_susceptible_percent: f64,
    ) {
        self.source = if !hospital.resistant_indices.is_empty() {
            HospitalEnrichedSource::Hospital
        } else if hospital_masks.is_empty() {
            if community_masks.is_empty() {
                HospitalEnrichedSource::Empty
            } else {
                HospitalEnrichedSource::Community
            }
        } else if community_masks.is_empty() {
            HospitalEnrichedSource::Hospital
        } else {
            HospitalEnrichedSource::Pooled
        };

        let (susceptible_count, resistant_weight) = match self.source {
            HospitalEnrichedSource::Empty => (0, 0.0),
            HospitalEnrichedSource::Hospital => (
                hospital.susceptible_indices.len(),
                hospital.resistant_weight_total,
            ),
            HospitalEnrichedSource::Community => (
                community.susceptible_indices.len(),
                community.resistant_weight_total,
            ),
            HospitalEnrichedSource::Pooled => (
                community.susceptible_indices.len() + hospital.susceptible_indices.len(),
                community.resistant_weight_total + hospital.resistant_weight_total,
            ),
        };
        let susceptible_keep_probability =
            1.0 - (prune_susceptible_percent / 100.0).clamp(0.0, 1.0);
        self.resistant_probability = resistant_selection_probability(
            susceptible_count,
            susceptible_keep_probability,
            resistant_weight,
        );
    }
}

#[derive(Debug)]
struct ReservoirBarrier {
    // Only the direct test route waits here. The runtime still attaches its fault signal.
    #[cfg(test)]
    parties: usize,
    #[cfg(test)]
    arrived: AtomicUsize,
    #[cfg(test)]
    generation: AtomicUsize,
    /// Workers check the runtime's terminal-failure signal while waiting for a
    /// generation to advance. A failed worker must never leave peers spinning.
    /// Direct fixtures use a signal that stays unset.
    fault: crate::engine_v3::FaultSignal,
}

impl ReservoirBarrier {
    fn new(parties: usize) -> Self {
        assert!(parties > 0);
        Self {
            #[cfg(test)]
            parties,
            #[cfg(test)]
            arrived: AtomicUsize::new(0),
            #[cfg(test)]
            generation: AtomicUsize::new(0),
            fault: crate::engine_v3::FaultSignal::new(),
        }
    }

    /// Attaches the runtime's shared fault signal.
    fn with_fault(mut self, fault: crate::engine_v3::FaultSignal) -> Self {
        self.fault = fault;
        self
    }

    #[cfg(test)]
    fn wait(&self) {
        let generation = self.generation.load(Ordering::Acquire);
        if self.arrived.fetch_add(1, Ordering::AcqRel) + 1 == self.parties {
            self.arrived.store(0, Ordering::Relaxed);
            self.generation.fetch_add(1, Ordering::Release);
            return;
        }
        let mut spins = 0usize;
        while self.generation.load(Ordering::Acquire) == generation {
            self.fault.abort_if_set("reservoir barrier");
            std::hint::spin_loop();
            spins += 1;
            if spins & 0x3FFF == 0 {
                std::thread::yield_now();
            }
        }
    }

    #[cfg(test)]
    fn wait_with_last(&self, last: impl FnOnce()) {
        let generation = self.generation.load(Ordering::Acquire);
        if self.arrived.fetch_add(1, Ordering::AcqRel) + 1 == self.parties {
            last();
            self.arrived.store(0, Ordering::Relaxed);
            self.generation.fetch_add(1, Ordering::Release);
            return;
        }
        let mut spins = 0usize;
        while self.generation.load(Ordering::Acquire) == generation {
            self.fault.abort_if_set("reservoir barrier (last callback)");
            std::hint::spin_loop();
            spins += 1;
            if spins & 0x3FFF == 0 {
                std::thread::yield_now();
            }
        }
    }
}

#[derive(Debug)]
pub struct ProfileReservoirExchange {
    pub(crate) presentations: super::treatment::empiric::Exchange,
    worker_count: usize,
    bacteria_count: usize,
    hospital_prune_susceptible_percent: Vec<f64>,
    workers: Vec<UnsafeCell<WorkerProfileScratch>>,
    merge_workspaces: Vec<UnsafeCell<Vec<PriorityProfile>>>,
    worker_word_count: usize,
    published_worker_rows: Vec<AtomicU64>,
    global: Vec<UnsafeCell<GlobalReservoirSlot>>,
    masks: ReservoirMaskPlane,
    hospital_enriched: Vec<UnsafeCell<HospitalEnrichedSampler>>,
    drug_count: usize,
    applicable_mechanism_mask_by_pair: Vec<u64>,
    applicable_drug_mask_by_bacteria_mechanism: Vec<u64>,
    resistance_prevalence_by_slot_drug: Vec<UnsafeCell<f64>>,
    empiric_max_prevalence_by_context_drug: Vec<UnsafeCell<f64>>,
    peak_mechanism_prevalence: Vec<UnsafeCell<f64>>,
    merge_cursor: AtomicUsize,
    local_persistence: LocalPersistenceParams,
    persistence_archive: Vec<UnsafeCell<PersistenceArchiveRow>>,
    #[cfg(test)]
    direct_route_phases: Vec<PaddedDirectPhase>,
    #[cfg(test)]
    direct_route_agreed: UnsafeCell<bool>,
    published: ReservoirBarrier,
    merged: ReservoirBarrier,
    /// Test-only phase clock with a monotone tick counter
    /// and the last acquisition-stage / ratchet-writer marks, used by the
    /// production-order oracle to prove the annual writer runs strictly
    /// after same-epoch acquisition through the real runtime path.
    #[cfg(test)]
    test_phase_clock: AtomicUsize,
    #[cfg(test)]
    test_acquisition_stage_mark: AtomicUsize,
    #[cfg(test)]
    test_ratchet_writer_mark: AtomicUsize,
}

// Safety argument for the manual `Sync` implementation.
//
// - Worker scratch rows: each worker has exclusive write ownership of its
//   scratch row while preparing. No merge owner may read any scratch row
//   until every preparation owner has published; after publication every
//   scratch row stays immutable until all pair reads for that phase complete.
// - Merge workspaces: each merge caller is the unique logical owner of its
//   reusable workspace for the phase.
// - Global slots, mask rows, enrichment, prevalence cells, and the local
//   persistence archive (established genotype cells and deduplicated
//   candidate rows): ownership is unique per region×bacterium pair (and
//   both strata) via the static assignment or the dynamic cursor, so two
//   owners never write the same published cell concurrently. Metadata is
//   rebuilt only after the final retained-plus-fresh row contents exist.
//   The pair owner archives that pair's published fresh candidates before
//   active retention can discard them; archive state is monotone
//   append-only within and across phases.
// - Publication ordering: the ordinary route releases readers behind the
//   merged barrier after every owner returns. On the pipelined route each
//   owner publishes its batch by one AcqRel increment. Readers and commit
//   wait for the full expected pair count. Acquisition readers and any
//   next-phase writer are excluded until the phase's publication completes.
// - Stored empiric-max and peak cells: after a phase's merge completes,
//   exactly one publisher — the global-last barrier arrival on the ordinary
//   route or the sole commit claimant on the counted/pipelined route —
//   recomputes and stores them; that sole store is published to readers by
//   the same barrier release or committed generation, and no reader observes
//   a half-updated cell set.
// - Direct phase cells: each direct worker is the sole pre-publication writer
//   of its own padded UnsafeCell; the last arriver's Acquire observes all
//   participant writes; its generation Release publishes the agreement result
//   to every consumer; and the merged barrier prevents a next-phase overwrite
//   until all consumers of the current phase finish.
unsafe impl Sync for ProfileReservoirExchange {}

// Check at compile time that exchange region capacity matches the canonical
// roster and active mechanisms fit the 64-bit masks and ratchet stride.
const _: () = assert!(
    PROFILE_RESERVOIR_REGION_COUNT == crate::config::RegionParameters::REGION_COUNT,
    "profile reservoir region capacity must equal the canonical region roster"
);

impl ProfileReservoirExchange {
    pub fn new(worker_count: usize, bacteria_count: usize) -> Self {
        Self::new_with_enrichment(worker_count, vec![0.0; bacteria_count])
    }

    /// Attaches the runtime's shared terminal-failure signal to both
    /// reservoir barriers. Exchanges built for
    /// test fixtures keep never-set dummy signals.
    pub(crate) fn with_fault(mut self, fault: crate::engine_v3::FaultSignal) -> Self {
        self.published = self.published.with_fault(fault.clone());
        self.merged = self.merged.with_fault(fault);
        self
    }

    pub fn new_with_enrichment(
        worker_count: usize,
        hospital_prune_susceptible_percent: Vec<f64>,
    ) -> Self {
        Self::new_with_resistance_masks(
            worker_count,
            hospital_prune_susceptible_percent,
            Vec::new(),
            LocalPersistenceParams::DISABLED,
        )
    }

    pub fn new_with_resistance_masks(
        worker_count: usize,
        hospital_prune_susceptible_percent: Vec<f64>,
        applicable_mechanism_mask_by_pair: Vec<u64>,
        local_persistence: LocalPersistenceParams,
    ) -> Self {
        assert!(worker_count > 0);
        assert!(
            crate::simulation::population::ResistanceMechanism::all().len() <= u64::BITS as usize,
            "active mechanisms must fit the 64-bit physical mechanism capacity"
        );
        let bacteria_count = hospital_prune_susceptible_percent.len();
        let drug_count = if applicable_mechanism_mask_by_pair.is_empty() {
            0
        } else {
            assert_eq!(applicable_mechanism_mask_by_pair.len() % bacteria_count, 0);
            applicable_mechanism_mask_by_pair.len() / bacteria_count
        };
        let slot_count = PROFILE_RESERVOIR_REGION_COUNT * 2 * bacteria_count;
        let worker_word_count = worker_count.div_ceil(u64::BITS as usize);
        let applicable_drug_mask_by_bacteria_mechanism = invert_applicable_mechanism_masks(
            bacteria_count,
            drug_count,
            &applicable_mechanism_mask_by_pair,
        );
        Self {
            presentations: Default::default(),
            worker_count,
            bacteria_count,
            hospital_prune_susceptible_percent,
            workers: (0..worker_count)
                .map(|_| UnsafeCell::new(WorkerProfileScratch::new(bacteria_count)))
                .collect(),
            merge_workspaces: (0..worker_count)
                .map(|_| UnsafeCell::new(Vec::new()))
                .collect(),
            worker_word_count,
            published_worker_rows: (0..slot_count * worker_word_count)
                .map(|_| AtomicU64::new(0))
                .collect(),
            global: (0..slot_count)
                .map(|_| UnsafeCell::new(GlobalReservoirSlot::default()))
                .collect(),
            masks: ReservoirMaskPlane::new(slot_count),
            hospital_enriched: (0..PROFILE_RESERVOIR_REGION_COUNT * bacteria_count)
                .map(|_| UnsafeCell::new(HospitalEnrichedSampler::default()))
                .collect(),
            drug_count,
            applicable_mechanism_mask_by_pair,
            applicable_drug_mask_by_bacteria_mechanism,
            resistance_prevalence_by_slot_drug: (0..slot_count * drug_count)
                .map(|_| UnsafeCell::new(0.0))
                .collect(),
            empiric_max_prevalence_by_context_drug: (0..PROFILE_RESERVOIR_REGION_COUNT
                * 2
                * drug_count)
                .map(|_| UnsafeCell::new(0.0))
                .collect(),
            peak_mechanism_prevalence: (0..PROFILE_RESERVOIR_REGION_COUNT * bacteria_count * 64)
                .map(|_| UnsafeCell::new(0.0))
                .collect(),
            merge_cursor: AtomicUsize::new(0),
            local_persistence,
            persistence_archive: (0..slot_count)
                .map(|_| UnsafeCell::new(PersistenceArchiveRow::default()))
                .collect(),
            #[cfg(test)]
            direct_route_phases: (0..worker_count)
                .map(|_| PaddedDirectPhase::default())
                .collect(),
            #[cfg(test)]
            direct_route_agreed: UnsafeCell::new(true),
            published: ReservoirBarrier::new(worker_count),
            merged: ReservoirBarrier::new(worker_count),
            #[cfg(test)]
            test_phase_clock: AtomicUsize::new(0),
            #[cfg(test)]
            test_acquisition_stage_mark: AtomicUsize::new(0),
            #[cfg(test)]
            test_ratchet_writer_mark: AtomicUsize::new(0),
        }
    }

    /// Record the order of production phases in tests. Every mark advances the
    /// clock, imposing a total order across workers.
    #[cfg(test)]
    pub(crate) fn test_mark_acquisition_stage(&self) {
        use std::sync::atomic::Ordering;
        let tick = self.test_phase_clock.fetch_add(1, Ordering::Relaxed) + 1;
        self.test_acquisition_stage_mark
            .store(tick, Ordering::Relaxed);
    }

    #[cfg(test)]
    fn test_mark_ratchet_writer(&self) {
        use std::sync::atomic::Ordering;
        let tick = self.test_phase_clock.fetch_add(1, Ordering::Relaxed) + 1;
        self.test_ratchet_writer_mark.store(tick, Ordering::Relaxed);
    }

    #[cfg(test)]
    pub(crate) fn test_order_marks(&self) -> (usize, usize) {
        use std::sync::atomic::Ordering;
        (
            self.test_acquisition_stage_mark.load(Ordering::Relaxed),
            self.test_ratchet_writer_mark.load(Ordering::Relaxed),
        )
    }

    /// Blocking route for construction and tests. Each worker publishes its phase
    /// record as the sole writer of its padded cell. The last arrival compares all
    /// records and publishes one agreement result through the barrier's
    /// Release/Acquire ordering. Every participant checks the result after release
    /// and before merging, in both debug and release builds. Checking inside the
    /// barrier could strand peers on panic. This keeps the result independent of
    /// ownership and timing while allowing different records in successive phases.
    ///
    /// # Safety
    ///
    /// Three conditions, all required:
    ///
    /// 1. The caller is the unique logical owner of `worker_id` for this
    ///    exchange phase: no other caller may concurrently prepare, merge,
    ///    or synchronize for the same `worker_id`.
    /// 2. No prior phase's pair read or merge still overlaps this call's
    ///    initial prepare: the previous phase on this exchange closed (its
    ///    merged barrier released every reader) before this prepare
    ///    overwrites any scratch row.
    /// 3. All scratch writers must reach the publication barrier before any
    ///    merge, and readers must wait until every owner returns.
    ///
    /// The publication barrier and the merged barrier close the direct
    /// phase before any reuse: the padded phase cells and the agreement
    /// cell are rewritten only by a later `synchronize_worker` phase, which
    /// cannot begin before this phase's merged barrier has released every
    /// consumer of the current phase.
    #[cfg(test)]
    pub(crate) unsafe fn synchronize_worker(
        &self,
        worker_id: usize,
        observations: impl IntoIterator<Item = ProfileObservation>,
        community_retention: f64,
        hospital_retention: f64,
        phase: ProfileExchangePhase,
    ) {
        assert!(worker_id < self.worker_count);
        // SAFETY: this worker is the sole pre-publication writer of its own
        // padded UnsafeCell; the pointer comes from the cell, not from a cast
        // of shared frozen state.
        unsafe {
            *self.direct_route_phases[worker_id].0.get() = phase;
        }
        // SAFETY: the caller's ownership contract above.
        unsafe {
            self.prepare_worker(worker_id, observations, phase.fresh_seed);
        }
        self.published.wait_with_last(|| {
            self.reset_merge_cursor();
            // SAFETY: the last arrival's Acquire ordering observes every
            // participant's pre-publication cell write; reads go through the
            // cells' own pointers.
            let first = unsafe { *self.direct_route_phases[0].0.get() };
            let agreed = (1..self.worker_count)
                .all(|other| unsafe { *self.direct_route_phases[other].0.get() } == first);
            // SAFETY: the last arrival is the sole writer of the phase
            // agreement cell before this generation Releases it.
            unsafe {
                *self.direct_route_agreed.get() = agreed;
            }
        });
        assert!(
            unsafe { *self.direct_route_agreed.get() },
            "v3 profile exchange participants published differing phase records"
        );
        // SAFETY: the caller's ownership contract above.
        unsafe {
            self.merge_worker(
                worker_id,
                community_retention,
                hospital_retention,
                phase.retention_key,
                profile_dynamic_merge_enabled(),
            );
        }
        self.merged.wait();
    }

    /// Prepare one owner's candidate scratch. Only the immutable phase record
    /// passed by value to merge owners carries the retention key.
    ///
    /// # Safety
    ///
    /// Three conditions, all required:
    ///
    /// 1. The caller is the unique logical owner of `worker_id` for this
    ///    exchange phase: no other caller may concurrently prepare, merge,
    ///    or synchronize for the same `worker_id`.
    /// 2. Prior-phase closure: every pair read of the previous exchange
    ///    phase has completed before this call overwrites any scratch row
    ///    (the prior phase's merged barrier or full pair-count commit has
    ///    been observed).
    /// 3. Phase-wide ordering: no merge owner may read any worker scratch
    ///    row until every preparation owner has completed preparation and
    ///    published. After publication, every worker scratch row remains
    ///    immutable until all pair reads for that phase complete.
    pub(crate) unsafe fn prepare_worker(
        &self,
        worker_id: usize,
        observations: impl IntoIterator<Item = ProfileObservation>,
        seed: u64,
    ) {
        assert!(worker_id < self.worker_count);
        // SAFETY: the caller's ownership contract above (unique owner;
        // prior-phase pair reads finished before this overwrite).
        unsafe {
            let worker = &mut *self.workers[worker_id].get();
            worker.prepare(worker_id, observations, seed);
            if profile_sparse_worker_rows_enabled() {
                let word = worker_id / u64::BITS as usize;
                let bit = 1u64 << (worker_id % u64::BITS as usize);
                for &slot in &worker.touched_slots {
                    self.published_worker_rows[slot * self.worker_word_count + word]
                        .fetch_or(bit, Ordering::Release);
                }
            }
        }
    }

    pub(crate) fn reset_merge_cursor(&self) {
        self.merge_cursor.store(0, Ordering::Release);
    }

    pub(crate) fn merge_pair_count(&self) -> usize {
        PROFILE_RESERVOIR_REGION_COUNT * self.bacteria_count
    }

    /// Deterministic fingerprint of every published slot's ordered mask row
    /// and length, each slot's full sampling metadata, every pair's enriched
    /// sampler state, and all resistance/empiric prevalences. Topology tests
    /// only. This is a pure quiescent
    /// observer: it hashes the stored production publication and never
    /// recomputes or repairs it, so a missing/stale production publication
    /// cannot be hidden.
    #[cfg(test)]
    pub(crate) fn fingerprint(&self) -> u64 {
        let mut hash = 0x243F_6A88_85A3_08D3u64;
        let fold = |value: u64, hash: &mut u64| {
            *hash = splitmix64(*hash ^ value);
        };
        let slot_count = PROFILE_RESERVOIR_REGION_COUNT * 2 * self.bacteria_count;
        for slot in 0..slot_count {
            let row = self.masks.row(slot);
            fold(row.len() as u64, &mut hash);
            for &mask in row {
                fold(mask, &mut hash);
            }
            // SAFETY: the merge phase completed; the published global state
            // is immutable during this read-only fingerprint.
            unsafe {
                let global = &*self.global[slot].get();
                fold(global.present_mechanisms, &mut hash);
                fold(global.susceptible_indices.len() as u64, &mut hash);
                for &index in &global.susceptible_indices {
                    fold(index as u64, &mut hash);
                }
                fold(global.resistant_indices.len() as u64, &mut hash);
                for &index in &global.resistant_indices {
                    fold(index as u64, &mut hash);
                }
                fold(global.resistant_weight_total.to_bits(), &mut hash);
                // The local persistence archive is published
                // state too; hash the established-mechanism bitset and the
                // ordered deduplicated candidate row so a cross-route
                // archive divergence cannot hide.
                let archive = &*self.persistence_archive[slot].get();
                fold(archive.established_mask, &mut hash);
                let candidates = &archive.candidates;
                fold(candidates.len as u64, &mut hash);
                for &mask in &candidates.masks[..candidates.len as usize] {
                    fold(mask, &mut hash);
                }
            }
        }
        for pair in 0..PROFILE_RESERVOIR_REGION_COUNT * self.bacteria_count {
            // SAFETY: same published read epoch.
            unsafe {
                let enriched = &*self.hospital_enriched[pair].get();
                fold(enriched.source as u64, &mut hash);
                fold(enriched.resistant_probability.to_bits(), &mut hash);
            }
        }
        for region in 0..PROFILE_RESERVOIR_REGION_COUNT {
            for bacteria in 0..self.bacteria_count {
                for hospital in [false, true] {
                    for drug in 0..self.drug_count {
                        fold(
                            self.resistance_prevalence(region, bacteria, hospital, drug)
                                .to_bits(),
                            &mut hash,
                        );
                        fold(
                            self.empiric_max_resistance_prevalence(region, hospital, drug)
                                .to_bits(),
                            &mut hash,
                        );
                    }
                }
            }
        }
        hash
    }

    /// Quiescent coverage census over already-published stored state:
    /// profile totals and resistant records per stratum, hospital-enriched
    /// sampler occupancy, and positive stored prevalence/empiric-max cell
    /// counts. Read-only, callable only after constructor completion or
    /// `run()` completion. The census never recomputes production state.
    #[cfg(test)]
    pub(crate) fn coverage_census(&self) -> ProfileCoverageCensus {
        let mut census = ProfileCoverageCensus::default();
        // Stratum classification authority is the `slot_index` layout
        // ((region * 2 + hospital) * bacteria_count + bacteria), iterated by
        // explicit coordinates: slot parity is unrelated to the stratum once
        // bacteria_count > 1.
        for region in 0..PROFILE_RESERVOIR_REGION_COUNT {
            for hospital in [false, true] {
                for bacteria in 0..self.bacteria_count {
                    let slot = slot_index(region, bacteria, hospital, self.bacteria_count);
                    let row = self.masks.row(slot);
                    // SAFETY: the exchange is quiescent; the published global
                    // state is immutable during this read-only census.
                    unsafe {
                        let global = &*self.global[slot].get();
                        let resistant = global.resistant_indices.len() as u64;
                        if hospital {
                            census.hospital_profiles += row.len() as u64;
                            census.hospital_resistant_records += resistant;
                        } else {
                            census.community_profiles += row.len() as u64;
                            census.community_resistant_records += resistant;
                        }
                        let archive = &*self.persistence_archive[slot].get();
                        census.established_mechanism_cells +=
                            archive.established_mask.count_ones() as u64;
                        census.persistence_candidate_records += archive.candidates.len as u64;
                    }
                }
            }
        }
        for pair in 0..PROFILE_RESERVOIR_REGION_COUNT * self.bacteria_count {
            // SAFETY: same quiescent read epoch.
            unsafe {
                let enriched = &*self.hospital_enriched[pair].get();
                if enriched.source != HospitalEnrichedSource::Empty {
                    census.nonempty_enriched_pairs += 1;
                    if enriched.resistant_probability > 0.0 {
                        census.positive_resistant_probability_pairs += 1;
                    }
                }
            }
        }
        for cell in &self.resistance_prevalence_by_slot_drug {
            // SAFETY: same quiescent read epoch.
            census.positive_prevalence_cells += u64::from(unsafe { *cell.get() } > 0.0);
        }
        for cell in &self.empiric_max_prevalence_by_context_drug {
            // SAFETY: same quiescent read epoch.
            census.positive_empiric_max_cells += u64::from(unsafe { *cell.get() } > 0.0);
        }
        census
    }

    /// Merges this worker's claimed pairs and counts completions.
    ///
    /// # Safety
    ///
    /// Four conditions, all required:
    ///
    /// 1. The caller is the unique logical owner of `worker_id` (and its
    ///    reusable workspace) for this merge phase: no other caller may
    ///    concurrently prepare, merge, or synchronize for the same
    ///    `worker_id`. Pair ownership is unique per pair via the static
    ///    assignment or the dynamic cursor.
    /// 2. Every worker scratch row remains immutable through all of this
    ///    function's pair work. Each owner publishes all its completed pairs
    ///    by one AcqRel counter increment on `completed`. Readers and commit
    ///    wait for the full expected pair count, not for every
    ///    `merge_worker_counted` invocation to return.
    /// 3. No reader of the previously published state (acquisition
    ///    sampling, prevalence/peak readers, or test observers) runs
    ///    concurrently with this merge: the old published state is
    ///    overwritten in place.
    /// 4. The dynamic cursor was reset for and is exclusive to this phase,
    ///    and `completed` is a fresh zeroed counter exclusive to this
    ///    phase: no prior or next phase's pair work can be interleaved or
    ///    miscounted.
    pub(crate) unsafe fn merge_worker_counted(
        &self,
        worker_id: usize,
        community_retention: f64,
        hospital_retention: f64,
        retention_key: u64,
        dynamic_merge: bool,
        completed: &AtomicUsize,
    ) {
        // SAFETY: the caller establishes the ownership and publication
        // contract above. All writes finish before the batch is counted.
        let count = unsafe {
            self.merge_worker(
                worker_id,
                community_retention,
                hospital_retention,
                retention_key,
                dynamic_merge,
            )
        };
        if count != 0 {
            completed.fetch_add(count, Ordering::AcqRel);
        }
    }

    /// Merges this worker's claimed pairs and returns their count.
    ///
    /// # Safety
    ///
    /// Four conditions, all required:
    ///
    /// 1. The caller is the unique logical owner of `worker_id` (and its
    ///    reusable workspace) for this merge phase: no other caller may
    ///    concurrently prepare, merge, or synchronize for the same
    ///    `worker_id`. Pair ownership is unique per pair via the static
    ///    assignment or the dynamic cursor.
    /// 2. Every worker scratch row remains immutable through all of this
    ///    function's pair work; all scratch writers are published before
    ///    this phase's merge. Readers wait for the merged barrier or for
    ///    publication of the full pair count in `merge_worker_counted`.
    /// 3. No reader of the previously published state (acquisition
    ///    sampling, prevalence/peak readers, or test observers) runs
    ///    concurrently with this merge: the old published state is
    ///    overwritten in place.
    /// 4. The dynamic cursor was reset for and is exclusive to this phase:
    ///    no prior or next phase's pair claims can be interleaved.
    pub(crate) unsafe fn merge_worker(
        &self,
        worker_id: usize,
        community_retention: f64,
        hospital_retention: f64,
        retention_key: u64,
        dynamic_merge: bool,
    ) -> usize {
        assert!(worker_id < self.worker_count);
        // Each pair owns both strata, so enrichment needs no further barrier.
        // SAFETY: this caller exclusively owns its reusable workspace.
        let workspace = unsafe { &mut *self.merge_workspaces[worker_id].get() };
        let pair_count = self.merge_pair_count();
        let sparse_worker_rows = profile_sparse_worker_rows_enabled();
        let mut count = 0;
        let mut merge = |pair| {
            self.merge_pair(
                workspace,
                pair,
                community_retention,
                hospital_retention,
                retention_key,
                sparse_worker_rows,
            );
            count += 1;
        };
        if dynamic_merge {
            while self.merge_cursor.load(Ordering::Relaxed) < pair_count {
                let pair = self.merge_cursor.fetch_add(1, Ordering::Relaxed);
                if pair >= pair_count {
                    break;
                }
                merge(pair);
            }
        } else {
            for pair in (worker_id..pair_count).step_by(self.worker_count) {
                merge(pair);
            }
        }
        count
    }

    fn merge_pair(
        &self,
        workspace: &mut Vec<PriorityProfile>,
        pair: usize,
        community_retention: f64,
        hospital_retention: f64,
        retention_key: u64,
        sparse_worker_rows: bool,
    ) {
        let region = pair / self.bacteria_count;
        let bacteria = pair % self.bacteria_count;
        let community_slot = slot_index(region, bacteria, false, self.bacteria_count);
        let hospital_slot = slot_index(region, bacteria, true, self.bacteria_count);
        let published_worker_rows = sparse_worker_rows.then_some((
            self.published_worker_rows.as_slice(),
            self.worker_word_count,
        ));
        // Official `13e99a3` ordering: form the
        // one globally merged fresh reservoir per stratum, archive from it
        // BEFORE active retention can discard anything, then blend retained
        // old records with the same global fresh reservoir. One bounded
        // gather/select pass per slot serves both archive discovery and
        // active filling, including when the active row has zero free
        // capacity and when persistence sampling is disabled.
        // SAFETY: this pair is uniquely claimed by the caller via the
        // static assignment or dynamic cursor; every scratch writer
        // published before merge and readers wait for every pair to
        // complete.
        unsafe {
            self.gather_global_fresh(community_slot, published_worker_rows, workspace);
            self.archive_global_fresh(community_slot, workspace);
            let (community_masks, community_mask_count) = self.masks.row_mut(community_slot);
            (&mut *self.global[community_slot].get()).blend_from_global_fresh(
                community_masks,
                community_mask_count,
                workspace,
                community_retention,
                retention_key,
                community_slot,
            );
            self.gather_global_fresh(hospital_slot, published_worker_rows, workspace);
            self.archive_global_fresh(hospital_slot, workspace);
            let (hospital_masks, hospital_mask_count) = self.masks.row_mut(hospital_slot);
            (&mut *self.global[hospital_slot].get()).blend_from_global_fresh(
                hospital_masks,
                hospital_mask_count,
                workspace,
                hospital_retention,
                retention_key,
                hospital_slot,
            );
            let community = &mut *self.global[community_slot].get();
            let hospital = &mut *self.global[hospital_slot].get();
            let community_masks = &community_masks[..*community_mask_count];
            let hospital_masks = &hospital_masks[..*hospital_mask_count];
            if profile_fused_resistance_prevalence_enabled()
                && !self.applicable_drug_mask_by_bacteria_mechanism.is_empty()
            {
                let applicable_drugs = &self.applicable_drug_mask_by_bacteria_mechanism
                    [bacteria * 64..(bacteria + 1) * 64];
                let mut resistant_counts = [0u16; 64];
                community.rebuild_sampling_metadata_with_resistance(
                    community_masks,
                    applicable_drugs,
                    &mut resistant_counts[..self.drug_count],
                );
                self.publish_resistance_prevalence(
                    community_slot,
                    community_masks.len(),
                    &resistant_counts[..self.drug_count],
                );
                hospital.rebuild_sampling_metadata_with_resistance(
                    hospital_masks,
                    applicable_drugs,
                    &mut resistant_counts[..self.drug_count],
                );
                self.publish_resistance_prevalence(
                    hospital_slot,
                    hospital_masks.len(),
                    &resistant_counts[..self.drug_count],
                );
            } else {
                community.rebuild_sampling_metadata(community_masks);
                hospital.rebuild_sampling_metadata(hospital_masks);
                self.rebuild_resistance_prevalence(community_slot, bacteria);
                self.rebuild_resistance_prevalence(hospital_slot, bacteria);
            }
            (&mut *self.hospital_enriched[pair].get()).rebuild(
                community,
                community_masks,
                hospital,
                hospital_masks,
                self.hospital_prune_susceptible_percent[bacteria],
            );
        }
    }

    /// Gather up to 1,000 masks in canonical priority order. When every
    /// mask is identical, only the retained length affects either consumer.
    /// The same bounded gather and selection pass
    /// serves archive discovery and active filling. The sparse
    /// publication words are consumed exactly once, as before.
    ///
    /// # Safety
    ///
    /// The caller is the unique owner of this slot's region×bacterium pair
    /// for this merge phase, every worker has published its scratch row
    /// before the merge, and no reader runs concurrently.
    unsafe fn gather_global_fresh(
        &self,
        slot: usize,
        published_worker_rows: Option<(&[AtomicU64], usize)>,
        workspace: &mut Vec<PriorityProfile>,
    ) {
        workspace.clear();
        if let Some((published_worker_rows, worker_word_count)) = published_worker_rows {
            let base = slot * worker_word_count;
            for word in 0..worker_word_count {
                let mut present = published_worker_rows[base + word].swap(0, Ordering::AcqRel);
                while present != 0 {
                    let bit = present.trailing_zeros() as usize;
                    present &= present - 1;
                    let worker_id = word * u64::BITS as usize + bit;
                    debug_assert!(worker_id < self.workers.len());
                    // SAFETY: every published worker completed this scratch
                    // row before the exchange publication boundary and
                    // cannot mutate it during this merge.
                    let worker = unsafe { &*self.workers.get_unchecked(worker_id).get() };
                    debug_assert!(!worker.slots[slot].profiles.is_empty());
                    workspace.extend_from_slice(&worker.slots[slot].profiles);
                }
            }
        } else {
            for worker in &self.workers {
                // SAFETY: every worker published its scratch row before the
                // publication boundary and cannot mutate it during this
                // merge.
                let worker = unsafe { &*worker.get() };
                workspace.extend_from_slice(&worker.slots[slot].profiles);
            }
        }
        retain_fresh_masks(workspace, MAX_PROFILES_PER_RESERVOIR_SLOT);
    }

    /// Discover archive entries before active retention on every merge, even
    /// when the active row is full or persistence sampling is disabled. Only the
    /// deterministic global top 1,000 fresh candidates are eligible. Worker-local
    /// overflow is excluded. Canonical fresh priority breaks first-establishment
    /// ties. For simultaneous cross-worker ties, candidate identity can depend
    /// on the partition, so the winner can too.
    ///
    /// Check `profile & !established_mask` per profile to skip fully established
    /// genotypes. Host eligibility makes a whole-mask establishment check
    /// unreachable in production.
    ///
    /// # Safety
    ///
    /// The caller is the unique owner of this slot's region×bacterium pair
    /// for this merge phase; no reader runs concurrently.
    unsafe fn archive_global_fresh(&self, slot: usize, fresh: &[PriorityProfile]) {
        // SAFETY: the caller's pair-ownership contract above.
        let row = unsafe { &mut *self.persistence_archive[slot].get() };
        for profile in fresh {
            archive_observed_profile(row, profile.mask);
        }
    }

    /// Official `13e99a3` bounded virtual-mass law:
    /// `p = min(v / (n + v), cap)`, exactly zero — consuming no draw — when
    /// sampling is disabled or a source-valid zero/disabled parameter is
    /// bound.
    fn local_persistence_sampling_probability(&self, active_profile_count: usize) -> f64 {
        let params = &self.local_persistence;
        if !params.enabled
            || params.virtual_profile_mass <= 0.0
            || params.max_sampling_probability <= 0.0
        {
            return 0.0;
        }
        let virtual_mass = params.virtual_profile_mass;
        let probability = virtual_mass / (active_profile_count as f64 + virtual_mass);
        probability.min(params.max_sampling_probability)
    }

    /// Attempts one archive draw for the requested local stratum before any
    /// active-reservoir sampling. The empty-archive check runs
    /// before the division; candidate selection is exactly uniform via
    /// keyed rejection-based bounded indexing; no archive/mechanism scan,
    /// no allocation, no shared stream, and no draw consumption when the
    /// gate is closed.
    fn sample_local_persistence(
        &self,
        slot: usize,
        active_profile_count: usize,
        draw: u64,
    ) -> Option<u64> {
        // SAFETY: the exchange is in its immutable read epoch; archive
        // state is published before readers sample.
        let candidates = unsafe { &(*self.persistence_archive[slot].get()).candidates };
        if candidates.len == 0 {
            return None;
        }
        let probability = self.local_persistence_sampling_probability(active_profile_count);
        if probability <= 0.0 {
            return None;
        }
        if unit_f64(splitmix64(draw ^ PERSISTENCE_GATE_DOMAIN)) >= probability {
            return None;
        }
        Some(select_archive_candidate(draw, candidates))
    }

    pub fn sample_profile(
        &self,
        region: usize,
        bacteria: usize,
        hospital: bool,
        draw: u64,
    ) -> Option<u64> {
        self.sample_profile_typed(region, bacteria, hospital, draw)
            .map(|sample| sample.mask)
    }

    /// Typed-provenance variant of `sample_profile`. The local
    /// persistence archive of the REQUESTED stratum is attempted first; the
    /// virtual-mass denominator is the fallback-selected active count
    /// (requested stratum when nonempty, otherwise the other stratum),
    /// exactly as official `13e99a3` `sample_profile` derives it from
    /// `selected_slot`. A failed gate continues to the active path.
    pub fn sample_profile_typed(
        &self,
        region: usize,
        bacteria: usize,
        hospital: bool,
        draw: u64,
    ) -> Option<ProfileSample> {
        if region < PROFILE_RESERVOIR_REGION_COUNT && bacteria < self.bacteria_count {
            let requested_slot = slot_index(region, bacteria, hospital, self.bacteria_count);
            let fallback_slot = slot_index(region, bacteria, !hospital, self.bacteria_count);
            let requested_len = self.masks.row(requested_slot).len();
            let active_profile_count = if requested_len != 0 {
                requested_len
            } else {
                self.masks.row(fallback_slot).len()
            };
            if let Some(mask) =
                self.sample_local_persistence(requested_slot, active_profile_count, draw)
            {
                return Some(ProfileSample {
                    mask,
                    from_local_persistence: true,
                });
            }
        }
        self.sample_active_profile(region, bacteria, hospital, draw)
            .map(|mask| ProfileSample {
                mask,
                from_local_persistence: false,
            })
    }

    fn sample_active_profile(
        &self,
        region: usize,
        bacteria: usize,
        hospital: bool,
        draw: u64,
    ) -> Option<u64> {
        self.sample_from_context(region, bacteria, hospital, draw)
            .or_else(|| self.sample_from_context(region, bacteria, !hospital, draw.rotate_left(29)))
    }

    #[inline]
    pub(crate) fn uniform_sampling_view(&self) -> UniformProfileSamplingView {
        UniformProfileSamplingView {
            lengths: self.masks.lengths.as_ptr().cast::<usize>(),
            masks: self.masks.masks.as_ptr().cast::<u64>(),
            row_capacity: MAX_PROFILES_PER_RESERVOIR_SLOT,
            bacteria_count: self.bacteria_count,
            region_count: PROFILE_RESERVOIR_REGION_COUNT,
        }
    }

    /// Test-only accessor for the typed local-persistence parameters bound
    /// at construction.
    #[cfg(test)]
    pub(crate) fn local_persistence_params_for_test(&self) -> LocalPersistenceParams {
        self.local_persistence
    }

    /// The native full-evaluation guard and the sampling gate share the
    /// exchange's construction parameters. This predicate must exactly complement
    /// the gate's early return across the whole configuration domain. Persistence
    /// is active iff `enabled && !(mass <= 0.0) && !(cap <= 0.0)`. A NaN cap makes
    /// `<= 0.0` false, so sampling proceeds and the native route stays off.
    /// Parsing normalizes a NaN mass to `0.0` via `.max(0.0)`. The predicate also
    /// handles an unnormalized NaN mass exactly as the gate would.
    #[inline]
    pub(crate) fn local_persistence_active(&self) -> bool {
        self.local_persistence.enabled
            && !(self.local_persistence.virtual_profile_mass <= 0.0)
            && !(self.local_persistence.max_sampling_probability <= 0.0)
    }

    pub fn sample_profile_hospital_enriched(
        &self,
        region: usize,
        bacteria: usize,
        draw: u64,
    ) -> Option<u64> {
        self.sample_profile_hospital_enriched_typed(region, bacteria, draw)
            .map(|sample| sample.mask)
    }

    /// Like `sample_profile_hospital_enriched`, with typed provenance.
    /// The requested hospital stratum's archive is attempted
    /// first with the pooled/selected PRE-PRUNE active candidate count as
    /// the virtual-mass denominator — before the empty-pool early return
    /// and before any susceptible pruning — exactly as official `13e99a3`
    /// `sample_profile_hospital_enriched` orders it.
    pub(crate) fn sample_profile_hospital_enriched_typed(
        &self,
        region: usize,
        bacteria: usize,
        draw: u64,
    ) -> Option<ProfileSample> {
        if region >= PROFILE_RESERVOIR_REGION_COUNT || bacteria >= self.bacteria_count {
            return None;
        }
        let pair = region * self.bacteria_count + bacteria;
        // SAFETY: enrichment metadata is immutable throughout the read epoch.
        let sampler = unsafe { &*self.hospital_enriched[pair].get() };
        let community_slot = slot_index(region, bacteria, false, self.bacteria_count);
        let hospital_slot = slot_index(region, bacteria, true, self.bacteria_count);
        let active_profile_count = match sampler.source {
            HospitalEnrichedSource::Empty => 0,
            HospitalEnrichedSource::Hospital => self.masks.row(hospital_slot).len(),
            HospitalEnrichedSource::Community => self.masks.row(community_slot).len(),
            HospitalEnrichedSource::Pooled => {
                self.masks.row(community_slot).len() + self.masks.row(hospital_slot).len()
            }
        };
        if let Some(mask) = self.sample_local_persistence(hospital_slot, active_profile_count, draw)
        {
            return Some(ProfileSample {
                mask,
                from_local_persistence: true,
            });
        }
        if sampler.source == HospitalEnrichedSource::Empty {
            return None;
        }
        // SAFETY: global slots are immutable throughout the read epoch.
        let community = unsafe { &*self.global[community_slot].get() };
        let hospital = unsafe { &*self.global[hospital_slot].get() };
        let community_masks = self.masks.row(community_slot);
        let hospital_masks = self.masks.row(hospital_slot);
        let select_resistant = unit_f64(draw) < sampler.resistant_probability;
        let selection_draw = splitmix64(draw ^ 0x8EBC_6AF0_9C88_C6E3);
        match (sampler.source, select_resistant) {
            (HospitalEnrichedSource::Hospital, true) => {
                hospital.sample_resistant(hospital_masks, selection_draw)
            }
            (HospitalEnrichedSource::Hospital, false) => {
                hospital.sample_susceptible(hospital_masks, selection_draw)
            }
            (HospitalEnrichedSource::Community, true) => {
                community.sample_resistant(community_masks, selection_draw)
            }
            (HospitalEnrichedSource::Community, false) => {
                community.sample_susceptible(community_masks, selection_draw)
            }
            (HospitalEnrichedSource::Pooled, true) => sample_pooled_resistant(
                community,
                community_masks,
                hospital,
                hospital_masks,
                selection_draw,
            ),
            (HospitalEnrichedSource::Pooled, false) => sample_pooled_susceptible(
                community,
                community_masks,
                hospital,
                hospital_masks,
                selection_draw,
            ),
            (HospitalEnrichedSource::Empty, _) => None,
        }
        .map(|mask| ProfileSample {
            mask,
            from_local_persistence: false,
        })
    }

    pub fn total_profiles(&self) -> usize {
        (0..self.global.len())
            .map(|slot| self.masks.row(slot).len())
            .sum()
    }

    pub fn slot_profile_count(&self, region: usize, bacteria: usize, hospital: bool) -> usize {
        if region >= PROFILE_RESERVOIR_REGION_COUNT || bacteria >= self.bacteria_count {
            return 0;
        }
        let slot = slot_index(region, bacteria, hospital, self.bacteria_count);
        self.masks.row(slot).len()
    }

    pub fn resistance_prevalence(
        &self,
        region: usize,
        bacteria: usize,
        hospital: bool,
        drug: usize,
    ) -> f64 {
        if region >= PROFILE_RESERVOIR_REGION_COUNT
            || bacteria >= self.bacteria_count
            || drug >= self.drug_count
        {
            return 0.0;
        }
        let slot = slot_index(region, bacteria, hospital, self.bacteria_count);
        // SAFETY: slot owners publish this cache before the merge barrier releases readers.
        unsafe { *self.resistance_prevalence_by_slot_drug[slot * self.drug_count + drug].get() }
    }

    pub fn empiric_max_resistance_prevalence(
        &self,
        region: usize,
        hospital: bool,
        drug: usize,
    ) -> f64 {
        if region >= PROFILE_RESERVOIR_REGION_COUNT || drug >= self.drug_count {
            return 0.0;
        }
        let context = region * 2 + usize::from(hospital);
        // SAFETY: the sole publisher updates this
        // surface before readers are released — either the ordinary
        // global-last barrier closure (readers released only after the
        // closure) or the pipelined `commit_claimed` CAS winner (before
        // `committed_generation` publishes).
        unsafe {
            *self.empiric_max_prevalence_by_context_drug[context * self.drug_count + drug].get()
        }
    }

    /// Recompute the per-context × drug empiric maximum resistance prevalence
    /// surface from the active reservoir rows.
    ///
    /// # Safety
    ///
    /// Writing through `UnsafeCell` in a shared `Sync` exchange requires the
    /// caller to prove it is the sole writer of this
    /// surface for this epoch and that every reader is barred until the write
    /// completes. Production witnesses: the ordinary global-last barrier
    /// closure (every other worker waits at the barrier until the closure
    /// returns), and the pipelined `commit_claimed` CAS winner (all merge pairs
    /// complete, `committed_generation` not yet published). Test witnesses:
    /// quiescent fixture exchange on the calling thread.
    pub(crate) unsafe fn update_empiric_max_resistance_prevalences(&self) {
        // A block holds all 62 current drugs. Wider tables use additional blocks.
        // Each drug still visits bacteria in the original order, starting at +0.
        const BLOCK: usize = 64;
        for region in 0..PROFILE_RESERVOIR_REGION_COUNT {
            for hospital in [false, true] {
                let start = (region * 2 + usize::from(hospital)) * self.drug_count;
                let output =
                    &self.empiric_max_prevalence_by_context_drug[start..start + self.drug_count];
                for (block, destination) in output.chunks(BLOCK).enumerate() {
                    let mut maxima = [0.0f64; BLOCK];
                    let maxima = &mut maxima[..destination.len()];
                    for bacteria in 0..self.bacteria_count {
                        let slot = slot_index(region, bacteria, hospital, self.bacteria_count);
                        let base = slot * self.drug_count + block * BLOCK;
                        let values = &self.resistance_prevalence_by_slot_drug
                            [base..base + destination.len()];
                        for (maximum, value) in maxima.iter_mut().zip(values) {
                            // SAFETY: all slot owners published before this commit.
                            *maximum = (*maximum).max(unsafe { *value.get() });
                        }
                    }
                    for (cell, &maximum) in destination.iter().zip(maxima.iter()) {
                        // SAFETY: the sole commit writer still has readers barred.
                        unsafe { *cell.get() = maximum };
                    }
                }
            }
        }
    }

    pub fn mechanism_has_emerged_globally(&self, bacteria: usize, mechanism: usize) -> bool {
        if bacteria >= self.bacteria_count || mechanism >= 64 {
            return false;
        }
        let bit = 1u64 << mechanism;
        (0..PROFILE_RESERVOIR_REGION_COUNT).any(|region| {
            [false, true].into_iter().any(|hospital| {
                let slot = slot_index(region, bacteria, hospital, self.bacteria_count);
                // SAFETY: presence masks are immutable throughout the read epoch.
                unsafe { (&*self.global[slot].get()).present_mechanisms & bit != 0 }
            })
        })
    }

    /// Official `64d921a` regional ratchet memory: the highest annually
    /// sampled marginal prevalence ever achieved in THIS region's community
    /// cache for `(bacteria, mechanism)`, initialized at the official 0.0
    /// and updated upward-only. Indexed as
    /// `[region][bacteria][mechanism]`.
    ///
    /// # Safety
    ///
    /// These cells are `UnsafeCell<f64>` behind a `Sync` exchange. The caller must
    /// exclude every concurrent annual `update_peak_marginal_prevalences` write
    /// and every `restore_regional_ratchet_snapshot` on every thread.
    ///
    /// The annual writer runs at the sole-writer publication point. In the
    /// ordinary route the last arrival writes inside the barrier closure, which
    /// bars readers until release. In the pipeline the `commit_claimed` CAS winner
    /// writes after every merge pair completes, with readers barred until
    /// `committed_generation` publishes. Acquisition samples in the read epoch
    /// released by that publication. All other callers must establish quiescence
    /// themselves. The test-only `peak_for_test` wrapper has the same obligations.
    pub(crate) unsafe fn peak_mechanism_prevalence(
        &self,
        region: usize,
        bacteria: usize,
        mechanism: usize,
    ) -> f64 {
        if region >= PROFILE_RESERVOIR_REGION_COUNT
            || bacteria >= self.bacteria_count
            || mechanism >= 64
        {
            return 0.0;
        }
        // SAFETY: yearly updates occur while readers are barred at the
        // sole-writer publication point (ordinary barrier closure or
        // pipelined CAS winner before `committed_generation`).
        unsafe {
            *self.peak_mechanism_prevalence
                [region * (self.bacteria_count * 64) + bacteria * 64 + mechanism]
                .get()
        }
    }

    /// Annual regional ratchet update (official `64d921a`, called after the
    /// day's profile-cache refresh at `epoch % 365 == 0`): for each region ×
    /// bacterium COMMUNITY slot independently — hospital profiles are
    /// excluded because the ratchet acts only on exogenous community
    /// acquisitions, and evidence is never pooled across regions — when the
    /// slot holds at least `MIN_COMMUNITY_PROFILES_FOR_RATCHET_PEAK`
    /// retained profiles, each mechanism's marginal prevalence
    /// (carry fraction inside that slot) raises the cell's permanent peak
    /// if and only if it exceeds it. A lower, empty, or insufficient
    /// observation never reduces the retained peak.
    ///
    /// # Safety
    ///
    /// The caller must prove exclusive write ownership of the ratchet cells for
    /// this epoch and bar all readers until the write through `UnsafeCell` in
    /// this `Sync` exchange completes. Construction never invokes this writer.
    /// In the ordinary route, the last arrival writes inside the barrier closure
    /// while all other workers wait for release. In the pipeline, only the
    /// `commit_claimed` CAS winner writes, after all merge pairs complete and
    /// before `committed_generation` releases readers. Tests must own a quiescent
    /// fixture exchange on the calling thread.
    pub(crate) unsafe fn update_peak_marginal_prevalences(&self) {
        #[cfg(test)]
        self.test_mark_ratchet_writer();
        // Limit writes to the active roster so a corrupt high bit in a mask
        // cannot populate a padding cell.
        let active_mechanisms = crate::simulation::population::ResistanceMechanism::all().len();
        for region in 0..PROFILE_RESERVOIR_REGION_COUNT {
            for bacteria in 0..self.bacteria_count {
                let slot = slot_index(region, bacteria, false, self.bacteria_count);
                // The caller established sole-writer ordering. Every pair owner finished
                // merging before this annual update. Either the last arrival writes inside
                // the barrier closure, or the pipelined `commit_claimed` CAS winner writes
                // after `profile_pairs_completed` reaches the full count. Readers remain
                // barred until publication releases them.
                let masks = self.masks.row(slot);
                if masks.len() < MIN_COMMUNITY_PROFILES_FOR_RATCHET_PEAK {
                    continue;
                }
                let mut mechanism_counts = [0usize; 64];
                for &mask in masks {
                    let mut bits = mask;
                    while bits != 0 {
                        let mechanism = bits.trailing_zeros() as usize;
                        bits &= bits - 1;
                        mechanism_counts[mechanism] += 1;
                    }
                }
                for (mechanism, &count) in mechanism_counts[..active_mechanisms].iter().enumerate()
                {
                    let current = count as f64 / masks.len() as f64;
                    let peak = &self.peak_mechanism_prevalence
                        [region * (self.bacteria_count * 64) + bacteria * 64 + mechanism];
                    // SAFETY: the caller proved it is this epoch's sole
                    // writer with readers barred (ordinary global-last
                    // closure or pipelined CAS winner; see the Safety
                    // contract on this method).
                    unsafe {
                        if current > *peak.get() {
                            *peak.get() = current;
                        }
                    }
                }
            }
        }
    }

    /// Fingerprint every stored ratchet cell in fixed
    /// `[region][bacteria][mechanism]` order at quiescence for internal replay
    /// checks. The fingerprint alone cannot define a checkpoint. It omits the
    /// schema version, roster identities and order, encoding identity, controller
    /// ownership and production coordination.
    ///
    /// # Safety
    ///
    /// The exchange is `Sync` and these cells are `UnsafeCell<f64>`, so the
    /// caller MUST prove a globally quiescent point for the entire exchange:
    /// no exchange phase in flight (no `prepare_*`, merge, publication,
    /// `update_peak_marginal_prevalences`, acquisition sampling, or any
    /// other read or write of exchange state on any thread), no overlapping
    /// `GenotypeEpochRuntime::run`, and no concurrent call to this method,
    /// `regional_ratchet_snapshot`, or `restore_regional_ratchet_snapshot`.
    /// After construction, every worker must have reported ready and be idle
    /// at its command receiver. After `run()` returns, every reply must have
    /// arrived and all workers must be idle. These persistent threads join only
    /// in `Drop`. Calling this during a phase or run is a data race.
    #[cfg(test)]
    pub(crate) unsafe fn regional_ratchet_fingerprint(&self) -> u64 {
        let mut fingerprint = 0x9E37_79B9_7F4A_7C15u64;
        for (index, cell) in self.peak_mechanism_prevalence.iter().enumerate() {
            // SAFETY: the caller proved global quiescence at the unsafe fn
            // boundary above.
            let value = unsafe { *cell.get() };
            fingerprint = splitmix64(
                fingerprint ^ (index as u64).wrapping_mul(0xC13F_A9A9_02A6_328F) ^ value.to_bits(),
            );
        }
        fingerprint
    }

    /// Snapshot the complete regional ratchet state in fixed
    /// `[region][bacteria][mechanism]` order. This internal `Vec<f64>` has exactly
    /// `regions * bacteria_count * 64` entries. It lacks the schema version,
    /// roster identities and order, encoding identity, controller ownership,
    /// coordination and typed corruption errors needed for a complete checkpoint.
    /// The `GenotypeEpochRuntime.profile_exchange` handle is test-only.
    ///
    /// # Safety
    ///
    /// Same global-quiescence precondition as
    /// `regional_ratchet_fingerprint`: the caller must prove no exchange
    /// phase, read, write, boundary call, or overlapping run is in flight
    /// anywhere.
    #[cfg(test)]
    pub(crate) unsafe fn regional_ratchet_snapshot(&self) -> Vec<f64> {
        self.peak_mechanism_prevalence
            .iter()
            .map(|cell| {
                // SAFETY: the caller proved global quiescence at the unsafe
                // fn boundary above.
                unsafe { *cell.get() }
            })
            .collect()
    }

    /// All-or-nothing restore of a snapshot produced by
    /// `regional_ratchet_snapshot`. The length must match
    /// exactly and EVERY value is validated — finite and in `[0, 1]`,
    /// rejecting NaN, infinities, negatives, and values greater than one —
    /// before the first state write, so a rejected snapshot leaves the
    /// complete pre-call state and fingerprint unchanged. Inactive padding
    /// slots (mechanism index ≥ the active roster) must carry the canonical
    /// positive-zero bit pattern; `-0.0` or any other noncanonical padding
    /// value rejects the entire restore. Valid input restores exact state.
    /// The upward-only rule applies to annual updates.
    ///
    /// # Safety
    ///
    /// This call mutates the ratchet cells. The caller must also prove exclusive
    /// access to the entire exchange for the duration of the call. No phase,
    /// reader, writer, other boundary call or `GenotypeEpochRuntime::run` may
    /// overlap. After construction, every worker must have reported ready and
    /// be idle at its command receiver. After `run()` returns, every reply must
    /// have arrived and the workers must be idle. The threads join only in
    /// `Drop`. Concurrent use during any phase or run is a data race.
    #[cfg(test)]
    pub(crate) unsafe fn restore_regional_ratchet_snapshot(&self, snapshot: &[f64]) {
        assert_eq!(
            snapshot.len(),
            self.peak_mechanism_prevalence.len(),
            "Regional ratchet snapshot length must match the regional table"
        );
        // Fail-closed: validate every cell before the first state write —
        // finite probabilities in [0, 1], and no noncanonical inactive
        // padding: the physical 64-wide mechanism stride exceeds the active
        // mechanism roster, and ordinary current science can never produce a
        // peak for a padding slot. Require the canonical positive-zero bit
        // pattern. Numerically `-0.0 == 0.0`, but negative zero has a
        // nonzero bit pattern that would break the bit-exact
        // fingerprint/snapshot contract, so it is rejected like any other
        // padding defect.
        let active_mechanisms = crate::simulation::population::ResistanceMechanism::all().len();
        for (index, &value) in snapshot.iter().enumerate() {
            assert!(
                value.is_finite() && (0.0..=1.0).contains(&value),
                "Regional ratchet snapshot cell {index} must be a finite probability in [0, 1]"
            );
            let mechanism = index % 64;
            assert!(
                mechanism < active_mechanisms || value.to_bits() == 0,
                "Regional ratchet snapshot cell {index} carries a noncanonical inactive padding value (mechanism {mechanism} >= {active_mechanisms}; padding must be +0.0 exactly)"
            );
        }
        for (cell, &value) in self.peak_mechanism_prevalence.iter().zip(snapshot.iter()) {
            // SAFETY: the caller proved exclusive quiescent access at the
            // unsafe fn boundary above; every value was validated above.
            unsafe {
                *cell.get() = value;
            }
        }
    }

    unsafe fn rebuild_resistance_prevalence(&self, slot: usize, bacteria: usize) {
        if self.drug_count == 0 {
            return;
        }
        let masks = self.masks.row(slot);
        for drug in 0..self.drug_count {
            let applicable =
                self.applicable_mechanism_mask_by_pair[bacteria * self.drug_count + drug];
            let prevalence = if masks.is_empty() || applicable == 0 {
                0.0
            } else {
                masks.iter().filter(|&&mask| mask & applicable != 0).count() as f64
                    / masks.len() as f64
            };
            *self.resistance_prevalence_by_slot_drug[slot * self.drug_count + drug].get() =
                prevalence;
        }
    }

    unsafe fn publish_resistance_prevalence(
        &self,
        slot: usize,
        profile_count: usize,
        resistant_counts: &[u16],
    ) {
        debug_assert_eq!(resistant_counts.len(), self.drug_count);
        for (drug, &count) in resistant_counts.iter().enumerate() {
            *self.resistance_prevalence_by_slot_drug[slot * self.drug_count + drug].get() =
                if profile_count == 0 {
                    0.0
                } else {
                    f64::from(count) / profile_count as f64
                };
        }
    }

    fn sample_from_context(
        &self,
        region: usize,
        bacteria: usize,
        hospital: bool,
        draw: u64,
    ) -> Option<u64> {
        if region >= PROFILE_RESERVOIR_REGION_COUNT || bacteria >= self.bacteria_count {
            return None;
        }
        let slot = slot_index(region, bacteria, hospital, self.bacteria_count);
        self.masks.sample(slot, draw)
    }
}

fn sample_pooled_resistant(
    community: &GlobalReservoirSlot,
    community_masks: &[u64],
    hospital: &GlobalReservoirSlot,
    hospital_masks: &[u64],
    draw: u64,
) -> Option<u64> {
    let total_weight = community.resistant_weight_total + hospital.resistant_weight_total;
    if !(total_weight > 0.0 && total_weight.is_finite()) {
        return None;
    }
    if unit_f64(draw) * total_weight < community.resistant_weight_total {
        community.sample_resistant(community_masks, splitmix64(draw ^ 0x4528_21E6_38D0_1377))
    } else {
        hospital.sample_resistant(hospital_masks, splitmix64(draw ^ 0xBE54_66CF_34E9_0C6C))
    }
}

fn sample_pooled_susceptible(
    community: &GlobalReservoirSlot,
    community_masks: &[u64],
    hospital: &GlobalReservoirSlot,
    hospital_masks: &[u64],
    draw: u64,
) -> Option<u64> {
    let total = community.susceptible_indices.len() + hospital.susceptible_indices.len();
    if total == 0 {
        return None;
    }
    let selected = bounded_index(draw, total);
    if selected < community.susceptible_indices.len() {
        community.sample_susceptible(community_masks, splitmix64(draw ^ 0x3F84_D5B5_B547_0917))
    } else {
        hospital.sample_susceptible(hospital_masks, splitmix64(draw ^ 0x9216_D5D9_8979_FB1B))
    }
}

pub(crate) fn profile_dynamic_merge_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_PROFILE_DYNAMIC_MERGE").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

fn profile_sparse_worker_rows_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_PROFILE_SPARSE_WORKER_ROWS").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

fn profile_fused_resistance_prevalence_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_PROFILE_FUSED_RESISTANCE_PREVALENCE").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

fn invert_applicable_mechanism_masks(
    bacteria_count: usize,
    drug_count: usize,
    applicable_mechanism_mask_by_pair: &[u64],
) -> Vec<u64> {
    if drug_count == 0 || drug_count > u64::BITS as usize {
        return Vec::new();
    }
    let mut applicable_drugs = vec![0u64; bacteria_count * 64];
    for bacteria in 0..bacteria_count {
        for drug in 0..drug_count {
            let mut mechanisms = applicable_mechanism_mask_by_pair[bacteria * drug_count + drug];
            while mechanisms != 0 {
                let mechanism = mechanisms.trailing_zeros() as usize;
                mechanisms &= mechanisms - 1;
                applicable_drugs[bacteria * 64 + mechanism] |= 1u64 << drug;
            }
        }
    }
    applicable_drugs
}

fn resistant_selection_probability(
    susceptible_count: usize,
    susceptible_keep_probability: f64,
    resistant_weight: f64,
) -> f64 {
    if !(resistant_weight > 0.0 && resistant_weight.is_finite()) {
        return 0.0;
    }
    if susceptible_count == 0 || susceptible_keep_probability <= 0.0 {
        return 1.0;
    }
    // EQ-01 (DR-09): the original model's current law, upstream `775ab76`
    // `MechanismCache::sample_profile_hospital_enriched`
    // (`src/simulation/simulation.rs`, introduced by `b0459ab`). It draws a
    // profile uniformly and accepts a resistant one always and a mechanism-free
    // one with the keep probability q = 1 - percent/100, redrawing otherwise,
    // so P(resistant) = R / (R + q * S). The earlier law (independent pruning,
    // E[R / (R + K)] with K ~ Binomial(S, q)) was the original's code before
    // `b0459ab`. With q = 1 (no pruning) both laws give R / (R + S) exactly.
    let kept_susceptible_weight = susceptible_count as f64 * susceptible_keep_probability.min(1.0);
    (resistant_weight / (resistant_weight + kept_susceptible_weight)).clamp(0.0, 1.0)
}

#[inline]
fn unit_f64(draw: u64) -> f64 {
    ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

// Only the ordered masks and their multiplicity reach archive and blend.
// Keep worker-local priority selection intact, as other workers can supply
// different masks during the global merge.
fn retain_fresh_masks(profiles: &mut Vec<PriorityProfile>, keep: usize) {
    if let Some((first, rest)) = profiles.split_first() {
        if rest.iter().all(|profile| profile.mask == first.mask) {
            profiles.truncate(keep);
            return;
        }
    }
    retain_highest_priorities(profiles, keep);
}

fn retain_highest_priorities(profiles: &mut Vec<PriorityProfile>, keep: usize) {
    if keep == 0 {
        profiles.clear();
        return;
    }
    if profiles.len() > keep {
        profiles.select_nth_unstable_by(keep, priority_order);
        profiles.truncate(keep);
    }
    profiles.sort_unstable_by(priority_order);
}

fn retain_highest_priorities_unordered(profiles: &mut Vec<PriorityProfile>, keep: usize) {
    if keep == 0 {
        profiles.clear();
    } else if profiles.len() > keep {
        profiles.select_nth_unstable_by(keep, priority_order);
        profiles.truncate(keep);
    }
}

fn priority_order(left: &PriorityProfile, right: &PriorityProfile) -> std::cmp::Ordering {
    right
        .priority
        .cmp(&left.priority)
        .then_with(|| right.tie_break.cmp(&left.tie_break))
}

#[inline]
fn bounded_index(draw: u64, len: usize) -> usize {
    ((draw as u128 * len as u128) >> 64) as usize
}

#[inline]
fn slot_index(region: usize, bacteria: usize, hospital: bool, bacteria_count: usize) -> usize {
    ((region * 2 + usize::from(hospital)) * bacteria_count) + bacteria
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use std::thread;

    #[test]
    fn fresh_masks_match_priority_selection_across_capacity() {
        let cap = MAX_PROFILES_PER_RESERVOIR_SLOT;
        for n in [0, 1, cap - 1, cap, cap + 1, cap * 2] {
            for (mask, mixed) in [(0, false), (3, false), (3, true)] {
                // In mixed rows the final candidate wins on priority or the tie break.
                let mut actual: Vec<_> = (0..n)
                    .map(|i| PriorityProfile {
                        priority: (i / 2) as u64,
                        tie_break: i as u64,
                        mask: if mixed && i + 1 == n { 5 } else { mask },
                    })
                    .collect();
                let mut expected = actual.clone();
                retain_highest_priorities(&mut expected, cap);
                retain_fresh_masks(&mut actual, cap);
                assert!(actual
                    .iter()
                    .map(|p| p.mask)
                    .eq(expected.iter().map(|p| p.mask)));
            }
        }
    }

    #[test]
    fn empiric_maxima_match_original_fold_for_each_context_and_drug() {
        for drugs in [0, 1, 62, 64, 65, 129] {
            let mut exchange = ProfileReservoirExchange::new_with_resistance_masks(
                1,
                vec![0.0; 3],
                vec![1; 3 * drugs],
                LocalPersistenceParams::DISABLED,
            );
            for scale in [1.0, 0.0] {
                for (i, cell) in exchange
                    .resistance_prevalence_by_slot_drug
                    .iter_mut()
                    .enumerate()
                {
                    *cell.get_mut() = scale * ((i * 37 + 11) % 101) as f64 / 100.0;
                }
                // SAFETY: the exchange is local to this thread and quiescent.
                unsafe { exchange.update_empiric_max_resistance_prevalences() };
                for region in 0..PROFILE_RESERVOIR_REGION_COUNT {
                    for hospital in [false, true] {
                        for drug in 0..drugs {
                            let expected = (0..exchange.bacteria_count)
                                .map(|b| exchange.resistance_prevalence(region, b, hospital, drug))
                                .fold(0.0f64, f64::max);
                            let actual =
                                exchange.empiric_max_resistance_prevalence(region, hospital, drug);
                            assert_eq!(actual.to_bits(), expected.to_bits());
                        }
                    }
                }
            }
        }
    }

    /// This test wrapper inherits every safety obligation of
    /// `peak_mechanism_prevalence`. It establishes none of them itself. Each
    /// call site needs an explicit `unsafe` block and its own quiescence proof.
    ///
    /// # Safety
    ///
    /// Call only while the fixture exchange is quiescent on this thread: no
    /// exchange phase in flight anywhere, no annual writer in flight, and no
    /// concurrent snapshot/restore call. Each test call site states its
    /// witness inline.
    unsafe fn peak_for_test(
        exchange: &ProfileReservoirExchange,
        region: usize,
        bacteria: usize,
        mechanism: usize,
    ) -> f64 {
        // SAFETY: forwarded from the caller, whose inline witness proves the
        // fixture exchange is quiescent on this thread (see the # Safety
        // contract on this function).
        unsafe { exchange.peak_mechanism_prevalence(region, bacteria, mechanism) }
    }

    // Derive dimensions from the canonical rosters. Keep the mechanism and
    // bacterium counts distinct and detect roster drift by checking the logical
    // mechanism, bacteria and region counts, physical table length and padding.
    #[test]
    fn canonical_rosters_drive_reservoir_dimensions() {
        use crate::simulation::population::{ResistanceMechanism, BACTERIA_LIST};
        assert_eq!(BACTERIA_LIST.len(), 42, "the canonical bacteria roster");
        assert_eq!(
            ResistanceMechanism::all().len(),
            46,
            "the official logical mechanism roster"
        );
        assert!(
            ResistanceMechanism::all().len() <= u64::BITS as usize,
            "active mechanisms must fit the 64-bit physical capacity"
        );
        assert_eq!(PROFILE_RESERVOIR_REGION_COUNT, 7, "the canonical regions");
        let exchange = ProfileReservoirExchange::new(1, BACTERIA_LIST.len());
        assert_eq!(exchange.bacteria_count, BACTERIA_LIST.len());
        assert_eq!(
            PROFILE_RESERVOIR_REGION_COUNT * 2 * BACTERIA_LIST.len(),
            7 * 2 * 42,
            "the archive/reservoir grid is sized by the canonical roster"
        );
        // Regional ratchet table: physical 64-stride layout vs the official
        // logical 7 x 42 x 46 table.
        assert_eq!(
            exchange.peak_mechanism_prevalence.len(),
            7 * 42 * 64,
            "the physical ratchet table is regions x bacteria x 64-stride"
        );
        assert_eq!(
            exchange.peak_mechanism_prevalence.len()
                - PROFILE_RESERVOIR_REGION_COUNT
                    * BACTERIA_LIST.len()
                    * ResistanceMechanism::all().len(),
            7 * 42 * (64 - 46),
            "padding is exactly regions x bacteria x (64 - logical mechanisms)"
        );
    }

    // The annual writer must propagate active bits while excluding padding,
    // even when a corrupt mask contains a bit above the roster. Removing
    // the `[..active_mechanisms]` bound must fail this test.
    #[test]
    fn annual_writer_cannot_populate_mechanism_padding() {
        let exchange = ProfileReservoirExchange::new(1, 1);
        let slot = slot_index(0, 0, false, 1);
        let active_bit = 1u64 << 3;
        let padding_bit = 1u64 << 50;
        // SAFETY: quiescent fixture exchange on this thread; the test owns
        // the exchange and writes the raw plane before any phase exists.
        unsafe {
            let (row, len) = exchange.masks.row_mut(slot);
            for cell in row
                .iter_mut()
                .take(MIN_COMMUNITY_PROFILES_FOR_RATCHET_PEAK + 1)
            {
                *cell = active_bit | padding_bit;
            }
            *len = MIN_COMMUNITY_PROFILES_FOR_RATCHET_PEAK + 1;
            exchange.update_peak_marginal_prevalences();
        }
        // SAFETY: quiescent fixture exchange on this thread (same witness).
        let snapshot = unsafe { exchange.regional_ratchet_snapshot() };
        assert_eq!(snapshot[3], 1.0, "the active bit reaches the peak cell");
        assert_eq!(
            snapshot[50].to_bits(),
            0,
            "the padding cell stays canonical +0.0: the writer is roster-bounded"
        );
        assert!(
            snapshot
                .iter()
                .skip(46)
                .take(64 - 46)
                .all(|v| v.to_bits() == 0),
            "no physical padding cell in the first bacterium stride is written"
        );
    }

    fn synchronize(
        exchange: &Arc<ProfileReservoirExchange>,
        observations: Vec<Vec<ProfileObservation>>,
        community_retention: f64,
        hospital_retention: f64,
        seed: u64,
    ) {
        let mut joins = Vec::new();
        for (worker, observations) in observations.into_iter().enumerate() {
            let exchange = Arc::clone(exchange);
            joins.push(thread::spawn(move || {
                let phase = ProfileExchangePhase {
                    fresh_seed: seed,
                    retention_key: seed,
                };
                // SAFETY: each spawned thread is the unique logical owner of
                // its worker slot for this exchange phase; the caller joins
                // every thread before any reuse, closing the phase lifetime.
                unsafe {
                    exchange.synchronize_worker(
                        worker,
                        observations,
                        community_retention,
                        hospital_retention,
                        phase,
                    );
                }
            }));
        }
        for join in joins {
            join.join().expect("reservoir worker should finish");
        }
    }

    /// Mirrors the blocking prepare/merge path with an explicit
    /// fresh-priority seed, absolute-epoch retention key, and merge
    /// ownership mode, so tests can vary exactly one of them without
    /// process-global environment mutation.
    fn synchronize_keyed(
        exchange: &Arc<ProfileReservoirExchange>,
        observations: Vec<Vec<ProfileObservation>>,
        community_retention: f64,
        hospital_retention: f64,
        fresh_seed: u64,
        retention_key: u64,
        dynamic_merge: bool,
    ) {
        let mut joins = Vec::new();
        for (worker, observations) in observations.into_iter().enumerate() {
            let exchange = Arc::clone(exchange);
            joins.push(thread::spawn(move || {
                // SAFETY: each spawned thread is the unique logical owner of
                // its worker slot for this exchange phase; scratch writers
                // publish before merge, readers wait for every owner, and
                // the caller joins every thread before any reuse.
                unsafe {
                    exchange.prepare_worker(worker, observations, fresh_seed);
                }
                exchange
                    .published
                    .wait_with_last(|| exchange.reset_merge_cursor());
                // SAFETY: the ownership contract above.
                unsafe {
                    exchange.merge_worker(
                        worker,
                        community_retention,
                        hospital_retention,
                        retention_key,
                        dynamic_merge,
                    );
                }
                exchange.merged.wait();
            }));
        }
        for join in joins {
            join.join().expect("reservoir worker should finish");
        }
    }

    /// Mirrors the counted/pipelined merge route with the same explicit
    /// parameters.
    fn synchronize_counted(
        exchange: &Arc<ProfileReservoirExchange>,
        observations: Vec<Vec<ProfileObservation>>,
        community_retention: f64,
        hospital_retention: f64,
        fresh_seed: u64,
        retention_key: u64,
        dynamic_merge: bool,
    ) {
        let completed = Arc::new(AtomicUsize::new(0));
        let mut joins = Vec::new();
        for (worker, observations) in observations.into_iter().enumerate() {
            let exchange = Arc::clone(exchange);
            let completed = Arc::clone(&completed);
            joins.push(thread::spawn(move || {
                // SAFETY: each spawned thread is the unique logical owner of
                // its worker slot for this exchange phase; the caller joins
                // every thread before any reuse, closing the phase lifetime.
                unsafe {
                    exchange.prepare_worker(worker, observations, fresh_seed);
                }
                exchange
                    .published
                    .wait_with_last(|| exchange.reset_merge_cursor());
                // SAFETY: the ownership contract above.
                unsafe {
                    exchange.merge_worker_counted(
                        worker,
                        community_retention,
                        hospital_retention,
                        retention_key,
                        dynamic_merge,
                        &completed,
                    );
                }
                exchange.merged.wait();
            }));
        }
        for join in joins {
            join.join().expect("reservoir worker should finish");
        }
        assert_eq!(
            completed.load(Ordering::Acquire),
            exchange.merge_pair_count()
        );
    }

    /// Delay a chosen worker between publication and merge in `synchronize_keyed`
    /// to perturb claims on the dynamic merge cursor. Check that the result is
    /// unchanged. Without an ownership trace the test cannot establish whether
    /// pair ownership actually changed.
    fn synchronize_keyed_skewed(
        exchange: &Arc<ProfileReservoirExchange>,
        observations: Vec<Vec<ProfileObservation>>,
        community_retention: f64,
        hospital_retention: f64,
        fresh_seed: u64,
        retention_key: u64,
        dynamic_merge: bool,
        skew_worker: usize,
    ) {
        let mut joins = Vec::new();
        for (worker, observations) in observations.into_iter().enumerate() {
            let exchange = Arc::clone(exchange);
            joins.push(thread::spawn(move || {
                // SAFETY: each spawned thread is the unique logical owner of
                // its worker slot for this exchange phase; the caller joins
                // every thread before any reuse, closing the phase lifetime.
                unsafe {
                    exchange.prepare_worker(worker, observations, fresh_seed);
                }
                exchange
                    .published
                    .wait_with_last(|| exchange.reset_merge_cursor());
                // The controlled schedule perturbation lives between
                // publication and merge: the delayed worker contends for the
                // dynamic cursor later. No owner trace is recorded, so this
                // does not prove the assignment genuinely differed from the
                // unskewed run; the proof obligation is result invariance
                // under the perturbation.
                if worker == skew_worker {
                    std::thread::sleep(std::time::Duration::from_millis(200));
                }
                // SAFETY: the ownership contract above.
                unsafe {
                    exchange.merge_worker(
                        worker,
                        community_retention,
                        hospital_retention,
                        retention_key,
                        dynamic_merge,
                    );
                }
                exchange.merged.wait();
            }));
        }
        for join in joins {
            join.join().expect("reservoir worker should finish");
        }
    }

    #[test]
    fn distributed_profile_reservoir_has_one_global_cap_and_retention_epoch() {
        let workers = 4usize;
        let bacteria = 3usize;
        let exchange = Arc::new(ProfileReservoirExchange::new(workers, bacteria));
        let initial = (0..workers)
            .map(|worker| {
                let mut observations = (0..1_200)
                    .map(|record| ProfileObservation {
                        region: 2,
                        bacteria: 1,
                        hospital: false,
                        mask: 1u64 << ((worker + record) % 32),
                    })
                    .collect::<Vec<_>>();
                observations.push(ProfileObservation {
                    region: 2,
                    bacteria: 1,
                    hospital: true,
                    mask: 1u64 << (worker + 40),
                });
                observations
            })
            .collect();
        synchronize(&exchange, initial, 0.0, 0.0, 11);
        assert_eq!(
            exchange.slot_profile_count(2, 1, false),
            MAX_PROFILES_PER_RESERVOIR_SLOT
        );
        assert_eq!(exchange.slot_profile_count(2, 1, true), workers);
        assert!(exchange.mechanism_has_emerged_globally(1, 3));
        assert!(!exchange.mechanism_has_emerged_globally(1, 39));
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert!(unsafe { peak_for_test(&exchange, 2, 1, 3) } > 0.0);
        assert_eq!(
            // SAFETY: quiescent fixture exchange on this thread; no phase,
            // writer, or snapshot/restore in flight (witness: the enclosing
            // test owns the exchange and spawns no phase).
            unsafe { peak_for_test(&exchange, 0, 1, 3) },
            0.0,
            "official `64d921a`: another region's evidence never raises this region's peak"
        );

        let replacement = (0..workers)
            .map(|worker| {
                vec![ProfileObservation {
                    region: 2,
                    bacteria: 1,
                    hospital: false,
                    mask: 1u64 << (worker + 32),
                }]
            })
            .collect();
        synchronize(&exchange, replacement, 0.0, 0.0, 29);

        assert_eq!(exchange.slot_profile_count(2, 1, false), workers);
        // Official `13e99a3` retention is neutral to resistance and restores
        // no survivor: at r = 0 with an empty fresh hospital stratum the
        // hospital slot is empty.
        assert_eq!(exchange.slot_profile_count(2, 1, true), 0);
        assert_eq!(exchange.total_profiles(), workers);
        let sampled = (0..256u64)
            .filter_map(|draw| exchange.sample_profile(2, 1, false, splitmix64(draw ^ 0xDEAD_BEEF)))
            .collect::<Vec<_>>();
        for worker in 0..workers {
            assert!(sampled.contains(&(1u64 << (worker + 32))));
        }
        assert_eq!(
            exchange.sample_from_context(2, 1, true, 0),
            None,
            "no resistant hospital survivor may be restored at zero retention"
        );
    }

    // Mirrors official `13e99a3`
    // `ratchet_peak_requires_one_hundred_local_community_profiles`: the
    // evidence threshold applies per region × community slot and is never
    // pooled across regions; hospital profiles are excluded entirely.
    #[test]
    fn ratchet_peak_requires_one_hundred_local_community_profiles() {
        let exchange = Arc::new(ProfileReservoirExchange::new(1, 1));
        // 99 community profiles carrying the bit in region 0; region 1 has
        // one (empty) profile. Neither slot qualifies. Hospital profiles
        // never count toward the community threshold.
        let mut insufficient = (0..99)
            .map(|_| ProfileObservation {
                region: 0,
                bacteria: 0,
                hospital: false,
                mask: 1,
            })
            .collect::<Vec<_>>();
        insufficient.extend((0..100).map(|_| ProfileObservation {
            region: 0,
            bacteria: 0,
            hospital: true,
            mask: 1,
        }));
        insufficient.push(ProfileObservation {
            region: 1,
            bacteria: 0,
            hospital: false,
            mask: 0,
        });
        synchronize(&exchange, vec![insufficient], 1.0, 1.0, 17);
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        assert_eq!(
            // SAFETY: quiescent fixture exchange on this thread; no phase,
            // writer, or snapshot/restore in flight (witness: the enclosing
            // test owns the exchange and spawns no phase).
            unsafe { peak_for_test(&exchange, 0, 0, 0) },
            0.0,
            "99 local community profiles plus any hospital evidence never qualifies"
        );
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 1, 0, 0) }, 0.0);

        // One more region-0 community profile (empty mask) reaches the
        // threshold: 99 of the 100 local profiles carry the bit.
        synchronize(
            &exchange,
            vec![vec![ProfileObservation {
                region: 0,
                bacteria: 0,
                hospital: false,
                mask: 0,
            }]],
            1.0,
            1.0,
            29,
        );
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 0, 0, 0) }, 0.99);
        assert_eq!(
            // SAFETY: quiescent fixture exchange on this thread; no phase,
            // writer, or snapshot/restore in flight (witness: the enclosing
            // test owns the exchange and spawns no phase).
            unsafe { peak_for_test(&exchange, 1, 0, 0) },
            0.0,
            "official `64d921a`: evidence from another region is not pooled to meet the threshold"
        );

        // Region 1 reaches its own threshold: its one empty profile plus
        // 100 carrying profiles give an exact 100/101 prevalence.
        let region_one = (0..100)
            .map(|_| ProfileObservation {
                region: 1,
                bacteria: 0,
                hospital: false,
                mask: 1,
            })
            .collect::<Vec<_>>();
        synchronize(&exchange, vec![region_one], 1.0, 1.0, 37);
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        assert_eq!(
            // SAFETY: quiescent fixture exchange on this thread; no phase,
            // writer, or snapshot/restore in flight (witness: the enclosing
            // test owns the exchange and spawns no phase).
            unsafe { peak_for_test(&exchange, 0, 0, 0) },
            0.99,
            "region 0's recorded peak is upward-only and unaffected"
        );
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 1, 0, 0) }, 100.0 / 101.0);
    }

    // Official `64d921a` isolation law: prevalence in one
    // region/bacterium/mechanism cell raises only that cell; every other
    // region, bacterium, and mechanism cell is untouched.
    #[test]
    fn ratchet_peak_isolates_region_bacterium_and_mechanism_cells() {
        let exchange = Arc::new(ProfileReservoirExchange::new(1, 2));
        let observations = (0..100)
            .map(|record| ProfileObservation {
                region: 3,
                bacteria: 1,
                hospital: false,
                mask: if record < 40 { 0b0101 } else { 0b0001 },
            })
            .collect::<Vec<_>>();
        synchronize(&exchange, vec![observations], 0.0, 0.0, 11);
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 3, 1, 0) }, 1.0);
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 3, 1, 2) }, 0.4);
        // Regional isolation: an otherwise identical region is unaffected.
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 0, 1, 0) }, 0.0);
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 6, 1, 0) }, 0.0);
        // Bacterium and mechanism isolation: no cross-cell contamination.
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 3, 0, 0) }, 0.0);
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 3, 1, 1) }, 0.0);
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 3, 1, 3) }, 0.0);
    }

    // Official `64d921a` monotonic memory: initialization begins at 0.0, a
    // later lower or empty observation cannot reduce the retained peak, and
    // a later higher observation raises it exactly.
    #[test]
    fn ratchet_peak_memory_is_upward_only() {
        let exchange = Arc::new(ProfileReservoirExchange::new(1, 1));
        assert_eq!(
            // SAFETY: quiescent fixture exchange on this thread; no phase,
            // writer, or snapshot/restore in flight (witness: the enclosing
            // test owns the exchange and spawns no phase).
            unsafe { peak_for_test(&exchange, 0, 0, 0) },
            0.0,
            "official initialization value is 0.0"
        );
        let publish = |carriers: usize| -> Vec<ProfileObservation> {
            (0..100)
                .map(|record| ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: false,
                    mask: u64::from(record < carriers),
                })
                .collect()
        };
        synchronize(&exchange, vec![publish(80)], 0.0, 0.0, 11);
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 0, 0, 0) }, 0.80);
        // A later lower observation cannot reduce the peak.
        synchronize(&exchange, vec![publish(20)], 0.0, 0.0, 29);
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 0, 0, 0) }, 0.80);
        // A later empty observation cannot reduce the peak either.
        synchronize(&exchange, vec![publish(0)], 0.0, 0.0, 47);
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 0, 0, 0) }, 0.80);
        // A later higher observation raises it exactly.
        synchronize(&exchange, vec![publish(95)], 0.0, 0.0, 73);
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 0, 0, 0) }, 0.95);
    }

    // Check that snapshots round-trip exactly, fingerprints are deterministic
    // and an invalid restore changes no state.
    // Every boundary call below sits behind an explicit `unsafe` block:
    // this test thread is the only thread touching the fixture exchange
    // (construction completed, no runtime exists), which is a proven
    // globally quiescent point.
    #[test]
    fn regional_ratchet_state_round_trips_exactly() {
        let exchange = Arc::new(ProfileReservoirExchange::new(1, 2));
        // SAFETY: construction completed on this thread; no exchange phase,
        // reader, writer, or boundary call exists anywhere.
        let empty_fingerprint = unsafe { exchange.regional_ratchet_fingerprint() };
        // SAFETY: same quiescent-witness contract.
        assert_eq!(
            unsafe { exchange.regional_ratchet_fingerprint() },
            empty_fingerprint,
            "the fingerprint is deterministic over identical state"
        );
        let observations = (0..100)
            .map(|record| ProfileObservation {
                region: 2,
                bacteria: 1,
                hospital: false,
                mask: u64::from(record < 25) << 3,
            })
            .collect::<Vec<_>>();
        synchronize(&exchange, vec![observations], 0.0, 0.0, 11);
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        // SAFETY: the merge/update completed on this thread; no phase or
        // reader is in flight.
        let fingerprint = unsafe { exchange.regional_ratchet_fingerprint() };
        assert_ne!(
            fingerprint, empty_fingerprint,
            "the fingerprint observes the regional peak"
        );
        // SAFETY: same quiescent-witness contract.
        let snapshot = unsafe { exchange.regional_ratchet_snapshot() };
        // Restoring over a mutated state reproduces the exact snapshot
        // (mutation confined to active-mechanism cells; padding stays zero).
        let active_mechanisms = crate::simulation::population::ResistanceMechanism::all().len();
        let mut mutated = snapshot.clone();
        for (index, cell) in mutated.iter_mut().enumerate() {
            if index % 64 < active_mechanisms {
                *cell = 1.0;
            }
        }
        // SAFETY: exclusive quiescent access on this thread.
        unsafe { exchange.restore_regional_ratchet_snapshot(&mutated) };
        // SAFETY: same quiescent-witness contract.
        assert_ne!(
            unsafe { exchange.regional_ratchet_fingerprint() },
            fingerprint
        );
        // SAFETY: exclusive quiescent access on this thread.
        unsafe { exchange.restore_regional_ratchet_snapshot(&snapshot) };
        // SAFETY: same quiescent-witness contract.
        assert_eq!(
            unsafe { exchange.regional_ratchet_fingerprint() },
            fingerprint,
            "a valid restore is bit-exact"
        );
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 2, 1, 3) }, 0.25);
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 0, 1, 3) }, 0.0);
        // Reject a snapshot of the wrong length.
        let short = snapshot[..snapshot.len() - 1].to_vec();
        assert!(std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            // SAFETY: exclusive quiescent access on this thread.
            unsafe { exchange.restore_regional_ratchet_snapshot(&short) }
        }))
        .is_err());
        // SAFETY: same quiescent-witness contract.
        assert_eq!(
            unsafe { exchange.regional_ratchet_fingerprint() },
            fingerprint
        );
        // An invalid value LATE in an otherwise valid snapshot must not
        // partially mutate: NaN, greater than one, and negative in the
        // last cells, each rejected with the complete pre-call state and
        // fingerprint unchanged.
        for invalid in [f64::NAN, 1.5, -0.25] {
            let mut late_invalid = snapshot.clone();
            let last = late_invalid.len() - 1;
            late_invalid[last] = invalid;
            assert!(
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    // SAFETY: exclusive quiescent access on this thread.
                    unsafe { exchange.restore_regional_ratchet_snapshot(&late_invalid) }
                }))
                .is_err(),
                "a late invalid value ({invalid}) must be rejected"
            );
            // SAFETY: same quiescent-witness contract.
            assert_eq!(
                unsafe { exchange.regional_ratchet_fingerprint() },
                fingerprint,
                "rejection is all-or-nothing: state and fingerprint are unchanged after {invalid}"
            );
            // SAFETY: quiescent fixture exchange on this thread; no phase,
            // writer, or snapshot/restore in flight (witness: the enclosing
            // test owns the exchange and spawns no phase).
            assert_eq!(unsafe { peak_for_test(&exchange, 2, 1, 3) }, 0.25);
        }
        // A nonzero value in an inactive
        // padding slot (mechanism index >= the active roster) is in-domain
        // [0, 1] but unreachable by ordinary science — it must be rejected
        // with the complete pre-call state and fingerprint unchanged.
        let mut padding_invalid = snapshot.clone();
        let padding_index = (1 * 64) + 63;
        padding_invalid[padding_index] = 0.25;
        assert!(
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                // SAFETY: exclusive quiescent access on this thread.
                unsafe { exchange.restore_regional_ratchet_snapshot(&padding_invalid) }
            }))
            .is_err(),
            "a nonzero inactive padding cell must be rejected"
        );
        // SAFETY: same quiescent-witness contract.
        assert_eq!(
            unsafe { exchange.regional_ratchet_fingerprint() },
            fingerprint,
            "padding rejection is all-or-nothing"
        );
        // SAFETY: quiescent fixture exchange on this thread; no phase,
        // writer, or snapshot/restore in flight (witness: the enclosing
        // test owns the exchange and spawns no phase).
        assert_eq!(unsafe { peak_for_test(&exchange, 2, 1, 3) }, 0.25);
        // In a padding slot, `-0.0` is numerically
        // equal to zero but is not the canonical positive-zero bit pattern —
        // it must be rejected with the complete pre-call state and
        // fingerprint unchanged.
        let mut signed_zero = snapshot.clone();
        signed_zero[padding_index] = -0.0;
        assert!(
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                // SAFETY: exclusive quiescent access on this thread.
                unsafe { exchange.restore_regional_ratchet_snapshot(&signed_zero) }
            }))
            .is_err(),
            "a -0.0 inactive padding cell must be rejected as noncanonical"
        );
        // SAFETY: same quiescent-witness contract.
        assert_eq!(
            unsafe { exchange.regional_ratchet_fingerprint() },
            fingerprint,
            "signed-zero rejection is all-or-nothing"
        );
        // SAFETY: exclusive quiescent access on this thread.
        unsafe { exchange.restore_regional_ratchet_snapshot(&snapshot) };
        // SAFETY: same quiescent-witness contract.
        assert_eq!(
            unsafe { exchange.regional_ratchet_fingerprint() },
            fingerprint,
            "a valid restore after the rejections remains bit-exact"
        );
    }

    #[test]
    fn fixed_stride_uniform_sampling_matches_published_rows() {
        let workers = 3usize;
        let bacteria_count = 4usize;
        let observations = (0..workers)
            .map(|worker| {
                (0..1_500usize)
                    .map(|record| ProfileObservation {
                        region: ((record + worker) % PROFILE_RESERVOIR_REGION_COUNT) as u8,
                        bacteria: ((record * 3 + worker) % bacteria_count) as u8,
                        hospital: (record + worker) % 5 == 0,
                        mask: if record % 7 == 0 {
                            0
                        } else {
                            1u64 << ((record + worker * 11) % 48)
                        },
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let exchange = Arc::new(ProfileReservoirExchange::new_with_resistance_masks(
            workers,
            vec![0.0; bacteria_count],
            Vec::new(),
            LocalPersistenceParams::DISABLED,
        ));
        synchronize(&exchange, observations, 0.0, 0.0, 0xA17E_5EED);

        for region in 0..PROFILE_RESERVOIR_REGION_COUNT {
            for bacteria in 0..bacteria_count {
                for hospital in [false, true] {
                    for draw in 0..4_096u64 {
                        let draw = splitmix64(
                            draw ^ (region as u64).rotate_left(11)
                                ^ (bacteria as u64).rotate_left(29)
                                ^ u64::from(hospital).rotate_left(47),
                        );
                        let slot = slot_index(region, bacteria, hospital, bacteria_count);
                        let fallback = slot_index(region, bacteria, !hospital, bacteria_count);
                        let expected = exchange
                            .masks
                            .sample(slot, draw)
                            .or_else(|| exchange.masks.sample(fallback, draw.rotate_left(29)));
                        assert_eq!(
                            exchange.sample_profile(region, bacteria, hospital, draw),
                            expected
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn enriched_resistant_sampling_is_uniform_across_profile_popcounts() {
        // Profiles with very different mechanism counts must be sampled uniformly:
        // the retired hospital concentration weighting favoured high-popcount profiles.
        let exchange = Arc::new(ProfileReservoirExchange::new_with_enrichment(1, vec![0.0]));
        synchronize(
            &exchange,
            vec![vec![
                ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: true,
                    mask: 1,
                },
                ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: true,
                    mask: (1u64 << 20) - 1,
                },
            ]],
            0.0,
            0.0,
            13,
        );
        let trials = 100_000u64;
        let low_popcount = (0..trials)
            .filter(|&draw| {
                exchange
                    .sample_profile_hospital_enriched(0, 0, splitmix64(draw ^ 0x1234_5678))
                    .expect("enriched slot should sample")
                    == 1
            })
            .count();
        let observed = low_popcount as f64 / trials as f64;
        assert!(
            (observed - 0.5).abs() < 0.01,
            "resistant sampling must be uniform across popcounts, observed {observed}"
        );
    }

    #[test]
    fn enriched_pruning_reduction_matches_the_original_rejection_sampling_law() {
        let probability = resistant_selection_probability(2, 0.5, 1.0);
        // Upstream `775ab76` rejection sampling (DR-09): R / (R + q * S) with
        // R = 1, S = 2, q = 0.5 gives exactly 1/2. The superseded
        // independent-pruning law gave 7/12 (K ~ Binomial(2, 0.5)).
        assert_eq!(probability.to_bits(), 0.5f64.to_bits());
        assert!((probability - 7.0 / 12.0).abs() > 0.08);
        // Edge cases follow the original: no resistant profile -> 0; no
        // susceptible profile or q = 0 (100% rejection) -> 1; q = 1 -> R/(R+S).
        assert_eq!(resistant_selection_probability(5, 0.25, 0.0), 0.0);
        assert_eq!(resistant_selection_probability(0, 0.25, 3.0), 1.0);
        assert_eq!(resistant_selection_probability(5, 0.0, 3.0), 1.0);
        assert_eq!(
            resistant_selection_probability(5, 1.0, 3.0).to_bits(),
            (3.0f64 / 8.0).to_bits()
        );
        assert_eq!(
            resistant_selection_probability(100, 0.25, 10.0).to_bits(),
            (10.0f64 / (10.0 + 25.0)).to_bits()
        );

        let exchange = Arc::new(ProfileReservoirExchange::new_with_enrichment(2, vec![50.0]));
        synchronize(
            &exchange,
            vec![
                vec![
                    ProfileObservation {
                        region: 0,
                        bacteria: 0,
                        hospital: true,
                        mask: 0,
                    },
                    ProfileObservation {
                        region: 0,
                        bacteria: 0,
                        hospital: true,
                        mask: 1,
                    },
                ],
                vec![ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: true,
                    mask: 0,
                }],
            ],
            0.0,
            0.0,
            71,
        );
        let trials = 200_000u64;
        let resistant = (0..trials)
            .filter(|&draw| {
                exchange
                    .sample_profile_hospital_enriched(0, 0, splitmix64(draw ^ 0xABCDEF))
                    .expect("enriched slot should sample")
                    != 0
            })
            .count();
        let observed = resistant as f64 / trials as f64;
        assert!((observed - probability).abs() < 0.005);
    }

    #[test]
    fn resistance_prevalence_cache_matches_published_profile_masks() {
        let exchange = Arc::new(ProfileReservoirExchange::new_with_resistance_masks(
            1,
            vec![0.0, 0.0],
            vec![0b0011, 0b0100, 0, 0b1000, 0b0010, 0b1111],
            LocalPersistenceParams::DISABLED,
        ));
        synchronize(
            &exchange,
            vec![vec![
                ProfileObservation {
                    region: 3,
                    bacteria: 0,
                    hospital: false,
                    mask: 0,
                },
                ProfileObservation {
                    region: 3,
                    bacteria: 0,
                    hospital: false,
                    mask: 0b0001,
                },
                ProfileObservation {
                    region: 3,
                    bacteria: 0,
                    hospital: false,
                    mask: 0b0100,
                },
            ]],
            0.0,
            0.0,
            91,
        );
        assert!((exchange.resistance_prevalence(3, 0, false, 0) - 1.0 / 3.0).abs() < 1e-15);
        assert!((exchange.resistance_prevalence(3, 0, false, 1) - 1.0 / 3.0).abs() < 1e-15);
        assert_eq!(exchange.resistance_prevalence(3, 0, false, 2), 0.0);
        assert_eq!(exchange.resistance_prevalence(3, 1, false, 0), 0.0);
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_empiric_max_resistance_prevalences`).
        unsafe {
            exchange.update_empiric_max_resistance_prevalences();
        }
        assert!(
            (exchange.empiric_max_resistance_prevalence(3, false, 0) - 1.0 / 3.0).abs() < 1e-15
        );
    }

    #[test]
    fn fused_resistance_counts_match_independent_per_drug_scans() {
        let bacteria_count = 3usize;
        let drug_count = 31usize;
        let applicable = (0..bacteria_count * drug_count)
            .map(|pair| splitmix64(0xD1B5_4A32_D192_ED03 ^ pair as u64) & ((1u64 << 48) - 1))
            .collect::<Vec<_>>();
        let inverted = invert_applicable_mechanism_masks(bacteria_count, drug_count, &applicable);
        assert_eq!(inverted.len(), bacteria_count * 64);

        let mut masks = (0..1_000u64)
            .map(|record| splitmix64(0x94D0_49BB_1331_11EB ^ record) & ((1u64 << 48) - 1))
            .collect::<Vec<_>>();
        masks[0] = 0;
        for bacteria in 0..bacteria_count {
            let mut slot = GlobalReservoirSlot::default();
            let mut counts = [0u16; 64];
            slot.rebuild_sampling_metadata_with_resistance(
                &masks,
                &inverted[bacteria * 64..(bacteria + 1) * 64],
                &mut counts[..drug_count],
            );
            for drug in 0..drug_count {
                let expected = masks
                    .iter()
                    .filter(|&&mask| mask & applicable[bacteria * drug_count + drug] != 0)
                    .count();
                assert_eq!(usize::from(counts[drug]), expected);
            }
        }

        assert!(invert_applicable_mechanism_masks(1, 65, &[0; 65]).is_empty());
    }

    // Retention tests for the original model's selection rule.

    /// Drives the production `blend_from_global_fresh` on one slot with an
    /// optional single-worker fresh row, without exchange threads. The
    /// fresh row is prepared through the same scratch preparation and
    /// formed into the globally merged fresh reservoir exactly as
    /// `gather_global_fresh` does for a single dense-published worker. The
    /// slot index matches `prepared_fresh`'s stratum for
    /// (region 2, bacteria 0, hospital).
    fn blend_direct(
        masks: &mut [u64],
        count: &mut usize,
        retention: f64,
        seed: u64,
        fresh: Option<WorkerProfileScratch>,
        hospital: bool,
        workspace: &mut Vec<PriorityProfile>,
    ) -> RetentionReport {
        let mut slot = GlobalReservoirSlot::default();
        let slot_idx = slot_index(2, 0, hospital, 1);
        workspace.clear();
        if let Some(worker) = fresh {
            workspace.extend_from_slice(&worker.slots[slot_idx].profiles);
        }
        retain_highest_priorities(workspace, MAX_PROFILES_PER_RESERVOIR_SLOT);
        slot.blend_from_global_fresh(masks, count, workspace, retention, seed, slot_idx)
    }

    fn prepared_fresh(observations: &[u64], seed: u64, hospital: bool) -> WorkerProfileScratch {
        let mut worker = WorkerProfileScratch::new(1);
        worker.prepare(
            0,
            observations.iter().map(|&mask| ProfileObservation {
                region: 2,
                bacteria: 0,
                hospital,
                mask,
            }),
            seed,
        );
        worker
    }

    #[test]
    fn retention_keep_count_uses_official_stochastic_rounding() {
        // Official `13e99a3`: K = floor(n*r) + Bernoulli(frac(n*r)). An
        // always-floor or always-ceil mutation must fail these witnesses.
        for n in [1usize, 2, 999, 1000] {
            let expected = n as f64 * 0.999;
            let floor = expected.floor() as usize;
            let ceil = floor + 1;
            let trials = 8_192u64;
            let mut count_floor = 0u64;
            let mut sum = 0u64;
            for trial in 0..trials {
                let seed = 0xA17E_5EED ^ trial.wrapping_mul(0x9E37_79B9_7F4A_7C15);
                let k = retention_keep_count(n, 0.999, seed, 41);
                assert!(
                    k == floor || (ceil <= n && k == ceil),
                    "n={n} produced out-of-law keep count {k}"
                );
                sum += k as u64;
                count_floor += u64::from(k == floor);
            }
            let mean = sum as f64 / trials as f64;
            let p_ceil = expected - floor as f64;
            let sigma = (p_ceil * (1.0 - p_ceil) / trials as f64).sqrt();
            assert!(
                (mean - expected).abs() <= (4.0 * sigma).max(0.002),
                "n={n}: mean keep {mean} diverges from official {expected}"
            );
            if p_ceil > 0.0 && ceil <= n {
                assert!(
                    count_floor > 0,
                    "n={n}: the floor outcome (K={floor}) never occurred"
                );
                assert!(
                    count_floor < trials,
                    "n={n}: the ceil outcome (K={ceil}) never occurred"
                );
            }
        }
    }

    #[test]
    fn retention_selects_uniform_subset_and_preserves_multiplicity() {
        // n = 10, r = 0.5 is an exact-integer case: always five survivors.
        // Marginal survival must approach 1/2 and pair co-survival
        // 5*4/(10*9) = 2/9, proving a uniform without-replacement subset
        // rather than a positional prefix.
        let trials = 4_096u64;
        let mut workspace = Vec::new();
        let mut survival = [0u64; 10];
        let mut pair_survival = [[0u64; 10]; 10];
        for trial in 0..trials {
            let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
            masks[..10].copy_from_slice(&(0u64..10).collect::<Vec<_>>());
            let mut count = 10usize;
            let seed = 0xBEEF_0001 ^ trial.wrapping_mul(0xD1B5_4A32_D192_ED03);
            let report = blend_direct(
                &mut masks,
                &mut count,
                0.5,
                seed,
                None,
                false,
                &mut workspace,
            );
            assert_eq!(count, 5);
            assert_eq!(
                report,
                RetentionReport {
                    old_len: 10,
                    kept: 5,
                    deletions: 5,
                }
            );
            for (i, &left) in masks[..count].iter().enumerate() {
                survival[left as usize] += 1;
                for &right in &masks[..count][i + 1..] {
                    let (low, high) = if left < right {
                        (left as usize, right as usize)
                    } else {
                        (right as usize, left as usize)
                    };
                    pair_survival[low][high] += 1;
                }
            }
        }
        let marginal_sigma = (0.25f64 / trials as f64).sqrt();
        for (position, &hits) in survival.iter().enumerate() {
            let marginal = hits as f64 / trials as f64;
            assert!(
                (marginal - 0.5).abs() <= 4.0 * marginal_sigma,
                "position {position} survives at rate {marginal}, not the uniform 0.5"
            );
        }
        let pair_expected = 2.0f64 / 9.0;
        let pair_sigma = (pair_expected * (1.0 - pair_expected) / trials as f64).sqrt();
        for left in 0..10 {
            for right in left + 1..10 {
                let rate = pair_survival[left][right] as f64 / trials as f64;
                assert!(
                    (rate - pair_expected).abs() <= 4.0 * pair_sigma,
                    "pair ({left},{right}) co-survives at {rate}, not the uniform {pair_expected}"
                );
            }
        }
        // Duplicate masks are independent records with independent
        // multiplicity, never deduplicated by retention.
        let mut dupes = vec![7u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
        let mut count = 10usize;
        blend_direct(
            &mut dupes,
            &mut count,
            0.5,
            0x1234_5678,
            None,
            false,
            &mut workspace,
        );
        assert_eq!(count, 5);
        assert!(
            dupes[..count].iter().all(|&mask| mask == 7),
            "duplicate-mask records must keep independent multiplicity through retention"
        );
    }

    #[test]
    fn retention_has_no_frozen_prefix_and_fresh_survives_beyond_one_day() {
        // 1000 identifiable old records, 693 turnover days at the configured
        // 0.999 with one identifiable fresh candidate per day. The old
        // prefix-truncation/one-day-fresh implementation must fail every
        // oracle below.
        let replicates = 32u64;
        let days = 693u64;
        // Per initial identity: in how many replicates it is present at the
        // end (survival witness) and in how many it is absent (removal
        // witness). Uniform retention gives every position both outcomes.
        let mut present_in_replicate = [0u32; 1_000];
        let mut absent_in_replicate = [0u32; 1_000];
        let mut fresh_survived_beyond_one_day = false;
        let mut workspace = Vec::new();
        for replicate in 0..replicates {
            let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
            masks[..1_000].copy_from_slice(&(1u64..=1_000).collect::<Vec<_>>());
            let mut count = 1_000usize;
            for day in 0..days {
                let fresh_identity = 1_000_000 + replicate * 10_000 + day;
                let fresh =
                    prepared_fresh(&[fresh_identity], day ^ replicate.rotate_left(17), false);
                let seed = 0xF00D_0000
                    ^ replicate.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ day.wrapping_mul(0xD1B5_4A32_D192_ED03);
                blend_direct(
                    &mut masks,
                    &mut count,
                    0.999,
                    seed,
                    Some(fresh),
                    false,
                    &mut workspace,
                );
                assert_eq!(count, 1_000);
            }
            for (position, identity) in (1u64..=1_000).enumerate() {
                if masks[..count].contains(&identity) {
                    present_in_replicate[position] += 1;
                } else {
                    absent_in_replicate[position] += 1;
                }
            }
            for day in 0..days - 1 {
                if masks[..count].contains(&(1_000_000 + replicate * 10_000 + day)) {
                    fresh_survived_beyond_one_day = true;
                }
            }
        }
        for position in 0..1_000 {
            assert!(
                absent_in_replicate[position] >= 1,
                "initial identity {} must be absent in at least one replicate",
                position + 1
            );
            assert!(
                present_in_replicate[position] >= 1,
                "initial identity {} must survive in at least one replicate",
                position + 1
            );
        }
        assert!(
            fresh_survived_beyond_one_day,
            "a fresh record must be able to survive beyond one turnover day"
        );
    }

    #[test]
    fn retention_half_life_matches_official_shape() {
        // 64 deterministic replicates of 693 daily turnovers at r = 0.999
        // with no fresh input: the official ~500-day half-life puts the mean
        // old identity count near 500; the floor law collapses to 307.
        let mut total = 0u64;
        let mut workspace = Vec::new();
        for replicate in 0..64u64 {
            let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
            masks[..1_000].copy_from_slice(&(1u64..=1_000).collect::<Vec<_>>());
            let mut count = 1_000usize;
            for day in 0..693u64 {
                let seed = 0xCAFE_0000
                    ^ replicate.wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ day.wrapping_mul(0x1656_67B1_9E37_79F9);
                blend_direct(
                    &mut masks,
                    &mut count,
                    0.999,
                    seed,
                    None,
                    false,
                    &mut workspace,
                );
            }
            total += count as u64;
        }
        let mean = total as f64 / 64.0;
        assert!(
            (485.0..=515.0).contains(&mean),
            "mean old identity count {mean} is outside the official 485..=515 half-life band"
        );
    }

    #[test]
    fn retention_zero_and_one_boundaries_are_exact() {
        let mut workspace = Vec::new();
        // r = 0 clears every old record.
        let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
        masks[..10].copy_from_slice(&(1u64..=10).collect::<Vec<_>>());
        let mut count = 10usize;
        let report = blend_direct(
            &mut masks,
            &mut count,
            0.0,
            0x77,
            None,
            false,
            &mut workspace,
        );
        assert_eq!(count, 0);
        assert_eq!(report.deletions, 10);
        // r = 1 keeps every old record; fresh fill only tops up the cap.
        let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
        masks[..5].copy_from_slice(&(21u64..=25).collect::<Vec<_>>());
        let mut count = 5usize;
        let fresh = prepared_fresh(&[101, 102, 103], 9, false);
        let report = blend_direct(
            &mut masks,
            &mut count,
            1.0,
            0x88,
            Some(fresh),
            false,
            &mut workspace,
        );
        assert_eq!(report.deletions, 0);
        assert_eq!(count, 8);
        for identity in 21u64..=25 {
            assert!(masks[..count].contains(&identity));
        }
    }

    #[test]
    fn retention_restores_no_resistant_survivor() {
        // Official `13e99a3` never pins a resistant survivor. An old
        // resistant record at r = 0 must vanish from both actual strata,
        // while susceptible fresh input must publish with exact multiplicity
        // and content.
        let mut workspace = Vec::new();
        for hospital in [false, true] {
            let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
            masks[0] = 1u64 << 5;
            let mut count = 1usize;
            let report = blend_direct(
                &mut masks,
                &mut count,
                0.0,
                0x5150 ^ u64::from(hospital),
                None,
                hospital,
                &mut workspace,
            );
            assert_eq!(
                count, 0,
                "hospital={hospital}: resistant old record restored"
            );
            assert_eq!(report.deletions, 1);

            let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
            masks[0] = 1u64 << 5;
            let mut count = 1usize;
            let susceptible_fresh = prepared_fresh(&[0, 0, 0], 5, hospital);
            blend_direct(
                &mut masks,
                &mut count,
                0.0,
                0x6A00 ^ u64::from(hospital),
                Some(susceptible_fresh),
                hospital,
                &mut workspace,
            );
            assert_eq!(
                count, 3,
                "hospital={hospital}: exact susceptible fresh multiplicity must publish"
            );
            assert!(
                masks[..count].iter().all(|&mask| mask == 0),
                "hospital={hospital}: only the susceptible fresh records may remain"
            );
            assert!(
                !masks[..count].contains(&(1u64 << 5)),
                "hospital={hospital}: the old resistant record must not survive"
            );
            // Mutation witness: fresh prepared for the other stratum cannot
            // satisfy this stratum's positive assertion, so a community-only
            // regression of prepared_fresh would be caught immediately.
            let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
            masks[0] = 1u64 << 5;
            let mut count = 1usize;
            let wrong_stratum = prepared_fresh(&[0, 0, 0], 5, !hospital);
            blend_direct(
                &mut masks,
                &mut count,
                0.0,
                0x6B00 ^ u64::from(hospital),
                Some(wrong_stratum),
                hospital,
                &mut workspace,
            );
            assert_eq!(
                count, 0,
                "hospital={hospital}: fresh from the other stratum must not fill this slot"
            );
        }
    }

    #[test]
    fn retention_replays_and_is_partition_invariant() {
        // Identical preloaded old row, no fresh candidates: old-record
        // retention must not depend on worker partition/count or on which
        // merge owner claims the pair.
        let preload = (1u64..=200).collect::<Vec<_>>();
        let seed = 0xA11CE_0000;
        let mut retained_rows = Vec::new();
        for workers in [1usize, 2, 4] {
            let exchange = Arc::new(ProfileReservoirExchange::new(workers, 1));
            let mut initial: Vec<Vec<ProfileObservation>> =
                (0..workers).map(|_| Vec::new()).collect();
            initial[0] = preload
                .iter()
                .map(|&mask| ProfileObservation {
                    region: 2,
                    bacteria: 0,
                    hospital: false,
                    mask,
                })
                .collect();
            synchronize(&exchange, initial, 0.0, 0.0, seed);
            let blank: Vec<Vec<ProfileObservation>> = (0..workers).map(|_| Vec::new()).collect();
            synchronize(&exchange, blank, 0.5, 0.5, seed);
            let mut row = exchange.masks.row(slot_index(2, 0, false, 1)).to_vec();
            row.sort_unstable();
            retained_rows.push(row);
        }
        assert_eq!(retained_rows[0], retained_rows[1]);
        assert_eq!(retained_rows[0], retained_rows[2]);
        assert_eq!(retained_rows[0].len(), 100);
        // Replay: two independent identical runs must match exactly.
        let run_once = || {
            let exchange = Arc::new(ProfileReservoirExchange::new(2, 1));
            let mut initial: Vec<Vec<ProfileObservation>> = (0..2).map(|_| Vec::new()).collect();
            initial[0] = preload
                .iter()
                .map(|&mask| ProfileObservation {
                    region: 2,
                    bacteria: 0,
                    hospital: false,
                    mask,
                })
                .collect();
            synchronize(&exchange, initial, 0.0, 0.0, seed);
            let blank: Vec<Vec<ProfileObservation>> = (0..2).map(|_| Vec::new()).collect();
            synchronize(&exchange, blank, 0.5, 0.5, seed);
            exchange.masks.row(slot_index(2, 0, false, 1)).to_vec()
        };
        assert_eq!(
            run_once(),
            run_once(),
            "fixed-seed replay must be deterministic"
        );
    }

    #[test]
    fn retention_key_is_absolute_epoch_not_invocation_pass() {
        // Split/resume oracle: identical preloaded old row, same base seed
        // and absolute epoch (retention key), different invocation-local
        // pass/fresh-priority seed -> the exact same retained old subset.
        // Reject a key that mixes in the pass number. The fractional-rounding
        // case checks the retained count, while the multi-deletion case also
        // checks which records survive.
        let base_seed = 0xA17E_5EED_D15E_A5E5u64;
        let epoch = 25_560u64;
        let retention_key = base_seed ^ epoch.rotate_left(17);
        let slot = slot_index(2, 0, false, 1);
        for &(count, retention) in &[(999usize, 0.999f64), (200usize, 0.5f64)] {
            let preload = (1u64..=count as u64).collect::<Vec<_>>();
            let run = |fresh_seed: u64, key: u64| {
                let exchange = Arc::new(ProfileReservoirExchange::new(2, 1));
                let mut initial: Vec<Vec<ProfileObservation>> =
                    (0..2).map(|_| Vec::new()).collect();
                initial[0] = preload
                    .iter()
                    .map(|&mask| ProfileObservation {
                        region: 2,
                        bacteria: 0,
                        hospital: false,
                        mask,
                    })
                    .collect();
                // Preload with one fixed seed/key pair so every run starts
                // from the identical old row.
                synchronize(&exchange, initial, 0.0, 0.0, 0x1111);
                let blank: Vec<Vec<ProfileObservation>> = (0..2).map(|_| Vec::new()).collect();
                synchronize_keyed(
                    &exchange, blank, retention, retention, fresh_seed, key, true,
                );
                exchange.masks.row(slot).to_vec()
            };
            let monolithic = run(base_seed ^ 0xDB4F_0B91_75AE_2165, retention_key);
            let resumed = run(base_seed, retention_key);
            assert_eq!(
                monolithic, resumed,
                "n={count} r={retention}: invocation-local pass/fresh-priority seed \
                 changed old-record retention"
            );
            assert_eq!(
                monolithic.len(),
                retention_keep_count(count, retention, retention_key, slot),
                "n={count} r={retention}: the exchange path must use the keyed keep count"
            );
            // Mutation witness: a pass-mixed retention key must change the
            // retained subset for this oracle to mean anything.
            let pass_mixed = run(
                base_seed ^ 0xDB4F_0B91_75AE_2165,
                retention_key ^ 0xDB4F_0B91_75AE_2165,
            );
            assert_ne!(
                monolithic, pass_mixed,
                "n={count} r={retention}: the oracle cannot detect a pass-mixed retention key"
            );
        }
    }

    #[test]
    fn retention_static_and_dynamic_merge_ownership_match() {
        // Identical preloaded old row, no fresh candidates, common
        // absolute-epoch retention key, fixed seed: static and dynamic pair
        // ownership must produce the exact same retained old subset under
        // several worker-count shapes, and no claiming worker can change the
        // result. This guarantee excludes replenishment, where fresh priorities
        // can depend on the worker assignment.
        let preload = (1u64..=300).collect::<Vec<_>>();
        let seed = 0xAB5E_0000u64;
        let mut retained_rows = Vec::new();
        for workers in [1usize, 2, 4] {
            for dynamic_merge in [false, true] {
                let exchange = Arc::new(ProfileReservoirExchange::new(workers, 1));
                let mut initial: Vec<Vec<ProfileObservation>> =
                    (0..workers).map(|_| Vec::new()).collect();
                initial[0] = preload
                    .iter()
                    .map(|&mask| ProfileObservation {
                        region: 2,
                        bacteria: 0,
                        hospital: false,
                        mask,
                    })
                    .collect();
                synchronize(&exchange, initial, 0.0, 0.0, seed);
                let blank: Vec<Vec<ProfileObservation>> =
                    (0..workers).map(|_| Vec::new()).collect();
                synchronize_keyed(&exchange, blank, 0.5, 0.5, seed, seed, dynamic_merge);
                let mut row = exchange.masks.row(slot_index(2, 0, false, 1)).to_vec();
                row.sort_unstable();
                retained_rows.push(row);
            }
        }
        for row in &retained_rows[1..] {
            assert_eq!(
                &retained_rows[0], row,
                "merge ownership mode or worker partition changed old-record retention"
            );
        }
        assert_eq!(retained_rows[0].len(), 150);
    }

    #[test]
    fn direct_collective_seed_mismatch_fails_closed_without_stranding() {
        // Differing participant phase records must fail the direct
        // collective in every build mode, with every worker escaping the
        // publication barrier before the first panic and both expected
        // failures reported through a standard channel with receive deadlines.
        let exchange = Arc::new(ProfileReservoirExchange::new(2, 1));
        let (tx, rx) = std::sync::mpsc::channel();
        let phases = [
            ProfileExchangePhase {
                fresh_seed: 0x1111,
                retention_key: 0x2222,
            },
            // Same fresh seed, differing retention key: validating only the
            // fresh half would silently pass.
            ProfileExchangePhase {
                fresh_seed: 0x1111,
                retention_key: 0x3333,
            },
        ];
        for (worker, phase) in phases.into_iter().enumerate() {
            let exchange = Arc::clone(&exchange);
            let tx = tx.clone();
            thread::spawn(move || {
                let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    // SAFETY: each spawned thread is the unique logical owner
                    // of its worker slot for this exchange phase; both
                    // threads report through the deadline-bounded channel
                    // below, joining the phase before the exchange is dropped.
                    unsafe {
                        exchange.synchronize_worker(
                            worker,
                            Vec::<ProfileObservation>::new(),
                            0.5,
                            0.5,
                            phase,
                        );
                    }
                }))
                .is_err();
                let _ = tx.send(panicked);
            });
        }
        drop(tx);
        let first = rx
            .recv_timeout(std::time::Duration::from_secs(30))
            .expect("first participant must report within the deadline");
        let second = rx
            .recv_timeout(std::time::Duration::from_secs(30))
            .expect("second participant must report within the deadline");
        assert!(
            first && second,
            "every participant must fail closed on a phase-record mismatch"
        );
    }

    #[test]
    fn direct_collective_allows_distinct_sequential_phase_seeds() {
        // Seeds may differ between successive phases on one exchange. Reject
        // a mismatch only within a single phase.
        let exchange = Arc::new(ProfileReservoirExchange::new(2, 1));
        for seed in [0x1111u64, 0x2222, 0x3333] {
            synchronize(
                &exchange,
                vec![
                    Vec::<ProfileObservation>::new(),
                    Vec::<ProfileObservation>::new(),
                ],
                0.5,
                0.5,
                seed,
            );
        }
    }

    /// The coverage census must
    /// classify community versus hospital by the authoritative
    /// `slot_index(region, bacteria, hospital) =
    /// ((region * 2 + hospital) * bacteria_count) + bacteria` layout, not
    /// by slot parity. With two bacteria this fixture populates slots whose
    /// parity disagrees with their stratum, so a `slot % 2` implementation
    /// miscounts both strata and fails the assertions below.
    #[test]
    fn coverage_census_classifies_strata_by_slot_layout() {
        let exchange = Arc::new(ProfileReservoirExchange::new(1, 2));
        let observations = vec![vec![
            // Region 0, bacterium 0, community: slot 0 (even; parity agrees).
            ProfileObservation {
                region: 0,
                bacteria: 0,
                hospital: false,
                mask: 0b1,
            },
            ProfileObservation {
                region: 0,
                bacteria: 0,
                hospital: false,
                mask: 0b10,
            },
            // Region 0, bacterium 1, community: slot 1 is odd, but the
            // stratum is COMMUNITY; a parity classifier moves these three
            // records (two resistant) into the hospital totals.
            ProfileObservation {
                region: 0,
                bacteria: 1,
                hospital: false,
                mask: 0,
            },
            ProfileObservation {
                region: 0,
                bacteria: 1,
                hospital: false,
                mask: 0b100,
            },
            ProfileObservation {
                region: 0,
                bacteria: 1,
                hospital: false,
                mask: 0b1000,
            },
            // Region 0, bacterium 1, hospital: slot 3 (odd; parity agrees).
            ProfileObservation {
                region: 0,
                bacteria: 1,
                hospital: true,
                mask: 0b1_0000,
            },
            // Region 1, bacterium 0, hospital: slot 6 is even, but the
            // stratum is HOSPITAL; a parity classifier moves these two
            // records (one resistant) into the community totals.
            ProfileObservation {
                region: 1,
                bacteria: 0,
                hospital: true,
                mask: 0,
            },
            ProfileObservation {
                region: 1,
                bacteria: 0,
                hospital: true,
                mask: 0b1,
            },
        ]];
        synchronize(&exchange, observations, 1.0, 1.0, 0xCAFE);
        let census = exchange.coverage_census();
        assert_eq!(census.community_profiles, 5, "community profile total");
        assert_eq!(census.hospital_profiles, 3, "hospital profile total");
        assert_eq!(
            census.community_resistant_records, 4,
            "community resistant records"
        );
        assert_eq!(
            census.hospital_resistant_records, 2,
            "hospital resistant records"
        );
    }

    // ------------------------------------------------------------------
    // Local persistence archive and bounded pseudo-reservoir.
    // Official authority: `13e99a3f3d0f352b0ce3c3f0845f3c4eef3d56ce`
    // (simulation.rs blob `312e198e6ccc3841f891260d24e0075526db82b6`,
    // rules/mod.rs blob `589fb830884a687d7c830784b909b4eff4c392b0`,
    // config.rs blob `4d37e9f1959a55ade2bf7785a30c9ef775321cfe`;
    // source-introducing commits `daf5acb97968` and `b3d31439bf89`).
    // ------------------------------------------------------------------

    const FORCED_PERSISTENCE: LocalPersistenceParams = LocalPersistenceParams {
        enabled: true,
        virtual_profile_mass: f64::MAX,
        max_sampling_probability: 1.0,
    };

    fn persistence_exchange(
        worker_count: usize,
        bacteria_count: usize,
        params: LocalPersistenceParams,
    ) -> Arc<ProfileReservoirExchange> {
        Arc::new(ProfileReservoirExchange::new_with_resistance_masks(
            worker_count,
            vec![0.0; bacteria_count],
            Vec::new(),
            params,
        ))
    }

    fn persistence_observation(mask: u64) -> ProfileObservation {
        ProfileObservation {
            region: 0,
            bacteria: 0,
            hospital: false,
            mask,
        }
    }

    fn established_mask_of(exchange: &ProfileReservoirExchange, slot: usize) -> u64 {
        // SAFETY: the test exchange is quiescent; published archive state
        // is immutable during this read.
        unsafe { (*exchange.persistence_archive[slot].get()).established_mask }
    }

    fn candidate_row(exchange: &ProfileReservoirExchange, slot: usize) -> Vec<u64> {
        // SAFETY: same quiescent read epoch.
        unsafe {
            let row = &(*exchange.persistence_archive[slot].get()).candidates;
            row.masks[..row.len as usize].to_vec()
        }
    }

    fn persistence_gate_unit(draw: u64) -> f64 {
        unit_f64(splitmix64(draw ^ PERSISTENCE_GATE_DOMAIN))
    }

    fn draw_with_gate_unit(lo: f64, hi: f64) -> u64 {
        (0u64..65_536)
            .find(|&draw| {
                let unit = persistence_gate_unit(draw);
                unit >= lo && unit < hi
            })
            .expect("a gate draw in the requested band must exist")
    }

    /// Gate table bound to the exact source law `min(v / (n + v), cap)`
    /// (simulation.rs `local_persistence_sampling_probability`) and the
    /// official defaults (config.rs: enabled 1.0, mass 10.0, cap 0.10).
    #[test]
    fn local_persistence_gate_matches_official_source_table() {
        assert_eq!(
            LocalPersistenceParams::OFFICIAL_DEFAULT,
            LocalPersistenceParams {
                enabled: true,
                virtual_profile_mass: 10.0,
                max_sampling_probability: 0.10,
            },
            "official defaults: enabled=true, virtual mass 10.0, cap 0.10"
        );
        let exchange = persistence_exchange(1, 1, LocalPersistenceParams::OFFICIAL_DEFAULT);
        assert_eq!(exchange.local_persistence_sampling_probability(0), 0.10);
        assert_eq!(exchange.local_persistence_sampling_probability(90), 0.10);
        assert!(
            (exchange.local_persistence_sampling_probability(100) - 10.0 / 110.0).abs() < 1e-12
        );
        assert!(
            (exchange.local_persistence_sampling_probability(1000) - 10.0 / 1010.0).abs() < 1e-12
        );
        let disabled = persistence_exchange(1, 1, LocalPersistenceParams::DISABLED);
        assert_eq!(disabled.local_persistence_sampling_probability(0), 0.0);
        assert_eq!(disabled.local_persistence_sampling_probability(1000), 0.0);
        let zero_mass = persistence_exchange(
            1,
            1,
            LocalPersistenceParams {
                enabled: true,
                virtual_profile_mass: 0.0,
                max_sampling_probability: 0.5,
            },
        );
        assert_eq!(zero_mass.local_persistence_sampling_probability(0), 0.0);
        let zero_cap = persistence_exchange(
            1,
            1,
            LocalPersistenceParams {
                enabled: true,
                virtual_profile_mass: 5.0,
                max_sampling_probability: 0.0,
            },
        );
        assert_eq!(zero_cap.local_persistence_sampling_probability(0), 0.0);
    }

    /// First-complete-genotype retention: A establishes two mechanisms;
    /// later B (already-established mechanism only) and C (one established,
    /// one new) never replace A. A multi-mechanism genotype occupies one
    /// deduplicated candidate entry (mutation witness: per-mechanism
    /// repetition or re-establishment of an already-established mechanism
    /// changes the candidate row contents).
    #[test]
    fn local_persistence_first_complete_genotype_wins_and_dedups() {
        let exchange = persistence_exchange(1, 1, FORCED_PERSISTENCE);
        let slot = slot_index(0, 0, false, 1);
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0b011)]],
            1.0,
            1.0,
            0xA1,
        );
        assert_eq!(established_mask_of(&exchange, slot), 0b011);
        assert_eq!(candidate_row(&exchange, slot), vec![0b011]);
        synchronize(
            &exchange,
            vec![vec![
                persistence_observation(0b010),
                persistence_observation(0b110),
            ]],
            1.0,
            1.0,
            0xB2,
        );
        assert_eq!(
            established_mask_of(&exchange, slot),
            0b111,
            "mechanisms 0 and 1 were established by A; only mechanism 2 is newly established"
        );
        assert_eq!(
            candidate_row(&exchange, slot),
            vec![0b011, 0b110],
            "first-wins: B establishes nothing (its only mechanism was already established by A); C establishes mechanism 2; one candidate per distinct complete genotype"
        );
    }

    /// Loss/reactivation: retention removes the genotype from the active
    /// row, history keeps the complete genotype, and the real sampler
    /// reactivates exactly that genotype with typed provenance.
    #[test]
    fn local_persistence_survives_active_loss_and_reactivates() {
        let exchange = persistence_exchange(1, 1, FORCED_PERSISTENCE);
        let slot = slot_index(0, 0, false, 1);
        let archived = 0b101u64;
        synchronize(
            &exchange,
            vec![vec![persistence_observation(archived)]],
            1.0,
            1.0,
            0xC3,
        );
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0)]],
            0.0,
            0.0,
            0xC4,
        );
        assert_eq!(
            exchange.masks.row(slot),
            &[0u64],
            "active retention removed the archived genotype"
        );
        assert_eq!(established_mask_of(&exchange, slot), 0b101);
        assert_eq!(candidate_row(&exchange, slot), vec![archived]);
        let sample = exchange
            .sample_profile_typed(0, 0, false, 0xD5)
            .expect("forced gate must reactivate the archived genotype");
        assert_eq!(
            sample.mask, archived,
            "reactivation returns the complete archived genotype"
        );
        assert!(sample.from_local_persistence);
    }

    /// Ordering witness for the "archive before retention" mutation: a
    /// newly observed genotype that never enters the full active row must
    /// still be archived from the published fresh candidates. Archiving the
    /// post-retention active row instead would lose it.
    #[test]
    fn local_persistence_archives_fresh_candidates_not_post_retention_active_row() {
        let exchange = persistence_exchange(1, 1, FORCED_PERSISTENCE);
        let slot = slot_index(0, 0, false, 1);
        let full: Vec<ProfileObservation> = (0..MAX_PROFILES_PER_RESERVOIR_SLOT)
            .map(|_| persistence_observation(0))
            .collect();
        synchronize(&exchange, vec![full], 1.0, 1.0, 0xE6);
        assert_eq!(
            exchange.masks.row(slot).len(),
            MAX_PROFILES_PER_RESERVOIR_SLOT
        );
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0b1)]],
            1.0,
            1.0,
            0xE7,
        );
        assert!(
            !exchange.masks.row(slot).contains(&0b1),
            "the full active row never admitted the new genotype"
        );
        assert_eq!(
            established_mask_of(&exchange, slot),
            0b1,
            "archived from the globally merged fresh reservoir before retention"
        );
        assert_eq!(candidate_row(&exchange, slot), vec![0b1]);
    }

    /// Isolation across region, community/hospital, and bacterium,
    /// including a slot whose parity disagrees with its stratum.
    #[test]
    fn local_persistence_isolates_region_setting_and_bacterium_cells() {
        let exchange = persistence_exchange(1, 2, FORCED_PERSISTENCE);
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0b1)]],
            1.0,
            1.0,
            0xF1,
        );
        assert_eq!(
            candidate_row(&exchange, slot_index(0, 0, false, 2)),
            vec![0b1]
        );
        for slot in [
            slot_index(0, 0, true, 2),
            slot_index(0, 1, false, 2),
            slot_index(1, 0, false, 2),
            slot_index(3, 1, true, 2),
        ] {
            assert!(
                candidate_row(&exchange, slot).is_empty(),
                "slot {slot} must hold no history"
            );
            assert!(
                exchange.sample_local_persistence(slot, 0, 0x11).is_none(),
                "the forced gate finds no candidate outside its local stratum"
            );
        }
    }

    /// Requested-stratum/fallback forcing case (official `sample_profile`
    /// semantics): the virtual-mass denominator is the fallback-selected
    /// active count; the archive stratum stays the REQUESTED stratum.
    #[test]
    fn local_persistence_general_sampler_uses_fallback_count_and_requested_stratum() {
        let params = LocalPersistenceParams {
            enabled: true,
            virtual_profile_mass: 10.0,
            max_sampling_probability: 0.10,
        };
        let exchange = persistence_exchange(1, 1, params);
        // Epoch 1: plant community archive genotype C and hospital
        // archive genotype H.
        synchronize(
            &exchange,
            vec![vec![
                persistence_observation(0b010),
                ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: true,
                    mask: 0b100,
                },
            ]],
            1.0,
            1.0,
            0xA5,
        );
        // Epoch 2: community retention 0 with 1000 susceptible fresh
        // records leaves the community active row at exactly 1000; no
        // hospital fresh records and hospital retention 0 leave the
        // requested hospital stratum EMPTY, so the denominator must fall
        // back to the selected community count.
        let fresh: Vec<ProfileObservation> = (0..MAX_PROFILES_PER_RESERVOIR_SLOT)
            .map(|_| persistence_observation(0))
            .collect();
        synchronize(&exchange, vec![fresh], 0.0, 0.0, 0xA6);
        let hospital_slot = slot_index(0, 0, true, 1);
        assert_eq!(exchange.masks.row(hospital_slot).len(), 0);
        assert_eq!(
            exchange.masks.row(slot_index(0, 0, false, 1)).len(),
            MAX_PROFILES_PER_RESERVOIR_SLOT
        );
        let p_fallback = 10.0 / 1010.0;
        // A gate draw above p(1000) but below the cap: the correct fallback
        // denominator misses; a mutation using the empty requested stratum
        // (p = cap) would hit.
        let miss_draw = draw_with_gate_unit(p_fallback + 0.001, 0.10);
        let sample = exchange
            .sample_profile_typed(0, 0, true, miss_draw)
            .expect("the fallback active pool is nonempty");
        assert!(
            !sample.from_local_persistence,
            "denominator must be the fallback-selected active count 1000"
        );
        // A gate draw below p(1000): the archive of the REQUESTED hospital
        // stratum answers with H, never the community archive genotype C.
        let hit_draw = draw_with_gate_unit(0.0, p_fallback - 0.001);
        let sample = exchange
            .sample_profile_typed(0, 0, true, hit_draw)
            .expect("persistence hit");
        assert!(sample.from_local_persistence);
        assert_eq!(
            sample.mask, 0b100,
            "archive stratum stays the requested hospital stratum under active fallback"
        );
    }

    /// Hospital-enriched forcing case: the denominator is the
    /// pooled/selected PRE-PRUNE candidate count and the eligible archive
    /// stratum is hospital (official `sample_profile_hospital_enriched`).
    #[test]
    fn local_persistence_enriched_sampler_uses_pooled_count_and_hospital_stratum() {
        let params = LocalPersistenceParams {
            enabled: true,
            virtual_profile_mass: 10.0,
            max_sampling_probability: 0.10,
        };
        let exchange = persistence_exchange(1, 1, params);
        // Epoch 1: plant the archives (H hospital, C community); active
        // rows are immediately overwritten below.
        synchronize(
            &exchange,
            vec![vec![
                ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: true,
                    mask: 0b100,
                },
                persistence_observation(0b010),
            ]],
            0.0,
            0.0,
            0xB5,
        );
        // Epoch 2: retention 0 replaces both active rows with
        // susceptible-only records (200 hospital + 800 community), so the
        // enriched source is Pooled with pre-prune count 1000.
        let mut fresh: Vec<ProfileObservation> = (0..200)
            .map(|_| ProfileObservation {
                region: 0,
                bacteria: 0,
                hospital: true,
                mask: 0,
            })
            .collect();
        fresh.extend((0..800).map(|_| persistence_observation(0)));
        synchronize(&exchange, vec![fresh], 0.0, 0.0, 0xB6);
        let p_pooled = 10.0 / 1010.0;
        let p_hospital_only = 10.0 / 210.0;
        // Between the two: the pooled pre-prune count misses, a
        // hospital-only denominator would hit.
        let miss_draw = draw_with_gate_unit(p_pooled + 0.001, p_hospital_only - 0.001);
        let sample = exchange
            .sample_profile_hospital_enriched_typed(0, 0, miss_draw)
            .expect("the pooled active pool is nonempty");
        assert!(
            !sample.from_local_persistence,
            "denominator must be the pooled pre-prune count 1000"
        );
        let hit_draw = draw_with_gate_unit(0.0, p_pooled - 0.001);
        let sample = exchange
            .sample_profile_hospital_enriched_typed(0, 0, hit_draw)
            .expect("persistence hit");
        assert!(sample.from_local_persistence);
        assert_eq!(
            sample.mask, 0b100,
            "the eligible archive stratum for hospital-enriched sampling is hospital"
        );
    }

    /// Toggle/history: disabling sampling never erases established
    /// history; re-enabling makes the same history eligible again.
    #[test]
    fn local_persistence_toggle_disables_sampling_without_erasing_history() {
        let mut exchange = persistence_exchange(1, 1, FORCED_PERSISTENCE);
        let slot = slot_index(0, 0, false, 1);
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0b1)]],
            1.0,
            1.0,
            0x66,
        );
        assert_eq!(candidate_row(&exchange, slot), vec![0b1]);
        Arc::get_mut(&mut exchange)
            .expect("single strong reference")
            .local_persistence
            .enabled = false;
        assert_eq!(
            candidate_row(&exchange, slot),
            vec![0b1],
            "disabling sampling must not erase established history"
        );
        let disabled_sample = exchange
            .sample_profile_typed(0, 0, false, 0x77)
            .expect("active pool nonempty");
        assert!(!disabled_sample.from_local_persistence);
        Arc::get_mut(&mut exchange)
            .expect("single strong reference")
            .local_persistence
            .enabled = true;
        let enabled_sample = exchange
            .sample_profile_typed(0, 0, false, 0x77)
            .expect("persistence hit");
        assert!(enabled_sample.from_local_persistence);
        assert_eq!(
            enabled_sample.mask, 0b1,
            "the same established history is eligible again"
        );
    }

    /// Even if sampling is disabled at construction, the published global
    /// fresh row must still establish archive history. Sampling
    /// returns no persistence hit. The published archive state is the
    /// complete state evidence a later re-enable or checkpoint would need;
    /// checkpoint support itself is not claimed here.
    #[test]
    fn local_persistence_disabled_from_start_still_establishes_history() {
        let mut exchange = persistence_exchange(
            1,
            1,
            LocalPersistenceParams {
                enabled: false,
                virtual_profile_mass: f64::MAX,
                max_sampling_probability: 1.0,
            },
        );
        let slot = slot_index(0, 0, false, 1);
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0b101)]],
            1.0,
            1.0,
            0xD15A,
        );
        assert_eq!(
            established_mask_of(&exchange, slot),
            0b101,
            "history is established even with sampling disabled from start"
        );
        assert_eq!(candidate_row(&exchange, slot), vec![0b101]);
        let sample = exchange
            .sample_profile_typed(0, 0, false, 0xD15B)
            .expect("the active row is nonempty");
        assert!(
            !sample.from_local_persistence,
            "sampling returns no persistence hit while disabled"
        );
        // The complete published state needed to re-enable or checkpoint:
        // the established bitset and the deduplicated candidate row.
        Arc::get_mut(&mut exchange)
            .expect("single strong reference")
            .local_persistence
            .enabled = true;
        let sample = exchange
            .sample_profile_typed(0, 0, false, 0xD15B)
            .expect("persistence hit after re-enable");
        assert!(sample.from_local_persistence);
        assert_eq!(sample.mask, 0b101);
    }

    /// Inverse of the local `splitmix64` (Stafford variant 13), used to
    /// place a keyed draw exactly in the Lemire rejection zone. The test
    /// self-validates the inverse by round trip.
    #[cfg(test)]
    fn inv_splitmix64(mut value: u64) -> u64 {
        value = value ^ (value >> 31) ^ (value >> 62);
        value = value.wrapping_mul(0x3196_42B2_D24D_8EC3);
        value = value ^ (value >> 27) ^ (value >> 54);
        value = value.wrapping_mul(0x96DE_1B17_3F11_9089);
        value = value ^ (value >> 30) ^ (value >> 60);
        value.wrapping_sub(0x9E37_79B9_7F4A_7C15)
    }

    /// Exercise the production retry path. A first draw
    /// forced into the Lemire rejection zone for a non-power-of-two
    /// candidate count must make the production archive-selection path
    /// consume the retry and return the retry's candidate. A modulo or
    /// plain multiply-high substitution would instead return the rejected
    /// draw's candidate (index 0) and fail this oracle.
    #[test]
    fn local_persistence_selection_consumes_rejection_retry() {
        for v in [0u64, 1, 0xDEAD_BEEF, u64::MAX] {
            assert_eq!(
                splitmix64(inv_splitmix64(v)),
                v,
                "the splitmix inverse must round-trip"
            );
        }
        // Non-power-of-two candidate counts; the zone is [0, 2^64 % len).
        // For each count, pick the first zone value whose retry draw maps
        // to a non-zero index, so the no-retry fallback (candidates[0])
        // cannot masquerade as the production result.
        for len in [3usize, 9, 13] {
            let threshold = (0u64.wrapping_sub(len as u64)) % (len as u64);
            assert!(threshold > 0, "non-power-of-two counts have a zone");
            let mut candidates = PersistenceCandidateRow::default();
            for index in 0..len {
                candidates.masks[index] = 1u64 << index;
            }
            candidates.len = len as u8;
            let mut chosen = None;
            for rejected_keyed in 0..threshold {
                let pre_image = inv_splitmix64(rejected_keyed);
                if let Some(retry_index) =
                    bounded_index_exact(splitmix64(pre_image ^ 0x9E37_79B9_7F4A_7C15), len)
                {
                    if retry_index != 0 {
                        chosen = Some((rejected_keyed, pre_image, retry_index));
                        break;
                    }
                }
            }
            let (rejected_keyed, pre_image, retry_index) =
                chosen.expect("a distinguishing zone value must exist");
            let draw = pre_image ^ PERSISTENCE_SELECT_DOMAIN;
            assert_eq!(
                splitmix64(draw ^ PERSISTENCE_SELECT_DOMAIN),
                rejected_keyed,
                "the first keyed draw really is the zone value"
            );
            assert_eq!(
                bounded_index_exact(rejected_keyed, len),
                None,
                "the first draw must reject"
            );
            let selected = select_archive_candidate(draw, &candidates);
            assert_eq!(
                selected, candidates.masks[retry_index],
                "the production path must return the retry draw's candidate"
            );
            assert_ne!(
                retry_index, 0,
                "a modulo or multiply-high substitution returns candidates[0] here"
            );
        }
    }

    /// Uniform archive selection over distinct deduplicated genotypes,
    /// including one genotype establishing two mechanisms (a per-mechanism
    /// repetition mutation would double its share and fail the band).
    #[test]
    fn local_persistence_selects_uniformly_over_deduplicated_genotypes() {
        let exchange = persistence_exchange(1, 1, FORCED_PERSISTENCE);
        let slot = slot_index(0, 0, false, 1);
        let genotypes = [0b0001u64, 0b0010, 0b0100, 0b1_1000];
        synchronize(
            &exchange,
            vec![genotypes
                .iter()
                .map(|&mask| persistence_observation(mask))
                .collect()],
            1.0,
            1.0,
            0x77,
        );
        assert_eq!(
            candidate_row(&exchange, slot).len(),
            4,
            "deduplicated candidates"
        );
        let draws = 40_000u64;
        let mut counts = [0u64; 4];
        for draw in 0..draws {
            let sample = exchange
                .sample_profile_typed(0, 0, false, draw)
                .expect("forced gate");
            assert!(sample.from_local_persistence);
            let idx = genotypes
                .iter()
                .position(|&genotype| genotype == sample.mask)
                .expect("sample must be an archived genotype");
            counts[idx] += 1;
        }
        // Deterministic keyed draws; binomial sigma ~= 86.6 at p = 1/4 and
        // the +/-1000 band is beyond 11 sigma. A per-mechanism repetition
        // mutation gives the two-mechanism genotype ~2/5 = 16_000 draws.
        for (idx, &count) in counts.iter().enumerate() {
            assert!(
                (9_000..=11_000).contains(&count),
                "genotype {idx} drew {count}/{draws}, outside the uniform band"
            );
        }
    }

    /// Uniform conditional choice over the non-power-of-two candidate
    /// counts for which plain multiply-high mapping is NOT exact.
    /// Exactness rests on the rejection construction and the crafted
    /// boundary witness below; these >15-sigma bands guard gross
    /// distributional mutations (wrong array, off-by-one, dropped or
    /// repeated candidates).
    #[test]
    fn local_persistence_selects_uniformly_over_three_and_five_candidates() {
        for genotypes in [
            vec![0b0001u64, 0b0010, 0b0100],
            vec![0b0001u64, 0b0010, 0b0100, 0b1000, 0b1_0000],
        ] {
            let exchange = persistence_exchange(1, 1, FORCED_PERSISTENCE);
            let slot = slot_index(0, 0, false, 1);
            synchronize(
                &exchange,
                vec![genotypes
                    .iter()
                    .map(|&mask| persistence_observation(mask))
                    .collect()],
                1.0,
                1.0,
                0x33,
            );
            let k = genotypes.len();
            assert_eq!(candidate_row(&exchange, slot).len(), k);
            let draws = 30_000u64;
            let mut counts = vec![0u64; k];
            for draw in 0..draws {
                let sample = exchange
                    .sample_profile_typed(0, 0, false, draw)
                    .expect("forced gate");
                assert!(sample.from_local_persistence);
                let idx = genotypes
                    .iter()
                    .position(|&genotype| genotype == sample.mask)
                    .expect("sample must be an archived genotype");
                counts[idx] += 1;
            }
            let expected = draws / k as u64;
            for (idx, &count) in counts.iter().enumerate() {
                assert!(
                    (expected.saturating_sub(1_500)..=expected + 1_500).contains(&count),
                    "candidate {idx} of {k} drew {count}/{draws}, expected about {expected}"
                );
            }
        }
    }

    /// Crafted boundary witness for the exact rejection construction:
    /// threshold(3) = threshold(5) = 1 (2^64 mod 3 = 2^64 mod 5 = 1), so a
    /// draw whose product low half is 0 must reject; threshold(2) = 0 has
    /// no rejection zone.
    #[test]
    fn local_persistence_bounded_selection_rejects_exactly_at_the_zone() {
        assert_eq!(bounded_index_exact(0, 3), None, "low half 0 < threshold 1");
        assert_eq!(bounded_index_exact(u64::MAX, 3), Some(2));
        assert_eq!(bounded_index_exact(0, 5), None, "low half 0 < threshold 1");
        assert_eq!(bounded_index_exact(u64::MAX, 5), Some(4));
        assert_eq!(bounded_index_exact(0, 2), Some(0), "no rejection zone");
    }

    /// The fresh priority of a single observation,
    /// recomputed only to place fixture candidates at exact global-rank
    /// boundaries; the assertions below observe production behavior.
    fn fresh_priority_key(
        seed: u64,
        worker_id: usize,
        observation_idx: usize,
        slot: usize,
    ) -> (u64, u64) {
        let identity = seed
            ^ (worker_id as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
            ^ (observation_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ (slot as u64).wrapping_mul(0x94D0_49BB_1331_11EB);
        (
            splitmix64(identity),
            splitmix64(identity ^ 0xA076_1D64_78BD_642F),
        )
    }

    /// The archive observes
    /// only the deterministic globally merged top-1,000 fresh reservoir,
    /// never worker-local overflow. Two workers collectively publish 1,001
    /// candidates for one slot; a unique mechanism-bearing genotype inside
    /// one worker's local cap but outside the global top 1,000 must not
    /// establish; a globally selected genotype must establish — including
    /// with an already-full active row and through the counted route.
    #[test]
    fn local_persistence_archives_only_globally_merged_top_capacity() {
        let slot = slot_index(0, 0, false, 1);
        let unique = 0b1u64;
        let rank_of_unique = |seed: u64| {
            let unique_key = fresh_priority_key(seed, 1, 0, slot);
            (0..MAX_PROFILES_PER_RESERVOIR_SLOT)
                .filter(|&idx| fresh_priority_key(seed, 0, idx, slot) > unique_key)
                .count()
        };
        let outside_seed = (0u64..65_536)
            .find(|&seed| rank_of_unique(seed) == MAX_PROFILES_PER_RESERVOIR_SLOT)
            .expect("a seed ranking the unique genotype outside the global top 1,000");
        let inside_seed = (0u64..65_536)
            .find(|&seed| rank_of_unique(seed) < MAX_PROFILES_PER_RESERVOIR_SLOT)
            .expect("a seed ranking the unique genotype inside the global top 1,000");
        let publish = |_seed: u64| {
            let mut worker0: Vec<ProfileObservation> = (0..MAX_PROFILES_PER_RESERVOIR_SLOT)
                .map(|_| persistence_observation(0))
                .collect();
            worker0.shrink_to_fit();
            let worker1 = vec![persistence_observation(unique)];
            vec![worker0, worker1]
        };
        // Case 1: outside the global top 1,000, empty active row (ordinary
        // route): no establishment, and the genotype is not in the active
        // row either.
        let exchange = persistence_exchange(2, 1, FORCED_PERSISTENCE);
        synchronize_keyed(
            &exchange,
            publish(outside_seed),
            1.0,
            1.0,
            outside_seed,
            outside_seed,
            true,
        );
        assert_eq!(
            established_mask_of(&exchange, slot),
            0,
            "a genotype outside the global top 1,000 must not establish"
        );
        assert!(candidate_row(&exchange, slot).is_empty());
        assert!(!exchange.masks.row(slot).contains(&unique));
        assert_eq!(
            exchange.masks.row(slot).len(),
            MAX_PROFILES_PER_RESERVOIR_SLOT
        );
        // Case 2: inside the global top 1,000 (ordinary route): the
        // genotype establishes and enters the active row.
        let exchange = persistence_exchange(2, 1, FORCED_PERSISTENCE);
        synchronize_keyed(
            &exchange,
            publish(inside_seed),
            1.0,
            1.0,
            inside_seed,
            inside_seed,
            true,
        );
        assert_eq!(
            established_mask_of(&exchange, slot),
            unique,
            "a globally selected genotype must establish"
        );
        assert_eq!(candidate_row(&exchange, slot), vec![unique]);
        assert!(exchange.masks.row(slot).contains(&unique));
        // Case 3: outside, with an already-full active row (counted
        // route): no establishment and the active row is untouched.
        let exchange = persistence_exchange(2, 1, FORCED_PERSISTENCE);
        let full: Vec<ProfileObservation> = (0..MAX_PROFILES_PER_RESERVOIR_SLOT)
            .map(|_| persistence_observation(0))
            .collect();
        synchronize_counted(
            &exchange,
            vec![full, Vec::new()],
            1.0,
            1.0,
            0xF00,
            0xF00,
            true,
        );
        assert_eq!(
            exchange.masks.row(slot).len(),
            MAX_PROFILES_PER_RESERVOIR_SLOT
        );
        synchronize_counted(
            &exchange,
            publish(outside_seed),
            1.0,
            1.0,
            outside_seed,
            outside_seed,
            true,
        );
        assert_eq!(
            established_mask_of(&exchange, slot),
            0,
            "outside the global top 1,000 with a full active row: no establishment"
        );
        assert!(!exchange.masks.row(slot).contains(&unique));
        // Case 4: inside, with an already-full active row (counted route):
        // discovery still archives the genotype even though zero free
        // capacity keeps it out of the active row.
        let exchange = persistence_exchange(2, 1, FORCED_PERSISTENCE);
        let full: Vec<ProfileObservation> = (0..MAX_PROFILES_PER_RESERVOIR_SLOT)
            .map(|_| persistence_observation(0))
            .collect();
        synchronize_counted(
            &exchange,
            vec![full, Vec::new()],
            1.0,
            1.0,
            0xF00,
            0xF00,
            true,
        );
        synchronize_counted(
            &exchange,
            publish(inside_seed),
            1.0,
            1.0,
            inside_seed,
            inside_seed,
            true,
        );
        assert_eq!(
            established_mask_of(&exchange, slot),
            unique,
            "discovery must still occur when the active row has zero free capacity"
        );
        assert_eq!(candidate_row(&exchange, slot), vec![unique]);
        assert!(!exchange.masks.row(slot).contains(&unique));
    }

    /// Archive-only guard: the local history never contributes to active
    /// profile counts, resistance prevalence, hospital enrichment
    /// metadata, ratchet peak inputs, or `total_profiles`.
    #[test]
    fn local_persistence_archive_does_not_leak_into_active_surfaces() {
        let exchange = Arc::new(ProfileReservoirExchange::new_with_resistance_masks(
            1,
            vec![0.0],
            vec![0b1],
            FORCED_PERSISTENCE,
        ));
        let slot = slot_index(0, 0, false, 1);
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0b1)]],
            1.0,
            1.0,
            0xA1,
        );
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0)]],
            0.0,
            0.0,
            0xA2,
        );
        assert_eq!(established_mask_of(&exchange, slot), 0b1);
        assert_eq!(candidate_row(&exchange, slot), vec![0b1]);
        assert_eq!(exchange.masks.row(slot), &[0u64]);
        assert_eq!(exchange.slot_profile_count(0, 0, false), 1);
        assert_eq!(
            exchange.total_profiles(),
            1,
            "total_profiles counts only active records"
        );
        // SAFETY: quiescent read epoch.
        unsafe {
            let global = &*exchange.global[slot].get();
            assert_eq!(global.present_mechanisms, 0);
            assert_eq!(global.resistant_indices.len(), 0);
            assert_eq!(global.susceptible_indices.len(), 1);
            let enriched = &*exchange.hospital_enriched[0].get();
            assert_eq!(enriched.source, HospitalEnrichedSource::Community);
            assert_eq!(enriched.resistant_probability, 0.0);
        }
        assert_eq!(
            exchange.resistance_prevalence(0, 0, false, 0),
            0.0,
            "prevalence derives from the active row only"
        );
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_peak_marginal_prevalences`).
        unsafe {
            exchange.update_peak_marginal_prevalences();
        }
        assert_eq!(
            // SAFETY: quiescent fixture exchange on this thread; no phase,
            // writer, or snapshot/restore in flight (witness: the enclosing
            // test owns the exchange and spawns no phase).
            unsafe { peak_for_test(&exchange, 0, 0, 0) },
            0.0,
            "ratchet peak inputs see only the active row"
        );
    }

    // Regression for the removal of the hospital persistence guard in
    // 7518f5f. The former guard could reinstate a resistant hospital
    // survivor: the active hospital cache goes all-susceptible at zero
    // retention, exactly like the community stratum, while the bounded
    // local mechanism-persistence archive retains the established genotype
    // and keeps it eligible with typed provenance. Mutation witnesses: a
    // restored hospital survivor fails the exact `[0]` row assertions;
    // sampling the community fallback before the requested stratum's
    // archive fails the provenance assertion; dropping merge-time
    // establishment fails the archive assertions.
    #[test]
    fn hospital_active_cache_can_clear_while_local_archive_retains_history() {
        let exchange = persistence_exchange(1, 1, FORCED_PERSISTENCE);
        let hospital_slot = slot_index(0, 0, true, 1);
        let community_slot = slot_index(0, 0, false, 1);
        let resistant_mask = 0b1000u64;
        // A resistant profile in each stratum is published and established
        // through the production archive mechanism.
        synchronize(
            &exchange,
            vec![vec![
                ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: true,
                    mask: resistant_mask,
                },
                ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: false,
                    mask: resistant_mask,
                },
            ]],
            1.0,
            1.0,
            0x7518,
        );
        assert_eq!(
            established_mask_of(&exchange, hospital_slot),
            resistant_mask
        );
        assert_eq!(
            established_mask_of(&exchange, community_slot),
            resistant_mask
        );
        assert_eq!(
            candidate_row(&exchange, hospital_slot),
            vec![resistant_mask]
        );
        // Refresh with an all-susceptible fresh stratum at zero retention:
        // the retired guard must not restore a resistant survivor in
        // EITHER stratum.
        synchronize(
            &exchange,
            vec![vec![
                ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: true,
                    mask: 0,
                },
                ProfileObservation {
                    region: 0,
                    bacteria: 0,
                    hospital: false,
                    mask: 0,
                },
            ]],
            0.0,
            0.0,
            0xF5F,
        );
        assert_eq!(
            exchange.masks.row(hospital_slot),
            &[0u64],
            "the active hospital cache can clear to all-susceptible: no restored survivor"
        );
        assert_eq!(
            exchange.masks.row(community_slot),
            &[0u64],
            "the same unguarded law holds in the community stratum"
        );
        // The bounded archive retains the established genotype and keeps it
        // eligible through the typed sampler with provenance — history is
        // represented by the archive, never forced into the active cache.
        assert_eq!(
            established_mask_of(&exchange, hospital_slot),
            resistant_mask
        );
        assert_eq!(
            candidate_row(&exchange, hospital_slot),
            vec![resistant_mask]
        );
        let sampled = exchange
            .sample_profile_typed(0, 0, true, 0xBEEF)
            .expect("the requested hospital stratum remains samplable");
        assert_eq!(sampled.mask, resistant_mask);
        assert!(
            sampled.from_local_persistence,
            "provenance: the surviving route is the requested stratum's archive, consulted before the community fallback"
        );
        // Negative control (susceptible-only publication): an empty mask
        // establishes no archive state.
        let clean_exchange = persistence_exchange(1, 1, FORCED_PERSISTENCE);
        synchronize(
            &clean_exchange,
            vec![vec![ProfileObservation {
                region: 0,
                bacteria: 0,
                hospital: true,
                mask: 0,
            }]],
            1.0,
            1.0,
            0xC1EA,
        );
        assert_eq!(established_mask_of(&clean_exchange, hospital_slot), 0);
        assert!(candidate_row(&clean_exchange, hospital_slot).is_empty());
        // Negative control (empty requested stratum): with persistence
        // disabled and an empty hospital slot, the active sampler falls
        // back to the community stratum exactly as official `13e99a3`.
        let fallback_exchange = persistence_exchange(1, 1, LocalPersistenceParams::DISABLED);
        synchronize(
            &fallback_exchange,
            vec![vec![ProfileObservation {
                region: 0,
                bacteria: 0,
                hospital: false,
                mask: resistant_mask,
            }]],
            1.0,
            1.0,
            0xFA11,
        );
        let fallback = fallback_exchange
            .sample_profile_typed(0, 0, true, 0xD00D)
            .expect("the official fallback samples the other stratum");
        assert_eq!(fallback.mask, resistant_mask);
        assert!(
            !fallback.from_local_persistence,
            "the fallback is active-stratum sampling, not archive provenance"
        );
    }

    /// Replay plus ordinary/counted and static/dynamic coverage with
    /// temporally separated establishments: the archive is identical
    /// across merge routes, ownership modes, and worker partitions.
    #[test]
    fn local_persistence_archive_replays_across_routes_and_partitions() {
        let build = |workers: usize, counted: bool, dynamic: bool| {
            let exchange = persistence_exchange(workers, 1, FORCED_PERSISTENCE);
            let run_epoch = |observations: Vec<Vec<ProfileObservation>>, seed: u64| {
                if counted {
                    synchronize_counted(&exchange, observations, 1.0, 1.0, seed, seed, dynamic);
                } else {
                    synchronize_keyed(&exchange, observations, 1.0, 1.0, seed, seed, dynamic);
                }
            };
            // Epoch 1: worker 0 establishes genotype A.
            let mut epoch1: Vec<Vec<ProfileObservation>> =
                (0..workers).map(|_| Vec::new()).collect();
            epoch1[0] = vec![persistence_observation(0b001)];
            run_epoch(epoch1, 0xE1);
            // Epoch 2: the LAST worker establishes genotype B (mechanisms
            // 1 was already established by A; B wins only mechanism 2).
            let mut epoch2: Vec<Vec<ProfileObservation>> =
                (0..workers).map(|_| Vec::new()).collect();
            epoch2[workers - 1] = vec![persistence_observation(0b110)];
            run_epoch(epoch2, 0xE2);
            exchange
        };
        let slot = slot_index(0, 0, false, 1);
        let fingerprint = |exchange: &ProfileReservoirExchange| {
            (
                established_mask_of(exchange, slot),
                candidate_row(exchange, slot),
            )
        };
        let reference = fingerprint(&build(2, false, true));
        for (workers, counted, dynamic) in [
            (1, false, true),
            (1, false, false),
            (2, false, false),
            (2, true, true),
            (2, true, false),
            (4, false, true),
            (4, true, true),
            (4, true, false),
        ] {
            assert_eq!(
                fingerprint(&build(workers, counted, dynamic)),
                reference,
                "archive must match across routes/ownership/partitions ({workers} workers, counted={counted}, dynamic={dynamic})"
            );
        }
    }

    /// Canonical priority in the globally merged fresh reservoir decides
    /// simultaneous first establishment. The highest priority wins. For ties,
    /// fresh candidate identity can depend on the worker partition, so this
    /// test makes no cross-partition guarantee.
    #[test]
    fn local_persistence_simultaneous_first_establishment_uses_priority_order() {
        let seed = 0xF1E1u64;
        let slot = slot_index(0, 0, false, 1);
        // Recompute the two fresh priorities to identify the expected winner.
        let key = |worker_id: u64| {
            let identity = seed
                ^ worker_id.wrapping_mul(0xD1B5_4A32_D192_ED03)
                ^ (slot as u64).wrapping_mul(0x94D0_49BB_1331_11EB);
            (
                splitmix64(identity),
                splitmix64(identity ^ 0xA076_1D64_78BD_642F),
            )
        };
        let a_key = key(0);
        let b_key = key(1);
        let a_wins = a_key > b_key;
        let build = || {
            let exchange = persistence_exchange(2, 1, FORCED_PERSISTENCE);
            synchronize_keyed(
                &exchange,
                vec![
                    vec![persistence_observation(0b001)],
                    vec![persistence_observation(0b011)],
                ],
                1.0,
                1.0,
                seed,
                seed,
                true,
            );
            exchange
        };
        let first = build();
        let second = build();
        assert_eq!(established_mask_of(&first, slot), 0b011);
        if a_wins {
            assert_eq!(
                candidate_row(&first, slot),
                vec![0b001, 0b011],
                "worker 0's genotype wins the priority tie and establishes mechanism 0; the loser still establishes mechanism 1"
            );
        } else {
            assert_eq!(
                candidate_row(&first, slot),
                vec![0b011],
                "worker 1's genotype wins the priority tie and establishes both mechanisms; the loser adds nothing"
            );
        }
        assert_eq!(
            candidate_row(&second, slot),
            candidate_row(&first, slot),
            "fixed-seed replay is exact"
        );
    }

    /// Structural: fixed-capacity inline state and change-scoped refresh —
    /// a no-new-establishment refresh leaves the archive and the candidate
    /// row byte-identical (no rebuild churn, no scan growth).
    #[test]
    fn local_persistence_state_is_fixed_capacity_and_refresh_is_change_scoped() {
        assert_eq!(
            std::mem::size_of::<PersistenceCandidateRow>(),
            520,
            "inline fixed-capacity candidate row"
        );
        assert_eq!(
            std::mem::size_of::<PersistenceArchiveRow>(),
            528,
            "established bitset plus candidate row per slot"
        );
        let exchange = persistence_exchange(1, 1, FORCED_PERSISTENCE);
        let slot = slot_index(0, 0, false, 1);
        assert_eq!(
            exchange.persistence_archive.len(),
            PROFILE_RESERVOIR_REGION_COUNT * 2
        );
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0b1)]],
            1.0,
            1.0,
            0x5C,
        );
        let mask_before = established_mask_of(&exchange, slot);
        let candidates_before = candidate_row(&exchange, slot);
        synchronize(
            &exchange,
            vec![vec![persistence_observation(0)]],
            1.0,
            1.0,
            0x5D,
        );
        assert_eq!(
            mask_before,
            established_mask_of(&exchange, slot),
            "no-new-establishment refresh"
        );
        assert_eq!(candidates_before, candidate_row(&exchange, slot));
    }

    /// Full published-state snapshot of one slot: row, sampling outputs,
    /// per-drug prevalence, empiric max, and enriched hospital sampling.
    /// Complete published-state snapshot of one slot: raw row and length
    /// (route-dependent order preserved), the full `GlobalReservoirSlot`
    /// sampling metadata (mechanism presence, susceptible/resistant indices
    /// and weight state), the `HospitalEnrichedSampler` source/probability
    /// state, and every applicable prevalence and empiric-max value.
    fn slot_snapshot(
        exchange: &ProfileReservoirExchange,
        drug_count: usize,
        hospital: bool,
    ) -> Vec<u64> {
        // SAFETY: quiescent fixture exchange on this thread; the test
        // owns the exchange, so this call is the sole writer with
        // barred readers (contract on `update_empiric_max_resistance_prevalences`).
        unsafe {
            exchange.update_empiric_max_resistance_prevalences();
        }
        let slot = slot_index(2, 0, hospital, 1);
        let pair = 2;
        let mut snapshot = exchange.masks.row(slot).to_vec();
        snapshot.push(u64::MAX);
        // SAFETY: the merge phase completed; the published global state is
        // immutable during this read-only snapshot.
        unsafe {
            let global = &*exchange.global[slot].get();
            snapshot.push(global.present_mechanisms);
            snapshot.push(global.susceptible_indices.len() as u64);
            snapshot.extend(global.susceptible_indices.iter().map(|&index| index as u64));
            snapshot.push(u64::MAX);
            snapshot.push(global.resistant_indices.len() as u64);
            snapshot.extend(global.resistant_indices.iter().map(|&index| index as u64));
            snapshot.push(global.resistant_weight_total.to_bits());
            let enriched = &*exchange.hospital_enriched[pair].get();
            snapshot.push(enriched.source as u64);
            snapshot.push(enriched.resistant_probability.to_bits());
        }
        for drug in 0..drug_count {
            snapshot.push(
                exchange
                    .resistance_prevalence(2, 0, hospital, drug)
                    .to_bits(),
            );
            snapshot.push(
                exchange
                    .empiric_max_resistance_prevalence(2, hospital, drug)
                    .to_bits(),
            );
        }
        snapshot
    }

    #[test]
    fn retention_topology_assignment_counted_seed_and_slot_witnesses() {
        // Identical preloaded old row (mixed susceptible/resistant masks),
        // no fresh candidates, common absolute-epoch key: ordinary static
        // and dynamic assignment and the counted/pipelined route must
        // publish exactly the same row, sampling metadata, resistance
        // prevalence, and enrichment behavior.
        // Identical preloaded old rows in BOTH strata (mixed
        // susceptible/resistant masks), no fresh candidates, common
        // absolute-epoch key: ordinary static and dynamic assignment and the
        // counted/pipelined route must publish exactly the same rows,
        // sampling metadata, resistance prevalences, and enrichment behavior.
        let preload = (1u64..=600)
            .map(|identity| {
                let hospital = identity > 300;
                let value = if identity % 2 == 0 { 0 } else { identity };
                ProfileObservation {
                    region: 2,
                    bacteria: 0,
                    hospital,
                    mask: value,
                }
            })
            .collect::<Vec<_>>();
        let drug_count = 4usize;
        let applicable = vec![u64::MAX; drug_count];
        let seed = 0xAB5E_0000u64;
        let snapshot = |exchange: &ProfileReservoirExchange| {
            let mut both = slot_snapshot(exchange, drug_count, false);
            both.extend(slot_snapshot(exchange, drug_count, true));
            both
        };
        let run = |workers: usize, route: u8, dynamic_merge: bool, run_seed: u64| {
            let exchange = Arc::new(ProfileReservoirExchange::new_with_resistance_masks(
                workers,
                vec![0.0; 1],
                applicable.clone(),
                LocalPersistenceParams::DISABLED,
            ));
            let mut initial: Vec<Vec<ProfileObservation>> =
                (0..workers).map(|_| Vec::new()).collect();
            initial[0] = preload.clone();
            synchronize(&exchange, initial, 0.0, 0.0, seed);
            let blank: Vec<Vec<ProfileObservation>> = (0..workers).map(|_| Vec::new()).collect();
            match route {
                0 => synchronize_keyed(
                    &exchange,
                    blank,
                    0.5,
                    0.5,
                    run_seed,
                    run_seed,
                    dynamic_merge,
                ),
                _ => synchronize_counted(
                    &exchange,
                    blank,
                    0.5,
                    0.5,
                    run_seed,
                    run_seed,
                    dynamic_merge,
                ),
            }
            snapshot(&exchange)
        };

        let dynamic_ordinary = run(4, 0, true, seed);
        let static_ordinary = run(4, 0, false, seed);
        let dynamic_counted = run(4, 1, true, seed);
        let static_counted = run(4, 1, false, seed);
        assert_eq!(dynamic_ordinary, static_ordinary);
        assert_eq!(dynamic_counted, static_counted);
        assert_eq!(dynamic_ordinary, dynamic_counted);
        assert_eq!(static_ordinary, static_counted);
        for workers in [1usize, 2, 4] {
            assert_eq!(dynamic_ordinary, run(workers, 0, true, seed));
        }
        // Fixed-seed replay is exact under two workers and natural
        // scheduling skew.
        assert_eq!(dynamic_ordinary, run(2, 0, true, seed));
        assert_eq!(dynamic_ordinary, run(2, 0, true, seed));
        // Controlled schedule perturbation: a deterministically delayed
        // worker perturbs the schedule the dynamic cursor is claimed under.
        // No owner trace is recorded, so this does not prove pair ownership
        // genuinely differed; it proves the published result is invariant
        // under the perturbation.
        let skewed = {
            let exchange = Arc::new(ProfileReservoirExchange::new_with_resistance_masks(
                4,
                vec![0.0; 1],
                applicable.clone(),
                LocalPersistenceParams::DISABLED,
            ));
            let mut initial: Vec<Vec<ProfileObservation>> = (0..4).map(|_| Vec::new()).collect();
            initial[0] = preload.clone();
            synchronize(&exchange, initial, 0.0, 0.0, seed);
            let blank: Vec<Vec<ProfileObservation>> = (0..4).map(|_| Vec::new()).collect();
            synchronize_keyed_skewed(&exchange, blank, 0.5, 0.5, seed, seed, true, 0);
            snapshot(&exchange)
        };
        assert_eq!(
            dynamic_ordinary, skewed,
            "the published result must be invariant under the controlled schedule perturbation"
        );
        // The threaded retention seed is actually consumed: every small
        // deterministic seed variation must change the retained result.
        for alternate in [seed ^ 0x9E37_79B9, seed ^ 0xD1B5_4A32] {
            assert_ne!(
                dynamic_ordinary,
                run(2, 0, true, alternate),
                "retention must consume the threaded epoch seed"
            );
        }
        // An unrelated populated slot must not perturb the target slot.
        let with_unrelated = {
            let exchange = Arc::new(ProfileReservoirExchange::new_with_resistance_masks(
                2,
                vec![0.0; 1],
                applicable.clone(),
                LocalPersistenceParams::DISABLED,
            ));
            let mut initial: Vec<Vec<ProfileObservation>> = (0..2).map(|_| Vec::new()).collect();
            initial[0] = preload.clone();
            initial[1] = (0..50)
                .map(|record| ProfileObservation {
                    region: 3,
                    bacteria: 0,
                    hospital: false,
                    mask: 1u64 << (record % 17),
                })
                .collect();
            synchronize(&exchange, initial, 0.0, 0.0, seed);
            let blank: Vec<Vec<ProfileObservation>> = (0..2).map(|_| Vec::new()).collect();
            synchronize_keyed(&exchange, blank, 0.5, 0.5, seed, seed, true);
            snapshot(&exchange)
        };
        assert_eq!(
            dynamic_ordinary, with_unrelated,
            "an unrelated slot perturbed the target slot's retention"
        );
    }

    #[test]
    fn retention_selection_work_proportional_to_losses() {
        // This is a deletion/draw-count guard only: it proves the old-record
        // selection performs exactly (old - kept) in-place deletions and that
        // survivors are an in-place subset. It is NOT an allocation or scan
        // guard; the no-scan/no-clone/no-shuffle/no-allocation property of
        // the old-selection path rests on source-structure review of
        // `retain_old_records`.
        let mut workspace = Vec::new();
        let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
        masks[..1_000].copy_from_slice(&(1u64..=1_000).collect::<Vec<_>>());
        let mut count = 1_000usize;
        let report = blend_direct(
            &mut masks,
            &mut count,
            0.999,
            0x9911,
            None,
            false,
            &mut workspace,
        );
        assert_eq!(
            report,
            RetentionReport {
                old_len: 1_000,
                kept: 999,
                deletions: 1,
            }
        );
        assert_eq!(count, 999);
        let mut survivors = masks[..count].to_vec();
        survivors.sort_unstable();
        assert_eq!(survivors.len(), 999);
        assert!(
            survivors
                .iter()
                .all(|&identity| (1..=1_000).contains(&identity)),
            "survivors must be an in-place subset of the old row"
        );
        // Half-retention of ten records removes exactly five.
        let mut masks = vec![0u64; MAX_PROFILES_PER_RESERVOIR_SLOT];
        masks[..10].copy_from_slice(&(0u64..10).collect::<Vec<_>>());
        let mut count = 10usize;
        let report = blend_direct(
            &mut masks,
            &mut count,
            0.5,
            0x2222,
            None,
            false,
            &mut workspace,
        );
        assert_eq!(report.deletions, 5);
    }

    /// R9-D01-D23-PARTITION: production-path evidence over opaque event
    /// identifiers. Exact assertions cover journal accounting below capacity
    /// and keyed old-record retention. Over-capacity fresh selection is
    /// assessed against its prospectively distributional contract.
    #[test]
    fn r9_d01_d23_partition_evidence() {
        const WORKERS: [usize; 3] = [1, 2, 4];
        const BELOW_COUNT: usize = 96;
        const CAPPED_COUNT: usize = 1_100;
        const TRIALS: u64 = 384;
        const BASE_SEED: u64 = 0x5239_5EED_0000_0000;
        const SEED_STEP: u64 = 0x9E37_79B9_7F4A_7C15;
        const OLD_COUNT: usize = 200;
        const RETENTION_KEY: u64 = 0xA11CE_0000;
        const PAIRS: [(usize, usize); 16] = [
            (0, 1),
            (0, 2),
            (0, 4),
            (0, 17),
            (0, 100),
            (0, 549),
            (0, 1099),
            (1, 5),
            (2, 6),
            (3, 7),
            (17, 54),
            (100, 500),
            (275, 825),
            (367, 733),
            (549, 550),
            (1000, 1099),
        ];

        let opaque = |index: usize| 0x8000_0000_0000_0000u64 | index as u64;
        let partition = |count: usize, workers: usize, permuted: bool| {
            let mut rows: Vec<Vec<ProfileObservation>> = (0..workers).map(|_| Vec::new()).collect();
            for position in 0..count {
                let index = if permuted {
                    (37 * position + 17) % count
                } else {
                    position
                };
                rows[position % workers].push(ProfileObservation {
                    region: 2,
                    bacteria: 0,
                    hospital: false,
                    mask: opaque(index),
                });
            }
            rows
        };
        let run_fresh = |count: usize, workers: usize, seed: u64, permuted: bool| {
            let exchange = Arc::new(ProfileReservoirExchange::new(workers, 1));
            synchronize(
                &exchange,
                partition(count, workers, permuted),
                0.0,
                0.0,
                seed,
            );
            let mut row = exchange.masks.row(slot_index(2, 0, false, 1)).to_vec();
            row.sort_unstable();
            row
        };

        let expected_below = (0..BELOW_COUNT).map(opaque).collect::<Vec<_>>();
        let mut below_counts = Vec::new();
        for workers in WORKERS {
            let row = run_fresh(BELOW_COUNT, workers, BASE_SEED, false);
            assert_eq!(
                row, expected_below,
                "workers={workers}: journal multiset changed"
            );
            below_counts.push(row.len());
        }

        let mut capped_runs = Vec::new();
        for workers in WORKERS {
            for (order, permuted) in [("identity", false), ("affine37_plus17", true)] {
                let mut inclusions = vec![0u64; CAPPED_COUNT];
                let mut pair_counts = [0u64; PAIRS.len()];
                for trial in 0..TRIALS {
                    let seed = BASE_SEED ^ trial.wrapping_mul(SEED_STEP);
                    let row = run_fresh(CAPPED_COUNT, workers, seed, permuted);
                    assert_eq!(row.len(), MAX_PROFILES_PER_RESERVOIR_SLOT);
                    for &event in &row {
                        let index = (event & 0x7FFF_FFFF_FFFF_FFFF) as usize;
                        assert!(index < CAPPED_COUNT);
                        inclusions[index] += 1;
                    }
                    for (pair_index, &(left, right)) in PAIRS.iter().enumerate() {
                        if row.binary_search(&opaque(left)).is_ok()
                            && row.binary_search(&opaque(right)).is_ok()
                        {
                            pair_counts[pair_index] += 1;
                        }
                    }
                }
                let selections: u64 = inclusions.iter().sum();
                assert_eq!(selections, TRIALS * MAX_PROFILES_PER_RESERVOIR_SLOT as u64);
                capped_runs.push((workers, order, inclusions, pair_counts));
            }
        }

        let old = (1u64..=OLD_COUNT as u64).collect::<Vec<_>>();
        let run_old = |workers: usize| {
            let exchange = Arc::new(ProfileReservoirExchange::new(workers, 1));
            let mut initial: Vec<Vec<ProfileObservation>> =
                (0..workers).map(|_| Vec::new()).collect();
            initial[0] = old
                .iter()
                .map(|&mask| ProfileObservation {
                    region: 2,
                    bacteria: 0,
                    hospital: false,
                    mask,
                })
                .collect();
            synchronize(&exchange, initial, 0.0, 0.0, BASE_SEED);
            let blank: Vec<Vec<ProfileObservation>> = (0..workers).map(|_| Vec::new()).collect();
            synchronize_keyed(
                &exchange,
                blank,
                0.5,
                0.5,
                BASE_SEED ^ 0xDB4F_0B91_75AE_2165,
                RETENTION_KEY,
                true,
            );
            let mut row = exchange.masks.row(slot_index(2, 0, false, 1)).to_vec();
            row.sort_unstable();
            row
        };
        let retained = WORKERS.map(run_old);
        assert_eq!(retained[0], retained[1]);
        assert_eq!(retained[0], retained[2]);
        assert_eq!(retained[0].len(), OLD_COUNT / 2);

        let capped_json = capped_runs
            .iter()
            .map(|(workers, order, inclusions, pair_counts)| {
                let occurrence_json = inclusions
                    .iter()
                    .enumerate()
                    .map(|(id, count)| format!("[{id},{count}]"))
                    .collect::<Vec<_>>()
                    .join(",");
                let pair_json = PAIRS
                    .iter()
                    .zip(pair_counts.iter())
                    .map(|(&(left, right), count)| format!("[{left},{right},{count}]"))
                    .collect::<Vec<_>>()
                    .join(",");
                format!(
                    "{{\"workers\":{workers},\"order\":\"{order}\",\"trials\":{TRIALS},\"event_opportunities\":{},\"selections\":{},\"occurrence_counts\":[{occurrence_json}],\"pair_counts\":[{pair_json}]}}",
                    TRIALS * CAPPED_COUNT as u64,
                    TRIALS * MAX_PROFILES_PER_RESERVOIR_SLOT as u64,
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        println!(
            "R9_PROFILE_MERGE_RESULT={{\"schema\":\"amr.r9-profile-production.v2\",\"worker_counts\":[1,2,4],\"below_capacity_exact\":{{\"1\":{},\"2\":{},\"4\":{}}},\"capped_runs\":[{capped_json}],\"old_retention_exact_equal\":true,\"old_retention_keep\":{}}}",
            below_counts[0], below_counts[1], below_counts[2], retained[0].len(),
        );
    }
}
