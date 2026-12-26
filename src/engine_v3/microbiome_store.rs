use crate::engine_v3::genotype::GenotypeProfileId;
use std::alloc::Layout;

/// Logical missing marker for an OCCUPIED microbiome record's acquisition
/// day (mirroring official v1 `MISSING_EVENT_DATE` semantics from
/// `d4f9a953903e8eb5f957d73dfda711f22abefab2`): day `0` is a VALID
/// acquisition day; only the representation maximum means "no recorded
/// acquisition". The representation contract is:
///
/// | representation                         | missing     | valid days        |
/// |----------------------------------------|-------------|-------------------|
/// | logical/public lifecycle               | `u32::MAX`  | `0..=u32::MAX-1`  |
/// | normal/versioned stored                | `u32::MAX`  | `0..=u32::MAX-1`  |
/// | compact-without-versioned stored `u16` | `u16::MAX`  | `0..=65534`       |
///
/// Only compact-without-versioned uses the `u16` representation and reserves
/// stored day `65535`; combined compact+versioned follows the versioned/u32
/// representation precedence. The compact pack/unpack pair below maps
/// logical `u32::MAX` to/from stored `u16::MAX`.
///
/// Occupancy determines whether a date exists. An inactive pair has no
/// logical acquisition date at all. Freshly allocated inactive raw payload
/// starts zero, while payload after removal may retain any stale bytes,
/// including a former missing sentinel; no logical active-only accessor may
/// be used for an inactive pair. The `acquired_day()` accessor retains its
/// existing `debug_assert!` active-occupancy check, while release-build
/// value selection contains no occupancy-dependent branch; this is not a
/// broad branch-free or performance claim.
pub(crate) const MISSING_MICROBIOME_ACQUISITION_DAY: u32 = u32::MAX;

/// Validate a real acquisition timestep for the selected storage format.
/// The logical missing sentinel is rejected as a real day in every
/// representation; compact representation additionally reserves its compact
/// maximum. No saturation, wrapping, or truncation is used anywhere on this
/// path.
pub(crate) fn acquisition_day_from_timestep(timestep: u64) -> u32 {
    let day = u32::try_from(timestep).unwrap_or_else(|_| {
        panic!("v3 acquisition-day representation guard: timestep {timestep} exceeds u32")
    });
    assert!(
        day != MISSING_MICROBIOME_ACQUISITION_DAY,
        "v3 acquisition-day representation guard: a real acquisition day cannot \
         encode the missing sentinel"
    );
    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    assert!(
        day < u16::MAX as u32,
        "v3 acquisition-day representation guard: compact acquisition day {day} \
         exceeds direct range"
    );
    day
}

#[cfg(all(
    feature = "v3-compact-pair-state",
    not(feature = "v3-versioned-pair-events")
))]
type PairStateDay = u16;
#[cfg(any(
    not(feature = "v3-compact-pair-state"),
    feature = "v3-versioned-pair-events"
))]
type PairStateDay = u32;

#[cfg(not(feature = "v3-versioned-pair-events"))]
#[cfg(feature = "v3-compact-pair-state")]
type PairStateContext = u16;
#[cfg(not(feature = "v3-versioned-pair-events"))]
#[cfg(not(feature = "v3-compact-pair-state"))]
type PairStateContext = u32;

#[cfg(not(feature = "v3-versioned-pair-events"))]
#[derive(Clone, Copy)]
struct ResistanceScheduleState {
    due: PairStateDay,
    context: PairStateContext,
}

#[repr(C)]
#[derive(Clone, Copy)]
#[cfg(not(feature = "v3-versioned-pair-events"))]
struct MicrobiomePairState {
    mask_profile: u64,
    clearance_due: PairStateDay,
    acquired_day: PairStateDay,
    resistance_schedule: ResistanceScheduleState,
}

#[repr(C)]
#[derive(Clone, Copy)]
#[cfg(feature = "v3-versioned-pair-events")]
struct MicrobiomePairState {
    mask_profile: u64,
    acquired_day: u32,
    clearance_version: u16,
    resistance_version: u16,
}

#[cfg(feature = "v3-versioned-pair-events")]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct PairScheduleVersion {
    pub(crate) value: u16,
    pub(crate) wrapped: bool,
}

#[cfg(all(
    feature = "v3-compact-pair-state",
    not(feature = "v3-versioned-pair-events")
))]
#[inline(always)]
fn pack_pair_observed_day(value: u32) -> PairStateDay {
    if value == u32::MAX {
        return u16::MAX;
    }
    assert!(
        value < u16::MAX as u32,
        "v3 compact microbiome pair day exceeds direct range"
    );
    value as u16
}

#[cfg(any(
    not(feature = "v3-compact-pair-state"),
    feature = "v3-versioned-pair-events"
))]
#[inline(always)]
fn pack_pair_observed_day(value: u32) -> PairStateDay {
    value
}

#[cfg(all(
    feature = "v3-compact-pair-state",
    not(feature = "v3-versioned-pair-events")
))]
#[inline(always)]
fn pack_pair_due(value: u32) -> PairStateDay {
    // The compact runtime rejects runs that can reach this sentinel. A later
    // context change replaces the schedule before consulting its old due day.
    if value >= u16::MAX as u32 {
        u16::MAX
    } else {
        value as u16
    }
}

#[cfg(all(
    not(feature = "v3-compact-pair-state"),
    not(feature = "v3-versioned-pair-events")
))]
#[inline(always)]
fn pack_pair_due(value: u32) -> PairStateDay {
    value
}

#[cfg(all(
    feature = "v3-compact-pair-state",
    not(feature = "v3-versioned-pair-events")
))]
#[inline(always)]
fn unpack_pair_day(value: PairStateDay) -> u32 {
    if value == u16::MAX {
        u32::MAX
    } else {
        u32::from(value)
    }
}

#[cfg(any(
    not(feature = "v3-compact-pair-state"),
    feature = "v3-versioned-pair-events"
))]
#[inline(always)]
fn unpack_pair_day(value: PairStateDay) -> u32 {
    value
}

#[cfg(all(
    feature = "v3-compact-pair-state",
    not(feature = "v3-versioned-pair-events")
))]
#[inline(always)]
fn pack_pair_context(value: u32) -> PairStateContext {
    if value == u32::MAX {
        return u16::MAX;
    }
    const WIDE_HOSPITAL_BIT: u32 = 1 << 31;
    const COMPACT_HOSPITAL_BIT: u16 = 1 << 15;
    let generation = value & !WIDE_HOSPITAL_BIT;
    assert!(
        generation < u32::from(COMPACT_HOSPITAL_BIT - 1),
        "v3 compact microbiome treatment generation exceeds direct range"
    );
    generation as u16
        | if value & WIDE_HOSPITAL_BIT != 0 {
            COMPACT_HOSPITAL_BIT
        } else {
            0
        }
}

#[cfg(all(
    not(feature = "v3-compact-pair-state"),
    not(feature = "v3-versioned-pair-events")
))]
#[inline(always)]
fn pack_pair_context(value: u32) -> PairStateContext {
    value
}

#[cfg(all(
    feature = "v3-compact-pair-state",
    not(feature = "v3-versioned-pair-events")
))]
#[inline(always)]
fn unpack_pair_context(value: PairStateContext) -> u32 {
    if value == u16::MAX {
        return u32::MAX;
    }
    const WIDE_HOSPITAL_BIT: u32 = 1 << 31;
    const COMPACT_HOSPITAL_BIT: u16 = 1 << 15;
    u32::from(value & !COMPACT_HOSPITAL_BIT)
        | if value & COMPACT_HOSPITAL_BIT != 0 {
            WIDE_HOSPITAL_BIT
        } else {
            0
        }
}

#[cfg(all(
    not(feature = "v3-compact-pair-state"),
    not(feature = "v3-versioned-pair-events")
))]
#[inline(always)]
fn unpack_pair_context(value: PairStateContext) -> u32 {
    value
}

#[cfg(feature = "v3-versioned-pair-events")]
#[inline(always)]
fn advance_schedule_version(version: &mut u16) -> PairScheduleVersion {
    let next = version.wrapping_add(1);
    let wrapped = next == 0;
    *version = if wrapped { 1 } else { next };
    PairScheduleVersion {
        value: *version,
        wrapped,
    }
}

#[cfg(feature = "v3-versioned-pair-events")]
const fn empty_pair_state() -> MicrobiomePairState {
    // Raw zero is NOT a semantic date: an inactive pair has no logical
    // acquisition day. Removal preserves raw payload, so no
    // sentinelled inactive value can be a coherent invariant.
    MicrobiomePairState {
        mask_profile: 0,
        acquired_day: 0,
        clearance_version: 0,
        resistance_version: 0,
    }
}

#[cfg(not(feature = "v3-versioned-pair-events"))]
const fn empty_pair_state() -> MicrobiomePairState {
    MicrobiomePairState {
        mask_profile: 0,
        clearance_due: 0,
        acquired_day: 0,
        resistance_schedule: ResistanceScheduleState { due: 0, context: 0 },
    }
}

/// The record of a pair that `DenseMicrobiomeStore::insert_resolved` has just
/// occupied. It is only ever produced by that insertion, so holding one proves
/// the person/bacterium bounds, occupancy and packing checks already ran for
/// the record it names.
#[cfg(not(feature = "v3-versioned-pair-events"))]
#[derive(Clone, Copy, Debug)]
pub(crate) struct MicrobiomePairSlot(usize);

/// Person-major microbiome state addressed directly by person/bacterium pair.
///
/// The per-person occupancy mask is the only active index. Fields consumed by
/// one lifecycle transaction share a compact record, so random acquisition and
/// scheduled-event accesses do not touch independent cache lines. Pair reads
/// never traverse an inverse map, and removals never move another person's
/// state.
pub(crate) struct DenseMicrobiomeStore {
    people: usize,
    bacteria_count: usize,
    mechanism_mask: u64,
    profile_shift: u32,
    max_profile_id: u32,
    len: usize,
    /// People whose occupancy mask is nonzero. Maintained by the two occupancy
    /// writers, so the daily report never rescans every person's mask.
    occupied_people: usize,
    bacteria_mask_by_person: Vec<u64>,
    pair_state: Vec<MicrobiomePairState>,
}

impl DenseMicrobiomeStore {
    /// Count the pair table's entries. Return `None` if the count or its size in bytes
    /// cannot be represented. This is arithmetic only and allocates nothing.
    pub(crate) fn checked_pair_count(people: usize, bacteria_count: usize) -> Option<usize> {
        let pairs = people.checked_mul(bacteria_count)?;
        Layout::array::<MicrobiomePairState>(pairs)
            .is_ok()
            .then_some(pairs)
    }

    pub(crate) fn new(people: usize, bacteria_count: usize, mechanism_count: usize) -> Self {
        assert!(bacteria_count <= u64::BITS as usize);
        assert!(
            mechanism_count < u64::BITS as usize,
            "v3 dense microbiome masks require space for packed profile IDs"
        );
        let pair_count = Self::checked_pair_count(people, bacteria_count)
            .expect("the organism table is too large for this build to address");
        let mechanism_mask = (1u64 << mechanism_count) - 1;
        let profile_bits = u64::BITS as usize - mechanism_count;
        let max_profile_id = if profile_bits >= u32::BITS as usize {
            u32::MAX - 1
        } else {
            (1u32 << profile_bits) - 1
        };
        Self {
            people,
            bacteria_count,
            mechanism_mask,
            profile_shift: mechanism_count as u32,
            max_profile_id,
            len: 0,
            occupied_people: 0,
            bacteria_mask_by_person: vec![0; people],
            pair_state: vec![empty_pair_state(); pair_count],
        }
    }

    #[inline(always)]
    pub(crate) fn pair(&self, person: usize, bacteria: usize) -> usize {
        debug_assert!(person < self.people);
        debug_assert!(bacteria < self.bacteria_count);
        person * self.bacteria_count + bacteria
    }

    #[inline(always)]
    fn pack_mask_profile(&self, mask: u64, profile: GenotypeProfileId) -> u64 {
        assert_eq!(
            mask & !self.mechanism_mask,
            0,
            "v3 microbiome mask exceeds configured mechanism width"
        );
        assert!(
            profile.is_valid(),
            "cannot pack an invalid genotype profile"
        );
        assert!(
            profile.as_u32() <= self.max_profile_id,
            "v3 microbiome profile ID exceeds packed mask capacity"
        );
        mask | (u64::from(profile.as_u32()) << self.profile_shift)
    }

    #[inline(always)]
    fn unpack_profile(&self, packed: u64) -> GenotypeProfileId {
        GenotypeProfileId::from_u32((packed >> self.profile_shift) as u32)
    }

    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.len
    }

    #[inline]
    pub(crate) fn occupied_people(&self) -> usize {
        self.occupied_people
    }

    #[inline(always)]
    pub(crate) fn contains(&self, person: usize, bacteria: usize) -> bool {
        self.bacteria_mask_by_person[person] & (1u64 << bacteria) != 0
    }

    #[inline(always)]
    pub(crate) fn prefetch_insert_pair(&self, person: usize, bacteria: usize) {
        #[cfg(target_arch = "x86_64")]
        unsafe {
            let pair = self.pair(person, bacteria);
            let address = self.pair_state.as_ptr().add(pair);
            std::arch::asm!(
                "prefetchw [{address}]",
                address = in(reg) address,
                options(nostack, preserves_flags, readonly)
            );
        }

        #[cfg(not(target_arch = "x86_64"))]
        let _ = (person, bacteria);
    }

    /// Request ownership of the cache line holding the LAST byte of the pair's
    /// record. Records are not a divisor of the cache-line size, so a fixed
    /// fraction of them straddle two lines and `prefetch_insert_pair` reaches
    /// only the first. A commit writes the schedule fields at the record's end,
    /// so the look-ahead resolves the whole record span. For a record inside one
    /// line this repeats the first hint. A hint never faults and changes no
    /// architectural state; the address is formed without creating a reference.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn prefetch_insert_pair_tail(&self, person: usize, bacteria: usize) {
        #[cfg(target_arch = "x86_64")]
        {
            let address = self
                .pair_state
                .as_ptr()
                .wrapping_add(self.pair(person, bacteria))
                .cast::<u8>()
                .wrapping_add(std::mem::size_of::<MicrobiomePairState>() - 1);
            // SAFETY: prefetch is a hint that performs no architectural access,
            // and `wrapping_add` forms the address without an in-bounds claim.
            unsafe {
                std::arch::asm!(
                    "prefetchw [{address}]",
                    address = in(reg) address,
                    options(nostack, preserves_flags, readonly)
                );
            }
        }

        #[cfg(not(target_arch = "x86_64"))]
        let _ = (person, bacteria);
    }

    #[inline(always)]
    pub(crate) fn prefetch_insert_occupancy(&self, person: usize) {
        #[cfg(target_arch = "x86_64")]
        unsafe {
            let address = self.bacteria_mask_by_person.as_ptr().add(person);
            std::arch::asm!(
                "prefetchw [{address}]",
                address = in(reg) address,
                options(nostack, preserves_flags, readonly)
            );
        }

        #[cfg(not(target_arch = "x86_64"))]
        let _ = person;
    }

    #[inline(always)]
    pub(crate) fn bacteria_mask(&self, person: usize) -> u64 {
        self.bacteria_mask_by_person[person]
    }

    #[inline]
    pub(crate) fn bacteria_masks(&self) -> &[u64] {
        &self.bacteria_mask_by_person
    }

    #[inline]
    pub(crate) fn first_bacteria(&self, person: usize) -> Option<usize> {
        let mask = self.bacteria_mask_by_person[person];
        (mask != 0).then(|| mask.trailing_zeros() as usize)
    }

    #[inline(always)]
    pub(crate) fn insert(
        &mut self,
        person: usize,
        bacteria: usize,
        mask: u64,
        profile: GenotypeProfileId,
        acquired_day: u32,
        clearance_due: u32,
    ) {
        self.insert_pair(person, bacteria, mask, profile, acquired_day, clearance_due);
    }

    /// `insert`, returning the resolved record of the pair it just occupied.
    /// A commit transaction that owns the new pair finishes the record's
    /// schedule fields through the slot instead of resolving person ×
    /// bacterium again for each field. Validation, failure atomicity and every
    /// stored value are those of `insert`: both run the same body.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn insert_resolved(
        &mut self,
        person: usize,
        bacteria: usize,
        mask: u64,
        profile: GenotypeProfileId,
        acquired_day: u32,
        clearance_due: u32,
    ) -> MicrobiomePairSlot {
        MicrobiomePairSlot(self.insert_pair(
            person,
            bacteria,
            mask,
            profile,
            acquired_day,
            clearance_due,
        ))
    }

    /// `set_resistance_context` for a pair resolved by `insert_resolved`. The
    /// record's stored due day is left exactly as it was.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn set_resolved_resistance_context(
        &mut self,
        slot: MicrobiomePairSlot,
        context: u32,
    ) {
        debug_assert!(self.slot_is_occupied(slot));
        self.pair_state[slot.0].resistance_schedule.context = pack_pair_context(context);
    }

    /// `set_resistance_context` followed by `set_reversion_due` for a pair
    /// resolved by `insert_resolved`, in that order.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn set_resolved_resistance_schedule(
        &mut self,
        slot: MicrobiomePairSlot,
        due: u32,
        context: u32,
    ) {
        debug_assert!(self.slot_is_occupied(slot));
        let schedule = &mut self.pair_state[slot.0].resistance_schedule;
        schedule.context = pack_pair_context(context);
        schedule.due = pack_pair_due(due);
    }

    /// Debug-only witness that a slot still names an occupied pair of this store.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    fn slot_is_occupied(&self, slot: MicrobiomePairSlot) -> bool {
        slot.0 < self.pair_state.len()
            && self.contains(slot.0 / self.bacteria_count, slot.0 % self.bacteria_count)
    }

    #[inline(always)]
    fn insert_pair(
        &mut self,
        person: usize,
        bacteria: usize,
        mask: u64,
        profile: GenotypeProfileId,
        acquired_day: u32,
        clearance_due: u32,
    ) -> usize {
        assert!(!self.contains(person, bacteria));
        // Validate each packed value before changing occupancy, length or
        // any pair payload. Only after all packed values exist may the commit
        // mutate the store.
        let packed = self.pack_mask_profile(mask, profile);
        let packed_day = pack_pair_observed_day(acquired_day);
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        let packed_due = pack_pair_due(clearance_due);
        #[cfg(feature = "v3-versioned-pair-events")]
        let _ = clearance_due;
        let pair = self.pair(person, bacteria);
        let occupancy = &mut self.bacteria_mask_by_person[person];
        self.occupied_people += usize::from(*occupancy == 0);
        *occupancy |= 1u64 << bacteria;
        let state = &mut self.pair_state[pair];
        state.mask_profile = packed;
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        {
            state.clearance_due = packed_due;
        }
        state.acquired_day = packed_day;
        // The epoch's new-pair phase initializes resistance due/context before either is read.
        self.len += 1;
        pair
    }

    #[inline(always)]
    pub(crate) fn remove(&mut self, person: usize, bacteria: usize) -> GenotypeProfileId {
        assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        let profile = self.unpack_profile(self.pair_state[pair].mask_profile);
        self.remove_known_pair(person, bacteria);
        profile
    }

    #[inline(always)]
    pub(crate) fn remove_known_pair(&mut self, person: usize, bacteria: usize) {
        debug_assert!(self.contains(person, bacteria));
        let occupancy = &mut self.bacteria_mask_by_person[person];
        *occupancy &= !(1u64 << bacteria);
        self.occupied_people -= usize::from(*occupancy == 0);
        self.len -= 1;
    }

    #[inline(always)]
    pub(crate) fn mask(&self, person: usize, bacteria: usize) -> u64 {
        debug_assert!(self.contains(person, bacteria));
        self.pair_state[self.pair(person, bacteria)].mask_profile & self.mechanism_mask
    }

    #[inline(always)]
    pub(crate) fn packed_mask_profile(&self, person: usize, bacteria: usize) -> u64 {
        debug_assert!(self.contains(person, bacteria));
        self.pair_state[self.pair(person, bacteria)].mask_profile
    }

    #[inline(always)]
    pub(crate) fn mask_profile(&self, person: usize, bacteria: usize) -> (u64, GenotypeProfileId) {
        let packed = self.packed_mask_profile(person, bacteria);
        (packed & self.mechanism_mask, self.unpack_profile(packed))
    }

    #[inline(always)]
    #[cfg(test)]
    pub(crate) fn set_mask(&mut self, person: usize, bacteria: usize, mask: u64) {
        debug_assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        debug_assert_eq!(mask & !self.mechanism_mask, 0);
        self.pair_state[pair].mask_profile =
            (self.pair_state[pair].mask_profile & !self.mechanism_mask) | mask;
    }

    #[inline(always)]
    #[cfg(any(test, debug_assertions))]
    pub(crate) fn profile(&self, person: usize, bacteria: usize) -> GenotypeProfileId {
        debug_assert!(self.contains(person, bacteria));
        self.unpack_profile(self.pair_state[self.pair(person, bacteria)].mask_profile)
    }

    #[inline(always)]
    #[cfg(test)]
    pub(crate) fn set_profile(
        &mut self,
        person: usize,
        bacteria: usize,
        profile: GenotypeProfileId,
    ) {
        debug_assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        let mask = self.pair_state[pair].mask_profile & self.mechanism_mask;
        self.pair_state[pair].mask_profile = self.pack_mask_profile(mask, profile);
    }

    #[inline(always)]
    pub(crate) fn set_mask_profile(
        &mut self,
        person: usize,
        bacteria: usize,
        mask: u64,
        profile: GenotypeProfileId,
    ) {
        debug_assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        self.pair_state[pair].mask_profile = self.pack_mask_profile(mask, profile);
    }

    #[inline(always)]
    pub(crate) fn acquired_day(&self, person: usize, bacteria: usize) -> u32 {
        debug_assert!(self.contains(person, bacteria));
        unpack_pair_day(self.pair_state[self.pair(person, bacteria)].acquired_day)
    }

    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn set_clearance_due(&mut self, person: usize, bacteria: usize, due: u32) {
        debug_assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        self.pair_state[pair].clearance_due = pack_pair_due(due);
    }

    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn profile_if_clearance_due(
        &self,
        person: usize,
        bacteria: usize,
        timestep: u32,
    ) -> Option<GenotypeProfileId> {
        debug_assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        let state = self.pair_state[pair];
        (unpack_pair_day(state.clearance_due) == timestep)
            .then(|| self.unpack_profile(state.mask_profile))
    }

    /// Expose the exact stored clearance due time for test snapshots.
    #[cfg(all(test, not(feature = "v3-versioned-pair-events")))]
    #[inline(always)]
    pub(crate) fn clearance_due(&self, person: usize, bacteria: usize) -> u32 {
        debug_assert!(self.contains(person, bacteria));
        unpack_pair_day(self.pair_state[self.pair(person, bacteria)].clearance_due)
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline(always)]
    pub(crate) fn replace_clearance_schedule(
        &mut self,
        person: usize,
        bacteria: usize,
    ) -> PairScheduleVersion {
        debug_assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        advance_schedule_version(&mut self.pair_state[pair].clearance_version)
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline(always)]
    pub(crate) fn profile_if_clearance_version(
        &self,
        person: usize,
        bacteria: usize,
        version: u16,
    ) -> Option<GenotypeProfileId> {
        debug_assert!(self.contains(person, bacteria));
        let state = self.pair_state[self.pair(person, bacteria)];
        (state.clearance_version == version).then(|| self.unpack_profile(state.mask_profile))
    }

    #[inline(always)]
    pub(crate) fn prefetch_clearance_state(&self, person: usize, bacteria: usize) {
        #[cfg(target_arch = "x86_64")]
        unsafe {
            use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};

            let pair = self.pair(person, bacteria);
            _mm_prefetch(
                self.bacteria_mask_by_person.as_ptr().add(person).cast(),
                _MM_HINT_T0,
            );
            _mm_prefetch(self.pair_state.as_ptr().add(pair).cast(), _MM_HINT_T0);
        }

        #[cfg(not(target_arch = "x86_64"))]
        let _ = (person, bacteria);
    }

    #[inline(never)]
    pub(crate) fn prefetch_progression_person(&self, person: usize) {
        debug_assert!(person < self.people);

        #[cfg(target_arch = "x86_64")]
        unsafe {
            use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};

            let pair = person * self.bacteria_count;
            _mm_prefetch(
                self.bacteria_mask_by_person.as_ptr().add(person).cast(),
                _MM_HINT_T0,
            );
            for offset in (0..self.bacteria_count).step_by(2) {
                _mm_prefetch(
                    self.pair_state.as_ptr().add(pair + offset).cast(),
                    _MM_HINT_T0,
                );
            }
        }

        #[cfg(not(target_arch = "x86_64"))]
        let _ = person;
    }

    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn reversion_due(&self, person: usize, bacteria: usize) -> u32 {
        debug_assert!(self.contains(person, bacteria));
        unpack_pair_day(
            self.pair_state[self.pair(person, bacteria)]
                .resistance_schedule
                .due,
        )
    }

    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn set_reversion_due(&mut self, person: usize, bacteria: usize, due: u32) {
        debug_assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        self.pair_state[pair].resistance_schedule.due = pack_pair_due(due);
    }

    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn resistance_context(&self, person: usize, bacteria: usize) -> u32 {
        debug_assert!(self.contains(person, bacteria));
        unpack_pair_context(
            self.pair_state[self.pair(person, bacteria)]
                .resistance_schedule
                .context,
        )
    }

    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn resistance_schedule(&self, person: usize, bacteria: usize) -> (u32, u32) {
        debug_assert!(self.contains(person, bacteria));
        let state = self.pair_state[self.pair(person, bacteria)].resistance_schedule;
        (
            unpack_pair_day(state.due),
            unpack_pair_context(state.context),
        )
    }

    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn set_resistance_context(&mut self, person: usize, bacteria: usize, context: u32) {
        debug_assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        self.pair_state[pair].resistance_schedule.context = pack_pair_context(context);
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline(always)]
    pub(crate) fn replace_resistance_schedule(
        &mut self,
        person: usize,
        bacteria: usize,
    ) -> PairScheduleVersion {
        debug_assert!(self.contains(person, bacteria));
        let pair = self.pair(person, bacteria);
        advance_schedule_version(&mut self.pair_state[pair].resistance_version)
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline(always)]
    pub(crate) fn resistance_version_matches(
        &self,
        person: usize,
        bacteria: usize,
        version: u16,
    ) -> bool {
        debug_assert!(self.contains(person, bacteria));
        self.pair_state[self.pair(person, bacteria)].resistance_version == version
    }

    /// Expose the schedule ownership version counters for test snapshots.
    #[cfg(all(test, feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn clearance_version(&self, person: usize, bacteria: usize) -> u16 {
        debug_assert!(self.contains(person, bacteria));
        self.pair_state[self.pair(person, bacteria)].clearance_version
    }

    /// See `clearance_version`.
    #[cfg(all(test, feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    pub(crate) fn resistance_version(&self, person: usize, bacteria: usize) -> u16 {
        debug_assert!(self.contains(person, bacteria));
        self.pair_state[self.pair(person, bacteria)].resistance_version
    }

    #[cfg(any(test, debug_assertions))]
    pub(crate) fn assert_invariants(&self) {
        let mut count = 0usize;
        let mut occupied_people = 0usize;
        for person in 0..self.people {
            let mask = self.bacteria_mask_by_person[person];
            count += mask.count_ones() as usize;
            occupied_people += usize::from(mask != 0);
        }
        assert_eq!(count, self.len);
        assert_eq!(
            occupied_people, self.occupied_people,
            "maintained occupied-people count diverged from the occupancy masks"
        );
        for person in 0..self.people {
            let mut bacteria_mask = self.bacteria_mask_by_person[person];
            while bacteria_mask != 0 {
                let bacteria = bacteria_mask.trailing_zeros() as usize;
                bacteria_mask &= bacteria_mask - 1;
                assert!(self.profile(person, bacteria).is_valid());
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pair_state_has_expected_compact_footprint() {
        assert_eq!(
            std::mem::size_of::<MicrobiomePairState>(),
            if cfg!(any(
                feature = "v3-compact-pair-state",
                feature = "v3-versioned-pair-events"
            )) {
                16
            } else {
                24
            }
        );
        assert_eq!(std::mem::align_of::<MicrobiomePairState>(), 8);
    }

    #[test]
    fn pair_table_size_is_checked_without_allocating() {
        let count = DenseMicrobiomeStore::checked_pair_count;
        assert_eq!(count(102_261_126, 42), Some(4_294_967_292));
        // The first product overflows. The second does not, but its size in bytes does.
        assert_eq!(count(usize::MAX, 42), None);
        assert_eq!(count(isize::MAX as usize, 1), None);
    }

    #[test]
    fn inactive_pairs_have_no_logical_date_and_removal_preserves_payload() {
        let mut store = DenseMicrobiomeStore::new(2, 2, 46);
        let profile = GenotypeProfileId::from_u32(1);
        let pair = store.pair(0, 0);
        // Fresh inactive raw payload starts all zero; it carries no logical
        // date or schedule because occupancy alone gives logical meaning.
        assert!(!store.contains(0, 0));
        assert_eq!(store.bacteria_mask_by_person[0] & 1, 0);
        assert_eq!(store.len(), 0);
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        assert_eq!(
            (
                store.pair_state[pair].mask_profile,
                store.pair_state[pair].clearance_due,
                store.pair_state[pair].acquired_day,
                store.pair_state[pair].resistance_schedule.due,
                store.pair_state[pair].resistance_schedule.context,
            ),
            (0, 0, 0, 0, 0),
            "the fresh inactive raw tuple is all zero"
        );
        #[cfg(feature = "v3-versioned-pair-events")]
        assert_eq!(
            (
                store.pair_state[pair].mask_profile,
                store.pair_state[pair].acquired_day,
                store.pair_state[pair].clearance_version,
                store.pair_state[pair].resistance_version,
            ),
            (0, 0, 0, 0),
            "the fresh inactive raw tuple is all zero"
        );

        // Insert a nontrivial pair and populate every cfg-specific raw
        // schedule field. Active occupancy is asserted before every logical
        // accessor below.
        store.insert(0, 0, 1, profile, 7, 11);
        assert!(store.contains(0, 0));
        assert_eq!(store.len(), 1);
        assert_eq!(store.acquired_day(0, 0), 7);
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        {
            store.set_reversion_due(0, 0, 13);
            store.set_resistance_context(0, 0, 3);
        }
        #[cfg(feature = "v3-versioned-pair-events")]
        {
            // Advance both ownership counters to nonzero values.
            let clearance_version = store.replace_clearance_schedule(0, 0);
            let resistance_version = store.replace_resistance_schedule(0, 0);
            assert_ne!(clearance_version.value, 0);
            assert_ne!(resistance_version.value, 0);
        }
        assert_eq!(store.bacteria_mask_by_person[0] & 1, 1);

        // Capture the complete cfg-specific raw tuple, occupancy, and
        // length.
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        let raw_tuple = (
            store.pair_state[pair].mask_profile,
            store.pair_state[pair].clearance_due,
            store.pair_state[pair].acquired_day,
            store.pair_state[pair].resistance_schedule.due,
            store.pair_state[pair].resistance_schedule.context,
        );
        #[cfg(feature = "v3-versioned-pair-events")]
        let raw_tuple = (
            store.pair_state[pair].mask_profile,
            store.pair_state[pair].acquired_day,
            store.pair_state[pair].clearance_version,
            store.pair_state[pair].resistance_version,
        );
        // Immediately pin the captured raw tuple to the independent exact
        // literal for this lane, so a no-op or broken writer that leaves
        // every raw field zero cannot pass: mask 1 with profile 1 packs to
        // the exact `mask_profile` literal, and every schedule field is the
        // exact inserted/advanced value. Never derived from the observed
        // store.
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        assert_eq!(
            raw_tuple,
            (0x0000_4000_0000_0001, 11, 7, 13, 3),
            "the non-versioned raw tuple is the independent exact literal"
        );
        #[cfg(feature = "v3-versioned-pair-events")]
        assert_eq!(
            raw_tuple,
            (0x0000_4000_0000_0001, 7, 1, 1),
            "the versioned raw tuple is the independent exact literal"
        );
        let occupancy_before = store.bacteria_mask_by_person[0];
        let len_before = store.len();

        // Remove exactly once: only occupancy and length change; the
        // complete raw tuple remains field-for-field identical. Removal does
        // not clear, zero, or sentinel-fill raw payload. No logical
        // active-only accessor is called while the pair is inactive.
        store.remove(0, 0);
        assert!(!store.contains(0, 0));
        assert_eq!(store.len(), len_before - 1);
        assert_eq!(store.bacteria_mask_by_person[0] & 1, 0);
        assert_eq!(store.bacteria_mask_by_person[0], occupancy_before & !1);
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        assert_eq!(
            (
                store.pair_state[pair].mask_profile,
                store.pair_state[pair].clearance_due,
                store.pair_state[pair].acquired_day,
                store.pair_state[pair].resistance_schedule.due,
                store.pair_state[pair].resistance_schedule.context,
            ),
            raw_tuple,
            "the complete raw tuple is field-for-field unchanged by removal"
        );
        #[cfg(feature = "v3-versioned-pair-events")]
        assert_eq!(
            (
                store.pair_state[pair].mask_profile,
                store.pair_state[pair].acquired_day,
                store.pair_state[pair].clearance_version,
                store.pair_state[pair].resistance_version,
            ),
            raw_tuple,
            "the complete raw tuple is field-for-field unchanged by removal"
        );

        // Separate explicit reinsert/remove cycles in both orders: insertion
        // overwrites the stale raw acquisition day with the new logical
        // value, whether day zero or the missing sentinel. Active occupancy
        // is asserted before every logical accessor; exactly one removal
        // happens per cycle.
        store.insert(0, 0, 1, profile, 0, u32::MAX);
        assert!(store.contains(0, 0));
        assert_eq!(store.acquired_day(0, 0), 0);
        store.remove(0, 0);
        assert!(!store.contains(0, 0));
        let stale_day = store.pair_state[pair].acquired_day;
        store.insert(
            0,
            0,
            1,
            profile,
            MISSING_MICROBIOME_ACQUISITION_DAY,
            u32::MAX,
        );
        assert!(store.contains(0, 0));
        assert_eq!(store.acquired_day(0, 0), MISSING_MICROBIOME_ACQUISITION_DAY);
        assert_ne!(
            store.pair_state[pair].acquired_day, stale_day,
            "insertion overwrites the stale raw day with the missing sentinel"
        );
        store.remove(0, 0);
        assert!(!store.contains(0, 0));
        let stale_day = store.pair_state[pair].acquired_day;
        store.insert(0, 0, 1, profile, 0, u32::MAX);
        assert!(store.contains(0, 0));
        assert_eq!(store.acquired_day(0, 0), 0);
        assert_ne!(
            store.pair_state[pair].acquired_day, stale_day,
            "insertion overwrites the stale sentinel with logical day zero"
        );
        store.remove(0, 0);
        assert!(!store.contains(0, 0));
    }

    #[test]
    fn day_zero_and_missing_acquisition_days_are_distinct() {
        let mut store = DenseMicrobiomeStore::new(1, 2, 46);
        let profile = GenotypeProfileId::from_u32(1);
        store.insert(0, 0, 1, profile, 0, u32::MAX);
        store.insert(
            0,
            1,
            1,
            profile,
            MISSING_MICROBIOME_ACQUISITION_DAY,
            u32::MAX,
        );
        assert_eq!(
            store.acquired_day(0, 0),
            0,
            "day-zero insertion must read back day zero"
        );
        assert_eq!(
            store.acquired_day(0, 1),
            MISSING_MICROBIOME_ACQUISITION_DAY,
            "missing insertion must read back the missing sentinel"
        );
    }

    #[test]
    fn acquisition_day_from_timestep_binds_representation_boundaries() {
        fn panics_with_token(timestep: u64) -> String {
            let result = std::panic::catch_unwind(|| acquisition_day_from_timestep(timestep));
            let error = result.expect_err("the invalid timestep must be rejected");
            error
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| {
                    error
                        .downcast_ref::<&'static str>()
                        .map(|text| text.to_string())
                })
                .unwrap_or_default()
        }

        assert_eq!(acquisition_day_from_timestep(0), 0);
        assert_eq!(acquisition_day_from_timestep(25_550), 25_550);
        #[cfg(all(
            feature = "v3-compact-pair-state",
            not(feature = "v3-versioned-pair-events")
        ))]
        {
            assert_eq!(acquisition_day_from_timestep(65_534), 65_534);
            for invalid in [65_535u64, u64::from(u32::MAX), u64::from(u32::MAX) + 1] {
                let message = panics_with_token(invalid);
                assert!(
                    message.contains("v3 acquisition-day representation guard"),
                    "{message}"
                );
            }
        }
        #[cfg(not(all(
            feature = "v3-compact-pair-state",
            not(feature = "v3-versioned-pair-events")
        )))]
        {
            assert_eq!(
                acquisition_day_from_timestep(u64::from(u32::MAX) - 1),
                u32::MAX - 1
            );
            for invalid in [u64::from(u32::MAX), u64::from(u32::MAX) + 1] {
                let message = panics_with_token(invalid);
                assert!(
                    message.contains("v3 acquisition-day representation guard"),
                    "{message}"
                );
            }
        }
    }

    #[test]
    fn insert_is_failure_atomic_from_stale_pair_state() {
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        fn pair_payload(store: &DenseMicrobiomeStore, pair: usize) -> (u64, u32, u32, u32, u32) {
            let state = store.pair_state[pair];
            (
                state.mask_profile,
                unpack_pair_day(state.acquired_day),
                unpack_pair_day(state.clearance_due),
                unpack_pair_day(state.resistance_schedule.due),
                unpack_pair_context(state.resistance_schedule.context),
            )
        }

        #[cfg(feature = "v3-versioned-pair-events")]
        fn pair_payload(store: &DenseMicrobiomeStore, pair: usize) -> (u64, u32, u16, u16) {
            let state = store.pair_state[pair];
            (
                state.mask_profile,
                state.acquired_day,
                state.clearance_version,
                state.resistance_version,
            )
        }

        fn panic_message(error: Box<dyn std::any::Any + Send>) -> String {
            error
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| {
                    error
                        .downcast_ref::<&'static str>()
                        .map(|text| text.to_string())
                })
                .unwrap_or_default()
        }

        let mut store = DenseMicrobiomeStore::new(1, 1, 46);
        let profile = GenotypeProfileId::from_u32(7);
        // Non-default stale pair state: occupy, then remove — removal
        // preserves payload and generation state.
        store.insert(0, 0, 0x1234_5678, profile, 11, 12);
        #[cfg(feature = "v3-versioned-pair-events")]
        {
            store.replace_clearance_schedule(0, 0);
            store.replace_resistance_schedule(0, 0);
        }
        store.remove(0, 0);
        let pair = store.pair(0, 0);
        let occupancy_before = store.bacteria_mask_by_person[0];
        let len_before = store.len();
        let payload_before = pair_payload(&store, pair);
        let assert_unchanged = |store: &DenseMicrobiomeStore| {
            assert_eq!(store.bacteria_mask_by_person[0], occupancy_before);
            assert_eq!(store.len(), len_before);
            assert_eq!(pair_payload(store, pair), payload_before);
        };
        let assert_rejected = |mask: u64,
                               profile: GenotypeProfileId,
                               day: u32,
                               due: u32,
                               token: &str,
                               store: &mut DenseMicrobiomeStore| {
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                store.insert(0, 0, mask, profile, day, due);
            }));
            let error = result.expect_err("the invalid insert must be rejected");
            let message = panic_message(error);
            assert!(
                message.contains(token),
                "panic message must contain {token:?}: {message}"
            );
            assert_unchanged(store);
        };

        assert_rejected(
            1u64 << 63,
            profile,
            11,
            12,
            "v3 microbiome mask exceeds configured mechanism width",
            &mut store,
        );
        assert_rejected(
            0x1234,
            GenotypeProfileId::INVALID,
            11,
            12,
            "cannot pack an invalid genotype profile",
            &mut store,
        );
        assert_rejected(
            0x1234,
            GenotypeProfileId::from_u32(1 << 18),
            11,
            12,
            "v3 microbiome profile ID exceeds packed mask capacity",
            &mut store,
        );
        #[cfg(all(
            feature = "v3-compact-pair-state",
            not(feature = "v3-versioned-pair-events")
        ))]
        assert_rejected(
            0x1234,
            profile,
            65_535,
            12,
            "v3 compact microbiome pair day exceeds direct range",
            &mut store,
        );

        // A later valid insertion still commits normally.
        store.insert(0, 0, 0x4321, profile, 0, u32::MAX);
        assert!(store.contains(0, 0));
        assert_eq!(store.len(), 1);
        assert_eq!(store.acquired_day(0, 0), 0);
        assert_eq!(store.mask(0, 0), 0x4321);
    }

    #[test]
    fn pack_unpack_distinguishes_day_zero_from_missing() {
        assert_eq!(unpack_pair_day(pack_pair_observed_day(0)), 0);
        assert_eq!(
            unpack_pair_day(pack_pair_observed_day(MISSING_MICROBIOME_ACQUISITION_DAY)),
            MISSING_MICROBIOME_ACQUISITION_DAY
        );
        assert_ne!(
            pack_pair_observed_day(0),
            pack_pair_observed_day(MISSING_MICROBIOME_ACQUISITION_DAY),
            "the stored forms of day zero and missing must differ"
        );
        #[cfg(all(
            feature = "v3-compact-pair-state",
            not(feature = "v3-versioned-pair-events")
        ))]
        {
            assert_eq!(pack_pair_observed_day(0), 0u16);
            assert_eq!(
                pack_pair_observed_day(MISSING_MICROBIOME_ACQUISITION_DAY),
                u16::MAX
            );
            assert_eq!(pack_pair_observed_day(65_534), 65_534u16);
        }
    }

    #[cfg(all(
        feature = "v3-compact-pair-state",
        not(feature = "v3-versioned-pair-events")
    ))]
    #[test]
    #[should_panic(expected = "exceeds direct range")]
    fn compact_day_65535_remains_reserved() {
        let _ = pack_pair_observed_day(65_535);
    }

    #[test]
    fn pair_state_words_round_trip_scientific_sentinels_and_context() {
        for day in [0, 1, 25_550, 35_040, u32::MAX] {
            assert_eq!(unpack_pair_day(pack_pair_observed_day(day)), day);
        }
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        {
            for due in [0, 1, 25_550, 35_040, 65_534] {
                assert_eq!(unpack_pair_day(pack_pair_due(due)), due);
            }
            for due in [65_535, 100_000, u32::MAX] {
                assert_eq!(
                    unpack_pair_day(pack_pair_due(due)),
                    if cfg!(feature = "v3-compact-pair-state") {
                        u32::MAX
                    } else {
                        due
                    }
                );
            }
            for context in [0, 1, 12_345, 1 << 31, (1 << 31) | 12_345, u32::MAX] {
                assert_eq!(unpack_pair_context(pack_pair_context(context)), context);
            }
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[test]
    fn schedule_versions_reserve_zero_and_report_wrap_for_wheel_purge() {
        let mut store = DenseMicrobiomeStore::new(1, 1, 46);
        store.insert(0, 0, 0, GenotypeProfileId::from_u32(1), 100_000, u32::MAX);
        assert_eq!(store.acquired_day(0, 0), 100_000);
        assert_eq!(store.replace_clearance_schedule(0, 0).value, 1);
        assert_eq!(store.replace_resistance_schedule(0, 0).value, 1);
        store.pair_state[0].clearance_version = u16::MAX;
        store.pair_state[0].resistance_version = u16::MAX;
        assert_eq!(
            store.replace_clearance_schedule(0, 0),
            PairScheduleVersion {
                value: 1,
                wrapped: true
            }
        );
        assert_eq!(
            store.replace_resistance_schedule(0, 0),
            PairScheduleVersion {
                value: 1,
                wrapped: true
            }
        );
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[test]
    fn removal_and_reinsertion_invalidates_prior_pair_generations() {
        let mut store = DenseMicrobiomeStore::new(1, 1, 46);
        let profile = GenotypeProfileId::from_u32(1);
        store.insert(0, 0, 0, profile, 10, u32::MAX);
        let old_clearance = store.replace_clearance_schedule(0, 0).value;
        let old_resistance = store.replace_resistance_schedule(0, 0).value;
        store.remove(0, 0);

        store.insert(0, 0, 0, profile, 20, u32::MAX);
        let new_clearance = store.replace_clearance_schedule(0, 0).value;
        let new_resistance = store.replace_resistance_schedule(0, 0).value;
        assert_ne!(new_clearance, old_clearance);
        assert_ne!(new_resistance, old_resistance);
        assert_eq!(
            store.profile_if_clearance_version(0, 0, old_clearance),
            None
        );
        assert!(!store.resistance_version_matches(0, 0, old_resistance));
        assert_eq!(
            store.profile_if_clearance_version(0, 0, new_clearance),
            Some(profile)
        );
        assert!(store.resistance_version_matches(0, 0, new_resistance));
    }

    #[test]
    fn insert_remove_preserves_pair_state_and_occupancy() {
        let mut store = DenseMicrobiomeStore::new(8, 5, 46);
        let profile = GenotypeProfileId::from_u32(7);
        store.insert(1, 2, 7, profile, 11, 12);
        store.insert(4, 2, 17, profile, 21, 22);
        store.insert(1, 3, 27, profile, 31, 32);

        assert_eq!(store.occupied_people(), 2);
        assert_eq!(store.bacteria_mask(1), (1 << 2) | (1 << 3));
        assert_eq!(store.mask(4, 2), 17);
        assert_eq!(store.remove(1, 2), profile);
        assert!(!store.contains(1, 2));
        assert_eq!(store.occupied_people(), 2);
        assert_eq!(store.mask(4, 2), 17);

        let replacement = GenotypeProfileId::from_u32(1234);
        store.set_mask(4, 2, 0x2345_6789_ABCD);
        store.set_profile(4, 2, replacement);
        assert_eq!(store.mask(4, 2), 0x2345_6789_ABCD);
        assert_eq!(store.profile(4, 2), replacement);
    }

    #[test]
    fn occupied_people_counts_only_first_and_last_bacterium_transitions() {
        // `assert_invariants` recounts the masks, so every step also compares
        // the maintained count with the scan it replaced.
        fn check(store: &DenseMicrobiomeStore, occupied_people: usize) {
            store.assert_invariants();
            assert_eq!(store.occupied_people(), occupied_people);
        }

        let mut store = DenseMicrobiomeStore::new(3, 4, 46);
        let profile = GenotypeProfileId::from_u32(1);
        check(&store, 0);
        store.insert(0, 0, 0, profile, 1, 11);
        check(&store, 1);
        store.insert(0, 3, 0, profile, 1, 11);
        check(&store, 1);
        store.insert(2, 3, 0, profile, 1, 11);
        check(&store, 2);
        store.remove(0, 0);
        check(&store, 2);
        store.remove_known_pair(0, 3);
        check(&store, 1);
        store.insert(0, 3, 0, profile, 2, 12);
        check(&store, 2);
    }

    // The resolved-slot writers are the addressed writers minus the repeated
    // person × bacterium resolution: from the same stale record both leave the
    // identical raw tuple, occupancy and length, including the stale due day a
    // context-only (dynamic) new pair must not overwrite.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[test]
    fn resolved_slot_writers_match_the_addressed_writers_from_stale_state() {
        let profile = GenotypeProfileId::from_u32(7);
        let raw = |store: &DenseMicrobiomeStore, pair: usize| {
            let state = store.pair_state[pair];
            (
                state.mask_profile,
                state.clearance_due,
                state.acquired_day,
                state.resistance_schedule.due,
                state.resistance_schedule.context,
            )
        };
        // Non-default stale payload in the target record and a live neighbour.
        let stale_store = || {
            let mut store = DenseMicrobiomeStore::new(3, 5, 46);
            store.insert(1, 3, 0x55, profile, 9, 10);
            store.set_resistance_context(1, 3, 21);
            store.set_reversion_due(1, 3, 22);
            store.remove(1, 3);
            store.insert(1, 4, 0x66, profile, 3, 4);
            store.set_resistance_context(1, 4, 31);
            store.set_reversion_due(1, 4, 32);
            store
        };
        let pair = stale_store().pair(1, 3);
        let neighbour = stale_store().pair(1, 4);

        // Scheduled new pair: context then due.
        let mut addressed = stale_store();
        addressed.insert(1, 3, 0x1234, profile, 40, 41);
        addressed.set_clearance_due(1, 3, 41);
        addressed.set_resistance_context(1, 3, 5);
        addressed.set_reversion_due(1, 3, 77);
        let mut resolved = stale_store();
        let slot = resolved.insert_resolved(1, 3, 0x1234, profile, 40, 41);
        assert_eq!(slot.0, pair, "the slot names the inserted pair's record");
        resolved.set_resolved_resistance_schedule(slot, 77, 5);
        assert_eq!(raw(&resolved, pair), raw(&addressed, pair));
        assert_eq!(raw(&resolved, neighbour), raw(&addressed, neighbour));
        assert_eq!(resolved.bacteria_masks(), addressed.bacteria_masks());
        assert_eq!(resolved.len(), addressed.len());
        assert_eq!(resolved.clearance_due(1, 3), 41);
        assert_eq!(resolved.acquired_day(1, 3), 40);
        assert_eq!(resolved.mask(1, 3), 0x1234);
        assert_eq!(resolved.resistance_schedule(1, 3), (77, 5));

        // Context-only new pair: the stale due day is retained, never rewritten.
        let mut addressed = stale_store();
        addressed.insert(1, 3, 0x1234, profile, 40, 41);
        addressed.set_resistance_context(1, 3, u32::MAX);
        let mut resolved = stale_store();
        let slot = resolved.insert_resolved(1, 3, 0x1234, profile, 40, 41);
        resolved.set_resolved_resistance_context(slot, u32::MAX);
        assert_eq!(raw(&resolved, pair), raw(&addressed, pair));
        assert_eq!(raw(&resolved, neighbour), raw(&addressed, neighbour));
        assert_eq!(resolved.resistance_schedule(1, 3), (22, u32::MAX));
    }
}
