use crate::engine_v3::state::AlignedColumn;

const WORD_BITS: usize = u64::BITS as usize;
// A block holds 128 bytes of words. Keep its cumulative
// end rank inside one superblock. All 16 end ranks fit in two SSE2
// vectors, and even a full superblock fits in a positive signed i16.
const WORDS_PER_BLOCK: usize = 16;
const BLOCKS_PER_SUPERBLOCK: usize = 16;
const _: () = assert!(WORD_BITS * WORDS_PER_BLOCK * BLOCKS_PER_SUPERBLOCK <= u16::MAX as usize);
const NO_MECHANISM_PLANE: u16 = u16::MAX;
type BlockEnds = [u16; BLOCKS_PER_SUPERBLOCK];

#[inline(always)]
fn shift_block_ends(ends: &mut BlockEnds, first: usize, insert: bool) {
    // The caller changes exactly one valid bit. On removal every suffix
    // rank includes that bit. On insertion there is room in every suffix.
    // Include the padding slots so the final group follows the same rule.
    let start = if first == 0 { 0 } else { ends[first - 1] };
    let count = usize::from(ends[first] - start);
    if insert {
        assert!(
            count < WORD_BITS * WORDS_PER_BLOCK,
            "v3 HGT donor block count overflow"
        );
    } else {
        assert!(count != 0, "v3 HGT donor block count underflow");
    }
    let delta = if insert { 1 } else { u16::MAX };
    for (lane, value) in ends.iter_mut().enumerate() {
        *value = value.wrapping_add(if lane >= first { delta } else { 0 });
    }
}

#[inline(always)]
fn select_block(ends: &BlockEnds, ordinal: u32) -> usize {
    debug_assert!(ordinal < u32::from(ends[BLOCKS_PER_SUPERBLOCK - 1]));
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::*;
        // The loads and packed comparison below require exactly two groups
        // of eight lanes. A different directory width needs a new selector.
        const _: () = assert!(BLOCKS_PER_SUPERBLOCK == 16);
        const _: () =
            assert!(WORD_BITS * WORDS_PER_BLOCK * BLOCKS_PER_SUPERBLOCK <= i16::MAX as usize);
        // SAFETY: SSE2 is baseline on x86-64. Each load covers eight
        // initialized u16s, and all ranks are nonnegative as signed i16s.
        let mask = unsafe {
            let rank = _mm_set1_epi16(ordinal as i16);
            let lo = _mm_loadu_si128(ends.as_ptr().cast());
            let hi = _mm_loadu_si128(ends.as_ptr().add(8).cast());
            _mm_movemask_epi8(_mm_packs_epi16(
                _mm_cmpgt_epi16(lo, rank),
                _mm_cmpgt_epi16(hi, rank),
            )) as u32
        };
        mask.trailing_zeros() as usize
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        ends.iter()
            .position(|&end| u32::from(end) > ordinal)
            .expect("v3 HGT donor superblock has no covering block")
    }
}

/// Select the person at `ordinal` in ascending order using the bitplane's
/// block and superblock counts. The transition-maintained donor index
/// defines membership at the start of the phase.
#[inline]
fn select_one_plane(
    words: &[u64],
    block_counts: &[u16],
    superblock_counts: &[u32],
    plane_count: u32,
    ordinal: usize,
) -> Option<u32> {
    if ordinal >= plane_count as usize {
        return None;
    }
    let mut remaining = ordinal as u32;
    for (superblock_idx, &count) in superblock_counts.iter().enumerate() {
        if remaining >= count {
            remaining -= count;
            continue;
        }
        let first_block = superblock_idx * BLOCKS_PER_SUPERBLOCK;
        let ends: &BlockEnds = block_counts[first_block..first_block + BLOCKS_PER_SUPERBLOCK]
            .try_into()
            .expect("v3 HGT donor block directory width");
        let block = select_block(ends, remaining);
        if block > 0 {
            remaining -= u32::from(ends[block - 1]);
        }
        let first_word = (first_block + block) * WORDS_PER_BLOCK;
        let final_word = (first_word + WORDS_PER_BLOCK).min(words.len());
        let offset = select_in_block(&words[first_word..final_word], remaining);
        return Some((first_word * WORD_BITS + offset) as u32);
    }
    unreachable!("v3 HGT donor plane count diverged from its superblocks");
}

// Inline the word scan into the selected implementation so that count_ones
// can use POPCNT even when the rest of the binary targets generic x86-64.
#[inline(always)]
fn locate_word(words: &[u64], mut remaining: u32) -> (usize, u64, u32) {
    for (index, &bits) in words.iter().enumerate() {
        let count = bits.count_ones();
        if remaining < count {
            return (index, bits, remaining);
        }
        remaining -= count;
    }
    unreachable!("v3 HGT donor block count diverged from its bitplane");
}

#[inline]
fn select_in_block_portable(words: &[u64], ordinal: u32) -> usize {
    let (index, mut bits, rank) = locate_word(words, ordinal);
    for _ in 0..rank {
        bits &= bits - 1;
    }
    index * WORD_BITS + bits.trailing_zeros() as usize
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt,bmi2")]
unsafe fn select_in_block_bmi2(words: &[u64], ordinal: u32) -> usize {
    let (index, bits, rank) = locate_word(words, ordinal);
    // rank < bits.count_ones() <= 64. PDEP maps the one-hot rank to the
    // corresponding set bit in low-to-high order.
    let selected = std::arch::x86_64::_pdep_u64(1u64 << rank, bits);
    index * WORD_BITS + selected.trailing_zeros() as usize
}

#[inline]
fn select_in_block(words: &[u64], ordinal: u32) -> usize {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("popcnt") && std::is_x86_feature_detected!("bmi2") {
        // SAFETY: Both target features were detected on this CPU.
        return unsafe { select_in_block_bmi2(words, ordinal) };
    }
    select_in_block_portable(words, ordinal)
}

/// Person-space sets one phase can project onto the donor ordinals of a plane.
const ORDINAL_FILTER_SETS: usize = 2;
const NO_FILTER_PLANE: usize = usize::MAX;

/// Sets the ordinal bit of every plane member in one word that is also in
/// `hits`. A member's ordinal is the plane rank of its word plus the members
/// below it in that word. Returns `false` if an ordinal lies outside the map.
#[inline(always)]
fn mark_member_ordinals(ordinals: &mut [u64], rank: usize, members: u64, mut hits: u64) -> bool {
    let mut in_range = true;
    while hits != 0 {
        let lowest = hits & hits.wrapping_neg();
        let ordinal = rank + (members & (lowest - 1)).count_ones() as usize;
        match ordinals.get_mut(ordinal / WORD_BITS) {
            Some(word) => *word |= 1u64 << (ordinal % WORD_BITS),
            None => in_range = false,
        }
        hits ^= lowest;
    }
    in_range
}

/// Whether the stored count at `index` equals the members counted in the bitplane.
#[inline(always)]
fn count_matches<T: Copy + Into<u64>>(counts: &[T], index: usize, members: usize) -> bool {
    let stored: Option<u64> = counts.get(index).map(|&count| count.into());
    stored == Some(members as u64)
}

/// One plane and the person-space sets to project onto its donor ordinals.
struct OrdinalProjectionPass<'a> {
    words: &'a [u64],
    block_counts: &'a [u16],
    superblock_counts: &'a [u32],
    plane_count: usize,
    people: [&'a [u64]; ORDINAL_FILTER_SETS],
    ordinals: [&'a mut [u64]; ORDINAL_FILTER_SETS],
}

impl OrdinalProjectionPass<'_> {
    /// Visits the plane once in ascending person order. Returns `true` only if
    /// every count that select consults agrees with the bitplane: each marked
    /// ordinal is then exactly the member select returns for it.
    #[inline(always)]
    fn run(self) -> bool {
        let words = self.words;
        let [first_set, second_set] = self.people;
        let [first_marks, second_marks] = self.ordinals;
        let mut consistent = true;
        let mut rank = 0usize;
        let mut superblock_start = 0usize;
        let mut blocks = 0usize;
        for ((block, first_block), second_block) in words
            .chunks(WORDS_PER_BLOCK)
            .zip(first_set.chunks(WORDS_PER_BLOCK))
            .zip(second_set.chunks(WORDS_PER_BLOCK))
        {
            for ((&members, &first), &second) in block.iter().zip(first_block).zip(second_block) {
                if members & (first | second) != 0 {
                    consistent &= mark_member_ordinals(first_marks, rank, members, members & first);
                    consistent &=
                        mark_member_ordinals(second_marks, rank, members, members & second);
                }
                rank += members.count_ones() as usize;
            }
            consistent &= count_matches(self.block_counts, blocks, rank - superblock_start);
            blocks += 1;
            if blocks % BLOCKS_PER_SUPERBLOCK == 0 {
                let superblock = blocks / BLOCKS_PER_SUPERBLOCK - 1;
                let members = rank - superblock_start;
                consistent &= count_matches(self.superblock_counts, superblock, members);
                superblock_start = rank;
            }
        }
        if blocks % BLOCKS_PER_SUPERBLOCK != 0 {
            let superblock = blocks / BLOCKS_PER_SUPERBLOCK;
            let members = rank - superblock_start;
            consistent &= count_matches(self.superblock_counts, superblock, members);
        }
        // Padding entries repeat the last end rank. A short final
        // superblock has no members in those lanes.
        consistent
            && blocks.div_ceil(BLOCKS_PER_SUPERBLOCK) * BLOCKS_PER_SUPERBLOCK
                == self.block_counts.len()
            && self.block_counts[blocks..]
                .iter()
                .all(|&count| usize::from(count) == rank - superblock_start)
            && rank == self.plane_count
    }
}

// As with select, inline the pass into a POPCNT build of itself so the rank
// arithmetic does not fall back to the generic x86-64 bit count.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn project_plane_popcnt(pass: OrdinalProjectionPass<'_>) -> bool {
    pass.run()
}

#[inline]
fn project_plane(pass: OrdinalProjectionPass<'_>) -> bool {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("popcnt") {
        // SAFETY: The target feature was detected on this CPU.
        return unsafe { project_plane_popcnt(pass) };
    }
    pass.run()
}

/// How the plane a filter has entered is being resolved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum OrdinalProjection {
    /// Unprojected: discarded selects are charged toward one projection pass.
    Pending,
    /// Projected and verified: every ordinal carries its exact set membership.
    Ready,
    /// The counts did not verify: every ordinal keeps going through select.
    Declined,
}

/// Phase-scoped view of person-space sets in the donor ordinals of one plane.
///
/// A filtered HGT stream draws donor ordinals but keeps only the donors inside
/// a small person-space set. Resolving each ordinal by rank/select just to
/// discard it repeats the index walk for no result. Once a plane has paid for
/// as many discarded selects as one pass over its words would cost, the sets
/// are projected onto the plane's ordinals; from then on an ordinal outside a
/// set is rejected by one bit test and only real members reach select.
///
/// The view is exact only while the planes and the state the sets come from
/// stay frozen, so it lives for one phase. The index lends the scratch to a
/// phase and takes it back before its planes may change; only the loader of
/// the phase's first projection writes the sets; each new phase starts
/// unloaded, so nothing loaded or projected for one phase reaches another.
/// The caller keeps the loaded state frozen meanwhile, as the HGT phase
/// transaction does. The view never changes which donors a stream keeps,
/// their order, or any random draw.
pub(crate) struct HgtDonorOrdinalFilter {
    /// This phase's person-space sets, written once by its first projection.
    people: [Vec<u64>; ORDINAL_FILTER_SETS],
    people_loaded: bool,
    retired: bool,
    plane: usize,
    charged: usize,
    break_even: usize,
    projection: OrdinalProjection,
    /// The entered plane's ordinals in each set, consulted only when `Ready`.
    ordinals: [Vec<u64>; ORDINAL_FILTER_SETS],
    #[cfg(test)]
    resolve_every_ordinal_for_test: bool,
    #[cfg(test)]
    projections_for_test: usize,
}

impl Default for HgtDonorOrdinalFilter {
    /// A filter outside any phase: it admits every ordinal and charges nothing.
    fn default() -> Self {
        Self {
            people: Default::default(),
            people_loaded: false,
            retired: true,
            plane: NO_FILTER_PLANE,
            charged: 0,
            break_even: usize::MAX,
            projection: OrdinalProjection::Pending,
            ordinals: Default::default(),
            #[cfg(test)]
            resolve_every_ordinal_for_test: false,
            #[cfg(test)]
            projections_for_test: 0,
        }
    }
}

impl HgtDonorOrdinalFilter {
    /// Opens a phase over the frozen `index`; nothing of an earlier phase survives.
    fn begin_phase(&mut self, index: &HgtDonorIndex) {
        self.people_loaded = false;
        self.retired = false;
        #[cfg(test)]
        if self.resolve_every_ordinal_for_test {
            self.retired = true;
        }
        self.plane = NO_FILTER_PLANE;
        self.charged = 0;
        self.break_even = index.ordinal_projection_break_even();
        self.projection = OrdinalProjection::Pending;
    }

    /// Stops filtering until the next phase: every ordinal goes through select.
    fn retire_phase(&mut self) {
        self.retired = true;
        self.projection = OrdinalProjection::Pending;
    }

    /// Scopes the charge and the projection to one plane of the index.
    #[inline]
    pub(crate) fn enter_plane(&mut self, plane: Option<usize>) {
        let plane = plane.unwrap_or(NO_FILTER_PLANE);
        if self.plane != plane {
            self.plane = plane;
            self.charged = 0;
            self.projection = OrdinalProjection::Pending;
        }
    }

    /// `false` proves that the donor at `ordinal` of the entered plane is
    /// outside `set`; `true` leaves the decision to the caller's own check,
    /// which on a ready plane always finds the donor inside `set`.
    #[inline(always)]
    pub(crate) fn may_contain(&self, set: usize, ordinal: usize) -> bool {
        if self.projection != OrdinalProjection::Ready {
            return true;
        }
        match self.ordinals[set].get(ordinal / WORD_BITS) {
            Some(&word) => word & (1u64 << (ordinal % WORD_BITS)) != 0,
            None => true,
        }
    }

    /// Charges one select whose donor the caller then discarded as outside its
    /// set: the work a projection of the entered plane would have avoided.
    /// Returns `true` once those selects have paid for one projection pass.
    #[inline(always)]
    pub(crate) fn charge_discarded_select(&mut self) -> bool {
        // A ready plane admits only members of the loaded sets, so a discard
        // here means the caller's predicate no longer matches what it loaded.
        debug_assert!(
            self.projection != OrdinalProjection::Ready,
            "v3 HGT ordinal filter admitted a donor outside its set"
        );
        if self.retired || self.projection != OrdinalProjection::Pending {
            return false;
        }
        self.charged += 1;
        self.charged >= self.break_even
    }

    /// Projects this phase's sets onto the ordinals of the entered plane.
    ///
    /// The phase's first projection has `load` fill the sets, by the same
    /// predicates the caller applies to a selected donor; they then stay as
    /// loaded until the phase ends, and later planes reuse them. A `load` that
    /// returns `false` retires the phase. The plane is declined, leaving every
    /// ordinal to select, unless the sets are loaded and every count verifies.
    pub(crate) fn project(
        &mut self,
        index: &HgtDonorIndex,
        load: impl FnOnce(&mut OrdinalFilterPeople<'_>) -> bool,
    ) {
        self.projection = OrdinalProjection::Declined;
        if self.retired || self.plane >= index.plane_counts.len() {
            return;
        }
        if !self.people_loaded {
            for set in &mut self.people {
                set.clear();
                set.resize(index.words_per_plane, 0);
            }
            if !load(&mut OrdinalFilterPeople(&mut self.people)) {
                self.retire_phase();
                return;
            }
            self.people_loaded = true;
        }
        if index.project_onto_ordinals(self.plane, &self.people, &mut self.ordinals) {
            self.projection = OrdinalProjection::Ready;
            #[cfg(test)]
            {
                self.projections_for_test += 1;
            }
        }
    }
}

/// The only write access to a phase's person-space sets, lent to the loader
/// of its first projection.
pub(crate) struct OrdinalFilterPeople<'a>(&'a mut [Vec<u64>; ORDINAL_FILTER_SETS]);

impl OrdinalFilterPeople<'_> {
    /// Adds `person` to `set`. A person beyond the index's people holds no
    /// donor ordinal on any plane, so there is no bit to set for it.
    #[inline]
    pub(crate) fn insert(&mut self, set: usize, person: usize) {
        if let Some(word) = self.0[set].get_mut(person / WORD_BITS) {
            *word |= 1u64 << (person % WORD_BITS);
        }
    }
}

#[derive(Clone, Copy)]
/// Opaque proof that a microbiome transition changes at least one indexed mechanism.
pub(crate) struct PreparedMicrobiomeTransition {
    person: usize,
    bacteria: usize,
    new_mask: u64,
    changed: u64,
}

/// Transition-maintained donor risk sets for one owner shard.
///
/// One bitplane is materialized for each `(bacterium, mechanism)` pair that
/// appears as an HGT donor. Compact block counts support geometric sampling by
/// donor ordinal without hash tables, reverse maps, or per-HGT reconstruction.
pub(crate) struct HgtDonorIndex {
    people: usize,
    bacteria_count: usize,
    mechanism_count: usize,
    words_per_plane: usize,
    blocks_per_plane: usize,
    superblocks_per_plane: usize,
    mechanism_plane_by_pair: Vec<u16>,
    indexed_mechanism_mask_by_bacteria: Vec<u64>,
    #[cfg(test)]
    indexed_transition_mask: bool,
    #[cfg(test)]
    compact_infection_presence_guard: bool,
    infection_mechanism_presence: AlignedColumn<u64>,
    mechanism_presence: AlignedColumn<u64>,
    // Inclusive end ranks within each superblock, padded to a complete group.
    block_counts: AlignedColumn<u16>,
    superblock_counts: AlignedColumn<u32>,
    plane_counts: AlignedColumn<u32>,
    /// Ordinal-filter scratch, `None` while lent to a phase; between phases it
    /// keeps only its allocations, never index state.
    ordinal_filter: Option<HgtDonorOrdinalFilter>,
}

impl HgtDonorIndex {
    pub(crate) fn new(
        people: usize,
        bacteria_count: usize,
        mechanism_count: usize,
        indexed_pairs: impl IntoIterator<Item = (usize, usize)>,
    ) -> Self {
        Self::new_inner(
            people,
            bacteria_count,
            mechanism_count,
            indexed_pairs,
            true,
            true,
        )
    }

    #[cfg(test)]
    fn new_with_transition_modes(
        people: usize,
        bacteria_count: usize,
        mechanism_count: usize,
        indexed_pairs: impl IntoIterator<Item = (usize, usize)>,
        indexed_transition_mask: bool,
        compact_infection_presence_guard: bool,
    ) -> Self {
        Self::new_inner(
            people,
            bacteria_count,
            mechanism_count,
            indexed_pairs,
            indexed_transition_mask,
            compact_infection_presence_guard,
        )
    }

    fn new_inner(
        people: usize,
        bacteria_count: usize,
        mechanism_count: usize,
        indexed_pairs: impl IntoIterator<Item = (usize, usize)>,
        _indexed_transition_mask: bool,
        _compact_infection_presence_guard: bool,
    ) -> Self {
        assert!(people <= u32::MAX as usize);
        assert!(mechanism_count <= u64::BITS as usize);
        let words_per_plane = people.div_ceil(WORD_BITS).max(1);
        let blocks_per_plane = words_per_plane.div_ceil(WORDS_PER_BLOCK).max(1);
        let superblocks_per_plane = blocks_per_plane.div_ceil(BLOCKS_PER_SUPERBLOCK).max(1);
        let blocks_per_plane = superblocks_per_plane * BLOCKS_PER_SUPERBLOCK;
        let pair_count = bacteria_count
            .checked_mul(mechanism_count)
            .expect("v3 HGT donor pair count overflow");
        let mut mechanism_plane_by_pair = vec![NO_MECHANISM_PLANE; pair_count];
        let mut indexed_mechanism_mask_by_bacteria = vec![0u64; bacteria_count];
        let mut mechanism_plane_count = 0usize;
        for (bacteria, mechanism) in indexed_pairs {
            assert!(bacteria < bacteria_count);
            assert!(mechanism < mechanism_count);
            indexed_mechanism_mask_by_bacteria[bacteria] |= 1u64 << mechanism;
            let pair = bacteria * mechanism_count + mechanism;
            if mechanism_plane_by_pair[pair] != NO_MECHANISM_PLANE {
                continue;
            }
            assert!(mechanism_plane_count < NO_MECHANISM_PLANE as usize);
            mechanism_plane_by_pair[pair] = mechanism_plane_count as u16;
            mechanism_plane_count += 1;
        }

        Self {
            people,
            bacteria_count,
            mechanism_count,
            words_per_plane,
            blocks_per_plane,
            superblocks_per_plane,
            mechanism_plane_by_pair,
            indexed_mechanism_mask_by_bacteria,
            #[cfg(test)]
            indexed_transition_mask: _indexed_transition_mask,
            #[cfg(test)]
            compact_infection_presence_guard: _compact_infection_presence_guard,
            infection_mechanism_presence: AlignedColumn::filled(
                mechanism_plane_count.saturating_mul(words_per_plane),
                0,
            ),
            mechanism_presence: AlignedColumn::filled(
                mechanism_plane_count.saturating_mul(words_per_plane),
                0,
            ),
            block_counts: AlignedColumn::filled(
                mechanism_plane_count.saturating_mul(blocks_per_plane),
                0,
            ),
            superblock_counts: AlignedColumn::filled(
                mechanism_plane_count.saturating_mul(superblocks_per_plane),
                0,
            ),
            plane_counts: AlignedColumn::filled(mechanism_plane_count, 0),
            ordinal_filter: Some(HgtDonorOrdinalFilter::default()),
        }
    }

    #[inline]
    pub(crate) fn transition_microbiome(
        &mut self,
        person: usize,
        bacteria: usize,
        old_mask: u64,
        new_mask: u64,
        infection_source_may_be_present: bool,
    ) {
        let Some(prepared) =
            self.prepare_microbiome_transition(person, bacteria, old_mask, new_mask)
        else {
            return;
        };
        self.apply_prepared_microbiome_transition(prepared, infection_source_may_be_present);
    }

    #[inline]
    /// Filters unindexed changes before callers consult any external presence surface.
    pub(crate) fn prepare_microbiome_transition(
        &self,
        person: usize,
        bacteria: usize,
        old_mask: u64,
        new_mask: u64,
    ) -> Option<PreparedMicrobiomeTransition> {
        self.debug_assert_transition(person, bacteria, old_mask, new_mask);

        let mut changed = old_mask ^ new_mask;
        #[cfg(not(test))]
        {
            changed &= self.indexed_mechanism_mask_by_bacteria[bacteria];
        }
        #[cfg(test)]
        if self.indexed_transition_mask {
            changed &= self.indexed_mechanism_mask_by_bacteria[bacteria];
        }
        (changed != 0).then_some(PreparedMicrobiomeTransition {
            person,
            bacteria,
            new_mask,
            changed,
        })
    }

    #[inline]
    /// `false` must prove that this pair has no live HGT infection-source bits.
    pub(crate) fn apply_prepared_microbiome_transition(
        &mut self,
        prepared: PreparedMicrobiomeTransition,
        infection_source_may_be_present: bool,
    ) {
        let PreparedMicrobiomeTransition {
            person,
            bacteria,
            new_mask,
            changed,
        } = prepared;
        let word = person / WORD_BITS;
        let person_bit = 1u64 << (person % WORD_BITS);
        #[cfg(not(test))]
        let probe_infection_source = infection_source_may_be_present;
        #[cfg(test)]
        let probe_infection_source =
            !self.compact_infection_presence_guard || infection_source_may_be_present;
        #[cfg(not(test))]
        self.transition_microbiome_changed::<true>(
            word,
            person_bit,
            bacteria,
            new_mask,
            changed,
            infection_source_may_be_present,
            probe_infection_source,
        );
        #[cfg(test)]
        if self.indexed_transition_mask {
            self.transition_microbiome_changed::<true>(
                word,
                person_bit,
                bacteria,
                new_mask,
                changed,
                infection_source_may_be_present,
                probe_infection_source,
            );
        } else {
            self.transition_microbiome_changed::<false>(
                word,
                person_bit,
                bacteria,
                new_mask,
                changed,
                infection_source_may_be_present,
                probe_infection_source,
            );
        }
    }

    #[inline(always)]
    fn transition_microbiome_changed<const INDEXED: bool>(
        &mut self,
        word: usize,
        person_bit: u64,
        bacteria: usize,
        new_mask: u64,
        mut changed: u64,
        infection_source_may_be_present: bool,
        probe_infection_source: bool,
    ) {
        while changed != 0 {
            let mechanism = changed.trailing_zeros() as usize;
            changed &= changed - 1;
            let plane = self.mechanism_plane_by_pair[bacteria * self.mechanism_count + mechanism];
            if !INDEXED && plane == NO_MECHANISM_PLANE {
                continue;
            }
            debug_assert_ne!(plane, NO_MECHANISM_PLANE);
            let plane = plane as usize;
            let word_offset = plane * self.words_per_plane + word;
            debug_assert!(
                infection_source_may_be_present
                    || self.infection_mechanism_presence.as_slice()[word_offset] & person_bit == 0
            );
            if probe_infection_source
                && self.infection_mechanism_presence.as_slice()[word_offset] & person_bit != 0
            {
                continue;
            }
            let insert = new_mask & (1u64 << mechanism) != 0;
            self.transition_union_plane(word, person_bit, plane, insert);
        }
    }

    #[inline]
    pub(crate) fn transition_infection(
        &mut self,
        person: usize,
        bacteria: usize,
        old_mask: u64,
        new_mask: u64,
        microbiome_mask: u64,
    ) {
        self.debug_assert_transition(person, bacteria, old_mask, new_mask);
        let mechanism_mask = if self.mechanism_count == u64::BITS as usize {
            u64::MAX
        } else {
            (1u64 << self.mechanism_count) - 1
        };
        debug_assert_eq!(microbiome_mask & !mechanism_mask, 0);

        let mut changed = old_mask ^ new_mask;
        #[cfg(not(test))]
        {
            changed &= self.indexed_mechanism_mask_by_bacteria[bacteria];
        }
        #[cfg(test)]
        if self.indexed_transition_mask {
            changed &= self.indexed_mechanism_mask_by_bacteria[bacteria];
        }
        if changed == 0 {
            return;
        }

        let word = person / WORD_BITS;
        let person_bit = 1u64 << (person % WORD_BITS);
        #[cfg(not(test))]
        self.transition_infection_changed::<true>(
            word,
            person_bit,
            bacteria,
            new_mask,
            microbiome_mask,
            changed,
        );
        #[cfg(test)]
        if self.indexed_transition_mask {
            self.transition_infection_changed::<true>(
                word,
                person_bit,
                bacteria,
                new_mask,
                microbiome_mask,
                changed,
            );
        } else {
            self.transition_infection_changed::<false>(
                word,
                person_bit,
                bacteria,
                new_mask,
                microbiome_mask,
                changed,
            );
        }
    }

    #[inline(always)]
    fn transition_infection_changed<const INDEXED: bool>(
        &mut self,
        word: usize,
        person_bit: u64,
        bacteria: usize,
        new_mask: u64,
        microbiome_mask: u64,
        mut changed: u64,
    ) {
        while changed != 0 {
            let mechanism = changed.trailing_zeros() as usize;
            changed &= changed - 1;
            let plane = self.mechanism_plane_by_pair[bacteria * self.mechanism_count + mechanism];
            if !INDEXED && plane == NO_MECHANISM_PLANE {
                continue;
            }
            debug_assert_ne!(plane, NO_MECHANISM_PLANE);
            let plane = plane as usize;
            let word_offset = plane * self.words_per_plane + word;
            let old_word = self.infection_mechanism_presence.as_slice()[word_offset];
            let insert = new_mask & (1u64 << mechanism) != 0;
            debug_assert_eq!(old_word & person_bit != 0, !insert);
            self.infection_mechanism_presence.as_mut_slice()[word_offset] = if insert {
                old_word | person_bit
            } else {
                old_word & !person_bit
            };
            if microbiome_mask & (1u64 << mechanism) == 0 {
                self.transition_union_plane(word, person_bit, plane, insert);
            }
        }
    }

    #[inline(always)]
    fn debug_assert_transition(
        &self,
        person: usize,
        bacteria: usize,
        old_mask: u64,
        new_mask: u64,
    ) {
        debug_assert!(person < self.people);
        debug_assert!(bacteria < self.bacteria_count);
        let mechanism_mask = if self.mechanism_count == u64::BITS as usize {
            u64::MAX
        } else {
            (1u64 << self.mechanism_count) - 1
        };
        debug_assert_eq!(old_mask & !mechanism_mask, 0);
        debug_assert_eq!(new_mask & !mechanism_mask, 0);
    }

    #[inline(always)]
    fn transition_union_plane(&mut self, word: usize, person_bit: u64, plane: usize, insert: bool) {
        debug_assert!(
            self.ordinal_filter.is_some(),
            "v3 HGT donor plane changed while its ordinal filter is lent to a phase"
        );
        let word_offset = plane * self.words_per_plane + word;
        let old_word = self.mechanism_presence.as_slice()[word_offset];
        debug_assert_eq!(old_word & person_bit != 0, !insert);
        self.mechanism_presence.as_mut_slice()[word_offset] = if insert {
            old_word | person_bit
        } else {
            old_word & !person_bit
        };

        let block = word / WORDS_PER_BLOCK;
        let superblock = block / BLOCKS_PER_SUPERBLOCK;
        let superblock_offset = plane * self.superblocks_per_plane + superblock;
        let start = superblock_offset * BLOCKS_PER_SUPERBLOCK;
        let ends = &mut self.block_counts.as_mut_slice()[start..start + BLOCKS_PER_SUPERBLOCK];
        shift_block_ends(
            ends.try_into().expect("v3 HGT donor block directory width"),
            block % BLOCKS_PER_SUPERBLOCK,
            insert,
        );
        let old_superblock_count = self.superblock_counts.as_slice()[superblock_offset];
        let old_plane_count = self.plane_counts.as_slice()[plane];
        if insert {
            self.superblock_counts.as_mut_slice()[superblock_offset] = old_superblock_count
                .checked_add(1)
                .expect("v3 HGT donor superblock count overflow");
            self.plane_counts.as_mut_slice()[plane] = old_plane_count
                .checked_add(1)
                .expect("v3 HGT donor plane count overflow");
        } else {
            self.superblock_counts.as_mut_slice()[superblock_offset] = old_superblock_count
                .checked_sub(1)
                .expect("v3 HGT donor superblock count underflow");
            self.plane_counts.as_mut_slice()[plane] = old_plane_count
                .checked_sub(1)
                .expect("v3 HGT donor plane count underflow");
        }
    }

    #[inline(always)]
    pub(crate) fn has_mechanism(&self, person: usize, bacteria: usize, mechanism: usize) -> bool {
        let plane = self.mechanism_plane_by_pair[bacteria * self.mechanism_count + mechanism];
        if plane == NO_MECHANISM_PLANE {
            return false;
        }
        let word = person / WORD_BITS;
        let bit = 1u64 << (person % WORD_BITS);
        self.mechanism_presence.as_slice()[plane as usize * self.words_per_plane + word] & bit != 0
    }

    #[inline]
    pub(crate) fn frontier_len(&self, bacteria: usize, mechanism: usize) -> usize {
        let plane = self.mechanism_plane_by_pair[bacteria * self.mechanism_count + mechanism];
        if plane == NO_MECHANISM_PLANE {
            return 0;
        }
        self.plane_counts.as_slice()[plane as usize] as usize
    }

    /// Returns the person at `ordinal` in ascending person order.
    #[inline]
    pub(crate) fn select(&self, bacteria: usize, mechanism: usize, ordinal: usize) -> Option<u32> {
        let plane = self.plane_of(bacteria, mechanism)?;
        let base = plane * self.words_per_plane;
        select_one_plane(
            &self.mechanism_presence.as_slice()[base..base + self.words_per_plane],
            &self.block_counts.as_slice()
                [plane * self.blocks_per_plane..(plane + 1) * self.blocks_per_plane],
            &self.superblock_counts.as_slice()
                [plane * self.superblocks_per_plane..(plane + 1) * self.superblocks_per_plane],
            self.plane_counts.as_slice()[plane],
            ordinal,
        )
    }

    /// Lends the ordinal-filter scratch to one phase. The phase consults the
    /// filter against the planes, so they stay frozen until
    /// `end_ordinal_filter` takes the scratch back; plane transitions assert
    /// that in debug builds. Frozen planes also let one release check here
    /// bound every person the phase's selects resolve, which callers use to
    /// index person storage, some of it unchecked.
    pub(crate) fn begin_ordinal_filter(&mut self) -> HgtDonorOrdinalFilter {
        assert!(
            self.members_within_people(),
            "v3 HGT donor plane holds a member beyond its people"
        );
        let mut filter = self
            .ordinal_filter
            .take()
            .expect("v3 HGT ordinal filter is already lent to a phase");
        filter.begin_phase(self);
        filter
    }

    /// Takes the scratch back at the end of the phase, before the planes change.
    pub(crate) fn end_ordinal_filter(&mut self, mut filter: HgtDonorOrdinalFilter) {
        filter.retire_phase();
        self.ordinal_filter = Some(filter);
    }

    /// Whether no plane has a member at or beyond `people`: the padding bits of
    /// each plane's last word are clear, so select resolves only real people.
    fn members_within_people(&self) -> bool {
        let last = self.words_per_plane - 1;
        let valid_bits = (self.people - last * WORD_BITS) as u32;
        let padding = u64::MAX.checked_shl(valid_bits).unwrap_or(0);
        self.mechanism_presence
            .as_slice()
            .chunks_exact(self.words_per_plane)
            .all(|plane| plane[last] & padding == 0)
    }

    /// Makes every later phase resolve each ordinal by select, as if no plane
    /// ever reached its break-even: the reference the filter has to match.
    #[cfg(test)]
    pub(crate) fn resolve_every_ordinal_for_test(&mut self, resolve: bool) {
        self.ordinal_filter
            .as_mut()
            .expect("v3 HGT ordinal filter is lent to a phase")
            .resolve_every_ordinal_for_test = resolve;
    }

    /// Planes the ordinal filter has projected and verified since construction.
    #[cfg(test)]
    pub(crate) fn ordinal_projections_for_test(&self) -> usize {
        self.ordinal_filter
            .as_ref()
            .expect("v3 HGT ordinal filter is lent to a phase")
            .projections_for_test
    }

    /// Keep the established projection discard budget independently
    /// of directory geometry. A select also reads several directory entries
    /// and the target person's state.
    #[inline]
    fn ordinal_projection_break_even(&self) -> usize {
        (self.words_per_plane / 32).max(1)
    }

    /// Marks, for each person-space set, the ordinals of the plane members in
    /// that set. `false` leaves the marks unusable; see `OrdinalProjectionPass`.
    fn project_onto_ordinals(
        &self,
        plane: usize,
        people: &[Vec<u64>; ORDINAL_FILTER_SETS],
        ordinals: &mut [Vec<u64>; ORDINAL_FILTER_SETS],
    ) -> bool {
        if people.iter().any(|set| set.len() != self.words_per_plane) {
            return false;
        }
        let plane_count = self.plane_counts.as_slice()[plane] as usize;
        for marks in ordinals.iter_mut() {
            marks.clear();
            marks.resize(plane_count.div_ceil(WORD_BITS), 0);
        }
        let [first_set, second_set] = people;
        let [first_marks, second_marks] = ordinals;
        let words = &self.mechanism_presence.as_slice()[plane * self.words_per_plane..];
        let block_counts = &self.block_counts.as_slice()[plane * self.blocks_per_plane..];
        let superblock_base = plane * self.superblocks_per_plane;
        let superblock_counts = &self.superblock_counts.as_slice()[superblock_base..];
        project_plane(OrdinalProjectionPass {
            words: &words[..self.words_per_plane],
            block_counts: &block_counts[..self.blocks_per_plane],
            superblock_counts: &superblock_counts[..self.superblocks_per_plane],
            plane_count,
            people: [first_set.as_slice(), second_set.as_slice()],
            ordinals: [first_marks.as_mut_slice(), second_marks.as_mut_slice()],
        })
    }

    /// The materialized plane index for one `(bacteria, mechanism)` pair,
    /// or `None` when the pair is not an indexed HGT donor pair.
    #[inline]
    pub(crate) fn plane_of(&self, bacteria: usize, mechanism: usize) -> Option<usize> {
        let plane = self.mechanism_plane_by_pair[bacteria * self.mechanism_count + mechanism];
        (plane != NO_MECHANISM_PLANE).then_some(plane as usize)
    }

    /// Membership of `person` in one materialized union plane (microbiome OR
    /// infection-source `any` mask, both level-agnostic). This is the
    /// pre-phase candidacy superset; the exact donor predicate is applied
    /// per candidate at evaluation.
    #[inline]
    pub(crate) fn union_has(&self, plane: usize, person: usize) -> bool {
        self.mechanism_presence.as_slice()[plane * self.words_per_plane + person / WORD_BITS]
            & (1u64 << (person % WORD_BITS))
            != 0
    }

    /// Membership of `person` in one materialized infection-source plane:
    /// the infection `any` mask carries the mechanism, regardless of level.
    #[inline]
    pub(crate) fn infection_source_has(&self, plane: usize, person: usize) -> bool {
        self.infection_mechanism_presence.as_slice()
            [plane * self.words_per_plane + person / WORD_BITS]
            & (1u64 << (person % WORD_BITS))
            != 0
    }

    #[inline]
    #[cfg(test)]
    pub(crate) fn indexed_mechanism_planes(&self) -> usize {
        self.plane_counts.len()
    }

    #[cfg(test)]
    fn is_aligned(&self) -> bool {
        self.infection_mechanism_presence.alignment_offset() == 0
            && self.mechanism_presence.alignment_offset() == 0
            && self.block_counts.alignment_offset() == 0
            && self.superblock_counts.alignment_offset() == 0
            && self.plane_counts.alignment_offset() == 0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn block_select_matches_every_set_bit_in_order() {
        let full = [u64::MAX; WORDS_PER_BLOCK];
        let mut sparse = [0u64; WORDS_PER_BLOCK];
        sparse[WORDS_PER_BLOCK - 1] = 1 << 63;
        let partial = [0, 1, 0, 0xAAAA_5555_F00F_0FF0, 0, u64::MAX, 0b101];
        for words in [&full[..], &sparse[..], &partial[..]] {
            let mut ordinal = 0;
            for offset in 0..words.len() * WORD_BITS {
                if words[offset / WORD_BITS] & (1u64 << (offset % WORD_BITS)) != 0 {
                    assert_eq!(select_in_block_portable(words, ordinal), offset);
                    assert_eq!(select_in_block(words, ordinal), offset);
                    ordinal += 1;
                }
            }
        }
    }

    #[test]
    fn block_end_ranks_handle_full_empty_and_partial_superblocks() {
        let span = WORD_BITS * WORDS_PER_BLOCK * BLOCKS_PER_SUPERBLOCK;
        let n = 2 * span + WORD_BITS + 3;
        let mut index = HgtDonorIndex::new(n, 2, 1, [(0, 0), (1, 0)]);
        let mut present = vec![false; n];
        for (pass, stride) in [1, 2, 17, 64, 513, 1024, 8192, 1].into_iter().enumerate() {
            for person in (0..n).step_by(stride) {
                let old = present[person];
                index.transition_microbiome(person, 1, old as u64, (!old) as u64, false);
                present[person] = !old;
            }
            let mut ordinal = 0;
            for (person, &member) in present.iter().enumerate() {
                if member {
                    assert_eq!(
                        index.select(1, 0, ordinal),
                        Some(person as u32),
                        "pass {pass}"
                    );
                    ordinal += 1;
                }
            }
            assert_eq!(index.frontier_len(1, 0), ordinal);
            assert_eq!(index.select(1, 0, ordinal), None);
            assert_eq!(index.frontier_len(0, 0), 0);
            let mut filter = index.begin_ordinal_filter();
            filter.enter_plane(index.plane_of(1, 0));
            filter.project(&index, |sets| {
                for person in (0..n).step_by(3) {
                    sets.insert(0, person);
                }
                true
            });
            assert_eq!(filter.projection, OrdinalProjection::Ready);
            for rank in 0..ordinal {
                let person = index.select(1, 0, rank).unwrap();
                assert_eq!(filter.may_contain(0, rank), person % 3 == 0);
                assert!(!filter.may_contain(1, rank));
            }
            index.end_ordinal_filter(filter);
        }
    }

    #[test]
    fn rank_select_tracks_transitions_across_counting_levels() {
        let mut index = HgtDonorIndex::new(300_000, 3, 8, [(0, 2), (1, 2), (0, 2)]);
        let mut expected: Vec<u32> =
            vec![0, 1, 63, 64, 65, 4_095, 4_096, 262_143, 262_144, 299_999];
        for &person in &expected {
            index.transition_microbiome(person as usize, 0, 0, 1 << 2, false);
        }
        assert_eq!(index.indexed_mechanism_planes(), 2);
        assert_eq!(index.frontier_len(0, 2), expected.len());
        assert!(index.is_aligned());
        assert_eq!(
            (0..expected.len())
                .map(|ordinal| index.select(0, 2, ordinal).unwrap())
                .collect::<Vec<_>>(),
            expected
        );
        assert_eq!(index.select(0, 2, expected.len()), None);

        for person in [64u32, 4_096, 262_143] {
            index.transition_microbiome(person as usize, 0, 1 << 2, 0, false);
            expected.retain(|&member| member != person);
        }
        assert_eq!(index.frontier_len(0, 2), expected.len());
        assert_eq!(
            (0..expected.len())
                .map(|ordinal| index.select(0, 2, ordinal).unwrap())
                .collect::<Vec<_>>(),
            expected
        );
    }

    #[test]
    fn unindexed_mechanisms_do_not_allocate_or_alias_planes() {
        let mut index = HgtDonorIndex::new(64, 2, 6, [(0, 1), (1, 1)]);
        assert_eq!(index.indexed_mechanism_mask_by_bacteria, [1 << 1, 1 << 1]);
        assert!(index.prepare_microbiome_transition(7, 0, 0, 0).is_none());
        assert!(index
            .prepare_microbiome_transition(7, 0, 0, 1 << 5)
            .is_none());
        assert!(index
            .prepare_microbiome_transition(7, 0, 0, (1 << 1) | (1 << 5))
            .is_some());
        index.transition_microbiome(7, 0, 0, (1 << 1) | (1 << 5), false);
        assert!(index.has_mechanism(7, 0, 1));
        assert!(!index.has_mechanism(7, 0, 5));
        assert_eq!(index.frontier_len(0, 1), 1);
        assert_eq!(index.select(0, 1, 0), Some(7));
        assert_eq!(index.indexed_mechanism_planes(), 2);
    }

    #[test]
    fn infection_source_keeps_union_live_across_microbiome_removal() {
        let bit = 1 << 3;
        let mut index = HgtDonorIndex::new(128, 1, 8, [(0, 3)]);
        index.transition_microbiome(19, 0, 0, bit, false);
        index.transition_infection(19, 0, 0, bit, bit);
        index.transition_microbiome(19, 0, bit, 0, true);
        assert!(index.has_mechanism(19, 0, 3));
        assert_eq!(index.frontier_len(0, 3), 1);

        index.transition_infection(19, 0, bit, 0, 0);
        assert!(!index.has_mechanism(19, 0, 3));
        assert_eq!(index.frontier_len(0, 3), 0);
    }

    #[test]
    fn indexed_transition_mask_and_presence_guard_match_unfiltered_order() {
        const PEOPLE: usize = 513;
        const BACTERIA: usize = 3;
        const MECHANISMS: usize = 12;
        let indexed_pairs = [
            (0, 1),
            (0, 4),
            (0, 9),
            (1, 2),
            (1, 4),
            (2, 1),
            (2, 7),
            (2, 10),
            (2, 10),
        ];
        let mut filtered = HgtDonorIndex::new(PEOPLE, BACTERIA, MECHANISMS, indexed_pairs);
        let mut unfiltered = HgtDonorIndex::new_with_transition_modes(
            PEOPLE,
            BACTERIA,
            MECHANISMS,
            indexed_pairs,
            false,
            false,
        );
        let mut microbiome_masks = vec![0u64; PEOPLE * BACTERIA];
        let mut infection_masks = vec![0u64; PEOPLE * BACTERIA];
        let mechanism_mask = (1u64 << MECHANISMS) - 1;
        let mut stream = 0xD1B5_4A32_D192_ED03u64;

        for step in 0..20_000usize {
            stream = stream
                .wrapping_add(0x9E37_79B9_7F4A_7C15)
                .wrapping_mul(0xBF58_476D_1CE4_E5B9);
            let person = (stream as usize) % PEOPLE;
            let bacteria = ((stream >> 32) as usize) % BACTERIA;
            let pair = person * BACTERIA + bacteria;
            let bit = 1u64 << (((stream >> 48) as usize) % MECHANISMS);

            if step & 1 == 0 {
                let old_mask = microbiome_masks[pair];
                let new_mask = old_mask ^ bit;
                let infection_present = infection_masks[pair] != 0;
                filtered.transition_microbiome(
                    person,
                    bacteria,
                    old_mask,
                    new_mask,
                    infection_present,
                );
                unfiltered.transition_microbiome(
                    person,
                    bacteria,
                    old_mask,
                    new_mask,
                    infection_present,
                );
                microbiome_masks[pair] = new_mask;
            } else {
                let old_mask = infection_masks[pair];
                let new_mask = old_mask ^ bit;
                filtered.transition_infection(
                    person,
                    bacteria,
                    old_mask,
                    new_mask,
                    microbiome_masks[pair],
                );
                unfiltered.transition_infection(
                    person,
                    bacteria,
                    old_mask,
                    new_mask,
                    microbiome_masks[pair],
                );
                infection_masks[pair] = new_mask;
            }

            debug_assert_eq!(microbiome_masks[pair] & !mechanism_mask, 0);
            debug_assert_eq!(infection_masks[pair] & !mechanism_mask, 0);
        }

        assert_eq!(
            filtered.infection_mechanism_presence.as_slice(),
            unfiltered.infection_mechanism_presence.as_slice()
        );
        assert_eq!(
            filtered.mechanism_presence.as_slice(),
            unfiltered.mechanism_presence.as_slice()
        );
        assert_eq!(
            filtered.block_counts.as_slice(),
            unfiltered.block_counts.as_slice()
        );
        assert_eq!(
            filtered.superblock_counts.as_slice(),
            unfiltered.superblock_counts.as_slice()
        );
        assert_eq!(
            filtered.plane_counts.as_slice(),
            unfiltered.plane_counts.as_slice()
        );
        for (bacteria, mechanism) in indexed_pairs {
            let frontier_len = filtered.frontier_len(bacteria, mechanism);
            assert_eq!(frontier_len, unfiltered.frontier_len(bacteria, mechanism));
            for ordinal in 0..=frontier_len {
                assert_eq!(
                    filtered.select(bacteria, mechanism, ordinal),
                    unfiltered.select(bacteria, mechanism, ordinal)
                );
            }
        }
    }

    fn mixed(person: usize, salt: u64) -> u64 {
        crate::engine_v3::rng::splitmix64(person as u64 ^ salt)
    }

    /// A loader body: sets 0 and 1 receive the people each predicate accepts.
    fn fill_sets(
        sets: &mut OrdinalFilterPeople<'_>,
        people: usize,
        in_first: impl Fn(usize) -> bool,
        in_second: impl Fn(usize) -> bool,
    ) -> bool {
        for person in 0..people {
            if in_first(person) {
                sets.insert(0, person);
            }
            if in_second(person) {
                sets.insert(1, person);
            }
        }
        true
    }

    #[test]
    fn ordinal_filter_agrees_with_select_on_every_ordinal_once_projected() {
        const PEOPLE: usize = 300_000;
        const BIT: u64 = 1 << 2;
        let hospitalized = |person: usize| mixed(person, 0x9E37_79B9_7F4A_7C15) % 97 == 0;
        let pressured = |person: usize| mixed(person, 0xD1B5_4A32_D192_ED03) % 19 == 0;
        let mut index = HgtDonorIndex::new(PEOPLE, 2, 8, [(0, 2), (1, 2)]);
        for person in 0..PEOPLE {
            // Leave runs of whole blocks empty so every counting level varies.
            let populated = (person / 20_000) % 3 != 1;
            if populated && mixed(person, 0xA24B_AED4_963E_E407) % 5 == 0 {
                index.transition_microbiome(person, 0, 0, BIT, false);
            }
            if person % 1_000 == 3 {
                index.transition_microbiome(person, 1, 0, BIT, false);
            }
        }
        for person in (0..PEOPLE).step_by(7) {
            if index.has_mechanism(person, 0, 2) {
                index.transition_microbiome(person, 0, BIT, 0, false);
            }
        }

        // Outside a phase the scratch admits every ordinal and charges nothing.
        let home = index.ordinal_filter.as_mut().expect("scratch at home");
        assert!(home.may_contain(0, 0));
        assert!(!home.charge_discarded_select());

        let mut filter = index.begin_ordinal_filter();
        let break_even = index.ordinal_projection_break_even();
        assert!(break_even > 1);
        let mut loads = 0;
        for bacteria in 0..2 {
            let count = index.frontier_len(bacteria, 2);
            assert_ne!(count, 0);
            filter.enter_plane(index.plane_of(bacteria, 2));
            // Before its break-even the plane rejects nothing and only counts.
            for charged in 1..=break_even {
                assert!(filter.may_contain(0, count - 1));
                assert!(filter.may_contain(1, count - 1));
                assert_eq!(filter.charge_discarded_select(), charged == break_even);
            }
            // Only the phase's first projection loads; the second plane reuses it.
            filter.project(&index, |sets| {
                loads += 1;
                fill_sets(sets, PEOPLE, hospitalized, pressured)
            });
            let mut kept = [0usize; 2];
            for ordinal in 0..count {
                let person = index.select(bacteria, 2, ordinal).unwrap() as usize;
                assert_eq!(filter.may_contain(0, ordinal), hospitalized(person));
                assert_eq!(filter.may_contain(1, ordinal), pressured(person));
                kept[0] += usize::from(hospitalized(person));
                kept[1] += usize::from(pressured(person));
            }
            if bacteria == 0 {
                // The dense plane exercises both outcomes of each set.
                assert!((1..count).contains(&kept[0]));
                assert!((1..count).contains(&kept[1]));
            }
        }
        assert_eq!(loads, 1);

        // A returned scratch is inert again. The next phase loads its own sets,
        // here the complements, and every decision on the plane flips with them.
        index.end_ordinal_filter(filter);
        assert_eq!(index.ordinal_projections_for_test(), 2);
        let home = index.ordinal_filter.as_mut().expect("scratch at home");
        assert!(home.may_contain(0, 0));
        assert!(!home.charge_discarded_select());
        let outpatient = |person: usize| !hospitalized(person);
        let unpressured = |person: usize| !pressured(person);
        let mut filter = index.begin_ordinal_filter();
        filter.enter_plane(index.plane_of(0, 2));
        assert!(filter.may_contain(0, 0));
        filter.project(&index, |sets| {
            fill_sets(sets, PEOPLE, outpatient, unpressured)
        });
        for ordinal in 0..index.frontier_len(0, 2) {
            let person = index.select(0, 2, ordinal).unwrap() as usize;
            assert_eq!(filter.may_contain(0, ordinal), !hospitalized(person));
            assert_eq!(filter.may_contain(1, ordinal), !pressured(person));
        }

        // The reference mode never reaches a break-even, so it never projects.
        index.end_ordinal_filter(filter);
        index.resolve_every_ordinal_for_test(true);
        let mut filter = index.begin_ordinal_filter();
        filter.enter_plane(index.plane_of(0, 2));
        for _ in 0..=break_even {
            assert!(!filter.charge_discarded_select());
        }
        filter.project(&index, |_| unreachable!("a retired phase loads nothing"));
        assert!(filter.may_contain(0, 0));
        index.end_ordinal_filter(filter);
        assert_eq!(index.ordinal_projections_for_test(), 3);
    }

    #[test]
    fn ordinal_filter_declines_a_plane_whose_counts_disagree_with_its_bits() {
        const PEOPLE: usize = 9_000;
        let mut index = HgtDonorIndex::new(PEOPLE, 1, 4, [(0, 1)]);
        for person in (0..PEOPLE).step_by(3) {
            index.transition_microbiome(person, 0, 0, 1 << 1, false);
        }
        let plane = index.plane_of(0, 1);
        let count = index.frontier_len(0, 1);
        let even = |person: usize| person % 2 == 0;
        let nobody = |_: usize| false;

        // Members are every third person, so ordinal parity is person parity.
        let mut filter = index.begin_ordinal_filter();
        filter.enter_plane(plane);
        filter.project(&index, |sets| fill_sets(sets, PEOPLE, even, nobody));
        for ordinal in 0..count {
            assert_eq!(filter.may_contain(0, ordinal), ordinal % 2 == 0);
            assert!(!filter.may_contain(1, ordinal));
        }

        // Skew each counting level in turn: the projection must refuse to
        // reject anything, leaving every ordinal to select and its own checks.
        for level in 0..3 {
            match level {
                0 => index.block_counts.as_mut_slice()[0] += 1,
                1 => index.superblock_counts.as_mut_slice()[0] += 1,
                _ => index.plane_counts.as_mut_slice()[0] += 1,
            }
            filter.begin_phase(&index);
            filter.enter_plane(plane);
            filter.project(&index, |sets| fill_sets(sets, PEOPLE, even, nobody));
            for ordinal in 0..count {
                assert!(filter.may_contain(0, ordinal));
                assert!(filter.may_contain(1, ordinal));
            }
            assert!(!filter.charge_discarded_select());
            match level {
                0 => index.block_counts.as_mut_slice()[0] -= 1,
                1 => index.superblock_counts.as_mut_slice()[0] -= 1,
                _ => index.plane_counts.as_mut_slice()[0] -= 1,
            }
        }

        // A loader that refuses, as on a stale activity snapshot, retires the
        // phase: nothing is projected, charged or loaded again until the next.
        filter.begin_phase(&index);
        filter.enter_plane(plane);
        filter.project(&index, |_| false);
        assert!(filter.may_contain(0, 1));
        assert!(filter.may_contain(1, 0));
        assert!(!filter.charge_discarded_select());
        filter.project(&index, |_| unreachable!("a retired phase loads nothing"));
        assert!(filter.may_contain(0, 1));

        // With intact counts the next phase loads afresh and projects again.
        filter.begin_phase(&index);
        filter.enter_plane(plane);
        filter.project(&index, |sets| fill_sets(sets, PEOPLE, even, nobody));
        assert!(!filter.may_contain(0, 1));
        assert!(!filter.may_contain(1, 0));
        index.end_ordinal_filter(filter);
    }
}
