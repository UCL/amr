use crate::engine_v3::state::AlignedColumn;

const WORD_BITS: usize = u64::BITS as usize;
const WORDS_PER_BLOCK: usize = 64;
const BLOCKS_PER_SUPERBLOCK: usize = 64;
const NO_MECHANISM_PLANE: u16 = u16::MAX;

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
        for block_idx in first_block..first_block + BLOCKS_PER_SUPERBLOCK {
            let Some(&count) = block_counts.get(block_idx) else {
                break;
            };
            let count = u32::from(count);
            if remaining >= count {
                remaining -= count;
                continue;
            }
            let first_word = block_idx * WORDS_PER_BLOCK;
            let final_word = (first_word + WORDS_PER_BLOCK).min(words.len());
            for word_idx in first_word..final_word {
                let mut bits = words[word_idx];
                let count = bits.count_ones();
                if remaining >= count {
                    remaining -= count;
                    continue;
                }
                for _ in 0..remaining {
                    bits &= bits - 1;
                }
                return Some((word_idx * WORD_BITS + bits.trailing_zeros() as usize) as u32);
            }
            unreachable!("v3 HGT donor block count diverged from its bitplane");
        }
        unreachable!("v3 HGT donor superblock count diverged from its blocks");
    }
    unreachable!("v3 HGT donor plane count diverged from its superblocks");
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
    block_counts: AlignedColumn<u16>,
    superblock_counts: AlignedColumn<u32>,
    plane_counts: AlignedColumn<u32>,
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
        let word_offset = plane * self.words_per_plane + word;
        let old_word = self.mechanism_presence.as_slice()[word_offset];
        debug_assert_eq!(old_word & person_bit != 0, !insert);
        self.mechanism_presence.as_mut_slice()[word_offset] = if insert {
            old_word | person_bit
        } else {
            old_word & !person_bit
        };

        let block = word / WORDS_PER_BLOCK;
        let block_offset = plane * self.blocks_per_plane + block;
        let superblock = block / BLOCKS_PER_SUPERBLOCK;
        let superblock_offset = plane * self.superblocks_per_plane + superblock;
        let old_block_count = self.block_counts.as_slice()[block_offset];
        let old_superblock_count = self.superblock_counts.as_slice()[superblock_offset];
        let old_plane_count = self.plane_counts.as_slice()[plane];
        if insert {
            self.block_counts.as_mut_slice()[block_offset] = old_block_count
                .checked_add(1)
                .expect("v3 HGT donor block count overflow");
            self.superblock_counts.as_mut_slice()[superblock_offset] = old_superblock_count
                .checked_add(1)
                .expect("v3 HGT donor superblock count overflow");
            self.plane_counts.as_mut_slice()[plane] = old_plane_count
                .checked_add(1)
                .expect("v3 HGT donor plane count overflow");
        } else {
            self.block_counts.as_mut_slice()[block_offset] = old_block_count
                .checked_sub(1)
                .expect("v3 HGT donor block count underflow");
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
}
