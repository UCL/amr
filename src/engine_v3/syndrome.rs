use crate::simulation::population::BACTERIA_LIST;

const ACTIVE_SYNDROME_COUNT: usize = 10;

#[derive(Debug, Clone)]
pub struct SyndromeAcquisitionProgram {
    offsets: Vec<u16>,
    syndrome: Vec<u8>,
    cumulative_percent: Vec<u8>,
    plausible_bacteria_by_syndrome: [u64; ACTIVE_SYNDROME_COUNT],
}

impl SyndromeAcquisitionProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.u16_slice("distribution.offset[bacteria_boundary]", &self.offsets);
        identity.u8_slice("distribution.syndrome[entry]", &self.syndrome);
        identity.u8_slice(
            "distribution.cumulative_percent[entry]",
            &self.cumulative_percent,
        );
        identity.finish("syndrome_acquisition")
    }

    pub fn from_current_science() -> Self {
        let mut offsets = Vec::with_capacity(BACTERIA_LIST.len() + 1);
        let mut syndrome = Vec::new();
        let mut cumulative_percent = Vec::new();
        let mut plausible_bacteria_by_syndrome = [0u64; ACTIVE_SYNDROME_COUNT];
        offsets.push(0);
        for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
            let mut cumulative = 0u8;
            for &(syndrome_idx, percent) in syndrome_distribution(bacteria) {
                cumulative = cumulative
                    .checked_add(percent)
                    .expect("syndrome acquisition weights should fit in percent");
                syndrome.push(syndrome_idx);
                cumulative_percent.push(cumulative);
                if percent > 0 {
                    plausible_bacteria_by_syndrome[syndrome_idx as usize - 1] |=
                        1u64 << bacteria_idx;
                }
            }
            assert_eq!(
                cumulative, 100,
                "syndrome acquisition weights must sum to 100 for {bacteria}"
            );
            offsets.push(
                syndrome
                    .len()
                    .try_into()
                    .expect("syndrome acquisition table exceeds u16 offsets"),
            );
        }
        Self {
            offsets,
            syndrome,
            cumulative_percent,
            plausible_bacteria_by_syndrome,
        }
    }

    #[inline]
    pub fn sample(&self, bacteria_idx: usize, draw: u64) -> u8 {
        let start = self.offsets[bacteria_idx] as usize;
        let end = self.offsets[bacteria_idx + 1] as usize;
        let roll = ((draw as u128 * 100) >> 64) as u8;
        let selected = self.cumulative_percent[start..end].partition_point(|&limit| limit <= roll);
        self.syndrome[start + selected.min(end - start - 1)]
    }

    /// Bacteria with a positive acquisition probability for at least one
    /// active syndrome. This is the current-v1 empiric surveillance domain.
    pub(crate) fn plausible_bacteria_mask(&self, active_syndrome_mask: u16) -> u64 {
        debug_assert_eq!(active_syndrome_mask >> ACTIVE_SYNDROME_COUNT, 0);
        let mut active = active_syndrome_mask;
        let mut bacteria_mask = 0;
        while active != 0 {
            let syndrome = active.trailing_zeros() as usize;
            active &= active - 1;
            bacteria_mask |= self.plausible_bacteria_by_syndrome[syndrome];
        }
        bacteria_mask
    }

    #[cfg(test)]
    fn probability_percent(&self, bacteria_idx: usize, syndrome_idx: u8) -> u8 {
        let start = self.offsets[bacteria_idx] as usize;
        let end = self.offsets[bacteria_idx + 1] as usize;
        let mut prior = 0u8;
        for index in start..end {
            let current = self.cumulative_percent[index];
            if self.syndrome[index] == syndrome_idx {
                return current - prior;
            }
            prior = current;
        }
        0
    }
}

fn syndrome_distribution(bacteria: &str) -> &'static [(u8, u8)] {
    match bacteria {
        "staphylococcus_aureus" => &[(2, 35), (4, 25), (9, 15), (3, 10), (5, 8), (1, 5), (6, 2)],
        "streptococcus_pneumoniae" => &[(3, 74), (6, 16), (4, 8), (10, 2)],
        "streptococcus_pyogenes" => &[(2, 50), (3, 25), (4, 15), (9, 5), (5, 3), (1, 2)],
        "streptococcus_agalactiae" => &[(4, 40), (6, 25), (1, 15), (2, 10), (3, 5), (5, 5)],
        "enterococcus_faecalis" => &[(1, 50), (4, 25), (5, 15), (2, 5), (3, 3), (9, 2)],
        "enterococcus_faecium" => &[(1, 45), (4, 30), (5, 15), (2, 5), (3, 3), (9, 2)],
        "escherichia_coli" => &[(1, 55), (4, 20), (5, 12), (7, 8), (2, 3), (3, 2)],
        "klebsiella_pneumoniae" => &[(3, 40), (1, 25), (4, 20), (5, 10), (2, 3), (7, 2)],
        "enterobacter_spp." => &[(1, 35), (3, 25), (4, 20), (5, 10), (7, 5), (2, 5)],
        "enterobacter_cloacae" => &[(4, 30), (3, 25), (1, 25), (5, 12), (7, 5), (2, 3)],
        "citrobacter_spp." => &[(1, 30), (3, 25), (4, 20), (5, 15), (7, 5), (2, 5)],
        "serratia_spp." => &[(3, 35), (1, 25), (4, 20), (5, 10), (2, 5), (7, 5)],
        "proteus_spp." => &[(1, 60), (4, 15), (3, 10), (5, 8), (2, 4), (7, 3)],
        "morganella_spp." => &[(1, 50), (4, 20), (3, 15), (5, 8), (2, 4), (7, 3)],
        "p_stuartii" => &[(1, 70), (4, 18), (2, 7), (5, 3), (3, 2)],
        "pseudomonas_aeruginosa" => &[(3, 45), (4, 25), (1, 15), (2, 8), (5, 5), (9, 2)],
        "acinetobacter_baumannii" => &[(3, 40), (4, 25), (1, 15), (5, 10), (2, 5), (7, 5)],
        "stenotrophomonas_maltophilia" => &[(3, 50), (4, 32), (2, 10), (1, 5), (5, 3)],
        "staphylococcus_epidermidis" => &[(4, 55), (9, 20), (2, 15), (1, 5), (6, 3), (10, 2)],
        "salmonella_enterica_serovar_typhi" => &[(4, 45), (7, 40), (5, 8), (3, 4), (6, 2), (10, 1)],
        "salmonella_enterica_serovar_paratyphi_a" => {
            &[(4, 40), (7, 45), (5, 8), (3, 4), (6, 2), (10, 1)]
        }
        "invasive_non-typhoidal_salmonella_spp." => {
            &[(4, 50), (7, 30), (5, 10), (9, 5), (3, 3), (6, 2)]
        }
        "shigella_spp." => &[(7, 95), (4, 3), (5, 1), (10, 1)],
        "vibrio_cholerae" => &[(7, 98), (5, 1), (10, 1)],
        "campylobacter_jejuni" => &[(7, 80), (4, 8), (5, 7), (3, 3), (10, 2)],
        "yersinia_enterocolitica" => &[(7, 80), (5, 12), (4, 4), (3, 2), (10, 2)],
        "clostridioides_difficile" => &[(7, 92), (5, 7), (10, 1)],
        "neisseria_gonorrhoeae" => &[(8, 85), (5, 8), (4, 3), (10, 4)],
        "chlamydia_trachomatis" => &[(8, 80), (5, 10), (4, 5), (10, 5)],
        "mycoplasma_genitalium" => &[(8, 85), (1, 10), (5, 3), (10, 2)],
        "treponema_pallidum" => &[(8, 55), (4, 15), (6, 15), (5, 5), (10, 10)],
        "haemophilus_influenzae" => &[(3, 75), (6, 15), (4, 7), (10, 3)],
        "moraxella_catarrhalis" => &[(3, 90), (4, 7), (10, 3)],
        "neisseria_meningitidis" => &[(6, 65), (4, 25), (3, 8), (10, 2)],
        "bordetella_pertussis" => &[(3, 95), (6, 3), (4, 1), (10, 1)],
        "helicobacter_pylori" => &[(7, 85), (5, 10), (4, 3), (10, 2)],
        "bacteroides_fragilis" => &[(5, 65), (4, 20), (2, 10), (8, 3), (10, 2)],
        "mdr_mycobacterium_tuberculosis" => &[(3, 82), (6, 5), (10, 5), (4, 3), (5, 3), (9, 2)],
        "listeria_monocytogenes" => &[(6, 50), (4, 30), (7, 10), (5, 5), (3, 3), (1, 2)],
        "mycoplasma_pneumoniae" => &[(3, 95), (10, 3), (6, 2)],
        "legionella_pneumophila" => &[(3, 98), (10, 2)],
        "burkholderia_cepacia_complex" => &[(3, 85), (4, 10), (10, 5)],
        _ => &[
            (1, 10),
            (2, 10),
            (3, 10),
            (4, 10),
            (5, 10),
            (6, 10),
            (7, 10),
            (8, 10),
            (9, 10),
            (10, 10),
        ],
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine_v3::rng::splitmix64;

    #[test]
    fn compiled_syndrome_rows_preserve_all_declared_probabilities() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        // Source-derived from official current-v1 `ed0243b4`
        // `syndrome_probabilities_for_bacterium`, preserving canonical
        // bacteria order, row order, and exact integer-percent weights.
        assert_eq!(
            program.compiled_identity().sha256_hex(),
            "45544894f3dc5f42c35bd43d4c1dbaa89e348fa8b2fc2981b8c43ee263befeca"
        );
        for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
            let row = syndrome_distribution(bacteria);
            assert_eq!(
                row.iter()
                    .map(|&(_, percent)| percent as usize)
                    .sum::<usize>(),
                100
            );
            for &(syndrome_idx, percent) in row {
                assert_eq!(
                    program.probability_percent(bacteria_idx, syndrome_idx),
                    percent
                );
            }
        }
        assert_eq!(
            syndrome_distribution("__unmatched_current_v1_fixture__"),
            &[
                (1, 10),
                (2, 10),
                (3, 10),
                (4, 10),
                (5, 10),
                (6, 10),
                (7, 10),
                (8, 10),
                (9, 10),
                (10, 10),
            ]
        );
    }

    #[test]
    fn counter_sampling_preserves_every_ordered_percent_boundary() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
            let row = syndrome_distribution(bacteria);
            for roll in 0..100u8 {
                let draw = if roll == 0 {
                    0
                } else {
                    ((((roll as u128) << 64) + 99) / 100) as u64
                };
                let mut cumulative = 0u8;
                let expected = row
                    .iter()
                    .find_map(|&(syndrome, percent)| {
                        cumulative += percent;
                        (roll < cumulative).then_some(syndrome)
                    })
                    .expect("official current-v1 syndrome row must cover every percent roll");
                assert_eq!(
                    program.sample(bacteria_idx, draw),
                    expected,
                    "bacteria={bacteria} roll={roll} draw={draw:#018x}"
                );
            }
        }
    }

    #[test]
    fn plausible_bacteria_masks_follow_positive_compiled_syndrome_rows() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        assert_eq!(program.plausible_bacteria_mask(0), 0);
        for syndrome in 1..=10u8 {
            let mask = program.plausible_bacteria_mask(1u16 << (syndrome - 1));
            for bacteria in 0..BACTERIA_LIST.len() {
                assert_eq!(
                    mask & (1u64 << bacteria) != 0,
                    program.probability_percent(bacteria, syndrome) > 0,
                    "bacteria={} syndrome={syndrome}",
                    BACTERIA_LIST[bacteria]
                );
            }
        }
    }

    #[test]
    fn counter_sampling_matches_syndrome_probability_moments() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        let trials = 500_000u64;
        for &bacteria_idx in &[0usize, 5, 13, 20, 29, 38, 41] {
            let mut counts = [0u64; 11];
            for trial in 0..trials {
                let syndrome = program.sample(
                    bacteria_idx,
                    splitmix64(trial ^ (bacteria_idx as u64).rotate_left(17)),
                );
                counts[syndrome as usize] += 1;
            }
            for &(syndrome, percent) in syndrome_distribution(BACTERIA_LIST[bacteria_idx]) {
                let expected = trials as f64 * percent as f64 / 100.0;
                let sigma = (expected * (1.0 - percent as f64 / 100.0)).sqrt();
                assert!((counts[syndrome as usize] as f64 - expected).abs() < 6.0 * sigma + 1.0);
            }
        }
    }
}
