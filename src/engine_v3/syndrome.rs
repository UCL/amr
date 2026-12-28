use crate::simulation::population::BACTERIA_LIST;

const ACTIVE_SYNDROME_COUNT: usize = 10;

#[derive(Debug, Clone)]
pub struct SyndromeAcquisitionProgram {
    offsets: Vec<u16>,
    syndrome: Vec<u8>,
    cumulative_per_mille: Vec<u16>,
    plausible_bacteria_by_syndrome: [u64; ACTIVE_SYNDROME_COUNT],
}

impl SyndromeAcquisitionProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.u16_slice("distribution.offset[bacteria_boundary]", &self.offsets);
        identity.u8_slice("distribution.syndrome[entry]", &self.syndrome);
        identity.u16_slice(
            "distribution.cumulative_per_mille[entry]",
            &self.cumulative_per_mille,
        );
        identity.finish("syndrome_acquisition")
    }

    pub fn from_current_science() -> Self {
        let mut offsets = Vec::with_capacity(BACTERIA_LIST.len() + 1);
        let mut syndrome = Vec::new();
        let mut cumulative_per_mille = Vec::new();
        let mut plausible_bacteria_by_syndrome = [0u64; ACTIVE_SYNDROME_COUNT];
        offsets.push(0);
        for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
            let mut cumulative = 0u16;
            for &(syndrome_idx, per_mille) in syndrome_distribution(bacteria) {
                cumulative = cumulative
                    .checked_add(per_mille)
                    .expect("syndrome acquisition weights should fit per thousand");
                syndrome.push(syndrome_idx);
                cumulative_per_mille.push(cumulative);
                if per_mille > 0 {
                    plausible_bacteria_by_syndrome[syndrome_idx as usize - 1] |=
                        1u64 << bacteria_idx;
                }
            }
            assert_eq!(
                cumulative, 1000,
                "syndrome acquisition weights must sum to 1000 for {bacteria}"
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
            cumulative_per_mille,
            plausible_bacteria_by_syndrome,
        }
    }

    #[inline]
    pub fn sample(&self, bacteria_idx: usize, draw: u64) -> u8 {
        let start = self.offsets[bacteria_idx] as usize;
        let end = self.offsets[bacteria_idx + 1] as usize;
        let roll = ((draw as u128 * 1000) >> 64) as u16;
        let selected =
            self.cumulative_per_mille[start..end].partition_point(|&limit| limit <= roll);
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
    fn probability_per_mille(&self, bacteria_idx: usize, syndrome_idx: u8) -> u16 {
        let start = self.offsets[bacteria_idx] as usize;
        let end = self.offsets[bacteria_idx + 1] as usize;
        let mut prior = 0u16;
        for index in start..end {
            let current = self.cumulative_per_mille[index];
            if self.syndrome[index] == syndrome_idx {
                return current - prior;
            }
            prior = current;
        }
        0
    }
}

// Weights per 1,000 acquisitions. Stage 4B(ii) allows a small E. coli
// bone/joint share without rounding it to 0% or inflating it to 1%.
// Provisional allocations and sources are described in the V3 site table.
fn syndrome_distribution(bacteria: &str) -> &'static [(u8, u16)] {
    match bacteria {
        "staphylococcus_aureus" => &[
            (2, 460),
            (4, 250),
            (9, 40),
            (3, 100),
            (5, 80),
            (1, 50),
            (6, 20),
        ],
        "streptococcus_pneumoniae" => &[(3, 740), (6, 160), (4, 80), (10, 20)],
        "streptococcus_pyogenes" => &[(2, 500), (3, 280), (4, 150), (9, 20), (5, 30), (1, 20)],
        "streptococcus_agalactiae" => &[
            (4, 400),
            (6, 250),
            (1, 150),
            (2, 70),
            (9, 30),
            (3, 50),
            (5, 50),
        ],
        "enterococcus_faecalis" => &[(1, 500), (4, 250), (5, 150), (2, 50), (3, 30), (9, 20)],
        "enterococcus_faecium" => &[(1, 450), (4, 300), (5, 150), (2, 50), (3, 30), (9, 20)],
        "escherichia_coli" => &[
            (1, 549),
            (9, 1),
            (4, 200),
            (5, 120),
            (7, 80),
            (2, 30),
            (3, 20),
        ],
        "klebsiella_pneumoniae" => &[
            (3, 400),
            (1, 250),
            (4, 200),
            (5, 100),
            (2, 20),
            (9, 10),
            (7, 20),
        ],
        "enterobacter_spp." => &[(1, 350), (3, 250), (4, 200), (5, 100), (7, 50), (2, 50)],
        "enterobacter_cloacae" => &[(4, 300), (3, 250), (1, 250), (5, 120), (7, 50), (2, 30)],
        "citrobacter_spp." => &[(1, 300), (3, 250), (4, 200), (5, 150), (7, 50), (2, 50)],
        "serratia_spp." => &[(3, 350), (1, 250), (4, 200), (5, 100), (2, 50), (7, 50)],
        "proteus_spp." => &[(1, 600), (4, 150), (3, 100), (5, 80), (2, 40), (7, 30)],
        "morganella_spp." => &[(1, 500), (4, 200), (3, 150), (5, 80), (2, 40), (7, 30)],
        "p_stuartii" => &[(1, 700), (4, 180), (2, 70), (5, 30), (3, 20)],
        "pseudomonas_aeruginosa" => &[(3, 450), (4, 250), (1, 150), (2, 50), (5, 50), (9, 50)],
        "acinetobacter_baumannii" => &[(3, 400), (4, 250), (1, 150), (5, 100), (2, 50), (7, 50)],
        "stenotrophomonas_maltophilia" => &[(3, 500), (4, 320), (2, 100), (1, 50), (5, 30)],
        "staphylococcus_epidermidis" => &[(4, 550), (9, 200), (2, 150), (1, 50), (6, 30), (10, 20)],
        "salmonella_enterica_serovar_typhi" => {
            &[(4, 450), (7, 400), (5, 80), (3, 40), (6, 20), (10, 10)]
        }
        "salmonella_enterica_serovar_paratyphi_a" => {
            &[(4, 400), (7, 450), (5, 80), (3, 40), (6, 20), (10, 10)]
        }
        "invasive_non-typhoidal_salmonella_spp." => {
            &[(4, 500), (7, 300), (5, 100), (9, 50), (3, 30), (6, 20)]
        }
        "shigella_spp." => &[(7, 950), (4, 30), (5, 10), (10, 10)],
        "vibrio_cholerae" => &[(7, 980), (5, 10), (10, 10)],
        "campylobacter_jejuni" => &[(7, 800), (4, 80), (5, 70), (3, 30), (10, 20)],
        "yersinia_enterocolitica" => &[(7, 800), (5, 120), (4, 40), (3, 20), (10, 20)],
        "clostridioides_difficile" => &[(7, 920), (5, 70), (10, 10)],
        "neisseria_gonorrhoeae" => &[(8, 1000)],
        "chlamydia_trachomatis" => &[(8, 1000)],
        "mycoplasma_genitalium" => &[(8, 1000)],
        "treponema_pallidum" => &[(8, 1000)],
        "haemophilus_influenzae" => &[(3, 750), (6, 150), (4, 70), (10, 30)],
        "moraxella_catarrhalis" => &[(3, 900), (4, 70), (10, 30)],
        "neisseria_meningitidis" => &[(6, 650), (4, 250), (3, 80), (10, 20)],
        "bordetella_pertussis" => &[(3, 950), (6, 30), (4, 10), (10, 10)],
        "helicobacter_pylori" => &[(7, 850), (5, 100), (4, 30), (10, 20)],
        "bacteroides_fragilis" => &[(5, 650), (4, 200), (2, 100), (8, 30), (10, 20)],
        "mdr_mycobacterium_tuberculosis" => {
            &[(3, 820), (6, 50), (10, 50), (4, 30), (5, 30), (9, 20)]
        }
        "listeria_monocytogenes" => &[(6, 500), (4, 300), (7, 100), (5, 50), (3, 30), (1, 20)],
        "mycoplasma_pneumoniae" => &[(3, 950), (10, 30), (6, 20)],
        "legionella_pneumophila" => &[(3, 980), (10, 20)],
        "burkholderia_cepacia_complex" => &[(3, 850), (4, 100), (10, 50)],
        _ => &[
            (1, 100),
            (2, 100),
            (3, 100),
            (4, 100),
            (5, 100),
            (6, 100),
            (7, 100),
            (8, 100),
            (9, 100),
            (10, 100),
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
        // Fixed identity includes the per-mille representation.
        assert_eq!(
            program.compiled_identity().sha256_hex(),
            "4fa105d8a3245a68ab4d09bca06639fdf2b273fc1b71fade44ab418f653892ef"
        );
        for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
            let row = syndrome_distribution(bacteria);
            assert_eq!(
                row.iter()
                    .map(|&(_, per_mille)| per_mille as usize)
                    .sum::<usize>(),
                1000
            );
            for &(syndrome_idx, per_mille) in row {
                assert_eq!(
                    program.probability_per_mille(bacteria_idx, syndrome_idx),
                    per_mille
                );
            }
        }
        assert_eq!(
            syndrome_distribution("__unmatched_current_v1_fixture__"),
            &[
                (1, 100),
                (2, 100),
                (3, 100),
                (4, 100),
                (5, 100),
                (6, 100),
                (7, 100),
                (8, 100),
                (9, 100),
                (10, 100),
            ]
        );
    }

    #[test]
    fn bone_joint_site_shares_are_bounded_to_reviewed_rows() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        for (i, &name) in BACTERIA_LIST.iter().enumerate() {
            let per_mille = match name {
                "staphylococcus_aureus" => 40,
                "streptococcus_pyogenes" => 20,
                "streptococcus_agalactiae" => 30,
                "enterococcus_faecalis" | "enterococcus_faecium" => 20,
                "escherichia_coli" => 1,
                "klebsiella_pneumoniae" => 10,
                "staphylococcus_epidermidis" => 200,
                "invasive_non-typhoidal_salmonella_spp." | "pseudomonas_aeruginosa" => 50,
                "mdr_mycobacterium_tuberculosis" => 20, // inactive catalogue position
                _ => 0,
            };
            assert_eq!(program.probability_per_mille(i, 9), per_mille, "{name}");
        }
    }

    #[test]
    fn counter_sampling_preserves_every_ordered_per_mille_boundary() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
            let row = syndrome_distribution(bacteria);
            for roll in 0..1000u16 {
                let draw = if roll == 0 {
                    0
                } else {
                    ((((roll as u128) << 64) + 999) / 1000) as u64
                };
                let mut cumulative = 0u16;
                let expected = row
                    .iter()
                    .find_map(|&(syndrome, per_mille)| {
                        cumulative += per_mille;
                        (roll < cumulative).then_some(syndrome)
                    })
                    .expect("syndrome row must cover every per-mille roll");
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
                    program.probability_per_mille(bacteria, syndrome) > 0,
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
            for &(syndrome, per_mille) in syndrome_distribution(BACTERIA_LIST[bacteria_idx]) {
                let expected = trials as f64 * per_mille as f64 / 1000.0;
                let sigma = (expected * (1.0 - per_mille as f64 / 1000.0)).sqrt();
                assert!((counts[syndrome as usize] as f64 - expected).abs() < 6.0 * sigma + 1.0);
            }
        }
    }
}
