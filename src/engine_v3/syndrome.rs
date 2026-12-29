use crate::simulation::population::BACTERIA_LIST;

const ACTIVE_SYNDROME_COUNT: usize = 10;
const SCALE: u32 = 100_000;
type Weights = [u32; ACTIVE_SYNDROME_COUNT];

#[derive(Debug, Clone)]
pub struct SyndromeAcquisitionProgram {
    offsets: Vec<u16>,
    min_age_days: Vec<u32>,
    cumulative: Vec<Weights>,
    plausible_bacteria_by_syndrome: [u64; ACTIVE_SYNDROME_COUNT],
}

impl SyndromeAcquisitionProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.u16_slice("distribution.offset[bacteria_boundary]", &self.offsets);
        identity.u32("distribution.scale", SCALE);
        identity.u32_slice("distribution.min_age_days[row]", &self.min_age_days);
        identity.u32_slice(
            "distribution.cumulative[row,syndrome]",
            self.cumulative.as_flattened(),
        );
        identity.finish("syndrome_acquisition")
    }

    pub fn from_current_science() -> Self {
        let mut offsets = Vec::with_capacity(BACTERIA_LIST.len() + 1);
        let mut min_age_days = Vec::new();
        let mut cumulative = Vec::new();
        let mut plausible_bacteria_by_syndrome = [0u64; ACTIVE_SYNDROME_COUNT];
        offsets.push(0);
        for (bacteria_idx, &bacteria) in BACTERIA_LIST.iter().enumerate() {
            let rows = syndrome_distribution(bacteria);
            assert_eq!(rows[0].0, 0, "missing initial age for {bacteria}");
            assert!(rows.windows(2).all(|pair| pair[0].0 < pair[1].0));
            for &(age, weights) in rows {
                let mut total = 0u32;
                let mut limits = weights;
                for (site, limit) in limits.iter_mut().enumerate() {
                    // Preserve the all-age surveillance domain. A possible cause
                    // at any age is included, independently of the hidden case.
                    if *limit > 0 {
                        plausible_bacteria_by_syndrome[site] |= 1u64 << bacteria_idx;
                    }
                    total = total.checked_add(*limit).expect("syndrome weight overflow");
                    *limit = total;
                }
                assert_eq!(total, SCALE, "syndrome weights for {bacteria} at day {age}");
                min_age_days.push(age);
                cumulative.push(limits);
            }
            offsets.push(cumulative.len().try_into().expect("too many syndrome rows"));
        }
        Self {
            offsets,
            min_age_days,
            cumulative,
            plausible_bacteria_by_syndrome,
        }
    }

    #[inline]
    fn limits(&self, bacteria_idx: usize, age_days: u32) -> &Weights {
        let start = self.offsets[bacteria_idx] as usize;
        let end = self.offsets[bacteria_idx + 1] as usize;
        // The first row always starts at birth. Only look for later overrides.
        let row = start + self.min_age_days[start + 1..end].partition_point(|&day| day <= age_days);
        &self.cumulative[row]
    }

    /// One primary site per accepted acquisition, using age on that day.
    #[inline]
    pub fn sample(&self, bacteria_idx: usize, age_days: u32, draw: u64) -> u8 {
        let roll = ((draw as u128 * SCALE as u128) >> 64) as u32;
        let limits = self.limits(bacteria_idx, age_days);
        (limits.partition_point(|&limit| limit <= roll) + 1) as u8
    }

    /// Bacteria with positive weight at any age for a visible syndrome.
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
}

// Stage 4C(ii). Each row starts at the indicated age in days and applies
// until the next row. Use the six acquisition age bands, plus day 90 only
// for group B streptococcus and E. coli. See the V3 description, §4.1.
// The H. pylori and MDR-TB entries are inactive catalogue positions.
const YEAR: u32 = 365;
const FALLBACK: &[(u32, Weights)] = &[(0, [10_000; ACTIVE_SYNDROME_COUNT])];

#[rustfmt::skip]
fn syndrome_distribution(bacteria: &str) -> &'static [(u32, Weights)] {
    match bacteria {
        //    Age       UTI    Skin    Resp   Blood   Abdom     CNS      GI Genital    Bone   Other
        "staphylococcus_aureus" => &[
            (      0, [   200,  89280,   5000,    500,   1000,     20,      0,      0,   4000,      0]),
            (18*YEAR, [  1000,  85450,   7000,   1000,   1500,     50,      0,      0,   4000,      0]),
            (70*YEAR, [  2000,  77950,  12000,   2000,   2000,     50,      0,      0,   4000,      0]),
        ],
        "streptococcus_pneumoniae" => &[
            (      0, [     0,      0,  98950,    750,      0,    300,      0,      0,      0,      0]),
            (   YEAR, [     0,      0,  99400,    450,      0,    150,      0,      0,      0,      0]),
            ( 5*YEAR, [     0,      0,  99800,    150,      0,     50,      0,      0,      0,      0]),
            (50*YEAR, [     0,      0,  99600,    300,      0,    100,      0,      0,      0,      0]),
            (70*YEAR, [     0,      0,  99250,    600,      0,    150,      0,      0,      0,      0]),
        ],
        "streptococcus_pyogenes" => &[
            (      0, [     0,  76500,  20000,   1500,      0,      0,      0,      0,   2000,      0]),
            (   YEAR, [     0,  42500,  55000,    500,      0,      0,      0,      0,   2000,      0]),
            ( 5*YEAR, [     0,  12800,  85000,    200,      0,      0,      0,      0,   2000,      0]),
            (18*YEAR, [     0,  32500,  65000,    500,      0,      0,      0,      0,   2000,      0]),
            (50*YEAR, [     0,  61500,  35000,   1500,      0,      0,      0,      0,   2000,      0]),
            (70*YEAR, [     0,  80000,  15000,   3000,      0,      0,      0,      0,   2000,      0]),
        ],
        "streptococcus_agalactiae" => &[
            (      0, [  3000,   1000,  12000,  65000,      0,  16000,      0,      0,   3000,      0]),
            (     90, [ 20000,  12000,  15000,  43000,   2000,   5000,      0,      0,   3000,      0]),
            (   YEAR, [ 30000,  36000,  10000,  15000,   5000,   1000,      0,      0,   3000,      0]),
            (18*YEAR, [ 45000,  26850,   5000,  15000,   5000,    150,      0,      0,   3000,      0]),
            (50*YEAR, [ 30000,  33800,   8000,  20000,   5000,    200,      0,      0,   3000,      0]),
        ],
        "enterococcus_faecalis" => &[
            (      0, [ 58000,   5000,   3000,  12000,  20000,      0,      0,      0,   2000,      0]),
        ],
        "enterococcus_faecium" => &[
            (      0, [ 47000,   5000,   3000,  16000,  27000,      0,      0,      0,   2000,      0]),
        ],
        //    Age       UTI    Skin    Resp   Blood   Abdom     CNS      GI Genital    Bone   Other
        "escherichia_coli" => &[
            (      0, [ 45000,    200,   1000,  10000,   2000,    700,  41000,      0,    100,      0]),
            (     90, [ 24000,    200,    200,   1000,   1000,    100,  73400,      0,    100,      0]),
            (   YEAR, [ 20000,    200,    100,    150,   1000,     10,  78440,      0,    100,      0]),
            ( 5*YEAR, [ 34000,    200,    100,    100,   1500,      2,  63998,      0,    100,      0]),
            (18*YEAR, [ 52000,    250,    100,    200,   2000,      2,  45348,      0,    100,      0]),
            (50*YEAR, [ 62000,    300,    200,    350,   2500,      3,  34547,      0,    100,      0]),
            (70*YEAR, [ 70000,    400,    400,    650,   3000,      5,  25445,      0,    100,      0]),
        ],
        "klebsiella_pneumoniae" => &[
            (      0, [ 18000,   3000,  51000,  18000,   8000,   1000,      0,      0,   1000,      0]),
            (   YEAR, [ 27000,   3000,  52900,   6000,  10000,    100,      0,      0,   1000,      0]),
            (18*YEAR, [ 32000,   3000,  44900,   7000,  12000,    100,      0,      0,   1000,      0]),
            (70*YEAR, [ 40000,   3000,  37900,   8000,  10000,    100,      0,      0,   1000,      0]),
        ],
        "enterobacter_spp." | "enterobacter_cloacae" => &[
            (      0, [ 40000,   5000,  30000,  10000,  15000,      0,      0,      0,      0,      0]),
        ],
        "citrobacter_spp." => &[
            (      0, [ 50000,   5000,  20000,  10000,  15000,      0,      0,      0,      0,      0]),
        ],
        "serratia_spp." => &[
            (      0, [ 30000,  10000,  40000,  12000,   8000,      0,      0,      0,      0,      0]),
        ],
        //    Age       UTI    Skin    Resp   Blood   Abdom     CNS      GI Genital    Bone   Other
        "proteus_spp." => &[
            (      0, [ 60000,  10000,  15000,   7000,   8000,      0,      0,      0,      0,      0]),
            (18*YEAR, [ 68000,   8000,  10000,   6000,   8000,      0,      0,      0,      0,      0]),
            (70*YEAR, [ 80000,   5000,   5000,   5000,   5000,      0,      0,      0,      0,      0]),
        ],
        "morganella_spp." => &[
            (      0, [ 55000,   7000,  15000,  10000,  13000,      0,      0,      0,      0,      0]),
        ],
        "p_stuartii" => &[
            (      0, [ 80000,   7000,   3000,   5000,   5000,      0,      0,      0,      0,      0]),
        ],
        "pseudomonas_aeruginosa" => &[
            (      0, [ 21000,  10000,  48000,  10000,   6000,      0,      0,      0,   5000,      0]),
        ],
        "acinetobacter_baumannii" => &[
            (      0, [ 15000,  10000,  60000,  10000,   5000,      0,      0,      0,      0,      0]),
        ],
        "stenotrophomonas_maltophilia" => &[
            (      0, [  8000,   5000,  65000,  17000,   5000,      0,      0,      0,      0,      0]),
        ],
        "staphylococcus_epidermidis" => &[
            (      0, [  5000,  15000,      0,  50000,      0,      0,      0,      0,  20000,  10000]),
        ],
        //    Age       UTI    Skin    Resp   Blood   Abdom     CNS      GI Genital    Bone   Other
        "salmonella_enterica_serovar_typhi" => &[
            (      0, [     0,      0,      0,  45000,   3000,      0,  52000,      0,      0,      0]),
        ],
        "salmonella_enterica_serovar_paratyphi_a" => &[
            (      0, [     0,      0,      0,  40000,   3000,      0,  57000,      0,      0,      0]),
        ],
        "invasive_non-typhoidal_salmonella_spp." => &[
            (      0, [     0,      0,   2000,  88000,   3000,   2000,      0,      0,   5000,      0]),
            ( 5*YEAR, [     0,      0,   2000,  89500,   3000,    500,      0,      0,   5000,      0]),
        ],
        "shigella_spp." => &[
            (      0, [     0,      0,      0,      0,      0,      0, 100000,      0,      0,      0]),
        ],
        "vibrio_cholerae" => &[
            (      0, [     0,      0,      0,      0,      0,      0, 100000,      0,      0,      0]),
        ],
        "campylobacter_jejuni" => &[
            (      0, [     0,      0,      0,      0,      0,      0, 100000,      0,      0,      0]),
        ],
        "yersinia_enterocolitica" => &[
            (      0, [     0,      0,      0,      0,   5000,      0,  95000,      0,      0,      0]),
        ],
        "clostridioides_difficile" => &[
            (      0, [     0,      0,      0,      0,      0,      0, 100000,      0,      0,      0]),
        ],
        //    Age       UTI    Skin    Resp   Blood   Abdom     CNS      GI Genital    Bone   Other
        "neisseria_gonorrhoeae" => &[
            (      0, [     0,      0,      0,      0,      0,      0,      0, 100000,      0,      0]),
        ],
        "chlamydia_trachomatis" => &[
            (      0, [     0,      0,      0,      0,      0,      0,      0, 100000,      0,      0]),
        ],
        "mycoplasma_genitalium" => &[
            (      0, [     0,      0,      0,      0,      0,      0,      0, 100000,      0,      0]),
        ],
        "treponema_pallidum" => &[
            (      0, [     0,      0,      0,      0,      0,      0,      0, 100000,      0,      0]),
        ],
        "haemophilus_influenzae" => &[
            (      0, [     0,      0,  98900,    600,      0,    500,      0,      0,      0,      0]),
            (   YEAR, [     0,      0,  99500,    300,      0,    200,      0,      0,      0,      0]),
            ( 5*YEAR, [     0,      0,  99870,    100,      0,     30,      0,      0,      0,      0]),
            (70*YEAR, [     0,      0,  99350,    600,      0,     50,      0,      0,      0,      0]),
        ],
        "moraxella_catarrhalis" => &[
            (      0, [     0,      0, 100000,      0,      0,      0,      0,      0,      0,      0]),
        ],
        //    Age       UTI    Skin    Resp   Blood   Abdom     CNS      GI Genital    Bone   Other
        "neisseria_meningitidis" => &[
            (      0, [     0,      0,   2000,  43000,      0,  55000,      0,      0,      0,      0]),
            ( 5*YEAR, [     0,      0,   5000,  45000,      0,  50000,      0,      0,      0,      0]),
            (50*YEAR, [     0,      0,  15000,  50000,      0,  35000,      0,      0,      0,      0]),
        ],
        "bordetella_pertussis" => &[
            (      0, [     0,      0, 100000,      0,      0,      0,      0,      0,      0,      0]),
        ],
        "helicobacter_pylori" => &[
            (      0, [     0,      0,      0,   3000,  10000,      0,  85000,      0,      0,   2000]),
        ],
        "bacteroides_fragilis" => &[
            (      0, [     0,  12000,      0,   5000,  80000,      0,      0,   3000,      0,      0]),
        ],
        "mdr_mycobacterium_tuberculosis" => &[
            (      0, [     0,      0,  82000,   3000,   3000,   5000,      0,      0,   2000,   5000]),
        ],
        //    Age       UTI    Skin    Resp   Blood   Abdom     CNS      GI Genital    Bone   Other
        "listeria_monocytogenes" => &[
            (      0, [     0,      0,      0,  60000,      0,  40000,      0,      0,      0,      0]),
            (   YEAR, [     0,      0,      0,  65000,      0,  35000,      0,      0,      0,      0]),
            (70*YEAR, [     0,      0,      0,  75000,      0,  25000,      0,      0,      0,      0]),
        ],
        "mycoplasma_pneumoniae" => &[
            (      0, [     0,      0, 100000,      0,      0,      0,      0,      0,      0,      0]),
        ],
        "legionella_pneumophila" => &[
            (      0, [     0,      0, 100000,      0,      0,      0,      0,      0,      0,      0]),
        ],
        "burkholderia_cepacia_complex" => &[
            (      0, [     0,      0,  95000,   5000,      0,      0,      0,      0,      0,      0]),
        ],
        _ => FALLBACK,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::engine_v3::rng::splitmix64;
    use crate::simulation::population::AgeCategory;

    #[test]
    fn compiled_syndrome_rows_preserve_all_declared_probabilities() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        assert_eq!(
            program.compiled_identity().sha256_hex(),
            "8d341b49bac9d201f75289426193428939cc53839c9fdbb80eb5ef63937bafed"
        );
        assert_eq!(syndrome_distribution("unknown"), FALLBACK);
        for (idx, &name) in BACTERIA_LIST.iter().enumerate() {
            let rows = syndrome_distribution(name);
            assert_ne!(rows, FALLBACK, "{name}");
            for (i, &(start, weights)) in rows.iter().enumerate() {
                if start == 90 {
                    assert!(matches!(
                        name,
                        "escherichia_coli" | "streptococcus_agalactiae"
                    ));
                } else if start != 0 {
                    assert_ne!(
                        AgeCategory::from_age_days(start as i32),
                        AgeCategory::from_age_days(start as i32 - 1),
                        "{name}"
                    );
                }
                let last = rows.get(i + 1).map_or(u32::MAX, |next| next.0 - 1);
                for age in [start, last] {
                    let limits = program.limits(idx, age);
                    let mut lower = 0;
                    for (&upper, weight) in limits.iter().zip(weights) {
                        assert_eq!(upper - lower, weight, "{name} at {age}");
                        lower = upper;
                    }
                    assert_eq!(lower, 100_000);
                }
            }
        }
    }

    #[test]
    fn bone_joint_site_shares_are_bounded_to_reviewed_rows() {
        for &name in &BACTERIA_LIST {
            let expected = match name {
                "staphylococcus_aureus" => 4_000,
                "streptococcus_pyogenes" => 2_000,
                "streptococcus_agalactiae" => 3_000,
                "enterococcus_faecalis" | "enterococcus_faecium" => 2_000,
                "escherichia_coli" => 100,
                "klebsiella_pneumoniae" => 1_000,
                "staphylococcus_epidermidis" => 20_000,
                "invasive_non-typhoidal_salmonella_spp." | "pseudomonas_aeruginosa" => 5_000,
                "mdr_mycobacterium_tuberculosis" => 2_000, // inactive catalogue position
                _ => 0,
            };
            for &(age, row) in syndrome_distribution(name) {
                assert_eq!(row[8], expected, "{name} at {age}");
            }
        }
    }

    #[test]
    fn counter_sampling_preserves_every_interval_including_rare_sites() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        for (idx, &name) in BACTERIA_LIST.iter().enumerate() {
            for &(age, weights) in syndrome_distribution(name) {
                let mut lower = 0u128;
                for (site, weight) in weights.into_iter().enumerate() {
                    if weight == 0 {
                        continue;
                    }
                    let upper = lower + weight as u128;
                    let first = (lower << 64).div_ceil(100_000);
                    let last = (upper << 64).div_ceil(100_000) - 1;
                    for draw in [first, last] {
                        assert_eq!(
                            program.sample(idx, age, draw as u64),
                            (site + 1) as u8,
                            "{name} age {age} draw {draw}"
                        );
                    }
                    lower = upper;
                }
                assert_eq!(lower, 100_000);
            }
        }
    }

    #[test]
    fn plausible_bacteria_masks_follow_positive_compiled_syndrome_rows() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        assert_eq!(program.plausible_bacteria_mask(0), 0);
        for site in 0..ACTIVE_SYNDROME_COUNT {
            let mask = program.plausible_bacteria_mask(1u16 << site);
            for (idx, &name) in BACTERIA_LIST.iter().enumerate() {
                assert_eq!(
                    mask & (1u64 << idx) != 0,
                    syndrome_distribution(name)
                        .iter()
                        .any(|(_, weights)| weights[site] > 0),
                    "{name} site {}",
                    site + 1
                );
            }
        }
    }

    #[test]
    fn acquisition_preserves_special_sites_and_age_overrides() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        let index = |name: &str| BACTERIA_LIST.iter().position(|&b| b == name).unwrap();
        for (name, syndrome) in [
            ("clostridioides_difficile", 7),
            ("vibrio_cholerae", 7),
            ("campylobacter_jejuni", 7),
            ("shigella_spp.", 7),
            ("mycoplasma_pneumoniae", 3),
            ("bordetella_pertussis", 3),
            ("neisseria_gonorrhoeae", 8),
            ("chlamydia_trachomatis", 8),
            ("mycoplasma_genitalium", 8),
            ("treponema_pallidum", 8),
        ] {
            for &(age, _) in syndrome_distribution(name) {
                for draw in [0, u64::MAX] {
                    assert_eq!(program.sample(index(name), age, draw), syndrome);
                }
            }
        }
        for &(_, row) in syndrome_distribution("invasive_non-typhoidal_salmonella_spp.") {
            assert_eq!(row[6], 0);
        }
        // Same draw, different age on the acquisition day.
        let gbs = index("streptococcus_agalactiae");
        let draw = u64::MAX / 10;
        assert_eq!(program.sample(gbs, 89, draw), 3);
        assert_eq!(program.sample(gbs, 90, draw), 1);
        let ecoli = index("escherichia_coli");
        let draw = u64::MAX / 2;
        assert_eq!(program.sample(ecoli, 18 * YEAR - 1, draw), 7);
        assert_eq!(program.sample(ecoli, 18 * YEAR, draw), 1);
    }

    #[test]
    fn counter_sampling_matches_syndrome_probability_moments() {
        let program = SyndromeAcquisitionProgram::from_current_science();
        let trials = 500_000u64;
        for &(idx, age) in &[
            (0usize, 0),
            (3, 90),
            (5, YEAR),
            (6, 25 * YEAR),
            (13, 70 * YEAR),
            (20, 0),
            (29, 0),
            (38, 0),
            (41, 0),
        ] {
            let mut counts = [0u64; 11];
            for trial in 0..trials {
                let syndrome =
                    program.sample(idx, age, splitmix64(trial ^ (idx as u64).rotate_left(17)));
                counts[syndrome as usize] += 1;
            }
            let mut lower = 0;
            for (site, &limit) in program.limits(idx, age).iter().enumerate() {
                let p = (limit - lower) as f64 / 100_000.0;
                let expected = trials as f64 * p;
                let sigma = (expected * (1.0 - p)).sqrt();
                assert!((counts[site + 1] as f64 - expected).abs() < 6.0 * sigma + 1.0);
                lower = limit;
            }
        }
    }
}
