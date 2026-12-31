//! EQ-01 P4b residual tests: R9 conditional follow-on draws (R9-REM-COND),
//! output-mode identity, and the engine-level parameter-use audit.
//!
//! Test-only. Nothing here changes a production code path. The R9 protocol
//! executor and the parameter sweep are CPU-bound and are meant to run with
//! `cargo test --release`.

use sha2::{Digest, Sha256};
use std::fmt::Write as _;

fn sha256_hex(bytes: &[u8]) -> String {
    let mut hex = String::with_capacity(64);
    for byte in Sha256::digest(bytes) {
        write!(hex, "{byte:02x}").expect("writing to a String cannot fail");
    }
    hex
}

/// Byte-wise sorted key set, one key plus LF each (the canonical form used by
/// `compiled_stack_parameter_accessor_consumption_audit`).
fn key_set_sha256<'a>(keys: impl IntoIterator<Item = &'a String>) -> String {
    let mut sorted = keys.into_iter().collect::<Vec<_>>();
    sorted.sort();
    let mut bytes = Vec::new();
    for key in sorted {
        bytes.extend_from_slice(key.as_bytes());
        bytes.push(b'\n');
    }
    sha256_hex(&bytes)
}

fn squash_whitespace(text: &str) -> String {
    text.chars().filter(|c| !c.is_whitespace()).collect()
}

mod r9_rem_cond {
    //! Execute the archived prospective protocol
    //! `R9_REM_COND_PROTOCOL.md (16 October 2026)`,
    //! revision r1 (SHA-256
    //! 5ce9d28681baa501e8843addde2e08e067905fa100b8536ab401e1418e6b5418),
    //! frozen before this test was first built or run. Section numbers refer
    //! to that protocol. The follow-on draws use the production
    //! `crate::engine_v3::rng::splitmix64`; the production salt/threshold
    //! formulas are pinned to the source text of `acquisition.rs` and
    //! `genotype_epoch.rs` (section 9 pre-conditions).

    use super::{sha256_hex, squash_whitespace};
    use crate::engine_v3::rng::splitmix64;
    use rand::{RngCore, SeedableRng};
    use rand_chacha::ChaCha12Rng;
    use std::fmt::Write as _;
    use std::time::Instant;

    const PROTOCOL_R1_SHA256: &str =
        "5ce9d28681baa501e8843addde2e08e067905fa100b8536ab401e1418e6b5418";

    // Section 3: exact production salts and multipliers.
    const GATE_SALT: u64 = 0xC0AC_29B7_C97C_50DD;
    const MECHANISM_MULTIPLIER: u64 = 0x9E37_79B9_7F4A_7C15;
    const MECHANISM_SALT: u64 = 0x3F84_D5B5_B547_0917;
    const HUMAN_SALT: u64 = 0x4528_21E6_38D0_1377;
    const PROFILE_SALT: u64 = 0xBE54_66CF_34E9_0C6C;
    const EXOGENOUS_MULTIPLIER: u64 = 0xA24B_AED4_963E_E407;
    const EXOGENOUS_SALT: u64 = 0x9FB2_1C65_1E98_DF25;
    const CARRIAGE_GATE_SALT: u64 = 0xA409_3822_299F_31D0;
    const MECHANISMS: usize = 46;
    const P: f64 = 0.5;
    const Q: f64 = 0.7;
    const SPLIT: f64 = 0.5;

    // Sections 6 and 7: tolerance and decision constants, fixed in advance.
    const EPSILON: f64 = 0.005;
    const Z: f64 = 5.45;
    const ALPHA_CELL: f64 = 5.04e-8;
    const MIN_SAMPLED_N: u64 = 1_000_000;

    // Section 4: strata, samplers and sample sizes.
    const N_SAMPLED: u64 = 10_000_000;
    const ORBIT_STATE: u64 = 0x524E_475F_5239_5F31;
    const CHACHA_SEED: u64 = 0x5239_5245_4D43_4F4E;
    const SAMPLED_STRATA: [f64; 7] = [1.0, 0.5, 0.1, 0.01, 0.001, 1e-4, 1e-6];
    const EXHAUSTIVE_WORDS: u64 = 1 << 24;
    const COUNT_SET_SIZES: [usize; 5] = [2, 4, 8, 16, 46];
    const CELLS_PER_RUN: usize = 1 + 2 + 1 + 46 + 92 + 46 + 46 + 1035 + 5;
    const SAMPLED_DECISION_CELLS: usize = 14 * CELLS_PER_RUN;
    const TWO_POW_53: f64 = 9_007_199_254_740_992.0;

    /// The production `unit_f64`; its exact text is pinned in both
    /// acquisition.rs and genotype_epoch.rs by `assert_production_mapping`.
    #[inline(always)]
    fn unit_f64(draw: u64) -> f64 {
        ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    /// The production follow-on mapping, or one of the section 9 sensitivity
    /// mutations (which never enter the decision family).
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    enum Mapping {
        Production,
        AliasMechanismZeroToGate,
        UnmixedSaltedXor,
        BiasedMechanismSeven,
    }

    impl Mapping {
        #[inline(always)]
        fn draw(self, x: u64, salt: u64) -> f64 {
            if self == Mapping::UnmixedSaltedXor {
                unit_f64(x ^ salt)
            } else {
                unit_f64(splitmix64(x ^ salt))
            }
        }

        #[inline(always)]
        fn mechanism_salt(self, mechanism: usize) -> u64 {
            if self == Mapping::AliasMechanismZeroToGate && mechanism == 0 {
                GATE_SALT
            } else {
                (mechanism as u64).wrapping_mul(MECHANISM_MULTIPLIER) ^ MECHANISM_SALT
            }
        }

        #[inline(always)]
        fn mechanism_threshold(self, mechanism: usize) -> f64 {
            if self == Mapping::BiasedMechanismSeven && mechanism == 7 {
                Q + 0.012
            } else {
                Q
            }
        }
    }

    struct Counts {
        words: u64,
        by_source: [u64; 2],
        carriage_gate: u64,
        gate: u64,
        gate_by_source: [u64; 2],
        mechanism: [u64; MECHANISMS],
        mechanism_by_source: [[u64; MECHANISMS]; 2],
        exogenous_eligible: [u64; MECHANISMS],
        exogenous_mechanism: [u64; MECHANISMS],
        profile_eligible: u64,
        profile_mechanism: [u64; MECHANISMS],
        pairs: Vec<u64>,
        count_histograms: [[u64; MECHANISMS + 1]; COUNT_SET_SIZES.len()],
    }

    impl Counts {
        fn new() -> Self {
            Self {
                words: 0,
                by_source: [0; 2],
                carriage_gate: 0,
                gate: 0,
                gate_by_source: [0; 2],
                mechanism: [0; MECHANISMS],
                mechanism_by_source: [[0; MECHANISMS]; 2],
                exogenous_eligible: [0; MECHANISMS],
                exogenous_mechanism: [0; MECHANISMS],
                profile_eligible: 0,
                profile_mechanism: [0; MECHANISMS],
                pairs: vec![0; MECHANISMS * MECHANISMS],
                count_histograms: [[0; MECHANISMS + 1]; COUNT_SET_SIZES.len()],
            }
        }

        /// One accepted word `x`: every follow-on role draw the production
        /// infection path would make from `event.stream == x`.
        #[inline]
        fn observe(&mut self, x: u64, mapping: Mapping) {
            self.words += 1;
            let human = mapping.draw(x, HUMAN_SALT) < SPLIT;
            let source = usize::from(human);
            self.by_source[source] += 1;
            if mapping.draw(x, CARRIAGE_GATE_SALT) < SPLIT {
                self.carriage_gate += 1;
            }
            if mapping.draw(x, GATE_SALT) >= P {
                return;
            }
            self.gate += 1;
            self.gate_by_source[source] += 1;
            let mut mask = 0u64;
            for mechanism in 0..MECHANISMS {
                if mapping.draw(x, mapping.mechanism_salt(mechanism))
                    < mapping.mechanism_threshold(mechanism)
                {
                    mask |= 1u64 << mechanism;
                }
            }
            let mut bits = mask;
            while bits != 0 {
                let mechanism = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                self.mechanism[mechanism] += 1;
                self.mechanism_by_source[source][mechanism] += 1;
            }
            if human {
                if mapping.draw(x, PROFILE_SALT) < SPLIT {
                    self.profile_eligible += 1;
                    let mut bits = mask;
                    while bits != 0 {
                        let mechanism = bits.trailing_zeros() as usize;
                        bits &= bits - 1;
                        self.profile_mechanism[mechanism] += 1;
                    }
                }
            } else {
                for mechanism in 0..MECHANISMS {
                    let salt =
                        (mechanism as u64).wrapping_mul(EXOGENOUS_MULTIPLIER) ^ EXOGENOUS_SALT;
                    if mapping.draw(x, salt) >= SPLIT {
                        self.exogenous_eligible[mechanism] += 1;
                        self.exogenous_mechanism[mechanism] += (mask >> mechanism) & 1;
                    }
                }
            }
            let mut outer = mask;
            while outer != 0 {
                let first = outer.trailing_zeros() as usize;
                outer &= outer - 1;
                let mut inner = outer;
                while inner != 0 {
                    let second = inner.trailing_zeros() as usize;
                    inner &= inner - 1;
                    self.pairs[first * MECHANISMS + second] += 1;
                }
            }
            for (slot, &size) in COUNT_SET_SIZES.iter().enumerate() {
                let set = (1u64 << size) - 1;
                self.count_histograms[slot][(mask & set).count_ones() as usize] += 1;
            }
        }
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    enum Sampler {
        Orbit,
        ChaCha,
    }

    #[derive(Clone, Copy, Debug)]
    enum Stratum {
        Sampled(f64),
        Exhaustive,
    }

    #[derive(Clone, Debug)]
    struct RunSpec {
        label: String,
        stratum: Stratum,
        sampler: Sampler,
        mapping: Mapping,
        words: u64,
    }

    /// `K_c = ceil(c * 2^53)`: acceptance `unit_f64(x) < c` is exactly
    /// `(x >> 11) < K_c` on the 53-bit grid.
    fn acceptance_units(acceptance: f64) -> u64 {
        let units = (acceptance * TWO_POW_53).ceil();
        assert!(
            (1.0..=TWO_POW_53).contains(&units),
            "acceptance {acceptance} lies outside (0, 1]"
        );
        units as u64
    }

    /// Section 4 exact conditional sampler: `X` is uniform on `A_c` whenever
    /// the base word is uniform (disjoint high and low bit fields).
    fn execute(spec: &RunSpec) -> Counts {
        let mut counts = Counts::new();
        match spec.stratum {
            Stratum::Exhaustive => {
                for x in 0..EXHAUSTIVE_WORDS {
                    counts.observe(x, spec.mapping);
                }
            }
            Stratum::Sampled(acceptance) => {
                let units = acceptance_units(acceptance);
                let bits = if units <= 1 {
                    0
                } else {
                    64 - (units - 1).leading_zeros()
                };
                assert!(bits <= 53, "acceptance grid exceeds 53 bits");
                let mut orbit = ORBIT_STATE;
                let mut chacha = ChaCha12Rng::seed_from_u64(CHACHA_SEED);
                while counts.words < spec.words {
                    let word = match spec.sampler {
                        Sampler::Orbit => {
                            orbit = splitmix64(orbit);
                            orbit
                        }
                        Sampler::ChaCha => chacha.next_u64(),
                    };
                    let high = if bits == 0 { 0 } else { word >> (64 - bits) };
                    if high >= units {
                        continue;
                    }
                    counts.observe((high << 11) | (word & 0x7FF), spec.mapping);
                }
            }
        }
        counts
    }

    #[derive(Clone, Debug)]
    struct Cell {
        family: &'static str,
        index: String,
        n: u64,
        successes: u64,
        target: f64,
        estimate: f64,
        half_width: f64,
        margin: f64,
        pass: bool,
    }

    fn bernoulli_cell(
        family: &'static str,
        index: String,
        successes: u64,
        n: u64,
        target: f64,
        exact: bool,
    ) -> Cell {
        let estimate = if n == 0 {
            f64::NAN
        } else {
            successes as f64 / n as f64
        };
        let half_width = if exact || n == 0 {
            0.0
        } else {
            Z * (0.25 / n as f64).sqrt()
        };
        let margin = EPSILON - ((estimate - target).abs() + half_width);
        let pass = n > 0 && (exact || n >= MIN_SAMPLED_N) && margin >= 0.0;
        Cell {
            family,
            index,
            n,
            successes,
            target,
            estimate,
            half_width,
            margin,
            pass,
        }
    }

    fn binomial_cdf(trials: usize, probability: f64) -> Vec<f64> {
        let mut mass = (1.0 - probability).powi(trials as i32);
        let mut total = 0.0;
        let mut cumulative = Vec::with_capacity(trials + 1);
        for successes in 0..=trials {
            total += mass;
            cumulative.push(total);
            if successes < trials {
                mass *= (trials - successes) as f64 / (successes + 1) as f64 * probability
                    / (1.0 - probability);
            }
        }
        cumulative
    }

    /// F9: Kolmogorov distance between the empirical count law and
    /// Binomial(k, q), with the DKW band for sampled runs.
    fn count_law_cell(
        index: String,
        histogram: &[u64],
        trials: usize,
        n: u64,
        exact: bool,
    ) -> Cell {
        let cdf = binomial_cdf(trials, Q);
        let mut cumulative = 0u64;
        let mut distance = if n == 0 { f64::NAN } else { 0.0 };
        for successes in 0..=trials {
            cumulative += histogram[successes];
            if n > 0 {
                distance = distance.max((cumulative as f64 / n as f64 - cdf[successes]).abs());
            }
        }
        assert_eq!(
            cumulative, n,
            "count histogram {index} must cover every gated word"
        );
        let half_width = if exact || n == 0 {
            0.0
        } else {
            ((2.0 / ALPHA_CELL).ln() / (2.0 * n as f64)).sqrt()
        };
        let margin = EPSILON - (distance + half_width);
        let pass = n > 0 && (exact || n >= MIN_SAMPLED_N) && margin >= 0.0;
        Cell {
            family: "F9",
            index,
            n,
            successes: distance.to_bits(),
            target: 0.0,
            estimate: distance,
            half_width,
            margin,
            pass,
        }
    }

    /// Section 5: the 1274 cells of one run, in a fixed order.
    fn evaluate(counts: &Counts, exact: bool) -> Vec<Cell> {
        let mut cells = Vec::with_capacity(CELLS_PER_RUN);
        cells.push(bernoulli_cell(
            "F1",
            "gate".into(),
            counts.gate,
            counts.words,
            P,
            exact,
        ));
        for source in 0..2 {
            cells.push(bernoulli_cell(
                "F2",
                format!("gate|H={source}"),
                counts.gate_by_source[source],
                counts.by_source[source],
                P,
                exact,
            ));
        }
        cells.push(bernoulli_cell(
            "F3",
            "carriage_gate".into(),
            counts.carriage_gate,
            counts.words,
            SPLIT,
            exact,
        ));
        for mechanism in 0..MECHANISMS {
            cells.push(bernoulli_cell(
                "F4",
                format!("m={mechanism}"),
                counts.mechanism[mechanism],
                counts.gate,
                Q,
                exact,
            ));
        }
        for source in 0..2 {
            for mechanism in 0..MECHANISMS {
                cells.push(bernoulli_cell(
                    "F5",
                    format!("m={mechanism}|H={source}"),
                    counts.mechanism_by_source[source][mechanism],
                    counts.gate_by_source[source],
                    Q,
                    exact,
                ));
            }
        }
        for mechanism in 0..MECHANISMS {
            cells.push(bernoulli_cell(
                "F6",
                format!("m={mechanism}|H=0,E'"),
                counts.exogenous_mechanism[mechanism],
                counts.exogenous_eligible[mechanism],
                Q,
                exact,
            ));
        }
        for mechanism in 0..MECHANISMS {
            cells.push(bernoulli_cell(
                "F7",
                format!("m={mechanism}|H=1,P"),
                counts.profile_mechanism[mechanism],
                counts.profile_eligible,
                Q,
                exact,
            ));
        }
        for first in 0..MECHANISMS {
            for second in (first + 1)..MECHANISMS {
                cells.push(bernoulli_cell(
                    "F8",
                    format!("m={first}&m={second}"),
                    counts.pairs[first * MECHANISMS + second],
                    counts.gate,
                    Q * Q,
                    exact,
                ));
            }
        }
        for (slot, &size) in COUNT_SET_SIZES.iter().enumerate() {
            cells.push(count_law_cell(
                format!("S_{size}"),
                &counts.count_histograms[slot],
                size,
                counts.gate,
                exact,
            ));
        }
        assert_eq!(cells.len(), CELLS_PER_RUN);
        cells
    }

    fn summarize(label: &str, counts: &Counts, cells: &[Cell]) {
        let mut line = format!(
            "R9_REM_COND_RUN run={label} words={} gated={}",
            counts.words, counts.gate
        );
        for family in ["F1", "F2", "F3", "F4", "F5", "F6", "F7", "F8", "F9"] {
            let members = cells
                .iter()
                .filter(|cell| cell.family == family)
                .collect::<Vec<_>>();
            let fails = members.iter().filter(|cell| !cell.pass).count();
            let min_n = members.iter().map(|cell| cell.n).min().unwrap_or(0);
            let max_deviation = members
                .iter()
                .map(|cell| {
                    if family == "F9" {
                        cell.estimate
                    } else {
                        (cell.estimate - cell.target).abs()
                    }
                })
                .fold(0.0f64, f64::max);
            let min_margin = members
                .iter()
                .map(|cell| cell.margin)
                .fold(f64::INFINITY, f64::min);
            write!(
                line,
                " {family}:cells={},fails={fails},min_n={min_n},max_abs_dev={max_deviation:.6},min_margin={min_margin:.6}",
                members.len()
            )
            .expect("writing to a String cannot fail");
        }
        println!("{line}");
    }

    /// Section 8 replays the archived 2,000,000-input, 60-cell
    /// diagnostic (`audit_r9_rng_numerics.py, 25 September 2026,`
    /// `conditioned_rehash_summary`).
    fn retained_two_million_diagnostic() -> ([u64; 5], f64, f64) {
        const ACCEPTANCE: [f64; 5] = [0.001, 0.01, 0.1, 0.5, 1.0];
        const TARGETS: [f64; 3] = [0.35, 0.5, 0.7];
        const SALTS: [u64; 4] = [CARRIAGE_GATE_SALT, HUMAN_SALT, GATE_SALT, MECHANISM_SALT];
        let mut accepted = [0u64; 5];
        let mut successes = [[[0u64; 3]; 5]; 4];
        let mut state = ORBIT_STATE;
        for _ in 0..2_000_000 {
            state = splitmix64(state);
            let acceptance_unit = unit_f64(state);
            let downstream = SALTS.map(|salt| unit_f64(splitmix64(state ^ salt)));
            for (stratum, &probability) in ACCEPTANCE.iter().enumerate() {
                if acceptance_unit >= probability {
                    continue;
                }
                accepted[stratum] += 1;
                for (salt, &value) in downstream.iter().enumerate() {
                    for (target_index, &target) in TARGETS.iter().enumerate() {
                        successes[salt][stratum][target_index] += u64::from(value < target);
                    }
                }
            }
        }
        let mut max_abs_z = 0.0f64;
        let mut max_abs_difference = 0.0f64;
        for salt_successes in &successes {
            for (stratum, stratum_successes) in salt_successes.iter().enumerate() {
                let n = accepted[stratum] as f64;
                for (target_index, &target) in TARGETS.iter().enumerate() {
                    let observed = stratum_successes[target_index] as f64 / n;
                    let difference = observed - target;
                    let z = difference / (target * (1.0 - target) / n).sqrt();
                    max_abs_z = max_abs_z.max(z.abs());
                    max_abs_difference = max_abs_difference.max(difference.abs());
                }
            }
        }
        (accepted, max_abs_z, max_abs_difference)
    }

    const UNIT_F64_DEFINITION: &str =
        "fn unit_f64(draw: u64) -> f64 { ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)) }";

    /// Section 9 pre-condition: the production source still contains the
    /// exact (whitespace-normalised) mapping this protocol tests.
    fn assert_production_mapping() {
        let acquisition = squash_whitespace(include_str!("acquisition.rs"));
        for pin in [
            "use crate::engine_v3::rng::splitmix64;",
            UNIT_F64_DEFINITION,
            "let conditional_probability = (probability / envelope_probability).clamp(0.0, 1.0);",
            "if unit_f64(event_stream) < conditional_probability { events.push(AcquisitionEvent {",
            "stream: event_stream,",
        ] {
            assert!(
                acquisition.contains(&squash_whitespace(pin)),
                "acquisition.rs no longer contains the protocol mapping: {pin}"
            );
        }
        let genotype_epoch = squash_whitespace(include_str!("genotype_epoch.rs"));
        for pin in [
            "use crate::engine_v3::rng::{splitmix64, CounterRngKey};",
            UNIT_F64_DEFINITION,
            "let from_human = unit_f64(splitmix64(event.stream ^ 0x4528_21E6_38D0_1377)) < human_probability;",
            "let sample_draw = splitmix64(event.stream ^ 0xBE54_66CF_34E9_0C6C);",
            "if unit_f64(splitmix64(event.stream ^ 0xC0AC_29B7_C97C_50DD)) < self.acquisition_program.carrier_inheritance_probability() {",
            "let mut candidates = self.microbiome_mask_for_person(bacteria_idx, event.person) & !any_mask & sanitize_acquired_profile(",
            "let draw = splitmix64( event.stream ^ (mechanism_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0x3F84_D5B5_B547_0917, ); if unit_f64(draw) < self .acquisition_program .infection_from_microbiome_dampening() { any_mask |= bit; }",
            "let draw = splitmix64( event.stream ^ (mechanism_idx as u64).wrapping_mul(0xA24B_AED4_963E_E407) ^ 0x9FB2_1C65_1E98_DF25, ); if unit_f64(draw) < probability { mask |= bit; }",
            "let gate = splitmix64(event.stream ^ 0xA409_3822_299F_31D0); if unit_f64(gate) >= probability {",
        ] {
            assert!(
                genotype_epoch.contains(&squash_whitespace(pin)),
                "genotype_epoch.rs no longer contains the protocol mapping: {pin}"
            );
        }
    }

    #[test]
    fn r9_rem_cond_follow_on_draws_meet_the_frozen_conditional_protocol() {
        let started = Instant::now();

        // Section 9 pre-conditions.
        assert_production_mapping();
        assert_eq!(
            crate::simulation::population::ResistanceMechanism::all().len(),
            MECHANISMS
        );
        let acquisition = crate::engine_v3::acquisition::AcquisitionProgram::from_store(
            crate::config::matched_baseline_inputs(),
        );
        assert_eq!(
            acquisition.carrier_inheritance_probability().to_bits(),
            P.to_bits(),
            "production carrier_resistance_inheritance_probability left the protocol scope"
        );
        assert_eq!(
            acquisition.infection_from_microbiome_dampening().to_bits(),
            Q.to_bits(),
            "production infection_from_microbiome_dampening left the protocol scope"
        );

        // Section 8: the retained observations, reproduced at their exact scope.
        let (accepted, max_abs_z, max_abs_difference) = retained_two_million_diagnostic();
        println!(
            "R9_REM_COND_RETAINED accepted={accepted:?} max_abs_z={max_abs_z:.17} max_abs_difference={max_abs_difference:.17}"
        );
        assert_eq!(accepted, [1_982, 20_076, 199_455, 999_028, 2_000_000]);
        assert!((max_abs_z - 2.147_435_075_538_834_5).abs() <= 1e-12);
        assert!((max_abs_difference - 0.019_828_456_104_944_547).abs() <= 1e-12);

        // Section 4 production runs, then the section 9 mutation runs.
        let mut specs = Vec::new();
        for sampler in [Sampler::Orbit, Sampler::ChaCha] {
            for acceptance in SAMPLED_STRATA {
                specs.push(RunSpec {
                    label: format!("production/{sampler:?}/c={acceptance:e}"),
                    stratum: Stratum::Sampled(acceptance),
                    sampler,
                    mapping: Mapping::Production,
                    words: N_SAMPLED,
                });
            }
        }
        specs.push(RunSpec {
            label: "production/exhaustive/x<2^24".into(),
            stratum: Stratum::Exhaustive,
            sampler: Sampler::Orbit,
            mapping: Mapping::Production,
            words: EXHAUSTIVE_WORDS,
        });
        let production_runs = specs.len();
        let mutations: [(Mapping, f64, &[&str], Option<&str>); 4] = [
            (
                Mapping::AliasMechanismZeroToGate,
                0.001,
                &["F4"],
                Some("m=0"),
            ),
            (Mapping::UnmixedSaltedXor, 0.001, &["F1", "F4"], None),
            (Mapping::UnmixedSaltedXor, 1.0, &["F8"], None),
            (Mapping::BiasedMechanismSeven, 0.001, &["F4"], Some("m=7")),
        ];
        for (mapping, acceptance, _, _) in &mutations {
            specs.push(RunSpec {
                label: format!("mutation/{mapping:?}/c={acceptance:e}"),
                stratum: Stratum::Sampled(*acceptance),
                sampler: Sampler::Orbit,
                mapping: *mapping,
                words: N_SAMPLED,
            });
        }
        let counts = std::thread::scope(|scope| {
            let handles = specs
                .iter()
                .map(|spec| scope.spawn(move || execute(spec)))
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .map(|handle| handle.join().expect("R9 run thread panicked"))
                .collect::<Vec<_>>()
        });

        // Section 7: evaluate the decision family.
        let mut table = String::new();
        let mut production_cells = Vec::new();
        let mut sampled_decision_cells = 0usize;
        for (spec, run_counts) in specs.iter().zip(&counts).take(production_runs) {
            let exact = matches!(spec.stratum, Stratum::Exhaustive);
            let cells = evaluate(run_counts, exact);
            if !exact {
                sampled_decision_cells += cells.len();
            }
            summarize(&spec.label, run_counts, &cells);
            for cell in &cells {
                writeln!(
                    table,
                    "{}\t{}\t{}\t{}\t{}\t{:e}",
                    spec.label, cell.family, cell.index, cell.n, cell.successes, cell.target
                )
                .expect("writing to a String cannot fail");
            }
            production_cells.extend(cells.into_iter().map(|cell| (spec.label.clone(), cell)));
        }
        assert_eq!(sampled_decision_cells, SAMPLED_DECISION_CELLS);
        let table_sha256 = sha256_hex(table.as_bytes());
        let mut ranked = production_cells.iter().collect::<Vec<_>>();
        ranked.sort_by(|left, right| {
            left.1
                .margin
                .partial_cmp(&right.1.margin)
                .unwrap_or(std::cmp::Ordering::Less)
        });
        for (label, cell) in ranked.iter().take(20) {
            println!(
                "R9_REM_COND_WORST run={label} family={} cell={} n={} estimate={:.9} target={:.9} half_width={:.9} margin={:.9} pass={}",
                cell.family,
                cell.index,
                cell.n,
                cell.estimate,
                cell.target,
                cell.half_width,
                cell.margin,
                cell.pass
            );
        }
        let failures = production_cells
            .iter()
            .filter(|(_, cell)| !cell.pass)
            .collect::<Vec<_>>();

        // Section 9: every sensitivity mutation must be rejected in its family.
        let mut mutation_verdicts = Vec::new();
        for ((spec, run_counts), (_, _, families, index)) in specs
            .iter()
            .zip(&counts)
            .skip(production_runs)
            .zip(&mutations)
        {
            let cells = evaluate(run_counts, false);
            summarize(&spec.label, run_counts, &cells);
            let rejected = cells.iter().any(|cell| {
                !cell.pass
                    && families.contains(&cell.family)
                    && index.map_or(true, |index| cell.index == index)
            });
            let failing = cells.iter().filter(|cell| !cell.pass).count();
            println!(
                "R9_REM_COND_MUTATION run={} rejected_in_expected_family={rejected} failing_cells={failing}",
                spec.label
            );
            mutation_verdicts.push((spec.label.clone(), rejected));
        }

        println!(
            "R9_REM_COND_DECISION protocol_r1_sha256={PROTOCOL_R1_SHA256} production_runs={production_runs} sampled_decision_cells={sampled_decision_cells} exact_cells={CELLS_PER_RUN} failing_production_cells={} decision={} cell_table_sha256={table_sha256} elapsed_seconds={:.1}",
            failures.len(),
            if failures.is_empty() { "PASS" } else { "FAIL" },
            started.elapsed().as_secs_f64()
        );
        assert!(
            failures.is_empty(),
            "R9-REM-COND frozen tolerance failed on {} cells; first: {:?}",
            failures.len(),
            failures.first()
        );
        for (label, rejected) in &mutation_verdicts {
            assert!(
                *rejected,
                "sensitivity mutation {label} was not rejected in its expected family"
            );
        }
    }
}

mod output_mode_identity {
    //! Output-mode identity. The production entry point (`execute_full_horizon`,
    //! as called by the `v3_full_horizon` binary) is run with
    //! `--output-mode state-only` and with `--output-mode full` at the same
    //! seed, population, epoch and days. The same two production constructors
    //! are then run directly so that every deterministic model counter and the
    //! final-state scans can be compared.
    //!
    //! By construction the run checksum is not output-mode invariant: in Full
    //! mode each committed day XORs the output-summary checksum into it
    //! (`complete_epoch_exchange` / `complete_pipelined_epoch_exchange` set
    //! `checksum_delta`, which `run` folds into the worker checksum). The
    //! model-checksum identity is therefore asserted where no output summary
    //! is folded in: the Full-output constructor run with collection off must
    //! reproduce the state-only checksum exactly.
    //!
    //! Two run counters are observation-defined rather than model state (see
    //! `carriage_persistence_counters`) and are checked by their documented
    //! relation instead of equality; every other deterministic counter and
    //! every end-of-run state scan must be identical.

    use crate::engine_v3::full_horizon::{
        execute_full_horizon, FullHorizonConfig, FullHorizonTelemetry,
    };
    use crate::engine_v3::{
        GenotypeEpochRunReport, GenotypeEpochRuntime, GenotypeEpochWorkerReport,
    };
    use std::collections::BTreeMap;
    use std::ffi::OsString;
    use std::path::{Path, PathBuf};

    const POPULATION: usize = 16_000;
    const PASSES: usize = 90;
    const EPOCH_START: u64 = 25_550;
    const SEED: u64 = 0x5EED_E001_0715_2026;
    const WORKERS: usize = 3;

    fn cli_args(mode: &str, output: Option<&Path>) -> Vec<OsString> {
        let mut args = [
            "v3_full_horizon".to_string(),
            "--population".into(),
            POPULATION.to_string(),
            "--passes".into(),
            PASSES.to_string(),
            "--epoch-start".into(),
            EPOCH_START.to_string(),
            "--seed".into(),
            SEED.to_string(),
            "--workers".into(),
            WORKERS.to_string(),
            "--output-mode".into(),
            mode.to_string(),
        ]
        .into_iter()
        .map(OsString::from)
        .collect::<Vec<_>>();
        if let Some(path) = output {
            args.push("--output".into());
            args.push(path.as_os_str().to_owned());
            args.push("--run-id".into());
            args.push("1".into());
        }
        args
    }

    fn scratch_directory() -> PathBuf {
        let root = std::env::var_os("EQ01_TEST_SCRATCH")
            .map(PathBuf::from)
            .unwrap_or_else(std::env::temp_dir);
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock after epoch")
            .as_nanos();
        let directory = root.join(format!("eq01-output-mode-{}-{nanos}", std::process::id()));
        std::fs::create_dir(&directory).expect("create a fresh scratch directory");
        directory
    }

    fn telemetry_record(log: &[u8], event: &str) -> BTreeMap<String, String> {
        let text = std::str::from_utf8(log).expect("telemetry is UTF-8");
        let marker = format!(",event={event},status=complete,");
        let line = text
            .lines()
            .find(|line| line.contains(&marker))
            .unwrap_or_else(|| panic!("telemetry lacks a complete {event} record:\n{text}"));
        line.split(',')
            .filter_map(|field| field.split_once('='))
            .map(|(key, value)| (key.to_string(), value.to_string()))
            .collect()
    }

    macro_rules! projection {
        ($source:expr; $($field:ident),+ $(,)?) => {{
            let source = $source;
            vec![$((stringify!($field), format!("{:?}", source.$field))),+]
        }};
    }

    /// Every deterministic model counter of the run report. Excluded by
    /// design: timings, the output-collection counters
    /// (`calibration_collect_count`, `calibration_profile_cells`), output-only
    /// clinical episode capacities/high-water marks and the horizon-censored
    /// output counter (`clinical_horizon_censored`), the retained logs, the
    /// pre-rule observation snapshot, the mechanism-activity telemetry
    /// counters (`mdr_tb_multidrug_bonus_applications`,
    /// `drug_assisted_infection_clearances`,
    /// `drug_assisted_carriage_clearance_draws`,
    /// `drug_assisted_carriage_clearances`), the observer fields
    /// (`acquisition_expected_hazard`, `b17_mode_observer`), and the checksum
    /// (asserted separately).
    fn run_projection(report: &GenotypeEpochRunReport) -> Vec<(&'static str, String)> {
        projection!(report;
            people, worker_count, completed_passes, carriage_records, infection_records,
            treatment_records, treatment_cessation_evaluations, treatment_stops,
            treatment_initiation_strata, treatment_initiation_eligible_people,
            treatment_initiation_candidates, treatment_starts, treatment_toxicity_inputs,
            treatment_toxicity_evaluations, treatment_toxicity_stops, treatment_tracking_updates,
            treatment_failure_assessments, treatment_failures, treatment_failure_switches,
            treatment_no_second_line, treatment_restarts, post_infection_evaluations,
            post_infection_drug_used, mortality_acute_people, mortality_toxicity_groups,
            mortality_toxicity_candidates, mortality_background_groups,
            mortality_background_envelope_candidates, mortality_age_transitions,
            host_age_transitions, births, birth_vaccinations, birth_vaccination_witness_sum,
            birth_vaccination_witness_xor, vaccinated_people_by_bacteria, deaths_total,
            deaths_background, deaths_sepsis, deaths_infection_non_sepsis, deaths_drug_toxicity,
            immunodeficiency_transitions, immunodeficiency_onsets, immunodeficiency_recoveries,
            travel_groups, travel_departure_candidates, travel_departures, travel_returns,
            mechanism_events, hgt_mechanism_evaluations, hgt_transfers,
            hgt_donor_predicate_rejections, activity_pairs, infection_updates,
            clearance_candidates, immune_clearance_events, microbiome_acquisition_candidates,
            microbiome_acquisition_eligible_candidates, microbiome_acquisition_events,
            microbiome_acquisition_treated_events, microbiome_same_day_clearances,
            microbiome_same_day_treated_clearances, infection_acquisition_candidates,
            infection_acquisition_eligible_candidates, infection_acquisition_events,
            infection_prevented_events, local_persistence_incorporations_infection,
            local_persistence_sample_hits_infection, acquisition_native_full_evaluation_applies,
            microbiome_clearance_events, symptom_onset_evaluations, symptom_onsets,
            sepsis_onset_evaluations, sepsis_onsets, sepsis_recovery_evaluations,
            sepsis_recoveries, bacterial_test_evaluations, bacterial_identifications,
            resistance_test_evaluations, resistance_tests_initiated,
            resistance_result_evaluations, resistance_results, diagnostic_records,
            serious_resistance_records, serious_resistance_people,
            symptomatic_infection_records, sepsis_infection_records, symptomatic_people,
            sepsis_people, alive_people, unborn_people, hospital_admission_groups,
            hospital_admission_candidates, hospital_admissions, hospital_discharges,
            hospitalized_people, profile_feedback_evaluations, profile_reservoir_profiles,
            unique_profiles, active_profiles, profile_bytes, profiles_reclaimed,
        )
    }

    /// With retained output (`daily_summary.enabled() && local_persistence_active()`),
    /// B16 counts a keyed sample hit and incorporation together before same-day
    /// clearance in `genotype_epoch.rs` (`apply_acquisition_events`). Otherwise the
    /// hit is counted at sampling and incorporation at commit. Reusing the keyed
    /// sample preserves RNG and state. Compare these relations across modes.
    fn carriage_persistence_counters(hits: u64, incorporations: u64) -> (u64, u64) {
        (hits, incorporations)
    }

    fn assert_carriage_persistence_relation(
        label: &str,
        state_only: (u64, u64),
        full: (u64, u64),
        full_constructor_collection_off: (u64, u64),
    ) {
        let (state_hits, state_incorporations) = state_only;
        let (full_hits, full_incorporations) = full;
        assert_eq!(
            full_hits, full_incorporations,
            "{label}: with retained output every observed hit is an incorporation"
        );
        assert!(
            state_incorporations <= state_hits && state_hits <= full_hits,
            "{label}: expected state-only incorporations {state_incorporations} <= hits {state_hits} <= Full hits {full_hits}"
        );
        assert_eq!(
            full_constructor_collection_off, state_only,
            "{label}: without collection the counters must equal state-only"
        );
    }

    /// Per-worker model counters plus the independent end-of-run state scans
    /// (testing stocks, infection-context stocks, current-state stocks and
    /// genotype-detail stocks), which are computed from live state in both
    /// modes. Excluded by design: the thread-affinity diagnostic (`affinity`),
    /// the output-only clinical episode output report
    /// (`clinical_episode_output`), the mechanism-activity telemetry counters
    /// (`mdr_tb_multidrug_bonus_applications`,
    /// `drug_assisted_infection_clearances`,
    /// `drug_assisted_carriage_clearance_draws`,
    /// `drug_assisted_carriage_clearances`) and the acquisition hazard observer
    /// (`acquisition_expected_hazard`), all excluded at run level as well.
    fn worker_projection(worker: &GenotypeEpochWorkerReport) -> Vec<(&'static str, String)> {
        projection!(worker;
            worker_id, completed_passes, people, carriage_records, infection_records,
            treatment_records, treatment_cessation_evaluations, treatment_stops,
            treatment_initiation_strata, treatment_initiation_eligible_people,
            treatment_initiation_candidates, treatment_starts, treatment_toxicity_inputs,
            treatment_toxicity_evaluations, treatment_toxicity_stops, treatment_tracking_updates,
            treatment_failure_assessments, treatment_failures, treatment_failure_switches,
            treatment_no_second_line, treatment_restarts, post_infection_evaluations,
            post_infection_drug_used, mortality_acute_people, mortality_toxicity_groups,
            mortality_toxicity_candidates, mortality_background_groups,
            mortality_background_envelope_candidates, mortality_age_transitions,
            host_age_transitions, births, birth_vaccinations, birth_vaccination_witness_sum,
            birth_vaccination_witness_xor, vaccinated_people_by_bacteria, deaths_total,
            deaths_background, deaths_sepsis, deaths_infection_non_sepsis, deaths_drug_toxicity,
            immunodeficiency_transitions, immunodeficiency_onsets, immunodeficiency_recoveries,
            travel_groups, travel_departure_candidates, travel_departures, travel_returns,
            mechanism_events, hgt_mechanism_evaluations, hgt_transfers,
            hgt_donor_predicate_rejections, activity_pairs, activity_deferred_records,
            infection_updates, clearance_candidates, immune_clearance_events,
            microbiome_acquisition_groups_visited, microbiome_acquisition_candidates,
            microbiome_acquisition_eligible_candidates, microbiome_acquisition_base_candidates,
            microbiome_acquisition_correction_candidates,
            microbiome_acquisition_exact_probability_evaluations, microbiome_acquisition_events,
            microbiome_acquisition_treated_events, microbiome_treated_baseline_clearances,
            microbiome_same_day_clearances, microbiome_same_day_treated_clearances,
            infection_acquisition_candidates, infection_acquisition_eligible_candidates,
            infection_acquisition_events, infection_prevented_events,
            local_persistence_incorporations_infection, local_persistence_sample_hits_infection,
            acquisition_native_full_evaluation_applies, microbiome_clearance_events,
            microbiome_clearance_due_entries, microbiome_clearance_absent_entries,
            microbiome_clearance_superseded_entries, symptom_onset_evaluations, symptom_onsets,
            sepsis_onset_evaluations, sepsis_onsets, sepsis_recovery_evaluations,
            sepsis_recoveries, bacterial_test_evaluations, bacterial_identifications,
            resistance_test_evaluations, resistance_tests_initiated,
            resistance_result_evaluations, resistance_results, diagnostic_records,
            testing_identified_records_by_bacteria, testing_resistance_records_by_bacteria,
            context_active_above_eps_records_by_bacteria, context_carrier_records_by_bacteria,
            context_currently_hospitalized_records_by_bacteria,
            context_resistant_records_by_bacteria, context_resistant_carrier_records_by_bacteria,
            context_resistant_currently_hospitalized_records_by_bacteria,
            context_hospital_acquired_sum_q_by_pair, context_hospitalized_positive_by_pair,
            context_hospitalized_sum_q_by_pair, genotype_detail_mic_sum_by_pair,
            genotype_detail_mic_lt2_by_pair, genotype_detail_mechanism_counts,
            genotype_detail_microbiome_resistant_by_bacteria,
            genotype_detail_microbiome_minority_by_bacteria,
            genotype_detail_microbiome_majority_by_bacteria, current_state_stocks,
            serious_resistance_records, serious_resistance_people, symptomatic_infection_records,
            sepsis_infection_records, symptomatic_people, sepsis_people, alive_people,
            unborn_people, hospital_admission_groups, hospital_admission_candidates,
            hospital_admissions, hospital_discharges, hospitalized_people,
            profile_feedback_evaluations, profile_reservoir_profiles, unique_profiles,
            active_profiles, profile_bytes, profiles_reclaimed,
        )
    }

    fn projection_differences(
        label: &str,
        expected: &[(&'static str, String)],
        actual: &[(&'static str, String)],
    ) -> Vec<String> {
        assert_eq!(expected.len(), actual.len());
        expected
            .iter()
            .zip(actual)
            .filter(|(left, right)| left != right)
            .map(|(left, right)| {
                format!("{label}: {} state-only {} vs {}", left.0, left.1, right.1)
            })
            .collect()
    }

    #[test]
    fn state_only_and_full_output_modes_run_the_identical_model() {
        let started = std::time::Instant::now();
        let scratch = scratch_directory();
        let full_csv = scratch.join("eq01-output-mode-full.csv");
        let state_config = FullHorizonConfig::parse_from(cli_args("state-only", None))
            .expect("state-only arguments parse");
        let full_config = FullHorizonConfig::parse_from(cli_args("full", Some(&full_csv)))
            .expect("full arguments parse");
        assert_eq!(
            state_config.model_run_config().calibration_collect_stride,
            0
        );
        assert_eq!(full_config.model_run_config().calibration_collect_stride, 1);

        // 1. The production entry point, both modes.
        let mut state_telemetry = FullHorizonTelemetry::new(Vec::new());
        let state_outcome = execute_full_horizon(&state_config, &mut state_telemetry)
            .expect("state-only run succeeds");
        let state_log = state_telemetry.into_inner();
        let mut full_telemetry = FullHorizonTelemetry::new(Vec::new());
        let full_outcome =
            execute_full_horizon(&full_config, &mut full_telemetry).expect("full run succeeds");
        let full_log = full_telemetry.into_inner();

        let state_end = telemetry_record(&state_log, "run_end");
        let full_end = telemetry_record(&full_log, "run_end");
        for field in [
            "completed_passes",
            "alive_people",
            "unborn_people",
            "deaths_total",
        ] {
            assert!(state_end.contains_key(field), "run_end lacks {field}");
            assert_eq!(
                state_end.get(field),
                full_end.get(field),
                "run-end counter {field} differs between output modes"
            );
        }
        assert_eq!(
            (
                state_outcome.completed_passes,
                state_outcome.alive_people,
                state_outcome.unborn_people,
                state_outcome.deaths_total
            ),
            (
                full_outcome.completed_passes,
                full_outcome.alive_people,
                full_outcome.unborn_people,
                full_outcome.deaths_total
            )
        );
        assert_eq!(state_outcome.completed_passes, PASSES);
        assert!(state_outcome.full_output.is_none() && state_outcome.coverage.is_none());
        assert_eq!(state_end.get("output_rows").map(String::as_str), Some("0"));
        let attestation = full_outcome
            .full_output
            .as_ref()
            .expect("full mode publishes the Full artifact");
        assert_eq!(attestation.rows, PASSES);
        assert_eq!(
            std::fs::metadata(&full_csv)
                .expect("the published Full output exists")
                .len(),
            attestation.bytes
        );
        let state_summary = telemetry_record(&state_log, "model_summary");
        let full_summary = telemetry_record(&full_log, "model_summary");
        for field in [
            "completed_passes",
            "worker_count",
            "acquisition_native_full_evaluation_applies",
        ] {
            assert_eq!(state_summary.get(field), full_summary.get(field), "{field}");
        }
        let state_checksum = state_summary["checksum"]
            .parse::<u64>()
            .expect("numeric state-only checksum");
        let full_checksum = full_summary["checksum"]
            .parse::<u64>()
            .expect("numeric full checksum");

        // 2. The same production constructors and run configurations, run
        // directly so that every model counter can be compared. 3. The
        // Full-output constructor with collection off isolates the
        // constructor from output collection.
        let inputs = crate::config::matched_baseline_inputs();
        let state_report = GenotypeEpochRuntime::new_with_matched_baseline_inputs(
            state_config.runtime_config(),
            inputs,
        )
        .run(state_config.model_run_config());
        let full_report = GenotypeEpochRuntime::new_with_matched_baseline_full_output(
            full_config.runtime_config(),
            inputs,
        )
        .run(full_config.model_run_config());
        let mut collection_off = full_config.model_run_config();
        collection_off.calibration_collect_stride = 0;
        let full_constructor_report = GenotypeEpochRuntime::new_with_matched_baseline_full_output(
            full_config.runtime_config(),
            inputs,
        )
        .run(collection_off);

        assert_eq!(
            state_report.checksum, state_checksum,
            "the direct state-only run reproduces the production entry point"
        );
        assert_eq!(
            full_report.checksum, full_checksum,
            "the direct Full run reproduces the production entry point"
        );
        assert_eq!(
            full_constructor_report.checksum, state_report.checksum,
            "the Full-output constructor alone must not change the model checksum"
        );
        assert_eq!(state_report.daily_summaries.len(), 0);
        assert_eq!(full_report.daily_summaries.len(), PASSES);
        assert_eq!(full_constructor_report.daily_summaries.len(), 0);

        let expected = run_projection(&state_report);
        let mut differences =
            projection_differences("full mode", &expected, &run_projection(&full_report));
        differences.extend(projection_differences(
            "full constructor, collection off",
            &expected,
            &run_projection(&full_constructor_report),
        ));
        assert_eq!(state_report.workers.len(), WORKERS);
        assert_eq!(full_report.workers.len(), WORKERS);
        assert_eq!(full_constructor_report.workers.len(), WORKERS);
        for ((state_worker, full_worker), constructor_worker) in state_report
            .workers
            .iter()
            .zip(&full_report.workers)
            .zip(&full_constructor_report.workers)
        {
            let expected = worker_projection(state_worker);
            differences.extend(projection_differences(
                &format!("full mode worker {}", state_worker.worker_id),
                &expected,
                &worker_projection(full_worker),
            ));
            differences.extend(projection_differences(
                &format!("full constructor worker {}", state_worker.worker_id),
                &expected,
                &worker_projection(constructor_worker),
            ));
            assert_carriage_persistence_relation(
                &format!("worker {}", state_worker.worker_id),
                carriage_persistence_counters(
                    state_worker.local_persistence_sample_hits_carriage,
                    state_worker.local_persistence_incorporations_carriage,
                ),
                carriage_persistence_counters(
                    full_worker.local_persistence_sample_hits_carriage,
                    full_worker.local_persistence_incorporations_carriage,
                ),
                carriage_persistence_counters(
                    constructor_worker.local_persistence_sample_hits_carriage,
                    constructor_worker.local_persistence_incorporations_carriage,
                ),
            );
        }
        for difference in &differences {
            println!("EQ01_OUTPUT_MODE_DIFFERENCE {difference}");
        }
        assert!(
            differences.is_empty(),
            "output mode changed the model:\n{}",
            differences.join("\n")
        );
        let carriage_persistence = |report: &GenotypeEpochRunReport| {
            carriage_persistence_counters(
                report.local_persistence_sample_hits_carriage,
                report.local_persistence_incorporations_carriage,
            )
        };
        assert_carriage_persistence_relation(
            "run",
            carriage_persistence(&state_report),
            carriage_persistence(&full_report),
            carriage_persistence(&full_constructor_report),
        );

        // The comparison is not vacuous.
        assert!(state_report.infection_acquisition_events > 0);
        assert!(state_report.microbiome_acquisition_events > 0);
        assert!(state_report.births + state_report.deaths_total > 0);
        println!(
            "EQ01_OUTPUT_MODE_IDENTITY population={POPULATION} passes={PASSES} epoch_start={EPOCH_START} seed={SEED} workers={WORKERS} state_only_checksum={state_checksum} full_checksum={full_checksum} full_constructor_collection_off_checksum={} carriage_persistence_state_only={:?} carriage_persistence_full={:?} completed_passes={} alive_people={} unborn_people={} deaths_total={} births={} infection_acquisitions={} carriage_acquisitions={} treatment_starts={} hgt_transfers={} mechanism_events={} bacterial_identifications={} hospital_admissions={} full_rows={} full_bytes={} full_sha256={} model_counters_compared={} worker_fields_compared={} elapsed_seconds={:.1}",
            full_constructor_report.checksum,
            carriage_persistence(&state_report),
            carriage_persistence(&full_report),
            state_report.completed_passes,
            state_report.alive_people,
            state_report.unborn_people,
            state_report.deaths_total,
            state_report.births,
            state_report.infection_acquisition_events,
            state_report.microbiome_acquisition_events,
            state_report.treatment_starts,
            state_report.hgt_transfers,
            state_report.mechanism_events,
            state_report.bacterial_identifications,
            state_report.hospital_admissions,
            attestation.rows,
            attestation.bytes,
            attestation.sha256,
            expected.len(),
            worker_projection(&state_report.workers[0]).len(),
            started.elapsed().as_secs_f64(),
        );
        std::fs::remove_dir_all(&scratch).expect("remove the scratch directory");
    }
}

mod parameter_use_audit {
    //! Engine-level parameter-use audit (EQ-01 P4b), described in the archived
    //! `eq01_parameter_use_audit.md`.
    //!
    //! The audit covers all configured numeric settings read by the original
    //! model at `775ab76`. It checks the count and digest of the keys supplied
    //! to the typed `ParameterStore` constructors against the V3 set. It also
    //! includes run-time reads outside the builders (`get_global_param` and
    //! direct `PARAMETERS` reads), listed with their original source sites.
    //!
    //! Engine reader: every numeric setting is perturbed in turn and the
    //! production compiled scientific stack is rebuilt from the perturbed
    //! store (the replica is asserted equal to the production digest tree).
    //! A setting whose perturbation changes a production-read value of a
    //! compiled program's canonical identity reaches a v3 engine consumer.
    //! Any other original-read setting is cache-only (loaded by v3 but never
    //! reaching a production-read compiled value) or unread, and must carry a
    //! recorded reason below. This is the gap class that hid G1 and G2: their
    //! keys were consumed (loaded into `ParameterKeyCache`) but never read.
    //! The engine now compiles the three BL-03R selection thresholds into
    //! `ResistanceDynamicsProgram`. `COMPILED_READER_PATHS` pins these
    //! and the G1/G2 keys to their compiled identity paths.

    use super::key_set_sha256;
    use crate::config::{ParameterAccessorConsumptionCaptureGuard, ParameterStore};
    use crate::engine_v3::compiled_identity::CompiledProgramArtifact;
    use crate::simulation::population::{ResistanceMechanism, BACTERIA_LIST, DRUG_SHORT_NAMES};
    use std::collections::{BTreeMap, BTreeSet};
    use std::fmt::Write as _;
    use std::panic::AssertUnwindSafe;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Arc;
    use std::time::Instant;

    /// The archived 20261015 constructor trace for `775ab76` counts GET_OR_DEFAULT keys
    /// resolved from `source` and DIRECT keys with a supplied value.
    /// Trace SHA-256 `d9d00c6ce7e41cf91081d42758a126ceaa758b724db7d65065c36b98cc649432`.
    const ORIGINAL_TRACE_SOURCE_KEYS: usize = 11_347;
    const ORIGINAL_TRACE_SOURCE_KEYS_SHA256: &str =
        "d7a50af18269ef6377d69a8b5c114bec82175c8e97262eb499ed4867885c0bd9";
    /// Configured settings matched by `original_runtime_read_settings`
    /// (2,606 of them are also typed-builder reads), the run-time-only
    /// remainder, and the resulting universe of settings the original reads.
    const ORIGINAL_RUNTIME_READ_SETTINGS: usize = 3_200;
    const ORIGINAL_RUNTIME_ONLY_SETTINGS: usize = 594;
    const ORIGINAL_READ_SETTINGS: usize = 11_941;

    /// Keys exempted while a mechanism that reads them was still being
    /// implemented. Empty since P3 (commit 28801bf0) compiled the four G2/G1
    /// keys (`mdr_mycobacterium_tuberculosis_multi_drug_synergy_threshold`,
    /// `..._multi_drug_synergy_multiplier`, `..._background_drug_effectiveness`,
    /// `microbiome_clearance_probability_on_drug_treatment`) into
    /// `ResistanceDynamicsProgram`; they must now classify as engine-read.
    const PENDING_G1_G2: [&str; 0] = [];

    /// Settings whose engine reader must be a specific production-read
    /// compiled identity path: the four G2/G1 keys (EQ-01 P3) and the three
    /// BL-03R selection-rule thresholds (the combination
    /// threshold feeds both the protective-combination rule and, raw, the
    /// MDR-TB bonus rule). The deciding perturbation of each key must change
    /// each listed path. This keeps a reader that moved back to the
    /// process-wide store (outside every compiled identity), or that is seen
    /// only through another program's path, from passing as engine-compiled.
    const COMPILED_READER_PATHS: [(&str, &str); 8] = [
        (
            "mdr_mycobacterium_tuberculosis_multi_drug_synergy_threshold",
            "resistance_dynamics/mdr_tb_bonus.minimum_qualifying_drugs",
        ),
        (
            "mdr_mycobacterium_tuberculosis_multi_drug_synergy_multiplier",
            "resistance_dynamics/mdr_tb_bonus.synergy_multiplier",
        ),
        (
            "mdr_mycobacterium_tuberculosis_background_drug_effectiveness",
            "resistance_dynamics/mdr_tb_bonus.background_effectiveness",
        ),
        (
            "microbiome_clearance_probability_on_drug_treatment",
            "resistance_dynamics/carriage.drug_assisted_clearance_probability",
        ),
        (
            "resistance_emergence_low_exposure_half_saturation",
            "resistance_dynamics/emergence.low_exposure_half_saturation",
        ),
        (
            "resistance_combination_minimum_site_effective_activity",
            "resistance_dynamics/emergence.protective_combination_minimum_site_effective_activity",
        ),
        (
            "resistance_combination_minimum_site_effective_activity",
            "resistance_dynamics/mdr_tb_bonus.component_activity_threshold",
        ),
        (
            "resistance_local_selection_minimum_site_activity",
            "resistance_dynamics/selection.local_minimum_site_activity",
        ),
    ];

    /// Literal settings the original reads outside its typed builders (cited
    /// at 775ab76).
    const ORIGINAL_RUNTIME_LITERAL_READS: [(&str, &str); 32] = [
        (
            "sepsis_age_log_odds_baseline",
            "config.rs:12674 get_age_dependent_bacteria_sepsis_risk_log_odds",
        ),
        (
            "microbiome_majority_threshold",
            "rules/mod.rs:1860 ParameterKeyCache::new; simulation.rs:5062",
        ),
        (
            "majority_r_evolution_rate_per_day_when_drug_present",
            "rules/mod.rs:1864 ParameterKeyCache::new",
        ),
        (
            "test_delay_days",
            "rules/mod.rs:1869 ParameterKeyCache::new",
        ),
        (
            "resistance_test_result_delay_days",
            "rules/mod.rs:1871 ParameterKeyCache::new",
        ),
        (
            "bacterial_testing_available_from_day",
            "rules/mod.rs:1875 ParameterKeyCache::new",
        ),
        (
            "test_r_error_probability",
            "rules/mod.rs:1879 ParameterKeyCache::new",
        ),
        (
            "test_r_error_value",
            "rules/mod.rs:1881 ParameterKeyCache::new",
        ),
        (
            "resistance_testing_available_from_day",
            "rules/mod.rs:1883 ParameterKeyCache::new",
        ),
        (
            "mdr_mycobacterium_tuberculosis_multi_drug_synergy_threshold",
            "rules/mod.rs:1887 ParameterKeyCache::new",
        ),
        (
            "mdr_mycobacterium_tuberculosis_multi_drug_synergy_multiplier",
            "rules/mod.rs:1891 ParameterKeyCache::new",
        ),
        (
            "mdr_mycobacterium_tuberculosis_background_drug_effectiveness",
            "rules/mod.rs:1895 ParameterKeyCache::new",
        ),
        (
            "microbiome_clearance_probability_on_drug_treatment",
            "rules/mod.rs:1899 ParameterKeyCache::new",
        ),
        (
            "drug_evaluation_days_post_infection",
            "rules/mod.rs:1903 ParameterKeyCache::new; simulation.rs:5066",
        ),
        (
            "mdr_mycobacterium_tuberculosis_guaranteed_rifampicin_resistance",
            "rules/mod.rs:1907 ParameterKeyCache::new",
        ),
        (
            "bacterial_testing_base_rate_per_day",
            "rules/mod.rs:1911 ParameterKeyCache::new",
        ),
        (
            "bacterial_testing_initial_adoption_rate",
            "rules/mod.rs:1915 ParameterKeyCache::new",
        ),
        (
            "bacterial_testing_max_temporal_multiplier",
            "rules/mod.rs:1919 ParameterKeyCache::new",
        ),
        (
            "bacterial_testing_hospital_multiplier",
            "rules/mod.rs:1923 ParameterKeyCache::new",
        ),
        (
            "resistance_testing_base_rate_per_day",
            "rules/mod.rs:1927 ParameterKeyCache::new",
        ),
        (
            "resistance_testing_initial_adoption_rate",
            "rules/mod.rs:1931 ParameterKeyCache::new",
        ),
        (
            "resistance_testing_max_temporal_multiplier",
            "rules/mod.rs:1935 ParameterKeyCache::new",
        ),
        (
            "resistance_testing_hospital_multiplier",
            "rules/mod.rs:1939 ParameterKeyCache::new",
        ),
        (
            "testing_immunosuppressed_multiplier",
            "rules/mod.rs:1943 ParameterKeyCache::new",
        ),
        (
            "testing_sepsis_multiplier",
            "rules/mod.rs:1947 ParameterKeyCache::new",
        ),
        (
            "run_pathway_infection_de_novo_multiplier",
            "rules/mod.rs:2650 apply_rules",
        ),
        (
            "run_pathway_hgt_multiplier",
            "rules/mod.rs:2651 apply_rules",
        ),
        (
            "run_pathway_reversion_rate_multiplier",
            "rules/mod.rs:2653 apply_rules",
        ),
        (
            "run_pathway_microbiome_acquisition_multiplier",
            "rules/mod.rs:2655 apply_rules",
        ),
        (
            "run_pathway_ratchet_enabled",
            "rules/mod.rs:2656 apply_rules",
        ),
        (
            "opat_admission_probability",
            "rules/mod.rs:4772 apply_rules",
        ),
        (
            "resistance_combination_minimum_site_effective_activity",
            "rules/mod.rs:6462 apply_rules (MDR-TB)",
        ),
    ];

    const DEMOGRAPHIC_AGE_BANDS: [(i32, i32); 18] = [
        (-40_000, -36_000),
        (-36_000, -32_000),
        (-32_000, -28_000),
        (-28_000, -24_000),
        (-24_000, -20_000),
        (-20_000, -16_000),
        (-16_000, -12_000),
        (-12_000, -8_000),
        (-8_000, -4_000),
        (-4_000, 0),
        (0, 4_000),
        (4_000, 8_000),
        (8_000, 12_000),
        (12_000, 16_000),
        (16_000, 20_000),
        (20_000, 24_000),
        (24_000, 28_000),
        (28_000, 32_000),
    ];

    /// Configured settings the original reads outside its typed builders,
    /// with the original source site. Patterns follow the original key
    /// formats exactly (config.rs:12521-12530, 12660-12681, 12797-12869;
    /// rules/mod.rs:1793-1843, 1952-1957; simulation.rs:3074-3078).
    fn original_runtime_read_settings(
        present: &BTreeSet<String>,
    ) -> BTreeMap<String, &'static str> {
        let mut reads = BTreeMap::new();
        let mut add = |key: String, site: &'static str| {
            if present.contains(&key) {
                reads.insert(key, site);
            }
        };
        for (key, site) in ORIGINAL_RUNTIME_LITERAL_READS {
            add(key.to_string(), site);
        }
        for bucket in ["neonatal", "pediatric", "young_adult", "elderly"] {
            add(
                format!("sepsis_age_log_odds_{bucket}"),
                "config.rs:12675-12676 get_age_dependent_bacteria_sepsis_risk_log_odds",
            );
            for bacterium in BACTERIA_LIST {
                add(
                    format!("{bacterium}_{bucket}_sepsis_log_odds"),
                    "config.rs:12677-12678 get_age_dependent_bacteria_sepsis_risk_log_odds",
                );
            }
        }
        for region in [
            "asia",
            "africa",
            "europe",
            "north_america",
            "south_america",
            "oceania",
        ] {
            for (low, high) in DEMOGRAPHIC_AGE_BANDS {
                let key = if low < 0 && high < 0 {
                    format!("demo_{region}_age_neg{}_neg{}", -low, -high)
                } else if low < 0 {
                    format!("demo_{region}_age_neg{}_0", -low)
                } else {
                    format!("demo_{region}_age_{low}_{high}")
                };
                add(
                    key,
                    "config.rs:12848-12862 demographic_sampling_distribution",
                );
            }
        }
        for region in [
            "north_america",
            "south_america",
            "africa",
            "asia",
            "europe",
            "oceania",
            "home",
        ] {
            for drug in DRUG_SHORT_NAMES {
                add(
                    format!("{region}_drug_{drug}_availability"),
                    "config.rs:12529 get_drug_availability via rules/mod.rs:127 DrugAvailabilityCache::new",
                );
            }
        }
        for bacterium in BACTERIA_LIST {
            for drug in DRUG_SHORT_NAMES {
                add(
                    format!("drug_{drug}_for_bacteria_{bacterium}_potency_when_no_r"),
                    "simulation.rs:3074-3078 Simulation::new (output MIC proxy)",
                );
                add(
                    format!("{bacterium}_{drug}_clinical_preference_multiplier"),
                    "rules/mod.rs:1839-1843 ParameterKeyCache::new",
                );
            }
            add(
                format!("{bacterium}_test_availability_year"),
                "rules/mod.rs:1952-1957 ParameterKeyCache::new",
            );
        }
        for mechanism in ResistanceMechanism::all() {
            for drug in DRUG_SHORT_NAMES {
                add(
                    format!("mechanism_{}_applies_to_{drug}", mechanism.as_str()),
                    "rules/mod.rs:1799-1809 ParameterKeyCache::new",
                );
                for bacterium in BACTERIA_LIST {
                    add(
                        format!(
                            "mechanism_{}_applies_to_{drug}_in_{bacterium}",
                            mechanism.as_str()
                        ),
                        "rules/mod.rs:1793-1807 ParameterKeyCache::new",
                    );
                }
            }
        }
        reads
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    enum Category {
        /// Loaded by v3 (typed store constructor or a program-builder
        /// accessor) but no production-read compiled value depends on it.
        CacheOnly,
        /// Not loaded by v3 at all (no current setting is in this class).
        #[allow(dead_code)]
        Unread,
    }

    /// A recorded reason covering settings the original reads that have no
    /// compiled v3 engine reader.
    struct RecordedReason {
        id: &'static str,
        category: Category,
        reason: &'static str,
        matches: fn(&str) -> bool,
    }

    /// Recorded reasons. Each must match at least one non-engine setting;
    /// every setting it matches must have no production-read compiled effect
    /// and must pass the reason-specific verification in
    /// `verify_recorded_reason`.
    const RECORDED_REASONS: &[RecordedReason] = &[
        RecordedReason {
            id: "dr04-mechanismless-cleanup",
            category: Category::CacheOnly,
            reason: "Original rules/mod.rs:6399-6438 (apply_rules) clears residual any_r/microbiome_r at \
                     {bacterium}_mechanismless_resistance_reversion_rate when both mechanism masks are empty \
                     (builder config.rs:2283-2287; the global key is its fallback default). v3 derives per-drug \
                     resistance from the mechanism profile and has no independent residual resistance state, so \
                     the cleanup has no state to act on: deliberate structural difference \
                     recorded in archived decision DR-04, audit row R7-P05.",
            matches: |key| key.ends_with("mechanismless_resistance_reversion_rate"),
        },
        RecordedReason {
            id: "fallback-of-fully-configured-per-bacterium-key",
            category: Category::CacheOnly,
            reason: "Read in both models only as the get_or_default fallback of the per-bacterium key \
                     {bacterium}_<name> (original config.rs:2223, 2238, 2291, 2326; identical v3 builder). All 42 \
                     per-bacterium keys are configured and engine-read (verified here), so the global value \
                     cannot reach either model. The original's GlobalScalars copy of \
                     community_human_reservoir_profile_probability (config.rs:976) has no model reader.",
            matches: |key| {
                matches!(
                    key,
                    "acquisition_log_odds_baseline"
                        | "log_odds_hospital_acquired"
                        | "log_odds_microbiome_vs_infection"
                        | "community_human_reservoir_profile_probability"
                )
            },
        },
        RecordedReason {
            id: "debug-switch-off",
            category: Category::CacheOnly,
            reason: "Debug switch, configured 0 (off). The original seeds debug hospital-cache resistant \
                     profiles only when it is true (simulation.rs:3109), so it is inactive at the configured \
                     value; D1 excludes debug flags from the adopted model-read scope; v3 has no debug-seeding \
                     path.",
            matches: |key| key == "debug_seed_hospital_cache_resistant_profiles",
        },
        RecordedReason {
            id: "drug-class-other-has-no-drug",
            category: Category::CacheOnly,
            reason: "Mechanism enhancement for drug class 'other'. No configured drug maps to DrugClass::Other \
                     in either model (original simulation/population.rs drug_class_for_drug falls through to \
                     Other only for unknown names; v3 uses the same table, verified here), so the value is never \
                     applied.",
            matches: |key| key.starts_with("resistance_mechanism_") && key.ends_with("_enhancement_other"),
        },
        RecordedReason {
            id: "compiled-but-unread-in-both-models",
            category: Category::CacheOnly,
            reason: "The original loads it into GlobalScalars (config.rs:496) but no model code reads it (only \
                     bin/dump_parameter_appendix.rs). v3 compiles it into AcquisitionProgram (identity path \
                     resistance.assignment_probability_on_any_gain) and no production code reads that field.",
            matches: |key| key == "mechanism_assignment_probability_on_any_r_gain",
        },
    ];

    /// Compiled identity paths with no production reader, so a change there
    /// is not evidence of an engine read:
    /// - four fields whose only readers are tests or `compiled_identity`
    ///   (`AcquisitionProgram::mechanism_assignment_probability_on_any_r_gain`,
    ///   `TreatmentProgram::pair_clinical_preference`,
    ///   `ResistanceDynamicsProgram::relevant_drugs_by_bacteria` and
    ///   `::minimal_potency_threshold`);
    /// - `V3ScientificProgram` fixed-point, hospitalization, demography and
    ///   synthetic-kernel columns that only the benchmark runtimes
    ///   (transition/fused/person_major/frontier) read; production holds the
    ///   f64 equivalents in the other programs. The vaccination columns are
    ///   production-read (`birth_vaccination_threshold_q32`,
    ///   genotype_epoch.rs birth vaccination) and stay live.
    /// The classification is deliberately generous: wrongly marking a live
    /// path dead only produces a reported non-engine setting.
    fn production_reads_path(path: &str) -> bool {
        const DEAD_PATHS: [&str; 4] = [
            "acquisition/resistance.assignment_probability_on_any_gain",
            "treatment/selection.pair_clinical_preference[bacteria,drug]",
            "resistance_dynamics/drug.relevant_mask[bacteria]",
            "resistance_dynamics/drug.minimum_potency_threshold",
        ];
        if DEAD_PATHS.contains(&path) {
            return false;
        }
        let Some(name) = path.strip_prefix("core_science/") else {
            return true;
        };
        if name.starts_with("vaccination.") {
            return true;
        }
        if name.starts_with("kernel.")
            || name.starts_with("hospitalization.")
            || name.starts_with("demography.")
        {
            return false;
        }
        for suffix in ["_q16", "_q20", "_q32"] {
            if let Some(position) = name.find(suffix) {
                let rest = &name[position + suffix.len()..];
                if rest.is_empty() || rest.starts_with('[') {
                    return false;
                }
            }
        }
        true
    }

    struct AuditFacts<'a> {
        present: &'a BTreeSet<String>,
        engine: &'a BTreeSet<String>,
        values: &'a BTreeMap<String, f64>,
        dead_only: &'a BTreeMap<String, Vec<String>>,
    }

    /// Reason-specific checks that keep each recorded reason true.
    fn verify_recorded_reason(id: &str, key: &str, facts: &AuditFacts<'_>) -> Result<(), String> {
        match id {
            "dr04-mechanismless-cleanup" => {
                let per_bacterium = BACTERIA_LIST.iter().any(|bacterium| {
                    key == format!("{bacterium}_mechanismless_resistance_reversion_rate")
                });
                if key == "mechanismless_resistance_reversion_rate" || per_bacterium {
                    Ok(())
                } else {
                    Err(format!("{key} is not a DR-04 cleanup rate"))
                }
            }
            "fallback-of-fully-configured-per-bacterium-key" => {
                for bacterium in BACTERIA_LIST {
                    let specific = format!("{bacterium}_{key}");
                    if !facts.present.contains(&specific) || !facts.engine.contains(&specific) {
                        return Err(format!(
                            "{specific} is not a configured engine-read override"
                        ));
                    }
                }
                Ok(())
            }
            "debug-switch-off" => match facts.values.get(key) {
                Some(&value) if value == 0.0 => Ok(()),
                other => Err(format!("{key} is not configured off: {other:?}")),
            },
            "drug-class-other-has-no-drug" => {
                let other = crate::simulation::population::DrugClass::Other.index();
                match (0..DRUG_SHORT_NAMES.len()).find(|&drug| {
                    crate::simulation::population::drug_class_for_drug(drug).index() == other
                }) {
                    None => Ok(()),
                    Some(drug) => Err(format!(
                        "{} maps to DrugClass::Other",
                        DRUG_SHORT_NAMES[drug]
                    )),
                }
            }
            "compiled-but-unread-in-both-models" => match facts.dead_only.get(key) {
                Some(paths)
                    if !paths.is_empty()
                        && paths.iter().all(|path| {
                            path == "acquisition/resistance.assignment_probability_on_any_gain"
                        }) =>
                {
                    Ok(())
                }
                other => Err(format!(
                    "{key} compiled effects differ from the recorded dead field: {other:?}"
                )),
            },
            _ => Err(format!("no verification for recorded reason {id}")),
        }
    }

    struct Entries {
        numeric: Vec<(String, f64)>,
        strings: Vec<(String, String)>,
        days: Vec<(String, usize)>,
    }

    impl Entries {
        fn from_store(store: &ParameterStore) -> Self {
            let numeric = store
                .numeric_source_keys()
                .into_iter()
                .map(|key| {
                    let value = store.numeric_value(&key).expect("source key has a value");
                    (key, value)
                })
                .collect();
            let strings = store
                .string_source_keys()
                .into_iter()
                .map(|key| {
                    let value = store
                        .string_value(&key)
                        .expect("source key has a value")
                        .to_string();
                    (key, value)
                })
                .collect();
            let days = store
                .drug_introduction_source_keys()
                .into_iter()
                .map(|key| {
                    let day = store
                        .drug_introduction_day(&key)
                        .expect("source key has a value");
                    (key, day)
                })
                .collect();
            Self {
                numeric,
                strings,
                days,
            }
        }

        fn build(&self, replace: Option<(usize, f64)>) -> Result<ParameterStore, String> {
            ParameterStore::try_from_matched_baseline_entries(
                self.numeric
                    .iter()
                    .enumerate()
                    .map(|(index, (key, value))| {
                        let value = match replace {
                            Some((target, replacement)) if target == index => replacement,
                            _ => *value,
                        };
                        (key.clone(), value)
                    }),
                self.strings.iter().cloned(),
                self.days.iter().cloned(),
            )
            .map_err(|error| error.to_string())
        }
    }

    /// The production compiled scientific stack
    /// (`CompiledScientificPrograms::from_program_and_store_with_acquisition`)
    /// minus the excluded replaceable mechanics, as canonical identity
    /// artifacts. `SyndromeAcquisitionProgram::from_current_science` takes no
    /// store, so it is built once for the baseline only.
    fn compiled_artifacts(
        store: &ParameterStore,
        syndrome: &CompiledProgramArtifact,
    ) -> Vec<CompiledProgramArtifact> {
        let science = crate::engine_v3::science::V3ScientificProgram::from_parameter_store(store);
        let resistance = crate::engine_v3::resistance::ResistanceDynamicsProgram::from_store(
            store, &science, 1.0,
        );
        vec![
            science.compiled_identity(),
            crate::engine_v3::acquisition::AcquisitionProgram::from_store(store)
                .compiled_identity(),
            syndrome.clone(),
            crate::engine_v3::clinical::ClinicalProgressionProgram::from_store(store)
                .compiled_identity(),
            crate::engine_v3::testing::TestingProgram::from_store(store).compiled_identity(),
            crate::engine_v3::care::CareProgram::from_store(store).compiled_identity(),
            crate::engine_v3::treatment::TreatmentProgram::from_store(store).compiled_identity(),
            resistance.compiled_identity(),
            crate::engine_v3::mortality::MortalityProgram::from_store(store).compiled_identity(),
            crate::engine_v3::lifecycle::LifecycleProgram::from_store(store).compiled_identity(),
            crate::engine_v3::demography::DemographyProgram::from_store(store).compiled_identity(),
        ]
    }

    struct Leaf {
        component: String,
        sha256: [u8; 32],
        paths: BTreeMap<String, Vec<u8>>,
    }

    fn read_u64(bytes: &[u8], cursor: &mut usize) -> u64 {
        let value = u64::from_be_bytes(bytes[*cursor..*cursor + 8].try_into().expect("u64 field"));
        *cursor += 8;
        value
    }

    fn read_bytes<'a>(bytes: &'a [u8], cursor: &mut usize) -> &'a [u8] {
        let length = read_u64(bytes, cursor) as usize;
        let value = &bytes[*cursor..*cursor + length];
        *cursor += length;
        value
    }

    /// Parses `CanonicalComponentBuilder::finish` bytes into path -> value.
    fn leaf(artifact: &CompiledProgramArtifact) -> Leaf {
        let bytes = artifact.canonical_bytes();
        let mut cursor = 0;
        let _schema = read_bytes(bytes, &mut cursor);
        assert_eq!(
            read_bytes(bytes, &mut cursor),
            artifact.component().as_bytes()
        );
        let records = read_u64(bytes, &mut cursor);
        let _values = read_u64(bytes, &mut cursor);
        let mut paths = BTreeMap::new();
        for _ in 0..records {
            let path = String::from_utf8(read_bytes(bytes, &mut cursor).to_vec())
                .expect("UTF-8 identity path");
            let mut value = read_bytes(bytes, &mut cursor).to_vec();
            value.extend_from_slice(&read_u64(bytes, &mut cursor).to_be_bytes());
            value.extend_from_slice(read_bytes(bytes, &mut cursor));
            assert!(
                paths.insert(path, value).is_none(),
                "duplicate identity path"
            );
        }
        assert_eq!(cursor, bytes.len(), "trailing identity bytes");
        Leaf {
            component: artifact.component().to_string(),
            sha256: artifact.sha256(),
            paths,
        }
    }

    fn changed_paths(baseline: &[Leaf], artifacts: &[CompiledProgramArtifact]) -> Vec<String> {
        assert_eq!(baseline.len(), artifacts.len());
        let mut changed = Vec::new();
        for (base, artifact) in baseline.iter().zip(artifacts) {
            assert_eq!(base.component, artifact.component());
            if base.sha256 == artifact.sha256() {
                continue;
            }
            let before = changed.len();
            let current = leaf(artifact);
            for (path, value) in &current.paths {
                if base.paths.get(path) != Some(value) {
                    changed.push(format!("{}/{}", base.component, path));
                }
            }
            for path in base.paths.keys() {
                if !current.paths.contains_key(path) {
                    changed.push(format!("{}/{}", base.component, path));
                }
            }
            if changed.len() == before {
                changed.push(format!("{}/<header>", base.component));
            }
        }
        changed
    }

    /// Frozen perturbation sequence. The first attempt that changes a
    /// production-read compiled path decides; attempts that change only
    /// paths without a production reader are recorded and the next attempt
    /// is tried (e.g. a `> 0.5` switch is not moved by `0.75 * 1.0`).
    /// Rejected (invalid-input or panicking) attempts are recorded too.
    fn perturbations(value: f64) -> [f64; 3] {
        [
            if value != 0.0 { value * 0.75 } else { 0.25 },
            if value != 0.0 { 0.0 } else { 1.0 },
            value * 1.25 + 0.5,
        ]
    }

    #[derive(Clone, Debug, Default)]
    struct KeyOutcome {
        perturbation: Option<usize>,
        changed: Vec<String>,
        dead_only: Vec<String>,
        rejected: Vec<(usize, String)>,
    }

    fn panic_message(payload: Box<dyn std::any::Any + Send>) -> String {
        if let Some(text) = payload.downcast_ref::<&str>() {
            (*text).to_string()
        } else if let Some(text) = payload.downcast_ref::<String>() {
            text.clone()
        } else {
            "non-string panic payload".to_string()
        }
    }

    fn probe(
        entries: &Entries,
        baseline: &[Leaf],
        syndrome: &CompiledProgramArtifact,
        index: usize,
    ) -> KeyOutcome {
        let mut outcome = KeyOutcome::default();
        for (attempt, candidate) in perturbations(entries.numeric[index].1)
            .into_iter()
            .enumerate()
        {
            let result =
                std::panic::catch_unwind(AssertUnwindSafe(|| -> Result<Vec<String>, String> {
                    let store = entries.build(Some((index, candidate)))?;
                    Ok(changed_paths(
                        baseline,
                        &compiled_artifacts(&store, syndrome),
                    ))
                }));
            match result {
                Ok(Ok(changed)) if changed.iter().any(|path| production_reads_path(path)) => {
                    outcome.perturbation = Some(attempt);
                    outcome.changed = changed;
                    break;
                }
                Ok(Ok(changed)) => {
                    for path in changed {
                        if !outcome.dead_only.contains(&path) {
                            outcome.dead_only.push(path);
                        }
                    }
                }
                Ok(Err(message)) => outcome.rejected.push((attempt, message)),
                Err(payload) => outcome.rejected.push((attempt, panic_message(payload))),
            }
        }
        outcome
    }

    /// Runs `body` with panic messages from sweep worker threads silenced
    /// (their panics are caught and recorded); every other thread keeps the
    /// previous hook.
    fn with_quiet_sweep_panics<T>(body: impl FnOnce() -> T) -> T {
        let previous = Arc::new(std::panic::take_hook());
        let delegate = Arc::clone(&previous);
        std::panic::set_hook(Box::new(move |info| {
            let sweep_worker = std::thread::current()
                .name()
                .is_some_and(|name| name.starts_with("eq01-sweep-"));
            if !sweep_worker {
                (**delegate)(info);
            }
        }));
        let result = std::panic::catch_unwind(AssertUnwindSafe(body));
        drop(std::panic::take_hook());
        if let Ok(hook) = Arc::try_unwrap(previous) {
            std::panic::set_hook(hook);
        }
        match result {
            Ok(value) => value,
            Err(payload) => std::panic::resume_unwind(payload),
        }
    }

    fn sweep(
        entries: &Entries,
        baseline: &[Leaf],
        syndrome: &CompiledProgramArtifact,
    ) -> Vec<KeyOutcome> {
        let threads = std::thread::available_parallelism()
            .map_or(4, |count| count.get())
            .clamp(1, 32);
        let next = AtomicUsize::new(0);
        let collected = std::thread::scope(|scope| {
            let handles = (0..threads)
                .map(|worker| {
                    let next = &next;
                    std::thread::Builder::new()
                        .name(format!("eq01-sweep-{worker}"))
                        .spawn_scoped(scope, move || {
                            let mut local = Vec::new();
                            loop {
                                let index = next.fetch_add(1, Ordering::Relaxed);
                                if index >= entries.numeric.len() {
                                    break;
                                }
                                local.push((index, probe(entries, baseline, syndrome, index)));
                            }
                            local
                        })
                        .expect("spawn a sweep worker")
                })
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .map(|handle| handle.join().expect("sweep worker"))
                .collect::<Vec<_>>()
        });
        let mut outcomes = vec![KeyOutcome::default(); entries.numeric.len()];
        let mut seen = 0usize;
        for (index, outcome) in collected.into_iter().flatten() {
            outcomes[index] = outcome;
            seen += 1;
        }
        assert_eq!(seen, entries.numeric.len());
        outcomes
    }

    #[test]
    fn original_read_settings_have_a_v3_engine_reader_or_recorded_reason() {
        let started = Instant::now();
        // The trace, classifications and perturbations belong to EQ-01.
        let reference = crate::config::reference_inputs_for_test();
        let entries = Entries::from_store(reference);
        let baseline_store = entries
            .build(None)
            .expect("the unperturbed entries are valid");
        assert_eq!(
            baseline_store.matched_baseline_identity_sha256(),
            reference.matched_baseline_identity_sha256()
        );
        assert!(baseline_store.official_v1_default_consumption_contract_bound());

        // Baseline compiled stack (with the accessor-consumption capture) and
        // its equality with the production digest tree.
        let syndrome =
            crate::engine_v3::syndrome::SyndromeAcquisitionProgram::from_current_science()
                .compiled_identity();
        let capture = ParameterAccessorConsumptionCaptureGuard::start();
        let baseline_artifacts = compiled_artifacts(&baseline_store, &syndrome);
        let capture = capture.finish();
        let production_tree = crate::engine_v3::genotype_epoch::reference_compiled_tree_for_test();
        let production_leaves = production_tree
            .leaves()
            .iter()
            .filter(|leaf| leaf.component() != "identity_contract")
            .map(|leaf| (leaf.component().to_string(), leaf.sha256()))
            .collect::<BTreeMap<_, _>>();
        let replica_leaves = baseline_artifacts
            .iter()
            .map(|artifact| (artifact.component().to_string(), artifact.sha256()))
            .collect::<BTreeMap<_, _>>();
        assert_eq!(
            replica_leaves, production_leaves,
            "the audit replica must equal the production compiled stack"
        );
        let baseline = baseline_artifacts.iter().map(leaf).collect::<Vec<_>>();

        // Universe of settings the original reads.
        let present = entries
            .numeric
            .iter()
            .map(|(key, _)| key.clone())
            .collect::<BTreeSet<_>>();
        let constructor_keys = baseline_store
            .constructor_consumed_numeric_source_keys()
            .clone();
        assert_eq!(constructor_keys.len(), ORIGINAL_TRACE_SOURCE_KEYS);
        assert_eq!(
            key_set_sha256(&constructor_keys),
            ORIGINAL_TRACE_SOURCE_KEYS_SHA256,
            "V3 must consume the same parameter keys as the recorded reference run"
        );
        let runtime_reads = original_runtime_read_settings(&present);
        let universe = constructor_keys
            .iter()
            .chain(runtime_reads.keys())
            .cloned()
            .collect::<BTreeSet<_>>();
        let accessor_keys = capture.source_keys("numeric");
        let v3_loaded = constructor_keys
            .union(&accessor_keys)
            .cloned()
            .collect::<BTreeSet<_>>();

        // The original's run-time reads are enumerated statically; pin their
        // size so a list or key-format drift cannot pass silently.
        assert_eq!(runtime_reads.len(), ORIGINAL_RUNTIME_READ_SETTINGS);
        assert_eq!(
            runtime_reads
                .keys()
                .filter(|key| !constructor_keys.contains(*key))
                .count(),
            ORIGINAL_RUNTIME_ONLY_SETTINGS
        );
        assert_eq!(universe.len(), ORIGINAL_READ_SETTINGS);
        let unread_by_v3 = universe.difference(&v3_loaded).cloned().collect::<Vec<_>>();
        let loaded_not_read_by_original = v3_loaded
            .difference(&universe)
            .map(String::as_str)
            .collect::<BTreeSet<_>>();
        assert!(unread_by_v3.is_empty(), "unread by v3: {unread_by_v3:?}");
        assert_eq!(
            loaded_not_read_by_original,
            BTreeSet::from([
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
                "serious_illness_duration_days",
                "serious_illness_excess_death_probability_per_day",
                "serious_illness_infection_admission_probability",
            ]),
            "Only the Stage 3C, 4A and 4D controls extend the original read set"
        );

        // The sweep.
        let sweep_started = Instant::now();
        let outcomes = with_quiet_sweep_panics(|| sweep(&entries, &baseline, &syndrome));
        let sweep_seconds = sweep_started.elapsed().as_secs_f64();
        let values = entries.numeric.iter().cloned().collect::<BTreeMap<_, _>>();
        let mut engine = BTreeSet::new();
        let mut dead_only = BTreeMap::<String, Vec<String>>::new();
        let mut path_counts = BTreeMap::<String, usize>::new();
        let mut component_counts = BTreeMap::<String, usize>::new();
        for ((key, value), outcome) in entries.numeric.iter().zip(&outcomes) {
            let scope = match (
                constructor_keys.contains(key),
                runtime_reads.contains_key(key),
            ) {
                (true, true) => "builder+runtime",
                (true, false) => "builder",
                (false, true) => "runtime",
                (false, false) => "not-read-by-original",
            };
            let loaded = match (constructor_keys.contains(key), accessor_keys.contains(key)) {
                (true, true) => "constructor+accessor",
                (true, false) => "constructor",
                (false, true) => "accessor",
                (false, false) => "none",
            };
            if outcome.perturbation.is_some() {
                engine.insert(key.clone());
                let mut components = BTreeSet::new();
                for path in outcome
                    .changed
                    .iter()
                    .filter(|path| production_reads_path(path))
                {
                    *path_counts.entry(path.clone()).or_default() += 1;
                    components.insert(path.split('/').next().unwrap_or_default().to_string());
                }
                for component in components {
                    *component_counts.entry(component).or_default() += 1;
                }
            }
            if !outcome.dead_only.is_empty() {
                dead_only.insert(key.clone(), outcome.dead_only.clone());
            }
            println!(
                "EQ01_PARAM_SWEEP\t{key}\t{value:e}\t{scope}\t{loaded}\t{}\t{}\t{}\t{}",
                outcome
                    .perturbation
                    .map_or("none".to_string(), |attempt| attempt.to_string()),
                outcome.changed.join(";"),
                outcome.dead_only.join(";"),
                outcome
                    .rejected
                    .iter()
                    .map(|(attempt, message)| format!(
                        "{attempt}:{}",
                        message.replace(['\t', '\n'], " ")
                    ))
                    .collect::<Vec<_>>()
                    .join("|")
            );
        }
        for (path, count) in &path_counts {
            println!("EQ01_PARAM_PATH\t{path}\t{count}");
        }

        // Classification of the original-read settings.
        let facts = AuditFacts {
            present: &present,
            engine: &engine,
            values: &values,
            dead_only: &dead_only,
        };
        let pending = PENDING_G1_G2
            .iter()
            .map(|key| key.to_string())
            .collect::<BTreeSet<_>>();
        let mut problems = Vec::new();
        let mut recorded_hits = vec![0usize; RECORDED_REASONS.len()];
        let mut category_counts = BTreeMap::<&str, usize>::new();
        let mut classification_table = String::new();
        for key in &universe {
            let loaded = v3_loaded.contains(key);
            let compiled = engine.contains(key);
            let original_site = runtime_reads
                .get(key)
                .copied()
                .unwrap_or("typed parameter reader");
            let problems_before = problems.len();
            if pending.contains(key) {
                *category_counts.entry("pending-g1-g2").or_default() += 1;
                let state = if compiled {
                    "engine-compiled"
                } else if loaded {
                    "cache-only"
                } else {
                    "unread"
                };
                println!("EQ01_PARAM_PENDING\t{key}\t{state}\t{original_site}");
                writeln!(classification_table, "{key}\tpending-g1-g2:{state}")
                    .expect("writing to a String cannot fail");
                continue;
            }
            let matching = RECORDED_REASONS
                .iter()
                .enumerate()
                .filter(|(_, reason)| (reason.matches)(key))
                .collect::<Vec<_>>();
            match matching.as_slice() {
                [] if compiled => {
                    *category_counts.entry("engine-compiled").or_default() += 1;
                    writeln!(classification_table, "{key}\tengine-compiled")
                        .expect("writing to a String cannot fail");
                }
                [] => problems.push(format!(
                    "{key}: no v3 engine reader and no recorded reason (loaded by v3: {loaded}; original site {original_site}; dead-only compiled effects {:?})",
                    dead_only.get(key)
                )),
                [(index, reason)] => {
                    let category_holds = match reason.category {
                        Category::Unread => !loaded,
                        Category::CacheOnly => loaded,
                    };
                    if !category_holds {
                        problems.push(format!(
                            "{key}: recorded as {:?} by {} but loaded by v3 is {loaded}",
                            reason.category, reason.id
                        ));
                    } else if compiled {
                        problems.push(format!(
                            "{key}: now has a compiled engine reader; recorded reason {} is stale",
                            reason.id
                        ));
                    } else if let Err(error) = verify_recorded_reason(reason.id, key, &facts) {
                        problems.push(format!(
                            "{key}: recorded reason {} failed verification: {error}",
                            reason.id
                        ));
                    } else {
                        recorded_hits[*index] += 1;
                        let label = match reason.category {
                            Category::CacheOnly => "cache-only-recorded",
                            Category::Unread => "unread-recorded",
                        };
                        *category_counts.entry(label).or_default() += 1;
                        println!(
                            "EQ01_PARAM_NON_ENGINE\t{key}\t{label}\t{}\t{original_site}",
                            reason.id
                        );
                        writeln!(classification_table, "{key}\t{label}:{}", reason.id)
                            .expect("writing to a String cannot fail");
                    }
                }
                _ => problems.push(format!("{key}: matched by several recorded reasons")),
            }
            if problems.len() != problems_before {
                writeln!(classification_table, "{key}\tunclassified")
                    .expect("writing to a String cannot fail");
            }
        }
        // Required compiled reader paths (EQ-01 P3 G2/G1).
        let outcome_by_key = entries
            .numeric
            .iter()
            .map(|(key, _)| key.as_str())
            .zip(&outcomes)
            .collect::<BTreeMap<_, _>>();
        for (key, path) in COMPILED_READER_PATHS {
            assert!(
                production_reads_path(path),
                "{path} must be a production-read path"
            );
            let outcome = outcome_by_key.get(key);
            let reached = outcome.is_some_and(|outcome| {
                outcome.perturbation.is_some()
                    && outcome.changed.iter().any(|changed| changed == path)
            });
            println!("EQ01_PARAM_COMPILED_READER\t{key}\t{path}\t{reached}");
            if !reached {
                problems.push(format!(
                    "{key}: the deciding perturbation does not change the required compiled path {path} (changed: {:?})",
                    outcome.map(|outcome| &outcome.changed)
                ));
            }
        }
        println!(
            "EQ01_PARAM_CLASSIFICATION_SHA256 {} lines={}",
            super::sha256_hex(classification_table.as_bytes()),
            classification_table.lines().count()
        );
        for (reason, hits) in RECORDED_REASONS.iter().zip(&recorded_hits) {
            println!(
                "EQ01_PARAM_REASON\t{}\t{:?}\t{hits}\t{}",
                reason.id, reason.category, reason.reason
            );
            if *hits == 0 {
                problems.push(format!(
                    "recorded reason {} matches no non-engine setting",
                    reason.id
                ));
            }
        }
        let v3_only_engine = engine.difference(&universe).cloned().collect::<Vec<_>>();
        println!(
            "EQ01_PARAM_SUMMARY numeric_settings={} original_builder_reads={} original_runtime_reads={} runtime_only={} universe={} v3_loaded={} accessor_keys={} engine_compiled_all={} engine_compiled_universe={} dead_only_keys={} categories={category_counts:?} components={component_counts:?} v3_only_engine_reads={} problems={} sweep_seconds={sweep_seconds:.1} elapsed_seconds={:.1}",
            entries.numeric.len(),
            constructor_keys.len(),
            runtime_reads.len(),
            runtime_reads.keys().filter(|key| !constructor_keys.contains(*key)).count(),
            universe.len(),
            v3_loaded.len(),
            accessor_keys.len(),
            engine.len(),
            engine.intersection(&universe).count(),
            dead_only.len(),
            v3_only_engine.len(),
            problems.len(),
            started.elapsed().as_secs_f64()
        );
        for key in &v3_only_engine {
            println!("EQ01_PARAM_V3_ONLY_ENGINE\t{key}");
        }
        for problem in &problems {
            println!("EQ01_PARAM_PROBLEM\t{problem}");
        }
        assert!(
            problems.is_empty(),
            "{} settings the original reads lack a v3 engine reader or recorded reason (see EQ01_PARAM_PROBLEM lines)",
            problems.len()
        );
    }
}
