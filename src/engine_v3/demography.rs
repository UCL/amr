#[cfg(test)]
use crate::config::parameter_store;
use crate::config::ParameterStore;
use crate::engine_v3::rng::splitmix64;
use crate::simulation::population::Region;

const STARTUP_HOSPITAL_PROBABILITY: f64 = 0.00005;
const PENICILLIN_ALLERGY_PROBABILITY: f64 = 0.08;

const DEMOGRAPHIC_REGIONS: [(Region, &str); 6] = [
    (Region::Asia, "asia"),
    (Region::Africa, "africa"),
    (Region::Europe, "europe"),
    (Region::NorthAmerica, "north_america"),
    (Region::SouthAmerica, "south_america"),
    (Region::Oceania, "oceania"),
];

pub const INITIALIZATION_CENSUS_REGION_ORDER: [&str; 6] = [
    "asia",
    "africa",
    "europe",
    "north_america",
    "south_america",
    "oceania",
];

pub const INITIALIZATION_CENSUS_AGE_BANDS: [(i32, i32); 18] = [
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

pub const INITIALIZATION_CENSUS_IMMUNODEFICIENCY_AGE_BANDS: [(i32, i32); 4] = [
    (-40_000, 366),
    (366, 6_571),
    (6_571, 23_726),
    (23_726, 32_000),
];

pub const INITIALIZATION_CENSUS_IMMUNODEFICIENCY_STATE_ORDER: [&str; 3] =
    ["none", "temporary", "chronic"];

const INITIALIZATION_CENSUS_CELL_COUNT: usize =
    INITIALIZATION_CENSUS_REGION_ORDER.len() * INITIALIZATION_CENSUS_AGE_BANDS.len();
const INITIALIZATION_CENSUS_IMMUNODEFICIENCY_CELL_COUNT: usize =
    INITIALIZATION_CENSUS_IMMUNODEFICIENCY_AGE_BANDS.len()
        * INITIALIZATION_CENSUS_IMMUNODEFICIENCY_STATE_ORDER.len();

fn initialization_census_immunodeficiency_age_band(age_days_at_anchor: i32) -> usize {
    INITIALIZATION_CENSUS_IMMUNODEFICIENCY_AGE_BANDS
        .iter()
        .position(|&(minimum, maximum)| {
            (minimum..maximum).contains(&age_days_at_anchor)
        })
        .unwrap_or_else(|| {
            panic!(
                "current-demography age {age_days_at_anchor} is outside the immunodeficiency census support"
            )
        })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenotypeEpochInitialization {
    SyntheticStress,
    CurrentDemography { seed: u64 },
}

/// Source-bound observation of an actually constructed `CurrentDemography`
/// runtime before its first `run` command.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CurrentDemographyInitializationCensus {
    pub population: u64,
    pub seed: u64,
    pub alive: u64,
    pub unborn: u64,
    pub male: u64,
    pub female: u64,
    pub perceived_penicillin_allergy: u64,
    pub hospital_designated_total: u64,
    pub hospital_designated_alive: u64,
    pub hospital_designated_unborn: u64,
    pub immunodeficiency_none: u64,
    pub immunodeficiency_temporary: u64,
    pub immunodeficiency_chronic: u64,
    pub immunodeficiency_alive_temporary: u64,
    pub immunodeficiency_alive_chronic: u64,
    pub infection_nonzero_slots: u64,
    pub carriage_nonzero_slots: u64,
    pub treatment_nonzero_slots: u64,
    pub infection_resistance_nonzero_slots: u64,
    pub carriage_resistance_nonzero_slots: u64,
    pub infection_logical_slots_covered: u64,
    pub carriage_logical_slots_covered: u64,
    pub treatment_logical_slots_covered: u64,
    pub infection_resistance_logical_slots_covered: u64,
    pub carriage_resistance_logical_slots_covered: u64,
    /// Region-major counts using [`INITIALIZATION_CENSUS_REGION_ORDER`] and
    /// the half-open ranges in [`INITIALIZATION_CENSUS_AGE_BANDS`].
    pub region_age_counts: Vec<u64>,
    /// Age-major counts using
    /// [`INITIALIZATION_CENSUS_IMMUNODEFICIENCY_AGE_BANDS`] and
    /// [`INITIALIZATION_CENSUS_IMMUNODEFICIENCY_STATE_ORDER`].
    pub immunodeficiency_age_state_counts: Vec<u64>,
}

impl CurrentDemographyInitializationCensus {
    pub(crate) fn empty(population: usize, seed: u64) -> Self {
        Self {
            population: population as u64,
            seed,
            alive: 0,
            unborn: 0,
            male: 0,
            female: 0,
            perceived_penicillin_allergy: 0,
            hospital_designated_total: 0,
            hospital_designated_alive: 0,
            hospital_designated_unborn: 0,
            immunodeficiency_none: 0,
            immunodeficiency_temporary: 0,
            immunodeficiency_chronic: 0,
            immunodeficiency_alive_temporary: 0,
            immunodeficiency_alive_chronic: 0,
            infection_nonzero_slots: 0,
            carriage_nonzero_slots: 0,
            treatment_nonzero_slots: 0,
            infection_resistance_nonzero_slots: 0,
            carriage_resistance_nonzero_slots: 0,
            infection_logical_slots_covered: 0,
            carriage_logical_slots_covered: 0,
            treatment_logical_slots_covered: 0,
            infection_resistance_logical_slots_covered: 0,
            carriage_resistance_logical_slots_covered: 0,
            region_age_counts: vec![0; INITIALIZATION_CENSUS_CELL_COUNT],
            immunodeficiency_age_state_counts: vec![
                0;
                INITIALIZATION_CENSUS_IMMUNODEFICIENCY_CELL_COUNT
            ],
        }
    }

    pub(crate) fn observe_person(
        &mut self,
        age_days_at_anchor: i32,
        region_living: u8,
        male: u8,
        perceived_penicillin_allergy: u8,
        hospital_designated: bool,
        immunodeficiency: u8,
    ) {
        let alive = age_days_at_anchor >= 0;
        if alive {
            self.alive += 1;
        } else {
            self.unborn += 1;
        }
        if male != 0 {
            self.male += 1;
        } else {
            self.female += 1;
        }
        self.perceived_penicillin_allergy += u64::from(perceived_penicillin_allergy != 0);
        if hospital_designated {
            self.hospital_designated_total += 1;
            if alive {
                self.hospital_designated_alive += 1;
            } else {
                self.hospital_designated_unborn += 1;
            }
        }
        let immunodeficiency_state = match immunodeficiency {
            0 => {
                self.immunodeficiency_none += 1;
                0
            }
            1 => {
                self.immunodeficiency_temporary += 1;
                self.immunodeficiency_alive_temporary += u64::from(alive);
                1
            }
            2 => {
                self.immunodeficiency_chronic += 1;
                self.immunodeficiency_alive_chronic += u64::from(alive);
                2
            }
            value => panic!("unsupported current-demography immunodeficiency code {value}"),
        };
        let immunodeficiency_age_band =
            initialization_census_immunodeficiency_age_band(age_days_at_anchor);
        self.immunodeficiency_age_state_counts[immunodeficiency_age_band
            * INITIALIZATION_CENSUS_IMMUNODEFICIENCY_STATE_ORDER.len()
            + immunodeficiency_state] += 1;

        let region = census_region_index(region_living);
        let age_band = INITIALIZATION_CENSUS_AGE_BANDS
            .iter()
            .position(|&(minimum, maximum)| (minimum..maximum).contains(&age_days_at_anchor))
            .unwrap_or_else(|| {
                panic!("current-demography age {age_days_at_anchor} is outside the census support")
            });
        self.region_age_counts[region * INITIALIZATION_CENSUS_AGE_BANDS.len() + age_band] += 1;
    }

    pub(crate) fn merge(&mut self, shard: Self) {
        assert_eq!(self.seed, shard.seed, "initialization census seed mismatch");
        macro_rules! add {
            ($field:ident) => {
                self.$field = self
                    .$field
                    .checked_add(shard.$field)
                    .expect("v3 initialization census counter overflow");
            };
        }
        add!(population);
        add!(alive);
        add!(unborn);
        add!(male);
        add!(female);
        add!(perceived_penicillin_allergy);
        add!(hospital_designated_total);
        add!(hospital_designated_alive);
        add!(hospital_designated_unborn);
        add!(immunodeficiency_none);
        add!(immunodeficiency_temporary);
        add!(immunodeficiency_chronic);
        add!(immunodeficiency_alive_temporary);
        add!(immunodeficiency_alive_chronic);
        add!(infection_nonzero_slots);
        add!(carriage_nonzero_slots);
        add!(treatment_nonzero_slots);
        add!(infection_resistance_nonzero_slots);
        add!(carriage_resistance_nonzero_slots);
        add!(infection_logical_slots_covered);
        add!(carriage_logical_slots_covered);
        add!(treatment_logical_slots_covered);
        add!(infection_resistance_logical_slots_covered);
        add!(carriage_resistance_logical_slots_covered);
        assert_eq!(
            self.region_age_counts.len(),
            shard.region_age_counts.len(),
            "initialization census cell-count mismatch"
        );
        for (total, value) in self
            .region_age_counts
            .iter_mut()
            .zip(shard.region_age_counts)
        {
            *total = total
                .checked_add(value)
                .expect("v3 initialization census cell overflow");
        }
        assert_eq!(
            self.immunodeficiency_age_state_counts.len(),
            shard.immunodeficiency_age_state_counts.len(),
            "initialization immunodeficiency cell-count mismatch"
        );
        for (total, value) in self
            .immunodeficiency_age_state_counts
            .iter_mut()
            .zip(shard.immunodeficiency_age_state_counts)
        {
            *total = total
                .checked_add(value)
                .expect("v3 initialization immunodeficiency cell overflow");
        }
    }

    pub(crate) fn assert_complete(&self) {
        assert_eq!(self.alive + self.unborn, self.population);
        assert_eq!(self.male + self.female, self.population);
        assert_eq!(
            self.hospital_designated_alive + self.hospital_designated_unborn,
            self.hospital_designated_total
        );
        assert_eq!(
            self.immunodeficiency_none
                + self.immunodeficiency_temporary
                + self.immunodeficiency_chronic,
            self.population
        );
        assert_eq!(
            self.immunodeficiency_age_state_counts.len(),
            INITIALIZATION_CENSUS_IMMUNODEFICIENCY_CELL_COUNT
        );
        assert_eq!(
            self.immunodeficiency_age_state_counts.iter().sum::<u64>(),
            self.population
        );
        for (state, expected) in [
            self.immunodeficiency_none,
            self.immunodeficiency_temporary,
            self.immunodeficiency_chronic,
        ]
        .into_iter()
        .enumerate()
        {
            assert_eq!(
                self.immunodeficiency_age_state_counts[state..]
                    .iter()
                    .step_by(INITIALIZATION_CENSUS_IMMUNODEFICIENCY_STATE_ORDER.len())
                    .sum::<u64>(),
                expected
            );
        }
        assert_eq!(self.region_age_counts.iter().sum::<u64>(), self.population);
        let prenatal = self
            .region_age_counts
            .chunks_exact(INITIALIZATION_CENSUS_AGE_BANDS.len())
            .map(|region| region[..10].iter().sum::<u64>())
            .sum::<u64>();
        assert_eq!(prenatal, self.unborn);
        assert_eq!(self.population - prenatal, self.alive);
        let immunodeficiency_state_count = INITIALIZATION_CENSUS_IMMUNODEFICIENCY_STATE_ORDER.len();
        assert!(
            self.immunodeficiency_age_state_counts[..immunodeficiency_state_count]
                .iter()
                .sum::<u64>()
                >= self.unborn
        );
        assert!(self.immunodeficiency_alive_temporary <= self.immunodeficiency_temporary);
        assert!(self.immunodeficiency_alive_chronic <= self.immunodeficiency_chronic);
        assert!(
            self.immunodeficiency_alive_temporary + self.immunodeficiency_alive_chronic
                <= self.alive
        );
        let immunodeficiency_alive_none = self.alive
            - self.immunodeficiency_alive_temporary
            - self.immunodeficiency_alive_chronic;
        for (state, alive_count) in [
            (0, immunodeficiency_alive_none),
            (1, self.immunodeficiency_alive_temporary),
            (2, self.immunodeficiency_alive_chronic),
        ] {
            assert!(
                self.immunodeficiency_age_state_counts[immunodeficiency_state_count + state..]
                    .iter()
                    .step_by(immunodeficiency_state_count)
                    .sum::<u64>()
                    <= alive_count
            );
        }
        assert!(
            (self.immunodeficiency_temporary - self.immunodeficiency_alive_temporary)
                + (self.immunodeficiency_chronic - self.immunodeficiency_alive_chronic)
                <= self.unborn
        );
        assert_eq!(
            self.infection_logical_slots_covered,
            self.carriage_logical_slots_covered
        );
        assert_eq!(
            self.infection_logical_slots_covered,
            self.infection_resistance_logical_slots_covered
        );
        assert_eq!(
            self.infection_logical_slots_covered,
            self.carriage_resistance_logical_slots_covered
        );
        assert!(self.infection_nonzero_slots <= self.infection_logical_slots_covered);
        assert!(self.carriage_nonzero_slots <= self.carriage_logical_slots_covered);
        assert!(self.treatment_nonzero_slots <= self.treatment_logical_slots_covered);
        assert!(
            self.infection_resistance_nonzero_slots
                <= self.infection_resistance_logical_slots_covered
        );
        assert!(
            self.carriage_resistance_nonzero_slots
                <= self.carriage_resistance_logical_slots_covered
        );
        assert_eq!(self.infection_nonzero_slots, 0);
        assert_eq!(self.carriage_nonzero_slots, 0);
        assert_eq!(self.treatment_nonzero_slots, 0);
        assert_eq!(self.infection_resistance_nonzero_slots, 0);
        assert_eq!(self.carriage_resistance_nonzero_slots, 0);
    }
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct DemographicPerson {
    pub age_days_at_anchor: i32,
    pub region_living: u8,
    pub male: u8,
    pub perceived_penicillin_allergy: u8,
    pub hospitalized: bool,
    pub immunodeficiency: u8,
}

#[derive(Debug, Clone, Copy)]
struct DemographicBand {
    cumulative_probability: f64,
    region: u8,
    age_min: i32,
    age_max: i32,
}

#[derive(Debug, Clone)]
pub(crate) struct DemographyProgram {
    bands: Vec<DemographicBand>,
    total_probability: f64,
    startup_immunodeficiency_probability: f64,
    chronic_probability_by_age: [f64; 4],
}

impl DemographyProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        let cumulative_probability = self
            .bands
            .iter()
            .map(|band| band.cumulative_probability)
            .collect::<Vec<_>>();
        let region = self
            .bands
            .iter()
            .map(|band| band.region)
            .collect::<Vec<_>>();
        let age_min = self
            .bands
            .iter()
            .map(|band| band.age_min)
            .collect::<Vec<_>>();
        let age_max = self
            .bands
            .iter()
            .map(|band| band.age_max)
            .collect::<Vec<_>>();
        identity.f64_slice(
            "initialization.band_cumulative_probability[band]",
            &cumulative_probability,
        );
        identity.u8_slice("initialization.band_region[band]", &region);
        identity.i32_slice("initialization.band_age_min_day[band]", &age_min);
        identity.i32_slice("initialization.band_age_max_day[band]", &age_max);
        identity.f64("initialization.total_probability", self.total_probability);
        identity.f64(
            "initialization.immunodeficiency_probability",
            self.startup_immunodeficiency_probability,
        );
        identity.f64_slice(
            "initialization.chronic_probability[age_bucket]",
            &self.chronic_probability_by_age,
        );
        identity.finish("demography")
    }

    #[cfg(test)]
    pub(crate) fn from_current_parameters() -> Self {
        Self::from_store(parameter_store())
    }

    pub(crate) fn from_store(store: &ParameterStore) -> Self {
        let mut bands = Vec::with_capacity(
            DEMOGRAPHIC_REGIONS
                .len()
                .saturating_mul(INITIALIZATION_CENSUS_AGE_BANDS.len()),
        );
        let mut total_probability = 0.0;
        for &(region, region_name) in &DEMOGRAPHIC_REGIONS {
            for &(age_min, age_max) in &INITIALIZATION_CENSUS_AGE_BANDS {
                let key = demographic_parameter_key(region_name, age_min, age_max);
                let probability = store.required_numeric(&key).max(0.0);
                total_probability += probability;
                bands.push(DemographicBand {
                    cumulative_probability: total_probability,
                    region: region as u8,
                    age_min,
                    age_max,
                });
            }
        }
        assert!(total_probability.is_finite() && total_probability > 0.0);
        Self {
            bands,
            total_probability,
            startup_immunodeficiency_probability: store
                .immunodeficiency
                .startup_seed_fraction()
                .clamp(0.0, 1.0),
            chronic_probability_by_age: [
                store.immunodeficiency.chronic_probability(0),
                store.immunodeficiency.chronic_probability(366),
                store.immunodeficiency.chronic_probability(6_571),
                store.immunodeficiency.chronic_probability(23_726),
            ],
        }
    }

    pub(crate) fn sample(&self, global_person: usize, seed: u64) -> DemographicPerson {
        let person_key = (global_person as u64).wrapping_mul(0xA076_1D64_78BD_642F);
        let mut draw = splitmix64(seed ^ person_key ^ 0xE703_7ED1_A0B4_28DB);
        let target = unit_f64(draw) * self.total_probability;
        let band_index = self
            .bands
            .partition_point(|band| band.cumulative_probability < target)
            .min(self.bands.len() - 1);
        let band = self.bands[band_index];

        draw = splitmix64(draw);
        let width = (band.age_max - band.age_min) as u32;
        let age_days_at_anchor = band.age_min + (draw as u32 % width) as i32;
        draw = splitmix64(draw);
        let male = u8::from(draw & 1 != 0);
        draw = splitmix64(draw);
        let perceived_penicillin_allergy =
            u8::from(unit_f64(draw) < PENICILLIN_ALLERGY_PROBABILITY);
        draw = splitmix64(draw);
        let hospitalized = unit_f64(draw) < STARTUP_HOSPITAL_PROBABILITY;
        draw = splitmix64(draw);
        let immunodeficiency = if unit_f64(draw) >= self.startup_immunodeficiency_probability {
            0
        } else {
            draw = splitmix64(draw);
            if unit_f64(draw) < self.chronic_probability(age_days_at_anchor) {
                2
            } else {
                1
            }
        };

        DemographicPerson {
            age_days_at_anchor,
            region_living: band.region,
            male,
            perceived_penicillin_allergy,
            hospitalized,
            immunodeficiency,
        }
    }

    #[inline]
    fn chronic_probability(&self, age_days: i32) -> f64 {
        let age_days = age_days.max(0);
        let bucket = if age_days <= 365 {
            0
        } else if age_days <= 6_570 {
            1
        } else if age_days <= 23_725 {
            2
        } else {
            3
        };
        self.chronic_probability_by_age[bucket].clamp(0.0, 1.0)
    }
}

fn census_region_index(region: u8) -> usize {
    match region {
        value if value == Region::Asia as u8 => 0,
        value if value == Region::Africa as u8 => 1,
        value if value == Region::Europe as u8 => 2,
        value if value == Region::NorthAmerica as u8 => 3,
        value if value == Region::SouthAmerica as u8 => 4,
        value if value == Region::Oceania as u8 => 5,
        value => panic!("unsupported current-demography census region code {value}"),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct BirthEvent {
    due_day: u32,
    person: u32,
}

pub(crate) struct BirthCalendar {
    events: Vec<BirthEvent>,
    cursor: usize,
    initialized: bool,
}

impl BirthCalendar {
    pub(crate) fn new() -> Self {
        Self {
            events: Vec::new(),
            cursor: 0,
            initialized: false,
        }
    }

    pub(crate) fn initialize(&mut self, first_day: u64, ages_at_anchor: &[i32]) {
        if self.initialized {
            return;
        }
        self.initialized = true;
        let first_day = simulation_day(first_day);
        self.events.reserve(
            ages_at_anchor
                .iter()
                .filter(|&&age_days| age_days < 0)
                .count(),
        );
        for (person, &age_days) in ages_at_anchor.iter().enumerate() {
            if age_days >= 0 {
                continue;
            }
            let days_until_birth = age_days.unsigned_abs().saturating_sub(1);
            let due_day = first_day
                .checked_add(days_until_birth)
                .expect("v3 birth day overflow");
            self.events.push(BirthEvent {
                due_day,
                person: person.try_into().expect("v3 birth person exceeds u32"),
            });
        }
        self.events.sort_unstable();
    }

    pub(crate) fn progress(&mut self, day: u64, births: &mut Vec<u32>) -> u64 {
        births.clear();
        let day = simulation_day(day);
        while self.cursor < self.events.len() && self.events[self.cursor].due_day <= day {
            births.push(self.events[self.cursor].person);
            self.cursor += 1;
        }
        births.len() as u64
    }

    pub(crate) fn assert_pristine(&self) {
        assert!(!self.initialized);
        assert_eq!(self.cursor, 0);
        assert!(self.events.is_empty());
    }

    #[cfg(any(test, debug_assertions))]
    pub(crate) fn assert_invariants(&self, alive: &[u8]) {
        assert!(self.events.windows(2).all(|pair| pair[0] <= pair[1]));
        for event in &self.events[self.cursor..] {
            assert_eq!(alive[event.person as usize], 0);
        }
    }
}

#[inline(always)]
pub(crate) fn age_at_delta(age_days_at_anchor: i32, age_delta: u32) -> u32 {
    let age = i64::from(age_days_at_anchor) + i64::from(age_delta);
    age.clamp(0, i64::from(u32::MAX)) as u32
}

fn demographic_parameter_key(region: &str, age_min: i32, age_max: i32) -> String {
    if age_min < 0 && age_max < 0 {
        format!(
            "demo_{region}_age_neg{}_neg{}",
            age_min.unsigned_abs(),
            age_max.unsigned_abs()
        )
    } else if age_min < 0 {
        format!("demo_{region}_age_neg{}_0", age_min.unsigned_abs())
    } else {
        format!("demo_{region}_age_{age_min}_{age_max}")
    }
}

#[inline]
fn simulation_day(day: u64) -> u32 {
    day.try_into().expect("v3 demographic day exceeds u32")
}

#[inline]
fn unit_f64(value: u64) -> f64 {
    ((value >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn demographic_program_compiles_every_current_band() {
        let program = DemographyProgram::from_current_parameters();
        assert_eq!(
            program.bands.len(),
            DEMOGRAPHIC_REGIONS.len() * INITIALIZATION_CENSUS_AGE_BANDS.len()
        );
        let mut previous = 0.0;
        for band in &program.bands {
            assert!(band.cumulative_probability >= previous);
            assert!(band.age_min < band.age_max);
            previous = band.cumulative_probability;
        }
        assert_eq!(previous.to_bits(), program.total_probability.to_bits());
    }

    #[test]
    fn demographic_program_uses_every_configured_zero_ending_weight() {
        let store = parameter_store();
        let program = DemographyProgram::from_store(store);
        for (region_index, &(_, region_name)) in DEMOGRAPHIC_REGIONS.iter().enumerate() {
            let source_key = format!("demo_{region_name}_age_neg4000_0");
            assert!(store.required_numeric(&source_key) > 0.0);

            let lookup_key = demographic_parameter_key(region_name, -4_000, 0);
            assert_eq!(lookup_key, source_key);

            let band_index = region_index * INITIALIZATION_CENSUS_AGE_BANDS.len() + 9;
            let previous = program.bands[band_index - 1].cumulative_probability;
            let expected = previous + store.required_numeric(&source_key);
            assert_eq!(
                program.bands[band_index].cumulative_probability.to_bits(),
                expected.to_bits()
            );
        }
    }

    #[test]
    fn demographic_program_matches_all_configured_raw_weights() {
        let store = parameter_store();
        let program = DemographyProgram::from_store(store);
        let mut previous = 0.0;
        let mut index = 0usize;
        for &(_, region_name) in &DEMOGRAPHIC_REGIONS {
            for &(age_min, age_max) in &INITIALIZATION_CENSUS_AGE_BANDS {
                let key = if age_min < 0 && age_max < 0 {
                    format!(
                        "demo_{region_name}_age_neg{}_neg{}",
                        age_min.unsigned_abs(),
                        age_max.unsigned_abs()
                    )
                } else if age_min < 0 && age_max == 0 {
                    format!("demo_{region_name}_age_neg{}_0", age_min.unsigned_abs())
                } else {
                    format!("demo_{region_name}_age_{age_min}_{age_max}")
                };
                let expected = previous + store.required_numeric(&key).max(0.0);
                assert_eq!(
                    program.bands[index].cumulative_probability.to_bits(),
                    expected.to_bits(),
                    "configured demographic weight mismatch for {key}"
                );
                previous = expected;
                index += 1;
            }
        }
        assert_eq!(index, 108);
        assert_eq!(program.total_probability.to_bits(), previous.to_bits());
    }

    #[test]
    fn demographic_samples_stay_inside_the_configured_support() {
        let program = DemographyProgram::from_current_parameters();
        let mut unborn = 0usize;
        let mut living = 0usize;
        for person in 0..100_000 {
            let sample = program.sample(person, 0xB17B_2026_0711);
            assert!((-40_000..32_000).contains(&sample.age_days_at_anchor));
            assert!((sample.region_living as usize) < 6);
            if sample.age_days_at_anchor < 0 {
                unborn += 1;
            } else {
                living += 1;
            }
        }
        assert!(unborn > 0);
        assert!(living > 0);
    }

    #[test]
    fn current_demography_census_observation_is_internally_complete() {
        let population = 100_000usize;
        let seed = 0xB17B_2026_0711;
        let program = DemographyProgram::from_current_parameters();
        let mut census = CurrentDemographyInitializationCensus::empty(population, seed);
        for person in 0..population {
            let sample = program.sample(person, seed);
            census.observe_person(
                sample.age_days_at_anchor,
                sample.region_living,
                sample.male,
                sample.perceived_penicillin_allergy,
                sample.hospitalized,
                sample.immunodeficiency,
            );
        }
        census.assert_complete();
        assert!(census.alive > 0);
        assert!(census.unborn > 0);
    }

    #[test]
    fn initialization_census_immunodeficiency_age_boundaries_are_half_open() {
        for (age, expected_band) in [
            (-40_000, 0),
            (365, 0),
            (366, 1),
            (6_570, 1),
            (6_571, 2),
            (23_725, 2),
            (23_726, 3),
            (31_999, 3),
        ] {
            assert_eq!(
                initialization_census_immunodeficiency_age_band(age),
                expected_band
            );
        }
    }

    #[test]
    fn birth_calendar_activates_negative_ages_on_exact_days() {
        let ages = vec![-1, -5, 0, -2, 20];
        let mut alive = vec![0, 0, 1, 0, 1];
        let mut calendar = BirthCalendar::new();
        calendar.initialize(1_000, &ages);
        let mut births = Vec::new();

        assert_eq!(calendar.progress(1_000, &mut births), 1);
        assert_eq!(births, vec![0]);
        alive[0] = 1;
        assert_eq!(calendar.progress(1_001, &mut births), 1);
        assert_eq!(births, vec![3]);
        alive[3] = 1;
        assert_eq!(calendar.progress(1_003, &mut births), 0);
        assert_eq!(calendar.progress(1_004, &mut births), 1);
        assert_eq!(births, vec![1]);
        alive[1] = 1;
        calendar.assert_invariants(&alive);
    }

    #[test]
    fn signed_anchor_age_matches_pre_rule_increment() {
        assert_eq!(age_at_delta(-1, 1), 0);
        assert_eq!(age_at_delta(364, 1), 365);
        assert_eq!(age_at_delta(-5, 4), 0);
        assert_eq!(age_at_delta(-5, 5), 0);
        assert_eq!(age_at_delta(-5, 6), 1);
    }
}
