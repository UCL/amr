#[cfg(test)]
use crate::config::parameter_store;
use crate::config::{ParameterStore, RegionParameters};
use crate::engine_v3::demography::age_at_delta;
use crate::engine_v3::rng::splitmix64;
use crate::simulation::population::Region;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

pub(crate) const IMMUNODEFICIENCY_NONE: u8 = 0;
pub(crate) const IMMUNODEFICIENCY_TEMPORARY: u8 = 1;
pub(crate) const IMMUNODEFICIENCY_CHRONIC: u8 = 2;

const REGION_COUNT: usize = RegionParameters::REGION_COUNT;
const NO_DAY: u32 = u32::MAX;
const NO_POSITION: u32 = u32::MAX;
const VISIT_LENGTH_DAYS: u32 = 30;
const HOST_CONTEXT_AGE_THRESHOLDS: [u32; 5] = [365, 5 * 365, 18 * 365, 50 * 365, 70 * 365];
// One shared per-person age calendar serves both host-science refreshes and
// the Full-output age bins. The former requires 1/5/18/50/70 years; the
// latter adds exact 6/15/80-year boundaries. Keeping the sorted union here
// avoids a second population-wide scheduler.
const HOST_AGE_THRESHOLDS: [u32; 8] = [
    365,
    5 * 365,
    6 * 365,
    15 * 365,
    18 * 365,
    50 * 365,
    70 * 365,
    80 * 365,
];

const REGION_ORDER: [Region; REGION_COUNT] = [
    Region::NorthAmerica,
    Region::SouthAmerica,
    Region::Africa,
    Region::Asia,
    Region::Europe,
    Region::Oceania,
    Region::Home,
];

const HIGH_INCOME_DESTINATIONS: [(u8, f64); 6] = [
    (Region::Europe as u8, 0.35),
    (Region::Asia as u8, 0.25),
    (Region::NorthAmerica as u8, 0.15),
    (Region::Oceania as u8, 0.10),
    (Region::SouthAmerica as u8, 0.10),
    (Region::Africa as u8, 0.05),
];
const ASIA_DESTINATIONS: [(u8, f64); 6] = [
    (Region::Asia as u8, 0.40),
    (Region::Europe as u8, 0.20),
    (Region::NorthAmerica as u8, 0.15),
    (Region::Oceania as u8, 0.10),
    (Region::Africa as u8, 0.08),
    (Region::SouthAmerica as u8, 0.07),
];
const SOUTH_AMERICA_DESTINATIONS: [(u8, f64); 6] = [
    (Region::SouthAmerica as u8, 0.40),
    (Region::NorthAmerica as u8, 0.25),
    (Region::Europe as u8, 0.15),
    (Region::Asia as u8, 0.10),
    (Region::Africa as u8, 0.05),
    (Region::Oceania as u8, 0.05),
];
const AFRICA_DESTINATIONS: [(u8, f64); 6] = [
    (Region::Africa as u8, 0.50),
    (Region::Europe as u8, 0.20),
    (Region::Asia as u8, 0.15),
    (Region::NorthAmerica as u8, 0.08),
    (Region::SouthAmerica as u8, 0.04),
    (Region::Oceania as u8, 0.03),
];
const HOME_DESTINATIONS: [(u8, f64); 6] = [
    (Region::Asia as u8, 0.167),
    (Region::Africa as u8, 0.167),
    (Region::Europe as u8, 0.166),
    (Region::NorthAmerica as u8, 0.167),
    (Region::SouthAmerica as u8, 0.166),
    (Region::Oceania as u8, 0.167),
];

pub(crate) struct LifecycleProgram {
    temporary_onset_rate: f64,
    temporary_recovery_rate: f64,
    chronic_onset_rate: f64,
    chronic_recovery_rate: f64,
    chronic_probability_by_age: [f64; 4],
    travel_probability: f64,
    travel_multiplier_by_region: [f64; REGION_COUNT],
}

impl LifecycleProgram {
    pub(crate) fn compiled_identity(
        &self,
    ) -> crate::engine_v3::compiled_identity::CompiledProgramArtifact {
        let mut identity = crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        identity.f64(
            "immunodeficiency.temporary_onset_rate",
            self.temporary_onset_rate,
        );
        identity.f64(
            "immunodeficiency.temporary_recovery_rate",
            self.temporary_recovery_rate,
        );
        identity.f64(
            "immunodeficiency.chronic_onset_rate",
            self.chronic_onset_rate,
        );
        identity.f64(
            "immunodeficiency.chronic_recovery_rate",
            self.chronic_recovery_rate,
        );
        identity.f64_slice(
            "immunodeficiency.chronic_probability[age_bucket]",
            &self.chronic_probability_by_age,
        );
        identity.f64("travel.probability_per_day", self.travel_probability);
        identity.f64_slice(
            "travel.region_multiplier[region]",
            &self.travel_multiplier_by_region,
        );
        identity.finish("person_lifecycle")
    }

    #[cfg(test)]
    pub(crate) fn from_default_store() -> Self {
        Self::from_store(parameter_store())
    }

    pub(crate) fn from_store(store: &ParameterStore) -> Self {
        Self {
            temporary_onset_rate: store.immunodeficiency.temporary_onset_rate(),
            temporary_recovery_rate: store.immunodeficiency.temporary_recovery_rate(),
            chronic_onset_rate: store.immunodeficiency.chronic_onset_rate(),
            chronic_recovery_rate: store.immunodeficiency.chronic_recovery_rate(),
            chronic_probability_by_age: [
                store.immunodeficiency.chronic_probability(0),
                store.immunodeficiency.chronic_probability(366),
                store.immunodeficiency.chronic_probability(6_571),
                store.immunodeficiency.chronic_probability(23_726),
            ],
            travel_probability: store.globals.travel_probability_per_day,
            travel_multiplier_by_region: REGION_ORDER
                .map(|region| store.region.travel_multiplier(region)),
        }
    }

    #[inline]
    pub(crate) fn immunodeficiency_transition_rate(&self, state: u8) -> f64 {
        match state {
            IMMUNODEFICIENCY_NONE => self.temporary_onset_rate + self.chronic_onset_rate,
            IMMUNODEFICIENCY_TEMPORARY => self.temporary_recovery_rate,
            IMMUNODEFICIENCY_CHRONIC => self.chronic_recovery_rate,
            _ => 0.0,
        }
        .clamp(0.0, 1.0)
    }

    #[inline]
    pub(crate) fn chronic_probability(&self, age_days: u32) -> f64 {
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

    #[inline]
    pub(crate) fn travel_probability(&self, living_region: usize) -> f64 {
        (self.travel_probability
            * self.travel_multiplier_by_region[living_region.min(REGION_COUNT - 1)])
        .clamp(0.0, 1.0)
    }

    pub(crate) fn choose_destination(&self, living_region: usize, draw: u64) -> u8 {
        let living_region = living_region.min(REGION_COUNT - 1) as u8;
        let destinations = raw_destinations(living_region);
        let total = destinations
            .iter()
            .filter(|(destination, _)| *destination != living_region)
            .map(|(_, weight)| *weight)
            .sum::<f64>();
        if total <= 0.0 {
            return living_region;
        }
        let mut remaining = unit_f64(draw) * total;
        let mut fallback = living_region;
        for &(destination, weight) in destinations {
            if destination == living_region {
                continue;
            }
            fallback = destination;
            if remaining < weight {
                return destination;
            }
            remaining -= weight;
        }
        fallback
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct ImmunodeficiencyProgressReport {
    pub transitions: u64,
    pub onsets: u64,
    pub recoveries: u64,
}

pub(crate) struct ImmunodeficiencyScheduler {
    global_start: usize,
    due_day_by_person: Vec<u32>,
    due: BinaryHeap<Reverse<(u32, u32)>>,
    initialized: bool,
}

pub(crate) struct AgeTransitionScheduler {
    due_day_by_person: Vec<u32>,
    next_threshold_by_person: Vec<u8>,
    due: BinaryHeap<Reverse<(u32, u32)>>,
    first_day: Option<u32>,
}

impl AgeTransitionScheduler {
    pub(crate) fn new(people: usize) -> Self {
        Self {
            due_day_by_person: vec![NO_DAY; people],
            next_threshold_by_person: vec![HOST_AGE_THRESHOLDS.len() as u8; people],
            due: BinaryHeap::new(),
            first_day: None,
        }
    }

    pub(crate) fn initialize(&mut self, first_day: u64, age_days_at_anchor: &[i32], alive: &[u8]) {
        if self.first_day.is_some() {
            return;
        }
        let first_day = simulation_day(first_day);
        self.first_day = Some(first_day);
        let mut events = Vec::new();
        for person in 0..age_days_at_anchor.len() {
            if alive[person] == 0 {
                continue;
            }
            let age = age_days_at_anchor[person].max(0) as u32;
            let threshold = HOST_AGE_THRESHOLDS.partition_point(|&boundary| boundary <= age);
            self.next_threshold_by_person[person] = threshold as u8;
            if threshold == HOST_AGE_THRESHOLDS.len() {
                continue;
            }
            let due = first_day
                .saturating_add(HOST_AGE_THRESHOLDS[threshold] - age)
                .saturating_sub(1);
            self.due_day_by_person[person] = due;
            events.push(Reverse((due, person as u32)));
        }
        self.due = BinaryHeap::from(events);
    }

    pub(crate) fn progress(
        &mut self,
        day: u64,
        alive: &[u8],
        changed: &mut Vec<u32>,
        mut threshold_crossed: impl FnMut(usize, u32),
    ) -> u64 {
        changed.clear();
        let day = simulation_day(day);
        while let Some(Reverse((due, person_u32))) = self.due.peek().copied() {
            if due > day {
                break;
            }
            self.due.pop();
            let person = person_u32 as usize;
            if self.due_day_by_person[person] != due || alive[person] == 0 {
                continue;
            }
            let crossed = self.next_threshold_by_person[person] as usize;
            debug_assert!(crossed < HOST_AGE_THRESHOLDS.len());
            let threshold = HOST_AGE_THRESHOLDS[crossed];
            threshold_crossed(person, threshold);
            if HOST_CONTEXT_AGE_THRESHOLDS
                .binary_search(&threshold)
                .is_ok()
            {
                changed.push(person_u32);
            }
            let next = crossed + 1;
            self.next_threshold_by_person[person] = next as u8;
            self.due_day_by_person[person] = NO_DAY;
            if next < HOST_AGE_THRESHOLDS.len() {
                let span = HOST_AGE_THRESHOLDS[next] - HOST_AGE_THRESHOLDS[next - 1];
                let next_due = due.saturating_add(span);
                self.due_day_by_person[person] = next_due;
                self.due.push(Reverse((next_due, person_u32)));
            }
        }
        changed.len() as u64
    }

    pub(crate) fn remove_person(&mut self, person: usize) {
        self.due_day_by_person[person] = NO_DAY;
    }

    pub(crate) fn activate_newborn(&mut self, person: usize, birth_day: u64) {
        if self.first_day.is_none() {
            return;
        }
        self.next_threshold_by_person[person] = 0;
        let due = simulation_day(birth_day).saturating_add(HOST_AGE_THRESHOLDS[0]);
        self.due_day_by_person[person] = due;
        self.due.push(Reverse((due, person as u32)));
    }

    pub(crate) fn assert_pristine(&self) {
        assert!(self.first_day.is_none());
        assert!(self.due.is_empty());
        assert!(self.due_day_by_person.iter().all(|&day| day == NO_DAY));
        assert!(self
            .next_threshold_by_person
            .iter()
            .all(|&threshold| threshold == HOST_AGE_THRESHOLDS.len() as u8));
    }

    #[cfg(test)]
    pub(crate) fn resident_bytes_by_component(&self) -> [usize; 3] {
        [
            self.due_day_by_person.capacity() * std::mem::size_of::<u32>(),
            self.next_threshold_by_person.capacity() * std::mem::size_of::<u8>(),
            self.due.capacity() * std::mem::size_of::<Reverse<(u32, u32)>>(),
        ]
    }

    #[cfg(test)]
    pub(crate) fn scheduled_events_for_test(&self) -> usize {
        self.due.len()
    }

    #[cfg(any(test, debug_assertions))]
    pub(crate) fn assert_invariants(&self, alive: &[u8]) {
        for (person, &due) in self.due_day_by_person.iter().enumerate() {
            if alive[person] == 0 {
                assert_eq!(due, NO_DAY);
            }
        }
    }
}

impl ImmunodeficiencyScheduler {
    pub(crate) fn new(global_start: usize, people: usize) -> Self {
        Self {
            global_start,
            due_day_by_person: vec![NO_DAY; people],
            due: BinaryHeap::new(),
            initialized: false,
        }
    }

    pub(crate) fn initialize(
        &mut self,
        first_day: u64,
        seed: u64,
        states: &[u8],
        alive: &[u8],
        program: &LifecycleProgram,
    ) {
        if self.initialized {
            return;
        }
        self.initialized = true;
        let first_day = simulation_day(first_day);
        let mut events = Vec::with_capacity(states.len());
        for person in 0..states.len() {
            if alive[person] == 0 {
                continue;
            }
            if let Some(due) = self.sample_due_day(person, states[person], first_day, seed, program)
            {
                self.due_day_by_person[person] = due;
                events.push(Reverse((due, person as u32)));
            }
        }
        self.due = BinaryHeap::from(events);
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn progress(
        &mut self,
        day: u64,
        seed: u64,
        states: &mut [u8],
        alive: &[u8],
        age_days_at_anchor: &[i32],
        age_delta: u32,
        program: &LifecycleProgram,
        changed_people: &mut Vec<u32>,
    ) -> ImmunodeficiencyProgressReport {
        changed_people.clear();
        let day = simulation_day(day);
        let mut report = ImmunodeficiencyProgressReport::default();
        while let Some(Reverse((due, person_u32))) = self.due.peek().copied() {
            if due > day {
                break;
            }
            self.due.pop();
            let person = person_u32 as usize;
            if self.due_day_by_person[person] != due || alive[person] == 0 {
                continue;
            }
            let old = states[person];
            let next = if old == IMMUNODEFICIENCY_NONE {
                let age = age_at_delta(age_days_at_anchor[person], age_delta);
                let draw = splitmix64(
                    seed ^ day as u64
                        ^ ((self.global_start + person) as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                        ^ 0xA409_3822_299F_31D0,
                );
                if unit_f64(draw) < program.chronic_probability(age) {
                    IMMUNODEFICIENCY_CHRONIC
                } else {
                    IMMUNODEFICIENCY_TEMPORARY
                }
            } else {
                IMMUNODEFICIENCY_NONE
            };
            states[person] = next;
            changed_people.push(person_u32);
            report.transitions += 1;
            if old == IMMUNODEFICIENCY_NONE {
                report.onsets += 1;
            } else {
                report.recoveries += 1;
            }
            self.due_day_by_person[person] = NO_DAY;
            let first_trial_day = day.saturating_add(1);
            if let Some(next_due) =
                self.sample_due_day(person, next, first_trial_day, seed, program)
            {
                self.due_day_by_person[person] = next_due;
                self.due.push(Reverse((next_due, person_u32)));
            }
        }
        report
    }

    pub(crate) fn remove_person(&mut self, person: usize) {
        self.due_day_by_person[person] = NO_DAY;
    }

    pub(crate) fn activate_person(
        &mut self,
        person: usize,
        first_trial_day: u64,
        seed: u64,
        state: u8,
        program: &LifecycleProgram,
    ) {
        if !self.initialized {
            return;
        }
        self.due_day_by_person[person] = NO_DAY;
        if let Some(due) = self.sample_due_day(
            person,
            state,
            simulation_day(first_trial_day),
            seed,
            program,
        ) {
            self.due_day_by_person[person] = due;
            self.due.push(Reverse((due, person as u32)));
        }
    }

    fn sample_due_day(
        &self,
        person: usize,
        state: u8,
        first_trial_day: u32,
        seed: u64,
        program: &LifecycleProgram,
    ) -> Option<u32> {
        let probability = program.immunodeficiency_transition_rate(state);
        if probability <= 0.0 {
            return None;
        }
        let draw = splitmix64(
            seed ^ (first_trial_day as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ ((self.global_start + person) as u64).wrapping_mul(0xA076_1D64_78BD_642F)
                ^ (state as u64).rotate_left(47)
                ^ 0x082E_FA98_EC4E_6C89,
        );
        let failures = geometric_failures(draw, probability).min(u32::MAX as usize) as u32;
        Some(first_trial_day.saturating_add(failures))
    }

    pub(crate) fn assert_pristine(&self) {
        assert!(!self.initialized);
        assert!(self.due.is_empty());
        assert!(self.due_day_by_person.iter().all(|&day| day == NO_DAY));
    }

    #[cfg(any(test, debug_assertions))]
    pub(crate) fn assert_invariants(&self, alive: &[u8]) {
        for (person, &due) in self.due_day_by_person.iter().enumerate() {
            if alive[person] == 0 {
                assert_eq!(due, NO_DAY);
            }
        }
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct TravelProgressReport {
    pub groups_visited: u64,
    pub departure_candidates: u64,
    pub departures: u64,
    pub returns: u64,
}

pub(crate) struct TravelPopulation {
    global_start: usize,
    living_region: Vec<u8>,
    current_region: Vec<u8>,
    active: Vec<u8>,
    hospitalized: Vec<u8>,
    home_group_position: Vec<u32>,
    home_groups: [Vec<u32>; REGION_COUNT],
    return_due_day: Vec<u32>,
    return_due: BinaryHeap<Reverse<(u32, u32)>>,
    initial_days_visiting: Vec<u32>,
    initialized: bool,
}

impl TravelPopulation {
    pub(crate) fn new(
        global_start: usize,
        living_region: Vec<u8>,
        current_region: Vec<u8>,
        days_visiting: Vec<u32>,
        alive: &[u8],
        hospitalized: &[bool],
    ) -> Self {
        assert_eq!(living_region.len(), current_region.len());
        assert_eq!(living_region.len(), days_visiting.len());
        assert_eq!(living_region.len(), alive.len());
        assert_eq!(living_region.len(), hospitalized.len());
        let people = living_region.len();
        let mut population = Self {
            global_start,
            living_region,
            current_region,
            active: alive.to_vec(),
            hospitalized: hospitalized.iter().map(|&value| u8::from(value)).collect(),
            home_group_position: vec![NO_POSITION; people],
            home_groups: std::array::from_fn(|_| Vec::new()),
            return_due_day: vec![NO_DAY; people],
            return_due: BinaryHeap::new(),
            initial_days_visiting: days_visiting,
            initialized: false,
        };
        for person in 0..people {
            if population.eligible_for_departure(person) {
                population.add_to_home_group(person);
            }
        }
        population
    }

    pub(crate) fn initialize(&mut self, first_day: u64) {
        if self.initialized {
            return;
        }
        self.initialized = true;
        let first_day = simulation_day(first_day);
        let mut events = Vec::new();
        for person in 0..self.active.len() {
            if self.active[person] == 0 || self.current_region[person] == self.living_region[person]
            {
                continue;
            }
            let elapsed = self.initial_days_visiting[person].min(VISIT_LENGTH_DAYS - 1);
            let due = first_day.saturating_add(VISIT_LENGTH_DAYS - elapsed - 1);
            self.return_due_day[person] = due;
            events.push(Reverse((due, person as u32)));
        }
        self.initial_days_visiting.clear();
        self.return_due = BinaryHeap::from(events);
    }

    pub(crate) fn progress(
        &mut self,
        day: u64,
        seed: u64,
        program: &LifecycleProgram,
        changed_people: &mut Vec<u32>,
        mut region_changed: impl FnMut(usize, u8, u8),
    ) -> TravelProgressReport {
        changed_people.clear();
        let day = simulation_day(day);
        let mut report = TravelProgressReport::default();
        for region in 0..REGION_COUNT {
            let probability = program.travel_probability(region);
            let members = &self.home_groups[region];
            if members.is_empty() || probability <= 0.0 {
                continue;
            }
            report.groups_visited += 1;
            let mut draw = splitmix64(
                seed ^ (day as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ (self.global_start as u64).rotate_left(23)
                    ^ (region as u64).wrapping_mul(0x94D0_49BB_1331_11EB),
            );
            let mut position = geometric_failures(draw, probability);
            while position < members.len() {
                changed_people.push(members[position]);
                draw = splitmix64(draw);
                position = position
                    .saturating_add(1)
                    .saturating_add(geometric_failures(draw, probability));
            }
        }
        report.departure_candidates = changed_people.len() as u64;
        for index in 0..changed_people.len() {
            let person = changed_people[index] as usize;
            if !self.eligible_for_departure(person) {
                continue;
            }
            let destination_draw = splitmix64(
                seed ^ (day as u64).wrapping_mul(0xA24B_AED4_963E_E407)
                    ^ ((self.global_start + person) as u64).wrapping_mul(0x9FB2_1C65_1E98_DF25)
                    ^ 0xC13F_A9A9_02A6_328F,
            );
            let destination =
                program.choose_destination(self.living_region[person] as usize, destination_draw);
            if destination == self.living_region[person] {
                continue;
            }
            self.remove_from_home_group(person);
            let previous_region = self.current_region[person];
            debug_assert_eq!(previous_region, self.living_region[person]);
            region_changed(person, previous_region, destination);
            self.current_region[person] = destination;
            let due = day.saturating_add(VISIT_LENGTH_DAYS - 1);
            self.return_due_day[person] = due;
            self.return_due.push(Reverse((due, person as u32)));
            report.departures += 1;
        }

        let departure_count = changed_people.len();
        while let Some(Reverse((due, person_u32))) = self.return_due.peek().copied() {
            if due > day {
                break;
            }
            self.return_due.pop();
            let person = person_u32 as usize;
            if self.active[person] == 0 || self.return_due_day[person] != due {
                continue;
            }
            self.return_due_day[person] = NO_DAY;
            let previous_region = self.current_region[person];
            let current_region = self.living_region[person];
            region_changed(person, previous_region, current_region);
            self.current_region[person] = current_region;
            if self.eligible_for_departure(person) {
                self.add_to_home_group(person);
            }
            changed_people.push(person_u32);
            report.returns += 1;
        }
        debug_assert_eq!(
            changed_people.len(),
            departure_count + report.returns as usize
        );
        report
    }

    #[inline]
    pub(crate) fn current_region(&self, person: usize) -> u8 {
        self.current_region[person]
    }

    pub(crate) fn update_hospitalized(&mut self, person: usize, hospitalized: bool) {
        let hospitalized = u8::from(hospitalized);
        if self.hospitalized[person] == hospitalized {
            return;
        }
        if self.home_group_position[person] != NO_POSITION {
            self.remove_from_home_group(person);
        }
        self.hospitalized[person] = hospitalized;
        if self.eligible_for_departure(person) {
            self.add_to_home_group(person);
        }
    }

    pub(crate) fn remove_person(&mut self, person: usize) {
        if self.active[person] == 0 {
            return;
        }
        if self.home_group_position[person] != NO_POSITION {
            self.remove_from_home_group(person);
        }
        self.active[person] = 0;
        self.return_due_day[person] = NO_DAY;
    }

    pub(crate) fn activate_person(&mut self, person: usize, hospitalized: bool) {
        debug_assert_eq!(self.active[person], 0);
        self.active[person] = 1;
        self.hospitalized[person] = u8::from(hospitalized);
        self.current_region[person] = self.living_region[person];
        self.return_due_day[person] = NO_DAY;
        if self.eligible_for_departure(person) {
            self.add_to_home_group(person);
        }
    }

    pub(crate) fn assert_pristine_current_demography(&self) {
        assert!(!self.initialized);
        assert_eq!(self.initial_days_visiting.len(), self.active.len());
        assert!(self.initial_days_visiting.iter().all(|&days| days == 0));
        assert_eq!(self.current_region, self.living_region);
        assert!(self.return_due_day.iter().all(|&day| day == NO_DAY));
        assert!(self.return_due.is_empty());
        self.assert_invariants();
    }

    fn eligible_for_departure(&self, person: usize) -> bool {
        self.active[person] != 0
            && self.hospitalized[person] == 0
            && self.current_region[person] == self.living_region[person]
    }

    fn add_to_home_group(&mut self, person: usize) {
        debug_assert_eq!(self.home_group_position[person], NO_POSITION);
        let region = self.living_region[person].min((REGION_COUNT - 1) as u8) as usize;
        self.home_group_position[person] = self.home_groups[region]
            .len()
            .try_into()
            .expect("v3 travel home group exceeds u32");
        self.home_groups[region].push(person as u32);
    }

    fn remove_from_home_group(&mut self, person: usize) {
        let region = self.living_region[person].min((REGION_COUNT - 1) as u8) as usize;
        let position = self.home_group_position[person] as usize;
        self.home_groups[region].swap_remove(position);
        self.home_group_position[person] = NO_POSITION;
        if position < self.home_groups[region].len() {
            let moved = self.home_groups[region][position] as usize;
            self.home_group_position[moved] = position as u32;
        }
    }

    pub(crate) fn assert_invariants(&self) {
        let mut seen = vec![0u8; self.active.len()];
        for (region, members) in self.home_groups.iter().enumerate() {
            for (position, &person_u32) in members.iter().enumerate() {
                let person = person_u32 as usize;
                assert!(self.eligible_for_departure(person));
                assert_eq!(self.living_region[person] as usize, region);
                assert_eq!(self.home_group_position[person] as usize, position);
                assert_eq!(seen[person], 0);
                seen[person] = 1;
            }
        }
        for (person, &active) in self.active.iter().enumerate() {
            assert_eq!(
                seen[person],
                u8::from(active != 0 && self.eligible_for_departure(person))
            );
            if active == 0 {
                assert_eq!(self.return_due_day[person], NO_DAY);
            }
        }
    }
}

fn raw_destinations(region: u8) -> &'static [(u8, f64); 6] {
    match region as usize {
        x if x == Region::NorthAmerica as usize
            || x == Region::Europe as usize
            || x == Region::Oceania as usize =>
        {
            &HIGH_INCOME_DESTINATIONS
        }
        x if x == Region::Asia as usize => &ASIA_DESTINATIONS,
        x if x == Region::SouthAmerica as usize => &SOUTH_AMERICA_DESTINATIONS,
        x if x == Region::Africa as usize => &AFRICA_DESTINATIONS,
        _ => &HOME_DESTINATIONS,
    }
}

#[inline]
fn simulation_day(day: u64) -> u32 {
    day.min(u32::MAX as u64) as u32
}

#[inline]
fn unit_f64(draw: u64) -> f64 {
    ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

#[inline]
fn open_unit_f64(draw: u64) -> f64 {
    (((draw >> 11) + 1) as f64) * (1.0 / (((1u64 << 53) + 1) as f64))
}

#[inline]
fn geometric_failures(draw: u64, probability: f64) -> usize {
    if probability <= 0.0 {
        return usize::MAX;
    }
    if probability >= 1.0 {
        return 0;
    }
    (open_unit_f64(draw).ln() / (-probability).ln_1p())
        .floor()
        .max(0.0)
        .min(usize::MAX as f64) as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn immunodeficiency_scheduler_preserves_one_pending_event_per_live_person() {
        let program = LifecycleProgram::from_default_store();
        let people = 50_000;
        let mut states = (0..people)
            .map(|person| match person % 20 {
                0 => IMMUNODEFICIENCY_TEMPORARY,
                1 => IMMUNODEFICIENCY_CHRONIC,
                _ => IMMUNODEFICIENCY_NONE,
            })
            .collect::<Vec<_>>();
        let alive = vec![1u8; people];
        let ages = (0..people)
            .map(|person| ((person as u32 * 37) % (100 * 365)) as i32)
            .collect::<Vec<_>>();
        let mut scheduler = ImmunodeficiencyScheduler::new(100_000, people);
        scheduler.initialize(25_550, 1234, &states, &alive, &program);
        let mut changed = Vec::new();
        let mut transitions = 0u64;
        for day in 25_550..26_550u64 {
            let report = scheduler.progress(
                day,
                1234,
                &mut states,
                &alive,
                &ages,
                (day - 25_550 + 1) as u32,
                &program,
                &mut changed,
            );
            transitions += report.transitions;
        }
        assert!(transitions > 0);
        scheduler.assert_invariants(&alive);
    }

    #[test]
    fn age_transition_scheduler_fires_on_exact_pre_rule_birthdays() {
        let ages = vec![364, 360, 5 * 365 - 2, 70 * 365, 90 * 365];
        let alive = vec![1u8; ages.len()];
        let mut scheduler = AgeTransitionScheduler::new(ages.len());
        scheduler.initialize(1_000, &ages, &alive);
        let mut changed = Vec::new();
        assert_eq!(
            scheduler.progress(1_000, &alive, &mut changed, |_, _| {}),
            1
        );
        assert_eq!(changed, vec![0]);
        assert_eq!(
            scheduler.progress(1_001, &alive, &mut changed, |_, _| {}),
            1
        );
        assert_eq!(changed, vec![2]);
        assert_eq!(
            scheduler.progress(1_002, &alive, &mut changed, |_, _| {}),
            0
        );
        assert_eq!(
            scheduler.progress(1_003, &alive, &mut changed, |_, _| {}),
            0
        );
        assert_eq!(
            scheduler.progress(1_004, &alive, &mut changed, |_, _| {}),
            1
        );
        assert_eq!(changed, vec![1]);
        scheduler.assert_invariants(&alive);
    }

    #[test]
    fn shared_age_scheduler_covers_output_boundaries_without_another_surface() {
        let boundaries = [6 * 365, 15 * 365, 50 * 365, 80 * 365];
        let mut ages = boundaries
            .into_iter()
            .flat_map(|boundary| [boundary as i32 - 1, boundary as i32])
            .collect::<Vec<_>>();
        let active_people = ages.len();
        ages.resize(active_people + 256, 0);
        let mut alive = vec![1u8; active_people];
        alive.resize(ages.len(), 0);
        let mut scheduler = AgeTransitionScheduler::new(ages.len());
        let before = scheduler.resident_bytes_by_component();
        assert_eq!(before[0], ages.len() * std::mem::size_of::<u32>());
        assert_eq!(before[1], ages.len() * std::mem::size_of::<u8>());
        assert_eq!(before[2], 0);
        scheduler.initialize(2_000, &ages, &alive);
        let after = scheduler.resident_bytes_by_component();
        assert_eq!(after[..2], before[..2]);
        let scheduled_events = scheduler.scheduled_events_for_test();
        let scheduled_people = scheduler
            .due_day_by_person
            .iter()
            .filter(|&&due| due != NO_DAY)
            .count();
        let alive_people = alive.iter().filter(|&&is_alive| is_alive != 0).count();
        assert_eq!(scheduled_events, scheduled_people);
        assert!(scheduled_events <= alive_people);
        let observed_heap_capacity = after[2] / std::mem::size_of::<Reverse<(u32, u32)>>();
        assert!(observed_heap_capacity >= scheduled_events);
        assert!(
            observed_heap_capacity < ages.len(),
            "observed heap capacity {observed_heap_capacity} must follow live events, not all {} slots",
            ages.len()
        );
        let mut changed = Vec::new();
        let mut crossed = Vec::new();
        assert_eq!(
            scheduler.progress(2_000, &alive, &mut changed, |person, threshold| {
                crossed.push((person, threshold));
            }),
            1,
            "only the original 50-year host threshold enters the host-refresh worklist"
        );
        assert_eq!(changed, vec![4]);
        assert_eq!(
            crossed,
            boundaries
                .into_iter()
                .enumerate()
                .map(|(index, threshold)| (index * 2, threshold))
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn travel_population_returns_after_exact_visit_length_without_dense_scan() {
        let mut program = LifecycleProgram::from_default_store();
        program.travel_probability = 1.0;
        program.travel_multiplier_by_region.fill(1.0);
        let people = 700;
        let living = (0..people)
            .map(|person| (person % REGION_COUNT) as u8)
            .collect::<Vec<_>>();
        let current = living.clone();
        let alive = vec![1u8; people];
        let hospitalized = vec![false; people];
        let mut population = TravelPopulation::new(
            10_000,
            living.clone(),
            current,
            vec![0; people],
            &alive,
            &hospitalized,
        );
        population.initialize(1_000);
        let mut changed = Vec::new();
        let mut transitions = Vec::new();
        let first = population.progress(
            1_000,
            99,
            &program,
            &mut changed,
            |person, previous, current| transitions.push((person, previous, current)),
        );
        assert_eq!(first.departures, people as u64);
        assert_eq!(first.returns, 0);
        assert_eq!(transitions.len(), people);
        for &(person, previous, current) in &transitions {
            assert_eq!(previous, living[person]);
            assert_ne!(current, previous);
        }
        for day in 1_001..1_029 {
            transitions.clear();
            let report = population.progress(
                day,
                99,
                &program,
                &mut changed,
                |person, previous, current| transitions.push((person, previous, current)),
            );
            assert_eq!(report.returns, 0);
            assert!(transitions.is_empty());
        }
        transitions.clear();
        let returned = population.progress(
            1_029,
            99,
            &program,
            &mut changed,
            |person, previous, current| transitions.push((person, previous, current)),
        );
        assert_eq!(returned.departures, 0);
        assert_eq!(returned.returns, people as u64);
        assert_eq!(transitions.len(), people);
        for &(person, previous, current) in &transitions {
            assert_ne!(previous, current);
            assert_eq!(current, living[person]);
        }
        for person in 0..people {
            assert_eq!(population.current_region(person), living[person]);
        }
        population.assert_invariants();
    }

    #[test]
    fn travel_hospital_and_death_updates_preserve_group_bijection() {
        let people = 10_000;
        let living = (0..people)
            .map(|person| (person % REGION_COUNT) as u8)
            .collect::<Vec<_>>();
        let alive = vec![1u8; people];
        let hospitalized = (0..people)
            .map(|person| person % 17 == 0)
            .collect::<Vec<_>>();
        let mut population = TravelPopulation::new(
            0,
            living.clone(),
            living,
            vec![0; people],
            &alive,
            &hospitalized,
        );
        for person in (0..people).step_by(31) {
            population.update_hospitalized(person, true);
        }
        for person in (0..people).step_by(43) {
            population.remove_person(person);
        }
        population.assert_invariants();
    }
}
