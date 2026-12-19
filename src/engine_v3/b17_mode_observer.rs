//! Scalar-only observer for comparing B17 counts across output modes.
//!
//! This module observes two existing model surfaces without feeding model
//! state or RNG: the begin-of-day S63 penicillin-G marker-lane stock for
//! active *S. pneumoniae* infections, and the same-day accepted-acquisition
//! B17 serious-marker numerator/marker-eligible denominator. It is compiled
//! only for the explicit diagnostic feature.

#[cfg(any(
    feature = "native-c-kernels",
    feature = "v3-native-full-acquisition-evaluation"
))]
compile_error!(
    "v3-b17-mode-observer is scalar-only and cannot be combined with native-c-kernels or v3-native-full-acquisition-evaluation"
);

use crate::engine_v3::genotype::{current_v1_bounded_resistance, current_v1_resistance_numerator};
use crate::simulation::population::{Region, BACTERIA_LIST, DRUG_SHORT_NAMES, INFECTION_EPS};
use std::fmt;
use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::Arc;

pub(crate) const B17_MODE_OBSERVER_HORIZON_DAYS: usize = 35_040;
pub(crate) const B17_MODE_OBSERVER_WINDOW_DAYS: usize = 21;
pub(crate) const B17_MODE_OBSERVER_REGION_COUNT: usize = 7;
#[cfg(test)]
pub(crate) const B17_MODE_OBSERVER_TERMINAL_DAY: u64 = 35_039;
#[cfg(test)]
pub(crate) const B17_MODE_OBSERVER_TERMINAL_WINDOW_START: u64 = 35_019;
pub(crate) const B17_MODE_OBSERVER_SCHEMA: &str = "amr.v3-b17-mode-observer.v1";

const TARGET_BACTERIA: &str = "streptococcus_pneumoniae";
const TARGET_DRUG: &str = "penicillin_g";
const GLOBAL_AND_REGION_COUNT: usize = B17_MODE_OBSERVER_REGION_COUNT + 1;
const SERIOUS_BIT: u8 = 1 << 0;
const ELIGIBLE_BIT: u8 = 1 << 1;

pub(crate) const B17_MODE_OBSERVER_REGIONS: [&str; B17_MODE_OBSERVER_REGION_COUNT] = [
    "north_america",
    "south_america",
    "africa",
    "asia",
    "europe",
    "oceania",
    "home",
];

const _: () = {
    assert!(Region::NorthAmerica as usize == 0);
    assert!(Region::SouthAmerica as usize == 1);
    assert!(Region::Africa as usize == 2);
    assert!(Region::Asia as usize == 3);
    assert!(Region::Europe as usize == 4);
    assert!(Region::Oceania as usize == 5);
    assert!(Region::Home as usize == 6);
};

pub(crate) const B17_MODE_OBSERVER_TSV_HEADER: &str = concat!(
    "schema_version\tscope\tdiagnostic_enabled\tpopulation\tpasses\tepoch_start\tseed\t",
    "workers\tend_alive_people\tend_unborn_people\tend_deaths_total\tmodel_checksum\t",
    "s63_full_person_days\ts63_positive_day_support\ts63_first_positive_time_step\t",
    "s63_last_zero_time_step\ts63_maximum_count\ts63_maximum_first_time_step\t",
    "s63_terminal_21_person_days\ts63_terminal_21_positive_days\ts63_terminal_count\t",
    "s63_ever_established\ts63_first_qualifying_21_day_window_end_exclusive\t",
    "s63_terminal_mode\tb17_full_serious\tb17_full_marker_eligible\t",
    "b17_terminal_21_serious\tb17_terminal_21_marker_eligible\t",
    "b17_terminal_serious\tb17_terminal_marker_eligible"
);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct B17ModeTargetPair {
    pub bacteria: usize,
    pub drug: usize,
}

pub(crate) fn b17_mode_target_pair(bacteria_count: usize, drug_count: usize) -> B17ModeTargetPair {
    assert_eq!(bacteria_count, BACTERIA_LIST.len());
    assert_eq!(drug_count, DRUG_SHORT_NAMES.len());
    B17ModeTargetPair {
        bacteria: BACTERIA_LIST
            .iter()
            .position(|&name| name == TARGET_BACTERIA)
            .expect("S. pneumoniae must exist in the canonical bacteria list"),
        drug: DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == TARGET_DRUG)
            .expect("penicillin G must exist in the canonical drug list"),
    }
}

/// Exact S63 marker-lane predicate: active record plus a strictly positive
/// stored-u16 numerator. This is intentionally not the B17 EPS predicate.
#[inline]
pub(crate) fn s63_marker_lane_positive(level: f64, raw_resistance: f64) -> bool {
    level > INFECTION_EPS && current_v1_resistance_numerator(raw_resistance) > 0
}

/// Exact B17 serious-marker predicate at an accepted acquisition.
#[inline]
pub(crate) fn b17_serious_marker_positive(raw_resistance: f64) -> bool {
    current_v1_bounded_resistance(raw_resistance) > INFECTION_EPS
}

/// Classifies the marker lane selected by the production testing program.
/// `None` is not marker-eligible and therefore contributes to neither B17
/// count; `Some` contributes once to the denominator and may contribute to
/// the serious numerator.
#[inline]
pub(crate) fn classify_b17_marker_eligible_acquisition(
    raw_marker_resistance: Option<f64>,
) -> Option<bool> {
    raw_marker_resistance.map(b17_serious_marker_positive)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum B17ModeClass {
    Low,
    Trace,
    Established,
    Ambiguous,
}

impl fmt::Display for B17ModeClass {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::Low => "LOW",
            Self::Trace => "TRACE",
            Self::Established => "ESTABLISHED",
            Self::Ambiguous => "AMBIGUOUS",
        })
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct B17ModeSeriesSummary {
    pub(crate) full_horizon_sum: u64,
    pub(crate) positive_days: u64,
    pub(crate) terminal: u64,
    pub(crate) first_positive_day: Option<u64>,
    pub(crate) last_zero_day: Option<u64>,
    pub(crate) max: u64,
    pub(crate) maximum_first_time_step: u64,
    pub(crate) terminal21_sum: u64,
    pub(crate) terminal21_positive_days: u64,
    pub(crate) ever_established: bool,
    pub(crate) first_established_window_end_exclusive: Option<u64>,
}

impl B17ModeSeriesSummary {
    pub(crate) fn mode(&self) -> B17ModeClass {
        if self.terminal21_sum == 0
            && self.terminal21_positive_days == 0
            && self.terminal == 0
            && !self.ever_established
        {
            B17ModeClass::Low
        } else if self.terminal21_sum <= 105 && self.terminal <= 5 && !self.ever_established {
            B17ModeClass::Trace
        } else if self.terminal21_positive_days == B17_MODE_OBSERVER_WINDOW_DAYS as u64
            && self.terminal21_sum >= 1_050
            && self.terminal >= 50
        {
            B17ModeClass::Established
        } else {
            B17ModeClass::Ambiguous
        }
    }
}

#[derive(Default)]
struct SeriesAccumulator {
    summary: B17ModeSeriesSummary,
    next_day: u64,
    ring: [u64; B17_MODE_OBSERVER_WINDOW_DAYS],
    ring_len: usize,
    ring_cursor: usize,
    ring_sum: u64,
    ring_positive_days: u64,
}

impl SeriesAccumulator {
    fn observe(&mut self, day: u64, value: u64) {
        assert_eq!(day, self.next_day, "observer days must be contiguous");
        self.next_day = self.next_day.checked_add(1).expect("day overflow");
        self.summary.full_horizon_sum = self
            .summary
            .full_horizon_sum
            .checked_add(value)
            .expect("observer full-horizon sum overflow");
        self.summary.terminal = value;
        if day == 0 || value > self.summary.max {
            self.summary.max = value;
            self.summary.maximum_first_time_step = day;
        }
        if value == 0 {
            self.summary.last_zero_day = Some(day);
        } else {
            self.summary.positive_days = self
                .summary
                .positive_days
                .checked_add(1)
                .expect("observer positive-day count overflow");
            self.summary.first_positive_day.get_or_insert(day);
        }

        if self.ring_len == B17_MODE_OBSERVER_WINDOW_DAYS {
            let outgoing = self.ring[self.ring_cursor];
            self.ring_sum = self
                .ring_sum
                .checked_sub(outgoing)
                .expect("rolling sum underflow");
            self.ring_positive_days -= u64::from(outgoing != 0);
        } else {
            self.ring_len += 1;
        }
        self.ring[self.ring_cursor] = value;
        self.ring_cursor = (self.ring_cursor + 1) % B17_MODE_OBSERVER_WINDOW_DAYS;
        self.ring_sum = self
            .ring_sum
            .checked_add(value)
            .expect("rolling sum overflow");
        self.ring_positive_days += u64::from(value != 0);

        if self.ring_len == B17_MODE_OBSERVER_WINDOW_DAYS {
            if self.ring_positive_days == B17_MODE_OBSERVER_WINDOW_DAYS as u64
                && self.ring_sum >= 1_050
                && value >= 50
            {
                self.summary.ever_established = true;
                self.summary
                    .first_established_window_end_exclusive
                    .get_or_insert(day + 1);
            }
        }
    }

    fn finish(mut self) -> B17ModeSeriesSummary {
        self.summary.terminal21_sum = self.ring_sum;
        self.summary.terminal21_positive_days = self.ring_positive_days;
        self.summary
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct B17ModeDailyObservation {
    stock_by_region: [u64; B17_MODE_OBSERVER_REGION_COUNT],
    b17_serious_people: u64,
    b17_eligible_people: u64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct B17ModeObserverReport {
    days: usize,
    stock: [B17ModeSeriesSummary; GLOBAL_AND_REGION_COUNT],
    b17_serious: B17ModeSeriesSummary,
    b17_eligible: B17ModeSeriesSummary,
}

impl B17ModeObserverReport {
    fn from_daily(days: Vec<B17ModeDailyObservation>) -> Self {
        let mut stock: [SeriesAccumulator; GLOBAL_AND_REGION_COUNT] =
            std::array::from_fn(|_| SeriesAccumulator::default());
        let mut b17_serious = SeriesAccumulator::default();
        let mut b17_eligible = SeriesAccumulator::default();
        for (day, observation) in days.iter().enumerate() {
            assert!(
                observation.b17_serious_people <= observation.b17_eligible_people,
                "B17 serious numerator cannot exceed marker-eligible denominator"
            );
            let global = observation
                .stock_by_region
                .iter()
                .try_fold(0u64, |sum, &value| sum.checked_add(value))
                .expect("global stock sum overflow");
            stock[0].observe(day as u64, global);
            for (region, &value) in observation.stock_by_region.iter().enumerate() {
                stock[region + 1].observe(day as u64, value);
            }
            b17_serious.observe(day as u64, observation.b17_serious_people);
            b17_eligible.observe(day as u64, observation.b17_eligible_people);
        }
        Self {
            days: days.len(),
            stock: stock.map(SeriesAccumulator::finish),
            b17_serious: b17_serious.finish(),
            b17_eligible: b17_eligible.finish(),
        }
    }

    pub(crate) fn write_tsv<W: Write>(
        &self,
        writer: &mut W,
        identity: B17ModeRunIdentity,
    ) -> io::Result<()> {
        assert_eq!(self.days, B17_MODE_OBSERVER_HORIZON_DAYS);
        identity.assert_valid();
        writeln!(writer, "{B17_MODE_OBSERVER_TSV_HEADER}")?;
        self.write_row(writer, "global", &self.stock[0], Some(identity))?;
        for (region, name) in B17_MODE_OBSERVER_REGIONS.iter().enumerate() {
            self.write_row(writer, name, &self.stock[region + 1], None)?;
        }
        Ok(())
    }

    fn write_row<W: Write>(
        &self,
        writer: &mut W,
        scope: &str,
        stock: &B17ModeSeriesSummary,
        identity: Option<B17ModeRunIdentity>,
    ) -> io::Result<()> {
        let mut cells = vec![B17_MODE_OBSERVER_SCHEMA.to_owned(), scope.to_owned()];
        if let Some(identity) = identity {
            cells.extend([
                "true".to_owned(),
                identity.population.to_string(),
                identity.passes.to_string(),
                identity.epoch_start.to_string(),
                identity.seed.to_string(),
                identity.workers.to_string(),
                identity.end_alive_people.to_string(),
                identity.end_unborn_people.to_string(),
                identity.end_deaths_total.to_string(),
                identity.model_checksum.to_string(),
            ]);
        } else {
            cells.extend(std::iter::repeat_n("NA".to_owned(), 10));
        }
        push_series_cells(&mut cells, stock);
        cells.push(stock.ever_established.to_string());
        cells.push(optional_u64(stock.first_established_window_end_exclusive));
        cells.push(stock.mode().to_string());
        if identity.is_some() {
            cells.extend([
                self.b17_serious.full_horizon_sum.to_string(),
                self.b17_eligible.full_horizon_sum.to_string(),
                self.b17_serious.terminal21_sum.to_string(),
                self.b17_eligible.terminal21_sum.to_string(),
                self.b17_serious.terminal.to_string(),
                self.b17_eligible.terminal.to_string(),
            ]);
        } else {
            cells.extend(std::iter::repeat_n("NA".to_owned(), 6));
        }
        debug_assert_eq!(
            cells.len(),
            B17_MODE_OBSERVER_TSV_HEADER.split('\t').count()
        );
        writeln!(writer, "{}", cells.join("\t"))
    }

    #[cfg(test)]
    pub(crate) fn stock_for_test(&self, scope: usize) -> &B17ModeSeriesSummary {
        &self.stock[scope]
    }

    #[cfg(test)]
    pub(crate) fn b17_serious_for_test(&self) -> &B17ModeSeriesSummary {
        &self.b17_serious
    }

    #[cfg(test)]
    pub(crate) fn b17_eligible_for_test(&self) -> &B17ModeSeriesSummary {
        &self.b17_eligible
    }
}

fn push_series_cells(cells: &mut Vec<String>, summary: &B17ModeSeriesSummary) {
    cells.extend([
        summary.full_horizon_sum.to_string(),
        summary.positive_days.to_string(),
        optional_u64(summary.first_positive_day),
        optional_u64(summary.last_zero_day),
        summary.max.to_string(),
        summary.maximum_first_time_step.to_string(),
        summary.terminal21_sum.to_string(),
        summary.terminal21_positive_days.to_string(),
        summary.terminal.to_string(),
    ]);
}

fn optional_u64(value: Option<u64>) -> String {
    value.map_or_else(|| "NA".to_owned(), |value| value.to_string())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct B17ModeRunIdentity {
    pub(crate) population: usize,
    pub(crate) passes: usize,
    pub(crate) epoch_start: u64,
    pub(crate) seed: u64,
    pub(crate) workers: usize,
    pub(crate) end_alive_people: usize,
    pub(crate) end_unborn_people: usize,
    pub(crate) end_deaths_total: u64,
    pub(crate) model_checksum: u64,
}

impl B17ModeRunIdentity {
    fn assert_valid(self) {
        assert!(self.population > 0);
        assert_eq!(self.passes, B17_MODE_OBSERVER_HORIZON_DAYS);
        assert_eq!(self.epoch_start, 0);
        assert!((1..=self.population).contains(&self.workers));
        assert_eq!(
            self.end_alive_people + self.end_unborn_people + self.end_deaths_total as usize,
            self.population,
            "end census must partition the configured population"
        );
    }
}

pub(crate) struct B17ModeObserverExchange {
    enabled: AtomicBool,
    prepared_passes: AtomicUsize,
    stock_by_day_region: Box<[AtomicU64]>,
    b17_serious_by_day: Box<[AtomicU64]>,
    b17_eligible_by_day: Box<[AtomicU64]>,
}

impl B17ModeObserverExchange {
    pub(crate) fn new() -> Self {
        Self {
            enabled: AtomicBool::new(false),
            prepared_passes: AtomicUsize::new(0),
            stock_by_day_region: atomic_zeros(
                B17_MODE_OBSERVER_HORIZON_DAYS * B17_MODE_OBSERVER_REGION_COUNT,
            ),
            b17_serious_by_day: atomic_zeros(B17_MODE_OBSERVER_HORIZON_DAYS),
            b17_eligible_by_day: atomic_zeros(B17_MODE_OBSERVER_HORIZON_DAYS),
        }
    }

    pub(crate) fn enable(&self) {
        self.enabled.store(true, Ordering::Release);
    }

    pub(crate) fn enabled(&self) -> bool {
        self.enabled.load(Ordering::Acquire)
    }

    pub(crate) fn prepare(&self, passes: usize) {
        assert!(self.enabled());
        assert!((1..=B17_MODE_OBSERVER_HORIZON_DAYS).contains(&passes));
        assert_eq!(
            self.prepared_passes.load(Ordering::Acquire),
            0,
            "B17 observer cannot overlap runs"
        );
        for cell in &self.stock_by_day_region[..passes * B17_MODE_OBSERVER_REGION_COUNT] {
            cell.store(0, Ordering::Relaxed);
        }
        for cell in &self.b17_serious_by_day[..passes] {
            cell.store(0, Ordering::Relaxed);
        }
        for cell in &self.b17_eligible_by_day[..passes] {
            cell.store(0, Ordering::Relaxed);
        }
        self.prepared_passes.store(passes, Ordering::Release);
    }

    fn publish_stock(&self, pass: usize, stock_by_region: [u64; B17_MODE_OBSERVER_REGION_COUNT]) {
        assert!(pass < self.prepared_passes.load(Ordering::Acquire));
        let start = pass * B17_MODE_OBSERVER_REGION_COUNT;
        for (region, value) in stock_by_region.into_iter().enumerate() {
            self.stock_by_day_region[start + region].fetch_add(value, Ordering::Relaxed);
        }
    }

    fn publish_b17(&self, pass: usize, serious: u64, eligible: u64) {
        assert!(pass < self.prepared_passes.load(Ordering::Acquire));
        assert!(serious <= eligible);
        self.b17_serious_by_day[pass].fetch_add(serious, Ordering::Relaxed);
        self.b17_eligible_by_day[pass].fetch_add(eligible, Ordering::Relaxed);
    }

    pub(crate) fn finish(&self, passes: usize) -> B17ModeObserverReport {
        assert_eq!(self.prepared_passes.load(Ordering::Acquire), passes);
        let days = (0..passes)
            .map(|pass| {
                let start = pass * B17_MODE_OBSERVER_REGION_COUNT;
                let stock_by_region = std::array::from_fn(|region| {
                    self.stock_by_day_region[start + region].load(Ordering::Acquire)
                });
                B17ModeDailyObservation {
                    stock_by_region,
                    b17_serious_people: self.b17_serious_by_day[pass].load(Ordering::Acquire),
                    b17_eligible_people: self.b17_eligible_by_day[pass].load(Ordering::Acquire),
                }
            })
            .collect();
        self.prepared_passes.store(0, Ordering::Release);
        B17ModeObserverReport::from_daily(days)
    }
}

fn atomic_zeros(len: usize) -> Box<[AtomicU64]> {
    (0..len)
        .map(|_| AtomicU64::new(0))
        .collect::<Vec<_>>()
        .into_boxed_slice()
}

pub(crate) struct B17ModeWorkerObserver {
    exchange: Arc<B17ModeObserverExchange>,
    target: B17ModeTargetPair,
    person_flags: Vec<u8>,
    touched_people: Vec<u32>,
    current_pass: Option<usize>,
    stock_published: bool,
    serious_people: u64,
    eligible_people: u64,
}

impl B17ModeWorkerObserver {
    pub(crate) fn new(
        people: usize,
        bacteria_count: usize,
        drug_count: usize,
        exchange: Arc<B17ModeObserverExchange>,
    ) -> Self {
        Self {
            exchange,
            target: b17_mode_target_pair(bacteria_count, drug_count),
            person_flags: vec![0; people],
            touched_people: Vec::new(),
            current_pass: None,
            stock_published: false,
            serious_people: 0,
            eligible_people: 0,
        }
    }

    pub(crate) fn enabled(&self) -> bool {
        self.exchange.enabled()
    }

    pub(crate) fn target(&self) -> B17ModeTargetPair {
        self.target
    }

    pub(crate) fn begin_day(&mut self, pass: usize) -> bool {
        if !self.enabled() {
            return false;
        }
        assert!(
            self.current_pass.is_none(),
            "previous observer day was not finished"
        );
        for person in self.touched_people.drain(..) {
            self.person_flags[person as usize] = 0;
        }
        self.current_pass = Some(pass);
        self.stock_published = false;
        self.serious_people = 0;
        self.eligible_people = 0;
        true
    }

    pub(crate) fn observe_pre_rule_stock(
        &mut self,
        stock_by_region: [u64; B17_MODE_OBSERVER_REGION_COUNT],
    ) {
        let pass = self.current_pass.expect("observer day must be active");
        assert!(!self.stock_published, "pre-rule stock published twice");
        self.exchange.publish_stock(pass, stock_by_region);
        self.stock_published = true;
    }

    pub(crate) fn observe_accepted_marker_eligible_acquisition(
        &mut self,
        person: usize,
        serious: bool,
    ) {
        if !self.enabled() {
            return;
        }
        assert!(self.current_pass.is_some(), "observer day must be active");
        let flags = &mut self.person_flags[person];
        if *flags == 0 {
            self.touched_people.push(person as u32);
        }
        if *flags & ELIGIBLE_BIT == 0 {
            *flags |= ELIGIBLE_BIT;
            self.eligible_people = self.eligible_people.checked_add(1).expect("B17 overflow");
        }
        if serious && *flags & SERIOUS_BIT == 0 {
            *flags |= SERIOUS_BIT;
            self.serious_people = self.serious_people.checked_add(1).expect("B17 overflow");
        }
    }

    pub(crate) fn finish_day(&mut self, pass: usize) {
        if !self.enabled() {
            return;
        }
        assert_eq!(self.current_pass, Some(pass));
        assert!(self.stock_published, "pre-rule stock was not published");
        self.exchange
            .publish_b17(pass, self.serious_people, self.eligible_people);
        self.current_pass = None;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn summary(values: &[u64]) -> B17ModeSeriesSummary {
        let mut accumulator = SeriesAccumulator::default();
        for (day, &value) in values.iter().enumerate() {
            accumulator.observe(day as u64, value);
        }
        accumulator.finish()
    }

    #[test]
    fn s63_and_b17_keep_their_distinct_stored_value_thresholds() {
        let active_level = f64::from_bits(INFECTION_EPS.to_bits() + 1);
        let raw = [
            0.0,
            1.0 / u16::MAX as f64,
            65.0 / u16::MAX as f64,
            66.0 / u16::MAX as f64,
        ];
        for value in raw {
            assert!(!s63_marker_lane_positive(INFECTION_EPS, value));
        }
        assert_eq!(
            raw.map(|value| s63_marker_lane_positive(active_level, value)),
            [false, true, true, true]
        );
        assert_eq!(
            raw.map(b17_serious_marker_positive),
            [false, false, false, true]
        );
        assert_eq!(classify_b17_marker_eligible_acquisition(None), None);
        assert_eq!(
            classify_b17_marker_eligible_acquisition(Some(raw[2])),
            Some(false)
        );
        assert_eq!(
            classify_b17_marker_eligible_acquisition(Some(raw[3])),
            Some(true)
        );
    }

    #[test]
    fn classifier_boundaries_and_established_then_extinct_are_frozen() {
        let classify = |terminal21_sum, terminal21_positive_days, terminal, ever_established| {
            B17ModeSeriesSummary {
                terminal21_sum,
                terminal21_positive_days,
                terminal,
                ever_established,
                ..B17ModeSeriesSummary::default()
            }
            .mode()
        };
        assert_eq!(summary(&[0; 21]).mode(), B17ModeClass::Low);
        let mut early_trace_then_zero = vec![1; 4];
        early_trace_then_zero.extend([0; 21]);
        assert_eq!(summary(&early_trace_then_zero).mode(), B17ModeClass::Low);
        assert_eq!(classify(104, 20, 5, false), B17ModeClass::Trace);
        assert_eq!(classify(105, 20, 5, false), B17ModeClass::Trace);
        assert_eq!(classify(106, 20, 5, false), B17ModeClass::Ambiguous);
        assert_eq!(classify(105, 20, 4, false), B17ModeClass::Trace);
        assert_eq!(classify(105, 20, 5, false), B17ModeClass::Trace);
        assert_eq!(classify(105, 20, 6, false), B17ModeClass::Ambiguous);
        assert_eq!(classify(1_049, 21, 50, false), B17ModeClass::Ambiguous);
        assert_eq!(classify(1_050, 20, 50, false), B17ModeClass::Ambiguous);
        assert_eq!(classify(1_050, 21, 49, false), B17ModeClass::Ambiguous);
        assert_eq!(classify(1_050, 21, 50, false), B17ModeClass::Established);
        assert_eq!(classify(0, 0, 0, true), B17ModeClass::Ambiguous);
        assert_eq!(classify(105, 20, 5, true), B17ModeClass::Ambiguous);

        let mut extinct = vec![50; 21];
        extinct.extend([0; 21]);
        let extinct = summary(&extinct);
        assert!(extinct.ever_established);
        assert_eq!(extinct.first_established_window_end_exclusive, Some(21));
        assert_eq!(extinct.mode(), B17ModeClass::Ambiguous);
    }

    #[test]
    fn rolling_ring_and_half_open_endpoints_are_exact() {
        let values = (1..=22).collect::<Vec<u64>>();
        let result = summary(&values);
        assert_eq!(result.full_horizon_sum, 253);
        assert_eq!(result.terminal21_sum, 252);
        assert_eq!(result.terminal21_positive_days, 21);
        assert_eq!(result.max, 22);
        assert_eq!(result.maximum_first_time_step, 21);

        let mut delayed_establishment = vec![0];
        delayed_establishment.extend([50; 21]);
        let delayed_establishment = summary(&delayed_establishment);
        assert!(delayed_establishment.ever_established);
        assert_eq!(
            delayed_establishment.first_established_window_end_exclusive,
            Some(22)
        );

        let mut natural_horizon = vec![0; B17_MODE_OBSERVER_HORIZON_DAYS];
        natural_horizon[B17_MODE_OBSERVER_TERMINAL_WINDOW_START as usize - 1] = 7;
        natural_horizon[B17_MODE_OBSERVER_TERMINAL_WINDOW_START as usize] = 11;
        natural_horizon[B17_MODE_OBSERVER_TERMINAL_DAY as usize] = 13;
        let natural_horizon = summary(&natural_horizon);
        assert_eq!(natural_horizon.full_horizon_sum, 31);
        assert_eq!(natural_horizon.terminal21_sum, 24);
        assert_eq!(natural_horizon.terminal21_positive_days, 2);
        assert_eq!(natural_horizon.terminal, 13);
    }

    #[test]
    fn maximum_first_time_step_includes_zero_and_keeps_the_first_tie() {
        assert_eq!(summary(&[0, 0, 0]).maximum_first_time_step, 0);
        let tied = summary(&[1, 7, 3, 7]);
        assert_eq!(tied.max, 7);
        assert_eq!(tied.maximum_first_time_step, 1);
    }

    #[test]
    fn accepted_b17_or_deduplicates_people_and_resets_each_day() {
        let exchange = Arc::new(B17ModeObserverExchange::new());
        exchange.enable();
        exchange.prepare(2);
        let mut worker = B17ModeWorkerObserver::new(
            4,
            BACTERIA_LIST.len(),
            DRUG_SHORT_NAMES.len(),
            Arc::clone(&exchange),
        );
        assert!(worker.begin_day(0));
        worker.observe_pre_rule_stock([0; 7]);
        worker.observe_accepted_marker_eligible_acquisition(0, false);
        worker.observe_accepted_marker_eligible_acquisition(0, true);
        worker.observe_accepted_marker_eligible_acquisition(0, false);
        worker.observe_accepted_marker_eligible_acquisition(1, true);
        worker.observe_accepted_marker_eligible_acquisition(1, false);
        worker.finish_day(0);
        assert!(worker.begin_day(1));
        worker.observe_pre_rule_stock([0; 7]);
        worker.observe_accepted_marker_eligible_acquisition(0, false);
        worker.finish_day(1);
        let report = exchange.finish(2);
        assert_eq!(report.b17_eligible.full_horizon_sum, 3);
        assert_eq!(report.b17_serious.full_horizon_sum, 2);
        assert_eq!(report.b17_serious.terminal, 0);
        assert_eq!(report.b17_eligible.terminal, 1);
    }

    #[test]
    fn pre_rule_stock_is_regional_and_same_day_b17_precedes_stock_entry() {
        let exchange = Arc::new(B17ModeObserverExchange::new());
        exchange.enable();
        exchange.prepare(2);
        let mut worker = B17ModeWorkerObserver::new(
            1,
            BACTERIA_LIST.len(),
            DRUG_SHORT_NAMES.len(),
            Arc::clone(&exchange),
        );
        worker.begin_day(0);
        worker.observe_pre_rule_stock([0; 7]);
        worker.observe_accepted_marker_eligible_acquisition(0, true);
        worker.finish_day(0);
        worker.begin_day(1);
        worker.observe_pre_rule_stock([1, 2, 3, 4, 5, 6, 7]);
        worker.finish_day(1);
        let report = exchange.finish(2);
        assert_eq!(report.stock[0].full_horizon_sum, 28);
        assert_eq!(report.stock[0].terminal, 28);
        for (region, expected) in (1u64..=7).enumerate() {
            assert_eq!(report.stock[region + 1].full_horizon_sum, expected);
        }
        assert_eq!(report.b17_serious.first_positive_day, Some(0));
        assert_eq!(report.stock[0].first_positive_day, Some(1));
    }

    #[test]
    fn tsv_has_fixed_order_schema_and_na_region_contract() {
        let days = vec![B17ModeDailyObservation::default(); B17_MODE_OBSERVER_HORIZON_DAYS];
        let report = B17ModeObserverReport::from_daily(days);
        let identity = B17ModeRunIdentity {
            population: 100,
            passes: 35_040,
            epoch_start: 0,
            seed: 7,
            workers: 2,
            end_alive_people: 90,
            end_unborn_people: 5,
            end_deaths_total: 5,
            model_checksum: 11,
        };
        let mut output = Vec::new();
        report.write_tsv(&mut output, identity).unwrap();
        let text = String::from_utf8(output).unwrap();
        let global = [
            B17_MODE_OBSERVER_SCHEMA,
            "global",
            "true",
            "100",
            "35040",
            "0",
            "7",
            "2",
            "90",
            "5",
            "5",
            "11",
            "0",
            "0",
            "NA",
            "35039",
            "0",
            "0",
            "0",
            "0",
            "0",
            "false",
            "NA",
            "LOW",
            "0",
            "0",
            "0",
            "0",
            "0",
            "0",
        ]
        .join("\t");
        let regional_tail = [
            "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "0", "0", "NA", "35039",
            "0", "0", "0", "0", "0", "false", "NA", "LOW", "NA", "NA", "NA", "NA", "NA", "NA",
        ];
        let mut expected_rows = vec![B17_MODE_OBSERVER_TSV_HEADER.to_owned(), global];
        for scope in B17_MODE_OBSERVER_REGIONS {
            expected_rows.push(
                [B17_MODE_OBSERVER_SCHEMA, scope]
                    .into_iter()
                    .chain(regional_tail)
                    .collect::<Vec<_>>()
                    .join("\t"),
            );
        }
        let expected = format!("{}\n", expected_rows.join("\n"));
        assert_eq!(text, expected);
        assert!(text.ends_with('\n'));
        assert_eq!(text.lines().count(), 9);
    }
}
