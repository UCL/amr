use crate::engine_v3::microbiome_store::MISSING_MICROBIOME_ACQUISITION_DAY;
use crate::engine_v3::rng::splitmix64;

pub(crate) const MICROBIOME_EVENT_UNSCHEDULED: u32 = u32::MAX;

const WHEEL_BITS: u32 = 8;
const WHEEL_SIZE: usize = 1 << WHEEL_BITS;
const WHEEL_MASK: u32 = WHEEL_SIZE as u32 - 1;
const ACQUISITION_QUANTILE_HINT_BITS: u32 = 10;
const ACQUISITION_QUANTILE_HINT_COUNT: usize = 1 << ACQUISITION_QUANTILE_HINT_BITS;

#[derive(Debug, Clone)]
struct ClearanceCurve {
    base_log_odds: f64,
    base_odds: f64,
    base_probability: f64,
    base_hazard: f64,
    duration_odds: Vec<f64>,
    duration_hazard_prefix: Vec<f64>,
    acquisition_survival_prefix: Vec<f64>,
    tail_hazard: f64,
}

/// Exact first-event sampler for the original independent daily carriage
/// clearance law. Duration-dependent hazards are compiled into a short prefix;
/// the capped constant tail is sampled geometrically.
#[derive(Debug, Clone)]
pub(crate) struct MicrobiomeClearanceProgram {
    curves: Vec<ClearanceCurve>,
    acquisition_quantile_hints: Option<Box<[u8]>>,
    duration_coefficient: f64,
    duration_max_effect: f64,
    duration_cap: u32,
}

impl MicrobiomeClearanceProgram {
    pub(crate) fn new(
        base_log_odds_by_bacteria: &[f64],
        duration_coefficient: f64,
        duration_max_effect: f64,
    ) -> Self {
        assert!(
            duration_coefficient <= 0.0 && duration_max_effect <= 0.0,
            "v3 clearance calendar requires a non-increasing capped duration effect"
        );
        let duration_cap = if duration_coefficient < 0.0 {
            (duration_max_effect / duration_coefficient)
                .ceil()
                .max(0.0)
                .min(u32::MAX as f64) as u32
        } else {
            0
        };
        let curves = base_log_odds_by_bacteria
            .iter()
            .copied()
            .map(|base_log_odds| {
                let base_odds = base_log_odds.exp();
                let base_probability = base_odds / (1.0 + base_odds);
                let base_hazard = bernoulli_hazard(base_probability);
                let mut duration_odds = Vec::with_capacity(duration_cap as usize + 1);
                let mut duration_hazard_prefix = Vec::with_capacity(duration_cap as usize + 1);
                duration_hazard_prefix.push(0.0);
                for duration in 0..duration_cap {
                    let odds = (base_log_odds
                        + (duration as f64 * duration_coefficient).max(duration_max_effect))
                    .exp();
                    let probability = odds / (1.0 + odds);
                    duration_odds.push(odds);
                    let next = duration_hazard_prefix.last().copied().unwrap()
                        + bernoulli_hazard(probability);
                    duration_hazard_prefix.push(next);
                }
                let acquisition_start = usize::from(duration_cap != 0);
                let acquisition_start_hazard = duration_hazard_prefix[acquisition_start];
                let acquisition_survival_prefix = duration_hazard_prefix
                    .iter()
                    .map(|&hazard| (-(hazard - acquisition_start_hazard)).exp())
                    .collect::<Vec<_>>();
                let tail_odds = (base_log_odds + duration_max_effect).exp();
                let tail_probability = tail_odds / (1.0 + tail_odds);
                duration_odds.push(tail_odds);
                ClearanceCurve {
                    base_log_odds,
                    base_odds,
                    base_probability,
                    base_hazard,
                    duration_odds,
                    duration_hazard_prefix,
                    acquisition_survival_prefix,
                    tail_hazard: bernoulli_hazard(tail_probability),
                }
            })
            .collect::<Vec<_>>();
        let acquisition_quantile_hints = (duration_cap <= u8::MAX as u32).then(|| {
            curves
                .iter()
                .flat_map(|curve| {
                    (0..ACQUISITION_QUANTILE_HINT_COUNT).map(move |bucket| {
                        let target =
                            (bucket as f64 + 0.5) * (1.0 / ACQUISITION_QUANTILE_HINT_COUNT as f64);
                        curve.acquisition_survival_prefix[1..]
                            .partition_point(|&probability| probability >= target)
                            .try_into()
                            .expect("v3 compact clearance quantile hint exceeds u8")
                    })
                })
                .collect()
        });
        Self {
            curves,
            acquisition_quantile_hints,
            duration_coefficient,
            duration_max_effect,
            duration_cap,
        }
    }

    #[inline]
    pub(crate) fn probability(&self, bacteria: usize, acquired_day: u32, day: u64) -> f64 {
        let curve = &self.curves[bacteria];
        // Day zero is valid. Only the missing sentinel selects the base hazard.
        // The same-day condition remains `day <= acquired_day`.
        if acquired_day == MISSING_MICROBIOME_ACQUISITION_DAY || day <= acquired_day as u64 {
            return curve.base_probability;
        }
        let duration = day.saturating_sub(acquired_day as u64) as f64;
        logistic(
            curve.base_log_odds
                + (duration * self.duration_coefficient).max(self.duration_max_effect),
        )
    }

    #[inline]
    pub(crate) fn base_odds(&self, bacteria: usize, acquired_day: u32, day: u64) -> f64 {
        let curve = &self.curves[bacteria];
        if acquired_day == MISSING_MICROBIOME_ACQUISITION_DAY || day <= acquired_day as u64 {
            return curve.base_odds;
        }
        let duration = day.saturating_sub(acquired_day as u64);
        curve.duration_odds[duration.min(self.duration_cap as u64) as usize]
    }

    pub(crate) fn schedule_on_or_after(
        &self,
        bacteria: usize,
        acquired_day: u32,
        first_day: u64,
        event_seed: u64,
    ) -> u32 {
        let curve = &self.curves[bacteria];
        let threshold = exponential_threshold(splitmix64(event_seed));
        let event_day = if acquired_day == MISSING_MICROBIOME_ACQUISITION_DAY {
            constant_hazard_event_day(first_day, threshold, curve.base_hazard)
        } else {
            let start_duration = first_day.saturating_sub(acquired_day as u64);
            if start_duration >= self.duration_cap as u64 {
                constant_hazard_event_day(first_day, threshold, curve.tail_hazard)
            } else {
                let start = start_duration as usize;
                let prefix = &curve.duration_hazard_prefix;
                let target = prefix[start] + threshold;
                let cap = self.duration_cap as usize;
                if target < prefix[cap] {
                    let upper = prefix.partition_point(|&hazard| hazard <= target);
                    acquired_day as u64 + upper.saturating_sub(1) as u64
                } else {
                    constant_hazard_event_day(
                        acquired_day as u64 + self.duration_cap as u64,
                        target - prefix[cap],
                        curve.tail_hazard,
                    )
                }
            }
        };
        if event_day >= u32::MAX as u64 {
            MICROBIOME_EVENT_UNSCHEDULED
        } else {
            event_day as u32
        }
    }

    pub(crate) fn schedule_new_acquisition_after_today(
        &self,
        bacteria: usize,
        acquired_day: u32,
        first_day: u64,
        event_seed: u64,
    ) -> u32 {
        if !new_acquisition_fast_path_eligible(self.duration_cap, acquired_day, first_day) {
            return self.schedule_on_or_after(bacteria, acquired_day, first_day, event_seed);
        }
        let curve = &self.curves[bacteria];
        let draw = splitmix64(event_seed);
        let target_survival = open_unit(draw);
        let survival = &curve.acquisition_survival_prefix;
        let cap = self.duration_cap as usize;
        let event_day = if target_survival > survival[cap] {
            let index = acquisition_survival_index(self, bacteria, target_survival, draw, cap);
            acquired_day as u64 + index as u64
        } else {
            constant_hazard_event_day(
                acquired_day as u64 + self.duration_cap as u64,
                -(target_survival / survival[cap]).ln(),
                curve.tail_hazard,
            )
        };
        if event_day >= u32::MAX as u64 {
            MICROBIOME_EVENT_UNSCHEDULED
        } else {
            event_day as u32
        }
    }
}

/// The survival-prefix sampler requires a known acquisition date and a first
/// candidate exactly one day later. Day zero is valid. Missing dates, other
/// first days and short caps use the general scheduler.
#[inline(always)]
fn new_acquisition_fast_path_eligible(
    duration_cap: u32,
    acquired_day: u32,
    first_day: u64,
) -> bool {
    duration_cap > 1
        && acquired_day != MISSING_MICROBIOME_ACQUISITION_DAY
        && first_day == u64::from(acquired_day).saturating_add(1)
}

#[inline(always)]
fn acquisition_survival_index(
    program: &MicrobiomeClearanceProgram,
    bacteria: usize,
    target_survival: f64,
    draw: u64,
    cap: usize,
) -> usize {
    let curve = &program.curves[bacteria];
    if !clearance_quantile_hint_enabled() {
        return curve.acquisition_survival_prefix[1..]
            .partition_point(|&probability| probability >= target_survival);
    }
    let Some(hints) = program.acquisition_quantile_hints.as_deref() else {
        return curve.acquisition_survival_prefix[1..]
            .partition_point(|&probability| probability >= target_survival);
    };

    let bucket = (draw >> (u64::BITS - ACQUISITION_QUANTILE_HINT_BITS)) as usize;
    let mut index = hints[bacteria * ACQUISITION_QUANTILE_HINT_COUNT + bucket] as usize;
    let survival = &curve.acquisition_survival_prefix;
    while index > 0 && survival[index] < target_survival {
        index -= 1;
    }
    while index < cap && survival[index + 1] >= target_survival {
        index += 1;
    }
    index
}

fn clearance_quantile_hint_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_CLEARANCE_QUANTILE_HINT").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

#[cfg(feature = "v3-versioned-pair-events")]
#[repr(C)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct MicrobiomeFarWheelEvent {
    pair: u32,
    due_low24: u32,
    version: u16,
}

#[cfg(feature = "v3-versioned-pair-events")]
pub(crate) type MicrobiomeDueEvent = u64;

#[cfg(not(feature = "v3-versioned-pair-events"))]
pub(crate) type MicrobiomeDueEvent = u32;

type MicrobiomeStoredEvent = u64;

#[cfg(feature = "v3-versioned-pair-events")]
#[inline(always)]
pub(crate) fn microbiome_due_pair(event: MicrobiomeDueEvent) -> u32 {
    event as u32
}

#[cfg(not(feature = "v3-versioned-pair-events"))]
#[inline(always)]
pub(crate) fn microbiome_due_pair(event: MicrobiomeDueEvent) -> u32 {
    event
}

#[cfg(feature = "v3-versioned-pair-events")]
#[inline(always)]
pub(crate) fn microbiome_due_version(event: MicrobiomeDueEvent) -> u16 {
    (event >> 32) as u16
}

#[cfg(feature = "v3-versioned-pair-events")]
#[inline(always)]
fn pack_versioned_due_event(pair: u32, version: u16) -> MicrobiomeDueEvent {
    u64::from(pair) | (u64::from(version) << 32)
}

#[cfg(feature = "v3-versioned-pair-events")]
#[inline(always)]
fn pack_versioned_wheel_event(pair: u32, version: u16, due_low16: u16) -> u64 {
    pack_versioned_due_event(pair, version) | (u64::from(due_low16) << 48)
}

#[cfg(feature = "v3-versioned-pair-events")]
#[inline(always)]
fn versioned_wheel_due_low16(event: u64) -> u16 {
    (event >> 48) as u16
}

/// Hierarchical timing wheel spanning the full `u32` day domain. Versioned
/// events use one packed word in the three hot levels. Only events at least
/// 2^24 days away enter level 3 and carry the remaining 24 due-day bits.
/// Pair generations let the owner slab reject superseded events without
/// retaining due dates in every pair record.
pub(crate) struct MicrobiomeEventWheel {
    end_exclusive: u32,
    level0: Vec<Vec<MicrobiomeStoredEvent>>,
    level1: Vec<Vec<MicrobiomeStoredEvent>>,
    level2: Vec<Vec<MicrobiomeStoredEvent>>,
    #[cfg(feature = "v3-versioned-pair-events")]
    level3: Vec<Vec<MicrobiomeFarWheelEvent>>,
}

impl MicrobiomeEventWheel {
    pub(crate) fn new() -> Self {
        Self {
            end_exclusive: MICROBIOME_EVENT_UNSCHEDULED,
            level0: (0..WHEEL_SIZE).map(|_| Vec::new()).collect(),
            level1: (0..WHEEL_SIZE).map(|_| Vec::new()).collect(),
            level2: (0..WHEEL_SIZE).map(|_| Vec::new()).collect(),
            #[cfg(feature = "v3-versioned-pair-events")]
            level3: (0..WHEEL_SIZE).map(|_| Vec::new()).collect(),
        }
    }

    /// Only a consuming run knows the last day that can be dispatched.
    /// Keep every sampled due day and version in the owner. Skip only the
    /// queue insertion when that wakeup cannot occur before shutdown.
    pub(super) fn set_final_day(&mut self, day: u32) {
        self.end_exclusive = day.checked_add(1).expect("validated final day");
    }

    pub(crate) fn assert_pristine(&self) {
        assert!(self.level0.iter().all(Vec::is_empty));
        assert!(self.level1.iter().all(Vec::is_empty));
        assert!(self.level2.iter().all(Vec::is_empty));
        #[cfg(feature = "v3-versioned-pair-events")]
        assert!(self.level3.iter().all(Vec::is_empty));
    }

    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline]
    pub(crate) fn schedule(&mut self, pair: u32, due: u32, current_day: u64) {
        if due >= self.end_exclusive {
            return;
        }
        let current = current_day.min(u32::MAX as u64) as u32;
        let delta = due.saturating_sub(current);
        let event = pack_event(pair, due);
        if delta < 1 << WHEEL_BITS {
            self.level0[(due & WHEEL_MASK) as usize].push(event);
        } else if delta < 1 << (2 * WHEEL_BITS) {
            self.level1[((due >> WHEEL_BITS) & WHEEL_MASK) as usize].push(event);
        } else {
            self.level2[((due >> (2 * WHEEL_BITS)) & WHEEL_MASK) as usize].push(event);
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline]
    pub(crate) fn schedule_versioned(
        &mut self,
        pair: u32,
        due: u32,
        current_day: u64,
        version: u16,
    ) {
        if due >= self.end_exclusive {
            return;
        }
        self.schedule_versioned_event(pair, due, version, current_day);
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline]
    fn schedule_versioned_event(&mut self, pair: u32, due: u32, version: u16, current_day: u64) {
        let current = current_day.min(u32::MAX as u64) as u32;
        let delta = due.saturating_sub(current);
        let event = pack_versioned_wheel_event(pair, version, due as u16);
        if delta < 1 << WHEEL_BITS {
            self.level0[(due & WHEEL_MASK) as usize].push(event);
        } else if delta < 1 << (2 * WHEEL_BITS) {
            self.level1[((due >> WHEEL_BITS) & WHEEL_MASK) as usize].push(event);
        } else if delta < 1 << (3 * WHEEL_BITS) {
            self.level2[((due >> (2 * WHEEL_BITS)) & WHEEL_MASK) as usize].push(event);
        } else {
            self.level3[((due >> (3 * WHEEL_BITS)) & WHEEL_MASK) as usize].push(
                MicrobiomeFarWheelEvent {
                    pair,
                    due_low24: due & ((1 << (3 * WHEEL_BITS)) - 1),
                    version,
                },
            );
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    pub(crate) fn remove_pair(&mut self, pair: u32) {
        for level in [&mut self.level0, &mut self.level1, &mut self.level2] {
            for bucket in level.iter_mut() {
                bucket.retain(|&event| microbiome_due_pair(event) != pair);
            }
        }
        for bucket in &mut self.level3 {
            bucket.retain(|event| event.pair != pair);
        }
    }

    #[cfg(all(test, feature = "v3-versioned-pair-events"))]
    pub(crate) fn pair_entry_count(&self, pair: u32) -> usize {
        let compact = [&self.level0, &self.level1, &self.level2]
            .into_iter()
            .flat_map(|level| level.iter())
            .flat_map(|bucket| bucket.iter())
            .filter(|&&event| microbiome_due_pair(event) == pair)
            .count();
        compact
            + self
                .level3
                .iter()
                .flat_map(|bucket| bucket.iter())
                .filter(|event| event.pair == pair)
                .count()
    }

    /// Read every level-0/1/2 `(pair, due)` entry in tests, preserving duplicates.
    /// The projection performs no mutation, cascade, rescheduling, removal, deduplication,
    /// or raw backing storage exposure; event-kind tagging, sorting, and
    /// entity/kind joins belong to the caller.
    #[cfg(all(test, not(feature = "v3-versioned-pair-events")))]
    pub(crate) fn projected_entries_for_test(&self) -> Vec<(u32, u32)> {
        let mut entries = Vec::new();
        for level in [&self.level0, &self.level1, &self.level2] {
            for bucket in level {
                for &event in bucket {
                    entries.push(unpack_event(event));
                }
            }
        }
        entries
    }

    /// Read every level-0/1/2/3 `(pair, due, version)` entry in tests with
    /// duplicates preserved. For each compact level the aligned candidate
    /// is formed from `current_day` and the level's stored low due bits;
    /// when that candidate is less than `current_day`, the projection adds
    /// exactly `2^low_bits` with `checked_add` and fails closed on overflow,
    /// so a wrapped entry reports its next aligned window instead of the
    /// previous one. Level-3 far entries retain the exact full-`u32` due for
    /// the whole domain. No mutation, cascade, reschedule, removal,
    /// deduplication, or raw backing storage exposure.
    #[cfg(all(test, feature = "v3-versioned-pair-events"))]
    pub(crate) fn projected_entries_for_test(&self, current_day: u64) -> Vec<(u32, u32, u16)> {
        let day = current_day.min(u32::MAX as u64) as u32;
        let mut entries = Vec::new();
        for bucket in &self.level0 {
            for &event in bucket {
                // Checked modular lift: the aligned candidate belongs to the
                // next aligned window when it falls before the current day.
                let candidate = (day & !0xFF) | u32::from(versioned_wheel_due_low16(event) & 0xFF);
                let due = if candidate < day {
                    candidate
                        .checked_add(1 << 8)
                        .expect("v3 test wheel projection level-0 due lift overflow")
                } else {
                    candidate
                };
                entries.push((
                    microbiome_due_pair(event),
                    due,
                    microbiome_due_version(event),
                ));
            }
        }
        for bucket in &self.level1 {
            for &event in bucket {
                let candidate = (day & !0xFFFF) | u32::from(versioned_wheel_due_low16(event));
                let due = if candidate < day {
                    candidate
                        .checked_add(1 << 16)
                        .expect("v3 test wheel projection level-1 due lift overflow")
                } else {
                    candidate
                };
                entries.push((
                    microbiome_due_pair(event),
                    due,
                    microbiome_due_version(event),
                ));
            }
        }
        for (bucket_index, bucket) in self.level2.iter().enumerate() {
            for &event in bucket {
                let compact_low =
                    ((bucket_index as u32) << 16) | u32::from(versioned_wheel_due_low16(event));
                let candidate = (day & !0xFF_FFFF) | compact_low;
                let due = if candidate < day {
                    candidate
                        .checked_add(1 << 24)
                        .expect("v3 test wheel projection level-2 due lift overflow")
                } else {
                    candidate
                };
                entries.push((
                    microbiome_due_pair(event),
                    due,
                    microbiome_due_version(event),
                ));
            }
        }
        for (bucket_index, bucket) in self.level3.iter().enumerate() {
            for event in bucket {
                entries.push((
                    event.pair,
                    ((bucket_index as u32) << 24) | event.due_low24,
                    event.version,
                ));
            }
        }
        entries
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline(always)]
    fn reschedule_compact_event(&mut self, event: u64, due: u32, day: u32) {
        self.schedule_versioned_event(
            microbiome_due_pair(event),
            due,
            microbiome_due_version(event),
            day as u64,
        );
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline(always)]
    fn compact_due_event(event: u64) -> MicrobiomeDueEvent {
        pack_versioned_due_event(microbiome_due_pair(event), microbiome_due_version(event))
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline(always)]
    fn reconstruct_due(day: u32, low: u32, low_bits: u32) -> u32 {
        let low_mask = (1 << low_bits) - 1;
        (day & !low_mask) | (low & low_mask)
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline(always)]
    fn take_compact_bucket(&mut self, day: u32, low_bits: u32, events: Vec<u64>) {
        for event in events {
            let due =
                Self::reconstruct_due(day, u32::from(versioned_wheel_due_low16(event)), low_bits);
            self.reschedule_compact_event(event, due, day);
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[inline(always)]
    fn take_far_bucket(&mut self, day: u32, events: Vec<MicrobiomeFarWheelEvent>) {
        for event in events {
            let due = Self::reconstruct_due(day, event.due_low24, 3 * WHEEL_BITS);
            self.schedule_versioned_event(event.pair, due, event.version, day as u64);
        }
    }

    #[cfg(not(feature = "v3-versioned-pair-events"))]
    pub(crate) fn take_due(&mut self, day: u64, due_pairs: &mut Vec<MicrobiomeDueEvent>) {
        due_pairs.clear();
        let day = day.min(u32::MAX as u64) as u32;
        if day & ((1 << (2 * WHEEL_BITS)) - 1) == 0 {
            let bucket = ((day >> (2 * WHEEL_BITS)) & WHEEL_MASK) as usize;
            let events = std::mem::take(&mut self.level2[bucket]);
            for event in events {
                let (pair, due) = unpack_event(event);
                self.schedule(pair, due, day as u64);
            }
        }
        if day & WHEEL_MASK == 0 {
            let bucket = ((day >> WHEEL_BITS) & WHEEL_MASK) as usize;
            let events = std::mem::take(&mut self.level1[bucket]);
            for event in events {
                let (pair, due) = unpack_event(event);
                self.schedule(pair, due, day as u64);
            }
        }
        let bucket = (day & WHEEL_MASK) as usize;
        let events = std::mem::take(&mut self.level0[bucket]);
        for event in events {
            let (pair, due) = unpack_event(event);
            if due == day {
                due_pairs.push(pair);
            } else if due > day {
                self.schedule(pair, due, day as u64);
            }
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    pub(crate) fn take_due(&mut self, day: u64, due_events: &mut Vec<MicrobiomeDueEvent>) {
        due_events.clear();
        let day = day.min(u32::MAX as u64) as u32;
        if day & ((1 << (3 * WHEEL_BITS)) - 1) == 0 {
            let bucket = ((day >> (3 * WHEEL_BITS)) & WHEEL_MASK) as usize;
            let events = std::mem::take(&mut self.level3[bucket]);
            self.take_far_bucket(day, events);
        }
        if day & ((1 << (2 * WHEEL_BITS)) - 1) == 0 {
            let bucket = ((day >> (2 * WHEEL_BITS)) & WHEEL_MASK) as usize;
            let events = std::mem::take(&mut self.level2[bucket]);
            self.take_compact_bucket(day, 2 * WHEEL_BITS, events);
        }
        if day & WHEEL_MASK == 0 {
            let bucket = ((day >> WHEEL_BITS) & WHEEL_MASK) as usize;
            let events = std::mem::take(&mut self.level1[bucket]);
            self.take_compact_bucket(day, WHEEL_BITS, events);
        }
        let bucket = (day & WHEEL_MASK) as usize;
        let events = std::mem::take(&mut self.level0[bucket]);
        due_events.extend(events.into_iter().map(Self::compact_due_event));
    }
}

#[inline]
pub(crate) fn microbiome_pair(person: usize, bacteria: usize, bacteria_count: usize) -> u32 {
    person
        .checked_mul(bacteria_count)
        .and_then(|pair| pair.checked_add(bacteria))
        .and_then(|pair| pair.try_into().ok())
        .expect("v3 microbiome pair id exceeds u32")
}

#[inline]
pub(crate) fn split_microbiome_pair(pair: u32, bacteria_count: usize) -> (usize, usize) {
    let pair = pair as usize;
    (pair / bacteria_count, pair % bacteria_count)
}

#[inline]
#[cfg(not(feature = "v3-versioned-pair-events"))]
fn pack_event(pair: u32, due: u32) -> u64 {
    (u64::from(due) << 32) | u64::from(pair)
}

#[inline]
#[cfg(not(feature = "v3-versioned-pair-events"))]
fn unpack_event(event: u64) -> (u32, u32) {
    (event as u32, (event >> 32) as u32)
}

#[inline]
fn logistic(log_odds: f64) -> f64 {
    (1.0 / (1.0 + (-log_odds).exp())).clamp(0.0, 1.0)
}

#[inline]
fn bernoulli_hazard(probability: f64) -> f64 {
    if probability >= 1.0 {
        f64::INFINITY
    } else if probability <= 0.0 {
        0.0
    } else {
        -(-probability).ln_1p()
    }
}

#[inline]
fn exponential_threshold(draw: u64) -> f64 {
    -open_unit(draw).ln()
}

#[inline]
fn open_unit(draw: u64) -> f64 {
    (((draw >> 11) + 1) as f64) * (1.0 / (((1u64 << 53) + 1) as f64))
}

#[inline]
fn constant_hazard_event_day(first_day: u64, threshold: f64, hazard: f64) -> u64 {
    if hazard == 0.0 {
        return u64::MAX;
    }
    if hazard.is_infinite() {
        return first_day;
    }
    first_day.saturating_add((threshold / hazard).floor() as u64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(feature = "v3-versioned-pair-events")]
    #[test]
    fn projected_entries_lift_wrapped_level_dues_and_preserve_duplicates() {
        // Level 0: a separate fresh wheel, scheduled through the real
        // scheduler at the stated current day and observed at that day.
        // Distance 12 < 2^8 places the entry legally in level 0; the aligned
        // candidate is the pinned 6 and precedes the observation day solely
        // because the due crosses the 256-day modulus.
        let mut wheel0 = MicrobiomeEventWheel::new();
        let (day0, due0) = (250u64, 262u32);
        wheel0.schedule_versioned(7, due0, day0, 1);
        wheel0.schedule_versioned(7, due0, day0, 1);
        wheel0.schedule_versioned(7, due0, day0, 2);
        assert_eq!(u64::from(due0) - day0, 12, "the pinned level-0 distance");
        assert!(
            u64::from(due0) - day0 < (1 << 8),
            "legal level-0 residency from the actual distance"
        );
        let compact_residency = |wheel: &MicrobiomeEventWheel, pair: u32| {
            [
                [&wheel.level0, &wheel.level1, &wheel.level2]
                    .into_iter()
                    .flat_map(|level| level.iter())
                    .flat_map(|bucket| bucket.iter())
                    .filter(|&&event| microbiome_due_pair(event) == pair)
                    .count(),
                wheel
                    .level3
                    .iter()
                    .flat_map(|bucket| bucket.iter())
                    .filter(|event| event.pair == pair)
                    .count(),
            ]
        };
        // Physical residency: level 0 holds the three entries; no other
        // level holds any. Only level 0 is possible at distance 12.
        let level0_only: usize = wheel0
            .level0
            .iter()
            .flat_map(|bucket| bucket.iter())
            .filter(|&&event| microbiome_due_pair(event) == 7)
            .count();
        assert_eq!(level0_only, 3, "all three entries reside in level 0");
        assert_eq!(
            wheel0
                .level1
                .iter()
                .chain(&wheel0.level2)
                .flat_map(|bucket| bucket.iter())
                .filter(|&&event| microbiome_due_pair(event) == 7)
                .count(),
            0,
            "no entry resides in level 1 or 2"
        );
        assert_eq!(
            compact_residency(&wheel0, 7)[1],
            0,
            "no entry resides in level 3"
        );
        assert!(
            day0 <= u64::from(due0),
            "observation day is at or before the due day"
        );
        let candidate0 = ((day0 as u32) & !0xFF) | (due0 & 0xFF);
        assert_eq!(candidate0, 6, "the pinned aligned level-0 candidate");
        assert!(
            candidate0 < day0 as u32,
            "the candidate precedes observation solely because due crosses the 256 modulus"
        );
        assert_eq!(
            candidate0.checked_add(1 << 8),
            Some(due0),
            "exactly one checked modulus addition reconstructs the original due"
        );
        let mut rows0: Vec<(u32, u32, u16)> = wheel0
            .projected_entries_for_test(day0)
            .into_iter()
            .filter(|&(pair, ..)| pair == 7)
            .collect();
        rows0.sort();
        assert_eq!(
            rows0,
            vec![(7, 262, 1), (7, 262, 1), (7, 262, 2)],
            "level 0 reconstructs the legal wrapped due with exact pair/generation and duplicates"
        );

        // Level 1: separate fresh wheel, distance 300 < 2^16.
        let mut wheel1 = MicrobiomeEventWheel::new();
        let (day1, due1) = (65_500u64, 65_800u32);
        wheel1.schedule_versioned(9, due1, day1, 3);
        assert_eq!(u64::from(due1) - day1, 300, "the pinned level-1 distance");
        assert!(
            (1 << 8..1 << 16).contains(&(u64::from(due1) - day1)),
            "legal level-1 residency from the actual distance"
        );
        assert_eq!(
            compact_residency(&wheel1, 9),
            [1, 0],
            "the entry resides only in the compact levels"
        );
        assert_eq!(
            wheel1
                .level1
                .iter()
                .flat_map(|bucket| bucket.iter())
                .filter(|&&event| microbiome_due_pair(event) == 9)
                .count(),
            1,
            "the entry resides in level 1"
        );
        assert!(
            day1 <= u64::from(due1),
            "observation day is at or before the due day"
        );
        let candidate1 = ((day1 as u32) & !0xFFFF) | u32::from((due1 & 0xFFFF) as u16);
        assert_eq!(candidate1, 264, "the pinned aligned level-1 candidate");
        assert!(
            candidate1 < day1 as u32,
            "the candidate precedes observation solely because due crosses the 65,536 modulus"
        );
        assert_eq!(
            candidate1.checked_add(1 << 16),
            Some(due1),
            "exactly one checked modulus addition reconstructs the original due"
        );
        assert_eq!(
            wheel1
                .projected_entries_for_test(day1)
                .into_iter()
                .filter(|&(pair, ..)| pair == 9)
                .collect::<Vec<_>>(),
            vec![(9, 65_800, 3)],
            "level 1 reconstructs the legal wrapped due with exact pair/generation"
        );

        // Level 2: separate fresh wheel, distance 150,000 < 2^24.
        let mut wheel2 = MicrobiomeEventWheel::new();
        let (day2, due2) = (16_700_000u64, 16_850_000u32);
        wheel2.schedule_versioned(11, due2, day2, 4);
        assert_eq!(
            u64::from(due2) - day2,
            150_000,
            "the pinned level-2 distance"
        );
        assert!(
            (1 << 16..1 << 24).contains(&(u64::from(due2) - day2)),
            "legal level-2 residency from the actual distance"
        );
        assert_eq!(
            wheel2
                .level2
                .iter()
                .flat_map(|bucket| bucket.iter())
                .filter(|&&event| microbiome_due_pair(event) == 11)
                .count(),
            1,
            "the entry resides in level 2"
        );
        assert_eq!(
            compact_residency(&wheel2, 11),
            [1, 0],
            "the entry resides only in the compact levels, never in level 3"
        );
        assert!(
            day2 <= u64::from(due2),
            "observation day is at or before the due day"
        );
        let compact_low2 = (((due2 >> 16) & 0xFF) << 16) | u32::from((due2 & 0xFFFF) as u16);
        assert_eq!(compact_low2, 72_784, "the pinned compact low bits");
        let candidate2 = ((day2 as u32) & !0xFF_FFFF) | compact_low2;
        assert_eq!(candidate2, 72_784, "the pinned aligned level-2 candidate");
        assert!(
            candidate2 < day2 as u32,
            "the candidate precedes observation solely because due crosses the 16,777,216 modulus"
        );
        assert_eq!(
            candidate2.checked_add(1 << 24),
            Some(due2),
            "exactly one checked modulus addition reconstructs the original due"
        );
        assert_eq!(
            wheel2
                .projected_entries_for_test(day2)
                .into_iter()
                .filter(|&(pair, ..)| pair == 11)
                .collect::<Vec<_>>(),
            vec![(11, 16_850_000, 4)],
            "level 2 reconstructs the legal wrapped due with exact pair/generation"
        );

        // Level 3 retains the exact full-u32 due at any read day, with no
        // lift and no window dependence.
        let mut wheel3 = MicrobiomeEventWheel::new();
        wheel3.schedule_versioned(13, 20_000_000, 0, 6);
        for read_day in [250, 25_000_000, 3_000_000_000] {
            assert_eq!(
                wheel3
                    .projected_entries_for_test(read_day)
                    .into_iter()
                    .filter(|&(pair, ..)| pair == 13)
                    .collect::<Vec<_>>(),
                vec![(13, 20_000_000, 6)],
                "the level-3 far entry retains the exact full-u32 due at day {read_day}"
            );
        }

        // Repeated projection is nonmutating for every fresh witness wheel.
        for (wheel, day) in [
            (&wheel0, day0),
            (&wheel1, day1),
            (&wheel2, day2),
            (&wheel3, 250),
        ] {
            assert_eq!(
                wheel.projected_entries_for_test(day),
                wheel.projected_entries_for_test(day),
                "repeated projection is nonmutating"
            );
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[test]
    #[should_panic(expected = "v3 test wheel projection level-0 due lift overflow")]
    fn projected_entries_fail_closed_on_lift_overflow() {
        let mut wheel = MicrobiomeEventWheel::new();
        // Malformed, invariant-violating state constructed DIRECTLY, never
        // through the real scheduler: no legal representable future due can
        // overflow its required one-window lift, so the scheduler is never
        // asked to place an already-past event. The observation day is below
        // u32::MAX; the aligned candidate precedes it and its single checked
        // modulus addition cannot be represented.
        let malformed_low_bits = 6u16;
        wheel
            .level0
            .get_mut(usize::from(malformed_low_bits))
            .expect("the pinned level-0 bucket exists")
            .push(pack_versioned_wheel_event(9, 1, malformed_low_bits));
        let observation_day = 0xFFFF_FF80u64;
        let candidate = ((observation_day as u32) & !0xFF) | u32::from(malformed_low_bits);
        assert_eq!(candidate, 0xFFFF_FF06, "the malformed aligned candidate");
        assert!(candidate < observation_day as u32);
        assert!(
            candidate.checked_add(1 << 8).is_none(),
            "malformed compact due lift overflow"
        );
        let _ = wheel.projected_entries_for_test(observation_day);
    }

    #[test]
    fn scheduling_the_unscheduled_sentinel_stores_no_record() {
        // The unscheduled sentinel passes through the real scheduler, which
        // must decline to store anything; no fabricated sentinel event is
        // ever constructed.
        let mut wheel = MicrobiomeEventWheel::new();
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        {
            wheel.schedule(17, MICROBIOME_EVENT_UNSCHEDULED, 0);
            assert!(
                wheel.projected_entries_for_test().is_empty(),
                "the real scheduler stores no record for the unscheduled sentinel"
            );
        }
        #[cfg(feature = "v3-versioned-pair-events")]
        {
            wheel.schedule_versioned(17, MICROBIOME_EVENT_UNSCHEDULED, 0, 1);
            assert!(
                wheel.projected_entries_for_test(0).is_empty(),
                "the real scheduler stores no record for the unscheduled sentinel"
            );
        }
    }

    #[test]
    fn compiled_probability_matches_daily_formula() {
        let program = MicrobiomeClearanceProgram::new(&[-2.0, -0.5], -0.01, -2.0);
        for bacteria in 0..2 {
            for duration in [0, 1, 17, 199, 200, 500] {
                let base = [-2.0, -0.5][bacteria];
                let expected = logistic(base + (duration as f64 * -0.01).max(-2.0));
                let actual = program.probability(bacteria, 1_000, 1_000 + duration);
                assert!((actual - expected).abs() <= 4.0 * f64::EPSILON);
                let odds = program.base_odds(bacteria, 1_000, 1_000 + duration);
                assert!((odds / (1.0 + odds) - expected).abs() <= 4.0 * f64::EPSILON);
            }
        }
    }

    #[test]
    fn scheduled_first_event_matches_repeated_daily_hazards() {
        let program = MicrobiomeClearanceProgram::new(&[-2.2], -0.01, -2.0);
        let samples = 200_000u64;
        let horizon = 20u64;
        let scheduled = (0..samples)
            .filter(|&seed| {
                program.schedule_on_or_after(0, 1_000, 1_000, seed) as u64 <= 1_000 + horizon
            })
            .count() as f64
            / samples as f64;
        let survival = (0..=horizon).fold(1.0, |survival, duration| {
            survival * (1.0 - program.probability(0, 1_000, 1_000 + duration))
        });
        let expected = 1.0 - survival;
        assert!((scheduled - expected).abs() < 0.004);
    }

    #[test]
    fn day_zero_acquisition_uses_the_duration_adjusted_formula() {
        let program = MicrobiomeClearanceProgram::new(&[-2.0], -0.01, -2.0);
        // Day zero is a valid acquisition day. A later
        // evaluation sees the full carried duration, exactly like any other
        // acquisition day.
        let expected = logistic(-2.0 + (30.0f64 * -0.01).max(-2.0));
        assert_eq!(program.probability(0, 0, 30).to_bits(), expected.to_bits());
        // Translation invariant: (acquired=0, current=N) == (acquired=K, current=K+N).
        assert_eq!(
            program.probability(0, 0, 30).to_bits(),
            program.probability(0, 1_000, 1_030).to_bits()
        );
        assert_eq!(
            program.base_odds(0, 0, 30).to_bits(),
            program.base_odds(0, 1_000, 1_030).to_bits()
        );
        // Same-day day-zero remains the base hazard (day <= acquired_day rule).
        let base = logistic(-2.0);
        assert_eq!(program.probability(0, 0, 0).to_bits(), base.to_bits());
        // A missing acquisition date uses the base hazard at any later day.
        assert_eq!(
            program
                .probability(0, MISSING_MICROBIOME_ACQUISITION_DAY, 30)
                .to_bits(),
            base.to_bits()
        );
        assert_eq!(
            program
                .base_odds(0, MISSING_MICROBIOME_ACQUISITION_DAY, 30)
                .to_bits(),
            program.base_odds(0, 0, 0).to_bits()
        );
        assert_ne!(
            program.probability(0, 0, 30).to_bits(),
            program
                .probability(0, MISSING_MICROBIOME_ACQUISITION_DAY, 30)
                .to_bits(),
            "day zero and missing must not share the base-hazard branch"
        );
    }

    #[test]
    fn new_acquisition_fast_path_eligibility_binds_its_boundaries() {
        assert!(
            new_acquisition_fast_path_eligible(200, 0, 1),
            "day zero is eligible for the survival fast path"
        );
        assert!(!new_acquisition_fast_path_eligible(
            200,
            MISSING_MICROBIOME_ACQUISITION_DAY,
            1
        ));
        assert!(
            !new_acquisition_fast_path_eligible(200, 0, 2),
            "a wrong first day is ineligible"
        );
        assert!(
            !new_acquisition_fast_path_eligible(200, 0, 0),
            "same-day is not after today"
        );
        assert!(
            !new_acquisition_fast_path_eligible(1, 0, 1),
            "a short duration cap is ineligible"
        );
        assert!(!new_acquisition_fast_path_eligible(0, 0, 1));
        assert!(new_acquisition_fast_path_eligible(200, 25_550, 25_551));
        assert!(!new_acquisition_fast_path_eligible(200, 25_550, 25_552));
    }

    #[test]
    fn scheduler_oracles_pin_day_zero_and_missing_branches() {
        let program = MicrobiomeClearanceProgram::new(&[-2.2], -0.01, -2.0);
        // Independently computed from the documented sampler math (an
        // offline IEEE-754 reference implementation of splitmix64 and the
        // exact hazard-prefix branches): day zero follows the duration
        // paths; missing follows the constant base-hazard paths.
        for (seed, day_zero_due, missing_due) in [(0xDEADu64, 59, 49), (7, 42, 38)] {
            assert_eq!(
                program.schedule_on_or_after(0, 0, 30, seed),
                day_zero_due,
                "day-zero acquisition must schedule through the duration path"
            );
            assert_eq!(
                program.schedule_on_or_after(0, MISSING_MICROBIOME_ACQUISITION_DAY, 30, seed),
                missing_due,
                "missing acquisition must schedule through the base-hazard path"
            );
        }
        for (seed, day_zero_due, missing_due) in [(0xDEADu64, 22, 20), (7, 10, 9)] {
            assert_eq!(
                program.schedule_new_acquisition_after_today(0, 0, 1, seed),
                day_zero_due,
                "day-zero acquisition must use the new-acquisition survival path"
            );
            assert_eq!(
                program.schedule_new_acquisition_after_today(
                    0,
                    MISSING_MICROBIOME_ACQUISITION_DAY,
                    1,
                    seed
                ),
                missing_due,
                "missing acquisition must fall back to the base-hazard path"
            );
        }
    }

    #[test]
    fn new_acquisition_sampler_matches_hazard_reference() {
        let program = MicrobiomeClearanceProgram::new(&[-5.0, -2.2, -0.5], -0.01, -2.0);
        for bacteria in 0..3 {
            for seed in 0..250_000u64 {
                assert_eq!(
                    program.schedule_new_acquisition_after_today(bacteria, 25_550, 25_551, seed),
                    program.schedule_on_or_after(bacteria, 25_550, 25_551, seed),
                    "bacteria={bacteria} seed={seed}"
                );
            }
        }
    }

    #[test]
    fn terminal_wheel_distinguishes_the_last_real_day_from_the_sentinel() {
        let last = MICROBIOME_EVENT_UNSCHEDULED - 1;
        for boundary in [last - 1, last] {
            let mut wheel = MicrobiomeEventWheel::new();
            wheel.set_final_day(boundary);
            for due in [last - 1, last, MICROBIOME_EVENT_UNSCHEDULED] {
                #[cfg(not(feature = "v3-versioned-pair-events"))]
                wheel.schedule(9, due, u64::from(last - 2));
                #[cfg(feature = "v3-versioned-pair-events")]
                wheel.schedule_versioned(9, due, u64::from(last - 2), 17);
            }
            let mut events = Vec::new();
            for day in last - 1..=boundary {
                wheel.take_due(u64::from(day), &mut events);
                assert_eq!(events.len(), 1);
                assert_eq!(microbiome_due_pair(events[0]), 9);
                #[cfg(feature = "v3-versioned-pair-events")]
                assert_eq!(microbiome_due_version(events[0]), 17);
            }
            wheel.assert_pristine();
        }
    }

    #[test]
    fn terminal_wheel_preserves_exact_delivery_order_through_the_final_day() {
        fn enqueue(wheel: &mut MicrobiomeEventWheel, pair: u32, due: u32, day: u64) {
            #[cfg(not(feature = "v3-versioned-pair-events"))]
            wheel.schedule(pair, due, day);
            #[cfg(feature = "v3-versioned-pair-events")]
            wheel.schedule_versioned(pair, due, day, day as u16);
        }

        let mut continuing = MicrobiomeEventWheel::new();
        let mut terminal = MicrobiomeEventWheel::new();
        terminal.set_final_day(65_538);
        let (mut expected, mut actual) = (Vec::new(), Vec::new());
        for day in 65_279..=65_538 {
            for wheel in [&mut continuing, &mut terminal] {
                if day == 65_279 {
                    // The distant entry aliases the level-2 bucket at rollover
                    // on the unversioned wheel. The sentinel is never queued.
                    enqueue(wheel, 5, 65_537 + (1 << 24), day);
                    enqueue(wheel, 2, 65_537, day);
                    enqueue(wheel, 7, 65_537, day);
                    enqueue(wheel, 8, 65_538, day);
                    enqueue(wheel, 9, 65_539, day);
                    enqueue(wheel, 10, u32::MAX, day);
                }
                if day == 65_534 {
                    // These near entries precede the cascade, including a
                    // repeated key and day that must retain its position.
                    enqueue(wheel, 7, 65_537, day);
                    enqueue(wheel, 3, 65_537, day);
                }
            }
            continuing.take_due(day, &mut expected);
            terminal.take_due(day, &mut actual);
            assert_eq!(actual, expected, "day {day}");
            let pairs = actual.iter().copied().map(microbiome_due_pair);
            match day {
                65_537 => assert!(pairs.eq([7, 3, 2, 7])),
                65_538 => assert!(pairs.eq([8])),
                _ => assert!(actual.is_empty()),
            }
        }
        terminal.assert_pristine();
        continuing.take_due(65_539, &mut expected);
        assert_eq!(expected.len(), 1);
        assert_eq!(microbiome_due_pair(expected[0]), 9);
    }

    #[test]
    fn timing_wheel_cascades_all_levels_on_exact_days() {
        let mut wheel = MicrobiomeEventWheel::new();
        let mut due = Vec::new();
        for (pair, day) in [(3, 7), (5, 300), (9, 70_000)] {
            #[cfg(not(feature = "v3-versioned-pair-events"))]
            wheel.schedule(pair, day, 0);
            #[cfg(feature = "v3-versioned-pair-events")]
            wheel.schedule_versioned(pair, day, 0, pair as u16 + 1);
        }
        for day in 0..=70_000 {
            wheel.take_due(day, &mut due);
            match day {
                7 => assert_eq!(
                    due.iter()
                        .copied()
                        .map(microbiome_due_pair)
                        .collect::<Vec<_>>(),
                    [3]
                ),
                300 => assert_eq!(
                    due.iter()
                        .copied()
                        .map(microbiome_due_pair)
                        .collect::<Vec<_>>(),
                    [5]
                ),
                70_000 => assert_eq!(
                    due.iter()
                        .copied()
                        .map(microbiome_due_pair)
                        .collect::<Vec<_>>(),
                    [9]
                ),
                _ => assert!(due.is_empty()),
            }
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[test]
    fn versioned_wheel_preserves_generation_and_can_purge_wrapped_pairs() {
        let mut wheel = MicrobiomeEventWheel::new();
        let mut due = Vec::new();
        wheel.schedule_versioned(7, 3, 0, 11);
        wheel.schedule_versioned(7, 70_000, 0, 12);
        wheel.schedule_versioned(9, 3, 0, 21);
        wheel.remove_pair(7);
        for day in 0..=70_000 {
            wheel.take_due(day, &mut due);
            if day == 3 {
                assert_eq!(due, [pack_versioned_due_event(9, 21)]);
            } else {
                assert!(due.is_empty());
            }
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[test]
    fn versioned_event_records_have_the_intended_abi_footprint() {
        assert_eq!(std::mem::size_of::<MicrobiomeStoredEvent>(), 8);
        assert_eq!(std::mem::align_of::<MicrobiomeStoredEvent>(), 8);
        assert_eq!(std::mem::size_of::<MicrobiomeFarWheelEvent>(), 12);
        assert_eq!(std::mem::align_of::<MicrobiomeFarWheelEvent>(), 4);
        assert_eq!(std::mem::size_of::<MicrobiomeDueEvent>(), 8);
        assert_eq!(std::mem::align_of::<MicrobiomeDueEvent>(), 8);
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    #[test]
    fn versioned_wheel_retains_full_u32_days_through_the_far_level() {
        let mut wheel = MicrobiomeEventWheel::new();
        let mut due_events = Vec::new();
        let due = u32::MAX - 3;
        wheel.schedule_versioned(17, due, 0, 29);

        let level3_day = due & !((1 << (3 * WHEEL_BITS)) - 1);
        wheel.take_due(level3_day as u64, &mut due_events);
        assert!(due_events.is_empty());
        let level2_day = due & !((1 << (2 * WHEEL_BITS)) - 1);
        wheel.take_due(level2_day as u64, &mut due_events);
        assert!(due_events.is_empty());
        let level1_day = due & !WHEEL_MASK;
        wheel.take_due(level1_day as u64, &mut due_events);
        assert!(due_events.is_empty());
        wheel.take_due(due as u64, &mut due_events);
        assert_eq!(due_events, [pack_versioned_due_event(17, 29)]);
    }
}
