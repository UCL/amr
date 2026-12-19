const NO_RECORD: u32 = u32::MAX;

/// Missing infection-start marker for post-infection records. Day zero
/// is a valid infection day (official `d4f9a953903e8eb5f957d73dfda711f22abefab2`),
/// so only this dedicated maximum-date sentinel means "no recorded date".
/// It is deliberately separate from `NO_RECORD`, the index sentinel.
pub(crate) const MISSING_INFECTION_START_DAY: u32 = u32::MAX;

/// The store and runtime both apply `max(0)` to evaluation delays. This
/// keeps each worker's effective delay within the reserved horizon.
pub(crate) fn normalized_post_infection_evaluation_days(evaluation_days: i32) -> u32 {
    evaluation_days.max(0) as u32
}

/// Validate the schedule before mutation and return `(start_day, due_day)`.
/// Day zero is a valid start. Reject the missing-start sentinel and additions
/// that overflow. A due date of exactly `u32::MAX` is valid.
pub(crate) fn validate_infection_start_day(infection_day: u64, evaluation_days: u32) -> (u32, u32) {
    let start_day = u32::try_from(infection_day).unwrap_or_else(|_| {
        panic!("v3 post-infection start-day conversion: {infection_day} exceeds u32")
    });
    assert!(
        start_day != MISSING_INFECTION_START_DAY,
        "v3 post-infection missing-start guard: infection day cannot encode \
         the missing-start sentinel"
    );
    let due_day = start_day.checked_add(evaluation_days).unwrap_or_else(|| {
        panic!(
            "v3 post-infection due-day overflow: start {infection_day} plus \
             evaluation delay {evaluation_days} exceeds u32"
        )
    });
    (start_day, due_day)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ScheduledEvaluation {
    record: u32,
    generation: u32,
    day: u32,
}

/// Sparse retained person-bacterium history with a fixed-delay timing wheel.
/// A new infection invalidates any older pending evaluation for the same pair
/// by advancing its generation.
pub(crate) struct PostInfectionEvaluationStore {
    evaluation_days: u32,
    head_by_person: Vec<u32>,
    record_person: Vec<u32>,
    record_bacteria: Vec<u8>,
    record_infection_start_day: Vec<u32>,
    record_result: Vec<i8>,
    record_generation: Vec<u32>,
    record_next: Vec<u32>,
    wheel: Vec<Vec<ScheduledEvaluation>>,
    evaluated_today: Vec<u32>,
}

impl PostInfectionEvaluationStore {
    pub(crate) fn new(people: usize, evaluation_days: i32) -> Self {
        let evaluation_days = normalized_post_infection_evaluation_days(evaluation_days);
        Self {
            evaluation_days,
            head_by_person: vec![NO_RECORD; people],
            record_person: Vec::new(),
            record_bacteria: Vec::new(),
            record_infection_start_day: Vec::new(),
            record_result: Vec::new(),
            record_generation: Vec::new(),
            record_next: Vec::new(),
            wheel: (0..evaluation_days as usize + 1)
                .map(|_| Vec::new())
                .collect(),
            evaluated_today: Vec::new(),
        }
    }

    pub(crate) fn evaluation_days(&self) -> u32 {
        self.evaluation_days
    }

    pub(crate) fn record_count(&self) -> usize {
        self.record_person.len()
    }

    pub(crate) fn assert_pristine(&self, people: usize) {
        assert_eq!(self.head_by_person.len(), people);
        assert!(self.head_by_person.iter().all(|&head| head == NO_RECORD));
        assert!(self.record_person.is_empty());
        assert!(self.record_bacteria.is_empty());
        assert!(self.record_infection_start_day.is_empty());
        assert!(self.record_result.is_empty());
        assert!(self.record_generation.is_empty());
        assert!(self.record_next.is_empty());
        assert_eq!(self.wheel.len(), self.evaluation_days as usize + 1);
        assert!(self.wheel.iter().all(Vec::is_empty));
        assert!(self.evaluated_today.is_empty());
    }

    pub(crate) fn schedule(&mut self, person: usize, bacteria: usize, infection_day: u64) {
        // Use the same immutable date check as the route guards before any
        // record lookup, allocation, write, reset, generation change or wheel
        // mutation. A rejected schedule must leave all state intact.
        let (infection_day, day) =
            validate_infection_start_day(infection_day, self.evaluation_days);
        let record = self
            .find_record(person, bacteria)
            .unwrap_or_else(|| self.allocate_record(person, bacteria));
        let idx = record as usize;
        self.record_infection_start_day[idx] = infection_day;
        self.record_result[idx] = -1;
        self.record_generation[idx] = self.record_generation[idx].wrapping_add(1);
        let bucket = day as usize % self.wheel.len();
        self.wheel[bucket].push(ScheduledEvaluation {
            record,
            generation: self.record_generation[idx],
            day,
        });
    }

    /// Inspect the scheduled start day and generation for a pair so tests can
    /// check date changes and invalidation without consuming the wheel.
    #[cfg(test)]
    pub(crate) fn scheduled_start_day_and_generation(
        &self,
        person: usize,
        bacteria: usize,
    ) -> Option<(u32, u32)> {
        let record = self.find_record(person, bacteria)?;
        let idx = record as usize;
        Some((
            self.record_infection_start_day[idx],
            self.record_generation[idx],
        ))
    }

    /// Snapshot pending wheel entries as `(person, bacterium, start_day,
    /// due_day, generation)` tuples in lexicographic order. Keep duplicates and
    /// stale generations. Resolve person and bacterium
    /// through each event's record; even a stale entry's start day is
    /// derived by checked `due_day - evaluation_days` (never from the
    /// current record, which belongs to the superseding generation). Fails
    /// closed on an invalid record index or due-day underflow. No mutable
    /// access, buckets, record indices, capacities, or raw backing arrays
    /// are exposed.
    #[cfg(test)]
    pub(crate) fn projected_pending_entries_for_test(&self) -> Vec<(u32, u8, u32, u32, u32)> {
        let mut entries = Vec::new();
        for bucket in &self.wheel {
            for event in bucket {
                let idx = event.record as usize;
                assert!(
                    idx < self.record_person.len(),
                    "v3 post-infection wheel projection: invalid record index"
                );
                let start_day = event.day.checked_sub(self.evaluation_days).expect(
                    "v3 post-infection wheel projection: due-day underflow on stale start derivation",
                );
                entries.push((
                    self.record_person[idx],
                    self.record_bacteria[idx],
                    start_day,
                    event.day,
                    event.generation,
                ));
            }
        }
        entries.sort();
        entries
    }

    /// Return the current typed result for one person/bacterium
    /// pair, or `None` when the pair has no record.
    #[cfg(test)]
    pub(crate) fn result_for_test(&self, person: usize, bacteria: usize) -> Option<i8> {
        self.find_record(person, bacteria)
            .map(|record| self.record_result[record as usize])
    }

    pub(crate) fn evaluate_due<F>(&mut self, day: u64, mut drug_used_since: F) -> (u64, u64)
    where
        F: FnMut(usize, u32) -> Option<bool>,
    {
        let day: u32 = day
            .try_into()
            .expect("v3 post-infection evaluation day exceeds u32");
        self.evaluated_today.clear();
        let bucket_idx = day as usize % self.wheel.len();
        let mut pending = std::mem::take(&mut self.wheel[bucket_idx]);
        let mut evaluated = 0u64;
        let mut used = 0u64;
        for event in pending.drain(..) {
            if event.day > day {
                self.wheel[bucket_idx].push(event);
                continue;
            }
            let idx = event.record as usize;
            if event.day != day
                || self.record_generation[idx] != event.generation
                || self.record_result[idx] != -1
                || self.record_infection_start_day[idx].saturating_add(self.evaluation_days) != day
            {
                continue;
            }
            let person = self.record_person[idx] as usize;
            let Some(result) = drug_used_since(person, self.record_infection_start_day[idx]) else {
                continue;
            };
            self.record_result[idx] = i8::from(result);
            self.evaluated_today.push(event.record);
            evaluated += 1;
            used += u64::from(result);
        }
        (evaluated, used)
    }

    #[cfg(any(test, debug_assertions))]
    pub(crate) fn assert_invariants(&self) {
        let mut reachable = vec![false; self.record_person.len()];
        for person in 0..self.head_by_person.len() {
            let mut record = self.head_by_person[person];
            let mut bacteria_mask = 0u64;
            while record != NO_RECORD {
                let idx = record as usize;
                assert!(!reachable[idx]);
                assert_eq!(self.record_person[idx] as usize, person);
                let bit = 1u64 << self.record_bacteria[idx];
                assert_eq!(bacteria_mask & bit, 0);
                bacteria_mask |= bit;
                reachable[idx] = true;
                record = self.record_next[idx];
            }
        }
        assert!(reachable.into_iter().all(|value| value));
    }

    fn find_record(&self, person: usize, bacteria: usize) -> Option<u32> {
        let mut record = self.head_by_person[person];
        while record != NO_RECORD {
            let idx = record as usize;
            if self.record_bacteria[idx] as usize == bacteria {
                return Some(record);
            }
            record = self.record_next[idx];
        }
        None
    }

    fn allocate_record(&mut self, person: usize, bacteria: usize) -> u32 {
        let record: u32 = self
            .record_person
            .len()
            .try_into()
            .expect("v3 post-infection record index overflow");
        self.record_person.push(
            person
                .try_into()
                .expect("v3 post-infection person index exceeds u32"),
        );
        self.record_bacteria.push(
            bacteria
                .try_into()
                .expect("v3 post-infection bacteria index exceeds u8"),
        );
        self.record_infection_start_day
            .push(MISSING_INFECTION_START_DAY);
        self.record_result.push(-1);
        self.record_generation.push(0);
        self.record_next.push(self.head_by_person[person]);
        self.head_by_person[person] = record;
        record
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn timing_wheel_invalidates_superseded_infections_and_fires_exact_day() {
        let mut store = PostInfectionEvaluationStore::new(4, 7);
        store.schedule(1, 3, 100);
        store.schedule(2, 3, 101);
        store.schedule(1, 3, 104);
        for day in 100..107 {
            assert_eq!(
                store.evaluate_due(day, |_person, _start| Some(true)),
                (0, 0)
            );
        }
        assert_eq!(
            store.evaluate_due(107, |_person, _start| Some(true)),
            (0, 0)
        );
        assert_eq!(
            store.evaluate_due(108, |_person, _start| Some(false)),
            (1, 0)
        );
        assert_eq!(
            store.evaluate_due(109, |_person, _start| Some(true)),
            (0, 0)
        );
        assert_eq!(
            store.evaluate_due(110, |_person, _start| Some(true)),
            (0, 0)
        );
        assert_eq!(
            store.evaluate_due(111, |person, start| Some(person == 1 && start == 104)),
            (1, 1)
        );
        store.assert_invariants();
    }

    #[test]
    fn zero_delay_evaluates_after_same_day_schedule() {
        let mut store = PostInfectionEvaluationStore::new(1, 0);
        store.schedule(0, 0, 25);
        assert_eq!(
            store.evaluate_due(25, |_person, start| Some(start == 25)),
            (1, 1)
        );
    }

    #[test]
    fn day_zero_infection_fires_exactly_at_the_configured_delay() {
        let mut store = PostInfectionEvaluationStore::new(2, 7);
        store.schedule(0, 0, 0);
        for day in 0..7 {
            assert_eq!(
                store.evaluate_due(day, |_person, _start| Some(true)),
                (0, 0),
                "day-zero infection must not fire before day seven (day {day})"
            );
        }
        assert_eq!(
            store.evaluate_due(7, |_person, start| Some(start == 0)),
            (1, 1),
            "day-zero infection must fire exactly on day seven reporting start zero"
        );
        assert_eq!(store.evaluate_due(8, |_person, _start| Some(true)), (0, 0));
        store.assert_invariants();
    }

    #[test]
    fn zero_delay_day_zero_evaluation_fires_same_day() {
        let mut store = PostInfectionEvaluationStore::new(1, 0);
        store.schedule(0, 0, 0);
        assert_eq!(
            store.evaluate_due(0, |_person, start| Some(start == 0)),
            (1, 1)
        );
    }

    #[test]
    fn superseding_day_zero_infection_invalidates_the_older_event() {
        let mut store = PostInfectionEvaluationStore::new(1, 7);
        store.schedule(0, 0, 0);
        store.schedule(0, 0, 1);
        for day in 0..8 {
            assert_eq!(
                store.evaluate_due(day, |_person, _start| Some(true)),
                (0, 0),
                "the superseded day-zero event must never fire (day {day})"
            );
        }
        assert_eq!(
            store.evaluate_due(8, |_person, start| Some(start == 1)),
            (1, 1),
            "only the superseding infection fires, at its own delay"
        );
        store.assert_invariants();
    }

    #[test]
    fn unused_records_initialize_the_missing_start_day_sentinel() {
        let mut store = PostInfectionEvaluationStore::new(1, 7);
        let record = store.allocate_record(0, 0);
        assert_eq!(
            store.record_infection_start_day[record as usize], MISSING_INFECTION_START_DAY,
            "unused date storage must expose the dedicated missing-date sentinel"
        );
    }

    #[test]
    #[should_panic(expected = "v3 post-infection missing-start guard")]
    fn schedule_rejects_the_missing_date_sentinel() {
        let mut store = PostInfectionEvaluationStore::new(1, 7);
        store.schedule(0, 0, u64::from(MISSING_INFECTION_START_DAY));
    }

    #[test]
    fn schedule_accepts_the_day_before_the_terminal_guard() {
        let mut store = PostInfectionEvaluationStore::new(1, 0);
        // Normal-horizon behavior is preserved right up to the sentinel.
        store.schedule(0, 0, u64::from(MISSING_INFECTION_START_DAY) - 1);
        assert_eq!(
            store.evaluate_due(
                u64::from(MISSING_INFECTION_START_DAY) - 1,
                |_person, _start| { Some(true) }
            ),
            (1, 1)
        );
    }

    #[derive(Clone, Debug, PartialEq, Eq)]
    struct StoreSnapshot {
        head_by_person: Vec<u32>,
        record_person: Vec<u32>,
        record_bacteria: Vec<u8>,
        record_infection_start_day: Vec<u32>,
        record_result: Vec<i8>,
        record_generation: Vec<u32>,
        record_next: Vec<u32>,
        wheel: Vec<Vec<ScheduledEvaluation>>,
        evaluated_today: Vec<u32>,
        outer_capacities: [usize; 8],
        wheel_outer_capacity: usize,
        wheel_bucket_capacities: Vec<usize>,
    }

    fn snapshot(store: &PostInfectionEvaluationStore) -> StoreSnapshot {
        StoreSnapshot {
            head_by_person: store.head_by_person.clone(),
            record_person: store.record_person.clone(),
            record_bacteria: store.record_bacteria.clone(),
            record_infection_start_day: store.record_infection_start_day.clone(),
            record_result: store.record_result.clone(),
            record_generation: store.record_generation.clone(),
            record_next: store.record_next.clone(),
            wheel: store.wheel.clone(),
            evaluated_today: store.evaluated_today.clone(),
            outer_capacities: [
                store.head_by_person.capacity(),
                store.record_person.capacity(),
                store.record_bacteria.capacity(),
                store.record_infection_start_day.capacity(),
                store.record_result.capacity(),
                store.record_generation.capacity(),
                store.record_next.capacity(),
                store.evaluated_today.capacity(),
            ],
            wheel_outer_capacity: store.wheel.capacity(),
            wheel_bucket_capacities: store.wheel.iter().map(Vec::capacity).collect(),
        }
    }

    fn panic_message(error: Box<dyn std::any::Any + Send>) -> String {
        error
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| {
                error
                    .downcast_ref::<&'static str>()
                    .map(|text| text.to_string())
            })
            .unwrap_or_default()
    }

    fn assert_schedule_rejected_with(
        store: &mut PostInfectionEvaluationStore,
        day: u64,
        token: &str,
    ) {
        let before = snapshot(store);
        let result =
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| store.schedule(0, 0, day)));
        let error = result.expect_err("the invalid start must be rejected");
        let message = panic_message(error);
        assert!(
            message.contains(token),
            "panic message must contain {token:?}: {message}"
        );
        assert_eq!(
            snapshot(store),
            before,
            "the complete store state must be untouched after rejection"
        );
    }

    #[test]
    fn schedule_is_failure_atomic_for_missing_starts_and_due_overflow() {
        // Missing start on an empty store.
        let mut store = PostInfectionEvaluationStore::new(1, 7);
        assert_schedule_rejected_with(
            &mut store,
            u64::from(MISSING_INFECTION_START_DAY),
            "v3 post-infection missing-start guard",
        );
        // Due overflow on an empty store.
        assert_schedule_rejected_with(
            &mut store,
            u64::from(u32::MAX) - 6,
            "v3 post-infection due-day overflow",
        );
        // Over-u32 start conversion.
        assert_schedule_rejected_with(
            &mut store,
            u64::from(u32::MAX) + 1,
            "v3 post-infection start-day conversion",
        );

        // The same rejections on an existing valid schedule with nonzero
        // generation and non-default payload.
        let mut store = PostInfectionEvaluationStore::new(1, 7);
        store.schedule(0, 0, 100);
        assert_eq!(store.record_generation[0], 1);
        assert_eq!(store.record_infection_start_day[0], 100);
        assert_schedule_rejected_with(
            &mut store,
            u64::from(MISSING_INFECTION_START_DAY),
            "v3 post-infection missing-start guard",
        );
        assert_schedule_rejected_with(
            &mut store,
            u64::from(u32::MAX) - 6,
            "v3 post-infection due-day overflow",
        );
        // The existing valid schedule still fires at its own delay.
        assert_eq!(
            store.evaluate_due(107, |_person, start| Some(start == 100)),
            (1, 1)
        );
    }

    #[test]
    fn delay_seven_accepts_due_at_u32_max_and_rejects_one_beyond() {
        // Start u32::MAX - 7 with delay seven: the due day is u32::MAX, which
        // is a valid wheel day (the sentinel reserves stored START dates).
        let mut store = PostInfectionEvaluationStore::new(1, 7);
        store.schedule(0, 0, u64::from(u32::MAX) - 7);
        assert_eq!(
            store.evaluate_due(u64::from(u32::MAX), |_person, start| {
                Some(start == u32::MAX - 7)
            }),
            (1, 1),
            "a due day of u32::MAX itself remains valid and fires"
        );
        // Start u32::MAX - 6 with delay seven overflows the due day.
        assert_schedule_rejected_with(
            &mut store,
            u64::from(u32::MAX) - 6,
            "v3 post-infection due-day overflow",
        );
    }

    #[test]
    fn normalized_post_infection_evaluation_days_binds_literal_boundaries() {
        assert_eq!(normalized_post_infection_evaluation_days(-30), 0);
        assert_eq!(normalized_post_infection_evaluation_days(-1), 0);
        assert_eq!(normalized_post_infection_evaluation_days(0), 0);
        assert_eq!(normalized_post_infection_evaluation_days(1), 1);
        assert_eq!(normalized_post_infection_evaluation_days(7), 7);
        assert_eq!(
            normalized_post_infection_evaluation_days(i32::MAX),
            i32::MAX as u32
        );
        // The store constructor consumes the same centralized rule.
        let store = PostInfectionEvaluationStore::new(1, -5);
        assert_eq!(store.evaluation_days(), 0);
    }
}
