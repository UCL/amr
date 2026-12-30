//! External treatment has its own indications and dates, but no separate
//! pharmacology. Every person/drug has exactly one physical exposure.
use super::*;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};

pub(crate) const KINDS: [&str; 3] = ["h_pylori", "ds_tb", "rr_tb"];
pub(crate) const DRUGS: [&str; 12] = [
    "amoxicillin",
    "clarithromycin",
    "metronidazole",
    "tetracycline",
    "furazolidone",
    "levofloxacin",
    "rifampicin",
    "amikacin",
    "ciprofloxacin",
    "ofloxacin",
    "linezolid",
    "moxifloxacin",
];
const REGIONS: [&str; 6] = [
    "north_america",
    "south_america",
    "africa",
    "asia",
    "europe",
    "oceania",
];
// Ratios relative to ages 15-59. These and calendar/mixture weights are
// provisional structural assumptions, not estimates of individual need.
const AGE: [[f64; 3]; 3] = [[0.06, 1.0, 1.6], [0.3, 1.0, 1.3], [0.08, 1.0, 0.8]];

pub(crate) struct ExternalProgram {
    pub(crate) enabled: bool,
    rates: [[f64; 6]; 3],
    days: [u32; 3],
    pub(crate) drugs: [usize; 12],
}

impl ExternalProgram {
    pub(super) fn new(store: &ParameterStore) -> Self {
        Self {
            enabled: store.required_numeric("external_treatment_enabled") == 1.0,
            rates: KINDS.map(|name| {
                REGIONS
                    .map(|region| store.required_numeric(&format!("external_{name}_rate_{region}")))
            }),
            days: [
                "external_h_pylori_days",
                "external_ds_tb_days",
                "external_rr_tb_injectable_days",
            ]
            .map(|key| store.required_numeric(key) as u32),
            drugs: DRUGS.map(|name| DRUG_SHORT_NAMES.iter().position(|&d| d == name).unwrap()),
        }
    }

    pub(super) fn identity(
        &self,
        id: &mut crate::engine_v3::compiled_identity::CanonicalComponentBuilder,
    ) {
        if self.enabled {
            // Version 2 uses the documented age column order.
            id.u32("external.rules_version", 2);
            id.f64_slice("external.starts_per_100k", self.rates.as_flattened());
            id.f64_slice("external.relative_age_rates", AGE.as_flattened());
            id.u32_slice("external.component_days", &self.days);
            id.usize_slice("external.drugs", &self.drugs);
        }
    }

    fn uptake(kind: usize, year: u64) -> f64 {
        match kind {
            0 => match year {
                ..1990 => 0.0,
                1990..=1999 => 0.25,
                2000..=2012 => 0.65,
                _ => 1.0,
            },
            1 => match year {
                ..1966 => 0.0,
                1966..=1979 => 0.15,
                1980..=1999 => 0.55,
                2000..=2009 => 0.8,
                _ => 1.0,
            },
            _ => match year {
                ..1987 => 0.0,
                1987..=1999 => 0.05,
                2000..=2009 => 0.2,
                2010..=2019 => 0.65,
                _ => 1.0,
            },
        }
    }

    pub(crate) fn daily_rate(&self, kind: usize, region: usize, age_days: u32, year: u64) -> f64 {
        let band = if age_days < 15 * 365 {
            0
        } else if age_days < 60 * 365 {
            1
        } else {
            2
        };
        self.rates[kind][region] * AGE[kind][band] * Self::uptake(kind, year) / 36_500_000.0
    }

    /// Sparse independent Bernoulli proposals. Rejection by age and region
    /// does not depend on treatment eligibility in ordinary clinical care.
    pub(crate) fn proposals(
        &self,
        kind: usize,
        year: u64,
        people: usize,
        mut draw: u64,
        mut accept: impl FnMut(usize, f64, u64),
    ) {
        let max = self.rates[kind].into_iter().fold(0.0, f64::max)
            * AGE[kind].into_iter().fold(0.0, f64::max)
            * Self::uptake(kind, year)
            / 36_500_000.0;
        if !self.enabled || max <= 0.0 {
            return;
        }
        let mut i = geometric_failures(draw, max);
        while i < people {
            accept(i, max, splitmix64(draw ^ 0x16B5_DB6A_BB4F_2953));
            draw = splitmix64(draw);
            i = i
                .saturating_add(1)
                .saturating_add(geometric_failures(draw, max));
        }
    }

    // Only the components in the 62-drug inventory are represented. The
    // interval for each is [start, end). No unmodelled agents are simulated.
    pub(crate) fn components(
        &self,
        kind: usize,
        region: usize,
        day: u64,
        allergy: bool,
        draw: u64,
    ) -> Vec<(usize, u32)> {
        let year = 1930 + day / 365;
        let u = unit_f64(draw);
        let v = unit_f64(splitmix64(draw));
        let mut parts = Vec::with_capacity(3);
        let mut add = |name: &str, days: u32| {
            let index = DRUGS.iter().position(|&d| d == name).unwrap();
            parts.push((self.drugs[index], days));
        };
        match kind {
            0 => {
                let days = if year < 2000 {
                    7
                } else if year < 2013 {
                    10
                } else {
                    self.days[0]
                };
                let bismuth_share = if year < 2000 {
                    0.10
                } else if year < 2013 {
                    0.15
                } else if year < 2022 {
                    0.25
                } else {
                    0.45
                };
                if allergy || u < bismuth_share {
                    add("tetracycline", days);
                    add("metronidazole", days);
                } else {
                    add("amoxicillin", days);
                    if matches!(region, 1 | 3) && v < 0.10 {
                        add("furazolidone", days);
                    } else if year >= 2000 && v > 0.92 {
                        add("levofloxacin", days);
                    } else if v < 0.30 {
                        add("metronidazole", days);
                    } else {
                        add("clarithromycin", days);
                        if year >= 2010 && v < 0.55 {
                            add("metronidazole", days);
                        }
                    }
                }
            }
            1 => add("rifampicin", self.days[1]),
            _ => {
                // Short-regimen share among RR-TB starts, not all TB cases.
                let short = match year {
                    ..2022 => 0.0,
                    2022 => 0.01,
                    2023 => 0.03,
                    2024 => 0.18,
                    _ => 0.42,
                };
                let days = if u < short {
                    180
                } else if year >= 2016 && u < short + 0.12 {
                    270
                } else {
                    540
                };
                if year < 2000 {
                    add(
                        if year >= 1990 && v < 0.65 {
                            "ofloxacin"
                        } else {
                            "ciprofloxacin"
                        },
                        days,
                    );
                } else {
                    add(
                        if (days == 180 && year < 2025) || v < 0.4 {
                            "moxifloxacin"
                        } else {
                            "levofloxacin"
                        },
                        days,
                    );
                }
                if year < 2019 || (days == 540 && v < 0.08) {
                    add("amikacin", self.days[2].min(days));
                } else if days != 270 || v < 0.5 {
                    add("linezolid", 180.min(days));
                }
            }
        }
        parts
    }
}

#[derive(Default)]
struct Member {
    masks: [u64; 3],
    // Components held exclusively by external indications.
    exclusive: u64,
}
impl Member {
    fn union(&self) -> u64 {
        self.masks[0] | self.masks[1] | self.masks[2]
    }
}

#[derive(Default)]
pub(crate) struct ExternalCourses {
    members: HashMap<u32, Member>,
    ends: BinaryHeap<Reverse<(u64, u32, u8, u8)>>,
}

impl TreatmentExposureStore {
    #[inline]
    pub(crate) fn ordinary_mask(&self, p: usize) -> u64 {
        let current = self.current_mask(p);
        if current == 0 {
            return 0;
        }
        self.external
            .members
            .get(&(p as u32))
            .map_or(current, |m| current & !m.exclusive)
    }

    pub(crate) fn external_masks(&self, p: usize) -> [u64; 3] {
        self.external
            .members
            .get(&(p as u32))
            .map_or([0; 3], |m| m.masks)
    }

    pub(crate) fn external_allowed(&self, p: usize, k: usize) -> bool {
        let m = self.external_masks(p);
        if k == 0 {
            m[0] == 0
        } else {
            m[1] | m[2] == 0
        }
    }

    pub(crate) fn begin_external(
        &mut self,
        p: usize,
        k: usize,
        d: usize,
        day: u32,
        days: u32,
        level: f64,
    ) -> bool {
        let bit = drug_bit(d);
        let started = !self.has_current_drug(p, d);
        let m = self.external.members.entry(p as u32).or_default();
        assert_eq!(m.masks[k] & bit, 0);
        m.masks[k] |= bit;
        self.external.ends.push(Reverse((
            u64::from(day) + u64::from(days),
            p as u32,
            k as u8,
            d as u8,
        )));
        if started {
            m.exclusive |= bit;
            self.start_physical(p, d, day, level, TreatmentUseContext::None);
        }
        started
    }

    /// When an acute indication joins a pre-existing exposure its clock and
    /// prescribing context start now. The physical start and dose stay intact.
    pub(super) fn join_ordinary(
        &mut self,
        p: usize,
        d: usize,
        day: u32,
        context: TreatmentUseContext,
    ) {
        let i = self.find_record(p, d).expect("current external drug") as usize;
        self.external
            .members
            .get_mut(&(p as u32))
            .unwrap()
            .exclusive &= !drug_bit(d);
        self.record_last_start_day[i] = day;
        if let Some(ctx) = self.record_context.as_mut() {
            ctx[i] = context;
        }
    }

    pub(super) fn retain_external(&mut self, p: usize, d: usize) -> bool {
        if let Some(m) = self.external.members.get_mut(&(p as u32)) {
            let bit = drug_bit(d);
            if m.union() & bit != 0 {
                m.exclusive |= bit;
                let i = self.find_record(p, d).unwrap() as usize;
                if let Some(ctx) = self.record_context.as_mut() {
                    ctx[i] = TreatmentUseContext::None;
                }
                return true;
            }
        }
        false
    }

    // Toxicity cancels all indications for a physical drug. Remove its due
    // records so they cannot end a later course after the avoidance period.
    pub(super) fn cancel_external(&mut self, p: usize, d: usize) {
        if let Some(m) = self.external.members.get_mut(&(p as u32)) {
            let bit = drug_bit(d);
            if m.union() & bit == 0 {
                return;
            }
            for mask in &mut m.masks {
                *mask &= !bit;
            }
            m.exclusive &= !bit;
            if m.union() == 0 {
                self.external.members.remove(&(p as u32));
            }
            self.external
                .ends
                .retain(|Reverse((_, person, _, drug))| *person != p as u32 || *drug != d as u8);
        }
    }

    /// Return only actual physical withdrawals to the current-state counters.
    pub(crate) fn expire_external(&mut self, day: u64) -> Option<(usize, usize)> {
        while let Some(&Reverse((end, p, k, d))) = self.external.ends.peek() {
            if end > day {
                break;
            }
            self.external.ends.pop();
            let Some(m) = self.external.members.get_mut(&p) else {
                continue;
            };
            let bit = drug_bit(d as usize);
            m.masks[k as usize] &= !bit;
            let withdraw = m.exclusive & bit != 0 && m.union() & bit == 0;
            if withdraw {
                m.exclusive &= !bit;
            }
            if m.union() == 0 {
                self.external.members.remove(&p);
            }
            if withdraw {
                self.stop_physical(p as usize, d as usize)
                    .expect("expired drug is active");
                return Some((p as usize, d as usize));
            }
        }
        None
    }

    pub(crate) fn external_people(&self) -> impl Iterator<Item = (usize, [u64; 3], u64)> + '_ {
        self.external
            .members
            .iter()
            .map(|(&p, m)| (p as usize, m.masks, m.exclusive))
    }

    pub(super) fn forget_external(&mut self, p: usize) {
        // Slots of deceased people are never re-used. Ignore pending expiries.
        self.external.members.remove(&(p as u32));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn external_sharing_preserves_dose_and_independent_stops() {
        let mut s = TreatmentExposureStore::new(1);
        s.enable_context_tracking();
        assert!(s.begin_external(0, 0, 1, 10, 14, 1.0));
        assert_eq!(s.ordinary_mask(0), 0);
        assert_eq!(
            s.start_with_context(0, 1, 11, 2.0, TreatmentUseContext::Targeted),
            TreatmentStartOutcome::Started
        );
        let r = s.records_for_person(0).next().unwrap();
        assert_eq!(
            (r.level, r.current_start_day, r.last_start_day, r.context),
            (1.0, 10, 11, TreatmentUseContext::Targeted)
        );
        assert!(s.stop(0, 1).is_some());
        assert!(s.has_current_drug(0, 1));
        assert_eq!(s.ordinary_mask(0), 0);
        assert_eq!(s.expire_external(23), None);
        assert_eq!(s.expire_external(24), Some((0, 1)));
        assert_eq!(s.current_mask(0), 0);
        s.start(0, 1, 25, 1.0);
        assert!(!s.begin_external(0, 0, 1, 26, 2, 2.0));
        assert_eq!(s.expire_external(28), None);
        assert_eq!(s.current_mask(0), 2);
        assert_eq!(s.ordinary_mask(0), 2);
        s.assert_invariants();
    }

    #[test]
    fn external_cap_overlap_and_cancellation_are_independent() {
        let mut s = TreatmentExposureStore::new(1);
        s.begin_external(0, 0, 1, 1, 14, 1.0);
        s.begin_external(0, 2, 1, 2, 180, 1.0);
        s.begin_external(0, 2, 2, 2, 90, 1.0);
        assert!(!s.external_allowed(0, 1));
        for d in 3..6 {
            assert_eq!(s.start(0, d, 3, 1.0), TreatmentStartOutcome::Started);
        }
        assert_eq!(s.start(0, 6, 3, 1.0), TreatmentStartOutcome::AtCapacity);
        assert_eq!(s.current_count(0), 5);
        assert_eq!(s.expire_external(15), None);
        assert_eq!(s.external_masks(0), [0, 0, 6]);
        assert_eq!(s.expire_external(92), Some((0, 2)));
        let program = TreatmentProgram::from_default_store();
        s.stop_for_toxicity(0, 1, 94, &program).unwrap();
        assert_eq!(s.external_masks(0), [0; 3]);
        assert!(!s.has_current_drug(0, 1));
        s.begin_external(0, 2, 1, 150, 180, 1.0);
        assert_eq!(s.expire_external(182), None);
        assert!(s.has_current_drug(0, 1));
        s.suspend_person(0);
        assert_eq!(s.external_people().count(), 0);
        assert_eq!(s.expire_external(330), None);
    }

    #[test]
    fn external_proposals_are_reproducible_and_respect_the_off_switch() {
        let mut x = ExternalProgram::new(parameter_store());
        x.rates[1] = [100_000.0; 6];
        let candidates = |program: &ExternalProgram| {
            let mut result = Vec::new();
            program.proposals(1, 2025, 20_000, 17, |p, upper, draw| {
                assert!(program.daily_rate(1, 0, 65 * 365, 2025) <= upper);
                result.push((p, draw));
            });
            result
        };
        let first = candidates(&x);
        assert!(!first.is_empty());
        assert!(first.windows(2).all(|w| w[0].0 < w[1].0));
        assert_eq!(candidates(&x), first);
        x.enabled = false;
        assert!(candidates(&x).is_empty());
    }

    #[test]
    fn external_toxicity_removes_a_shared_course_completely() {
        let program = TreatmentProgram::from_default_store();
        let mut s = TreatmentExposureStore::new(1);
        s.start(0, 2, 1, 1.0);
        s.begin_external(0, 0, 2, 2, 14, 1.0);
        s.stop_for_toxicity(0, 2, 3, &program).unwrap();
        assert_eq!(s.ordinary_mask(0) | s.current_mask(0), 0);
        assert_eq!(s.external_masks(0), [0; 3]);
        assert_eq!(s.expire_external(16), None);
        assert_ne!(s.toxicity_avoid_mask(0) & 4, 0);
    }

    #[test]
    fn external_age_bands_follow_documented_boundaries() {
        let mut x = ExternalProgram::new(parameter_store());
        let boundaries = [(5_474, 0), (5_475, 1), (21_899, 1), (21_900, 2)];
        for (kind, factors) in AGE.iter().enumerate() {
            // Use a unit rate at full uptake so zero settings cannot mask a swap.
            x.rates[kind][0] = 1.0;
            for (age_days, column) in boundaries {
                assert_eq!(
                    x.daily_rate(kind, 0, age_days, 2025),
                    factors[column] / 36_500_000.0,
                    "kind {kind}, age {age_days} days"
                );
            }
        }
    }

    #[test]
    fn external_calendar_age_and_component_contract() {
        let program = TreatmentProgram::from_default_store();
        let x = &program.external;
        assert_eq!(x.daily_rate(0, 3, 30 * 365, 1989), 0.0);
        assert_eq!(x.daily_rate(1, 2, 30 * 365, 1965), 0.0);
        assert_eq!(x.daily_rate(2, 1, 30 * 365, 1986), 0.0);
        assert!(x.daily_rate(0, 3, 60 * 365, 2025) > x.daily_rate(0, 3, 10 * 365, 2025));
        for region in 0..6 {
            for k in 0..3 {
                for year in 1930..=2035 {
                    if x.daily_rate(k, region, 25 * 365, year) == 0.0 {
                        continue;
                    }
                    let day = (year - 1930) * 365;
                    for draw in [0, 1 << 60, 1 << 63, u64::MAX] {
                        let parts = x.components(k, region, day, false, draw);
                        assert!(!parts.is_empty() && parts.len() <= 3);
                        for (d, n) in parts {
                            assert!(n > 0 && u64::from(program.drug_introduction_day[d]) <= day);
                        }
                    }
                }
            }
        }
        assert!(x
            .components(0, 1, 34000, true, u64::MAX)
            .iter()
            .all(|&(d, _)| DRUG_SHORT_NAMES[d] != "amoxicillin"));
    }
}
