//! Clinical CDI and aggregate follow-up. These inputs are provisional.
//! The sampling bounds and the AVX-512 carriage kernel share the 3.0 limit.
use super::sti;
use crate::simulation::population::{
    drug_class_for_drug, DrugClass, BACTERIA_LIST, DRUG_SHORT_NAMES,
};
use std::collections::{HashMap, VecDeque};

pub(crate) const CDI: usize = 29;
pub(crate) const BIT: u64 = 1 << CDI;
pub(crate) const VAN: usize = 34;
pub(crate) const FID: usize = 48;
pub(crate) const MET: usize = 47;
pub(crate) const COURSE: u64 = 10;
pub(crate) const LIMIT: f64 = 3.;
pub(crate) const ORAL_WEIGHT: f64 = 1.;
const BASE: f64 = 0.003;
const EXTRA: f64 = 0.006;
pub(crate) const FOLLOW: u32 = 56;

pub(crate) fn identify(id: &mut super::compiled_identity::CanonicalComponentBuilder) {
    assert_eq!(BACTERIA_LIST[CDI], "clostridioides_difficile");
    assert_eq!(
        [VAN, FID, MET].map(|d| DRUG_SHORT_NAMES[d]),
        ["vancomycin", "fidaxomicin", "metronidazole"]
    );
    id.u32("cdi.rules", 1);
    id.f64_slice("cdi.recurrence", &[BASE, EXTRA]);
    id.u32("cdi.follow", FOLLOW);
    id.u32("cdi.course", COURSE as u32);
    id.f64("cdi.oral_weight", ORAL_WEIGHT);
}
pub(crate) fn carriage_effect(d: f64) -> f64 {
    if d.is_infinite() && d.is_sign_positive() {
        return LIMIT;
    }
    let d = d.max(0.);
    LIMIT * d / (LIMIT + d)
}

// Relative to the configured generic input. These ordinal bands are not
// epidemiological odds ratios. The full mapping is reviewed in the appendix.
pub(crate) fn disruption_weight(name: &str) -> f64 {
    match name {
        "retapamulin" => 0., // Inactive topical-only position.
        "fidaxomicin" | "fusidic_a" => 1. / 6.,
        "doxycycline"
        | "minocycline"
        | "tetracycline"
        | "nitrofurantoin"
        | "fosfomycin"
        | "gentamicin"
        | "tobramycin"
        | "amikacin"
        | "vancomycin"
        | "teicoplanin"
        | "dalbavancin"
        | "daptomycin"
        | "aztreonam"
        | "aztreonam_avibactam" => 0.5,
        "penicillin_g" | "ampicillin" | "amoxicillin" | "cephalexin" | "cefazolin"
        | "erythromycin" | "azithromycin" | "clarithromycin" | "trim_sulf" | "sulfanilamide"
        | "linezolid" | "tedizolid" | "quinu_dalfo" | "chloramphenicol" | "metronidazole"
        | "furazolidone" | "rifampicin" | "flucloxacillin" | "colistin" | "nalidixic_acid" => 1.,
        "piperacillin"
        | "ticarcillin"
        | "amoxicillin_clavulanate"
        | "piperacillin_tazobactam"
        | "ampicillin_sulbactam"
        | "ticarcillin_clavulanate"
        | "meropenem"
        | "imipenem_c"
        | "ertapenem"
        | "meropenem_vaborbactam"
        | "ciprofloxacin"
        | "levofloxacin"
        | "moxifloxacin"
        | "ofloxacin"
        | "tigecycline"
        | "ceftaroline"
        | "cefiderocol"
        | "ceftolozane_tazobactam"
        | "ceftazidime_avibactam" => 1.5,
        "clindamycin" | "cefuroxime" | "cefixime" | "ceftriaxone" | "ceftazidime" | "cefepime" => {
            2.
        }
        _ => panic!("missing disruption band for {name}"),
    }
}
pub(crate) fn oral_choice(known: u64, d: usize) -> bool {
    known & BIT != 0 && matches!(d, VAN | FID)
}

// A separate opportunity for renewed illness. It does not multiply the
// hospital term and does not require a positive carriage observation.
fn relapse_probability(elapsed: u32, d: f64) -> f64 {
    if !(1..=FOLLOW).contains(&elapsed) {
        return 0.;
    }
    let remaining = f64::from(FOLLOW + 1 - elapsed) / f64::from(FOLLOW);
    remaining * (BASE + EXTRA * carriage_effect(d) / LIMIT)
}

// Aggregate output only. Intervals count preceding days, never treatment
// initiated on the day of an outcome. Person-time is merged before summing.
pub(crate) const FIRST: u32 = sti::FIRST as u32;
pub(crate) const END: u32 = sti::END as u32;
pub(crate) const HISTORY: u32 = FIRST - 90;
const DRUGS: usize = DRUG_SHORT_NAMES.len();
const CLASSES: usize = DrugClass::NUM_CLASSES;
const GROUPS: usize = 1 + DRUGS + CLASSES;
const EX: usize = 96;
const LINKED: usize = EX + 4 * GROUPS;
pub(crate) const WIDTH: usize = LINKED + 2 * DRUGS;
#[derive(Clone, Debug)]
pub(crate) struct Summary(pub [u64; WIDTH]);
impl Default for Summary {
    fn default() -> Self {
        Self([0; WIDTH])
    }
}
impl Summary {
    pub(crate) fn merge(&mut self, worker: &Self) {
        for (a, b) in self.0.iter_mut().zip(&worker.0) {
            *a += *b;
        }
    }
}

#[derive(Default)]
struct Interval {
    drug: u8,
    start: u32,
    end: Option<u32>,
}
#[derive(Default)]
struct ExposureHistory {
    spells: HashMap<u32, Vec<Interval>>,
    expire: VecDeque<(u32, u32)>,
}
fn group(d: usize) -> [usize; 3] {
    [0, d + 1, 1 + DRUGS + drug_class_for_drug(d).index()]
}

impl ExposureHistory {
    fn start(&mut self, p: u32, d: usize, day: u32) {
        self.spells.entry(p).or_default().push(Interval {
            drug: d as u8,
            start: day,
            end: None,
        });
    }
    fn stop(&mut self, p: u32, d: usize, day: u32) {
        let Some(spells) = self.spells.get_mut(&p) else {
            return;
        };
        if let Some(last) = spells
            .iter_mut()
            .rev()
            .find(|x| x.drug as usize == d && x.end.is_none())
        {
            last.end = Some(day);
            self.expire.push_back((day + 90, p));
        }
    }
    fn outcomes(&self, p: u32, day: u32, v: &mut [u64; WIDTH]) {
        let Some(spells) = self.spells.get(&p) else {
            return;
        };
        let mut seen = [0u128; 2];
        for x in spells {
            if x.start >= day || x.end == Some(x.start) {
                continue;
            }
            for (i, days) in [30, 90].into_iter().enumerate() {
                if x.end.is_some_and(|end| end + days <= day) {
                    continue;
                }
                for k in group(x.drug as usize) {
                    if seen[i] & (1u128 << k) == 0 {
                        v[EX + 2 * i * GROUPS + k] += 1;
                        seen[i] |= 1u128 << k;
                    }
                }
            }
        }
    }
    // For treatment on [start,end), prior exposure on [start+1,end+lag).
    // Merge overlapping spells in start order for each drug, class and any use.
    fn close(spells: Vec<Interval>, stop: u32, v: &mut [u64; WIDTH]) {
        let mut last = [[FIRST; GROUPS]; 2];
        for x in spells {
            let end = x.end.unwrap_or(stop);
            if end <= x.start {
                continue;
            }
            for (i, lag) in [30, 90].into_iter().enumerate() {
                let to = (end + lag).min(stop);
                for k in group(x.drug as usize) {
                    let from = last[i][k].max(x.start + 1);
                    v[EX + (2 * i + 1) * GROUPS + k] += u64::from(to.saturating_sub(from));
                    last[i][k] = last[i][k].max(to);
                }
            }
        }
    }
    fn expire(&mut self, day: u32, v: &mut [u64; WIDTH]) {
        while self.expire.front().is_some_and(|x| x.0 <= day) {
            let (_, p) = self.expire.pop_front().unwrap();
            if self
                .spells
                .get(&p)
                .is_some_and(|ls| ls.iter().all(|x| x.end.is_some_and(|end| end + 90 <= day)))
            {
                Self::close(self.spells.remove(&p).unwrap(), day, v);
            }
        }
    }
}

#[derive(Default)]
struct Follow {
    ill: bool,
    recovery: Option<u32>,
    last_stream: u64,
    repeat: bool,
    last_confirmed: Option<u32>,
    surveillance: Option<u32>,
    trial: Option<(u32, usize)>,
    recovery_follow: Option<(u32, u64, usize)>,
    linked: u64,
    prior_linked: u64,
    started: Option<u32>,
    first_agent: usize,
    completion: Vec<u32>,
    directed: Option<usize>,
    additional: bool,
    diagnosed: bool,
    reviewed: bool,
    diagnosis_today: bool,
    recurrent_treatment: bool,
    previous_repeat: bool,
    concurrent: u64,
}
#[derive(Default)]
pub(crate) struct Study {
    day: u32,
    recent: HashMap<u32, Follow>,
    history: ExposureHistory,
    discharged: HashMap<u32, u32>,
    discharges: VecDeque<(u32, u32)>,
    pub(crate) totals: Box<Summary>,
}
fn in_window(day: u32) -> bool {
    (FIRST..END).contains(&day)
}
fn arm(d: usize) -> usize {
    match d {
        VAN => 0,
        FID => 1,
        MET => 2,
        _ => 3,
    }
}
fn carriage(v: &mut [u64; WIDTH], slot: usize, present: bool) {
    v[32 + slot * 2] += 1;
    v[33 + slot * 2] += u64::from(present);
}
impl Study {
    pub(crate) fn begin_day(&mut self, day: u64, people: &[u32], mask: impl Fn(usize) -> u64) {
        self.day = day as u32;
        if self.day == HISTORY {
            for &p in people {
                let mut bits = mask(p as usize);
                while bits != 0 {
                    self.history
                        .start(p, bits.trailing_zeros() as usize, HISTORY - 1);
                    bits &= bits - 1;
                }
            }
        }
        if (HISTORY..END).contains(&self.day) {
            self.history.expire(self.day, &mut self.totals.0);
            while self.discharges.front().is_some_and(|x| x.0 < self.day) {
                let (until, p) = self.discharges.pop_front().unwrap();
                if self.discharged.get(&p) == Some(&until) {
                    self.discharged.remove(&p);
                }
            }
        }
    }
    pub(crate) fn start(&mut self, p: usize, d: usize) {
        if (HISTORY..END).contains(&self.day) {
            self.history.start(p as u32, d, self.day);
        }
    }
    pub(crate) fn stop(&mut self, p: usize, d: usize) {
        if (HISTORY..END).contains(&self.day) {
            self.history.stop(p as u32, d, self.day);
        }
    }
    pub(crate) fn discharge(&mut self, p: usize) {
        if (HISTORY..END).contains(&self.day) {
            self.discharged.insert(p as u32, self.day + 84);
            self.discharges.push_back((self.day + 84, p as u32));
        }
    }
    // These sparse opportunities never change ordinary acquisition envelopes.
    // Sort by local person before mutating records or allocating any new owner.
    pub(crate) fn challenges(&self, seed: u64, disruption: impl Fn(usize) -> f64) -> Vec<u32> {
        let mut out = Vec::new();
        for (&p, h) in &self.recent {
            let Some(start) = h.recovery else {
                continue;
            };
            if h.ill {
                continue;
            }
            let draw = super::rng::splitmix64(seed ^ h.last_stream ^ 0xCD12_933A_7061_AC49);
            if ((draw >> 11) as f64)
                < relapse_probability(self.day.saturating_sub(start), disruption(p as usize))
                    * ((1u64 << 53) as f64)
            {
                out.push(p);
            }
        }
        out.sort_unstable();
        out
    }
    pub(crate) fn link(&mut self, p: usize, d: usize, directed: bool) {
        let h = self.recent.entry(p as u32).or_default();
        h.linked |= 1u64 << d;
        if directed && h.directed.is_none() {
            if in_window(self.day) {
                self.totals.0[86 + arm(d)] += 1;
            }
            h.directed = Some(arm(d));
        }
    }
    pub(crate) fn reviews(&mut self) -> Vec<(usize, u64)> {
        let mut out = Vec::new();
        for (&p, h) in &mut self.recent {
            if h.diagnosis_today && !h.reviewed {
                h.reviewed = true;
                h.diagnosis_today = false;
                out.push((p as usize, h.concurrent));
            }
        }
        out.sort_unstable();
        out
    }
    pub(crate) fn reviewed(&mut self, n: u32) {
        if in_window(self.day) {
            self.totals.0[24] += 1;
            self.totals.0[25] += u64::from(n);
        }
    }
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn clinical(
        &mut self,
        p: u32,
        stream: u64,
        ill: bool,
        identified: bool,
        age: u32,
        hospital: bool,
        carried: bool,
        other: u64,
    ) {
        let day = self.day;
        if !ill && !self.recent.get(&p).is_some_and(|h| h.ill) {
            return;
        }
        let h = self.recent.entry(p).or_default();
        let v = &mut self.totals.0;
        if ill && !h.ill {
            h.diagnosed = false;
            h.reviewed = false;
            h.recurrent_treatment = h.recovery.is_some_and(|t| day > t && day - t <= FOLLOW);
            if in_window(day) {
                v[0] += 1;
                v[77 + super::current_state::v1_output_age_group(age)] += 1;
                v[1 + usize::from(hospital)] += 1;
                if !hospital && self.discharged.contains_key(&p) {
                    v[3] += 1;
                }
                v[4 + if age < 18 * 365 {
                    0
                } else if age < 65 * 365 {
                    1
                } else {
                    2
                }] += 1;
                self.history.outcomes(p, day, v);
            }
            if h.recurrent_treatment {
                if let Some((start, owner, stratum)) = h.recovery_follow.take() {
                    v[16] += 1;
                    v[95] += u64::from(start + FOLLOW < END);
                    v[if h.additional { 83 } else { 82 }] += 1;
                    v[if owner == stream { 20 } else { 21 }] += 1;
                    v[22] += u64::from(h.previous_repeat);
                    v[49 + 2 * stratum] += 1;
                }
                h.repeat = true;
            } else {
                h.repeat = false;
            }
            h.recovery = None;
            if let Some((end, a)) = h.trial.take() {
                if day <= end + 28 {
                    v[12] += 1;
                    v[93] += u64::from(end + 28 < END);
                    v[57 + 2 * a] += 1;
                }
            }
            h.last_stream = stream;
        }
        // A result can arrive just before clearance in the same update.
        if (ill || h.ill) && identified && !h.diagnosed {
            h.diagnosed = true;
            h.diagnosis_today = true;
            h.concurrent = other;
            if in_window(day) {
                v[7] += 1;
            }
            if let Some(t) = h.surveillance {
                if (14..=56).contains(&(day - t)) {
                    v[8] += 1;
                    v[91] += u64::from(t + FOLLOW < END);
                    h.surveillance = None;
                }
            }
            if in_window(day) && h.last_confirmed.is_none_or(|t| day > t + 56) {
                h.surveillance = Some(day);
                v[90] += u64::from(day + FOLLOW < END);
            }
            h.last_confirmed = Some(day);
        }
        if !ill && h.ill {
            h.recovery = Some(day);
            h.previous_repeat = h.repeat;
            if in_window(day) {
                let stratum = usize::from(hospital) * 2 + usize::from(age >= 65 * 365);
                v[48 + 2 * stratum] += 1;
                v[94] += u64::from(day + FOLLOW < END);
                h.recovery_follow = Some((day, stream, stratum));
                h.additional = false;
                carriage(v, 1, carried);
            }
        }
        h.ill = ill;
    }

    pub(crate) fn death(&mut self, p: u32) {
        let v = &mut self.totals.0;
        if let Some(spells) = self.history.spells.remove(&p) {
            ExposureHistory::close(spells, self.day, v);
        }
        self.discharged.remove(&p);
        if let Some(h) = self.recent.remove(&p) {
            if h.surveillance.is_some() {
                v[9] += 1;
            }
            if h.trial.is_some() {
                v[13] += 1;
            }
            if h.recovery_follow.is_some() {
                v[17] += 1;
            }
        }
    }
    pub(crate) fn finish(
        &mut self,
        carried: impl Fn(usize) -> bool,
        other_mask: impl Fn(usize) -> u64,
    ) {
        let day = self.day;
        let v = &mut self.totals.0;
        let last = day + 1 == END;
        self.recent.retain(|&p, h| {
            let present = carried(p as usize);
            if h.linked != 0 {
                if h.prior_linked == 0 {
                    h.started = Some(day);
                    h.first_agent = arm(h.linked.trailing_zeros() as usize);
                    if in_window(day) {
                        v[26] += 1;
                        carriage(v, 0, present);
                        v[64 + h.first_agent] += 1;
                    }
                }
                if in_window(day) {
                    v[27] += 1;
                    v[28] += u64::from(h.recurrent_treatment);
                    let mut bits = h.linked;
                    while bits != 0 {
                        let d = bits.trailing_zeros() as usize;
                        v[LINKED + d] += 1;
                        v[LINKED + DRUGS + d] += u64::from(h.recurrent_treatment);
                        if h.diagnosed {
                            v[68 + arm(d)] += 1;
                        }
                        bits &= bits - 1;
                    }
                }
            } else if h.prior_linked != 0 {
                let start = h.started.take().unwrap();
                let directed = h.directed.take();
                h.completion.push(day - 1);
                if in_window(day - 1) {
                    carriage(v, 2, present);
                    let len = day - start;
                    v[72 + [7, 10, 14, 28].partition_point(|&n| n < len)] += 1;
                    // Trial-like cohort requires clinical resolution by the
                    // first drug-free assessment and a recognised CDI agent.
                    if let Some(a) =
                        directed.filter(|_| !h.ill && h.trial.is_none() && h.recovery.is_some())
                    {
                        h.trial = Some((day - 1, a));
                        v[92] += u64::from(day - 1 + 28 < END);
                        v[56 + a * 2] += 1;
                    }
                }
            }
            h.completion.retain(|&t| {
                if in_window(t) && day < END {
                    for (j, lag) in [7, 14, 28, 56].into_iter().enumerate() {
                        if day == t + lag {
                            carriage(v, 3 + j, present);
                        }
                    }
                }
                day < t + 56
            });
            if let Some((start, _, _)) = h.recovery_follow {
                // Exposure through yesterday. Future antibiotics cannot
                // retrospectively classify time at risk or the outcome.
                if day > start && (other_mask(p as usize) & !h.linked) != 0 {
                    v[23] += 1;
                    h.additional = true;
                }
                if day < start + FOLLOW && !last {
                    v[if h.additional { 85 } else { 84 }] += 1;
                }
                if day >= start + FOLLOW || last {
                    v[if day >= start + FOLLOW { 18 } else { 19 }] += 1;
                    h.recovery_follow = None;
                }
            }
            if let Some(t) = h.surveillance {
                if day >= t + 56 || last {
                    v[if day >= t + 56 { 10 } else { 11 }] += 1;
                    h.surveillance = None;
                }
            }
            if let Some((t, _)) = h.trial {
                if day >= t + 28 || last {
                    v[if day >= t + 28 { 14 } else { 15 }] += 1;
                    h.trial = None;
                }
            }
            if h.recovery.is_some_and(|t| day >= t + FOLLOW) {
                h.recovery = None;
            }
            if h.last_confirmed.is_some_and(|t| day >= t + FOLLOW) {
                h.last_confirmed = None;
            }
            h.prior_linked = std::mem::take(&mut h.linked);
            h.ill
                || h.recovery.is_some()
                || h.last_confirmed.is_some()
                || h.prior_linked != 0
                || !h.completion.is_empty()
                || h.trial.is_some()
                || h.diagnosis_today
        });
        if last {
            for (_, spells) in self.history.spells.drain() {
                ExposureHistory::close(spells, END, v);
            }
            self.history.expire.clear();
            self.discharged.clear();
            self.discharges.clear();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn clinical(s: &mut Study, day: u32, stream: u64, ill: bool) {
        s.day = day;
        s.clinical(17, stream, ill, ill, 70 * 365, false, true, 0);
        s.finish(|_| true, |_| 0);
    }
    #[test]
    fn cdi_disruption_is_bounded_and_classes_match_inventory() {
        assert_eq!(WIDTH, 628);
        assert_eq!(carriage_effect(0.), 0.);
        assert_eq!(carriage_effect(f64::INFINITY), LIMIT);
        let mut last = 0.;
        for i in 0..=10000 {
            let x = i as f64 / 25.;
            let v = carriage_effect(x);
            assert!(v >= last && v <= LIMIT);
            last = v;
        }
        assert!(carriage_effect(8.16).exp() < 10.);
        assert!(disruption_weight("doxycycline") < disruption_weight("clindamycin"));
        for (d, &name) in DRUG_SHORT_NAMES.iter().enumerate() {
            if name == "retapamulin" {
                assert_eq!(disruption_weight(name), 0.);
            } else {
                assert!(disruption_weight(name) > 0.);
            }
            assert!(group(d)[2] < GROUPS);
        }
        assert_eq!(group(31)[2], group(32)[2]);
    }
    #[test]
    fn cdi_intervals_do_not_count_future_same_day_or_overlapping_exposure_twice() {
        let mut s = Study::default();
        s.day = FIRST;
        s.start(17, 31);
        s.history.outcomes(17, FIRST, &mut s.totals.0);
        assert_eq!(s.totals.0[EX], 0);
        s.day += 1;
        s.start(17, 32);
        s.stop(17, 31);
        s.day += 1;
        s.stop(17, 32);
        s.history.outcomes(17, FIRST + 30, &mut s.totals.0);
        let class = group(31)[2];
        assert_eq!(s.totals.0[EX + class], 1);
        s.day = END - 1;
        s.finish(|_| false, |_| 0);
        let v = &s.totals.0;
        assert_eq!(v[EX + GROUPS], 31);
        assert_eq!(v[EX + GROUPS + class], 31);
        assert_eq!(v[EX + 3 * GROUPS], 91);
        assert_eq!(v[EX + 3 * GROUPS + 32], 90);
        let mut s = Study::default();
        s.day = FIRST - 3;
        s.start(17, 31);
        s.day = FIRST + 2;
        s.death(17);
        assert_eq!(s.totals.0[EX + GROUPS], 2);
    }
    #[test]
    fn cdi_observation_separates_return_from_new_owner_and_trial_from_surveillance() {
        let mut s = Study::default();
        clinical(&mut s, FIRST, 42, true);
        s.link(17, VAN, true);
        clinical(&mut s, FIRST + 1, 42, true);
        s.link(17, VAN, true);
        clinical(&mut s, FIRST + 2, 42, false);
        clinical(&mut s, FIRST + 3, 42, false);
        clinical(&mut s, FIRST + 15, 42, true);
        clinical(&mut s, FIRST + 16, 42, false);
        clinical(&mut s, FIRST + 30, 77, true);
        clinical(&mut s, FIRST + 31, 77, false);
        s.day = FIRST + 40;
        s.death(17);
        let v = &s.totals.0;
        assert_eq!((v[0], v[8], v[12], v[16]), (3, 1, 1, 2));
        assert_eq!((v[20], v[21], v[22], v[17]), (1, 1, 1, 1));
        assert_eq!((v[56], v[57]), (1, 1));
        assert_eq!(&v[90..96], &[1, 1, 1, 1, 3, 2]);
        assert!(s.recent.is_empty());
    }
    #[test]
    fn cdi_end_of_window_and_loss_to_death_are_not_event_free() {
        let mut s = Study::default();
        clinical(&mut s, END - 2, 1, true);
        clinical(&mut s, END - 1, 1, false);
        assert_eq!(s.totals.0[11], 1);
        assert_eq!(s.totals.0[19], 1);
        assert_eq!(&s.totals.0[90..96], &[0; 6]);
        let mut s = Study::default();
        clinical(&mut s, FIRST, 1, true);
        clinical(&mut s, FIRST + 1, 1, false);
        s.day += 1;
        s.death(17);
        assert_eq!(s.totals.0[9], 1);
        assert_eq!(s.totals.0[17], 1);
    }
    #[test]
    fn cdi_recurrence_is_time_limited_and_has_no_hospital_multiplier() {
        assert_eq!(relapse_probability(0, 8.), 0.);
        assert_eq!(relapse_probability(57, 8.), 0.);
        assert!(relapse_probability(1, 1.) > relapse_probability(45, 1.));
        assert!(relapse_probability(1, 1.) > relapse_probability(1, 0.));
        let mut s = Study::default();
        clinical(&mut s, FIRST, 17, true);
        assert!(s.challenges(42, |_| 10.).is_empty());
        clinical(&mut s, FIRST + 2, 17, false);
        s.day += 1;
        let n = (0..10000)
            .filter(|&seed| !s.challenges(seed, |_| 3.).is_empty())
            .count();
        assert!((35..95).contains(&n));
        s.day = FIRST + 59;
        assert!(s.challenges(42, |_| 10.).is_empty());
    }
}
