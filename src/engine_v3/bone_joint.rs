//! Stage 4B(ii). Shared assumptions for the existing bone/joint syndrome.
//! Clinical parameters are provisional and deliberately separate from AST.
use super::{compiled_identity::CanonicalComponentBuilder, rng::splitmix64, sti};
use crate::simulation::population::BACTERIA_LIST;
use std::collections::HashMap;

pub(crate) const SITE: u8 = 9;
const SLOPE: f64 = 0.05;
const LIMIT: u16 = 30;
pub(crate) const RESIDUAL_CLEARANCE: f64 = 0.02;
pub(crate) const LOSS_OF_CONTROL: f64 = 0.01;
const PLAN_CHANCE: f64 = 0.80;
const DURATIONS: [u16; 4] = [14, 28, 42, 84];
const CUMULATIVE: [f64; 4] = [0.15, 0.40, 0.90, 1.0];
pub(crate) const INTERRUPTION: f64 = 0.005;

pub(crate) fn identify(id: &mut CanonicalComponentBuilder) {
    id.u32("bone.rules", 1);
    id.f64("bone.slope", SLOPE);
    id.u32("bone.limit", LIMIT.into());
    id.f64("bone.clearance", RESIDUAL_CLEARANCE);
    id.f64("bone.loss", LOSS_OF_CONTROL);
    id.f64("bone.plan", PLAN_CHANCE);
    id.u16_slice("bone.days", &DURATIONS);
    id.f64_slice("bone.duration_cdf", &CUMULATIVE);
    id.f64("bone.interruption", INTERRUPTION);
}

// A bounded duration term avoids near-certain control on the day after a
// late relapse. Bacterial burden, host and early-control variation still apply.
pub(crate) fn control_hazard(base: f64, level: f64, days: u16, level_term: f64) -> f64 {
    let odds = base + level.max(0.) * level_term + f64::from(days.min(LIMIT)) * SLOPE;
    1.0 / (1.0 + (-odds).exp())
}

// For activity > 1 the ordinary low-level update growth + level * (1 - activity)
// has a negative slope. A smaller prior burden can then produce a *higher*
// level, repeatedly crossing the symptom threshold on unchanged treatment.
// Bound this branch by the result at level 1. The excess above one acts on
// today's growth. No change to drug penetration or untreated progression.
pub(crate) fn limit_rebound(next: f64, growth: f64, activity: f64) -> f64 {
    if activity > 1.0 {
        next.min((1.0 + growth - activity).max(0.0))
    } else {
        next
    }
}

fn uniform(draw: u64) -> f64 {
    (splitmix64(draw) >> 11) as f64 / (1u64 << 53) as f64
}

pub(crate) fn intended_days(stream: u64) -> Option<u64> {
    if uniform(stream ^ 0x50d1_ea76_44a4_81c2) >= PLAN_CHANCE {
        return None;
    }
    let draw = uniform(stream ^ 0x4374_72ae_7bab_71c0);
    Some(DURATIONS[CUMULATIVE.partition_point(|&p| p <= draw)] as u64)
}

pub(crate) fn interrupted(stream: u64, day: u64) -> bool {
    uniform(stream ^ day.rotate_left(27) ^ 0x4769_2cc7_a27c_4092) < INTERRUPTION
}

// Reporting only. Aggregate incident cohorts over a complete 2022–25 window.
// Timing bands are 1–7, 8–14, 15–28, 29–42, 43–84 and 85+ days.
#[cfg(test)]
pub(crate) const COLUMN: &str = "bone_joint_window";
pub(crate) const BY_BACTERIUM: usize = 46;
pub(crate) const BY_DRUG: usize = BY_BACTERIUM + BACTERIA_LIST.len();
pub(crate) const WIDTH: usize = BY_DRUG + sti::DRUGS;
pub(crate) fn band(days: u32) -> usize {
    [7, 14, 28, 42, 84].partition_point(|&upper| upper < days)
}

#[derive(Clone, Debug)]
pub(crate) struct Summary(pub [u64; WIDTH]);
impl Default for Summary {
    fn default() -> Self {
        Self([0; WIDTH])
    }
}
impl Summary {
    pub(crate) fn merge(&mut self, worker: &Self) {
        for (v, n) in self.0.iter_mut().zip(&worker.0) {
            *v += *n;
        }
    }
    pub(crate) fn plan(&mut self, days: u64) {
        self.0[14] += 1;
        self.0[15
            + DURATIONS
                .iter()
                .position(|&d| u64::from(d) == days)
                .unwrap()] += 1;
    }
}

pub(crate) type Key = (usize, usize, u64); // person, bacterium, stable acquisition stream
#[derive(Default)]
struct FollowUp {
    symptomatic: bool,
    resolved: bool,
    controlled: bool,
    inpatient: bool,
    septic: bool,
    on_treatment: bool,
    ever_treated: bool,
    was_ill: bool,
}
#[derive(Default)]
pub(crate) struct Observations {
    cohort: HashMap<Key, FollowUp>,
    pub(crate) totals: Box<Summary>,
}
impl Observations {
    pub(crate) fn acquire(&mut self, key: Key, syndrome: u8) {
        let v = &mut self.totals.0;
        let aureus = BACTERIA_LIST[key.1] == "staphylococcus_aureus";
        v[2] += u64::from(aureus);
        if syndrome == SITE {
            self.cohort.insert(key, FollowUp::default());
            v[0] += 1;
            v[1] += u64::from(aureus);
            v[BY_BACTERIUM + key.1] += 1;
        }
    }
    pub(crate) fn treatment(&mut self, key: Key, mask: u64, cleared: bool) {
        if let Some(h) = self.cohort.get_mut(&key) {
            h.on_treatment = mask != 0;
            h.ever_treated |= mask != 0;
        }
        if mask == 0 {
            return;
        }
        let v = &mut self.totals.0;
        v[11] += 1;
        v[12] += u64::from(mask.count_ones());
        v[13] += u64::from(cleared);
        let mut bits = mask;
        while bits != 0 {
            v[BY_DRUG + bits.trailing_zeros() as usize] += 1;
            bits &= bits - 1;
        }
    }
    pub(crate) fn death(&mut self, key: Key, inpatient: bool, septic: bool) {
        if let Some(h) = self.cohort.remove(&key) {
            self.totals.0[6] += 1;
            self.totals.0[4] += u64::from(inpatient && !h.inpatient);
            self.totals.0[5] += u64::from(septic && !h.septic);
        }
    }
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn day(
        &mut self,
        key: Key,
        days: u32,
        symptomatic: bool,
        controlled: bool,
        lost: bool,
        cleared: bool,
        inpatient: bool,
        septic: bool,
    ) {
        let Some(h) = self.cohort.get_mut(&key) else {
            return;
        };
        let v = &mut self.totals.0;
        v[4] += u64::from(inpatient && !h.inpatient);
        v[5] += u64::from(septic && !h.septic);
        h.inpatient |= inpatient;
        h.septic |= septic;
        if symptomatic && !h.was_ill {
            if h.symptomatic {
                v[if h.on_treatment {
                    8
                } else if h.ever_treated {
                    9
                } else {
                    10
                }] += 1;
            } else {
                v[3] += 1;
            }
            h.symptomatic = true;
        }
        h.was_ill = symptomatic;
        h.on_treatment = false;
        if h.symptomatic && !symptomatic && !h.resolved {
            h.resolved = true;
            v[22 + band(days)] += 1;
        }
        if controlled && !h.controlled {
            h.controlled = true;
            v[28 + band(days)] += 1;
        }
        v[7] += u64::from(lost);
        if cleared {
            v[34 + band(days)] += 1;
            self.cohort.remove(&key);
        }
    }
    pub(crate) fn end_window(&mut self) {
        self.cohort.clear();
    }
}
