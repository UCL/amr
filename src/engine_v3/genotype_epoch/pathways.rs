//! Reporting only. Close each acquisition once, at clearance, death or window end.
//! The third vector follows first AST orders independently of acquisition dates.
use super::{
    course::Episode, GenotypeShard, DEATH_CAUSE_BACKGROUND, DEATH_CAUSE_DRUG_TOXICITY,
    DEATH_CAUSE_INFECTION_NON_SEPSIS, DEATH_CAUSE_SEPSIS,
};
use crate::engine_v3::{
    daily_summary::{DailyScalar, V1_OUTPUT_SYNDROME_COUNT as SITES},
    sti,
};
use crate::simulation::population::BACTERIA_COUNT;

pub(crate) const CELLS: usize = 27;
pub(crate) const WIDTH: usize = BACTERIA_COUNT * SITES * CELLS;
pub(crate) const DIAGNOSTIC_CELLS: usize = 9;
pub(crate) const DIAGNOSTIC_WIDTH: usize = SITES * DIAGNOSTIC_CELLS;

// The clinical-attendance cohort is independent of test eligibility. Follow the
// first panel even when the underlying infection record is retired.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(super) enum Panel {
    #[default]
    Unidentified,
    Identified,
    Ordered,
    BeforeClearance,
    OnClearance,
    Detached,
}

#[derive(Debug, Default, Clone, Copy)]
pub(super) struct Diagnosis {
    pub(super) panel: Panel,
    pub(super) first_targeted_with_result: Option<bool>,
}

impl Diagnosis {
    pub(super) fn report(&mut self, cleared: bool) {
        if self.panel == Panel::Ordered {
            self.panel = if cleared {
                Panel::OnClearance
            } else {
                Panel::BeforeClearance
            };
        }
    }
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(super) enum Entry {
    #[default]
    Outside,
    Hospital,
    Community,
    Admitted {
        drug: bool,
        prior_severe: bool,
    },
}

pub(super) enum End {
    Clearance,
    Death(u8),
    Window,
}

#[derive(Debug, Clone)]
pub(crate) struct Summary(
    pub(crate) Box<[u64]>,
    pub(crate) Box<[u64]>,
    pub(crate) Box<[u64]>,
);

impl Default for Summary {
    fn default() -> Self {
        Self(
            vec![0; WIDTH].into_boxed_slice(),
            vec![0; DIAGNOSTIC_WIDTH].into_boxed_slice(),
            vec![0; crate::engine_v3::resistant_case_fatality::AST_WIDTH].into_boxed_slice(),
        )
    }
}

impl Summary {
    pub(crate) fn merge(&mut self, other: &Self) {
        for (sum, count) in self
            .0
            .iter_mut()
            .zip(other.0.iter())
            .chain(self.1.iter_mut().zip(other.1.iter()))
            .chain(self.2.iter_mut().zip(other.2.iter()))
        {
            *sum += count;
        }
    }

    fn diagnostics(&mut self, site: u8) -> &mut [u64] {
        let offset = (usize::from(site) - 1) * DIAGNOSTIC_CELLS;
        &mut self.1[offset..offset + DIAGNOSTIC_CELLS]
    }

    pub(super) fn late_report(&mut self, site: u8) {
        self.diagnostics(site)[5] += 1;
    }

    // Match diagnostic_testing.py. Count once at episode closure. The late
    // result itself is credited only on actual completion before window end.
    fn attended(&mut self, site: u8, diagnosis: Diagnosis) {
        let panel = diagnosis.panel;
        let flags: [bool; DIAGNOSTIC_CELLS] = [
            true,
            panel != Panel::Unidentified,
            !matches!(panel, Panel::Unidentified | Panel::Identified),
            panel == Panel::BeforeClearance,
            panel == Panel::OnClearance,
            false, // credited in late_report
            panel == Panel::Detached,
            diagnosis.first_targeted_with_result == Some(false),
            diagnosis.first_targeted_with_result == Some(true),
        ];
        for (count, present) in self.diagnostics(site).iter_mut().zip(flags) {
            *count += u64::from(present);
        }
    }

    pub(super) fn finish(&mut self, b: usize, site: u8, ep: &Episode, end: End) {
        let h = &ep.observed;
        if h.entry == Entry::Outside {
            return;
        }
        let offset = (b * SITES + usize::from(site) - 1) * CELLS;
        let sym = h.symptomatic_days != 0;
        let attended = ep.has_sought_medical_attention;
        if attended {
            self.attended(site, h.diagnosis);
        }
        let hospital = h.entry == Entry::Hospital;
        let admitted = matches!(h.entry, Entry::Admitted { .. });
        let open = matches!(end, End::Window);
        let mut deaths = [false; 4];
        if let End::Death(cause) = end {
            let i = match cause {
                DEATH_CAUSE_SEPSIS => 0,
                DEATH_CAUSE_INFECTION_NON_SEPSIS => 1,
                DEATH_CAUSE_BACKGROUND => 2,
                DEATH_CAUSE_DRUG_TOXICITY => 3,
                _ => unreachable!("unknown person death cause"),
            };
            deaths[i] = true;
        }
        // The last four cells are conditional on ever developing ordinary symptoms.
        // The full counts also include sepsis and care without ordinary symptoms.
        let flags: [bool; CELLS] = [
            true,
            sym,
            h.ever_severe,
            attended,
            h.prescribed,
            hospital,
            admitted,
            h.ever_septic,
            deaths[0],
            deaths[1],
            deaths[2],
            deaths[3],
            open,
            sym && attended,
            sym && h.prescribed,
            sym && hospital,
            sym && admitted,
            sym && h.ever_septic,
            sym && deaths[0],
            sym && deaths[1],
            sym && deaths[2],
            sym && deaths[3],
            sym && open,
            sym && matches!(h.entry, Entry::Admitted { drug: false, .. }),
            sym && matches!(h.entry, Entry::Admitted { drug: true, .. }),
            sym && matches!(
                h.entry,
                Entry::Admitted {
                    prior_severe: true,
                    ..
                }
            ),
            sym && attended && h.prescribed,
        ];
        for (count, present) in self.0[offset..offset + CELLS].iter_mut().zip(flags) {
            *count += u64::from(present);
        }
    }
}

impl GenotypeShard {
    // The person may carry several overlapping infections. This records
    // temporal association and never assigns the reason for admission.
    pub(super) fn pathway_admission(&mut self, person: usize, day: u64, drug: bool) {
        // Both callers have already completed the admission. Count the
        // entry once, even outside the episode window or without infection.
        let field = if drug {
            DailyScalar::HospitalAdmissionsDrugTriggered
        } else {
            DailyScalar::HospitalAdmissionsOrdinary
        };
        self.daily_summary.add_scalar(field, 1);
        if !self.daily_summary.enabled() || !sti::in_window(day) {
            return;
        }
        for r in self.person_infections.records_for_person(person) {
            let h = &mut self.infections[r.bacteria as usize].course[r.record as usize].observed;
            if h.entry == Entry::Community {
                h.entry = Entry::Admitted {
                    drug,
                    prior_severe: h.ever_severe,
                };
            }
        }
    }

    // A single scan on the last day captures unfinished cases without
    // retaining an event history or changing an infection's natural end.
    pub(super) fn close_pathway_window(&mut self) {
        for (b, inf) in self.infections.iter_mut().enumerate() {
            for (ep, &site) in inf.course.iter_mut().zip(&inf.syndrome) {
                self.pathway_summary.finish(b, site, ep, End::Window);
                ep.observed.entry = Entry::Outside;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn diagnostic_window_keeps_first_start_and_report_timing_separate() {
        let mut a = Summary::default();
        let mut b = Summary::default();
        let mut ep = Episode::new(1, 7, 3.0);
        ep.observed.entry = Entry::Community;
        a.finish(1, 7, &ep, End::Window); // no contact
        ep.has_sought_medical_attention = true;
        a.finish(1, 7, &ep, End::Window); // no identification
        ep.observed.diagnosis.panel = Panel::Ordered;
        b.finish(1, 7, &ep, End::Death(DEATH_CAUSE_BACKGROUND));
        ep.observed.diagnosis.report(false);
        ep.observed.diagnosis.first_targeted_with_result = Some(true);
        a.finish(1, 7, &ep, End::Clearance);
        ep.observed.diagnosis.panel = Panel::Ordered;
        ep.observed.diagnosis.report(true);
        ep.observed.diagnosis.first_targeted_with_result = Some(false);
        b.finish(1, 7, &ep, End::Clearance);
        a.merge(&b);
        assert_eq!(a.diagnostics(7), &[4, 3, 3, 1, 1, 0, 0, 1, 1]);
    }

    #[test]
    fn closed_episodes_preserve_origin_and_separate_symptomatic_denominators() {
        let mut out = Summary::default();
        let mut ep = Episode::new(1, 7, 3.0);
        out.finish(1, 7, &ep, End::Window);
        ep.observed.entry = Entry::Hospital;
        ep.enter_sepsis(1);
        ep.has_sought_medical_attention = true;
        ep.observed.prescribed = true;
        out.finish(1, 7, &ep, End::Death(DEATH_CAUSE_SEPSIS));
        ep.observed.entry = Entry::Admitted {
            drug: true,
            prior_severe: true,
        };
        ep.observed.symptomatic_days = 4;
        ep.observed.ever_severe = true;
        out.finish(1, 7, &ep, End::Death(DEATH_CAUSE_BACKGROUND));
        let mut worker = Summary::default();
        ep.observed.entry = Entry::Community;
        worker.finish(1, 7, &ep, End::Window);
        out.merge(&worker);
        let start = (SITES + 6) * CELLS;
        assert_eq!(
            &out.0[start..start + CELLS],
            &[3, 2, 2, 3, 3, 1, 1, 3, 1, 0, 1, 0, 1, 2, 2, 0, 1, 2, 0, 0, 1, 0, 1, 0, 1, 1, 2]
        );
        assert_eq!(out.0.iter().step_by(CELLS).sum::<u64>(), 3);
    }
}
