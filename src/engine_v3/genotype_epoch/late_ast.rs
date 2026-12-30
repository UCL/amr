//! A specimen can outlive the infection. A late panel never becomes a
//! diagnostic record on the person or on a subsequent infection.
use super::*;

#[derive(Clone, Copy)]
pub(super) struct CourseAtReport {
    person: usize,
    bacteria: usize,
    stream: u64,
    // Treatment decisions precede lab processing. An uninterrupted course
    // will still have a start day no later than this observation.
    linked_day: u32,
    drugs: u64,
}

impl CourseAtReport {
    pub(super) fn new(
        person: usize,
        bacteria: usize,
        stream: u64,
        linked_day: u32,
        drugs: u64,
    ) -> Self {
        Self {
            person,
            bacteria,
            stream,
            linked_day,
            drugs,
        }
    }
}

struct Outstanding {
    course: CourseAtReport,
    ordered: u32,
    sample: GenotypeProfileId,
    // Frozen at clearance. Never look up the person’s next infection.
    diagnostic_site: Option<u8>,
}

#[derive(Default)]
pub(super) struct Followup {
    // Only the tests awaiting a report after clearance, and the newly
    // reported courses eligible for one review at the next decision.
    pending: Vec<Outstanding>,
    reviews: Vec<CourseAtReport>,
}

impl Followup {
    pub(super) fn detach(
        &mut self,
        diagnostics: &mut DiagnosticStore,
        slot: u32,
        course: CourseAtReport,
        diagnostic_site: Option<u8>,
    ) {
        let sample = diagnostics.take_sample(slot);
        if sample.is_valid() {
            self.pending.push(Outstanding {
                course,
                ordered: diagnostics.initiated_day(slot),
                diagnostic_site,
                sample,
            });
        }
    }

    pub(super) fn reported(
        &mut self,
        mut course: CourseAtReport,
        profile: &[f64],
        errors: u64,
        testing: &TestingProgram,
    ) {
        // Use the same reporting errors as the panel. Only the clinician's
        // reported result can prompt withdrawal of a continuing drug.
        let mut candidates = course.drugs;
        course.drugs = 0;
        while candidates != 0 {
            let d = candidates.trailing_zeros() as usize;
            candidates &= candidates - 1;
            if testing.result_value(profile[d], errors & (1 << d) != 0) > 0.0 {
                course.drugs |= 1 << d;
            }
        }
        if course.drugs != 0 {
            self.reviews.push(course);
        }
    }
}

impl GenotypeShard {
    // Same lab phase and delay as active panels. Count completions in the
    // run diagnostics, never in the active-infection or resistance stocks.
    pub(super) fn complete_outstanding_ast(&mut self, day: u64, seed: u64) -> u64 {
        let mut completed = 0;
        let mut i = 0;
        while i < self.ast_followup.pending.len() {
            let entry = &self.ast_followup.pending[i];
            let alive = self.alive_by_person[entry.course.person] != 0;
            if alive && !self.testing_program.result_due(entry.ordered, day) {
                i += 1;
                continue;
            }
            let Outstanding {
                course,
                sample,
                diagnostic_site,
                ..
            } = self.ast_followup.pending.swap_remove(i);
            let b = course.bacteria;
            if alive {
                let errors = self.testing_program.result_error_mask(
                    seed,
                    day,
                    self.global_start + course.person,
                    b,
                );
                let profile = self.infection_genotypes.profile(b, sample);
                self.ast_followup
                    .reported(course, profile, errors, &self.testing_program);
                if let Some(observer) = &mut self.journeys {
                    let mut positive = 0u64;
                    for (drug, &value) in profile.iter().enumerate() {
                        if self
                            .testing_program
                            .result_value(value, errors & (1 << drug) != 0)
                            > 0.0
                        {
                            positive |= 1 << drug;
                        }
                    }
                    observer.late_report(course.person, b, course.stream, positive);
                }
                if let Some(site) = diagnostic_site.filter(|_| sti::in_window(day)) {
                    self.pathway_summary.late_report(site);
                }
                completed += 1;
            }
            self.infection_genotypes.release_profile(b, sample);
        }
        completed
    }

    pub(super) fn review_recovered_ast(&mut self, day: u64, seed: u64) -> u64 {
        let mut stopped = 0;
        while let Some(review) = self.ast_followup.reviews.pop() {
            let p = review.person;
            if self.alive_by_person[p] == 0 {
                continue;
            }
            let mut candidates = review.drugs & self.treatments.ordinary_mask(p);
            for shared in self.treatments.external_masks(p) {
                candidates &= !shared;
            }
            for r in self.person_infections.records_for_person(p) {
                let b = r.bacteria as usize;
                let i = r.record as usize;
                let infection = &self.infections[b];
                // An ill source episode goes through the existing clinical
                // review. No result is transferred even to the same species.
                if b != review.bacteria || infection.stream[i] != review.stream || infection.ill(i)
                {
                    candidates &= !infection.course[i].treatment_drugs;
                }
            }
            while candidates != 0 {
                let drug = candidates.trailing_zeros() as usize;
                candidates &= candidates - 1;
                if self.planned_courses.holds(p, drug)
                    || !self.treatments.active_records_for_person(p).any(|x| {
                        x.drug as usize == drug
                            && x.is_current()
                            && x.current_start_day <= review.linked_day
                    })
                {
                    continue;
                }
                let draw = splitmix64(
                    seed ^ review.stream
                        ^ day.rotate_left(29)
                        ^ (drug as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                        ^ 0x48A1_924F_0394_EBF6,
                );
                if unit_f64(draw) >= self.treatment_program.recovered_ast_stop_probability {
                    continue;
                }
                if self.treatments.stop(p, drug).is_some() {
                    if let Some(observer) = &mut self.journeys {
                        observer.recovered_stop(p, review.bacteria, review.stream, drug);
                    }
                    // No new indication, substitution or restart clock.
                    self.unlink_withdrawn_drug(p, drug);
                    self.current_state_drug_stopped(p, drug);
                    self.note_treatment_state_change(p);
                    stopped += 1;
                }
            }
        }
        stopped
    }
}
