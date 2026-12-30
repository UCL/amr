//! Episode attribution for clinical decisions. Exposure to drugs at infection
//! sites and in the microbiome is still computed independently of intent.
use super::*;

impl InfectionSlab {
    pub(super) fn ill(&self, record: usize) -> bool {
        self.level[record] > INFECTION_EPS
            && self.clinical_flags[record]
                & (INFECTION_CLINICAL_SYMPTOMATIC | INFECTION_CLINICAL_SEPSIS)
                != 0
    }

    fn needs_bed(&self, i: usize) -> bool {
        let flags = self.clinical_flags[i];
        self.level[i] > INFECTION_EPS
            && (flags & INFECTION_CLINICAL_SEVERE_SYMPTOMATIC != 0
                || (flags & INFECTION_CLINICAL_SYMPTOMATIC != 0
                    && (matches!(self.syndrome[i], 4..=6)
                        || self.course[i].bloodstream_involvement_known)))
    }

    pub(super) fn link_course(&mut self, i: usize, drug: usize, response: f64) {
        let bit = 1u64 << drug;
        if self.course[i].treatment_drugs & bit != 0 {
            return;
        }
        self.course[i].treatment_drugs |= bit;
        self.course[i].observed.prescribed = true;
        if self.restart_tracking_position[i] != NO_TRACKING_POSITION {
            self.clear_restart_tracking(i);
        }
        self.mark_treatment_course(i, self.level[i], response);
    }

    // Losing one component must not cancel follow-up of continuing treatment.
    pub(super) fn detach(&mut self, i: usize, bits: u64, base: f64) -> u64 {
        let removed = self.course[i].treatment_drugs & bits;
        self.course[i].treatment_drugs &= !removed;
        if removed != 0 && self.course[i].treatment_drugs == 0 {
            self.clear_treatment_tracking(i, base);
        }
        removed
    }
}

pub(super) fn needs_inpatient_care(
    index: &PersonInfectionIndex,
    infections: &[InfectionSlab],
    person: usize,
) -> bool {
    index
        .records_for_person(person)
        .any(|r| infections[r.bacteria as usize].needs_bed(r.record as usize))
}

// One opportunity per episode and day, shared by routine and failure
// decisions. A retry on a later day gets that day's independent draw.
pub(super) fn access_draw(seed: u64, day: u64, stream: u64) -> f64 {
    unit_f64(splitmix64(
        seed ^ day.rotate_left(11) ^ stream ^ 0x2A7D_34FD_636B_8819,
    ))
}

impl GenotypeShard {
    // None means keep the current regimen. Some(0) is a background start.
    // A bit in a nonzero mask identifies an episode that prompted today's action.
    pub(super) fn prescribing_indications(
        &self,
        person: usize,
        day: u64,
        seed: u64,
    ) -> Option<u64> {
        if self.symptomatic_infections_by_person[person] == 0
            && self.sepsis_infections_by_person[person] == 0
        {
            return (self.treatments.ordinary_mask(person) == 0).then_some(0);
        }
        let inpatient = self.care_population.is_hospitalized(person);
        let mut indications = 0;
        for reference in self.person_infections.records_for_person(person) {
            let b = reference.bacteria as usize;
            let i = reference.record as usize;
            let inf = &self.infections[b];
            if !inf.ill(i) {
                continue;
            }
            let episode = &inf.course[i];
            if day < u64::from(episode.review_after)
                && !episode.treatment_review
                && inf.clinical_flags[i] & INFECTION_CLINICAL_SEPSIS == 0
            {
                continue;
            }
            // Do not immediately undo an ordinary stop via routine prescribing.
            // A new clinical event or sepsis can still justify urgent treatment.
            if i64::from(inf.drug_stopped_with_infection_day[i]) == day as i64
                && !episode.treatment_review
                && inf.clinical_flags[i] & INFECTION_CLINICAL_SEPSIS == 0
            {
                continue;
            }
            if episode.treatment_drugs != 0 && !episode.treatment_review {
                continue;
            }
            if inpatient
                || inf.course_centre.is_none()
                || episode.prescribing_opportunity(
                    inf.clinical_flags[i],
                    access_draw(seed, day, inf.stream[i]),
                )
            {
                indications |= 1u64 << b;
            }
        }
        (indications != 0).then_some(indications)
    }

    pub(super) fn link_prescription(
        &mut self,
        person: usize,
        indications: u64,
        drug: usize,
        draw: u64,
    ) {
        let base = self.program.drug_activity_to_bacteria_level_multiplier();
        for r in self.person_infections.records_for_person(person) {
            let b = r.bacteria as usize;
            let i = r.record as usize;
            if indications & (1u64 << b) == 0
                || self.infections[b].course[i].treatment_drugs & (1u64 << drug) != 0
            {
                continue;
            }
            let response = self.treatment_program.response_multiplier(
                base,
                splitmix64(
                    draw ^ (b as u64).wrapping_mul(0xD1B5_4A32_D192_ED03) ^ 0x8EBC_6AF0_9C88_C6E3,
                ),
            );
            self.infections[b].link_course(i, drug, response);
        }
    }

    // Replacing a shared drug need not release a slot. Check capacity before
    // touching the failed indication so a failed start cannot orphan it.
    pub(super) fn can_replace(&self, person: usize, indications: u64) -> bool {
        if self.treatments.ordinary_mask(person).count_ones()
            < crate::engine_v3::treatment::MAX_CURRENT_DRUGS
        {
            return true;
        }
        let (mut affected, mut needed_elsewhere) = (0, 0);
        for r in self.person_infections.records_for_person(person) {
            let b = r.bacteria as usize;
            let i = r.record as usize;
            let inf = &self.infections[b];
            if indications & (1u64 << b) != 0 {
                affected |= inf.course[i].treatment_drugs;
            } else if inf.ill(i) {
                needed_elsewhere |= inf.course[i].treatment_drugs;
            }
        }
        affected & !needed_elsewhere != 0
    }

    // Remove only the indication being replaced. Shared drugs continue if
    // another episode still needs them. Never stop unrelated prophylaxis here.
    pub(super) fn replace_indications(&mut self, person: usize, indications: u64) {
        let mut removed = 0;
        let mut retained = 0;
        let base = self.program.drug_activity_to_bacteria_level_multiplier();
        for r in self.person_infections.records_for_person(person) {
            let b = r.bacteria as usize;
            let i = r.record as usize;
            let inf = &mut self.infections[b];
            if indications & (1u64 << b) != 0 {
                let mut bits = inf.detach(i, u64::MAX, base);
                if let Some(observer) = &mut self.journeys {
                    observer.release(person, b, bits, "regimen_change");
                }
                removed |= bits;
                if bits != 0 {
                    while bits != 0 {
                        if bits.trailing_zeros() as usize == cdi::VAN {
                            if b == cdi::CDI {
                                self.treatments.release_shared_oral(person);
                            } else {
                                self.treatments.release_iv(person);
                            }
                        }
                        self.planned_courses.unlink(
                            person,
                            bits.trailing_zeros() as usize,
                            b,
                            &mut self.sti_summary,
                        );
                        bits &= bits - 1;
                    }
                }
            }
            if inf.ill(i) {
                retained |= inf.course[i].treatment_drugs;
            }
        }
        self.stop_treatment_mask(person, removed & !retained);
    }

    pub(super) fn unlink_withdrawn_drug(&mut self, person: usize, drug: usize) {
        let base = self.program.drug_activity_to_bacteria_level_multiplier();
        for r in self.person_infections.records_for_person(person) {
            let bits =
                self.infections[r.bacteria as usize].detach(r.record as usize, 1u64 << drug, base);
            if let Some(observer) = &mut self.journeys {
                observer.release(person, r.bacteria as usize, bits, "withdrawn");
            }
        }
    }

    pub(super) fn stopped_component(&mut self, person: usize, drug: usize, timestep: u64) {
        let base = self.program.drug_activity_to_bacteria_level_multiplier();
        for r in self.person_infections.records_for_person(person) {
            let inf = &mut self.infections[r.bacteria as usize];
            let i = r.record as usize;
            if inf.detach(i, 1u64 << drug, base) != 0
                && inf.course[i].treatment_drugs == 0
                && inf.level[i] > 0.0
                && self.treatment_program.restart_window_enabled()
            {
                inf.mark_restart_tracking(i, timestep, drug);
            }
        }
    }

    // Assess existing therapy before random stopping, including when at the
    // three-drug limit. Use only an identified organism and its reported panel.
    pub(super) fn reconsider_existing(&mut self, person: usize, drug: usize) -> bool {
        if self.identified_infections_by_person[person] == 0
            && self.sepsis_infections_by_person[person] == 0
        {
            return false;
        }
        let bit = 1u64 << drug;
        let base = self.program.drug_activity_to_bacteria_level_multiplier();
        let mut removed = false;
        let mut retained = false;
        for r in self.person_infections.records_for_person(person) {
            let b = r.bacteria as usize;
            let i = r.record as usize;
            let inf = &mut self.infections[b];
            if inf.course[i].treatment_drugs & bit == 0 {
                continue;
            }
            let slot = inf.diagnostic_slot[i];
            let identified = slot != NO_DIAGNOSTIC_SLOT;
            let systemic = inf.clinical_flags[i] & INFECTION_CLINICAL_SEPSIS != 0
                || inf.course[i].bloodstream_involvement_known;
            let unsuitable = inf.ill(i)
                && ((systemic
                    && self
                        .treatment_program
                        .excluded_in_sepsis_or_bloodstream(drug))
                    || (identified
                        && (self.program.pair_potency()[self.program.pair_index(b, drug)]
                            < self.treatment_program.minimal_potency_threshold()
                            || self.diagnostics.reported_positive(
                                &self.infection_genotypes,
                                &self.testing_program,
                                slot,
                                b,
                                drug,
                            ))));
            if unsuitable {
                if let Some(observer) = &mut self.journeys {
                    let reason = if systemic
                        && self
                            .treatment_program
                            .excluded_in_sepsis_or_bloodstream(drug)
                    {
                        "systemic_review"
                    } else if self.program.pair_potency()[self.program.pair_index(b, drug)]
                        < self.treatment_program.minimal_potency_threshold()
                    {
                        "low_potency"
                    } else {
                        "reported_resistance"
                    };
                    observer.release(person, b, bit, reason);
                }
                inf.detach(i, bit, base);
                if drug == cdi::VAN {
                    if b == cdi::CDI {
                        self.treatments.release_shared_oral(person);
                    } else {
                        self.treatments.release_iv(person);
                    }
                }
                self.planned_courses
                    .unlink(person, drug, b, &mut self.sti_summary);
                removed = true;
            } else if inf.ill(i) {
                retained = true;
            }
        }
        if removed
            && !retained
            && !self.planned_courses.holds(person, drug)
            && self.treatments.stop(person, drug).is_some()
        {
            // Drop any residual-only links to this withdrawn course.
            self.unlink_withdrawn_drug(person, drug);
            self.current_state_drug_stopped(person, drug);
            self.note_treatment_state_change(person);
            return true;
        }
        false
    }
}

impl DiagnosticStore {
    pub(super) fn reported_positive(
        &self,
        profiles: &ResistanceGenotypeTable,
        testing: &TestingProgram,
        slot: u32,
        b: usize,
        drug: usize,
    ) -> bool {
        let result = self.result_profile(slot);
        result.is_valid()
            && testing.result_value(
                profiles.profile(b, result)[drug],
                self.result_error_mask(slot) & (1u64 << drug) != 0,
            ) > 0.0
    }
}
