//! Ordinary indications live independently of physical exposure. Keep only
//! STI, CDI and bone/joint prescription links, including any remaining days after cure.
use super::*;
use std::collections::HashMap;

#[derive(Debug)]
struct Link {
    bacterium: usize,
    kind: Option<usize>,
    joint: bool,
    stream: u64,
    start: u64,
    due: Option<u64>,
    days: u32,
}

impl Link {
    fn finish(&self, report: &mut sti::Summary) {
        let Some(k) = self.kind else {
            return;
        };
        if !sti::in_window(self.start) || self.days == 0 {
            return;
        }
        let bin = match self.days {
            1 => 0,
            2..=3 => 1,
            4..=7 => 2,
            8..=14 => 3,
            15..=28 => 4,
            _ => 5,
        };
        report.0[k][22 + bin] += 1;
    }
}

// One calendar deadline per indication, independent of its current drugs.
// The sparse record also survives a gap between withdrawal and replacement.
#[derive(Debug)]
struct JointCourse {
    first: u64,
    due: Option<u64>,
    observed_days: u32,
    today: u64,
}
#[derive(Default)]
pub(super) struct Courses {
    joints: HashMap<bone::Key, JointCourse>,
    links: HashMap<(usize, usize), Vec<Link>>,
    // A plan never withdraws a component already held for another indication.
    owned: std::collections::HashSet<(usize, usize)>,
}

impl Courses {
    pub(super) fn holds(&self, p: usize, d: usize) -> bool {
        self.links
            .get(&(p, d))
            .is_some_and(|ls| ls.iter().any(|l| l.due.is_some()))
    }

    pub(super) fn close(&mut self, p: usize, d: usize, report: &mut sti::Summary) {
        if let Some(links) = self.links.remove(&(p, d)) {
            for link in links {
                link.finish(report);
            }
            self.owned.remove(&(p, d));
        }
    }

    pub(super) fn unlink(&mut self, p: usize, d: usize, b: usize, report: &mut sti::Summary) {
        if let Some(ls) = self.links.get_mut(&(p, d)) {
            ls.retain(|link| {
                if link.bacterium != b {
                    return true;
                }
                link.finish(report);
                false
            });
            if ls.is_empty() {
                self.links.remove(&(p, d));
                self.owned.remove(&(p, d));
            }
        }
    }
}

impl GenotypeShard {
    /// Reconsider continuing, unrelated prescriptions on the next review.
    /// Limit withdrawal to ordinary drugs with no active indication. Preserve
    /// planned therapy, immune-compromise prophylaxis and external courses.
    pub(super) fn review_cdi_prescriptions(&mut self, day: u64) {
        for (p, prior) in self.cdi.reviews() {
            if self.alive_by_person[p] == 0 {
                continue;
            }
            let mut bits = prior & self.treatments.ordinary_mask(p);
            let mut stops = 0;
            while bits != 0 {
                let d = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                if self.immunodeficient_by_person[p] != 0
                    || self.planned_courses.holds(p, d)
                    || self.primary_cessation_infection(p, d, day).is_some()
                    || self
                        .treatments
                        .external_masks(p)
                        .iter()
                        .any(|m| m & (1u64 << d) != 0)
                    || self.treatments.records_for_person(p).any(|a| {
                        a.drug as usize == d && a.context == TreatmentUseContext::Prophylaxis
                    })
                {
                    continue;
                }
                self.stop_treatment_mask(p, 1u64 << d);
                stops += 1;
            }
            if stops != 0 {
                self.note_treatment_state_change(p);
            }
            self.cdi.reviewed(stops);
        }
    }

    // A second route can join a current exposure without a second
    // drug-day. Only the systemic component can prompt OPAT admission.
    pub(super) fn continue_route(&mut self, p: usize, d: usize, day: u64, known: u64, draw: u64) {
        if d == cdi::VAN && !cdi::oral_choice(known, d) && self.treatments.join_iv(p) {
            self.apply_treatment_triggered_admission(p, d, day, draw);
        }
    }

    pub(super) fn observe_sti_admission(&mut self, mut reasons: u64, day: u64) {
        if !sti::in_window(day) {
            return;
        }
        while reasons != 0 {
            if let Some(k) = sti::kind(reasons.trailing_zeros() as usize) {
                self.sti_summary.0[k][32] += 1;
            }
            reasons &= reasons - 1;
        }
    }

    /// Must be called before linking, so a continuation cannot extend the clock.
    /// Return true only if the placement rule for this prescription is outpatient.
    pub(super) fn register_course(
        &mut self,
        p: usize,
        indications: u64,
        drug: usize,
        day: u64,
        context: TreatmentSelectionContext,
        new_ordinary: bool,
    ) -> bool {
        if self.journeys.is_some() {
            let origin = self.course_context(p, context);
            if let Some(observer) = self.journeys.as_mut() {
                observer.selected(
                    p,
                    drug,
                    indications,
                    origin,
                    context.selection_trigger,
                    new_ordinary,
                );
            }
        }
        if indications == 0 {
            return false;
        }
        let plan = sti::plan(
            drug,
            context.identified_bacteria_mask,
            context.active_syndromes.is_only(sti::GENITAL as usize) && !context.has_sepsis,
            day,
        );
        let mut remaining = indications;
        let mut linked = false;
        while remaining != 0 {
            let b = remaining.trailing_zeros() as usize;
            remaining &= remaining - 1;
            let kind = sti::kind(b);
            let Some(r) = self.person_infections.find_bacteria(p, b) else {
                continue;
            };
            let i = r.record as usize;
            let inf = &self.infections[b];
            let joint = inf.syndrome[i] == bone::SITE && inf.course_centre.is_some();
            let cdi_course = b == cdi::CDI;
            let identified = cdi_course && context.identified_bacteria_mask & cdi::BIT != 0;
            let directed = identified && matches!(drug, cdi::VAN | cdi::FID | cdi::MET);
            if !joint && kind.is_none() && plan.is_none() && !cdi_course {
                continue;
            }
            if inf.course[i].treatment_drugs & (1u64 << drug) != 0 {
                // An empiric agent can acquire a directed indication at
                // identification. Confirming the same plan never renews it.
                if !directed
                    || self
                        .planned_courses
                        .links
                        .get(&(p, drug))
                        .is_some_and(|links| {
                            links.iter().any(|l| {
                                l.bacterium == b && l.stream == inf.stream[i] && l.due.is_some()
                            })
                        })
                {
                    continue;
                }
            }
            linked = true;
            let stream = inf.stream[i];
            let due = if directed {
                if drug == cdi::VAN {
                    let preexisting = inf.course[i].treatment_drugs & (1u64 << drug) != 0;
                    let shared = !new_ordinary
                        && (!preexisting
                            || self.person_infections.records_for_person(p).any(|r| {
                                r.bacteria as usize != b
                                    && self.infections[r.bacteria as usize].course
                                        [r.record as usize]
                                        .treatment_drugs
                                        & (1u64 << drug)
                                        != 0
                            }));
                    self.treatments.begin_oral(p, shared);
                }
                Some(day + cdi::COURSE)
            } else if joint {
                // The clinical syndrome is visible at assessment. A prescription
                // without clinical contact gets ordinary stopping, as does an
                // unplanned course. Hidden species, AST and clearance are irrelevant.
                let assessed = inf.course[i].consulted() || self.care_population.is_hospitalized(p);
                self.planned_courses
                    .joints
                    .entry((p, b, stream))
                    .or_insert_with(|| {
                        let duration = if assessed && inf.course[i].review_after == 0 {
                            bone::intended_days(stream)
                        } else {
                            None
                        };
                        if sti::in_window(day) {
                            if let Some(days) = duration {
                                self.joints.totals.plan(days);
                            } else {
                                self.joints.totals.0[21] += 1;
                            }
                        }
                        JointCourse {
                            first: day,
                            due: duration.map(|days| day + days),
                            observed_days: 0,
                            today: 0,
                        }
                    })
                    .due
            } else {
                plan.map(|x| day + u64::from(x.days))
            };
            self.planned_courses
                .unlink(p, drug, b, &mut self.sti_summary);
            self.planned_courses
                .links
                .entry((p, drug))
                .or_default()
                .push(Link {
                    bacterium: b,
                    kind,
                    joint,
                    stream,
                    start: day,
                    days: 0,
                    due,
                });
            if new_ordinary || directed {
                self.planned_courses.owned.insert((p, drug));
            }
            if let Some(k) = kind.filter(|_| sti::in_window(day)) {
                let out = &mut self.sti_summary.0[k];
                out[sti::STARTS + drug] += 1;
                out[29] += u64::from(plan.is_some_and(|x| x.days == 1));
                if !inf.course[i].observed.prescribed
                    && day.saturating_sub(u64::from(inf.clearance_duration_days[i])) >= sti::FIRST
                {
                    out[2] += 1;
                }
            }
        }
        if linked && plan.is_some_and(|x| x.depot) && new_ordinary {
            self.treatments.mark_depot(p, drug);
        }
        (linked && plan.is_some_and(|x| x.days == 1))
            || (indications & cdi::BIT != 0
                && cdi::oral_choice(context.identified_bacteria_mask, drug))
    }

    // End planned therapy before the daily refill. Do not open the ordinary
    // relapse/restart lottery just because a planned component reached its end.
    pub(super) fn expire_planned_courses(&mut self, day: u64) {
        let mut due = Vec::new();
        for (&(p, d), links) in &mut self.planned_courses.links {
            for link in links {
                let Some(end) = link.due else {
                    continue;
                };
                let interrupted = link.joint && day < end && bone::interrupted(link.stream, day);
                if day < end && !interrupted {
                    continue;
                }
                if link.joint && !interrupted {
                    if let Some(r) = self.person_infections.find_bacteria(p, link.bacterium) {
                        let inf = &mut self.infections[link.bacterium];
                        let i = r.record as usize;
                        if inf.stream[i] == link.stream && inf.ill(i) {
                            // Still ill at the deadline. Release the hold and
                            // review, without forcing either a stop or a new plan.
                            inf.course[i].review_due = true;
                            inf.course[i].treatment_review = inf.course[i].consulted();
                            link.due = None;
                            continue;
                        }
                    }
                }
                due.push((p, d, link.bacterium, link.stream, link.start, link.joint));
            }
        }
        for (&(p, b, stream), course) in &mut self.planned_courses.joints {
            if let Some(end) = course.due {
                let interrupted = day < end && bone::interrupted(stream, day);
                if interrupted || day >= end {
                    if interrupted && sti::in_window(day) && course.observed_days > 0 {
                        self.joints.totals.0[20] += 1;
                    }
                    // A gap after a toxicity stop or a resistance result may
                    // leave no live link at expiry. Retire the deadline once.
                    if let Some(r) = self.person_infections.find_bacteria(p, b) {
                        let i = r.record as usize;
                        let inf = &mut self.infections[b];
                        if inf.stream[i] == stream {
                            inf.course[i].review_after = (day + u64::from(interrupted)) as u32;
                        }
                    }
                    course.due = None;
                }
            }
        }
        // Changes to the sparse treatment lists must have deterministic order.
        due.sort_unstable();
        for (p, d, b, stream, start, joint) in due {
            let owned = self.planned_courses.owned.contains(&(p, d));
            self.planned_courses.unlink(p, d, b, &mut self.sti_summary);
            if let Some(r) = self.person_infections.find_bacteria(p, b) {
                let i = r.record as usize;
                let inf = &mut self.infections[b];
                if inf.stream[i] == stream {
                    let removed = inf.detach(
                        i,
                        1u64 << d,
                        self.program.drug_activity_to_bacteria_level_multiplier(),
                    );
                    if let Some(observer) = &mut self.journeys {
                        observer.release(p, b, removed, "planned_end_or_interruption");
                    }
                    if !joint {
                        inf.course[i].review_after = day.max(start + 7) as u32;
                    }
                }
            }
            if d == cdi::VAN && b == cdi::CDI && self.treatments.release_shared_oral(p) {
                continue;
            }
            if d == cdi::VAN && b != cdi::CDI && self.treatments.has_oral(p) {
                self.treatments.release_iv(p);
            }
            if !owned || self.planned_courses.links.contains_key(&(p, d)) {
                continue;
            }
            let shared = self.person_infections.records_for_person(p).any(|r| {
                let inf = &self.infections[r.bacteria as usize];
                inf.course[r.record as usize].treatment_drugs & (1u64 << d) != 0
            });
            if !shared && self.treatments.stop(p, d).is_some() {
                self.current_state_drug_stopped(p, d);
                self.note_treatment_state_change(p);
            }
        }
    }

    pub(super) fn observe_course_days(&mut self, day: u64) {
        for (&(p, d), links) in &mut self.planned_courses.links {
            for link in links {
                if link.bacterium == cdi::CDI {
                    self.cdi.link(p, d, link.due.is_some());
                    continue;
                }
                if link.joint {
                    let key = (p, link.bacterium, link.stream);
                    if let Some(c) = self.planned_courses.joints.get_mut(&key) {
                        c.today |= 1u64 << d;
                    }
                    continue;
                }
                link.days += 1;
                if let Some(k) = link.kind.filter(|_| sti::in_window(day)) {
                    self.sti_summary.0[k][sti::DAYS + d] += 1;
                    if day + 1 == sti::END && sti::in_window(link.start) {
                        if link.due == Some(sti::END) {
                            link.finish(&mut self.sti_summary);
                        } else {
                            self.sti_summary.0[k][28] += 1;
                        }
                        // Later calls may continue the same model beyond the reporting window.
                        link.kind = None;
                    }
                }
            }
        }
        self.planned_courses
            .joints
            .retain(|&key @ (p, b, stream), c| {
                let mask = std::mem::take(&mut c.today);
                c.observed_days += u32::from(mask != 0);
                let keep = self.alive_by_person[p] != 0 && (mask != 0 || c.due.is_some());
                if sti::in_window(day) && mask != 0 {
                    let cleared = self
                        .person_infections
                        .find_bacteria(p, b)
                        .is_none_or(|r| self.infections[b].stream[r.record as usize] != stream);
                    self.joints.treatment(key, mask, cleared);
                }
                if sti::in_window(c.first) && day < sti::END {
                    if !keep && c.observed_days > 0 {
                        self.joints.totals.0[40 + bone::band(c.observed_days)] += 1;
                    } else if keep && day + 1 == sti::END {
                        self.joints.totals.0[19] += 1;
                    }
                }
                keep
            });
    }

    // Four point-prevalence snapshots. Use exact ages without adding any
    // per-person fields or scanning the whole population on ordinary days.
    pub(super) fn observe_sti_prevalence(&mut self, day: u64) {
        if !sti::in_window(day) || (day + 1) % 365 != 0 {
            return;
        }
        let delta = self.age_delta_at(day);
        let mut total = [0u64; 2];
        for p in 0..self.people {
            if self.alive_by_person[p] == 0 {
                continue;
            }
            let age = age_at_delta(self.age_days_at_anchor_by_person[p], delta);
            if !(sti::MIN_AGE..50 * 365).contains(&age) {
                continue;
            }
            let sex = usize::from(self.male_by_person[p] != 0);
            total[sex] += 1;
            for r in self.person_infections.records_for_person(p) {
                if let Some(k) = sti::kind(r.bacteria as usize) {
                    if self.infections[r.bacteria as usize].level[r.record as usize] > INFECTION_EPS
                    {
                        self.sti_summary.0[k][12 + sex] += 1;
                    }
                }
            }
        }
        for row in &mut self.sti_summary.0 {
            row[14] += total[0];
            row[15] += total[1];
        }
    }
}
