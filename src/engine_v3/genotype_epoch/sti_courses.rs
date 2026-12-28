//! Ordinary indications live independently of physical exposure. Keep only
//! currently prescribed STI links, including any remaining days after cure.
use super::*;
use std::collections::HashMap;

#[derive(Debug)]
struct Link {
    bacterium: usize,
    kind: Option<usize>,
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

#[derive(Default)]
pub(super) struct Courses {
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
    pub(super) fn register_sti_course(
        &mut self,
        p: usize,
        indications: u64,
        drug: usize,
        day: u64,
        context: TreatmentSelectionContext,
        new_ordinary: bool,
    ) -> bool {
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
            // The same empirical decision applies to any clinically
            // indistinguishable genital presentation.
            if kind.is_none() && plan.is_none() {
                continue;
            }
            let Some(r) = self.person_infections.find_bacteria(p, b) else {
                continue;
            };
            let i = r.record as usize;
            let inf = &self.infections[b];
            if inf.course[i].treatment_drugs & (1u64 << drug) != 0 {
                continue;
            }
            linked = true;
            let stream = inf.stream[i];
            self.sti_courses.unlink(p, drug, b, &mut self.sti_summary);
            self.sti_courses
                .links
                .entry((p, drug))
                .or_default()
                .push(Link {
                    bacterium: b,
                    kind,
                    stream,
                    start: day,
                    days: 0,
                    due: plan.map(|x| day + u64::from(x.days)),
                });
            if new_ordinary {
                self.sti_courses.owned.insert((p, drug));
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
        linked && plan.is_some_and(|x| x.days == 1)
    }

    // End planned therapy before the daily refill. Do not open the ordinary
    // relapse/restart lottery just because a planned component reached its end.
    pub(super) fn expire_sti_courses(&mut self, day: u64) {
        let mut due = Vec::new();
        for (&(p, d), links) in &self.sti_courses.links {
            for link in links {
                if link.due.is_some_and(|end| end <= day) {
                    due.push((p, d, link.bacterium, link.stream, link.start));
                }
            }
        }
        // Changes to the sparse treatment lists must have deterministic order.
        due.sort_unstable();
        for (p, d, b, stream, start) in due {
            let owned = self.sti_courses.owned.contains(&(p, d));
            self.sti_courses.unlink(p, d, b, &mut self.sti_summary);
            if let Some(r) = self.person_infections.find_bacteria(p, b) {
                let i = r.record as usize;
                let inf = &mut self.infections[b];
                if inf.stream[i] == stream {
                    inf.detach(
                        i,
                        1u64 << d,
                        self.program.drug_activity_to_bacteria_level_multiplier(),
                    );
                    inf.course[i].review_after = day.max(start + 7) as u32;
                }
            }
            if !owned || self.sti_courses.links.contains_key(&(p, d)) {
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

    pub(super) fn observe_sti_treatment_days(&mut self, day: u64) {
        for (&(_, d), links) in &mut self.sti_courses.links {
            for link in links {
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
