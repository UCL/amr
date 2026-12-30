//! Optional per-acquisition observer. No model random numbers, population scans
//! or changes to the daily output schema. Sampling occurs before the first
//! progression draw, so infections that end on day zero can be selected.
use super::*;
use crate::simulation::population::DRUG_SHORT_NAMES;
use std::collections::{BTreeMap, HashMap};
use std::io::{self, Write};
use std::path::PathBuf;

const FOLLOW_UP: u32 = 7;
const SAMPLE_DOMAIN: u64 = 0x4a4f_5552_4e45_5931;

/// Optional companion to one invocation of the model.
#[derive(Debug, Clone)]
pub struct JourneyRequest {
    pub path: PathBuf,
    pub count: usize,
    pub from_day: Option<u32>,
    pub days: u32,
    pub bacterium: Option<String>,
    pub syndrome: Option<u8>,
}

impl JourneyRequest {
    pub fn new(path: PathBuf) -> Self {
        Self {
            path,
            count: 100,
            from_day: None,
            days: 60,
            bacterium: None,
            syndrome: None,
        }
    }

    pub(crate) fn selection(&self, cfg: GenotypeEpochRunConfig) -> io::Result<Selection> {
        let invalid = |s| io::Error::new(io::ErrorKind::InvalidInput, s);
        if self
            .path
            .extension()
            .and_then(|s| s.to_str())
            .is_none_or(|s| !s.eq_ignore_ascii_case("csv"))
        {
            return Err(invalid("journey output must be a new .csv path"));
        }
        if !(1..=500).contains(&self.count)
            || !(1..=180).contains(&self.days)
            || self.count * self.days as usize > 30_000
        {
            return Err(invalid(
                "choose 1..500 journeys and 1..180 days, at most 30,000 episode-days",
            ));
        }
        if self.syndrome.is_some_and(|s| !(1..=10).contains(&s)) {
            return Err(invalid("journey syndrome must be 1..10"));
        }
        let bacterium = self
            .bacterium
            .as_ref()
            .map(|name| {
                let slug = name.trim().to_ascii_lowercase().replace(' ', "_");
                BACTERIA_LIST
                    .iter()
                    .position(|b| *b == slug)
                    .ok_or_else(|| invalid("unknown journey bacterium, use the V3 organism name"))
            })
            .transpose()?;
        let end = u32::try_from(cfg.epoch_start.saturating_add(cfg.passes as u64))
            .map_err(|_| invalid("journey window exceeds model days"))?;
        let start = self
            .from_day
            .unwrap_or_else(|| end.saturating_sub(4 * 365).max(cfg.epoch_start as u32));
        if u64::from(start) < cfg.epoch_start || start >= end {
            return Err(invalid(
                "journey start day must be inside the simulated window",
            ));
        }
        Ok(Selection {
            simulation_start: cfg.epoch_start,
            start,
            end,
            count: self.count,
            days: self.days,
            bacterium,
            syndrome: self.syndrome,
            seed: cfg.seed,
        })
    }
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct Selection {
    simulation_start: u64,
    start: u32,
    end: u32,
    count: usize,
    days: u32,
    bacterium: Option<usize>,
    syndrome: Option<u8>,
    seed: u64,
}

// The global bottom K must be in the union of the workers' bottom K sets.
// The other key components resolve priority ties independently of worker order.
type Key = (u64, usize, usize, u32);

#[derive(Debug, Clone)]
struct Trace {
    properties: BTreeMap<usize, (f64, f64)>,
    biology: Option<Biology>,
    stream: u64,
    local: usize,
    syndrome: u8,
    age_days: u32,
    male: bool,
    home: u8,
    hospital_acquired: bool,
    general: bool,
    severity_threshold: f64,
    onset_threshold: f64,
    propensity: bool,
    days: Vec<Day>,
    review: Option<Review>,
}

// Only sampled episodes take part in these observations. Copy the state
// between activity and progression: later changes to the majority or the
// microbiome must not retrospectively change the calculated drug activity.
#[derive(Debug, Clone, Copy, Default)]
struct ResponseClock {
    reference: Option<f64>,
    due: Option<i64>,
}

impl ResponseClock {
    fn at(shard: &GenotypeShard, b: usize, i: usize, day: i64) -> Self {
        let inf = &shard.infections[b];
        let age = inf.days_on_treatment[i];
        if age < 0 || inf.course[i].treatment_drugs == 0 {
            return Self::default();
        }
        let treatment = &shard.treatment_program;
        let pending =
            treatment.treatment_failure_enabled() && inf.treatment_failure_assessed[i] == 0;
        Self {
            reference: Some(inf.level_at_treatment_start[i]),
            due: pending.then(|| {
                day - i64::from(age)
                    + i64::from(treatment.treatment_failure_assessment_day(b, inf.syndrome[i]))
            }),
        }
    }
}

#[derive(Debug, Clone)]
struct Biology {
    any: u64,
    majority: u64,
    carriage: Option<u64>,
    end: Option<(u64, u64)>,
    exposure: String,
    baseline: f64,
    growth: f64,
    response: f64,
    total: f64,
    controlled: bool,
    clock: ResponseClock,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Progression {
    pub(super) opening: f64,
    pub(super) hazard: f64,
    pub(super) reduction: f64,
    pub(super) before_immune: f64,
    pub(super) immune_event: bool,
}

impl Sampler {
    pub(super) fn after_activity(&mut self, step: u64, shard: &GenotypeShard) {
        use std::fmt::Write as _;
        for (&(p, b), key) in &self.active {
            let Some(r) = shard.person_infections.find_bacteria(p, b) else {
                continue;
            };
            let i = r.record as usize;
            let inf = &shard.infections[b];
            let trace = self.retained.get_mut(key).unwrap();
            if trace.stream != inf.stream[i] {
                continue;
            }
            let eligible =
                resistance_activity_eligible(step, inf.resistance_activity_eligible_day[i]);
            let profile = shard.infection_genotypes.profile(b, inf.profile[i]);
            let site = inf.syndrome[i] as usize;
            let mut entries = String::new();
            let program = &shard.program;
            let mut exposures = shard.treatments.activity_exposures_for_person(p).to_vec();
            exposures.sort_unstable_by_key(|x| x.drug);
            for x in exposures {
                let d = x.drug as usize;
                if x.level <= 0.0 && !shard.treatments.has_current_drug(p, d) {
                    continue;
                }
                let penetration =
                    program.syndrome_drug_penetration()[site * program.drug_count() + d];
                let any_r = profile[d];
                let [actual, potential, retained, potency] =
                    activity_terms(program, b, d, site, x.level, any_r);
                trace.properties.entry(d).or_insert((potency, penetration));
                let status = if !shard.treatments.reaches_infection(p, b, d) {
                    "excluded"
                } else if !eligible {
                    "deferred"
                } else {
                    "applied"
                };
                let (potential, actual) = if status == "applied" {
                    (potential, actual)
                } else {
                    (0.0, 0.0)
                };
                if !entries.is_empty() {
                    entries.push('|');
                }
                write!(
                    &mut entries,
                    "{}:{}:{any_r}:{retained}:{potential}:{actual}:{status}",
                    DRUG_SHORT_NAMES[d], x.level
                )
                .unwrap();
            }
            let controlled = inf.course[i].immune_controlled;
            trace.biology = Some(Biology {
                any: inf.any_mask[i],
                majority: inf.majority_mask[i],
                carriage: shard
                    .microbiomes
                    .contains(p, b)
                    .then(|| shard.microbiomes.mask(p, b)),
                end: None,
                exposure: entries,
                baseline: inf.baseline_change[i],
                growth: if controlled {
                    0.0
                } else {
                    inf.baseline_change[i]
                },
                response: inf.response_multiplier[i],
                total: inf.antibiotic_effect[i],
                controlled,
                clock: ResponseClock::at(shard, b, i, trace.days.len() as i64),
            });
        }
    }

    pub(super) fn after_transfer(&mut self, shard: &GenotypeShard) {
        // Cleared and deceased episodes have already left the active map.
        self.active.retain(|&(p, b), key| {
            let trace = self.retained.get_mut(key).unwrap();
            if let Some(r) = shard.person_infections.find_bacteria(p, b) {
                let inf = &shard.infections[b];
                let i = r.record as usize;
                if inf.stream[i] == trace.stream {
                    if let Some(row) = trace.days.last_mut().and_then(|d| d.biology.as_mut()) {
                        row.end = Some((inf.any_mask[i], inf.majority_mask[i]));
                    }
                }
            }
            trace.days.len() < self.selection.days as usize
        });
    }
}

fn write_model_state(
    writer: &mut impl Write,
    row: &Day,
    trace: &Trace,
    day: u32,
    labels: &[&str],
) -> io::Result<()> {
    write!(writer, ",")?;
    if day == 0 {
        for (idx, (&d, &(potency, penetration))) in trace.properties.iter().enumerate() {
            if idx != 0 {
                write!(writer, "|")?;
            }
            write!(writer, "{}:{potency}:{penetration}", DRUG_SHORT_NAMES[d])?;
        }
    }
    if let (Some(b), Some(x)) = (&row.biology, &row.details) {
        let q = x
            .progression
            .expect("sampled activity requires progression");
        let change = match (b.controlled, x.controlled) {
            _ if row.state.starts_with("cleared") => "cleared",
            (false, true) => "gained",
            (true, false) => "lost",
            _ => "unchanged",
        };
        write!(
            writer,
            ",{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
            b.exposure,
            names(b.any, labels),
            names(b.majority, labels),
            u8::from(b.carriage.is_some()),
            names(b.carriage.unwrap_or(0), labels),
            names(b.end.map_or(0, |x| x.0), labels),
            names(b.end.map_or(0, |x| x.1), labels),
            b.baseline,
            b.growth,
            b.response,
            b.total,
            q.before_immune,
            u8::from(q.immune_event),
            change
        )?;
    } else {
        // No infection update on a death or follow-up day.
        write!(writer, "{}", ",".repeat(14))?;
    }
    for clock in [
        row.biology.as_ref().map(|b| b.clock),
        row.review.as_ref().map(|r| r.clock),
    ] {
        let clock = clock.unwrap_or_default();
        write!(
            writer,
            ",{},{}",
            clock.reference.map(|v| v.to_string()).unwrap_or_default(),
            clock.due.map(|d| d.to_string()).unwrap_or_default()
        )?;
    }
    writeln!(writer)
}

// A person-level transition can be seen in several simultaneous journeys.
#[derive(Debug, Clone, Copy)]
pub(super) enum Admission {
    Ordinary,
    HospitalDrug(usize),
    Opat(usize),
}

#[derive(Debug, Clone)]
struct Day {
    biology: Option<Biology>,
    late_report: Option<u64>,
    recovered_ast_stops: u64,
    admission: Option<Admission>,
    state: &'static str,
    hospital: bool,
    immune_deficient: bool,
    drugs: String,
    origins: String,
    review: Option<Review>,
    linked: u64,
    details: Option<ClinicalDay>,
}

// The sampled episode is observed before step 5 and again at the end of
// progression. There is no pre-prescribing observation on acquisition day.
#[derive(Debug, Clone)]
struct Review {
    clock: ResponseClock,
    symptomatic: bool,
    severe: bool,
    sepsis: bool,
    hospital: bool,
    identified: bool,
    ast: &'static str,
    reported: u64,
    linked: u64,
    events: Vec<String>,
    failure: &'static str,
    access: Option<course::FailureAccess>,
}

#[derive(Debug, Clone, Copy)]
struct Origin {
    context: TreatmentUseContext,
    indications: u64,
}

fn names(mut bits: u64, labels: &[&str]) -> String {
    let mut text = String::new();
    while bits != 0 {
        let b = bits.trailing_zeros() as usize;
        bits &= bits - 1;
        if !text.is_empty() {
            text.push('|');
        }
        text.push_str(labels[b]);
    }
    text
}

fn panel(
    b: usize,
    slot: u32,
    diagnostics: &DiagnosticStore,
    profiles: &ResistanceGenotypeTable,
    testing: &TestingProgram,
) -> (bool, &'static str, u64) {
    let identified = slot != NO_DIAGNOSTIC_SLOT;
    let ast = if !identified {
        "none"
    } else if diagnostics.result_profile(slot).is_valid() {
        "ready"
    } else if diagnostics.initiated_day(slot) != NO_DIAGNOSTIC_DAY {
        "pending"
    } else {
        "none"
    };
    // Reuse the stored test panel including the reporting errors already
    // realised by V3. Do not draw errors again or substitute today's profile.
    let mut reported = 0;
    if ast == "ready" {
        let errors = diagnostics.result_error_mask(slot);
        let panel = profiles.profile(b, diagnostics.result_profile(slot));
        for (drug, &value) in panel.iter().enumerate() {
            if testing.result_value(value, errors & (1u64 << drug) != 0) > 0.0 {
                reported |= 1u64 << drug;
            }
        }
    }
    (identified, ast, reported)
}

#[derive(Debug, Clone)]
struct ClinicalDay {
    level: f64,
    symptomatic: bool,
    severe: bool,
    sepsis: bool,
    blood: bool,
    known: bool,
    controlled: bool,
    residual: bool,
    contact: &'static str,
    sought: bool,
    identified: bool,
    ast: &'static str,
    reported: u64,
    // No progression draw on the day of death.
    progression: Option<Progression>,
}

#[derive(Debug, Clone)]
pub(crate) struct Sampler {
    selection: Selection,
    retained: BTreeMap<Key, Trace>,
    active: HashMap<(usize, usize), Key>,
    follow: Vec<(Key, u32)>,
    eligible: u64,
    origins: HashMap<(usize, usize), Origin>,
    admissions: HashMap<usize, Admission>,
    // Epoch-local events, matched to the original sampled episode even if
    // another infection of the same species has appeared.
    late_reports: HashMap<(usize, usize, u64), u64>,
    recovered_ast_stops: HashMap<(usize, usize, u64), u64>,
}

impl Sampler {
    pub(super) fn new(selection: Selection) -> Self {
        Self {
            selection,
            retained: BTreeMap::new(),
            active: HashMap::new(),
            follow: Vec::new(),
            eligible: 0,
            origins: HashMap::new(),
            admissions: HashMap::new(),
            late_reports: HashMap::new(),
            recovered_ast_stops: HashMap::new(),
        }
    }

    // The caller constructs demographics only for accepted entries.
    fn offer(
        &mut self,
        day: u32,
        global: usize,
        local: usize,
        b: usize,
        syndrome: u8,
        make: impl FnOnce() -> Trace,
    ) {
        let s = self.selection;
        if day < s.start
            || day >= s.end
            || s.bacterium.is_some_and(|x| x != b)
            || s.syndrome.is_some_and(|x| x != syndrome)
        {
            return;
        }
        self.eligible += 1;
        let rank = splitmix64(
            splitmix64(s.seed ^ SAMPLE_DOMAIN ^ global as u64)
                ^ ((b as u64) << 32)
                ^ u64::from(day),
        );
        let key = (rank, global, b, day);
        if self.retained.len() == s.count {
            if key >= *self.retained.last_key_value().unwrap().0 {
                return;
            }
            let (old, t) = self.retained.pop_last().unwrap();
            if self.active.get(&(t.local, old.2)) == Some(&old) {
                self.active.remove(&(t.local, old.2));
            }
            self.follow.retain(|(k, _)| *k != old);
        }
        self.retained.insert(key, make());
        self.active.insert((local, b), key);
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn acquire(
        &mut self,
        day: u32,
        global: usize,
        b: usize,
        slab: &InfectionSlab,
        i: usize,
        age_days: u32,
        male: bool,
        home: u8,
        onset_threshold: f64,
        centre: f64,
    ) {
        let local = slab.person[i] as usize;
        let ep = slab.course[i];
        let general = slab.course_centre.is_some();
        self.offer(day, global, local, b, slab.syndrome[i], || Trace {
            properties: BTreeMap::new(),
            biology: None,
            stream: slab.stream[i],
            local,
            syndrome: slab.syndrome[i],
            age_days,
            male,
            home,
            hospital_acquired: slab.clinical_flags[i] & INFECTION_HOSPITAL_ACQUIRED != 0,
            general,
            severity_threshold: if general {
                ep.severe_symptom_threshold.into()
            } else {
                centre
            },
            onset_threshold,
            propensity: ep.early_immune_control_propensity,
            days: Vec::new(),
            review: None,
        });
    }

    pub(super) fn before_prescribing(&mut self, shard: &GenotypeShard) {
        for (&(p, b), key) in &self.active {
            let Some(r) = shard.person_infections.find_bacteria(p, b) else {
                continue;
            };
            let i = r.record as usize;
            let inf = &shard.infections[b];
            let flags = inf.clinical_flags[i];
            let (identified, ast, reported) = panel(
                b,
                inf.diagnostic_slot[i],
                &shard.diagnostics,
                &shard.infection_genotypes,
                &shard.testing_program,
            );
            let trace = self.retained.get_mut(key).unwrap();
            trace.review = Some(Review {
                clock: ResponseClock::at(shard, b, i, trace.days.len() as i64 - 1),
                symptomatic: flags & INFECTION_CLINICAL_SYMPTOMATIC != 0,
                severe: flags & INFECTION_CLINICAL_SEVERE_SYMPTOMATIC != 0,
                sepsis: flags & INFECTION_CLINICAL_SEPSIS != 0,
                hospital: shard.care_population.is_hospitalized(p),
                identified,
                ast,
                reported,
                linked: inf.course[i].treatment_drugs & shard.treatments.ordinary_mask(p),
                events: Vec::new(),
                failure: "none",
                access: None,
            });
        }
    }

    fn review(&mut self, p: usize, b: usize) -> Option<&mut Review> {
        let key = self.active.get(&(p, b))?;
        self.retained.get_mut(key)?.review.as_mut()
    }

    // Keep current ordinary starts independently of the model's output-mode
    // context store. An ordinary course can share a drug with external therapy.
    pub(super) fn selected(
        &mut self,
        p: usize,
        d: usize,
        indications: u64,
        context: TreatmentUseContext,
        trigger: TreatmentSelectionTrigger,
        new: bool,
    ) {
        if new {
            self.origins.insert(
                (p, d),
                Origin {
                    context,
                    indications,
                },
            );
        }
        let action = match trigger {
            TreatmentSelectionTrigger::Routine => "routine",
            TreatmentSelectionTrigger::TreatmentFailure => "failure_switch",
            TreatmentSelectionTrigger::Restart { .. } => "restart",
        };
        let mut remaining = indications;
        while remaining != 0 {
            let b = remaining.trailing_zeros() as usize;
            remaining &= remaining - 1;
            if let Some(review) = self.review(p, b) {
                let kind = if new {
                    "start"
                } else if review.linked & (1u64 << d) != 0 {
                    "continue"
                } else {
                    "link"
                };
                review.events.push(format!(
                    "{}:{kind}:{action}:{context:?}",
                    DRUG_SHORT_NAMES[d]
                ));
            }
        }
    }

    pub(super) fn end_course(&mut self, p: usize, d: usize) {
        self.origins.remove(&(p, d));
    }

    pub(super) fn release(&mut self, p: usize, b: usize, mut bits: u64, reason: &str) {
        if let Some(review) = self.review(p, b) {
            while bits != 0 {
                let d = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                review
                    .events
                    .push(format!("{}:unlink:{reason}:-", DRUG_SHORT_NAMES[d]));
            }
        }
    }

    pub(super) fn admitted(&mut self, person: usize, reason: Admission) {
        self.admissions.insert(person, reason);
    }

    pub(super) fn failure_access(&mut self, p: usize, b: usize, access: course::FailureAccess) {
        if let Some(review) = self.review(p, b) {
            review.access = Some(access);
        }
    }

    pub(super) fn failure(
        &mut self,
        p: usize,
        mut indications: u64,
        switched: bool,
        abandoned: bool,
    ) {
        while indications != 0 {
            let b = indications.trailing_zeros() as usize;
            indications &= indications - 1;
            if let Some(review) = self.review(p, b) {
                review.failure = if switched {
                    "switched"
                } else if abandoned {
                    "withdrawn"
                } else {
                    "no_change"
                };
            }
        }
    }

    pub(super) fn watching(&self, p: usize, b: usize) -> bool {
        !self.active.is_empty() && self.active.contains_key(&(p, b))
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn observe(
        &mut self,
        b: usize,
        inf: &InfectionSlab,
        i: usize,
        diagnostics: &DiagnosticStore,
        profiles: &ResistanceGenotypeTable,
        testing: &TestingProgram,
        treatments: &TreatmentExposureStore,
        inpatient: bool,
        deficient: bool,
        progression: Option<Progression>,
        exit: Option<&'static str>,
    ) {
        let p = inf.person[i] as usize;
        let Some(&key) = self.active.get(&(p, b)) else {
            return;
        };
        let trace = self.retained.get_mut(&key).unwrap();
        let cleared = exit.is_some() && progression.is_some();
        let level = if cleared { 0.0 } else { inf.level[i] };
        let flags = inf.clinical_flags[i];
        let ep = inf.course[i];
        let active = level > INFECTION_EPS;
        let (identified, ast, reported) =
            panel(b, inf.diagnostic_slot[i], diagnostics, profiles, testing);
        let details = ClinicalDay {
            reported,
            level,
            symptomatic: active && flags & INFECTION_CLINICAL_SYMPTOMATIC != 0,
            severe: active && flags & INFECTION_CLINICAL_SEVERE_SYMPTOMATIC != 0,
            sepsis: flags & INFECTION_CLINICAL_SEPSIS != 0,
            blood: ep.bloodstream_involvement && !cleared,
            known: ep.bloodstream_involvement_known,
            controlled: ep.immune_controlled && !cleared,
            residual: !cleared
                && ep.residual(
                    level,
                    if active {
                        flags
                    } else {
                        flags & INFECTION_CLINICAL_SEPSIS
                    },
                ),
            contact: match ep.contact {
                course::Contact::None => "none",
                course::Contact::Consultation => "first",
                course::Contact::Reassessment => "review",
            },
            sought: ep.has_sought_medical_attention,
            identified,
            ast,
            progression,
        };
        let (drugs, origins) = drug_list(treatments, p, &self.origins);
        trace.days.push(Day {
            admission: self.admissions.get(&p).copied(),
            state: exit.unwrap_or(if active { "active" } else { "fading" }),
            hospital: inpatient,
            immune_deficient: deficient,
            drugs,
            origins,
            review: trace.review.take(),
            linked: ep.treatment_drugs & treatments.ordinary_mask(p),
            late_report: self.late_reports.get(&(p, b, trace.stream)).copied(),
            recovered_ast_stops: self
                .recovered_ast_stops
                .get(&(p, b, trace.stream))
                .copied()
                .unwrap_or_default(),
            biology: trace.biology.take(),
            details: Some(details),
        });
        if exit.is_some() {
            self.active.remove(&(p, b));
            if cleared {
                self.follow.push((key, key.3 + trace.days.len() as u32 - 1));
            }
        }
    }

    pub(super) fn follow_up(&mut self, day: u32, shard: &GenotypeShard) {
        self.follow.retain(|&(key, cleared)| {
            if day <= cleared {
                return true;
            }
            let trace = self.retained.get_mut(&key).unwrap();
            let p = trace.local;
            let dead = shard.alive_by_person[p] == 0;
            let (drugs, origins) = if dead {
                Default::default()
            } else {
                drug_list(&shard.treatments, p, &self.origins)
            };
            trace.days.push(Day {
                admission: self.admissions.get(&p).copied(),
                state: if dead {
                    death(shard.death_cause_by_person[p])
                } else {
                    "follow_up"
                },
                hospital: !dead && shard.care_population.is_hospitalized(p),
                immune_deficient: shard.immunodeficient_by_person[p] != 0,
                drugs,
                origins,
                review: None,
                linked: 0,
                late_report: self.late_reports.get(&(p, key.2, trace.stream)).copied(),
                recovered_ast_stops: self
                    .recovered_ast_stops
                    .get(&(p, key.2, trace.stream))
                    .copied()
                    .unwrap_or_default(),
                biology: None,
                details: None,
            });
            !dead && day - cleared < FOLLOW_UP
        });
        self.admissions.clear();
        self.late_reports.clear();
        self.recovered_ast_stops.clear();
    }

    pub(super) fn late_report(&mut self, p: usize, b: usize, stream: u64, positive: u64) {
        self.late_reports.insert((p, b, stream), positive);
    }

    pub(super) fn recovered_stop(&mut self, p: usize, b: usize, stream: u64, drug: usize) {
        *self.recovered_ast_stops.entry((p, b, stream)).or_default() |= 1 << drug;
    }
}

impl GenotypeShard {
    pub(super) fn observe_link_end(&mut self, person: usize, drug: usize, reason: &str) {
        if let Some(observer) = &mut self.journeys {
            for r in self.person_infections.records_for_person(person) {
                let b = r.bacteria as usize;
                let bits =
                    self.infections[b].course[r.record as usize].treatment_drugs & (1u64 << drug);
                if bits != 0 {
                    observer.release(person, b, bits, reason);
                }
            }
        }
    }
}

pub(super) fn death(cause: u8) -> &'static str {
    match cause {
        DEATH_CAUSE_SEPSIS => "death_sepsis",
        DEATH_CAUSE_INFECTION_NON_SEPSIS => "death_infection",
        DEATH_CAUSE_DRUG_TOXICITY => "death_toxicity",
        _ => "death_background",
    }
}

// Use model names and actual patient exposures. No inferred prescribing indication.
#[cfg(test)]
#[test]
fn external_therapy_shows_both_indications_on_one_line() {
    let mut store = TreatmentExposureStore::new(1);
    store.enable_context_tracking();
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "amoxicillin")
        .unwrap();
    store.begin_external(0, 0, drug, 100, 14, 1.0);
    store.start_with_context(
        0,
        drug,
        103,
        1.0,
        crate::engine_v3::treatment::TreatmentUseContext::Targeted,
    );
    assert_eq!(
        drug_list(&store, 0, &HashMap::new()).0,
        "amoxicillin:1.00000:Targeted + H. pylori:100"
    );
    store.stop(0, drug);
    assert_eq!(
        drug_list(&store, 0, &HashMap::new()).0,
        "amoxicillin:1.00000:H. pylori:100"
    );
}

fn drug_list(
    store: &TreatmentExposureStore,
    p: usize,
    origins: &HashMap<(usize, usize), Origin>,
) -> (String, String) {
    let mut sources = Vec::new();
    let mut current = store
        .records_for_person(p)
        .filter(|r| r.is_current())
        .collect::<Vec<_>>();
    current.sort_unstable_by_key(|r| r.drug);
    let drugs = current
        .iter()
        .map(|r| {
            let mut labels = Vec::new();
            let bit = 1u64 << r.drug;
            if store.ordinary_mask(p) & bit != 0 {
                let origin = origins.get(&(p, r.drug as usize));
                labels.push(format!("{:?}", origin.map_or(r.context, |o| o.context)));
                if let Some(o) = origin.filter(|o| o.indications != 0) {
                    sources.push(format!(
                        "{}:{}",
                        DRUG_SHORT_NAMES[r.drug as usize],
                        names(o.indications, &BACTERIA_LIST).replace('|', "+")
                    ));
                }
            }
            for (kind, mask) in store.external_masks(p).into_iter().enumerate() {
                if mask & bit != 0 {
                    labels.push(["H. pylori", "DS-TB", "MDR/RR-TB"][kind].to_owned());
                }
            }
            format!(
                "{}:{:.5}:{}:{}",
                DRUG_SHORT_NAMES[r.drug as usize],
                r.level,
                labels.join(" + "),
                r.current_start_day
            )
        })
        .collect::<Vec<_>>()
        .join("|");
    (drugs, sources.join("|"))
}

const HEADER: &str = "schema,run_id,seed,workers,simulation_start,maximum_days,filter_bacterium,filter_syndrome,window_start,window_end,eligible,sample_size,journey_id,person_id,bacterium,syndrome,acquisition_day,age_days,sex,region,hospital_acquired,onset_threshold,severe_threshold,early_propensity,day,step,state,observation_end,hospital,immunodeficient,current_drugs,opening_level,level,immune_probability,drug_reduction,symptomatic,severe,sepsis,blood,blood_known,controlled,residual,contact,ever_contact,identified,ast,reported_positive_drugs,course_origins,linked_drugs,symptomatic_at_review,severe_at_review,sepsis_at_review,hospital_at_review,identified_at_review,ast_at_review,reported_positive_at_review,linked_at_review,treatment_events,treatment_failure,admission_reason,admission_drug,failure_access,recovered_ast_stops,drug_properties,drug_activity,mechanism_any,mechanism_majority,microbiome_present,mechanism_microbiome,mechanism_any_end,mechanism_majority_end,baseline_change,growth_applied,response_multiplier,total_activity,level_before_immune,immune_event,control_change,level_at_treatment_start,failure_due_day,review_start_level,review_due_day";
const REGION: [&str; 7] = [
    "North America",
    "South America",
    "Africa",
    "Asia",
    "Europe",
    "Oceania",
    "Home",
];

pub(crate) fn export(
    report: &GenotypeEpochRunReport,
    s: Selection,
    run_id: u32,
    writer: &mut impl Write,
) -> io::Result<()> {
    let mut eligible = 0;
    let mut selected = Vec::new();
    for worker in &report.workers {
        let sample = worker
            .journeys
            .as_ref()
            .ok_or_else(|| io::Error::other("missing journey observer"))?;
        eligible += sample.eligible;
        selected.extend(sample.retained.iter());
    }
    selected.sort_unstable_by_key(|(key, _)| **key);
    selected.truncate(s.count);
    let labels = crate::simulation::population::ResistanceMechanism::all()
        .iter()
        .map(|m| m.as_str())
        .collect::<Vec<_>>();
    writeln!(writer, "{HEADER}")?;
    for (order, (&(.., person, b, start), trace)) in selected.iter().enumerate() {
        let sex = if trace.male { "male" } else { "female" };
        let optional = |v: bool| {
            if trace.general {
                if v {
                    "1"
                } else {
                    "0"
                }
            } else {
                ""
            }
        };
        let prefix = format!(
            "v3.5,{run_id},{seed},{workers},{epoch},{days},{filter},{site},{from},{until},{eligible},{size},{id},{person},{bacterium},{syndrome},{start},{age},{sex},{region},{acquired},{onset:.6},{severe:.6},{early}",
            seed=s.seed,
            workers=report.workers.len(),
            epoch=s.simulation_start,
            days=s.days,
            filter=s.bacterium.map_or("all", |i| BACTERIA_LIST[i]),
            site=s.syndrome.unwrap_or(0),
            from=s.start,
            until=s.end-1,
            size=selected.len(),
            id=order+1,
            bacterium=BACTERIA_LIST[b],
            syndrome=trace.syndrome,
            age=trace.age_days,
            region=REGION[trace.home as usize],
            acquired=u8::from(trace.hospital_acquired),
            onset=trace.onset_threshold,
            severe=trace.severity_threshold,
            early=optional(trace.propensity),
        );
        for (index, row) in trace.days.iter().enumerate() {
            let day = index as u32;
            let step = start + day;
            let terminal = if index + 1 < trace.days.len() {
                ""
            } else if row.state.starts_with("death") {
                "death"
            } else if trace
                .days
                .iter()
                .rev()
                .nth(FOLLOW_UP as usize)
                .is_some_and(|d| d.state.starts_with("cleared"))
            {
                "follow_up_complete"
            } else if step + 1 == s.end {
                "run_end"
            } else {
                "day_limit"
            };
            write!(
                writer,
                "{prefix},{day},{step},{},{terminal},{},{},\"{}\"",
                row.state,
                u8::from(row.hospital),
                u8::from(row.immune_deficient),
                row.drugs.replace('"', "\"\"")
            )?;
            if let Some(x) = &row.details {
                if let Some(Progression {
                    opening,
                    hazard,
                    reduction: effect,
                    ..
                }) = x.progression
                {
                    write!(writer, ",{opening},{},{hazard},{effect}", x.level)?;
                } else {
                    write!(writer, ",,{0},,", x.level)?;
                }
                write!(
                    writer,
                    ",{},{},{},{},{},{},{},{},{},{},{}",
                    u8::from(x.symptomatic),
                    u8::from(x.severe),
                    u8::from(x.sepsis),
                    u8::from(x.blood),
                    optional(x.known),
                    optional(x.controlled),
                    optional(x.residual),
                    if trace.general { x.contact } else { "" },
                    optional(x.sought),
                    u8::from(x.identified),
                    if row.late_report.is_some() {
                        "ready"
                    } else {
                        x.ast
                    }
                )?;
                write!(
                    writer,
                    ",{}",
                    names(row.late_report.unwrap_or(x.reported), &DRUG_SHORT_NAMES)
                )?;
            } else {
                // A completed panel can outlive the sampled infection.
                write!(writer, ",,,,,,,,,,,,,,")?;
                if let Some(panel) = row.late_report {
                    write!(writer, ",ready,{}", names(panel, &DRUG_SHORT_NAMES))?;
                } else {
                    write!(writer, ",,")?;
                }
            }
            write!(
                writer,
                ",{},{}",
                row.origins,
                names(row.linked, &DRUG_SHORT_NAMES)
            )?;
            if let Some(r) = &row.review {
                write!(
                    writer,
                    ",{},{},{},{},{},{},{},{},{},{}",
                    u8::from(r.symptomatic),
                    u8::from(r.severe),
                    u8::from(r.sepsis),
                    u8::from(r.hospital),
                    u8::from(r.identified),
                    r.ast,
                    names(r.reported, &DRUG_SHORT_NAMES),
                    names(r.linked, &DRUG_SHORT_NAMES),
                    r.events.join("|"),
                    r.failure
                )?;
            } else {
                // Acquisition is after treatment decisions. No episode review
                // is applicable on day zero or after physical clearance.
                write!(writer, ",,,,,,,,,,")?;
            }
            let (admission, drug) = match row.admission {
                None => ("none", ""),
                Some(Admission::Ordinary) => ("ordinary", ""),
                Some(Admission::HospitalDrug(d)) => ("hospital_drug", DRUG_SHORT_NAMES[d]),
                Some(Admission::Opat(d)) => ("opat", DRUG_SHORT_NAMES[d]),
            };
            let access = match row.review.as_ref().and_then(|r| r.access) {
                None => "",
                Some(course::FailureAccess::Inpatient) => "inpatient",
                Some(course::FailureAccess::Contact) => "contact",
                Some(course::FailureAccess::Scheduled) => "scheduled_review",
                Some(course::FailureAccess::WithoutContact) => "without_contact",
                Some(course::FailureAccess::Deferred) => "deferred",
            };
            write!(
                writer,
                ",{admission},{drug},{access},{}",
                names(row.recovered_ast_stops, &DRUG_SHORT_NAMES)
            )?;
            write_model_state(writer, row, trace, day, &labels)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn model() -> GenotypeEpochRunConfig {
        GenotypeEpochRunConfig {
            passes: 60,
            epoch_start: 33580,
            seed: 431772,
            calibration_collect_stride: 0,
            clearance_prefetch_distance: 128,
        }
    }
    fn spec(count: usize) -> Selection {
        let mut req = JourneyRequest::new("test.csv".into());
        req.count = count;
        req.selection(model()).unwrap()
    }
    fn offer(s: &mut Sampler, g: usize, b: usize, day: u32, site: u8) {
        s.offer(day, g, g, b, site, || Trace {
            properties: BTreeMap::new(),
            biology: None,
            stream: 0,
            local: g,
            syndrome: site,
            age_days: 3650,
            male: false,
            home: 2,
            hospital_acquired: false,
            general: true,
            severity_threshold: 3.0,
            onset_threshold: 0.5,
            propensity: false,
            days: Vec::new(),
            review: None,
        });
    }

    #[test]
    fn journey_sampling_is_independent_of_order_and_worker_partition() {
        let mut all = Sampler::new(spec(7));
        let mut shards = [Sampler::new(spec(7)), Sampler::new(spec(7))];
        for i in 0..97 {
            offer(&mut all, i, 3, 33581, 1);
        }
        for i in (0..97).rev() {
            offer(&mut shards[i % 2], i, 3, 33581, 1);
        }
        let mut keys = shards
            .iter()
            .flat_map(|x| x.retained.keys())
            .collect::<Vec<_>>();
        keys.sort();
        keys.truncate(7);
        assert_eq!(all.retained.keys().collect::<Vec<_>>(), keys);
        assert_eq!(all.eligible, 97);
        assert_eq!(all.active.len(), 7);
    }

    #[test]
    fn journey_limits_and_selection_apply_at_acquisition() {
        let mut req = JourneyRequest::new("test.csv".into());
        req.bacterium = Some("Escherichia coli".into());
        req.syndrome = Some(1);
        req.from_day = Some(33590);
        let sel = req.selection(model()).unwrap();
        let b = sel.bacterium.unwrap();
        let mut sampler = Sampler::new(sel);
        offer(&mut sampler, 2, b, 33589, 1);
        offer(&mut sampler, 2, b, 33590, 4);
        offer(&mut sampler, 2, b + 1, 33591, 1);
        offer(&mut sampler, 2, b, 33592, 1);
        assert_eq!(sampler.eligible, 1);
        assert_eq!(sampler.retained.len(), 1);
        req.days = 0;
        assert!(req.selection(model()).is_err());
        req.days = 61;
        req.count = 500;
        assert!(req.selection(model()).is_err());
        req.count = 1;
        req.from_day = Some(33640);
        assert!(req.selection(model()).is_err());
        req.from_day = None;
        req.bacterium = Some("unknown".into());
        assert!(req.selection(model()).is_err());
    }

    #[test]
    fn shared_course_and_failure_do_not_relabel_the_original_indication() {
        let mut sampler = Sampler::new(spec(4));
        let b = 5;
        let d = 3;
        let mut store = TreatmentExposureStore::new(1);
        store.start(0, d, 33580, 2.0);
        sampler.selected(
            0,
            d,
            1 << 6,
            TreatmentUseContext::Empiric,
            TreatmentSelectionTrigger::Routine,
            true,
        );
        offer(&mut sampler, 0, b, 33581, 1);
        let key = sampler.active[&(0, b)];
        assert!(sampler.retained[&key].review.is_none());
        sampler.retained.get_mut(&key).unwrap().review = Some(Review {
            clock: ResponseClock::default(),
            symptomatic: true,
            severe: false,
            sepsis: false,
            hospital: false,
            identified: true,
            ast: "pending",
            reported: 0,
            linked: 0,
            events: vec![],
            failure: "none",
            access: None,
        });
        sampler.selected(
            0,
            d,
            1 << b,
            TreatmentUseContext::Targeted,
            TreatmentSelectionTrigger::Restart {
                preferred_drug: None,
            },
            false,
        );
        sampler.release(0, b, 1 << d, "regimen_change");
        sampler.failure(0, 1 << b, false, true);
        let view = sampler.review(0, b).unwrap();
        assert_eq!(view.failure, "withdrawn");
        assert_eq!(
            view.events,
            [
                "amoxicillin:link:restart:Targeted",
                "amoxicillin:unlink:regimen_change:-"
            ]
        );
        let (drugs, sources) = drug_list(&store, 0, &sampler.origins);
        assert_eq!(sources, "amoxicillin:klebsiella_pneumoniae");
        assert_eq!(drugs, "amoxicillin:2.00000:Empiric:33580");
        assert!(!store.context_tracking_enabled());
        sampler.end_course(0, d);
        assert!(sampler.origins.is_empty());
    }

    #[test]
    fn journey_observation_preserves_the_model_and_has_contiguous_rows() {
        let cfg = model();
        let runtime =
            || GenotypeEpochRuntime::new(matched_baseline_runtime_config(3000, 1, cfg.seed));
        let a = runtime().run(cfg);
        let selection = spec(10);
        let b = runtime().run_observed(cfg, Some(selection));
        assert_eq!(a.checksum, b.checksum);
        assert_eq!(
            a.workers[0].schema6_model_state_sha256,
            b.workers[0].schema6_model_state_sha256
        );
        assert!(a.workers[0].journeys.is_none());
        let mut output = Vec::new();
        export(&b, selection, 1, &mut output).unwrap();
        let mut reader = csv::Reader::from_reader(&output[..]);
        let names = reader.headers().unwrap().clone();
        let ix = |key: &str| names.iter().position(|v| v == key).unwrap();
        let mut next = HashMap::new();
        let mut closed = std::collections::HashSet::new();
        let mut follow = false;
        for row in reader.records() {
            let r = row.unwrap();
            let id = r[ix("journey_id")].parse::<u32>().unwrap();
            assert!(!closed.contains(&id));
            let n = next.entry(id).or_insert(0u32);
            assert_eq!(*n, r[ix("day")].parse::<u32>().unwrap());
            let day = r[ix("step")].parse::<u32>().unwrap();
            assert_eq!(day, r[ix("acquisition_day")].parse::<u32>().unwrap() + *n);
            assert_eq!(&r[ix("schema")], "v3.5");
            if *n > 0 {
                assert!(r[ix("drug_properties")].is_empty());
            }
            if r[ix("opening_level")].is_empty() {
                for key in [
                    "drug_activity",
                    "immune_event",
                    "level_before_immune",
                    "total_activity",
                    "mechanism_any",
                    "mechanism_majority",
                ] {
                    assert!(r[ix(key)].is_empty());
                }
            } else {
                let value = |key: &str| r[ix(key)].parse::<f64>().unwrap();
                let sum = r[ix("drug_activity")]
                    .split('|')
                    .filter(|x| !x.is_empty())
                    .map(|x| x.split(':').nth(5).unwrap().parse::<f64>().unwrap())
                    .sum::<f64>();
                assert!((value("total_activity") - sum).abs() < 1e-10);
                assert_eq!(
                    value("drug_reduction"),
                    adjusted_antibiotic_effect(
                        value("opening_level"),
                        value("total_activity"),
                        value("response_multiplier")
                    )
                );
                if *n == 0 {
                    assert_eq!(sum, 0.0);
                }
                assert!(matches!(&r[ix("immune_event")], "0" | "1"));
                for name in r[ix("mechanism_majority")]
                    .split('|')
                    .filter(|x| !x.is_empty())
                {
                    assert!(r[ix("mechanism_any")].split('|').any(|v| v == name));
                }
            }
            let before_acquisition_or_followup = *n == 0 || r[ix("level")].is_empty();
            assert_eq!(
                r[ix("ast_at_review")].is_empty(),
                before_acquisition_or_followup
            );
            if before_acquisition_or_followup {
                assert!(r[ix("treatment_events")].is_empty());
                assert!(r[ix("linked_drugs")].is_empty());
            }
            if &r[ix("state")] == "follow_up" {
                assert!(r[ix("level")].is_empty());
                follow = true;
            }
            *n += 1;
            if !r[ix("observation_end")].is_empty() {
                closed.insert(id);
            }
        }
        assert_eq!(next.len(), 10);
        assert_eq!(closed.len(), 10);
        assert!(follow);
    }
}
