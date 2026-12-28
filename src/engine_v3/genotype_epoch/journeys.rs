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
}

#[derive(Debug, Clone)]
struct Day {
    state: &'static str,
    hospital: bool,
    immune_deficient: bool,
    drugs: String,
    details: Option<ClinicalDay>,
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
    progression: Option<(f64, f64, f64)>, // previous burden, immune probability, drug reduction
}

#[derive(Debug, Clone)]
pub(crate) struct Sampler {
    selection: Selection,
    retained: BTreeMap<Key, Trace>,
    active: HashMap<(usize, usize), Key>,
    follow: Vec<(Key, u32)>,
    eligible: u64,
}

impl Sampler {
    pub(super) fn new(selection: Selection) -> Self {
        Self {
            selection,
            retained: BTreeMap::new(),
            active: HashMap::new(),
            follow: Vec::new(),
            eligible: 0,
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
        });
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
        progression: Option<(f64, f64, f64)>,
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
        let slot = inf.diagnostic_slot[i];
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
        trace.days.push(Day {
            state: exit.unwrap_or(if active { "active" } else { "fading" }),
            hospital: inpatient,
            immune_deficient: deficient,
            drugs: drug_list(treatments, p),
            details: Some(details),
        });
        if exit.is_some() || trace.days.len() >= self.selection.days as usize {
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
            trace.days.push(Day {
                state: if dead {
                    death(shard.death_cause_by_person[p])
                } else {
                    "follow_up"
                },
                hospital: !dead && shard.care_population.is_hospitalized(p),
                immune_deficient: shard.immunodeficient_by_person[p] != 0,
                drugs: if dead {
                    String::new()
                } else {
                    drug_list(&shard.treatments, p)
                },
                details: None,
            });
            !dead && day - cleared < FOLLOW_UP
        });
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
        drug_list(&store, 0),
        "amoxicillin:1.00000:Targeted + H. pylori:100"
    );
    store.stop(0, drug);
    assert_eq!(drug_list(&store, 0), "amoxicillin:1.00000:H. pylori:100");
}

fn drug_list(store: &TreatmentExposureStore, p: usize) -> String {
    let mut current = store
        .records_for_person(p)
        .filter(|r| r.is_current())
        .collect::<Vec<_>>();
    current.sort_unstable_by_key(|r| r.drug);
    current
        .iter()
        .map(|r| {
            let mut labels = Vec::new();
            let bit = 1u64 << r.drug;
            if store.ordinary_mask(p) & bit != 0 {
                labels.push(format!("{:?}", r.context));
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
        .join("|")
}

const HEADER: &str = "schema,run_id,seed,workers,simulation_start,maximum_days,filter_bacterium,filter_syndrome,window_start,window_end,eligible,sample_size,journey_id,person_id,bacterium,syndrome,acquisition_day,age_days,sex,region,hospital_acquired,onset_threshold,severe_threshold,early_propensity,day,step,state,observation_end,hospital,immunodeficient,current_drugs,opening_level,level,immune_probability,drug_reduction,symptomatic,severe,sepsis,blood,blood_known,controlled,residual,contact,ever_contact,identified,ast,reported_positive_drugs";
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
            "v3.1,{run_id},{seed},{workers},{epoch},{days},{filter},{site},{from},{until},{eligible},{size},{id},{person},{bacterium},{syndrome},{start},{age},{sex},{region},{acquired},{onset:.6},{severe:.6},{early}",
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
                if let Some((opening, hazard, effect)) = x.progression {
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
                    x.ast
                )?;
                write!(writer, ",")?;
                let mut remaining = x.reported;
                while remaining != 0 {
                    let drug = remaining.trailing_zeros() as usize;
                    remaining &= remaining - 1;
                    write!(writer, "{}", DRUG_SHORT_NAMES[drug])?;
                    if remaining != 0 {
                        write!(writer, "|")?;
                    }
                }
            } else {
                // Only person-level observations continue after episode clearance.
                write!(writer, ",,,,,,,,,,,,,,,,")?;
            }
            writeln!(writer)?;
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
