//! Clinical history for a single infection, kept alongside the existing infection slab.
//! Working assumptions for structural experiments; these are not calibrated estimates.
use super::{
    splitmix64, unit_f64, INFECTION_CLINICAL_SEPSIS as SEPSIS,
    INFECTION_CLINICAL_SEVERE_SYMPTOMATIC as SEVERE, INFECTION_CLINICAL_SYMPTOMATIC as SYMPTOMS,
    INFECTION_EPS,
};

pub(super) const BLOOD: u8 = 4;
// Recovery day R is the first day ending clear. A return on R+1
// continues the episode. After R and R+1 clear, R+2 starts a new one.
pub(super) const SEPSIS_CLEAR_DAYS: u64 = 2;
const NEVER: u32 = u32::MAX;

// Keep the exploratory inputs together until the scientific parameter review.
// Distinct draw domains keep episode attributes fixed across treatment decisions.
const HIGH_PROPENSITY: [f64; 3] = [0.8, 0.45, 0.10]; // enteric, other, invasive
                                                     // Same seven daily boosts as the previous linear ramp, peaking on day 3.
const EARLY_WEIGHTS: [u8; 7] = [1, 3, 5, 7, 6, 4, 2];
const EARLY_CONTROL: f64 = 0.25;
const RESIDUAL_CLEARANCE: f64 = 0.25;
const RESOLUTION_FRACTION: f64 = 0.5;
const SEVERITY_HALF_WIDTH: f64 = 0.75;
const SECONDARY_BLOOD: f64 = 0.005;
const BLOOD_RESOLUTION: f64 = 0.5;
const BLOOD_EVIDENCE: f64 = 0.5;
const FIRST_CONTACT: f64 = 0.20;
const URGENT_CONTACT: f64 = 0.80;
const FOLLOWUP_DAYS: u32 = 3;
const WITHOUT_CONTACT: f64 = 0.05;

pub(crate) fn identify(id: &mut crate::engine_v3::compiled_identity::CanonicalComponentBuilder) {
    id.u32("episode.rules", 7); // Earlier peak and taper of immune control.
    id.u32("episode.sepsis_clear_days", SEPSIS_CLEAR_DAYS as u32);
    id.f64_slice("episode.propensity", &HIGH_PROPENSITY);
    id.f64_slice("episode.early_weights", &EARLY_WEIGHTS.map(f64::from));
    id.u32("episode.review_interval", FOLLOWUP_DAYS);
    for (name, value) in [
        ("early_control", EARLY_CONTROL),
        ("residual_clearance", RESIDUAL_CLEARANCE),
        ("resolution_fraction", RESOLUTION_FRACTION),
        ("severity_half_width", SEVERITY_HALF_WIDTH),
        ("blood_spread", SECONDARY_BLOOD),
        ("blood_resolution", BLOOD_RESOLUTION),
        ("blood_evidence", BLOOD_EVIDENCE),
        ("first_contact", FIRST_CONTACT),
        ("urgent_contact", URGENT_CONTACT),
        ("without_contact", WITHOUT_CONTACT),
    ] {
        id.f64(format!("episode.{name}"), value);
    }
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(super) enum Contact {
    #[default]
    None,
    Consultation,
    Reassessment,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum FailureAccess {
    Inpatient,
    Contact,
    Scheduled,
    WithoutContact,
    Deferred,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct Episode {
    pub(super) observed: Observation,
    // Clinical state, independent of the optional B21/B22 output tracker.
    // Remains set through the first clear day only.
    sepsis_episode_start: u32,
    pub(super) most_recent_symptom_onset_day: u32,
    pub(super) severe_symptom_threshold: f32,
    pub(super) early_immune_control_propensity: bool,
    pub(super) immune_controlled: bool,
    pub(super) bloodstream_involvement: bool,
    pub(super) bloodstream_involvement_known: bool,
    pub(super) has_sought_medical_attention: bool,
    pub(super) contact: Contact,
    pub(super) review_due: bool,
    // New information today, distinct from routine inpatient or scheduled review.
    pub(super) treatment_review: bool,
    // Inverse indication link. Each set bit is a current drug intended for this
    // episode. Retirement drops the links even on same-day reacquisition.
    pub(super) treatment_drugs: u64,
    // Earliest routine review following completion of a planned course.
    pub(super) review_after: u32,
}

impl Episode {
    pub(super) fn new(stream: u64, syndrome: u8, centre: f64) -> Self {
        let group = match syndrome {
            7 => 0,
            4..=6 | 9 => 2,
            _ => 1,
        };
        let offset = (2.0 * unit_f64(splitmix64(stream ^ 0xB954_18E3_EAF0_EA47)) - 1.0)
            * SEVERITY_HALF_WIDTH.min(centre.max(0.0));
        Self {
            observed: Observation::default(),
            sepsis_episode_start: NEVER,
            most_recent_symptom_onset_day: NEVER,
            severe_symptom_threshold: (centre + offset) as f32,
            early_immune_control_propensity: unit_f64(splitmix64(stream ^ 0x4C22_7CD2_E67F_394B))
                < HIGH_PROPENSITY[group],
            immune_controlled: false,
            bloodstream_involvement: syndrome == BLOOD,
            bloodstream_involvement_known: false,
            has_sought_medical_attention: false,
            contact: Contact::None,
            review_due: false,
            treatment_review: false,
            treatment_drugs: 0,
            review_after: 0,
        }
    }

    #[inline]
    pub(super) fn residual(&self, level: f64, flags: u8) -> bool {
        level > 0.0
            && self.most_recent_symptom_onset_day != NEVER
            && flags & (SYMPTOMS | SEPSIS) == 0
    }

    pub(super) fn sepsis_open(&self) -> bool {
        self.sepsis_episode_start != NEVER
    }

    // Called for an actual clinical transition only. Resuming sepsis still
    // calls for immediate reassessment and the usual active-spell minimum.
    pub(super) fn enter_sepsis(&mut self, day: u32) -> bool {
        let new_episode = !self.sepsis_open();
        if new_episode {
            self.sepsis_episode_start = day;
        }
        self.observed.ever_septic = true;
        new_episode
    }

    pub(super) fn finish_sepsis(&mut self) {
        self.sepsis_episode_start = NEVER;
    }

    pub(super) fn sepsis_elapsed(&self, day: u32, active_days: u16) -> u16 {
        if self.sepsis_open() {
            day.saturating_sub(self.sepsis_episode_start)
                .min(u16::MAX as u32) as u16
        } else {
            // Pre-existing septic records in seeded runs have no observed onset.
            active_days
        }
    }

    pub(super) fn symptom_onset(&mut self, day: u32) {
        if self.most_recent_symptom_onset_day != NEVER {
            self.observed.recurrences = self.observed.recurrences.saturating_add(1);
        }
        self.most_recent_symptom_onset_day = day;
        self.review_due = true;
    }

    pub(super) fn symptomatic_days(&self, day: u32, flags: u8) -> Option<u32> {
        (flags & SYMPTOMS != 0 && self.most_recent_symptom_onset_day != NEVER)
            .then(|| day.saturating_sub(self.most_recent_symptom_onset_day))
    }

    // One illness can prompt several decisions. A day without a consultation
    // after a decision to withhold treatment is not a new prescribing visit.
    pub(super) fn assess_contact(&mut self, day: u32, flags: u8, inpatient: bool, draw: f64) {
        self.contact = Contact::None;
        self.treatment_review = false;
        if flags & (SYMPTOMS | SEPSIS) == 0 {
            return;
        }
        let urgent = flags & (SEVERE | SEPSIS) != 0;
        let elapsed = self.symptomatic_days(day, flags).unwrap_or(0);
        let persistent = elapsed > 1 && (elapsed - 1) % FOLLOWUP_DAYS == 0;
        if inpatient
            || (self.has_sought_medical_attention && (self.review_due || persistent))
            || (!self.has_sought_medical_attention
                && draw
                    < if urgent {
                        URGENT_CONTACT
                    } else {
                        FIRST_CONTACT
                    })
        {
            self.treatment_review = self.review_due || !self.has_sought_medical_attention;
            self.contact = if self.has_sought_medical_attention {
                Contact::Reassessment
            } else {
                Contact::Consultation
            };
            self.has_sought_medical_attention = true;
            self.review_due = false;
        }
    }

    #[inline]
    pub(super) fn consulted(&self) -> bool {
        self.contact != Contact::None
    }

    pub(super) fn prescribing_opportunity(&self, flags: u8, draw: f64) -> bool {
        flags & (SYMPTOMS | SEPSIS) != 0
            && (self.consulted() || (!self.has_sought_medical_attention && draw < WITHOUT_CONTACT))
    }

    /// A due assessment can be a scheduled review after prior care. Before
    /// first contact, reuse the same day's ordinary non-consultation opportunity.
    pub(super) fn failure_access(&mut self, inpatient: bool, draw: f64) -> FailureAccess {
        if inpatient {
            FailureAccess::Inpatient
        } else if self.consulted() {
            FailureAccess::Contact
        } else if self.has_sought_medical_attention {
            self.contact = Contact::Reassessment;
            FailureAccess::Scheduled
        } else if draw < WITHOUT_CONTACT {
            FailureAccess::WithoutContact
        } else {
            FailureAccess::Deferred
        }
    }

    // A positive site test alone does not reveal secondary bacteraemia.
    pub(super) fn assess_blood_evidence(&mut self, primary: u8, flags: u8, draw: f64) {
        if self.bloodstream_involvement
            && !self.bloodstream_involvement_known
            && (primary == BLOOD || (flags & (SEVERE | SEPSIS) != 0 && draw < BLOOD_EVIDENCE))
        {
            self.bloodstream_involvement_known = true;
            self.review_due = true;
        }
    }

    pub(super) fn update_blood(&mut self, bacteria_idx: usize, primary: u8, level: f64, draw: f64) {
        if primary == BLOOD {
            return;
        }
        if self.bloodstream_involvement {
            if self.immune_controlled || level <= INFECTION_EPS || draw < BLOOD_RESOLUTION {
                self.bloodstream_involvement = false;
            }
        } else if !self.immune_controlled
            && level > f64::from(self.severe_symptom_threshold)
            && draw < SECONDARY_BLOOD
            // This catalogue entry represents diarrhoeal cholera. Keep its
            // sepsis assessment, without inferring bacteraemia from severity.
            && crate::simulation::population::BACTERIA_LIST[bacteria_idx] != "vibrio_cholerae"
        {
            self.bloodstream_involvement = true;
        }
    }

    pub(super) fn resolution_level(onset: f64) -> f64 {
        onset * RESOLUTION_FRACTION
    }

    // Clinical recovery under immune control is not a daily sepsis exposure.
    // A symptomatic episode, current blood involvement or continuing sepsis
    // still uses the ordinary clinical pathway.
    pub(super) fn quiet_control(&self, flags: u8) -> bool {
        self.immune_controlled && !self.bloodstream_involvement && flags & (SYMPTOMS | SEPSIS) == 0
    }

    pub(super) fn immune_probability(&self, usual: f64, elapsed: u16) -> f64 {
        if self.immune_controlled {
            return RESIDUAL_CLEARANCE;
        }
        if self.early_immune_control_propensity && usize::from(elapsed) < EARLY_WEIGHTS.len() {
            let weight = EARLY_WEIGHTS[usize::from(elapsed)];
            let extra = EARLY_CONTROL * f64::from(weight) / 7.0;
            usual + (1.0 - usual) * extra
        } else {
            usual
        }
    }

    // Return true only when this immune event actually retired the episode.
    // Never manufacture bacteria after drug clearance or raise a low burden.
    pub(super) fn immune_event(&mut self, next: &mut f64, resolution: f64) -> bool {
        if self.immune_controlled || *next <= resolution || resolution <= INFECTION_EPS {
            return true;
        }
        self.immune_controlled = true;
        *next = resolution;
        false
    }
}

// Output-only facts. None of these are inputs to a treatment or progression draw.
// An exposure means any current antibiotic during the episode, irrespective of indication.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Observation {
    pub(super) entry: super::pathways::Entry,
    pub(super) diagnosis: super::pathways::Diagnosis,
    pub(super) prescribed: bool,
    pub(super) inpatient: bool,
    pub(super) sepsis_counted: bool,
    pub(super) awaiting_first_spread: bool,
    pub(super) ever_severe: bool,
    pub(super) ever_septic: bool,
    pub(super) severe_at_onset: bool,
    pub(super) first_antibiotic_day: Option<u32>,
    pub(super) symptomatic_days: u16,
    pub(super) residual_days: u16,
    pub(super) antibiotic_days: u16,
    pub(super) antibiotic_days_after_resolution: u16,
    pub(super) recurrences: u16,
}

#[derive(Debug, Clone, Default)]
pub struct CourseSummary {
    // Mutually exclusive outcomes. Unresolved includes episodes carried to the next run.
    pub never_symptomatic_recovered: u64,
    pub nonsevere_recovered: u64,
    pub severe_recovered: u64,
    pub septic_recovered: u64,
    pub infection_associated_deaths: u64,
    pub competing_deaths: u64,
    pub unresolved: u64,
    // Subsets or totals for completed, non-death episodes.
    pub nonsevere_without_antibiotic: u64,
    pub nonsevere_without_prescription: u64,
    pub symptomatic_without_prescription: u64,
    pub symptomatic_without_exposure: u64,
    pub severe_at_onset: u64,
    pub sought_attention: u64,
    pub ever_symptomatic: u64,
    pub ever_residual: u64,
    pub ever_exposed: u64,
    pub symptomatic_days: u64,
    pub residual_days: u64,
    pub antibiotic_days: u64,
    pub antibiotic_days_after_resolution: u64,
    pub recurrences: u64,
    // Sepsis events can recur within an infection.
    pub sepsis_ended_recovery: u64,
    pub sepsis_ended_clearance: u64,
    pub sepsis_ended_death: u64,
}

impl Episode {
    pub(super) fn observe_day(&mut self, day: u32, level: f64, flags: u8, exposed: bool) {
        let residual = self.residual(level, flags);
        let h = &mut self.observed;
        if flags & SYMPTOMS != 0 {
            if h.symptomatic_days == 0 {
                h.severe_at_onset = flags & SEVERE != 0;
            }
            h.symptomatic_days = h.symptomatic_days.saturating_add(1);
        }
        h.ever_severe |= flags & SEVERE != 0;
        h.ever_septic |= flags & SEPSIS != 0;
        h.residual_days = h.residual_days.saturating_add(u16::from(residual));
        if exposed {
            h.first_antibiotic_day.get_or_insert(day);
            h.antibiotic_days = h.antibiotic_days.saturating_add(1);
            if residual {
                h.antibiotic_days_after_resolution =
                    h.antibiotic_days_after_resolution.saturating_add(1);
            }
        }
    }
}

impl CourseSummary {
    pub(super) fn recovered(&mut self, episode: &Episode, flags: u8) {
        let h = &episode.observed;
        let symptomatic = episode.most_recent_symptom_onset_day != NEVER;
        self.sepsis_ended_clearance += u64::from(flags & SEPSIS != 0);
        if h.ever_septic || flags & SEPSIS != 0 {
            self.septic_recovered += 1;
        } else if h.ever_severe {
            self.severe_recovered += 1;
        } else if symptomatic {
            self.nonsevere_recovered += 1;
            self.nonsevere_without_prescription += u64::from(!h.prescribed);
            self.nonsevere_without_antibiotic += u64::from(h.first_antibiotic_day.is_none());
        } else {
            self.never_symptomatic_recovered += 1;
        }
        self.severe_at_onset += u64::from(h.severe_at_onset);
        self.sought_attention += u64::from(episode.has_sought_medical_attention);
        self.symptomatic_without_prescription += u64::from(symptomatic && !h.prescribed);
        self.symptomatic_without_exposure +=
            u64::from(symptomatic && h.first_antibiotic_day.is_none());
        self.ever_symptomatic += u64::from(symptomatic);
        self.ever_residual += u64::from(h.residual_days > 0);
        self.ever_exposed += u64::from(h.first_antibiotic_day.is_some());
        self.symptomatic_days += u64::from(h.symptomatic_days);
        self.residual_days += u64::from(h.residual_days);
        self.antibiotic_days += u64::from(h.antibiotic_days);
        self.antibiotic_days_after_resolution += u64::from(h.antibiotic_days_after_resolution);
        self.recurrences += u64::from(h.recurrences);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn external_exposure_is_not_a_prescription_for_the_episode() {
        let mut summary = CourseSummary::default();
        let mut incidental = Episode::new(8, 7, 3.0);
        incidental.symptom_onset(11);
        incidental.observe_day(11, 1.0, SYMPTOMS, true);
        summary.recovered(&incidental, 0);
        assert_eq!(summary.nonsevere_without_antibiotic, 0);
        assert_eq!(summary.nonsevere_without_prescription, 1);
        assert_eq!(summary.symptomatic_without_prescription, 1);
        assert_eq!(summary.symptomatic_without_exposure, 0);
        let mut untreated = Episode::new(16, 7, 3.0);
        untreated.symptom_onset(12);
        untreated.observe_day(12, 1.0, SYMPTOMS, false);
        summary.recovered(&untreated, 0);
        assert_eq!(summary.nonsevere_without_antibiotic, 1);
        assert_eq!(summary.nonsevere_without_prescription, 2);
    }

    #[test]
    fn severity_is_fixed_per_episode_and_centred_on_the_existing_threshold() {
        let mut mean = 0.0;
        for id in 0..1000 {
            let e = Episode::new(id, 1, 3.0);
            assert_eq!(
                e.severe_symptom_threshold,
                Episode::new(id, 1, 3.0).severe_symptom_threshold
            );
            assert!((2.25..=3.75).contains(&e.severe_symptom_threshold));
            mean += f64::from(e.severe_symptom_threshold);
        }
        assert!((mean / 1000.0 - 3.0).abs() < 0.05);
    }

    #[test]
    fn early_control_peaks_earlier_without_changing_weekly_survival() {
        let mut e = Episode::new(1, 7, 3.0);
        e.early_immune_control_propensity = true;
        let old = (0..7)
            .map(|i| 1.0 - EARLY_CONTROL * f64::from(i + 1) / 7.0)
            .product::<f64>();
        let new = (0..7)
            .map(|i| 1.0 - e.immune_probability(0.0, i))
            .product::<f64>();
        assert!((old - new).abs() < 1e-12);
        assert_eq!(e.immune_probability(0.0, 3), EARLY_CONTROL);
        assert!(e.immune_probability(0.0, 6) < 0.08);
        assert_eq!(e.immune_probability(0.03, 7), 0.03);
        e.early_immune_control_propensity = false;
        assert_eq!(e.immune_probability(0.03, 3), 0.03);
    }

    #[test]
    fn immune_control_is_distinct_from_retirement_and_never_creates_burden() {
        let mut e = Episode::new(8, 7, 3.0);
        e.early_immune_control_propensity = true;
        assert!(e.immune_probability(0.01, 0) > 0.01);
        assert_eq!(e.immune_probability(0.01, 7), 0.01);
        let mut level = 1.5;
        assert!(!e.immune_event(&mut level, 0.25));
        assert!(e.immune_controlled);
        assert_eq!(level, 0.25);
        assert!(!e.residual(level, 0)); // never symptomatic
        e.symptom_onset(5);
        assert!(e.residual(level, 0));
        assert!(!e.residual(level, SEPSIS));
        assert!(!e.residual(0.0, 0));
        assert_eq!(
            e.immune_probability(0.02, 2),
            e.immune_probability(0.98, 30)
        );
        assert!(e.immune_event(&mut level, 0.25));
        for mut low in [0.0, 0.001, 0.1] {
            let before = low;
            assert!(Episode::new(4, 1, 3.0).immune_event(&mut low, 0.25));
            assert_eq!(low, before);
        }
    }

    #[test]
    fn medical_contact_history_is_not_an_automatic_daily_prescription_or_care() {
        let mut e = Episode::new(17, 1, 3.0);
        e.symptom_onset(0);
        e.assess_contact(1, SYMPTOMS, false, 0.99);
        assert!(!e.consulted());
        assert!(e.prescribing_opportunity(SYMPTOMS, 0.0));
        e.assess_contact(2, SYMPTOMS, false, 0.0);
        assert_eq!(e.contact, Contact::Consultation);
        assert!(e.prescribing_opportunity(SYMPTOMS, 0.99));
        e.assess_contact(3, SYMPTOMS, false, 0.0);
        assert!(e.has_sought_medical_attention);
        assert!(!e.consulted());
        assert!(!e.prescribing_opportunity(SYMPTOMS, 0.0));
        e.assess_contact(4, SYMPTOMS, false, 0.99);
        assert_eq!(e.contact, Contact::Reassessment);
        e.assess_contact(5, 0, false, 0.0);
        assert!(!e.consulted());
        e.symptom_onset(8);
        assert_eq!(e.symptomatic_days(9, SYMPTOMS), Some(1));
        e.assess_contact(9, SYMPTOMS, false, 0.99);
        assert_eq!(e.contact, Contact::Reassessment);
    }

    #[test]
    fn secondary_blood_involvement_and_clinical_evidence_have_separate_lifetimes() {
        let mut e = Episode::new(7, 1, 3.0);
        e.update_blood(0, 1, 4.0, 0.0);
        assert!(e.bloodstream_involvement && !e.bloodstream_involvement_known);
        e.assess_blood_evidence(1, SYMPTOMS, 0.0);
        assert!(!e.bloodstream_involvement_known);
        e.assess_blood_evidence(1, SYMPTOMS | SEVERE, 0.0);
        e.update_blood(0, 1, 2.0, 0.0);
        assert!(!e.bloodstream_involvement && e.bloodstream_involvement_known);
        let mut primary = Episode::new(8, BLOOD, 3.0);
        primary.update_blood(0, BLOOD, 0.2, 0.0);
        assert!(primary.bloodstream_involvement);
        assert!(!primary.bloodstream_involvement_known);
    }
    #[test]
    fn cholera_is_not_assigned_generic_secondary_bacteraemia() {
        let cholera = crate::simulation::population::BACTERIA_LIST
            .iter()
            .position(|&name| name == "vibrio_cholerae")
            .unwrap();
        let mut gi = Episode::new(10, 7, 3.0);
        gi.update_blood(cholera, 7, 5.0, 0.0);
        assert!(!gi.bloodstream_involvement);
        gi.immune_controlled = true;
        gi.update_blood(0, 7, 5.0, 0.0);
        assert!(!gi.bloodstream_involvement);
        gi.immune_controlled = false;
        gi.update_blood(0, 7, 5.0, SECONDARY_BLOOD);
        assert!(!gi.bloodstream_involvement);
        gi.update_blood(0, 7, 5.0, 0.0);
        assert!(gi.bloodstream_involvement);
    }
}
