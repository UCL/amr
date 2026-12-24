//! Reporting only. Classify accepted acquisition episodes once and look up
//! their owners' death dates after 30 complete subsequent mortality checks.
//! The endpoint stays observable through recovery, treatment and reinfection.

use super::genotype::current_v1_bounded_resistance;
use crate::simulation::population::{BACTERIA_LIST, DRUG_SHORT_NAMES, INFECTION_EPS};

pub(crate) const FOLLOW_UP: u64 = 30;
pub(crate) const START: u64 = (2022 - 1930) * 365;
pub(crate) const END: u64 = (2026 - 1930) * 365; // exclusive

// WHO BPPL 2024, Table A2.1, in band order. The representative drug is
// an analysis proxy. This list is independent of the treatment/AST marker.
pub(crate) const GROUPS: [(&str, &str); 23] = [
    ("invasive_non_typhoidal_salmonella_spp", "ciprofloxacin"),
    ("neisseria_gonorrhoeae", "ciprofloxacin"),
    ("neisseria_gonorrhoeae", "ceftriaxone"),
    ("streptococcus_pyogenes", "erythromycin"),
    ("shigella_spp", "ciprofloxacin"),
    ("morganella_spp", "ceftriaxone"),
    ("streptococcus_agalactiae", "penicillin_g"),
    ("escherichia_coli", "ceftriaxone"),
    ("salmonella_enterica_serovar_typhi", "ciprofloxacin"),
    ("enterobacter_spp", "ceftriaxone"),
    ("citrobacter_spp", "ceftriaxone"),
    ("proteus_spp", "ceftriaxone"),
    ("serratia_spp", "ceftriaxone"),
    ("streptococcus_pneumoniae", "erythromycin"),
    ("haemophilus_influenzae", "ampicillin"),
    ("escherichia_coli", "meropenem"),
    ("klebsiella_pneumoniae", "ceftriaxone"),
    ("enterococcus_faecium", "vancomycin"),
    ("staphylococcus_aureus", "flucloxacillin"),
    ("klebsiella_pneumoniae", "meropenem"),
    ("acinetobacter_baumannii", "meropenem"),
    ("pseudomonas_aeruginosa", "meropenem"),
    ("enterobacter_spp", "meropenem"),
];
pub(crate) const CELLS: usize = GROUPS.len() * 4;
const UNUSED: u8 = u8::MAX;
const _: () = assert!(CELLS < UNUSED as usize);

#[derive(Clone, Copy)]
struct Marker {
    drug: usize,
    base: u8,
}

// One entry per episode even if the organism belongs to two WHO rows.
// Each offset selects the cases/deaths pair for the status at acquisition.
struct Episode {
    person: u32,
    offsets: [u8; 2],
}

#[derive(Default)]
struct Bucket {
    due: u64,
    episodes: Vec<Episode>,
}

pub(crate) struct CaseFatality {
    markers: Vec<Vec<Marker>>,
    queue: [Bucket; FOLLOW_UP as usize],
}

impl CaseFatality {
    pub(crate) fn new() -> Self {
        let mut markers: Vec<Vec<Marker>> = (0..BACTERIA_LIST.len()).map(|_| Vec::new()).collect();
        for (group, &(organism, drug)) in GROUPS.iter().enumerate() {
            let drug = DRUG_SHORT_NAMES
                .iter()
                .position(|&name| name == drug)
                .expect("case fatality marker missing from drug list");
            let mut found = false;
            for (i, &name) in BACTERIA_LIST.iter().enumerate() {
                // Both separate model categories belong to the WHO genus.
                if name.trim_end_matches('.').replace('-', "_") == organism
                    || (organism == "enterobacter_spp" && name == "enterobacter_cloacae")
                {
                    assert!(markers[i].len() < 2);
                    markers[i].push(Marker {
                        drug,
                        base: (4 * group) as u8,
                    });
                    found = true;
                }
            }
            assert!(found, "missing case fatality organism {organism}");
        }
        Self {
            markers,
            queue: std::array::from_fn(|_| Bucket::default()),
        }
    }

    #[inline]
    pub(crate) fn observe<'a>(
        &mut self,
        day: u64,
        person: u32,
        bacteria: usize,
        profile: impl FnOnce() -> &'a [f64],
    ) {
        if !(START..END - FOLLOW_UP).contains(&day) || self.markers[bacteria].is_empty() {
            return;
        }
        let profile = profile();
        let mut offsets = [UNUSED; 2];
        for (offset, marker) in offsets.iter_mut().zip(&self.markers[bacteria]) {
            let resistant = current_v1_bounded_resistance(profile[marker.drug]) > INFECTION_EPS;
            *offset = marker.base + if resistant { 0 } else { 2 };
        }
        let due = day + FOLLOW_UP;
        let bucket = &mut self.queue[(due % FOLLOW_UP) as usize];
        if bucket.due != due {
            // A diagnostic run can skip observation days. Never move the
            // old cohort to a later follow-up if its due day was skipped.
            bucket.episodes.clear();
            bucket.due = due;
        }
        bucket.episodes.push(Episode { person, offsets });
    }

    // Called after today's mortality and before today's new acquisitions.
    // Both counts go on the follow-up row, so partial follow-up can never
    // contribute survivors to the denominator.
    pub(crate) fn finish_due(&mut self, day: u64, deaths: &[u32], counts: &mut [u64]) {
        let bucket = &mut self.queue[(day % FOLLOW_UP) as usize];
        if bucket.due != day {
            return;
        }
        for episode in bucket.episodes.drain(..) {
            let death = u64::from(deaths[episode.person as usize]);
            let died = death > day - FOLLOW_UP && death <= day;
            for offset in episode.offsets {
                if offset == UNUSED {
                    break;
                }
                let i = usize::from(offset);
                counts[i] += 1;
                counts[i + 1] += u64::from(died);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn organism(name: &str) -> usize {
        BACTERIA_LIST.iter().position(|&b| b == name).unwrap()
    }

    #[test]
    fn classifies_both_groups_at_entry_and_retains_each_episode() {
        let mut observer = CaseFatality::new();
        let mut profile = vec![0.0; DRUG_SHORT_NAMES.len()];
        let ecoli = organism("escherichia_coli");
        profile[DRUG_SHORT_NAMES
            .iter()
            .position(|&d| d == "ceftriaxone")
            .unwrap()] = 0.5;
        observer.observe(START, 0, ecoli, || &profile);
        profile.fill(0.0);
        observer.observe(START + 2, 0, ecoli, || &profile);
        observer.observe(START, 1, ecoli, || &profile);
        let death = [(START + 30) as u32, u32::MAX];
        let mut counts = [0; CELLS];
        observer.finish_due(START + 29, &death, &mut counts);
        assert_eq!(counts, [0; CELLS]);
        observer.finish_due(START + 30, &death, &mut counts);
        assert_eq!(counts[28..32], [1, 1, 1, 0]); // ceftriaxone
        assert_eq!(counts[60..64], [0, 0, 2, 1]); // meropenem
        observer.finish_due(START + 32, &death, &mut counts);
        assert_eq!(counts[28..32], [1, 1, 2, 1]);
        assert_eq!(counts[60..64], [0, 0, 3, 2]);
        assert_eq!(counts.iter().sum::<u64>(), 10);
    }

    #[test]
    fn complete_follow_up_only_and_no_work_for_unrelated_cases() {
        let mut observer = CaseFatality::new();
        let aureus = organism("staphylococcus_aureus");
        observer.observe(START - 1, 0, aureus, || panic!());
        observer.observe(END - 30, 0, aureus, || panic!());
        observer.observe(START, 0, organism("helicobacter_pylori"), || panic!());
        let profile = vec![1.0; DRUG_SHORT_NAMES.len()];
        for person in 0..3 {
            observer.observe(END - 31, person, aureus, || &profile);
        }
        let mut counts = [0; CELLS];
        let deaths = [(END - 30) as u32, END as u32, u32::MAX];
        observer.finish_due(END - 1, &deaths, &mut counts);
        observer.finish_due(END - 1, &deaths, &mut counts);
        assert_eq!(counts[72..76], [3, 1, 0, 0]);
        assert_eq!(counts.iter().sum::<u64>(), 4);
    }

    #[test]
    fn skipped_observation_never_extends_an_earlier_cohort() {
        let mut observer = CaseFatality::new();
        let profile = vec![0.0; DRUG_SHORT_NAMES.len()];
        let aureus = organism("staphylococcus_aureus");
        observer.observe(START, 0, aureus, || &profile);
        observer.observe(START + 60, 1, aureus, || &profile);
        let mut counts = [0; CELLS];
        observer.finish_due(START + 90, &[(START + 70) as u32, u32::MAX], &mut counts);
        assert_eq!(counts[72..76], [0, 0, 1, 0]);
    }

    #[test]
    fn each_group_counts_its_organisms_and_ring_can_be_reused() {
        let mut observer = CaseFatality::new();
        for cycle in 0..2 {
            let day = START + cycle * FOLLOW_UP;
            let profile = vec![cycle as f64; DRUG_SHORT_NAMES.len()];
            for b in 0..BACTERIA_LIST.len() {
                observer.observe(day, 0, b, || &profile);
            }
            let mut counts = [0; CELLS];
            observer.finish_due(day + FOLLOW_UP, &[u32::MAX], &mut counts);
            for ((name, _), row) in GROUPS.iter().zip(counts.chunks_exact(4)) {
                let n = if *name == "enterobacter_spp" { 2 } else { 1 };
                assert_eq!(
                    row,
                    if cycle == 0 {
                        [0, 0, n, 0]
                    } else {
                        [n, 0, 0, 0]
                    }
                );
            }
        }
    }
}
