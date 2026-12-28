//! Stage 4B(i). One acquisition, one owner, and one resistance profile for
//! persistent genital infection. The parameters below are working assumptions
//! for checking prescribing behaviour, not estimates of clinical efficacy.
use super::rng::splitmix64;
use crate::simulation::population::{BACTERIA_LIST, DRUG_SHORT_NAMES};

#[cfg(test)]
pub(crate) const NAMES: [&str; 4] = [
    "chlamydia_trachomatis",
    "neisseria_gonorrhoeae",
    "mycoplasma_genitalium",
    "treponema_pallidum",
];
pub(crate) const CHLAMYDIA: usize = 0;
pub(crate) const GONORRHOEA: usize = 1;
pub(crate) const MGEN: usize = 2;
pub(crate) const SYPHILIS: usize = 3;
pub(crate) const MGEN_AGE: [f64; 6] = [0., 0., 0., 0., -0.8, -2.2];
pub(crate) const MIN_AGE: u32 = 15 * 365;
pub(crate) const GENITAL: u8 = 8;
const PRESENTATION: [[f64; 2]; 4] = [[0.25, 0.40], [0.40, 0.85], [0.20, 0.35], [0.50, 0.50]];
const MEAN_DAYS: [f64; 4] = [365., 90., 150., 1095.];
// Probability that individual susceptibility information is accessible
// at all. Repeated consultations cannot resample this gate.
const AST_ACCESS: [f64; 4] = [0., 0.20, 0.10, 0.];
const DISSEMINATION: f64 = 0.005;
pub(crate) const PRESENTATION_WINDOW: u16 = 21;
pub(crate) const DEPOT_DAYS: u32 = 14;
pub(crate) const DEPOT_DAILY_DECAY: f64 = 0.8;

pub(crate) fn identify(id: &mut super::compiled_identity::CanonicalComponentBuilder) {
    id.u32("sti.rules", 1);
    id.f64_slice("sti.mgen_age", &MGEN_AGE);
    id.u32("sti.min_age", MIN_AGE);
    id.f64_slice("sti.presentation", PRESENTATION.as_flattened());
    id.f64_slice("sti.mean_days", &MEAN_DAYS);
    id.f64_slice("sti.ast_access", &AST_ACCESS);
    id.f64("sti.dissemination", DISSEMINATION);
    id.u32("sti.presentation_window", PRESENTATION_WINDOW.into());
    id.u32("sti.depot_days", DEPOT_DAYS);
    id.f64("sti.depot_decay", DEPOT_DAILY_DECAY);
}

#[inline]
pub(crate) fn kind(b: usize) -> Option<usize> {
    match BACTERIA_LIST[b] {
        "chlamydia_trachomatis" => Some(CHLAMYDIA),
        "neisseria_gonorrhoeae" => Some(GONORRHOEA),
        "mycoplasma_genitalium" => Some(MGEN),
        "treponema_pallidum" => Some(SYPHILIS),
        _ => None,
    }
}

#[inline]
fn flag(stream: u64, domain: u64, p: f64) -> bool {
    ((splitmix64(stream ^ domain) >> 11) as f64) < p * ((1u64 << 53) as f64)
}

pub(crate) fn may_present(k: usize, male: bool, stream: u64) -> bool {
    flag(
        stream,
        0x2B8A_AFD9_DABB_5A1D,
        PRESENTATION[k][usize::from(male)],
    )
}
pub(crate) fn ast_access(k: usize, stream: u64) -> bool {
    flag(stream, 0xA2DE_2DBC_9415_B8E3, AST_ACCESS[k])
}
pub(crate) fn clearance(k: usize) -> f64 {
    1.0 / MEAN_DAYS[k]
}

pub(crate) fn disseminates(k: usize, stream: u64) -> bool {
    k == GONORRHOEA && flag(stream, 0x1CC6_57F6_FD1A_C433, DISSEMINATION)
}

// Planned duration is an exception for recognisable presentations. The
// empirical branch sees only syndrome and drug, never the hidden species.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Plan {
    pub days: u32,
    pub depot: bool,
}

pub(crate) fn plan(
    drug: usize,
    identified: u64,
    uncomplicated_genital: bool,
    day: u64,
) -> Option<Plan> {
    if !uncomplicated_genital {
        return None;
    }
    let known = if identified.count_ones() == 1 {
        Some(kind(identified.trailing_zeros() as usize)?)
    } else if identified == 0 {
        None
    } else {
        return None;
    };
    let year = 1930 + day / 365;
    match (DRUG_SHORT_NAMES[drug], known) {
        ("ceftriaxone", None | Some(GONORRHOEA)) if year >= 1985 => Some(Plan {
            days: 1,
            depot: false,
        }),
        ("doxycycline", Some(CHLAMYDIA)) => Some(Plan {
            days: 7,
            depot: false,
        }),
        ("azithromycin", Some(CHLAMYDIA)) if year >= 1990 => Some(Plan {
            days: 1,
            depot: false,
        }),
        ("penicillin_g", Some(SYPHILIS)) if year >= 1955 => Some(Plan {
            days: 1,
            depot: true,
        }),
        _ => None,
    }
}

// Each worker accumulates only the fixed 2022-25 window. Completed-run
// output uses four vectors (one per organism), never a person-day log.
pub(crate) const FIRST: u64 = (2022 - 1930) * 365;
pub(crate) const END: u64 = (2026 - 1930) * 365;
pub(crate) const DRUGS: usize = DRUG_SHORT_NAMES.len();
// Window totals, in the order used by the reporting reader. 0-11 are
// cohort counts and clinical outcomes, 12-15 the annual prevalence samples,
// 16-19 cause of death, 20-21 clearances and exposure time, 22-28 duration
// bins and censoring, 29-32 single doses, young/septic deaths and admissions.
pub(crate) const STARTS: usize = 33;
pub(crate) const DAYS: usize = STARTS + DRUGS;
pub(crate) const INCIDENTAL: usize = DAYS + DRUGS;
pub(crate) const WIDTH: usize = INCIDENTAL + DRUGS;
pub(crate) const COLUMNS: [&str; 4] = [
    "sti_window_chlamydia_trachomatis",
    "sti_window_neisseria_gonorrhoeae",
    "sti_window_mycoplasma_genitalium",
    "sti_window_treponema_pallidum",
];
#[derive(Debug, Clone)]
pub(crate) struct Summary(pub [[u64; WIDTH]; 4]);
impl Default for Summary {
    fn default() -> Self {
        Self([[0; WIDTH]; 4])
    }
}
impl Summary {
    pub fn merge(&mut self, other: &Self) {
        for (a, b) in self.0.iter_mut().flatten().zip(other.0.iter().flatten()) {
            *a += *b;
        }
    }
}
#[inline]
pub(crate) fn in_window(day: u64) -> bool {
    (FIRST..END).contains(&day)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn drug(name: &str) -> usize {
        DRUG_SHORT_NAMES.iter().position(|&x| x == name).unwrap()
    }
    fn organism(k: usize) -> u64 {
        1u64 << BACTERIA_LIST.iter().position(|&x| x == NAMES[k]).unwrap()
    }

    #[test]
    fn sti_episode_decisions_have_independent_fixed_draws() {
        let mut female = 0;
        let mut male = 0;
        let mut access = 0;
        let mut dissemination = 0;
        for stream in 0..10000 {
            female += usize::from(may_present(GONORRHOEA, false, stream));
            male += usize::from(may_present(GONORRHOEA, true, stream));
            assert!(!ast_access(SYPHILIS, stream) && !ast_access(CHLAMYDIA, stream));
            access += usize::from(ast_access(MGEN, stream));
            assert!(!disseminates(MGEN, stream));
            dissemination += usize::from(disseminates(GONORRHOEA, stream));
        }
        assert!((3600..4400).contains(&female));
        assert!((8100..8900).contains(&male));
        assert!((800..1200).contains(&access));
        assert!((20..90).contains(&dissemination));
    }

    #[test]
    fn sti_plans_use_only_observed_presentation_and_identity() {
        let c = drug("ceftriaxone");
        assert_eq!(plan(c, 0, true, FIRST).unwrap().days, 1);
        assert_eq!(plan(c, organism(GONORRHOEA), true, FIRST).unwrap().days, 1);
        assert!(plan(c, organism(GONORRHOEA), false, FIRST).is_none());
        assert!(plan(c, 0, false, FIRST).is_none());
        assert!(plan(c, organism(MGEN), true, FIRST).is_none());
        assert!(plan(drug("penicillin_g"), 0, true, FIRST).is_none());
        assert!(
            plan(drug("penicillin_g"), organism(SYPHILIS), true, FIRST)
                .unwrap()
                .depot
        );
        assert!(plan(
            drug("doxycycline"),
            organism(CHLAMYDIA) | organism(MGEN),
            true,
            FIRST
        )
        .is_none());
        assert_eq!(
            plan(drug("doxycycline"), organism(CHLAMYDIA), true, FIRST)
                .unwrap()
                .days,
            7
        );
    }
}
