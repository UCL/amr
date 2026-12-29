//! Calibration cohort. Site 4 indicates primary systemic disease. For each
//! other site the second count is the subset first spreading by window end.
use super::course::{Episode, BLOOD};
use crate::engine_v3::daily_summary::V1_OUTPUT_SYNDROME_COUNT as SITES;
use crate::simulation::population::BACTERIA_COUNT;

#[cfg(test)]
pub(crate) const COLUMN: &str = "bloodstream_window";
const WIDTH: usize = BACTERIA_COUNT * SITES * 2;

#[derive(Debug, Clone)]
pub(crate) struct Summary(pub(crate) [u64; WIDTH]);

impl Default for Summary {
    fn default() -> Self {
        Self([0; WIDTH])
    }
}

impl Summary {
    pub(crate) fn merge(&mut self, worker: &Self) {
        for (total, count) in self.0.iter_mut().zip(&worker.0) {
            *total += count;
        }
    }

    // Adjacent cells per organism and primary site, in catalogue order.
    fn offset(bacterium: usize, site: u8) -> usize {
        debug_assert!((1..=SITES).contains(&usize::from(site)));
        2 * (bacterium * SITES + usize::from(site) - 1)
    }

    pub(super) fn acquire(&mut self, bacterium: usize, site: u8, episode: &mut Episode) {
        let i = Self::offset(bacterium, site);
        self.0[i] += 1;
        if site == BLOOD {
            self.0[i + 1] += 1;
        } else {
            episode.observed.awaiting_first_spread = true;
        }
    }

    pub(super) fn observe(&mut self, bacterium: usize, site: u8, episode: &mut Episode) {
        if episode.observed.awaiting_first_spread && episode.bloodstream_involvement {
            debug_assert_ne!(site, BLOOD);
            self.0[Self::offset(bacterium, site) + 1] += 1;
            episode.observed.awaiting_first_spread = false;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn direct_and_secondary_use_the_original_site_once_per_acquisition() {
        let mut counts = Summary::default();
        let mut primary = Episode::new(1, BLOOD, 3.0);
        counts.acquire(0, BLOOD, &mut primary);
        counts.observe(0, BLOOD, &mut primary);
        assert_eq!(counts.0[6..8], [1, 1]);
        let mut urinary = Episode::new(2, 1, 3.0);
        // Pre-window episode, then a new, eligible acquisition at the same site.
        urinary.bloodstream_involvement = true;
        counts.observe(1, 1, &mut urinary);
        assert_eq!(counts.0[20..22], [0, 0]);
        let mut urinary = Episode::new(3, 1, 3.0);
        counts.acquire(1, 1, &mut urinary);
        counts.observe(1, 1, &mut urinary);
        assert_eq!(counts.0[20..22], [1, 0]);
        for involved in [true, true, false, true] {
            urinary.bloodstream_involvement = involved;
            counts.observe(1, 1, &mut urinary);
        }
        assert!(!urinary.bloodstream_involvement_known);
        assert_eq!(counts.0[20..22], [1, 1]);
        let mut next = Episode::new(4, 1, 3.0);
        counts.acquire(1, 1, &mut next);
        next.bloodstream_involvement = true;
        counts.observe(1, 1, &mut next);
        assert_eq!(counts.0[20..22], [2, 2]);
        assert_eq!(counts.0.iter().sum::<u64>(), 6);
    }
}
