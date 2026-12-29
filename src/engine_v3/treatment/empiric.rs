//! Clinical presentation frequencies for empirical prescribing. Each worker
//! records first symptom onsets locally. The regular profile exchange closes
//! the year before anyone consults the new weights. No CSV output is needed.
use super::ActiveSyndromeSet;
use crate::engine_v3::daily_summary::V1_OUTPUT_SYNDROME_COUNT as SITES;
use crate::engine_v3::profile_reservoir::PROFILE_RESERVOIR_REGION_COUNT as REGIONS;
use crate::simulation::population::BACTERIA_COUNT;
use std::sync::{Arc, Mutex};

// A provisional minimum for a frequency distribution, independent of the
// regional prevalence thresholds used to score each antibiotic.
pub(super) const MIN_PRESENTATIONS: u64 = 30;
pub(crate) const PERIOD: u64 = 365;

type Row = [u64; BACTERIA_COUNT];

fn context(region: usize, hospital: bool) -> usize {
    region * 2 + usize::from(hospital)
}

#[derive(Debug)]
pub(crate) struct Counts(Vec<Row>);

impl Default for Counts {
    fn default() -> Self {
        Self(vec![[0; BACTERIA_COUNT]; REGIONS * 2 * SITES])
    }
}

impl Counts {
    #[inline]
    pub(crate) fn record(&mut self, region: usize, hospital: bool, site: u8, bacterium: usize) {
        debug_assert!((1..=SITES).contains(&usize::from(site)));
        self.0[context(region, hospital) * SITES + usize::from(site) - 1][bacterium] += 1;
    }

    fn snapshot(&self) -> Vec<Causes> {
        let mut same_setting = [[0; BACTERIA_COUNT]; 2 * SITES];
        let mut all = [[0; BACTERIA_COUNT]; SITES];
        for (i, row) in self.0.iter().enumerate() {
            for (b, n) in row.iter().enumerate() {
                same_setting[i % (2 * SITES)][b] += n;
                all[i % SITES][b] += n;
            }
        }
        self.0
            .chunks_exact(SITES)
            .enumerate()
            .map(|(ctx, rows)| {
                let mut causes = Causes::default();
                for (site, local) in rows.iter().enumerate() {
                    let pooled = &same_setting[ctx % 2 * SITES + site];
                    for row in [local, pooled, &all[site]] {
                        let total = row.iter().sum::<u64>();
                        if total >= MIN_PRESENTATIONS {
                            causes.0[site] = row
                                .iter()
                                .enumerate()
                                .filter(|(_, n)| **n > 0)
                                .map(|(b, n)| (b, *n as f64 / total as f64))
                                .collect();
                            break;
                        }
                    }
                }
                causes
            })
            .collect()
    }
}

#[derive(Debug, Default)]
pub(crate) struct Causes([Vec<(usize, f64)>; SITES]);

impl Causes {
    /// Each visible site has its own denominator. Keep the strongest site
    /// signal so an uncommon concurrent syndrome is not lost in a common one.
    #[inline]
    pub(super) fn pressure(
        &self,
        sites: ActiveSyndromeSet,
        sepsis: bool,
        plausible: u64,
        drug: usize,
        prevalence: &mut impl FnMut(usize, usize) -> f64,
    ) -> f64 {
        let mut mask = sites.mask();
        if mask == 0 && sepsis {
            mask = 1 << (4 - 1);
        }
        let mut maximum = 0.0f64;
        while mask != 0 {
            let site = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            let mut weighted = 0.0;
            for &(b, weight) in &self.0[site] {
                if plausible & (1u64 << b) != 0 {
                    weighted += weight * prevalence(b, drug);
                }
            }
            maximum = maximum.max(weighted);
        }
        maximum
    }
}

#[derive(Debug, Default)]
struct Year {
    counts: Counts,
    published: Option<Arc<Vec<Causes>>>,
}

/// All shards submit their counts before the year-end publication barrier.
/// Each then takes an Arc after commit, before the next drug choice.
/// No locks, allocations or shared increments during individual decisions.
#[derive(Debug, Default)]
pub(crate) struct Exchange(Mutex<Year>);

impl Exchange {
    pub(crate) fn submit(&self, counts: &mut Counts) {
        let mut year = self.0.lock().expect("empirical surveillance year");
        year.published = None;
        for (slot, batch) in year.counts.0.iter_mut().zip(&mut counts.0) {
            for (n, source) in slot.iter_mut().zip(batch) {
                *n += std::mem::take(source);
            }
        }
    }

    fn published(&self) -> Arc<Vec<Causes>> {
        let mut year = self.0.lock().expect("empirical surveillance year");
        if let Some(mix) = &year.published {
            return Arc::clone(mix);
        }
        let mix = Arc::new(year.counts.snapshot());
        year.counts.0.fill([0; BACTERIA_COUNT]);
        year.published = Some(Arc::clone(&mix));
        mix
    }
}

#[derive(Debug, Default)]
pub(crate) struct Surveillance {
    pub(crate) counts: Counts,
    prior: Arc<Vec<Causes>>,
}

impl Surveillance {
    pub(crate) fn refresh(&mut self, exchange: &Exchange) {
        self.prior = exchange.published();
    }

    pub(crate) fn causes(&self, region: usize, hospital: bool) -> &Causes {
        static EMPTY: std::sync::OnceLock<Causes> = std::sync::OnceLock::new();
        self.prior
            .get(context(region, hospital))
            .unwrap_or_else(|| EMPTY.get_or_init(Causes::default))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(c: &mut Counts, n: usize, region: usize, hospital: bool, site: u8, b: usize) {
        for _ in 0..n {
            c.record(region, hospital, site, b);
        }
    }

    #[test]
    fn previous_year_is_pooled_once_across_shards_and_expires() {
        let mut a = Surveillance::default();
        let mut b = Surveillance::default();
        let exchange = Exchange::default();
        record(&mut a.counts, 20, 0, false, 1, 5);
        record(&mut b.counts, 10, 0, false, 1, 6);
        exchange.submit(&mut b.counts);
        exchange.submit(&mut a.counts);
        let uti = ActiveSyndromeSet::numeric(1);
        let signal = |s: &Surveillance| {
            s.causes(0, false)
                .pressure(uti, false, u64::MAX, 0, &mut |b, _| {
                    if b == 6 {
                        1.0
                    } else {
                        0.0
                    }
                })
        };
        assert_eq!(signal(&a), 0.0);
        a.refresh(&exchange);
        b.refresh(&exchange);
        assert!(Arc::ptr_eq(&a.prior, &b.prior));
        assert_eq!(signal(&a), 1.0 / 3.0);
        record(&mut b.counts, 29, 0, false, 1, 6);
        exchange.submit(&mut a.counts);
        exchange.submit(&mut b.counts);
        assert_eq!(signal(&a), 1.0 / 3.0);
        b.refresh(&exchange);
        a.refresh(&exchange);
        assert_eq!(signal(&b), 0.0);
        assert_eq!(signal(&a), 0.0);
    }

    #[test]
    fn local_then_same_setting_then_all_settings_within_one_syndrome() {
        let mut c = Counts::default();
        record(&mut c, 30, 0, false, 1, 5);
        record(&mut c, 10, 1, false, 1, 6);
        record(&mut c, 40, 1, true, 1, 6);
        record(&mut c, 10, 1, true, 3, 5);
        record(&mut c, 30, 1, false, 3, 6);
        record(&mut c, 30, 1, true, 4, 6);
        let snapshot = c.snapshot();
        let signal = |region, hospital, sites, sepsis| {
            snapshot[context(region, hospital)].pressure(
                ActiveSyndromeSet::numeric(sites),
                sepsis,
                u64::MAX,
                3,
                &mut |b, drug| {
                    assert_eq!(drug, 3);
                    if b == 6 {
                        1.0
                    } else {
                        0.0
                    }
                },
            )
        };
        assert_eq!(signal(0, false, 1, false), 0.0);
        assert_eq!(signal(1, false, 1, false), 0.25);
        assert_eq!(signal(1, true, 1, false), 1.0);
        assert_eq!(signal(1, true, 4, false), 0.75);
        assert_eq!(signal(1, true, 1 | 4, false), 1.0);
        assert_eq!(signal(1, true, 0, true), 1.0);
        assert_eq!(signal(1, true, 0, false), 0.0);
        assert_eq!(signal(1, true, 2, false), 0.0);
    }
}
