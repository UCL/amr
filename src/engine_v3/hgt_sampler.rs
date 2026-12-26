use std::collections::BTreeSet;

const DRAW_BITS: usize = 53;
const DRAW_UNITS: u64 = 1u64 << DRAW_BITS;
const DRAW_SCALE: f64 = 1.0 / (((1u64 << DRAW_BITS) + 1) as f64);
const LOG_MANTISSA_BITS: usize = 52;
const LOG_SEGMENT_BITS: usize = 6;
const LOG_SEGMENT_COUNT: usize = 1 << LOG_SEGMENT_BITS;
const LOG_RATIO_BOUND: f64 = 1.0 / (2.0 * LOG_SEGMENT_COUNT as f64 + 1.0);
const LOG_RATIO_BOUND_SQUARED: f64 = LOG_RATIO_BOUND * LOG_RATIO_BOUND;
const PIECEWISE_LOG_ERROR_BOUND: f64 =
    LOG_RATIO_BOUND_SQUARED * LOG_RATIO_BOUND_SQUARED / (4.0 * (1.0 - LOG_RATIO_BOUND)) + 1.0e-12;
const SCALED_LOG_ROUNDING_BOUND: f64 = 1.0e-9;

pub(crate) const NO_HGT_GEOMETRIC_TABLE: u16 = u16::MAX;

#[derive(Debug, Clone, Copy)]
struct LogSegment {
    center: f64,
    inverse_center: f64,
    log_center: f64,
}

#[derive(Debug, Clone)]
struct HgtGeometricTable {
    probability_bits: u64,
    inverse_log_failure: f64,
    piecewise_index_error: f64,
    thresholds: Box<[u64]>,
    log_segments: &'static [LogSegment; LOG_SEGMENT_COUNT],
}

/// Exact inverse-CDF lookup for the finite geometric draws used by HGT.
///
/// HGT only needs to distinguish gaps inside one worker partition. Values at
/// or beyond `maximum_failures` all mean "no candidate in this frontier", so
/// each table is finite. The final threshold gives the overwhelmingly common
/// no-candidate result with one cache-resident comparison; uncommon candidates
/// use an exact binary search over the compact threshold table.
#[derive(Debug, Clone, Default)]
pub(crate) struct HgtGeometricSampler {
    maximum_failures: usize,
    tables: Vec<HgtGeometricTable>,
    approximate_index: bool,
    piecewise_log: bool,
}

impl HgtGeometricSampler {
    pub(crate) fn compile<I>(probabilities: I, maximum_failures: usize) -> Self
    where
        I: IntoIterator<Item = f64>,
    {
        let unique: BTreeSet<u64> = probabilities
            .into_iter()
            .filter(|&probability| probability > 0.0 && probability < 1.0)
            .map(f64::to_bits)
            .collect();
        assert!(
            unique.len() < NO_HGT_GEOMETRIC_TABLE as usize,
            "v3 HGT geometric table ID overflow"
        );
        let tables = unique
            .into_iter()
            .map(|probability_bits| {
                HgtGeometricTable::new(f64::from_bits(probability_bits), maximum_failures)
            })
            .collect();
        Self {
            maximum_failures,
            tables,
            approximate_index: std::env::var("AMR_V3_HGT_APPROXIMATE_INDEX")
                .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
                .unwrap_or(true),
            piecewise_log: std::env::var("AMR_V3_HGT_PIECEWISE_LOG")
                .map(|value| {
                    !matches!(
                        value.as_str(),
                        "" | "0" | "false" | "FALSE" | "no" | "NO" | "off" | "OFF"
                    )
                })
                .unwrap_or(true),
        }
    }

    #[inline]
    pub(crate) fn table_id(&self, probability: f64) -> u16 {
        if probability >= 1.0 {
            return NO_HGT_GEOMETRIC_TABLE;
        }
        assert!(probability > 0.0, "zero-probability HGT path has no table");
        let bits = probability.to_bits();
        self.tables
            .binary_search_by_key(&bits, |table| table.probability_bits)
            .expect("v3 HGT geometric probability was not compiled")
            .try_into()
            .expect("v3 HGT geometric table ID overflow")
    }

    #[inline(always)]
    #[cfg(test)]
    pub(crate) fn failures(&self, table_id: u16, probability: f64, draw: u64) -> usize {
        self.failures_bounded(table_id, probability, draw, self.maximum_failures)
    }

    #[inline(always)]
    pub(crate) fn failures_bounded(
        &self,
        table_id: u16,
        probability: f64,
        draw: u64,
        maximum_failures: usize,
    ) -> usize {
        if probability >= 1.0 {
            return 0;
        }
        debug_assert_ne!(table_id, NO_HGT_GEOMETRIC_TABLE);
        debug_assert!(maximum_failures <= self.maximum_failures);
        let table = &self.tables[table_id as usize];
        debug_assert_eq!(table.probability_bits, probability.to_bits());
        self.table_gap(table_id, draw, maximum_failures)
    }

    /// The compiled dispatch already encodes the zero and certain cases.
    /// Keep both routes on the identical bounded inverse-CDF implementation.
    #[inline(always)]
    pub(crate) fn table_gap(&self, table_id: u16, draw: u64, limit: usize) -> usize {
        debug_assert!(limit <= self.maximum_failures);
        self.tables[table_id as usize].failures_bounded(
            draw,
            self.approximate_index,
            self.piecewise_log,
            limit,
        )
    }

    #[cfg(test)]
    pub(crate) fn table_count(&self) -> usize {
        self.tables.len()
    }
}

impl HgtGeometricTable {
    fn new(probability: f64, maximum_failures: usize) -> Self {
        debug_assert!(probability > 0.0 && probability < 1.0);
        let log_failure = (-probability).ln_1p();
        let inverse_log_failure = 1.0 / log_failure;
        let denominator = ((1u64 << DRAW_BITS) + 1) as f64;
        let mut thresholds = Vec::with_capacity(maximum_failures);
        for failures in 1..=maximum_failures {
            let mut threshold = ((log_failure * failures as f64).exp() * denominator)
                .floor()
                .clamp(0.0, DRAW_UNITS as f64) as u64;
            while threshold > 0
                && log_geometric_failures_from_unit(threshold, inverse_log_failure) < failures
            {
                threshold -= 1;
            }
            while threshold < DRAW_UNITS
                && log_geometric_failures_from_unit(threshold + 1, inverse_log_failure) >= failures
            {
                threshold += 1;
            }
            if threshold == 0 {
                break;
            }
            thresholds.push(threshold);
        }

        Self {
            probability_bits: probability.to_bits(),
            inverse_log_failure,
            piecewise_index_error: PIECEWISE_LOG_ERROR_BOUND * inverse_log_failure.abs()
                + SCALED_LOG_ROUNDING_BOUND,
            thresholds: thresholds.into_boxed_slice(),
            log_segments: piecewise_log_segments(),
        }
    }

    #[inline(always)]
    fn failures_bounded(
        &self,
        draw: u64,
        approximate_index: bool,
        piecewise_log: bool,
        maximum_failures: usize,
    ) -> usize {
        let unit = (draw >> (u64::BITS as usize - DRAW_BITS)) + 1;
        let sentinel = maximum_failures.min(self.thresholds.len());
        if sentinel == 0 {
            return 0;
        }
        if unit <= self.thresholds[sentinel - 1] {
            return sentinel;
        }
        let failures = if approximate_index {
            if piecewise_log {
                self.piecewise_index(unit)
            } else {
                self.approximate_index(unit)
            }
        } else {
            self.partition_index(unit)
        };
        failures.min(maximum_failures)
    }

    #[inline(always)]
    fn partition_index(&self, unit: u64) -> usize {
        self.thresholds
            .partition_point(|&threshold| unit <= threshold)
    }

    #[inline(always)]
    fn approximate_index(&self, unit: u64) -> usize {
        // Estimate -ln(unit / 2^53) without libm, then correct against the
        // authoritative integer thresholds so the returned index remains exact.
        let value = unit as f64;
        let bits = value.to_bits();
        let mut exponent = ((bits >> 52) & 0x7ff) as i32 - 1023;
        let mut mantissa = f64::from_bits((bits & ((1u64 << 52) - 1)) | (1023u64 << 52));
        if mantissa > std::f64::consts::SQRT_2 {
            mantissa *= 0.5;
            exponent += 1;
        }

        let ratio = (mantissa - 1.0) / (mantissa + 1.0);
        let ratio_squared = ratio * ratio;
        let polynomial = 1.0
            + ratio_squared
                * (1.0 / 3.0
                    + ratio_squared
                        * (1.0 / 5.0
                            + ratio_squared
                                * (1.0 / 7.0
                                    + ratio_squared * (1.0 / 9.0 + ratio_squared * (1.0 / 11.0)))));
        let log_unit = f64::from(exponent - DRAW_BITS as i32) * std::f64::consts::LN_2
            + 2.0 * ratio * polynomial;
        let failures = (log_unit * self.inverse_log_failure)
            .floor()
            .max(0.0)
            .min(self.thresholds.len() as f64) as usize;

        self.correct_index(unit, failures)
    }

    #[inline(always)]
    fn piecewise_index(&self, unit: u64) -> usize {
        // A small universal mantissa table removes the divide and long atanh
        // series from the hot path. Integer thresholds still decide the exact
        // geometric interval, so this polynomial is only an index hint.
        let value = unit as f64;
        let bits = value.to_bits();
        let exponent = ((bits >> LOG_MANTISSA_BITS) & 0x7ff) as i32 - 1023;
        let mantissa_bits = bits & ((1u64 << LOG_MANTISSA_BITS) - 1);
        let mantissa = f64::from_bits(mantissa_bits | (1023u64 << LOG_MANTISSA_BITS));
        let segment_index = (mantissa_bits >> (LOG_MANTISSA_BITS - LOG_SEGMENT_BITS)) as usize;
        let segment = self.log_segments[segment_index];
        let ratio = (mantissa - segment.center) * segment.inverse_center;
        let ratio_squared = ratio * ratio;
        let log_mantissa =
            segment.log_center + ratio + ratio_squared * (-0.5 + ratio * (1.0 / 3.0));
        let log_unit =
            f64::from(exponent - DRAW_BITS as i32) * std::f64::consts::LN_2 + log_mantissa;
        let scaled_index = log_unit * self.inverse_log_failure;
        let index_floor = scaled_index.floor();
        let failures = index_floor.max(0.0).min(self.thresholds.len() as f64) as usize;

        // The cubic remainder is bounded over every segment. If the estimate
        // is farther than that bound from either adjacent integer, its floor
        // is exact and the large probability-specific threshold table need
        // not be touched. Boundary-near draws retain exact integer correction.
        let index_fraction = scaled_index - index_floor;
        if failures < self.thresholds.len()
            && index_fraction > self.piecewise_index_error
            && 1.0 - index_fraction > self.piecewise_index_error
        {
            return failures;
        }

        self.correct_index(unit, failures)
    }

    #[inline(always)]
    fn correct_index(&self, unit: u64, mut failures: usize) -> usize {
        while failures > 0 && unit > self.thresholds[failures - 1] {
            failures -= 1;
        }
        while failures < self.thresholds.len() && unit <= self.thresholds[failures] {
            failures += 1;
        }
        failures
    }
}

fn piecewise_log_segments() -> &'static [LogSegment; LOG_SEGMENT_COUNT] {
    static SEGMENTS: std::sync::OnceLock<[LogSegment; LOG_SEGMENT_COUNT]> =
        std::sync::OnceLock::new();
    SEGMENTS.get_or_init(|| {
        std::array::from_fn(|index| {
            let center = 1.0 + (index as f64 + 0.5) / LOG_SEGMENT_COUNT as f64;
            LogSegment {
                center,
                inverse_center: center.recip(),
                log_center: center.ln(),
            }
        })
    })
}

#[inline]
fn log_geometric_failures_from_unit(unit: u64, inverse_log_failure: f64) -> usize {
    (((unit as f64) * DRAW_SCALE).ln() * inverse_log_failure)
        .floor()
        .max(0.0)
        .min(usize::MAX as f64) as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    fn direct_failures(draw: u64, probability: f64, maximum_failures: usize) -> usize {
        if probability >= 1.0 {
            return 0;
        }
        log_geometric_failures_from_unit(
            (draw >> (u64::BITS as usize - DRAW_BITS)) + 1,
            1.0 / (-probability).ln_1p(),
        )
        .min(maximum_failures)
    }

    #[test]
    fn compiled_hgt_geometric_tables_match_direct_inverse_on_sampled_draws() {
        let probabilities = [3.0e-8, 3.0e-7, 1.0e-6, 1.0e-5, 8.0e-5, 1.0];
        let maximum_failures = 150_000;
        let sampler = HgtGeometricSampler::compile(probabilities, maximum_failures);
        assert_eq!(sampler.table_count(), probabilities.len() - 1);

        let mut draw = 0xA17E_5EED_D15E_A5E5u64;
        for _ in 0..200_000 {
            draw = crate::engine_v3::rng::splitmix64(draw);
            for probability in probabilities {
                let table = if probability >= 1.0 {
                    NO_HGT_GEOMETRIC_TABLE
                } else {
                    sampler.table_id(probability)
                };
                assert_eq!(
                    sampler.failures(table, probability, draw),
                    direct_failures(draw, probability, maximum_failures),
                    "probability={probability:e}, draw={draw}"
                );
            }
        }
    }

    #[test]
    fn compiled_tables_match_direct_inverse_at_every_threshold_boundary() {
        let probabilities = [3.0e-8, 3.0e-7, 1.0e-6, 1.0e-5, 8.0e-5];
        let maximum_failures = 150_000;
        let sampler = HgtGeometricSampler::compile(probabilities, maximum_failures);

        for probability in probabilities {
            let table_id = sampler.table_id(probability);
            let table = &sampler.tables[table_id as usize];
            for &threshold in &table.thresholds {
                for unit in threshold.saturating_sub(1)..=threshold.saturating_add(1) {
                    if unit == 0 || unit > 1u64 << DRAW_BITS {
                        continue;
                    }
                    let draw = (unit - 1) << (u64::BITS as usize - DRAW_BITS);
                    assert_eq!(
                        table.approximate_index(unit),
                        table.partition_index(unit),
                        "approximate partition probability={probability:e}, unit={unit}, threshold={threshold}"
                    );
                    assert_eq!(
                        table.piecewise_index(unit),
                        table.partition_index(unit),
                        "piecewise partition probability={probability:e}, unit={unit}, threshold={threshold}"
                    );
                    assert_eq!(
                        sampler.failures(table_id, probability, draw),
                        direct_failures(draw, probability, maximum_failures),
                        "probability={probability:e}, unit={unit}, threshold={threshold}"
                    );
                }
            }
        }
    }

    #[test]
    fn bounded_lookup_matches_full_lookup_clamped_to_the_risk_set() {
        let probabilities = [3.0e-8, 3.0e-7, 1.0e-6, 1.0e-5, 8.0e-5];
        let maximum_failures = 150_000;
        let sampler = HgtGeometricSampler::compile(probabilities, maximum_failures);
        let limits = [0, 1, 7, 64, 1_024, 25_000, 149_999, 150_000];

        let mut draw = 0x6A09_E667_F3BC_C909u64;
        for _ in 0..100_000 {
            draw = crate::engine_v3::rng::splitmix64(draw);
            for probability in probabilities {
                let table = sampler.table_id(probability);
                let full = sampler.failures(table, probability, draw);
                for limit in limits {
                    assert_eq!(
                        sampler.failures_bounded(table, probability, draw, limit),
                        full.min(limit),
                        "probability={probability:e}, draw={draw}, limit={limit}"
                    );
                }
            }
        }
    }
}
