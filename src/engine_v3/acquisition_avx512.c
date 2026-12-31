#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

#if defined(__linux__) && defined(__x86_64__)
extern __m512d _ZGVeN8v_exp(__m512d);
extern __m512d _ZGVeN8v_log(__m512d);
extern void amr_v3_acquisition_fast_math_probabilities8(
    const double *log_odds,
    double special_multiplier,
    double *probabilities
);

static inline __m512i amr_v3_splitmix64x8(__m512i value) {
    value = _mm512_add_epi64(value, _mm512_set1_epi64((int64_t)0x9E3779B97F4A7C15ULL));
    value = _mm512_mullo_epi64(
        _mm512_xor_si512(value, _mm512_srli_epi64(value, 30)),
        _mm512_set1_epi64((int64_t)0xBF58476D1CE4E5B9ULL)
    );
    value = _mm512_mullo_epi64(
        _mm512_xor_si512(value, _mm512_srli_epi64(value, 27)),
        _mm512_set1_epi64((int64_t)0x94D049BB133111EBULL)
    );
    return _mm512_xor_si512(value, _mm512_srli_epi64(value, 31));
}

static inline __m512i amr_v3_geometric_failure_counts8(
    __m512i draws,
    const double *log_failures
) {
    const __m512i unit_numerators = _mm512_add_epi64(
        _mm512_srli_epi64(draws, 11),
        _mm512_set1_epi64(1)
    );
    const __m512d units = _mm512_mul_pd(
        _mm512_cvtepu64_pd(unit_numerators),
        _mm512_set1_pd(1.0 / ((double)(1ULL << 53) + 1.0))
    );
    const __m512d ratios = _mm512_div_pd(
        _ZGVeN8v_log(units),
        _mm512_loadu_pd(log_failures)
    );
    const __mmask8 overflow = _mm512_cmp_pd_mask(
        ratios,
        _mm512_set1_pd(0x1p64),
        _CMP_GE_OQ
    );
    return _mm512_mask_mov_epi64(
        _mm512_cvttpd_epu64(ratios),
        overflow,
        _mm512_set1_epi64(-1)
    );
}

static inline __m512i amr_v3_geometric_failure_counts8_scaled(
    __m512i draws,
    const double *geometric_scales,
    uint64_t multiply
) {
    const __m512i unit_numerators = _mm512_add_epi64(
        _mm512_srli_epi64(draws, 11),
        _mm512_set1_epi64(1)
    );
    const __m512d units = _mm512_mul_pd(
        _mm512_cvtepu64_pd(unit_numerators),
        _mm512_set1_pd(1.0 / ((double)(1ULL << 53) + 1.0))
    );
    const __m512d logarithms = _ZGVeN8v_log(units);
    const __m512d scales = _mm512_loadu_pd(geometric_scales);
    const __m512d ratios = multiply != 0U
        ? _mm512_mul_pd(logarithms, scales)
        : _mm512_div_pd(logarithms, scales);
    const __mmask8 overflow = _mm512_cmp_pd_mask(
        ratios,
        _mm512_set1_pd(0x1p64),
        _CMP_GE_OQ
    );
    return _mm512_mask_mov_epi64(
        _mm512_cvttpd_epu64(ratios),
        overflow,
        _mm512_set1_epi64(-1)
    );
}
#endif

static inline uint64_t amr_v3_splitmix64(uint64_t value) {
    value += 0x9E3779B97F4A7C15ULL;
    value = (value ^ (value >> 30)) * 0xBF58476D1CE4E5B9ULL;
    value = (value ^ (value >> 27)) * 0x94D049BB133111EBULL;
    return value ^ (value >> 31);
}

static inline uint64_t amr_v3_rotate_left64(uint64_t value, unsigned int count) {
    count &= 63U;
    return count == 0U ? value : (value << count) | (value >> (64U - count));
}

static inline uint64_t amr_v3_rotate_right64(uint64_t value, unsigned int count) {
    count &= 63U;
    return count == 0U ? value : (value >> count) | (value << (64U - count));
}

static inline double amr_v3_unit_f64(uint64_t draw) {
    return (double)(draw >> 11U) * (1.0 / (double)(1ULL << 53U));
}

// Only the Linux vector path uses the 128-bit multiply.
#if defined(__linux__) && defined(__x86_64__)
static inline size_t amr_v3_bounded_index(uint64_t draw, size_t length) {
    return (size_t)(((__uint128_t)draw * (__uint128_t)length) >> 64U);
}
#endif

static inline size_t amr_v3_disruption_tier_scalar(
    double value,
    double tier_width,
    size_t tier_count
) {
    if (!isfinite(value) || value < 0.0) {
        return isinf(value) && value > 0.0 ? tier_count - 1U : 0U;
    }
    // A finite value can still yield an infinite or out-of-range quotient.
    // Cap it before converting to match Rust's saturating cast and tier limit.
    const double tier = value / tier_width;
    return tier >= (double)(tier_count - 1U) ? tier_count - 1U : (size_t)tier;
}

#if defined(__linux__) && defined(__x86_64__)
// A positive power of two with a finite normal reciprocal changes only
// the exponent. Scaling by that reciprocal and dividing by the width both
// round the same exact result, including on underflow and overflow. Keep
// division for every other width.
static inline __m256i amr_v3_disruption_tiers8(
    __m512d values,
    __m512d scale,
    int multiply,
    __m512d maximum_tier
) {
    // MAXPD returns its second operand on NaN. Thus negative and unordered
    // values map to zero. Clamp positive infinity and every large quotient
    // before converting. The caller's tier count fits in u16.
    const __m512d nonnegative = _mm512_max_pd(values, _mm512_setzero_pd());
    const __m512d tiers = multiply
        ? _mm512_mul_pd(nonnegative, scale)
        : _mm512_div_pd(nonnegative, scale);
    return _mm512_cvttpd_epi32(_mm512_min_pd(tiers, maximum_tier));
}
#endif

size_t amr_v3_advance_microbiome_disruption_avx512(
    double *disruption,
    double *inputs,
    const uint64_t *alive_words,
    size_t count,
    double decay_factor,
    double tier_width,
    size_t tier_count,
    uint32_t *moved_people
) {
    size_t moved_count = 0U;
    size_t offset = 0U;
#if defined(__linux__) && defined(__x86_64__)
    const __m512d decay = _mm512_set1_pd(decay_factor);
    const __m512d zero = _mm512_setzero_pd();
    int exponent;
    const int multiply = frexp(tier_width, &exponent) == 0.5
        && exponent >= -1021 && exponent <= 1023;
    const __m512d scale = _mm512_set1_pd(multiply ? 1.0 / tier_width : tier_width);
    const __m512d maximum_tier = _mm512_set1_pd((double)(tier_count - 1U));
    for (; offset + 8U <= count; offset += 8U) {
        const __m512d previous = _mm512_loadu_pd(disruption + offset);
        const __m512d daily_input = _mm512_loadu_pd(inputs + offset);
        __m512d product = _mm512_mul_pd(previous, decay);
        __asm__ volatile("" : "+v"(product));
        const __m512d next = _mm512_add_pd(product, daily_input);
        // Most input lines are already clear. Compare the bits so even
        // negative zero is reset, including for inactive people.
        const __mmask8 dirty = _mm512_cmpneq_epi64_mask(
            _mm512_castpd_si512(daily_input), _mm512_setzero_si512()
        );
        if (dirty != 0U) {
            _mm512_storeu_pd(inputs + offset, zero);
        }

        const uint64_t alive_word = alive_words[offset / 64U];
        const __mmask8 active = (__mmask8)(
            (alive_word >> (offset % 64U)) & 0xFFU
        );
        _mm512_mask_storeu_pd(disruption + offset, active, next);

        const __m256i previous_tiers = amr_v3_disruption_tiers8(
            previous, scale, multiply, maximum_tier
        );
        const __m256i next_tiers = amr_v3_disruption_tiers8(
            next, scale, multiply, maximum_tier
        );
        const __mmask8 moved = (__mmask8)(
            active & _mm256_cmpneq_epi32_mask(previous_tiers, next_tiers)
        );
        if (moved == 0U) {
            continue;
        }
        const __m256i people = _mm256_setr_epi32(
            (int32_t)(offset + 0U),
            (int32_t)(offset + 1U),
            (int32_t)(offset + 2U),
            (int32_t)(offset + 3U),
            (int32_t)(offset + 4U),
            (int32_t)(offset + 5U),
            (int32_t)(offset + 6U),
            (int32_t)(offset + 7U)
        );
        _mm256_mask_compressstoreu_epi32(moved_people + moved_count, moved, people);
        moved_count += (size_t)__builtin_popcount((unsigned int)moved);
    }
#endif
    for (; offset < count; ++offset) {
        const double daily_input = inputs[offset];
        inputs[offset] = 0.0;
        if ((alive_words[offset / 64U] & (1ULL << (offset % 64U))) == 0U) {
            continue;
        }
        const double previous = disruption[offset];
        volatile double product = previous * decay_factor;
        const double next = product + daily_input;
        disruption[offset] = next;
        if (amr_v3_disruption_tier_scalar(previous, tier_width, tier_count)
            != amr_v3_disruption_tier_scalar(next, tier_width, tier_count)) {
            moved_people[moved_count++] = (uint32_t)offset;
        }
    }
    return moved_count;
}

void amr_v3_geometric_failure_counts8_avx512(
    const uint64_t *draws,
    const double *log_failures,
    uint64_t *failures
) {
#if defined(__linux__) && defined(__x86_64__)
    const __m512i draw_values = _mm512_loadu_si512((const void *)draws);
    _mm512_storeu_si512((void *)failures, amr_v3_geometric_failure_counts8(
        draw_values,
        log_failures
    ));
#else
    const double denominator = (double)(1ULL << 53) + 1.0;
    for (size_t lane = 0; lane < 8; ++lane) {
        const double unit = (double)((draws[lane] >> 11) + 1) / denominator;
        failures[lane] = (uint64_t)floor(log(unit) / log_failures[lane]);
    }
#endif
}

void amr_v3_geometric_failure_counts8_scaled_avx512(
    const uint64_t *draws,
    const double *geometric_scales,
    uint64_t multiply,
    uint64_t *failures
) {
#if defined(__linux__) && defined(__x86_64__)
    const __m512i draw_values = _mm512_loadu_si512((const void *)draws);
    _mm512_storeu_si512(
        (void *)failures,
        amr_v3_geometric_failure_counts8_scaled(
            draw_values,
            geometric_scales,
            multiply
        )
    );
#else
    const double denominator = (double)(1ULL << 53) + 1.0;
    for (size_t lane = 0; lane < 8; ++lane) {
        const double unit = (double)((draws[lane] >> 11) + 1) / denominator;
        const double logarithm = log(unit);
        const double ratio = multiply != 0U
            ? logarithm * geometric_scales[lane]
            : logarithm / geometric_scales[lane];
        failures[lane] = (uint64_t)floor(ratio);
    }
#endif
}

void amr_v3_classify_eligible_candidates_avx512(
    const uint32_t *persons,
    size_t rounded_count,
    uint64_t global_start,
    uint64_t person_stream_base,
    const double *envelope_probabilities,
    const double *probability_low,
    const double *probability_high,
    uint64_t *event_streams,
    double *thresholds,
    uint8_t *base_masks,
    uint8_t *correction_masks
) {
#if defined(__linux__) && defined(__x86_64__)
    const __m512i global_start_vector = _mm512_set1_epi64((int64_t)global_start);
    const __m512i person_stream_base_vector = _mm512_set1_epi64(
        (int64_t)person_stream_base
    );
    const __m512i person_multiplier = _mm512_set1_epi64(
        (int64_t)0xD1B54A32D192ED03ULL
    );
    const __m512d unit_scale = _mm512_set1_pd(1.0 / (double)(1ULL << 53));
    for (size_t offset = 0; offset < rounded_count; offset += 8) {
        const __m256i person_u32 = _mm256_loadu_si256(
            (const __m256i *)(persons + offset)
        );
        const __m512i global_people = _mm512_add_epi64(
            _mm512_cvtepu32_epi64(person_u32),
            global_start_vector
        );
        const __m512i streams = amr_v3_splitmix64x8(_mm512_xor_si512(
            person_stream_base_vector,
            _mm512_mullo_epi64(global_people, person_multiplier)
        ));
        const __m512d threshold_values = _mm512_mul_pd(
            _mm512_mul_pd(
                _mm512_cvtepu64_pd(_mm512_srli_epi64(streams, 11)),
                unit_scale
            ),
            _mm512_loadu_pd(envelope_probabilities + offset)
        );
        const __m512d low = _mm512_loadu_pd(probability_low + offset);
        const __m512d high = _mm512_loadu_pd(probability_high + offset);
        const __mmask8 rejected = _mm512_cmp_pd_mask(
            threshold_values,
            high,
            _CMP_GE_OQ
        );
        const __mmask8 base = _mm512_cmp_pd_mask(
            threshold_values,
            low,
            _CMP_LT_OQ
        );
        const __mmask8 correction = (__mmask8)(~rejected & ~base);
        const __mmask8 accepted_or_correction = (__mmask8)(base | correction);
        _mm512_mask_storeu_epi64(event_streams + offset, accepted_or_correction, streams);
        _mm512_mask_storeu_pd(thresholds + offset, correction, threshold_values);
        base_masks[offset / 8] = (uint8_t)base;
        correction_masks[offset / 8] = (uint8_t)correction;
    }
#else
    for (size_t offset = 0; offset < rounded_count; offset += 8) {
        uint8_t base = 0U;
        uint8_t correction = 0U;
        for (size_t lane = 0; lane < 8; ++lane) {
            const size_t index = offset + lane;
            const uint64_t stream = amr_v3_splitmix64(
                person_stream_base
                ^ ((global_start + persons[index]) * 0xD1B54A32D192ED03ULL)
            );
            const double threshold = (double)(stream >> 11)
                * (1.0 / (double)(1ULL << 53))
                * envelope_probabilities[index];
            const uint8_t bit = (uint8_t)(1U << lane);
            if (threshold < probability_low[index]) {
                base |= bit;
                event_streams[index] = stream;
            } else if (threshold < probability_high[index]) {
                correction |= bit;
                event_streams[index] = stream;
                thresholds[index] = threshold;
            }
        }
        base_masks[offset / 8] = base;
        correction_masks[offset / 8] = correction;
    }
#endif
}

typedef struct {
    uintptr_t members;
    size_t length;
    uint32_t group;
    uint32_t reserved;
} amr_v3_acquisition_group;

typedef struct {
    double level;
    uint64_t drug;
} amr_v3_treatment_activity_exposure;

typedef struct {
    const double *base_microbiome_log_odds_by_context;
    const double *disruption;
    const uint32_t *activity_locators;
    const uint64_t *current_drug_masks;
    const uint64_t *acquisition_on_drug_words;
    const size_t *profile_lengths;
    const uint64_t *profile_masks;
    const amr_v3_treatment_activity_exposure *activity_exposures;
    const double *pair_potency_row;
    const uint64_t *resistance_selectors;
    const uint32_t *resistance_offsets;
    const double *resistance_values;
    uint64_t *output_masks;
    uint64_t *checksum;
    uint64_t *checksum_operation_count;
    uint64_t *stats;
    uint64_t seed;
    uint64_t timestep;
    size_t disruption_tier_count;
    size_t hospital_context_start;
    uint64_t bacteria;
    size_t profile_row_capacity;
    size_t profile_bacteria_count;
    size_t profile_region_count;
    size_t profile_age_bucket_count;
    size_t activity_exposure_count;
    size_t drug_count;
    size_t resistance_value_count;
    double sanitation_community;
    double sanitation_hospital;
    double vaccinated_log_odds;
    double hospital_log_odds;
    double special_multiplier;
    double clearance_probability;
    double inheritance_probability_community;
    double inheritance_probability_hospital;
    double clearance_base_log_odds;
    double clearance_duration_effect;
    double antibiotic_log_odds_per_unit_activity;
    double max_resistance_level;
    uint64_t known_mechanism_mask;
    uint64_t host_eligible_mask;
    uint64_t prepared_person_state;
    uint64_t full_evaluation;
    uint64_t diagnostic_checksum;
    uint64_t retain_baseline_cleared_for_observation;
} amr_v3_acquisition_postprocess_config;

#if defined(_MSC_VER) && !defined(__clang__)
/* MSVC's default C mode rejects _Static_assert. A negative array bound
 * enforces the same layout checks at compile time without a C11 flag. */
typedef char amr_v3_check_exposure_size[
    sizeof(amr_v3_treatment_activity_exposure) == 16U ? 1 : -1];
typedef char amr_v3_check_postprocess_size[
    sizeof(amr_v3_acquisition_postprocess_config) == 368U ? 1 : -1];
#else
_Static_assert(sizeof(amr_v3_treatment_activity_exposure) == 16U, "treatment exposure ABI");
_Static_assert(sizeof(amr_v3_acquisition_postprocess_config) == 368U, "postprocess ABI");
#endif

/*
 * Traverse all active disruption groups for one bacterium. The output is a
 * pair of SoA u64 streams: event RNG streams and packed person/group metadata.
 * Bit 31 of the metadata marks an exact-probability correction and bit 30
 * records vaccination. The low 30 bits hold the disruption group.
 */
size_t amr_v3_generate_acquisition_candidates_avx512(
    const amr_v3_acquisition_group *groups,
    size_t group_count,
    const double *group_bounds,
    const uint64_t *microbiome_present_words,
    const uint64_t *vaccinated_words,
    uint64_t global_start,
    uint64_t group_stream_base,
    uint64_t person_stream_base,
    uint64_t *output_streams,
    uint64_t *output_payloads,
    size_t output_capacity,
    uint64_t *stats
) {
#if defined(__linux__) && defined(__x86_64__)
    if (
        groups == NULL
        || group_bounds == NULL
        || microbiome_present_words == NULL
        || vaccinated_words == NULL
        || output_streams == NULL
        || output_payloads == NULL
        || stats == NULL
    ) {
        return SIZE_MAX;
    }
    const __m512i zero_i = _mm512_setzero_si512();
    const __m512i one_i = _mm512_set1_epi64(1);
    const __m512i maximum_i = _mm512_set1_epi64(-1);
    const __m512i global_start_i = _mm512_set1_epi64((int64_t)global_start);
    const __m512i person_stream_base_i = _mm512_set1_epi64(
        (int64_t)person_stream_base
    );
    const __m512i person_multiplier_i = _mm512_set1_epi64(
        (int64_t)0xD1B54A32D192ED03ULL
    );
    const __m512d unit_scale = _mm512_set1_pd(1.0 / (double)(1ULL << 53));
    uintptr_t lane_members[8] = {0U};
    uint64_t lane_lengths[8] = {0U};
    uint64_t lane_groups[8] = {0U};
    uint64_t lane_positions[8] = {0U};
    uint64_t lane_draws[8] = {0U};
    double lane_log_failures[8] = {
        -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0
    };
    double lane_unvaccinated_low[8] = {0.0};
    double lane_vaccinated_high[8] = {0.0};
    double lane_envelopes[8] = {0.0};
    __mmask8 active = 0U;
    size_t next_group = 0U;
    size_t output_count = 0U;

    stats[0] = 0U;
    stats[1] = 0U;
    stats[2] = 0U;
    stats[3] = 0U;
    stats[4] = 0U;
    for (;;) {
        __mmask8 candidates = 0U;
        for (size_t lane = 0U; lane < 8U; ++lane) {
            const __mmask8 lane_bit = (__mmask8)(1U << lane);
            if (
                (active & lane_bit) != 0U
                && lane_positions[lane] < lane_lengths[lane]
            ) {
                candidates |= lane_bit;
                stats[1] += 1U;
                continue;
            }

            active = (__mmask8)(active & ~lane_bit);
            while (next_group < group_count) {
                const amr_v3_acquisition_group descriptor = groups[next_group++];
                stats[0] += 1U;
                if (descriptor.group >= (1U << 30U)) {
                    return SIZE_MAX;
                }
                const double *bounds = group_bounds + (size_t)descriptor.group * 3U;
                const double envelope = bounds[2];
                if (envelope <= 0.0) {
                    continue;
                }

                lane_members[lane] = descriptor.members;
                lane_lengths[lane] = (uint64_t)descriptor.length;
                lane_groups[lane] = (uint64_t)descriptor.group;
                lane_positions[lane] = 0U;
                lane_unvaccinated_low[lane] = bounds[0];
                lane_vaccinated_high[lane] = bounds[1];
                lane_envelopes[lane] = envelope;
                lane_log_failures[lane] = envelope >= 1.0
                    ? -INFINITY
                    : log1p(-envelope);
                const uint64_t group_stream = amr_v3_splitmix64(
                    group_stream_base
                    ^ ((uint64_t)descriptor.group * 0xBF58476D1CE4E5B9ULL)
                );
                lane_draws[lane] = amr_v3_splitmix64(group_stream);
                active |= lane_bit;
                break;
            }

            if ((active & lane_bit) == 0U) {
                lane_members[lane] = 0U;
                lane_lengths[lane] = 0U;
                lane_groups[lane] = 0U;
                lane_positions[lane] = 0U;
                lane_draws[lane] = 0U;
                lane_log_failures[lane] = -1.0;
                lane_unvaccinated_low[lane] = 0.0;
                lane_vaccinated_high[lane] = 0.0;
                lane_envelopes[lane] = 0.0;
            }
        }

        if (active == 0U) {
            break;
        }

        if (candidates != 0U) {
            const __m512i member_bases = _mm512_loadu_si512(
                (const void *)lane_members
            );
            const __m512i positions = _mm512_loadu_si512(
                (const void *)lane_positions
            );
            const __m512i member_addresses = _mm512_add_epi64(
                member_bases,
                _mm512_slli_epi64(positions, 2)
            );
            const __m256i packed_people_u32 = _mm512_mask_i64gather_epi32(
                _mm256_setzero_si256(),
                candidates,
                member_addresses,
                (const void *)0,
                1
            );
            const __m512i packed_people = _mm512_cvtepu32_epi64(
                packed_people_u32
            );
            const __m512i people = _mm512_and_si512(
                packed_people,
                _mm512_set1_epi64((int64_t)((1ULL << 31U) - 1U))
            );
            const __m512i bit_indices = _mm512_and_si512(
                people,
                _mm512_set1_epi64(63)
            );
            const __m512i person_bits = _mm512_sllv_epi64(one_i, bit_indices);
            const __m512i word_indices = _mm512_srli_epi64(people, 6);
            const __m512i present_word_values = _mm512_mask_i64gather_epi64(
                zero_i,
                candidates,
                word_indices,
                (const void *)microbiome_present_words,
                8
            );
            const __mmask8 present = (__mmask8)(
                candidates
                & _mm512_cmpneq_epi64_mask(
                    _mm512_and_si512(present_word_values, person_bits),
                    zero_i
                )
            );
            const __mmask8 eligible = (__mmask8)(candidates & ~present);
            stats[2] += (uint64_t)__builtin_popcount((unsigned int)eligible);

            if (eligible != 0U) {
                const __m512i vaccinated_word_values = _mm512_mask_i64gather_epi64(
                    zero_i,
                    eligible,
                    word_indices,
                    (const void *)vaccinated_words,
                    8
                );
                const __mmask8 vaccinated = (__mmask8)(
                    eligible
                    & _mm512_cmpneq_epi64_mask(
                        _mm512_and_si512(vaccinated_word_values, person_bits),
                        zero_i
                    )
                );
                const __m512i global_people = _mm512_add_epi64(
                    people,
                    global_start_i
                );
                const __m512i streams = amr_v3_splitmix64x8(_mm512_xor_si512(
                    person_stream_base_i,
                    _mm512_mullo_epi64(global_people, person_multiplier_i)
                ));
                const __m512d thresholds = _mm512_mul_pd(
                    _mm512_mul_pd(
                        _mm512_cvtepu64_pd(_mm512_srli_epi64(streams, 11)),
                        unit_scale
                    ),
                    _mm512_loadu_pd(lane_envelopes)
                );
                const __m512d low = _mm512_mask_mov_pd(
                    _mm512_loadu_pd(lane_unvaccinated_low),
                    vaccinated,
                    _mm512_setzero_pd()
                );
                const __m512d high = _mm512_mask_mov_pd(
                    _mm512_loadu_pd(lane_envelopes),
                    vaccinated,
                    _mm512_loadu_pd(lane_vaccinated_high)
                );
                const __mmask8 rejected = (__mmask8)(
                    eligible
                    & _mm512_cmp_pd_mask(thresholds, high, _CMP_GE_OQ)
                );
                const __mmask8 base = (__mmask8)(
                    eligible
                    & _mm512_cmp_pd_mask(thresholds, low, _CMP_LT_OQ)
                );
                const __mmask8 correction = (__mmask8)(
                    eligible & ~rejected & ~base
                );
                stats[3] += (uint64_t)__builtin_popcount((unsigned int)base);
                stats[4] += (uint64_t)__builtin_popcount((unsigned int)correction);

                {
                    const __mmask8 emitted = (__mmask8)(base | correction);
                    const size_t emitted_count = (size_t)__builtin_popcount(
                        (unsigned int)emitted
                    );
                    if (output_count + emitted_count > output_capacity) {
                        return SIZE_MAX;
                    }

                    const __m512i groups_i = _mm512_loadu_si512(
                        (const void *)lane_groups
                    );
                    const __m512i vaccination_flags = _mm512_maskz_set1_epi64(
                        vaccinated,
                        (int64_t)(1U << 30U)
                    );
                    const __m512i correction_flags = _mm512_maskz_set1_epi64(
                        correction,
                        (int64_t)(1U << 31U)
                    );
                    const __m512i metadata = _mm512_or_si512(
                        groups_i,
                        _mm512_or_si512(vaccination_flags, correction_flags)
                    );
                    const __m512i payloads = _mm512_or_si512(
                        packed_people,
                        _mm512_slli_epi64(metadata, 32)
                    );
                    _mm512_mask_compressstoreu_epi64(
                        output_streams + output_count,
                        emitted,
                        streams
                    );
                    _mm512_mask_compressstoreu_epi64(
                        output_payloads + output_count,
                        emitted,
                        payloads
                    );
                    output_count += emitted_count;
                }
            }
        }

        __m512i draws = _mm512_loadu_si512((const void *)lane_draws);
        draws = _mm512_mask_mov_epi64(
            draws,
            candidates,
            amr_v3_splitmix64x8(draws)
        );
        _mm512_storeu_si512((void *)lane_draws, draws);
        const __m512i gaps = amr_v3_geometric_failure_counts8(
            draws,
            lane_log_failures
        );
        __m512i positions = _mm512_loadu_si512((const void *)lane_positions);
        __m512i advanced = _mm512_mask_add_epi64(
            positions,
            candidates,
            positions,
            one_i
        );
        __mmask8 overflow = (__mmask8)(
            candidates
            & _mm512_cmp_epu64_mask(advanced, positions, _MM_CMPINT_LT)
        );
        advanced = _mm512_mask_mov_epi64(advanced, overflow, maximum_i);
        const __m512i with_gaps = _mm512_add_epi64(advanced, gaps);
        overflow = (__mmask8)(
            active
            & _mm512_cmp_epu64_mask(with_gaps, advanced, _MM_CMPINT_LT)
        );
        advanced = _mm512_mask_mov_epi64(with_gaps, overflow, maximum_i);
        positions = _mm512_mask_mov_epi64(positions, active, advanced);
        _mm512_storeu_si512((void *)lane_positions, positions);
    }

    return output_count;
#else
    (void)groups;
    (void)group_count;
    (void)group_bounds;
    (void)microbiome_present_words;
    (void)vaccinated_words;
    (void)global_start;
    (void)group_stream_base;
    (void)person_stream_base;
    (void)output_streams;
    (void)output_payloads;
    (void)output_capacity;
    (void)stats;
    return SIZE_MAX;
#endif
}

typedef struct {
    const double *group_bounds;
    const uint64_t *microbiome_present_words;
    const uint64_t *vaccinated_words;
    uint64_t group_stream_base;
    uint64_t person_stream_base;
    uint64_t *output_streams;
    uint64_t *output_payloads;
    uint64_t *stats;
    const double *group_geometric_scales;
    uint64_t geometric_multiply;
    uint64_t masked_lane_control;
} amr_v3_acquisition_traversal_bank_config;

#if defined(__linux__) && defined(__x86_64__)
typedef struct __attribute__((aligned(64))) {
    const amr_v3_acquisition_group *groups;
    size_t group_count;
    const double *group_bounds;
    const uint64_t *microbiome_present_words;
    const uint64_t *vaccinated_words;
    uint64_t group_stream_base;
    uint64_t *output_streams;
    uint64_t *output_payloads;
    size_t output_capacity;
    uint64_t *stats;
    const double *group_geometric_scales;
    uint64_t geometric_multiply;
    uint64_t masked_lane_control;
    __m512i global_start_i;
    __m512i person_stream_base_i;
    __m512i person_multiplier_i;
    __m512d unit_scale;
    uintptr_t lane_members[8];
    uint64_t lane_lengths[8];
    uint64_t lane_groups[8];
    uint64_t lane_positions[8];
    uint64_t lane_draws[8];
    double lane_geometric_scales[8];
    double lane_unvaccinated_low[8];
    double lane_vaccinated_high[8];
    double lane_envelopes[8];
    __mmask8 active;
    __mmask8 candidates;
    __mmask8 eligible;
    size_t next_group;
    size_t output_count;
} amr_v3_acquisition_traversal_bank;

static int amr_v3_acquisition_traversal_bank_init(
    amr_v3_acquisition_traversal_bank *bank,
    const amr_v3_acquisition_group *groups,
    size_t group_count,
    const double *group_bounds,
    const uint64_t *microbiome_present_words,
    const uint64_t *vaccinated_words,
    uint64_t global_start,
    uint64_t group_stream_base,
    uint64_t person_stream_base,
    uint64_t *output_streams,
    uint64_t *output_payloads,
    size_t output_capacity,
    uint64_t *stats,
    const double *group_geometric_scales,
    uint64_t geometric_multiply,
    uint64_t masked_lane_control
) {
    if (
        bank == NULL
        || groups == NULL
        || group_bounds == NULL
        || microbiome_present_words == NULL
        || vaccinated_words == NULL
        || output_streams == NULL
        || output_payloads == NULL
        || stats == NULL
        || geometric_multiply > 1U
        || masked_lane_control > 1U
        || (geometric_multiply != 0U && group_geometric_scales == NULL)
    ) {
        return 0;
    }
    memset(bank, 0, sizeof(*bank));
    bank->groups = groups;
    bank->group_count = group_count;
    bank->group_bounds = group_bounds;
    bank->microbiome_present_words = microbiome_present_words;
    bank->vaccinated_words = vaccinated_words;
    bank->group_stream_base = group_stream_base;
    bank->output_streams = output_streams;
    bank->output_payloads = output_payloads;
    bank->output_capacity = output_capacity;
    bank->stats = stats;
    bank->group_geometric_scales = group_geometric_scales;
    bank->geometric_multiply = geometric_multiply;
    bank->masked_lane_control = masked_lane_control;
    bank->global_start_i = _mm512_set1_epi64((int64_t)global_start);
    bank->person_stream_base_i = _mm512_set1_epi64((int64_t)person_stream_base);
    bank->person_multiplier_i = _mm512_set1_epi64(
        (int64_t)0xD1B54A32D192ED03ULL
    );
    bank->unit_scale = _mm512_set1_pd(1.0 / (double)(1ULL << 53));
    for (size_t lane = 0U; lane < 8U; ++lane) {
        bank->lane_geometric_scales[lane] = -1.0;
    }
    for (size_t stat = 0U; stat < 5U; ++stat) {
        stats[stat] = 0U;
    }
    return 1;
}

static inline __attribute__((always_inline)) int
amr_v3_acquisition_traversal_bank_prepare(amr_v3_acquisition_traversal_bank *bank) {
    __mmask8 candidates = 0U;
    bank->candidates = 0U;
    bank->eligible = 0U;
    if (bank->masked_lane_control != 0U) {
        candidates = (__mmask8)(
            bank->active
            & _mm512_cmp_epu64_mask(
                _mm512_loadu_si512((const void *)bank->lane_positions),
                _mm512_loadu_si512((const void *)bank->lane_lengths),
                _MM_CMPINT_LT
            )
        );
        bank->stats[1] += (uint64_t)__builtin_popcount((unsigned int)candidates);
        bank->active = candidates;
        unsigned int refill = (unsigned int)((__mmask8)~candidates);
        while (refill != 0U && bank->next_group < bank->group_count) {
            const unsigned int lane = (unsigned int)__builtin_ctz(refill);
            const __mmask8 lane_bit = (__mmask8)(1U << lane);
            while (bank->next_group < bank->group_count) {
                const amr_v3_acquisition_group descriptor =
                    bank->groups[bank->next_group++];
                bank->stats[0] += 1U;
                if (descriptor.group >= (1U << 30U)) {
                    return -1;
                }
                const double *bounds = bank->group_bounds
                    + (size_t)descriptor.group * 3U;
                const double envelope = bounds[2];
                if (envelope <= 0.0) {
                    continue;
                }

                bank->lane_members[lane] = descriptor.members;
                bank->lane_lengths[lane] = (uint64_t)descriptor.length;
                bank->lane_groups[lane] = (uint64_t)descriptor.group;
                bank->lane_positions[lane] = 0U;
                bank->lane_unvaccinated_low[lane] = bounds[0];
                bank->lane_vaccinated_high[lane] = bounds[1];
                bank->lane_envelopes[lane] = envelope;
                bank->lane_geometric_scales[lane] =
                    bank->group_geometric_scales == NULL
                        ? (envelope >= 1.0 ? -INFINITY : log1p(-envelope))
                        : bank->group_geometric_scales[descriptor.group];
                const uint64_t group_stream = amr_v3_splitmix64(
                    bank->group_stream_base
                    ^ ((uint64_t)descriptor.group * 0xBF58476D1CE4E5B9ULL)
                );
                bank->lane_draws[lane] = amr_v3_splitmix64(group_stream);
                bank->active |= lane_bit;
                break;
            }
            refill &= refill - 1U;
        }
    } else {
        for (size_t lane = 0U; lane < 8U; ++lane) {
            const __mmask8 lane_bit = (__mmask8)(1U << lane);
            if (
                (bank->active & lane_bit) != 0U
                && bank->lane_positions[lane] < bank->lane_lengths[lane]
            ) {
                candidates |= lane_bit;
                bank->stats[1] += 1U;
                continue;
            }

            bank->active = (__mmask8)(bank->active & ~lane_bit);
            while (bank->next_group < bank->group_count) {
                const amr_v3_acquisition_group descriptor =
                    bank->groups[bank->next_group++];
                bank->stats[0] += 1U;
                if (descriptor.group >= (1U << 30U)) {
                    return -1;
                }
                const double *bounds = bank->group_bounds
                    + (size_t)descriptor.group * 3U;
                const double envelope = bounds[2];
                if (envelope <= 0.0) {
                    continue;
                }

                bank->lane_members[lane] = descriptor.members;
                bank->lane_lengths[lane] = (uint64_t)descriptor.length;
                bank->lane_groups[lane] = (uint64_t)descriptor.group;
                bank->lane_positions[lane] = 0U;
                bank->lane_unvaccinated_low[lane] = bounds[0];
                bank->lane_vaccinated_high[lane] = bounds[1];
                bank->lane_envelopes[lane] = envelope;
                bank->lane_geometric_scales[lane] =
                    bank->group_geometric_scales == NULL
                        ? (envelope >= 1.0 ? -INFINITY : log1p(-envelope))
                        : bank->group_geometric_scales[descriptor.group];
                const uint64_t group_stream = amr_v3_splitmix64(
                    bank->group_stream_base
                    ^ ((uint64_t)descriptor.group * 0xBF58476D1CE4E5B9ULL)
                );
                bank->lane_draws[lane] = amr_v3_splitmix64(group_stream);
                bank->active |= lane_bit;
                break;
            }

            if ((bank->active & lane_bit) == 0U) {
                bank->lane_members[lane] = 0U;
                bank->lane_lengths[lane] = 0U;
                bank->lane_groups[lane] = 0U;
                bank->lane_positions[lane] = 0U;
                bank->lane_draws[lane] = 0U;
                bank->lane_geometric_scales[lane] = -1.0;
                bank->lane_unvaccinated_low[lane] = 0.0;
                bank->lane_vaccinated_high[lane] = 0.0;
                bank->lane_envelopes[lane] = 0.0;
            }
        }
    }

    if (bank->active == 0U) {
        return 0;
    }

    bank->candidates = candidates;
    return 1;
}

static inline __attribute__((always_inline)) __m256i
amr_v3_acquisition_traversal_bank_issue_members(
    const amr_v3_acquisition_traversal_bank *bank
) {
    if (bank->candidates == 0U) {
        return _mm256_setzero_si256();
    }
    const __m512i member_bases = _mm512_loadu_si512(
        (const void *)bank->lane_members
    );
    const __m512i positions = _mm512_loadu_si512(
        (const void *)bank->lane_positions
    );
    const __m512i member_addresses = _mm512_add_epi64(
        member_bases,
        _mm512_slli_epi64(positions, 2)
    );
    return _mm512_mask_i64gather_epi32(
        _mm256_setzero_si256(),
        bank->candidates,
        member_addresses,
        (const void *)0,
        1
    );
}

static inline __attribute__((always_inline)) __m512i
amr_v3_acquisition_traversal_bank_issue_presence(
    const amr_v3_acquisition_traversal_bank *bank,
    __m256i packed_people_u32
) {
    if (bank->candidates == 0U) {
        return _mm512_setzero_si512();
    }
    const __m512i people = _mm512_and_si512(
        _mm512_cvtepu32_epi64(packed_people_u32),
        _mm512_set1_epi64((int64_t)((1ULL << 31U) - 1U))
    );
    return _mm512_mask_i64gather_epi64(
        _mm512_setzero_si512(),
        bank->candidates,
        _mm512_srli_epi64(people, 6),
        (const void *)bank->microbiome_present_words,
        8
    );
}

static inline __attribute__((always_inline)) __m512i
amr_v3_acquisition_traversal_bank_issue_vaccination(
    amr_v3_acquisition_traversal_bank *bank,
    __m256i packed_people_u32,
    __m512i present_word_values
) {
    const __m512i zero_i = _mm512_setzero_si512();
    const __mmask8 candidates = bank->candidates;
    if (candidates == 0U) {
        bank->eligible = 0U;
        return zero_i;
    }
    const __m512i people = _mm512_and_si512(
        _mm512_cvtepu32_epi64(packed_people_u32),
        _mm512_set1_epi64((int64_t)((1ULL << 31U) - 1U))
    );
    const __m512i person_bits = _mm512_sllv_epi64(
        _mm512_set1_epi64(1),
        _mm512_and_si512(people, _mm512_set1_epi64(63))
    );
    const __mmask8 present = (__mmask8)(
        candidates
        & _mm512_cmpneq_epi64_mask(
            _mm512_and_si512(present_word_values, person_bits),
            zero_i
        )
    );
    const __mmask8 eligible = (__mmask8)(candidates & ~present);
    bank->eligible = eligible;
    bank->stats[2] += (uint64_t)__builtin_popcount((unsigned int)eligible);
    if (eligible == 0U) {
        return zero_i;
    }
    return _mm512_mask_i64gather_epi64(
        zero_i,
        eligible,
        _mm512_srli_epi64(people, 6),
        (const void *)bank->vaccinated_words,
        8
    );
}

static inline __attribute__((always_inline)) int
amr_v3_acquisition_traversal_bank_classify(
    amr_v3_acquisition_traversal_bank *bank,
    __m256i packed_people_u32,
    __m512i vaccinated_word_values
) {
    const __m512i zero_i = _mm512_setzero_si512();
    const __m512i one_i = _mm512_set1_epi64(1);
    const __mmask8 eligible = bank->eligible;
    if (eligible != 0U) {
        const __m512i packed_people = _mm512_cvtepu32_epi64(
            packed_people_u32
        );
        const __m512i people = _mm512_and_si512(
            packed_people,
            _mm512_set1_epi64((int64_t)((1ULL << 31U) - 1U))
        );
        const __m512i person_bits = _mm512_sllv_epi64(
            one_i,
            _mm512_and_si512(people, _mm512_set1_epi64(63))
        );
        const __mmask8 vaccinated = (__mmask8)(
            eligible
            & _mm512_cmpneq_epi64_mask(
                _mm512_and_si512(vaccinated_word_values, person_bits),
                zero_i
            )
        );
        const __m512i global_people = _mm512_add_epi64(
            people,
            bank->global_start_i
        );
        const __m512i streams = amr_v3_splitmix64x8(_mm512_xor_si512(
            bank->person_stream_base_i,
            _mm512_mullo_epi64(global_people, bank->person_multiplier_i)
        ));
        const __m512d thresholds = _mm512_mul_pd(
            _mm512_mul_pd(
                _mm512_cvtepu64_pd(_mm512_srli_epi64(streams, 11)),
                bank->unit_scale
            ),
            _mm512_loadu_pd(bank->lane_envelopes)
        );
        const __m512d low = _mm512_mask_mov_pd(
            _mm512_loadu_pd(bank->lane_unvaccinated_low),
            vaccinated,
            _mm512_setzero_pd()
        );
        const __m512d high = _mm512_mask_mov_pd(
            _mm512_loadu_pd(bank->lane_envelopes),
            vaccinated,
            _mm512_loadu_pd(bank->lane_vaccinated_high)
        );
        const __mmask8 rejected = (__mmask8)(
            eligible & _mm512_cmp_pd_mask(thresholds, high, _CMP_GE_OQ)
        );
        const __mmask8 base = (__mmask8)(
            eligible & _mm512_cmp_pd_mask(thresholds, low, _CMP_LT_OQ)
        );
        const __mmask8 correction = (__mmask8)(
            eligible & ~rejected & ~base
        );
        bank->stats[3] += (uint64_t)__builtin_popcount((unsigned int)base);
        bank->stats[4] += (uint64_t)__builtin_popcount(
            (unsigned int)correction
        );

        const __mmask8 emitted = (__mmask8)(base | correction);
        const size_t emitted_count = (size_t)__builtin_popcount(
            (unsigned int)emitted
        );
        if (bank->output_count + emitted_count > bank->output_capacity) {
            return -1;
        }
        const __m512i groups_i = _mm512_loadu_si512(
            (const void *)bank->lane_groups
        );
        const __m512i vaccination_flags = _mm512_maskz_set1_epi64(
            vaccinated,
            (int64_t)(1U << 30U)
        );
        const __m512i correction_flags = _mm512_maskz_set1_epi64(
            correction,
            (int64_t)(1U << 31U)
        );
        const __m512i metadata = _mm512_or_si512(
            groups_i,
            _mm512_or_si512(vaccination_flags, correction_flags)
        );
        const __m512i payloads = _mm512_or_si512(
            packed_people,
            _mm512_slli_epi64(metadata, 32)
        );
        _mm512_mask_compressstoreu_epi64(
            bank->output_streams + bank->output_count,
            emitted,
            streams
        );
        _mm512_mask_compressstoreu_epi64(
            bank->output_payloads + bank->output_count,
            emitted,
            payloads
        );
        bank->output_count += emitted_count;
    }

    return 1;
}

static inline __attribute__((always_inline)) void
amr_v3_acquisition_traversal_bank_advance(
    amr_v3_acquisition_traversal_bank *bank
) {
    const __m512i one_i = _mm512_set1_epi64(1);
    const __m512i maximum_i = _mm512_set1_epi64(-1);
    const __mmask8 candidates = bank->candidates;
    __m512i draws = _mm512_loadu_si512((const void *)bank->lane_draws);
    draws = _mm512_mask_mov_epi64(
        draws,
        candidates,
        amr_v3_splitmix64x8(draws)
    );
    _mm512_storeu_si512((void *)bank->lane_draws, draws);
    const __m512i gaps = amr_v3_geometric_failure_counts8_scaled(
        draws,
        bank->lane_geometric_scales,
        bank->geometric_multiply
    );
    __m512i positions = _mm512_loadu_si512((const void *)bank->lane_positions);
    __m512i advanced = _mm512_mask_add_epi64(
        positions,
        candidates,
        positions,
        one_i
    );
    __mmask8 overflow = (__mmask8)(
        candidates
        & _mm512_cmp_epu64_mask(advanced, positions, _MM_CMPINT_LT)
    );
    advanced = _mm512_mask_mov_epi64(advanced, overflow, maximum_i);
    const __m512i with_gaps = _mm512_add_epi64(advanced, gaps);
    overflow = (__mmask8)(
        bank->active
        & _mm512_cmp_epu64_mask(with_gaps, advanced, _MM_CMPINT_LT)
    );
    advanced = _mm512_mask_mov_epi64(with_gaps, overflow, maximum_i);
    positions = _mm512_mask_mov_epi64(positions, bank->active, advanced);
    _mm512_storeu_si512((void *)bank->lane_positions, positions);
}
#endif

int amr_v3_generate_acquisition_candidate_banks4_avx512(
    const amr_v3_acquisition_group *groups,
    size_t group_count,
    const amr_v3_acquisition_traversal_bank_config *configs,
    size_t bank_count,
    uint64_t global_start,
    size_t output_capacity,
    size_t *output_counts
) {
#if defined(__linux__) && defined(__x86_64__)
    if (
        configs == NULL
        || output_counts == NULL
        || bank_count == 0U
        || bank_count > 4U
    ) {
        return 0;
    }

    amr_v3_acquisition_traversal_bank banks[4];
    int active[4] = {0, 0, 0, 0};
    for (size_t bank = 0U; bank < bank_count; ++bank) {
        const amr_v3_acquisition_traversal_bank_config *config =
            &configs[bank];
        if (!amr_v3_acquisition_traversal_bank_init(
            &banks[bank],
            groups,
            group_count,
            config->group_bounds,
            config->microbiome_present_words,
            config->vaccinated_words,
            global_start,
            config->group_stream_base,
            config->person_stream_base,
            config->output_streams,
            config->output_payloads,
            output_capacity,
            config->stats,
            config->group_geometric_scales,
            config->geometric_multiply,
            config->masked_lane_control
        )) {
            return 0;
        }
        active[bank] = 1;
    }

    while (
        active[0] > 0
        || active[1] > 0
        || active[2] > 0
        || active[3] > 0
    ) {
        if (active[0] > 0) {
            active[0] = amr_v3_acquisition_traversal_bank_prepare(&banks[0]);
            if (active[0] < 0) {
                return 0;
            }
        }
        if (active[1] > 0) {
            active[1] = amr_v3_acquisition_traversal_bank_prepare(&banks[1]);
            if (active[1] < 0) {
                return 0;
            }
        }
        if (active[2] > 0) {
            active[2] = amr_v3_acquisition_traversal_bank_prepare(&banks[2]);
            if (active[2] < 0) {
                return 0;
            }
        }
        if (active[3] > 0) {
            active[3] = amr_v3_acquisition_traversal_bank_prepare(&banks[3]);
            if (active[3] < 0) {
                return 0;
            }
        }

        __m256i packed_people0 = _mm256_setzero_si256();
        __m256i packed_people1 = _mm256_setzero_si256();
        __m256i packed_people2 = _mm256_setzero_si256();
        __m256i packed_people3 = _mm256_setzero_si256();
        if (active[0] > 0) {
            packed_people0 = amr_v3_acquisition_traversal_bank_issue_members(&banks[0]);
        }
        if (active[1] > 0) {
            packed_people1 = amr_v3_acquisition_traversal_bank_issue_members(&banks[1]);
        }
        if (active[2] > 0) {
            packed_people2 = amr_v3_acquisition_traversal_bank_issue_members(&banks[2]);
        }
        if (active[3] > 0) {
            packed_people3 = amr_v3_acquisition_traversal_bank_issue_members(&banks[3]);
        }
        __asm__ volatile(
            ""
            : "+v"(packed_people0),
              "+v"(packed_people1),
              "+v"(packed_people2),
              "+v"(packed_people3)
        );

        __m512i state_words0 = _mm512_setzero_si512();
        __m512i state_words1 = _mm512_setzero_si512();
        __m512i state_words2 = _mm512_setzero_si512();
        __m512i state_words3 = _mm512_setzero_si512();
        if (active[0] > 0) {
            state_words0 = amr_v3_acquisition_traversal_bank_issue_presence(
                &banks[0], packed_people0
            );
        }
        if (active[1] > 0) {
            state_words1 = amr_v3_acquisition_traversal_bank_issue_presence(
                &banks[1], packed_people1
            );
        }
        if (active[2] > 0) {
            state_words2 = amr_v3_acquisition_traversal_bank_issue_presence(
                &banks[2], packed_people2
            );
        }
        if (active[3] > 0) {
            state_words3 = amr_v3_acquisition_traversal_bank_issue_presence(
                &banks[3], packed_people3
            );
        }
        __asm__ volatile(
            ""
            : "+v"(packed_people0),
              "+v"(packed_people1),
              "+v"(packed_people2),
              "+v"(packed_people3),
              "+v"(state_words0),
              "+v"(state_words1),
              "+v"(state_words2),
              "+v"(state_words3)
        );

        if (active[0] > 0) {
            state_words0 = amr_v3_acquisition_traversal_bank_issue_vaccination(
                &banks[0], packed_people0, state_words0
            );
        }
        if (active[1] > 0) {
            state_words1 = amr_v3_acquisition_traversal_bank_issue_vaccination(
                &banks[1], packed_people1, state_words1
            );
        }
        if (active[2] > 0) {
            state_words2 = amr_v3_acquisition_traversal_bank_issue_vaccination(
                &banks[2], packed_people2, state_words2
            );
        }
        if (active[3] > 0) {
            state_words3 = amr_v3_acquisition_traversal_bank_issue_vaccination(
                &banks[3], packed_people3, state_words3
            );
        }
        __asm__ volatile(
            ""
            : "+v"(packed_people0),
              "+v"(packed_people1),
              "+v"(packed_people2),
              "+v"(packed_people3),
              "+v"(state_words0),
              "+v"(state_words1),
              "+v"(state_words2),
              "+v"(state_words3)
        );

        if (active[0] > 0) {
            active[0] = amr_v3_acquisition_traversal_bank_classify(
                &banks[0], packed_people0, state_words0
            );
            if (active[0] < 0) {
                return 0;
            }
        }
        if (active[1] > 0) {
            active[1] = amr_v3_acquisition_traversal_bank_classify(
                &banks[1], packed_people1, state_words1
            );
            if (active[1] < 0) {
                return 0;
            }
        }
        if (active[2] > 0) {
            active[2] = amr_v3_acquisition_traversal_bank_classify(
                &banks[2], packed_people2, state_words2
            );
            if (active[2] < 0) {
                return 0;
            }
        }
        if (active[3] > 0) {
            active[3] = amr_v3_acquisition_traversal_bank_classify(
                &banks[3], packed_people3, state_words3
            );
            if (active[3] < 0) {
                return 0;
            }
        }
        if (active[0] > 0) {
            amr_v3_acquisition_traversal_bank_advance(&banks[0]);
        }
        if (active[1] > 0) {
            amr_v3_acquisition_traversal_bank_advance(&banks[1]);
        }
        if (active[2] > 0) {
            amr_v3_acquisition_traversal_bank_advance(&banks[2]);
        }
        if (active[3] > 0) {
            amr_v3_acquisition_traversal_bank_advance(&banks[3]);
        }
    }

    for (size_t bank = 0U; bank < bank_count; ++bank) {
        output_counts[bank] = banks[bank].output_count;
    }
    return 1;
#else
    (void)groups;
    (void)group_count;
    (void)configs;
    (void)bank_count;
    (void)global_start;
    (void)output_capacity;
    (void)output_counts;
    return 0;
#endif
}

/*
 * Resolve exact-probability correction candidates and the duration-zero
 * clearance lower bound in one contiguous pass over the generator's SoA
 * output. Ordinarily only accepted survivors leave. Retained-output
 * observation mode also emits accepted baseline-cleared events, in the same
 * order, with payload bit 48 set; stats/checksum retain actual-clearance
 * semantics and full evaluation is deliberately incompatible with this mode.
 */
size_t amr_v3_postprocess_acquisition_candidates_avx512(
    uint64_t *streams,
    uint64_t *payloads,
    size_t count,
    const double *group_bounds,
    uint64_t global_start,
    amr_v3_acquisition_postprocess_config *baseline
) {
#if defined(__linux__) && defined(__x86_64__)
    if (
        streams == NULL
        || payloads == NULL
        || group_bounds == NULL
        || baseline == NULL
        || baseline->base_microbiome_log_odds_by_context == NULL
        || baseline->disruption == NULL
        || (baseline->prepared_person_state == 0U
            && baseline->activity_locators == NULL)
        || baseline->current_drug_masks == NULL
        || baseline->acquisition_on_drug_words == NULL
        || baseline->checksum == NULL
        || baseline->checksum_operation_count == NULL
        || baseline->stats == NULL
        || baseline->disruption_tier_count == 0U
        || baseline->hospital_context_start == 0U
        || baseline->bacteria >= 64U
        || baseline->clearance_probability < 0.0
        || baseline->clearance_probability > 1.0
        || baseline->prepared_person_state > 1U
        || baseline->full_evaluation > 1U
        || baseline->diagnostic_checksum > 1U
        || baseline->retain_baseline_cleared_for_observation > 1U
        || (baseline->retain_baseline_cleared_for_observation != 0U
            && baseline->full_evaluation != 0U)
    ) {
        return SIZE_MAX;
    }
    if (
        baseline->full_evaluation != 0U
        && (
            baseline->activity_locators == NULL
            || baseline->profile_lengths == NULL
            || baseline->profile_masks == NULL
            || baseline->activity_exposures == NULL
            || baseline->pair_potency_row == NULL
            || baseline->resistance_selectors == NULL
            || baseline->resistance_offsets == NULL
            || baseline->resistance_values == NULL
            || baseline->output_masks == NULL
            || baseline->profile_row_capacity == 0U
            || baseline->profile_bacteria_count == 0U
            || baseline->profile_region_count == 0U
            || baseline->profile_age_bucket_count == 0U
            || baseline->drug_count == 0U
            || baseline->resistance_value_count == 0U
            || baseline->inheritance_probability_community < 0.0
            || baseline->inheritance_probability_community > 1.0
            || baseline->inheritance_probability_hospital < 0.0
            || baseline->inheritance_probability_hospital > 1.0
            || baseline->antibiotic_log_odds_per_unit_activity < 0.0
            || !(baseline->max_resistance_level > 0.0)
        )
    ) {
        return SIZE_MAX;
    }

    const uint64_t clearance_base = baseline->seed
        ^ (baseline->timestep * 0x94D049BB133111EBULL)
        ^ (baseline->bacteria * 0x9E3779B97F4A7C15ULL)
        ^ 0x3C6EF372FE94F82BULL;
    const __m512i clearance_base_i = _mm512_set1_epi64(
        (int64_t)clearance_base
    );
    const __m512i global_start_i = _mm512_set1_epi64((int64_t)global_start);
    const __m512i person_multiplier_i = _mm512_set1_epi64(
        (int64_t)0xD1B54A32D192ED03ULL
    );
    const __m512i person_mask_i = _mm512_set1_epi64(
        (int64_t)((1ULL << 31U) - 1U)
    );
    const __m512i treated_person_bit_i = _mm512_set1_epi64(
        (int64_t)(1ULL << 31U)
    );
    const __m512i correction_bit_i = _mm512_set1_epi64(
        (int64_t)(1ULL << 31U)
    );
    const __m512i vaccination_bit_i = _mm512_set1_epi64(
        (int64_t)(1ULL << 30U)
    );
    const __m512i group_mask_i = _mm512_set1_epi64(
        (int64_t)((1ULL << 30U) - 1U)
    );
    const __m512i zero_i = _mm512_setzero_si512();
    const __m512i one_i = _mm512_set1_epi64(1);
    const __m512d zero_d = _mm512_setzero_pd();
    const __m512d one_d = _mm512_set1_pd(1.0);
    const __m512d unit_scale_i = _mm512_set1_pd(
        1.0 / (double)(1ULL << 53)
    );
    const __m512d clearance_probability_i = _mm512_set1_pd(
        baseline->clearance_probability
    );
    uint64_t clearance_probability_bits = 0U;
    memcpy(
        &clearance_probability_bits,
        &baseline->clearance_probability,
        sizeof(clearance_probability_bits)
    );

    uint64_t checksum = baseline->diagnostic_checksum != 0U
        ? *baseline->checksum
        : 0U;
    uint64_t operation_count = baseline->diagnostic_checksum != 0U
        ? *baseline->checksum_operation_count
        : 0U;
    size_t output_count = 0U;
    for (size_t index = 0U; index < 8U; ++index) {
        baseline->stats[index] = 0U;
    }

    for (size_t offset = 0U; offset < count; offset += 8U) {
        const size_t lane_count = count - offset < 8U ? count - offset : 8U;
        const __mmask8 active = lane_count == 8U
            ? (__mmask8)0xFFU
            : (__mmask8)((1U << lane_count) - 1U);
        const __m512i input_streams = _mm512_maskz_loadu_epi64(
            active,
            (const void *)(streams + offset)
        );
        const __m512i input_payloads = _mm512_maskz_loadu_epi64(
            active,
            (const void *)(payloads + offset)
        );
        const __m512i people = _mm512_and_si512(
            input_payloads,
            person_mask_i
        );
        const __m512i metadata = _mm512_srli_epi64(input_payloads, 32);
        const __m512i groups = _mm512_and_si512(metadata, group_mask_i);
        __m512i contexts;
        if (
            (baseline->disruption_tier_count
                & (baseline->disruption_tier_count - 1U)) == 0U
        ) {
            contexts = _mm512_srlv_epi64(
                groups,
                _mm512_set1_epi64((int64_t)__builtin_ctzll(
                    (unsigned long long)baseline->disruption_tier_count
                ))
            );
        } else {
            uint64_t group_lanes[8];
            uint64_t context_lanes[8] = {0U};
            _mm512_storeu_si512((void *)group_lanes, groups);
            for (size_t lane = 0U; lane < lane_count; ++lane) {
                context_lanes[lane] = group_lanes[lane]
                    / baseline->disruption_tier_count;
            }
            contexts = _mm512_loadu_si512((const void *)context_lanes);
        }
        const __mmask8 correction = (__mmask8)(
            active
            & _mm512_cmpneq_epi64_mask(
                _mm512_and_si512(metadata, correction_bit_i),
                zero_i
            )
        );

        __mmask8 accepted = (__mmask8)(active & ~correction);
        if (correction != 0U) {
            const __mmask8 in_hospital = (__mmask8)(
                correction
                & _mm512_cmp_epu64_mask(
                    contexts,
                    _mm512_set1_epi64(
                        (int64_t)baseline->hospital_context_start
                    ),
                    _MM_CMPINT_GE
                )
            );
            const __mmask8 vaccinated = (__mmask8)(
                correction
                & _mm512_cmpneq_epi64_mask(
                    _mm512_and_si512(metadata, vaccination_bit_i),
                    zero_i
                )
            );
            const __m512d base_log_odds = _mm512_mask_i64gather_pd(
                zero_d,
                correction,
                contexts,
                (const void *)baseline->base_microbiome_log_odds_by_context,
                8
            );
            const __m512d disruption = _mm512_mask_i64gather_pd(
                zero_d,
                correction,
                people,
                (const void *)baseline->disruption,
                8
            );
            // Same bounded carriage increment and operation order as cdi::carriage_effect.
            const __m512d limit = _mm512_set1_pd(3.0);
            const __m512d effect = _mm512_div_pd(
                _mm512_mul_pd(limit, disruption), _mm512_add_pd(limit, disruption));
            __m512d log_odds = _mm512_add_pd(base_log_odds, effect);
            const __m512d sanitation = _mm512_mask_mov_pd(
                _mm512_set1_pd(baseline->sanitation_community),
                in_hospital,
                _mm512_set1_pd(baseline->sanitation_hospital)
            );
            log_odds = _mm512_add_pd(log_odds, sanitation);
            log_odds = _mm512_mask_add_pd(
                log_odds,
                vaccinated,
                log_odds,
                _mm512_set1_pd(baseline->vaccinated_log_odds)
            );
            log_odds = _mm512_mask_add_pd(
                log_odds,
                in_hospital,
                log_odds,
                _mm512_set1_pd(baseline->hospital_log_odds)
            );
            double log_odds_lanes[8];
            double probability_lanes[8];
            _mm512_storeu_pd(log_odds_lanes, log_odds);
            amr_v3_acquisition_fast_math_probabilities8(
                log_odds_lanes,
                baseline->special_multiplier,
                probability_lanes
            );
            const __m512d probabilities = _mm512_loadu_pd(probability_lanes);

            const __m512i envelope_indices = _mm512_add_epi64(
                _mm512_mullo_epi64(groups, _mm512_set1_epi64(3)),
                _mm512_set1_epi64(2)
            );
            const __m512d envelopes = _mm512_mask_i64gather_pd(
                zero_d,
                correction,
                envelope_indices,
                (const void *)group_bounds,
                8
            );
            const __m512d thresholds = _mm512_mul_pd(
                _mm512_mul_pd(
                    _mm512_cvtepu64_pd(_mm512_srli_epi64(input_streams, 11)),
                    unit_scale_i
                ),
                envelopes
            );
            accepted = (__mmask8)(
                accepted
                | (
                    correction
                    & _mm512_cmp_pd_mask(thresholds, probabilities, _CMP_LT_OQ)
                )
            );
        }
        if (accepted == 0U) {
            continue;
        }

        const __m512i global_people = _mm512_add_epi64(
            people,
            global_start_i
        );
        const __m512i clearance_draws = amr_v3_splitmix64x8(
            _mm512_xor_si512(
                clearance_base_i,
                _mm512_mullo_epi64(global_people, person_multiplier_i)
            )
        );
        const __m512d clearance_units = _mm512_mul_pd(
            _mm512_cvtepu64_pd(_mm512_srli_epi64(clearance_draws, 11)),
            unit_scale_i
        );
        const __mmask8 cleared = (__mmask8)(
            accepted
            & _mm512_cmp_pd_mask(
                clearance_units,
                clearance_probability_i,
                _CMP_LT_OQ
            )
        );
        __mmask8 treated;
        if (baseline->prepared_person_state != 0U) {
            treated = (__mmask8)(
                accepted
                & _mm512_cmpneq_epi64_mask(
                    _mm512_and_si512(input_payloads, treated_person_bit_i),
                    zero_i
                )
            );
        } else {
            const __m256i locators = _mm512_mask_i64gather_epi32(
                _mm256_setzero_si256(),
                accepted,
                people,
                (const void *)baseline->activity_locators,
                4
            );
            treated = (__mmask8)(
                accepted
                & _mm256_cmpneq_epi32_mask(
                    locators,
                    _mm256_setzero_si256()
                )
            );
        }
        const __m512i current_masks = _mm512_mask_i64gather_epi64(
            zero_i,
            cleared,
            people,
            (const void *)baseline->current_drug_masks,
            8
        );
        const __mmask8 current_drug_cleared = (__mmask8)(
            cleared & _mm512_cmpneq_epi64_mask(current_masks, zero_i)
        );

        baseline->stats[0] += (uint64_t)__builtin_popcount(
            (unsigned int)accepted
        );
        baseline->stats[1] += (uint64_t)__builtin_popcount(
            (unsigned int)treated
        );
        baseline->stats[2] += (uint64_t)__builtin_popcount(
            (unsigned int)cleared
        );
        baseline->stats[3] += (uint64_t)__builtin_popcount(
            (unsigned int)(treated & cleared)
        );
        baseline->stats[4] += (uint64_t)__builtin_popcount(
            (unsigned int)current_drug_cleared
        );

        const __m512i person_bit_indices = _mm512_and_si512(
            people,
            _mm512_set1_epi64(63)
        );
        const __m512i person_bits = _mm512_sllv_epi64(
            one_i,
            person_bit_indices
        );
        const __m512i acquisition_on_drug_words =
            _mm512_mask_i64gather_epi64(
                zero_i,
                accepted,
                _mm512_srli_epi64(people, 6),
                (const void *)baseline->acquisition_on_drug_words,
                8
            );
        const __mmask8 acquisition_on_drug = (__mmask8)(
            accepted
            & _mm512_cmpneq_epi64_mask(
                _mm512_and_si512(acquisition_on_drug_words, person_bits),
                zero_i
            )
        );
        baseline->stats[5] += (uint64_t)__builtin_popcount(
            (unsigned int)acquisition_on_drug
        );

        const __mmask8 survivors = (__mmask8)(accepted & ~cleared);
        const __mmask8 treated_survivors = (__mmask8)(treated & survivors);
        __mmask8 treatment_cleared = 0U;
        uint64_t resolved_masks[8] = {0U};
        uint64_t treatment_checksum_terms[8];
        if (baseline->full_evaluation != 0U && survivors != 0U) {
            uint64_t context_lanes[8];
            _mm512_storeu_si512((void *)context_lanes, contexts);

            const __mmask8 hospital_survivors = (__mmask8)(
                survivors
                & _mm512_cmp_epu64_mask(
                    contexts,
                    _mm512_set1_epi64(
                        (int64_t)baseline->hospital_context_start
                    ),
                    _MM_CMPINT_GE
                )
            );
            const __m512d inheritance_probabilities = _mm512_mask_mov_pd(
                _mm512_set1_pd(
                    baseline->inheritance_probability_community
                ),
                hospital_survivors,
                _mm512_set1_pd(
                    baseline->inheritance_probability_hospital
                )
            );
            const __m512i inheritance_draws = amr_v3_splitmix64x8(
                _mm512_xor_si512(
                    input_streams,
                    _mm512_set1_epi64(
                        (int64_t)0xA4093822299F31D0ULL
                    )
                )
            );
            const __m512d inheritance_units = _mm512_mul_pd(
                _mm512_cvtepu64_pd(_mm512_srli_epi64(inheritance_draws, 11)),
                unit_scale_i
            );
            const __mmask8 inherited = (__mmask8)(
                survivors
                & _mm512_cmp_pd_mask(
                    inheritance_units,
                    inheritance_probabilities,
                    _CMP_LT_OQ
                )
            );
            __m512i sample_draws = amr_v3_splitmix64x8(
                _mm512_xor_si512(
                    input_streams,
                    _mm512_set1_epi64(
                        (int64_t)0x082EFA98EC4E6C89ULL
                    )
                )
            );
            uint64_t profile_slot_lanes[8] = {0U};
            uint64_t fallback_slot_lanes[8] = {0U};
            for (size_t lane = 0U; lane < lane_count; ++lane) {
                const unsigned int lane_bit = 1U << lane;
                if (((unsigned int)inherited & lane_bit) == 0U) {
                    continue;
                }
                const size_t context = (size_t)context_lanes[lane];
                const size_t hospital = (size_t)(
                    context >= baseline->hospital_context_start
                );
                const size_t region = (
                    context / baseline->profile_age_bucket_count
                ) % baseline->profile_region_count;
                profile_slot_lanes[lane] = (
                    (region * 2U + hospital)
                    * baseline->profile_bacteria_count
                ) + (size_t)baseline->bacteria;
                fallback_slot_lanes[lane] = (
                    (region * 2U + (size_t)!hospital)
                    * baseline->profile_bacteria_count
                ) + (size_t)baseline->bacteria;
            }
            __m512i profile_slots = _mm512_loadu_si512(
                (const void *)profile_slot_lanes
            );
            __m512i profile_counts = _mm512_mask_i64gather_epi64(
                zero_i,
                inherited,
                profile_slots,
                (const void *)baseline->profile_lengths,
                8
            );
            const __mmask8 fallback = (__mmask8)(
                inherited
                & _mm512_cmpeq_epi64_mask(profile_counts, zero_i)
            );
            if (fallback != 0U) {
                const __m512i fallback_slots = _mm512_loadu_si512(
                    (const void *)fallback_slot_lanes
                );
                profile_slots = _mm512_mask_mov_epi64(
                    profile_slots,
                    fallback,
                    fallback_slots
                );
                profile_counts = _mm512_mask_i64gather_epi64(
                    profile_counts,
                    fallback,
                    fallback_slots,
                    (const void *)baseline->profile_lengths,
                    8
                );
                sample_draws = _mm512_mask_mov_epi64(
                    sample_draws,
                    fallback,
                    _mm512_rol_epi64(sample_draws, 29)
                );
            }
            const __mmask8 sampled = (__mmask8)(
                inherited
                & _mm512_cmpneq_epi64_mask(profile_counts, zero_i)
            );
            if (sampled != 0U) {
                uint64_t sample_draw_lanes[8];
                uint64_t profile_count_lanes[8];
                uint64_t profile_index_lanes[8] = {0U};
                _mm512_storeu_si512((void *)sample_draw_lanes, sample_draws);
                _mm512_storeu_si512(
                    (void *)profile_count_lanes,
                    profile_counts
                );
                for (size_t lane = 0U; lane < lane_count; ++lane) {
                    if (((unsigned int)sampled & (1U << lane)) != 0U) {
                        profile_index_lanes[lane] = amr_v3_bounded_index(
                            sample_draw_lanes[lane],
                            (size_t)profile_count_lanes[lane]
                        );
                    }
                }
                const __m512i profile_indices = _mm512_add_epi64(
                    _mm512_mullo_epi64(
                        profile_slots,
                        _mm512_set1_epi64(
                            (int64_t)baseline->profile_row_capacity
                        )
                    ),
                    _mm512_loadu_si512((const void *)profile_index_lanes)
                );
                const __m512i sampled_masks = _mm512_and_si512(
                    _mm512_mask_i64gather_epi64(
                        zero_i,
                        sampled,
                        profile_indices,
                        (const void *)baseline->profile_masks,
                        8
                    ),
                    _mm512_set1_epi64(
                        (int64_t)(baseline->known_mechanism_mask
                            & baseline->host_eligible_mask)
                    )
                );
                _mm512_storeu_si512((void *)resolved_masks, sampled_masks);
            }

            const __m512i resolved_mask_values = _mm512_loadu_si512(
                (const void *)resolved_masks
            );
            if (treated_survivors != 0U) {
                const __m256i locator_words =
                    _mm512_mask_i64gather_epi32(
                        _mm256_setzero_si256(),
                        treated_survivors,
                        people,
                        (const void *)baseline->activity_locators,
                        4
                    );
                const __mmask8 valid_locators = (__mmask8)(
                    treated_survivors
                    & _mm256_cmpneq_epi32_mask(
                        locator_words,
                        _mm256_setzero_si256()
                    )
                    & _mm256_cmpneq_epi32_mask(
                        locator_words,
                        _mm256_set1_epi32(-1)
                    )
                );
                if (valid_locators != treated_survivors) {
                    return SIZE_MAX;
                }
                const __m512i locators = _mm512_cvtepu32_epi64(
                    locator_words
                );
                const __m512i exposure_starts = _mm512_and_si512(
                    locators,
                    _mm512_set1_epi64(0x00FFFFFF)
                );
                const __m512i exposure_counts = _mm512_srli_epi64(
                    locators,
                    24
                );
                const __m512i exposure_ends = _mm512_add_epi64(
                    exposure_starts,
                    exposure_counts
                );
                const __mmask8 valid_exposure_ranges = (__mmask8)(
                    treated_survivors
                    & _mm512_cmpneq_epi64_mask(exposure_counts, zero_i)
                    & _mm512_cmp_epu64_mask(
                        exposure_ends,
                        _mm512_set1_epi64(
                            (int64_t)baseline->activity_exposure_count
                        ),
                        _MM_CMPINT_LE
                    )
                );
                if (valid_exposure_ranges != treated_survivors) {
                    return SIZE_MAX;
                }

                uint64_t exposure_count_lanes[8];
                _mm512_storeu_si512(
                    (void *)exposure_count_lanes,
                    exposure_counts
                );
                size_t maximum_exposure_count = 0U;
                for (size_t lane = 0U; lane < lane_count; ++lane) {
                    if (((unsigned int)treated_survivors & (1U << lane)) != 0U
                        && exposure_count_lanes[lane] > maximum_exposure_count) {
                        maximum_exposure_count =
                            (size_t)exposure_count_lanes[lane];
                    }
                }

                __m512d antibiotic_log_odds = zero_d;
                for (size_t exposure_offset = 0U;
                     exposure_offset < maximum_exposure_count;
                     ++exposure_offset) {
                    const __mmask8 active_exposures = (__mmask8)(
                        treated_survivors
                        & _mm512_cmp_epu64_mask(
                            exposure_counts,
                            _mm512_set1_epi64((int64_t)exposure_offset),
                            _MM_CMPINT_GT
                        )
                    );
                    const __m512i exposure_indices = _mm512_add_epi64(
                        exposure_starts,
                        _mm512_set1_epi64((int64_t)exposure_offset)
                    );
                    const __m512i exposure_qword_indices = _mm512_slli_epi64(
                        exposure_indices,
                        1
                    );
                    const __m512d exposure_levels =
                        _mm512_mask_i64gather_pd(
                            zero_d,
                            active_exposures,
                            exposure_qword_indices,
                            (const void *)baseline->activity_exposures,
                            8
                        );
                    const __m512i exposure_drugs =
                        _mm512_mask_i64gather_epi64(
                            zero_i,
                            active_exposures,
                            _mm512_add_epi64(exposure_qword_indices, one_i),
                            (const void *)baseline->activity_exposures,
                            8
                        );
                    const __mmask8 valid_drugs = (__mmask8)(
                        active_exposures
                        & _mm512_cmp_epu64_mask(
                            exposure_drugs,
                            _mm512_set1_epi64((int64_t)baseline->drug_count),
                            _MM_CMPINT_LT
                        )
                    );
                    if (valid_drugs != active_exposures) {
                        return SIZE_MAX;
                    }
                    const __mmask8 level_active = (__mmask8)(
                        active_exposures
                        & _mm512_cmp_pd_mask(
                            exposure_levels,
                            _mm512_set1_pd(0.1),
                            _CMP_GT_OQ
                        )
                    );
                    if (level_active == 0U) {
                        continue;
                    }
                    const __m512d potencies = _mm512_mask_i64gather_pd(
                        zero_d,
                        level_active,
                        exposure_drugs,
                        (const void *)baseline->pair_potency_row,
                        8
                    );
                    const __m512i selectors =
                        _mm512_mask_i64gather_epi64(
                            zero_i,
                            level_active,
                            exposure_drugs,
                            (const void *)baseline->resistance_selectors,
                            8
                        );
                    const __m512i selected = _mm512_and_si512(
                        resolved_mask_values,
                        selectors
                    );
                    const __mmask8 resistance_active = (__mmask8)(
                        level_active
                        & _mm512_cmpneq_epi64_mask(selected, zero_i)
                    );
                    __m512d susceptibilities = one_d;
                    if (resistance_active != 0U) {
                        const __m256i resistance_offset_words =
                            _mm512_mask_i64gather_epi32(
                                _mm256_setzero_si256(),
                                resistance_active,
                                exposure_drugs,
                                (const void *)baseline->resistance_offsets,
                                4
                            );
                        const __m512i resistance_offsets =
                            _mm512_cvtepu32_epi64(resistance_offset_words);
                        uint64_t selected_lanes[8];
                        uint64_t selector_lanes[8];
                        uint64_t compact_lanes[8] = {0U};
                        _mm512_storeu_si512((void *)selected_lanes, selected);
                        _mm512_storeu_si512((void *)selector_lanes, selectors);
                        unsigned int remaining_lanes =
                            (unsigned int)resistance_active;
                        while (remaining_lanes != 0U) {
                            const unsigned int lane = (unsigned int)
                                __builtin_ctz(remaining_lanes);
                            compact_lanes[lane] = _pext_u64(
                                selected_lanes[lane],
                                selector_lanes[lane]
                            );
                            remaining_lanes &= remaining_lanes - 1U;
                        }
                        const __m512i resistance_indices = _mm512_add_epi64(
                            resistance_offsets,
                            _mm512_loadu_si512((const void *)compact_lanes)
                        );
                        const __mmask8 valid_resistance_indices = (__mmask8)(
                            resistance_active
                            & _mm512_cmp_epu64_mask(
                                resistance_indices,
                                _mm512_set1_epi64(
                                    (int64_t)baseline->resistance_value_count
                                ),
                                _MM_CMPINT_LT
                            )
                        );
                        if (valid_resistance_indices != resistance_active) {
                            return SIZE_MAX;
                        }
                        const __m512d resistance_values =
                            _mm512_mask_i64gather_pd(
                                zero_d,
                                resistance_active,
                                resistance_indices,
                                (const void *)baseline->resistance_values,
                                8
                            );
                        const __m512d resistance = _mm512_mul_pd(
                            resistance_values,
                            _mm512_set1_pd(baseline->max_resistance_level)
                        );
                        const __m512d normalized_resistance = _mm512_max_pd(
                            zero_d,
                            _mm512_min_pd(
                                one_d,
                                _mm512_div_pd(
                                    resistance,
                                    _mm512_set1_pd(
                                        baseline->max_resistance_level
                                    )
                                )
                            )
                        );
                        susceptibilities = _mm512_mask_sub_pd(
                            one_d,
                            resistance_active,
                            one_d,
                            normalized_resistance
                        );
                    }
                    const __m512d activity = _mm512_max_pd(
                        zero_d,
                        _mm512_mul_pd(
                            _mm512_mul_pd(potencies, exposure_levels),
                            susceptibilities
                        )
                    );
                    const __mmask8 contributes = (__mmask8)(
                        level_active
                        & _mm512_cmp_pd_mask(
                            activity,
                            _mm512_set1_pd(0.1),
                            _CMP_GT_OQ
                        )
                    );
                    antibiotic_log_odds = _mm512_mask_add_pd(
                        antibiotic_log_odds,
                        contributes,
                        antibiotic_log_odds,
                        _mm512_mul_pd(
                            activity,
                            _mm512_set1_pd(
                                baseline->antibiotic_log_odds_per_unit_activity
                            )
                        )
                    );
                }
                const __mmask8 nonzero_activity = (__mmask8)(
                    treated_survivors
                    & _mm512_cmp_pd_mask(
                        antibiotic_log_odds,
                        zero_d,
                        _CMP_NEQ_OQ
                    )
                );
                __m512d treatment_probabilities = _mm512_set1_pd(
                    baseline->clearance_probability
                );
                if (nonzero_activity != 0U) {
                    __m512d log_odds = _mm512_add_pd(
                        _mm512_set1_pd(baseline->clearance_base_log_odds),
                        antibiotic_log_odds
                    );
                    log_odds = _mm512_add_pd(
                        log_odds,
                        _mm512_set1_pd(baseline->clearance_duration_effect)
                    );
                    const __m512d active_probabilities = _mm512_div_pd(
                        one_d,
                        _mm512_add_pd(
                            one_d,
                            _ZGVeN8v_exp(_mm512_sub_pd(zero_d, log_odds))
                        )
                    );
                    treatment_probabilities = _mm512_mask_mov_pd(
                        treatment_probabilities,
                        nonzero_activity,
                        active_probabilities
                    );
                }
                if (baseline->diagnostic_checksum != 0U) {
                    const __m512i treatment_terms = _mm512_xor_si512(
                        _mm512_castpd_si512(treatment_probabilities),
                        _mm512_rorv_epi64(
                            clearance_draws,
                            _mm512_set1_epi64(
                                (int64_t)(baseline->bacteria % 63U)
                            )
                        )
                    );
                    _mm512_mask_storeu_epi64(
                        (void *)treatment_checksum_terms,
                        treated_survivors,
                        treatment_terms
                    );
                }
                treatment_cleared = (__mmask8)(
                    treated_survivors
                    & _mm512_cmp_pd_mask(
                        clearance_units,
                        treatment_probabilities,
                        _CMP_LT_OQ
                    )
                );
            }
        }
        const __mmask8 output_survivors = (__mmask8)(survivors & ~treatment_cleared);
        __mmask8 output_events = output_survivors;
        baseline->stats[2] += (uint64_t)__builtin_popcount(
            (unsigned int)treatment_cleared
        );
        baseline->stats[6] += (uint64_t)__builtin_popcount(
            (unsigned int)treatment_cleared
        );
        baseline->stats[7] += (uint64_t)__builtin_popcount(
            (unsigned int)output_survivors
        );
        if (treatment_cleared != 0U) {
            const __m512i treatment_current_masks = _mm512_mask_i64gather_epi64(
                zero_i,
                treatment_cleared,
                people,
                (const void *)baseline->current_drug_masks,
                8
            );
            baseline->stats[4] += (uint64_t)__builtin_popcount((unsigned int)(
                treatment_cleared
                & _mm512_cmpneq_epi64_mask(treatment_current_masks, zero_i)
            ));
        }
        __m512i output_metadata_values;
        if (baseline->diagnostic_checksum != 0U) {
            const unsigned int accepted_bits = (unsigned int)accepted;
            const unsigned int treated_survivor_bits =
                (unsigned int)treated_survivors;
            const unsigned int batch_operation_count =
                (unsigned int)__builtin_popcount(accepted_bits)
                + (unsigned int)__builtin_popcount(treated_survivor_bits);
            uint64_t checksum_rotations[8] = {0U};
            uint64_t output_metadata[8] = {0U};
            for (size_t lane = 0U; lane < lane_count; ++lane) {
                const unsigned int lane_bit = 1U << lane;
                if ((accepted_bits & lane_bit) == 0U) {
                    continue;
                }
                const unsigned int lower_lanes = lane_bit - 1U;
                const unsigned int operation_ordinal =
                    (unsigned int)__builtin_popcount(accepted_bits & lower_lanes)
                    + (unsigned int)__builtin_popcount(
                        treated_survivor_bits & lower_lanes
                    );
                checksum_rotations[lane] = (uint64_t)(
                    11U * (batch_operation_count - operation_ordinal - 1U)
                );
                if ((treated_survivor_bits & lane_bit) != 0U) {
                    output_metadata[lane] = 0x80U | (
                        (operation_count + (uint64_t)operation_ordinal + 1U) & 63U
                    );
                }
            }

            const __m512i checksum_terms = _mm512_xor_si512(
                _mm512_set1_epi64((int64_t)clearance_probability_bits),
                _mm512_rorv_epi64(
                    clearance_draws,
                    _mm512_set1_epi64((int64_t)(baseline->bacteria % 63U))
                )
            );
            const __m512i rotated_checksum_terms = _mm512_maskz_mov_epi64(
                accepted,
                _mm512_rolv_epi64(
                    checksum_terms,
                    _mm512_loadu_si512((const void *)checksum_rotations)
                )
            );
            uint64_t checksum_contributions[8];
            _mm512_storeu_si512(
                (void *)checksum_contributions,
                rotated_checksum_terms
            );
            uint64_t checksum_contribution = checksum_contributions[0]
                ^ checksum_contributions[1]
                ^ checksum_contributions[2]
                ^ checksum_contributions[3]
                ^ checksum_contributions[4]
                ^ checksum_contributions[5]
                ^ checksum_contributions[6]
                ^ checksum_contributions[7];
            if (baseline->full_evaluation != 0U) {
                for (size_t lane = 0U; lane < lane_count; ++lane) {
                    if (((unsigned int)treated_survivors & (1U << lane)) == 0U) {
                        continue;
                    }
                    checksum_contribution ^= amr_v3_rotate_left64(
                        treatment_checksum_terms[lane],
                        (unsigned int)(checksum_rotations[lane] + 64U - 11U)
                    );
                }
            }
            checksum = amr_v3_rotate_left64(
                checksum,
                11U * batch_operation_count
            ) ^ checksum_contribution;
            operation_count += (uint64_t)batch_operation_count;
            output_metadata_values = _mm512_loadu_si512(
                (const void *)output_metadata
            );
        } else {
            output_metadata_values = _mm512_maskz_mov_epi64(
                treated_survivors,
                _mm512_set1_epi64(0x80U)
            );
        }

        __m512i output_payloads = _mm512_or_si512(
            people,
            _mm512_or_si512(
                _mm512_slli_epi64(
                    output_metadata_values,
                    32
                ),
                _mm512_slli_epi64(contexts, 40)
            )
        );
        if (__builtin_expect(
            baseline->retain_baseline_cleared_for_observation != 0U,
            0
        )) {
            output_events = accepted;
            output_payloads = _mm512_mask_or_epi64(
                output_payloads,
                cleared,
                output_payloads,
                _mm512_set1_epi64((int64_t)(1ULL << 48U))
            );
        }
        _mm512_mask_compressstoreu_epi64(
            streams + output_count,
            output_events,
            input_streams
        );
        _mm512_mask_compressstoreu_epi64(
            payloads + output_count,
            output_events,
            output_payloads
        );
        if (baseline->full_evaluation != 0U) {
            _mm512_mask_compressstoreu_epi64(
                baseline->output_masks + output_count,
                output_survivors,
                _mm512_loadu_si512((const void *)resolved_masks)
            );
        }
        output_count += (size_t)__builtin_popcount((unsigned int)output_events);
    }

    if (baseline->diagnostic_checksum != 0U) {
        *baseline->checksum = checksum;
        *baseline->checksum_operation_count = operation_count;
    } else {
        *baseline->checksum = 0U;
        *baseline->checksum_operation_count = 0U;
    }
    return output_count;
#else
    (void)streams;
    (void)payloads;
    (void)count;
    (void)group_bounds;
    (void)global_start;
    (void)baseline;
    return SIZE_MAX;
#endif
}

/*
 * Apply the exact duration-zero clearance lower bound before accepted
 * acquisition events are expanded into the full Rust event stream. Payloads
 * enter with a local person in the low 32 bits. Survivors leave with treatment
 * state in bit 39 and the exact-checksum operation position in bits 32-37.
 *
 * The checksum has an extra rotate for every treated survivor, reserving the
 * position of the later mask-dependent clearance term. Rust can XOR that term
 * into the final checksum after all baseline events have been traversed.
 */
size_t amr_v3_prefilter_acquisition_baseline_clearance_avx512(
    uint64_t *streams,
    uint64_t *payloads,
    size_t count,
    const uint32_t *activity_locators,
    const uint64_t *current_drug_masks,
    const uint64_t *acquisition_on_drug_words,
    uint64_t global_start,
    uint64_t seed,
    uint64_t timestep,
    uint32_t bacteria,
    double probability,
    uint64_t *checksum,
    uint64_t *checksum_operation_count,
    uint64_t *stats
) {
#if defined(__linux__) && defined(__x86_64__)
    if (
        streams == NULL
        || payloads == NULL
        || activity_locators == NULL
        || current_drug_masks == NULL
        || acquisition_on_drug_words == NULL
        || checksum == NULL
        || checksum_operation_count == NULL
        || stats == NULL
        || probability < 0.0
        || probability > 1.0
        || bacteria >= 64U
    ) {
        return SIZE_MAX;
    }

    const uint64_t clearance_base = seed
        ^ (timestep * 0x94D049BB133111EBULL)
        ^ ((uint64_t)bacteria * 0x9E3779B97F4A7C15ULL)
        ^ 0x3C6EF372FE94F82BULL;
    const __m512i clearance_base_i = _mm512_set1_epi64((int64_t)clearance_base);
    const __m512i global_start_i = _mm512_set1_epi64((int64_t)global_start);
    const __m512i person_multiplier_i = _mm512_set1_epi64(
        (int64_t)0xD1B54A32D192ED03ULL
    );
    const __m512i person_mask_i = _mm512_set1_epi64((int64_t)UINT32_MAX);
    const __m512i zero_i = _mm512_setzero_si512();
    const __m512d unit_scale = _mm512_set1_pd(1.0 / (double)(1ULL << 53));
    const __m512d probability_i = _mm512_set1_pd(probability);
    uint64_t probability_bits = 0U;
    memcpy(&probability_bits, &probability, sizeof(probability_bits));

    uint64_t state = *checksum;
    uint64_t operation_count = *checksum_operation_count;
    size_t output_count = 0U;
    size_t offset = 0U;
    stats[0] = 0U;
    stats[1] = 0U;
    stats[2] = 0U;
    stats[3] = 0U;
    stats[4] = 0U;
    stats[5] = 0U;

    for (; offset + 8U <= count; offset += 8U) {
        const __m512i input_payloads = _mm512_loadu_si512(
            (const void *)(payloads + offset)
        );
        const __m512i people = _mm512_and_si512(input_payloads, person_mask_i);
        const __m512i global_people = _mm512_add_epi64(people, global_start_i);
        const __m512i draws = amr_v3_splitmix64x8(_mm512_xor_si512(
            clearance_base_i,
            _mm512_mullo_epi64(global_people, person_multiplier_i)
        ));
        const __m512d units = _mm512_mul_pd(
            _mm512_cvtepu64_pd(_mm512_srli_epi64(draws, 11)),
            unit_scale
        );
        const __mmask8 cleared = _mm512_cmp_pd_mask(
            units,
            probability_i,
            _CMP_LT_OQ
        );
        const __m256i locators = _mm512_i64gather_epi32(
            people,
            (const void *)activity_locators,
            4
        );
        const __mmask8 treated = _mm256_cmpneq_epi32_mask(
            locators,
            _mm256_setzero_si256()
        );
        const __m512i current_masks = _mm512_mask_i64gather_epi64(
            zero_i,
            cleared,
            people,
            (const void *)current_drug_masks,
            8
        );
        const __mmask8 current_drug_cleared = (__mmask8)(
            cleared
            & _mm512_cmpneq_epi64_mask(current_masks, zero_i)
        );
        stats[0] += (uint64_t)__builtin_popcount((unsigned int)treated);
        stats[1] += (uint64_t)__builtin_popcount((unsigned int)cleared);
        stats[2] += (uint64_t)__builtin_popcount((unsigned int)(treated & cleared));
        stats[3] += (uint64_t)__builtin_popcount((unsigned int)current_drug_cleared);

        uint64_t person_lanes[8];
        uint64_t draw_lanes[8];
        _mm512_storeu_si512((void *)person_lanes, people);
        _mm512_storeu_si512((void *)draw_lanes, draws);
        for (size_t lane = 0U; lane < 8U; ++lane) {
            const unsigned int lane_bit = 1U << lane;
            const size_t person = (size_t)person_lanes[lane];
            stats[4] += (acquisition_on_drug_words[person / 64U]
                >> (person % 64U)) & 1U;
            const uint64_t term = probability_bits
                ^ amr_v3_rotate_right64(draw_lanes[lane], bacteria % 63U);
            state = amr_v3_rotate_left64(state, 11U) ^ term;
            operation_count += 1U;
            if (((unsigned int)cleared & lane_bit) != 0U) {
                continue;
            }

            uint8_t metadata = 0U;
            if (((unsigned int)treated & lane_bit) != 0U) {
                metadata = (uint8_t)(0x80U | (operation_count & 63U));
                state = amr_v3_rotate_left64(state, 11U);
                operation_count += 1U;
            }
            streams[output_count] = streams[offset + lane];
            payloads[output_count] = person_lanes[lane]
                | ((uint64_t)metadata << 32U);
            output_count += 1U;
        }
    }

    for (; offset < count; ++offset) {
        const uint32_t person = (uint32_t)payloads[offset];
        const uint64_t global_person = global_start + (uint64_t)person;
        const uint64_t draw = amr_v3_splitmix64(
            clearance_base
            ^ (global_person * 0xD1B54A32D192ED03ULL)
        );
        const int treated = activity_locators[person] != 0U;
        const int cleared = ((double)(draw >> 11) * (1.0 / (double)(1ULL << 53)))
            < probability;
        stats[0] += (uint64_t)treated;
        stats[1] += (uint64_t)cleared;
        stats[2] += (uint64_t)(treated && cleared);
        stats[3] += (uint64_t)(cleared && current_drug_masks[person] != 0U);
        stats[4] += (acquisition_on_drug_words[person / 64U]
            >> (person % 64U)) & 1U;

        const uint64_t term = probability_bits
            ^ amr_v3_rotate_right64(draw, bacteria % 63U);
        state = amr_v3_rotate_left64(state, 11U) ^ term;
        operation_count += 1U;
        if (cleared) {
            continue;
        }

        uint8_t metadata = 0U;
        if (treated) {
            metadata = (uint8_t)(0x80U | (operation_count & 63U));
            state = amr_v3_rotate_left64(state, 11U);
            operation_count += 1U;
        }
        streams[output_count] = streams[offset];
        payloads[output_count] = (uint64_t)person | ((uint64_t)metadata << 32U);
        output_count += 1U;
    }

    *checksum = state;
    *checksum_operation_count = operation_count;
    return output_count;
#else
    (void)streams;
    (void)payloads;
    (void)count;
    (void)activity_locators;
    (void)current_drug_masks;
    (void)acquisition_on_drug_words;
    (void)global_start;
    (void)seed;
    (void)timestep;
    (void)bacteria;
    (void)probability;
    (void)checksum;
    (void)checksum_operation_count;
    (void)stats;
    return SIZE_MAX;
#endif
}
