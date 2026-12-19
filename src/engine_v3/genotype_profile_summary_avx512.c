#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>

#if defined(__clang__)
#pragma clang fp contract(off)
#endif

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
uint64_t amr_v3_collect_genotype_profile_summary_avx512(
    const double *profiles,
    const uint64_t *counts,
    size_t profile_count,
    size_t drug_count,
    double *sum_by_drug,
    uint64_t *positive_by_drug
) {
    if (
        profiles == NULL
        || counts == NULL
        || sum_by_drug == NULL
        || positive_by_drug == NULL
    ) {
        return 0U;
    }

    const __m512d zero = _mm512_setzero_pd();
    uint64_t positive_records = 0U;
    for (size_t profile = 0; profile < profile_count; ++profile) {
        const uint64_t count = counts[profile];
        if (count == 0U) {
            continue;
        }

        const double *values = profiles + profile * drug_count;
        const __m512d count_pd = _mm512_set1_pd((double)count);
        const __m512i count_u64 = _mm512_set1_epi64((long long)count);
        __mmask8 profile_positive = 0U;
        size_t drug = 0U;
        for (; drug + 8U <= drug_count; drug += 8U) {
            const __m512d value = _mm512_loadu_pd(values + drug);
            const __m512d product = _mm512_mul_pd(value, count_pd);
            const __m512d sum = _mm512_add_pd(
                _mm512_loadu_pd(sum_by_drug + drug),
                product
            );
            _mm512_storeu_pd(sum_by_drug + drug, sum);

            const __mmask8 positive = _mm512_cmp_pd_mask(value, zero, _CMP_GT_OQ);
            profile_positive |= positive;
            const __m512i old_positive = _mm512_loadu_si512(
                (const void *)(positive_by_drug + drug)
            );
            const __m512i new_positive = _mm512_mask_add_epi64(
                old_positive,
                positive,
                old_positive,
                count_u64
            );
            _mm512_storeu_si512((void *)(positive_by_drug + drug), new_positive);
        }

        if (drug < drug_count) {
            const __mmask8 lanes = (__mmask8)((1U << (drug_count - drug)) - 1U);
            const __m512d value = _mm512_maskz_loadu_pd(lanes, values + drug);
            const __m512d product = _mm512_mul_pd(value, count_pd);
            const __m512d sum = _mm512_add_pd(
                _mm512_maskz_loadu_pd(lanes, sum_by_drug + drug),
                product
            );
            _mm512_mask_storeu_pd(sum_by_drug + drug, lanes, sum);

            const __mmask8 positive = lanes
                & _mm512_cmp_pd_mask(value, zero, _CMP_GT_OQ);
            profile_positive |= positive;
            const __m512i old_positive = _mm512_maskz_loadu_epi64(
                lanes,
                positive_by_drug + drug
            );
            const __m512i new_positive = _mm512_mask_add_epi64(
                old_positive,
                positive,
                old_positive,
                count_u64
            );
            _mm512_mask_storeu_epi64(
                positive_by_drug + drug,
                lanes,
                new_positive
            );
        }
        if (profile_positive != 0U) {
            positive_records += count;
        }
    }
    return positive_records;
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
uint64_t amr_v3_collect_genotype_profile_detail_avx512(
    const double *profiles,
    const uint64_t *counts,
    const uint64_t *nonzero_lanes,
    size_t profile_count,
    size_t drug_count,
    uint64_t record_count,
    const double *potency_by_drug,
    const double *mic_baseline_by_drug,
    const double *mic_lt2_threshold_by_drug,
    double *sum_by_drug,
    uint64_t *positive_by_drug,
    double *mic_sum_by_drug,
    uint64_t *mic_lt2_by_drug
) {
    if (
        profiles == NULL
        || counts == NULL
        || nonzero_lanes == NULL
        || potency_by_drug == NULL
        || mic_baseline_by_drug == NULL
        || mic_lt2_threshold_by_drug == NULL
        || sum_by_drug == NULL
        || positive_by_drug == NULL
        || mic_sum_by_drug == NULL
        || mic_lt2_by_drug == NULL
    ) {
        return 0U;
    }

    const __m512d zero = _mm512_setzero_pd();
    const __m512d one = _mm512_set1_pd(1.0);
    const __m512d potency_epsilon = _mm512_set1_pd(1.0e-9);
    const __m512d susceptible_floor = _mm512_set1_pd(1.0e-6);
    const __m512d unbounded_mic = _mm512_set1_pd(1.0e12);
    const __m512d record_count_pd = _mm512_set1_pd((double)record_count);
    const __m512i record_count_u64 = _mm512_set1_epi64((long long)record_count);

    size_t drug = 0U;
    for (; drug + 8U <= drug_count; drug += 8U) {
        const __m512d baseline = _mm512_loadu_pd(mic_baseline_by_drug + drug);
        _mm512_storeu_pd(
            mic_sum_by_drug + drug,
            _mm512_mul_pd(baseline, record_count_pd)
        );
        const __m512d threshold = _mm512_loadu_pd(mic_lt2_threshold_by_drug + drug);
        const __mmask8 baseline_lt2 = _mm512_cmp_pd_mask(zero, threshold, _CMP_LT_OQ);
        _mm512_storeu_si512(
            (void *)(mic_lt2_by_drug + drug),
            _mm512_maskz_mov_epi64(baseline_lt2, record_count_u64)
        );
    }
    if (drug < drug_count) {
        const __mmask8 lanes = (__mmask8)((1U << (drug_count - drug)) - 1U);
        const __m512d baseline = _mm512_maskz_loadu_pd(lanes, mic_baseline_by_drug + drug);
        _mm512_mask_storeu_pd(
            mic_sum_by_drug + drug,
            lanes,
            _mm512_mul_pd(baseline, record_count_pd)
        );
        const __m512d threshold = _mm512_maskz_loadu_pd(
            lanes,
            mic_lt2_threshold_by_drug + drug
        );
        const __mmask8 baseline_lt2 = lanes
            & _mm512_cmp_pd_mask(zero, threshold, _CMP_LT_OQ);
        _mm512_mask_storeu_epi64(
            mic_lt2_by_drug + drug,
            lanes,
            _mm512_maskz_mov_epi64(baseline_lt2, record_count_u64)
        );
    }

    uint64_t positive_records = 0U;
    for (size_t profile = 0; profile < profile_count; ++profile) {
        const uint64_t count = counts[profile];
        if (count == 0U) {
            continue;
        }

        const double *values = profiles + profile * drug_count;
        const uint64_t nonzero = nonzero_lanes[profile];
        const __m512d count_pd = _mm512_set1_pd((double)count);
        const __m512i count_u64 = _mm512_set1_epi64((long long)count);
        __mmask8 profile_positive = 0U;
        drug = 0U;
        for (; drug + 8U <= drug_count; drug += 8U) {
            const __m512d value = _mm512_loadu_pd(values + drug);
            const __m512d product = _mm512_mul_pd(value, count_pd);
            const __m512d sum = _mm512_add_pd(
                _mm512_loadu_pd(sum_by_drug + drug),
                product
            );
            _mm512_storeu_pd(sum_by_drug + drug, sum);

            const __mmask8 positive = _mm512_cmp_pd_mask(value, zero, _CMP_GT_OQ);
            profile_positive |= positive;
            const __m512i old_positive = _mm512_loadu_si512(
                (const void *)(positive_by_drug + drug)
            );
            const __m512i new_positive = _mm512_mask_add_epi64(
                old_positive,
                positive,
                old_positive,
                count_u64
            );
            _mm512_storeu_si512((void *)(positive_by_drug + drug), new_positive);

            const __mmask8 detail_lanes = positive
                & (__mmask8)((nonzero >> drug) & 0xFFU);
            if (detail_lanes != 0U) {
                const __m512d potency = _mm512_loadu_pd(potency_by_drug + drug);
                const __m512d baseline = _mm512_loadu_pd(mic_baseline_by_drug + drug);
                const __m512d susceptible = _mm512_max_pd(
                    susceptible_floor,
                    _mm512_min_pd(one, _mm512_sub_pd(one, value))
                );
                const __m512d denominator = _mm512_mul_pd(susceptible, potency);
                const __mmask8 low_potency = detail_lanes
                    & _mm512_cmp_pd_mask(potency, potency_epsilon, _CMP_LE_OQ);
                const __mmask8 finite_mic = detail_lanes & (__mmask8)~low_potency;
                __m512d mic = _mm512_mask_div_pd(zero, finite_mic, one, denominator);
                mic = _mm512_mask_mov_pd(mic, low_potency, unbounded_mic);
                const __m512d delta = _mm512_mul_pd(
                    _mm512_sub_pd(mic, baseline),
                    count_pd
                );
                const __m512d old_mic = _mm512_loadu_pd(mic_sum_by_drug + drug);
                _mm512_storeu_pd(
                    mic_sum_by_drug + drug,
                    _mm512_mask_add_pd(old_mic, detail_lanes, old_mic, delta)
                );

                const __m512d threshold = _mm512_loadu_pd(
                    mic_lt2_threshold_by_drug + drug
                );
                const __mmask8 baseline_lt2 = detail_lanes
                    & _mm512_cmp_pd_mask(zero, threshold, _CMP_LT_OQ);
                const __mmask8 current_lt2 = detail_lanes
                    & _mm512_cmp_pd_mask(value, threshold, _CMP_LT_OQ);
                const __mmask8 add_lt2 = current_lt2 & (__mmask8)~baseline_lt2;
                const __mmask8 remove_lt2 = baseline_lt2 & (__mmask8)~current_lt2;
                const __m512i old_lt2 = _mm512_loadu_si512(
                    (const void *)(mic_lt2_by_drug + drug)
                );
                const __m512i added_lt2 = _mm512_mask_add_epi64(
                    old_lt2,
                    add_lt2,
                    old_lt2,
                    count_u64
                );
                _mm512_storeu_si512(
                    (void *)(mic_lt2_by_drug + drug),
                    _mm512_mask_sub_epi64(
                        added_lt2,
                        remove_lt2,
                        added_lt2,
                        count_u64
                    )
                );
            }
        }

        if (drug < drug_count) {
            const __mmask8 lanes = (__mmask8)((1U << (drug_count - drug)) - 1U);
            const __m512d value = _mm512_maskz_loadu_pd(lanes, values + drug);
            const __m512d product = _mm512_mul_pd(value, count_pd);
            const __m512d sum = _mm512_add_pd(
                _mm512_maskz_loadu_pd(lanes, sum_by_drug + drug),
                product
            );
            _mm512_mask_storeu_pd(sum_by_drug + drug, lanes, sum);

            const __mmask8 positive = lanes
                & _mm512_cmp_pd_mask(value, zero, _CMP_GT_OQ);
            profile_positive |= positive;
            const __m512i old_positive = _mm512_maskz_loadu_epi64(
                lanes,
                positive_by_drug + drug
            );
            const __m512i new_positive = _mm512_mask_add_epi64(
                old_positive,
                positive,
                old_positive,
                count_u64
            );
            _mm512_mask_storeu_epi64(
                positive_by_drug + drug,
                lanes,
                new_positive
            );

            const __mmask8 detail_lanes = positive
                & (__mmask8)((nonzero >> drug) & 0xFFU);
            if (detail_lanes != 0U) {
                const __m512d potency = _mm512_maskz_loadu_pd(
                    lanes,
                    potency_by_drug + drug
                );
                const __m512d baseline = _mm512_maskz_loadu_pd(
                    lanes,
                    mic_baseline_by_drug + drug
                );
                const __m512d susceptible = _mm512_max_pd(
                    susceptible_floor,
                    _mm512_min_pd(one, _mm512_sub_pd(one, value))
                );
                const __m512d denominator = _mm512_mul_pd(susceptible, potency);
                const __mmask8 low_potency = detail_lanes
                    & _mm512_cmp_pd_mask(potency, potency_epsilon, _CMP_LE_OQ);
                const __mmask8 finite_mic = detail_lanes & (__mmask8)~low_potency;
                __m512d mic = _mm512_mask_div_pd(zero, finite_mic, one, denominator);
                mic = _mm512_mask_mov_pd(mic, low_potency, unbounded_mic);
                const __m512d delta = _mm512_mul_pd(
                    _mm512_sub_pd(mic, baseline),
                    count_pd
                );
                const __m512d old_mic = _mm512_maskz_loadu_pd(
                    lanes,
                    mic_sum_by_drug + drug
                );
                _mm512_mask_storeu_pd(
                    mic_sum_by_drug + drug,
                    lanes,
                    _mm512_mask_add_pd(old_mic, detail_lanes, old_mic, delta)
                );

                const __m512d threshold = _mm512_maskz_loadu_pd(
                    lanes,
                    mic_lt2_threshold_by_drug + drug
                );
                const __mmask8 baseline_lt2 = detail_lanes
                    & _mm512_cmp_pd_mask(zero, threshold, _CMP_LT_OQ);
                const __mmask8 current_lt2 = detail_lanes
                    & _mm512_cmp_pd_mask(value, threshold, _CMP_LT_OQ);
                const __mmask8 add_lt2 = current_lt2 & (__mmask8)~baseline_lt2;
                const __mmask8 remove_lt2 = baseline_lt2 & (__mmask8)~current_lt2;
                const __m512i old_lt2 = _mm512_maskz_loadu_epi64(
                    lanes,
                    mic_lt2_by_drug + drug
                );
                const __m512i added_lt2 = _mm512_mask_add_epi64(
                    old_lt2,
                    add_lt2,
                    old_lt2,
                    count_u64
                );
                _mm512_mask_storeu_epi64(
                    mic_lt2_by_drug + drug,
                    lanes,
                    _mm512_mask_sub_epi64(
                        added_lt2,
                        remove_lt2,
                        added_lt2,
                        count_u64
                    )
                );
            }
        }
        if (profile_positive != 0U) {
            positive_records += count;
        }
    }
    return positive_records;
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
uint64_t amr_v3_collect_compact_microbiome_profile_summary_avx512(
    const uint16_t *compact_profiles,
    const uint32_t *lookup_offsets,
    const double *lookup_values,
    const uint64_t *counts,
    size_t profile_count,
    size_t drug_count,
    double *sum_by_drug,
    uint64_t *positive_by_drug
) {
    if (
        compact_profiles == NULL
        || lookup_offsets == NULL
        || lookup_values == NULL
        || counts == NULL
        || sum_by_drug == NULL
        || positive_by_drug == NULL
    ) {
        return 0U;
    }

    const __m512d zero = _mm512_setzero_pd();
    uint64_t positive_records = 0U;
    for (size_t profile = 0; profile < profile_count; ++profile) {
        const uint64_t count = counts[profile];
        if (count == 0U) {
            continue;
        }

        const uint16_t *compact = compact_profiles + profile * drug_count;
        const __m512d count_pd = _mm512_set1_pd((double)count);
        const __m512i count_u64 = _mm512_set1_epi64((long long)count);
        __mmask8 profile_positive = 0U;
        size_t drug = 0U;
        for (; drug + 8U <= drug_count; drug += 8U) {
            const __m128i compact_u16 = _mm_loadu_si128(
                (const __m128i *)(compact + drug)
            );
            const __m256i compact_u32 = _mm256_cvtepu16_epi32(compact_u16);
            const __m256i offsets = _mm256_loadu_si256(
                (const __m256i *)(lookup_offsets + drug)
            );
            const __m256i indices = _mm256_add_epi32(offsets, compact_u32);
            const __m512d value = _mm512_i32gather_pd(indices, lookup_values, 8);
            const __m512d product = _mm512_mul_pd(value, count_pd);
            const __m512d sum = _mm512_add_pd(
                _mm512_loadu_pd(sum_by_drug + drug),
                product
            );
            _mm512_storeu_pd(sum_by_drug + drug, sum);

            const __mmask8 positive = _mm512_cmp_pd_mask(value, zero, _CMP_GT_OQ);
            profile_positive |= positive;
            const __m512i old_positive = _mm512_loadu_si512(
                (const void *)(positive_by_drug + drug)
            );
            const __m512i new_positive = _mm512_mask_add_epi64(
                old_positive,
                positive,
                old_positive,
                count_u64
            );
            _mm512_storeu_si512((void *)(positive_by_drug + drug), new_positive);
        }

        if (drug < drug_count) {
            const __mmask8 lanes = (__mmask8)((1U << (drug_count - drug)) - 1U);
            const __m128i compact_u16 = _mm_maskz_loadu_epi16(lanes, compact + drug);
            const __m256i compact_u32 = _mm256_cvtepu16_epi32(compact_u16);
            const __m256i offsets = _mm256_maskz_loadu_epi32(
                lanes,
                lookup_offsets + drug
            );
            const __m256i indices = _mm256_add_epi32(offsets, compact_u32);
            const __m512d value = _mm512_mask_i32gather_pd(
                zero,
                lanes,
                indices,
                lookup_values,
                8
            );
            const __m512d product = _mm512_mul_pd(value, count_pd);
            const __m512d sum = _mm512_add_pd(
                _mm512_maskz_loadu_pd(lanes, sum_by_drug + drug),
                product
            );
            _mm512_mask_storeu_pd(sum_by_drug + drug, lanes, sum);

            const __mmask8 positive = lanes
                & _mm512_cmp_pd_mask(value, zero, _CMP_GT_OQ);
            profile_positive |= positive;
            const __m512i old_positive = _mm512_maskz_loadu_epi64(
                lanes,
                positive_by_drug + drug
            );
            const __m512i new_positive = _mm512_mask_add_epi64(
                old_positive,
                positive,
                old_positive,
                count_u64
            );
            _mm512_mask_storeu_epi64(
                positive_by_drug + drug,
                lanes,
                new_positive
            );
        }
        if (profile_positive != 0U) {
            positive_records += count;
        }
    }
    return positive_records;
}

#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
uint64_t amr_v3_collect_compact_microbiome_profile_detail_avx512(
    const uint16_t *compact_profiles,
    const uint32_t *lookup_offsets,
    const double *lookup_values,
    const uint64_t *counts,
    size_t profile_count,
    size_t drug_count,
    double majority_threshold_normalized,
    double *sum_by_drug,
    uint64_t *positive_by_drug,
    uint64_t *majority_records_out
) {
    if (
        compact_profiles == NULL
        || lookup_offsets == NULL
        || lookup_values == NULL
        || counts == NULL
        || sum_by_drug == NULL
        || positive_by_drug == NULL
        || majority_records_out == NULL
    ) {
        return 0U;
    }

    const __m512d zero = _mm512_setzero_pd();
    const __m512d majority_threshold = _mm512_set1_pd(
        majority_threshold_normalized
    );
    uint64_t positive_records = 0U;
    uint64_t majority_records = 0U;
    for (size_t profile = 0; profile < profile_count; ++profile) {
        const uint64_t count = counts[profile];
        if (count == 0U) {
            continue;
        }

        const uint16_t *compact = compact_profiles + profile * drug_count;
        const __m512d count_pd = _mm512_set1_pd((double)count);
        const __m512i count_u64 = _mm512_set1_epi64((long long)count);
        __mmask8 profile_positive = 0U;
        __mmask8 profile_majority = 0U;
        size_t drug = 0U;
        for (; drug + 8U <= drug_count; drug += 8U) {
            const __m128i compact_u16 = _mm_loadu_si128(
                (const __m128i *)(compact + drug)
            );
            const __m256i compact_u32 = _mm256_cvtepu16_epi32(compact_u16);
            const __m256i offsets = _mm256_loadu_si256(
                (const __m256i *)(lookup_offsets + drug)
            );
            const __m256i indices = _mm256_add_epi32(offsets, compact_u32);
            const __m512d value = _mm512_i32gather_pd(indices, lookup_values, 8);
            const __m512d product = _mm512_mul_pd(value, count_pd);
            const __m512d sum = _mm512_add_pd(
                _mm512_loadu_pd(sum_by_drug + drug),
                product
            );
            _mm512_storeu_pd(sum_by_drug + drug, sum);

            const __mmask8 positive = _mm512_cmp_pd_mask(
                value,
                zero,
                _CMP_GT_OQ
            );
            profile_positive |= positive;
            profile_majority |= positive
                & _mm512_cmp_pd_mask(
                    value,
                    majority_threshold,
                    _CMP_GE_OQ
                );
            const __m512i old_positive = _mm512_loadu_si512(
                (const void *)(positive_by_drug + drug)
            );
            const __m512i new_positive = _mm512_mask_add_epi64(
                old_positive,
                positive,
                old_positive,
                count_u64
            );
            _mm512_storeu_si512((void *)(positive_by_drug + drug), new_positive);
        }

        if (drug < drug_count) {
            const __mmask8 lanes = (__mmask8)((1U << (drug_count - drug)) - 1U);
            const __m128i compact_u16 = _mm_maskz_loadu_epi16(
                lanes,
                compact + drug
            );
            const __m256i compact_u32 = _mm256_cvtepu16_epi32(compact_u16);
            const __m256i offsets = _mm256_maskz_loadu_epi32(
                lanes,
                lookup_offsets + drug
            );
            const __m256i indices = _mm256_add_epi32(offsets, compact_u32);
            const __m512d value = _mm512_mask_i32gather_pd(
                zero,
                lanes,
                indices,
                lookup_values,
                8
            );
            const __m512d product = _mm512_mul_pd(value, count_pd);
            const __m512d sum = _mm512_add_pd(
                _mm512_maskz_loadu_pd(lanes, sum_by_drug + drug),
                product
            );
            _mm512_mask_storeu_pd(sum_by_drug + drug, lanes, sum);

            const __mmask8 positive = lanes
                & _mm512_cmp_pd_mask(value, zero, _CMP_GT_OQ);
            profile_positive |= positive;
            profile_majority |= positive
                & _mm512_cmp_pd_mask(
                    value,
                    majority_threshold,
                    _CMP_GE_OQ
                );
            const __m512i old_positive = _mm512_maskz_loadu_epi64(
                lanes,
                positive_by_drug + drug
            );
            const __m512i new_positive = _mm512_mask_add_epi64(
                old_positive,
                positive,
                old_positive,
                count_u64
            );
            _mm512_mask_storeu_epi64(
                positive_by_drug + drug,
                lanes,
                new_positive
            );
        }
        if (profile_positive != 0U) {
            positive_records += count;
        }
        if (profile_majority != 0U) {
            majority_records += count;
        }
    }
    *majority_records_out = majority_records;
    return positive_records;
}
