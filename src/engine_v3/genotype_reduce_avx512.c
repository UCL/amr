#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>

void amr_v3_reduce_genotype_summaries_avx512(
    const double *slot_sum,
    const uint64_t *slot_positive,
    size_t worker_count,
    size_t cell_count,
    size_t start,
    size_t end,
    double *global_sum,
    uint64_t *global_positive
) {
    if (
        slot_sum == NULL
        || slot_positive == NULL
        || global_sum == NULL
        || global_positive == NULL
        || start > end
        || end > cell_count
    ) {
        return;
    }

    size_t cell = start;
    for (; cell + 8U <= end; cell += 8U) {
        __m512d sum = _mm512_setzero_pd();
        __m512i positive = _mm512_setzero_si512();
        for (size_t worker = 0U; worker < worker_count; ++worker) {
            const size_t offset = worker * cell_count + cell;
            sum = _mm512_add_pd(sum, _mm512_loadu_pd(slot_sum + offset));
            positive = _mm512_add_epi64(
                positive,
                _mm512_loadu_si512((const void *)(slot_positive + offset))
            );
        }
        _mm512_storeu_pd(global_sum + cell, sum);
        _mm512_storeu_si512((void *)(global_positive + cell), positive);
    }

    for (; cell < end; ++cell) {
        double sum = 0.0;
        uint64_t positive = 0U;
        for (size_t worker = 0U; worker < worker_count; ++worker) {
            const size_t offset = worker * cell_count + cell;
            sum += slot_sum[offset];
            positive += slot_positive[offset];
        }
        global_sum[cell] = sum;
        global_positive[cell] = positive;
    }
}

void amr_v3_reduce_f64_summary_rows_avx512(
    const double *slot_values,
    size_t worker_count,
    size_t row_stride,
    size_t value_count,
    size_t start,
    size_t end,
    double *global_values
) {
    if (
        slot_values == NULL
        || global_values == NULL
        || row_stride < value_count
        || start > end
        || end > value_count
    ) {
        return;
    }

    size_t cell = start;
    for (; cell + 8U <= end; cell += 8U) {
        __m512d sum = _mm512_setzero_pd();
        for (size_t worker = 0U; worker < worker_count; ++worker) {
            const size_t offset = worker * row_stride + cell;
            sum = _mm512_add_pd(sum, _mm512_loadu_pd(slot_values + offset));
        }
        _mm512_storeu_pd(global_values + cell, sum);
    }

    for (; cell < end; ++cell) {
        double sum = 0.0;
        for (size_t worker = 0U; worker < worker_count; ++worker) {
            sum += slot_values[worker * row_stride + cell];
        }
        global_values[cell] = sum;
    }
}
