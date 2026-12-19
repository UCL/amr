#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

void amr_v3_reconcile_infection_carriage_avx512(
    const uint32_t *persons,
    uint8_t *clinical_flags,
    const double *levels,
    size_t len,
    const uint64_t *bacteria_masks_by_person,
    uint64_t bacteria_bit,
    double eps,
    int64_t *deltas_out) {
    const uint64_t carrier_bytes = UINT64_C(0x8080808080808080);
    const uint64_t resistance_bytes = UINT64_C(0x4040404040404040);
    const uint64_t low_bytes = UINT64_C(0x0101010101010101);
    const __m512i bacteria_bits = _mm512_set1_epi64((int64_t)bacteria_bit);
    const __m512d eps_lanes = _mm512_set1_pd(eps);
    int64_t carrier_delta = 0;
    int64_t resistant_carrier_delta = 0;
    size_t record = 0;

    for (; record + 8 <= len; record += 8) {
        const __m256i person_indices =
            _mm256_loadu_si256((const __m256i *)(persons + record));
        const __m512i occupancy = _mm512_i32gather_epi64(
            person_indices,
            bacteria_masks_by_person,
            8);
        const uint32_t carrier_lanes =
            (uint32_t)_mm512_test_epi64_mask(occupancy, bacteria_bits);
        // Official 13e99a3 counts only records with level strictly above
        // INFECTION_EPS; the flag rewrite below stays ungated, only the stock
        // deltas are restricted to currently active records.
        const __m512d level_lanes = _mm512_loadu_pd(levels + record);
        const uint32_t active_lanes =
            (uint32_t)_mm512_cmp_pd_mask(level_lanes, eps_lanes, _CMP_GT_OQ);

        uint64_t packed_flags;
        memcpy(&packed_flags, clinical_flags + record, sizeof(packed_flags));
        const uint32_t old_carrier_lanes =
            (uint32_t)_pext_u64(packed_flags, carrier_bytes);
        const uint32_t resistant_lanes =
            (uint32_t)_pext_u64(packed_flags, resistance_bytes);
        const uint32_t added =
            carrier_lanes & ~old_carrier_lanes & active_lanes & UINT32_C(0xff);
        const uint32_t removed =
            old_carrier_lanes & ~carrier_lanes & active_lanes & UINT32_C(0xff);

        carrier_delta +=
            (int64_t)__builtin_popcount(added) - (int64_t)__builtin_popcount(removed);
        resistant_carrier_delta +=
            (int64_t)__builtin_popcount(added & resistant_lanes) -
            (int64_t)__builtin_popcount(removed & resistant_lanes);

        const uint64_t next_carrier_bytes =
            _pdep_u64((uint64_t)carrier_lanes, low_bytes) << 7;
        packed_flags = (packed_flags & ~carrier_bytes) | next_carrier_bytes;
        memcpy(clinical_flags + record, &packed_flags, sizeof(packed_flags));
    }

    for (; record < len; ++record) {
        const uint8_t old_flags = clinical_flags[record];
        const int carrier =
            (bacteria_masks_by_person[persons[record]] & bacteria_bit) != 0;
        const int was_carrier = (old_flags & UINT8_C(0x80)) != 0;
        if (carrier != was_carrier) {
            if (levels[record] > eps) {
                const int64_t delta = carrier ? 1 : -1;
                carrier_delta += delta;
                if ((old_flags & UINT8_C(0x40)) != 0) {
                    resistant_carrier_delta += delta;
                }
            }
            clinical_flags[record] =
                (uint8_t)((old_flags & UINT8_C(0x7f)) |
                          (carrier ? UINT8_C(0x80) : UINT8_C(0)));
        }
    }

    deltas_out[0] = carrier_delta;
    deltas_out[1] = resistant_carrier_delta;
}
