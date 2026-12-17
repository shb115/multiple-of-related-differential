/*
 * Exact audit of one 5-round AES n_z=2 full-structure trial.
 *
 * Replays the zero-based trial ID from count_quartets_nz2.c (seed 42 by
 * default). The original program divides the number of hits by two because
 * either pair can be selected as the base; this is an inverse-diagonal
 * collision count M_q summed over inverse diagonals. Here a hit contributes to N_q only at its first
 * qualifying inverse diagonal. Case 1 is tested directly at X_2.
 *
 * Usage: ./count_quartets_nz2_audit TRIAL_ID [SEED]
 * Peak trial IDs in raw_nz2_5r.txt: 195, 330, 344, 354, 618, 660.
 * Default full structure needs about 128 GiB of RAM and one replay per ID.
 * For a smoke test only: -DSTRUCT_BITS=16 -DBUCKET_BITS=16.
 */
#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <wmmintrin.h>
#include <omp.h>
#include "../common/rmd_aesni.h"
#include "../common/rmd_random.h"

#ifndef STRUCT_BITS
#define STRUCT_BITS 32
#endif
#ifndef BUCKET_BITS
#define BUCKET_BITS 32
#endif
#if STRUCT_BITS <= 0 || STRUCT_BITS > 32 || STRUCT_BITS % 4 != 0
#error STRUCT_BITS must be a positive multiple of 4, at most 32
#endif
#if BUCKET_BITS <= 0 || BUCKET_BITS > 32
#error BUCKET_BITS must lie in 1..32
#endif

#define STRUCT_SIZE  (1ULL << STRUCT_BITS)
#define BUCKET_COUNT (1ULL << BUCKET_BITS)
#define BUCKET_MASK  (BUCKET_COUNT - 1ULL)
#define SENTINEL     UINT64_MAX
#define BYTE_BITS    (STRUCT_BITS / 4)
#define BYTE_MASK    ((1u << BYTE_BITS) - 1u)
#define MASK_LOW     ((1ULL << (2 * BYTE_BITS)) - 1ULL)
#define MASK_HIGH    (MASK_LOW << (2 * BYTE_BITS))
#define BYTE0_MASK   ((uint64_t)BYTE_MASK)
#define BYTE10_MASK  ((uint64_t)BYTE_MASK << BYTE_BITS)
#define BYTE5_MASK   ((uint64_t)BYTE_MASK << (2 * BYTE_BITS))
#define BYTE15_MASK  ((uint64_t)BYTE_MASK << (3 * BYTE_BITS))

typedef struct { uint8_t ct[16]; } Element;

typedef struct {
    uint64_t raw_hits;          /* each collision is hit twice */
    uint64_t distinct_hits;     /* each distinct quartet is hit twice */
    uint64_t case1_hits;        /* distinct Case-1 hits, twice per quartet */
    uint64_t case1_wrong_m_hits;
} AuditCounts;

static inline void build_pt_from_index(uint8_t *pt,
                                       const uint8_t *base_pt,
                                       uint64_t idx) {
    memcpy(pt, base_pt, 16);
    pt[0]  = (uint8_t)(idx & BYTE_MASK);
    pt[10] = (uint8_t)((idx >> BYTE_BITS) & BYTE_MASK);
    pt[5]  = (uint8_t)((idx >> (2 * BYTE_BITS)) & BYTE_MASK);
    pt[15] = (uint8_t)((idx >> (3 * BYTE_BITS)) & BYTE_MASK);
}

static inline void second_round_input(uint8_t *x2,
                                      const uint8_t *pt,
                                      const __m128i *round_keys) {
    __m128i x = _mm_loadu_si128((const __m128i *)pt);
    x = _mm_xor_si128(x, round_keys[0]);
    x = _mm_aesenc_si128(x, round_keys[1]);
    _mm_storeu_si128((__m128i *)x2, x);
}

/* Definition of a mixture quartet: at every byte the four values form
 * two equal pairs. The return value is zero if the condition fails and
 * otherwise is 1 plus the active-byte weight of the base pair at X_2. */
static int case1_m_plus_one(uint64_t i0, uint64_t i1,
                            uint64_t p2, uint64_t p3,
                            const uint8_t *base_pt,
                            const __m128i *round_keys) {
    uint64_t idx[4] = {i0, i1, p2, p3};
    uint8_t x2[4][16];
    for (int i = 0; i < 4; i++) {
        uint8_t pt[16];
        build_pt_from_index(pt, base_pt, idx[i]);
        second_round_input(x2[i], pt, round_keys);
    }
    int m = 0;
    for (int j = 0; j < 16; j++) {
        uint8_t a = x2[0][j], b = x2[1][j];
        uint8_t c = x2[2][j], d = x2[3][j];
        if (!((a == b && c == d) ||
              (a == c && b == d) ||
              (a == d && b == c))) return 0;
        if (a != b) m++;
    }
    return m + 1;
}

static AuditCounts run_single_trial(Element *struct_arr,
                                    uint64_t *head, uint64_t *next,
                                    const __m128i *round_keys,
                                    const uint8_t *base_pt) {
    #pragma omp parallel for schedule(static)
    for (uint64_t idx = 0; idx < STRUCT_SIZE; idx++) {
        uint8_t pt[16];
        build_pt_from_index(pt, base_pt, idx);
        rmd_aes128_encrypt(pt, struct_arr[idx].ct, round_keys, 5);
    }

    AuditCounts counts = {0, 0, 0, 0};
    for (int d = 0; d < 4; d++) {
        #pragma omp parallel for schedule(static)
        for (uint64_t v = 0; v < BUCKET_COUNT; v++) head[v] = SENTINEL;

        for (uint64_t i = 0; i < STRUCT_SIZE; i++) {
            uint32_t v = rmd_aes_inv_diag_val(struct_arr[i].ct, d);
            uint64_t b = (uint64_t)v & BUCKET_MASK;
            next[i] = head[b];
            head[b] = i;
        }

        for (uint64_t b = 0; b < BUCKET_COUNT; b++) {
            for (uint64_t i0 = head[b]; i0 != SENTINEL; i0 = next[i0]) {
                uint32_t v0 = rmd_aes_inv_diag_val(struct_arr[i0].ct, d);
                for (uint64_t i1 = next[i0]; i1 != SENTINEL; i1 = next[i1]) {
                    if (rmd_aes_inv_diag_val(struct_arr[i1].ct, d) != v0)
                        continue;
                    uint64_t diff = i0 ^ i1;
                    if ((diff & BYTE0_MASK) == 0 ||
                        (diff & BYTE10_MASK) == 0 ||
                        (diff & BYTE5_MASK) == 0 ||
                        (diff & BYTE15_MASK) == 0) continue;

                    uint64_t p2 = (i1 & MASK_LOW) | (i0 & MASK_HIGH);
                    uint64_t p3 = (i0 & MASK_LOW) | (i1 & MASK_HIGH);
                    if (rmd_aes_inv_diag_val(struct_arr[p2].ct, d) !=
                        rmd_aes_inv_diag_val(struct_arr[p3].ct, d))
                        continue;
                    counts.raw_hits++;

                    /* The same quartet may qualify at several d values.
                     * Count it only for its first such d. No hash table
                     * of quartet identities is necessary. */
                    int seen_earlier = 0;
                    for (int e = 0; e < d; e++) {
                        if (rmd_aes_inv_diag_val(struct_arr[i0].ct, e) ==
                                rmd_aes_inv_diag_val(struct_arr[i1].ct, e) &&
                            rmd_aes_inv_diag_val(struct_arr[p2].ct, e) ==
                                rmd_aes_inv_diag_val(struct_arr[p3].ct, e)) {
                            seen_earlier = 1;
                            break;
                        }
                    }
                    if (seen_earlier) continue;
                    counts.distinct_hits++;

                    int m_plus_one = case1_m_plus_one(
                        i0, i1, p2, p3, base_pt, round_keys);
                    if (m_plus_one != 0) {
                        counts.case1_hits++;
                        if (m_plus_one != 3)
                            counts.case1_wrong_m_hits++;
                    }
                }
            }
        }
    }
    return counts;
}

static int parse_uint(const char *s, uint64_t max, uint64_t *value) {
    char *end = NULL;
    errno = 0;
    unsigned long long n = strtoull(s, &end, 10);
    if (errno || end == s || *end != '\0' || n > max || s[0] == '-')
        return 0;
    *value = (uint64_t)n;
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 2 || argc > 3) {
        fprintf(stderr, "Usage: %s TRIAL_ID [SEED]\n", argv[0]);
        return 1;
    }
    uint64_t trial_id, base_seed = 42;
    if (!parse_uint(argv[1], INT32_MAX, &trial_id) ||
        (argc == 3 && !parse_uint(argv[2], UINT32_MAX, &base_seed))) {
        fprintf(stderr, "Invalid trial ID or seed. Trial ID is zero-based.\n");
        return 1;
    }

    Element *struct_arr = (Element *)malloc(sizeof(Element) * STRUCT_SIZE);
    uint64_t *head = (uint64_t *)malloc(sizeof(uint64_t) * BUCKET_COUNT);
    uint64_t *next = (uint64_t *)malloc(sizeof(uint64_t) * STRUCT_SIZE);
    if (!struct_arr || !head || !next) {
        fprintf(stderr, "Allocation failed (default requires ~128 GiB RAM).\n");
        free(struct_arr); free(head); free(next);
        return 1;
    }

    unsigned int seed = rmd_derive_trial_seed(
        (unsigned int)base_seed, (int)trial_id, 5);
    uint8_t mk[16], base_pt[16];
    for (int k = 0; k < 16; k++) mk[k] = (uint8_t)rmd_rand_byte(&seed);
    for (int k = 0; k < 16; k++) base_pt[k] = (uint8_t)rmd_rand_byte(&seed);
    __m128i round_keys[11];
    rmd_aes128_generate_round_keys(mk, round_keys);

    AuditCounts hits = run_single_trial(
        struct_arr, head, next, round_keys, base_pt);
    free(struct_arr); free(head); free(next);

    if ((hits.raw_hits | hits.distinct_hits | hits.case1_hits |
         hits.case1_wrong_m_hits) & 1u) {
        fprintf(stderr, "Internal error: an odd hit count.\n");
        return 2;
    }
    uint64_t mq = hits.raw_hits / 2;
    uint64_t nq = hits.distinct_hits / 2;
    uint64_t case1 = hits.case1_hits / 2;
    uint64_t case2 = nq - case1;
    uint64_t wrong_m = hits.case1_wrong_m_hits / 2;

    printf("trial_id\tM_q\tN_q\tcase1_quartets\tA\tcase2_quartets\tB\tM_minus_N\tcase1_wrong_m\n");
    printf("%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\t",
           trial_id, mq, nq, case1);
#if STRUCT_BITS == 32
    if (case1 % 65536 == 0 && wrong_m == 0)
        printf("%" PRIu64, case1 / 65536);
    else
        printf("INVALID");
#else
    printf("NA");
#endif
    printf("\t%" PRIu64 "\t", case2);
#if STRUCT_BITS == 32
    if (case2 % 8 == 0) printf("%" PRIu64, case2 / 8);
    else printf("INVALID");
#else
    printf("NA");
#endif
    printf("\t%" PRIu64 "\t%" PRIu64 "\n", mq - nq, wrong_m);

#if STRUCT_BITS == 32
    if (case1 % 65536 != 0 || case2 % 8 != 0 || wrong_m != 0) {
        fprintf(stderr, "Unexpected full-structure theorem check failure.\n");
        return 2;
    }
#endif
    return 0;
}
