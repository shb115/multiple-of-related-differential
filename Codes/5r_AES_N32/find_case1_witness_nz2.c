/*
 * Find a Case-1 witness in selected full AES n_z=2 structures without
 * allocating the original 128-GiB counting arrays.
 *
 * Build (GCC with AES-NI and OpenMP):
 *   gcc -O3 -maes -msse2 -fopenmp find_case1_witness_nz2.c -o find_case1_witness_nz2.exe
 * Usage:
 *   find_case1_witness_nz2.exe <sample_bits> <trial_index> [trial_index ...]
 *
 * Uses the same base seed (42), key/plaintext generation, index encoding,
 * collision condition, and partner rule as count_quartets_nz2.c. The sampled
 * indices are unique: splitmix32_final is a permutation of uint32_t, and
 * inputs 0..2^sample_bits-1 are distinct. The search is only for discovery;
 * every printed witness is checked with all four plaintexts and ciphertexts.
 * A witness plus the original full-structure collision count M_q < 2*65536
 * establishes A=1 exactly by the paper's bundle theorem.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <inttypes.h>
#include <wmmintrin.h>
#include <omp.h>
#include "../common/rmd_aesni.h"
#include "../common/rmd_random.h"

typedef struct { uint32_t idx, diag[4]; } Record;

static inline uint32_t perm32(uint32_t x) {
    x += 0x9e3779b9u;
    x ^= x >> 16;
    x *= 0x85ebca6bu;
    x ^= x >> 13;
    x *= 0xc2b2ae35u;
    x ^= x >> 16;
    return x;
}

static inline void build_pt(uint8_t pt[16], const uint8_t base_pt[16], uint32_t idx) {
    memcpy(pt, base_pt, 16);
    pt[0]  = (uint8_t)idx;
    pt[10] = (uint8_t)(idx >> 8);
    pt[5]  = (uint8_t)(idx >> 16);
    pt[15] = (uint8_t)(idx >> 24);
}

static inline void encrypt_idx(uint8_t ct[16], const uint8_t base_pt[16],
                               uint32_t idx, const __m128i rk[11]) {
    uint8_t pt[16];
    build_pt(pt, base_pt, idx);
    rmd_aes128_encrypt(pt, ct, rk, 5);
}

static inline void get_x2(uint8_t x2[16], const uint8_t base_pt[16],
                          uint32_t idx, const __m128i rk[11]) {
    uint8_t pt[16];
    build_pt(pt, base_pt, idx);
    __m128i x = _mm_loadu_si128((const __m128i *)pt);
    x = _mm_xor_si128(x, rk[0]);
    x = _mm_aesenc_si128(x, rk[1]);
    _mm_storeu_si128((__m128i *)x2, x);
}

/* The four X2 bytes must be a union of two equal pairs at every position.
 * For this pairing Case 1 also has exactly two inactive bytes in Col(0). */
static int is_case1(const uint8_t base_pt[16], const uint32_t ids[4],
                    const __m128i rk[11], int *inactive_count) {
    uint8_t x[4][16];
    for (int k = 0; k < 4; ++k) get_x2(x[k], base_pt, ids[k], rk);
    int inactive = 0;
    for (int b = 0; b < 16; ++b) {
        const int mixture =
            (x[0][b] == x[1][b] && x[2][b] == x[3][b]) ||
            (x[0][b] == x[2][b] && x[1][b] == x[3][b]) ||
            (x[0][b] == x[3][b] && x[1][b] == x[2][b]);
        if (!mixture) return 0;
        if (b < 4 && x[0][b] == x[1][b]) ++inactive;
        if (b >= 4 && x[0][b] != x[1][b]) return 0;
    }
    *inactive_count = inactive;
    return inactive == 2;
}

/* Stable LSD radix sort on the high (key) 32 bits of each packed entry. */
static uint64_t *sort_keys(uint64_t *a, uint64_t *tmp, size_t n) {
    for (int pass = 4; pass < 8; ++pass) {
        size_t hist[256] = {0};
        int shift = 8 * pass;
        for (size_t i = 0; i < n; ++i) ++hist[(a[i] >> shift) & 255u];
        size_t off = 0;
        for (int b = 0; b < 256; ++b) {
            size_t c = hist[b]; hist[b] = off; off += c;
        }
        for (size_t i = 0; i < n; ++i) {
            unsigned b = (unsigned)((a[i] >> shift) & 255u);
            tmp[hist[b]++] = a[i];
        }
        uint64_t *swap = a; a = tmp; tmp = swap;
    }
    return a;
}

static void print_hex(const uint8_t v[16]) {
    for (int i = 0; i < 16; ++i) printf("%02x", v[i]);
}

static int find_witness(int trial, unsigned sample_bits, Record *records,
                        uint64_t *entries, uint64_t *scratch, size_t n) {
    unsigned int seed = rmd_derive_trial_seed(42u, trial, 5);
    unsigned int trial_seed = seed;
    uint8_t mk[16], base_pt[16];
    for (int k = 0; k < 16; ++k) mk[k] = (uint8_t)rmd_rand_byte(&seed);
    for (int k = 0; k < 16; ++k) base_pt[k] = (uint8_t)rmd_rand_byte(&seed);
    __m128i rk[11];
    rmd_aes128_generate_round_keys(mk, rk);
    uint32_t sample_shift = perm32((uint32_t)trial ^ 0x6a09e667u);

    double start = omp_get_wtime();
    printf("TRIAL %d seed=%u samples=2^%u mk=", trial, trial_seed, sample_bits);
    print_hex(mk);
    printf(" base_pt="); print_hex(base_pt); printf("\n"); fflush(stdout);

    #pragma omp parallel for schedule(static)
    for (size_t j = 0; j < n; ++j) {
        uint32_t idx = perm32((uint32_t)j ^ sample_shift);
        uint8_t ct[16];
        encrypt_idx(ct, base_pt, idx, rk);
        records[j].idx = idx;
        for (int d = 0; d < 4; ++d)
            records[j].diag[d] = rmd_aes_inv_diag_val(ct, d);
    }
    printf("TRIAL %d encrypted %.3fs\n", trial, omp_get_wtime() - start);
    fflush(stdout);

    for (int d = 0; d < 4; ++d) {
        double dstart = omp_get_wtime();
        for (size_t j = 0; j < n; ++j)
            entries[j] = ((uint64_t)records[j].diag[d] << 32) | (uint64_t)records[j].idx;
        uint64_t *sorted = sort_keys(entries, scratch, n);
        uint64_t collisions = 0, valid = 0;
        for (size_t lo = 0; lo < n;) {
            uint32_t key = (uint32_t)(sorted[lo] >> 32);
            size_t hi = lo + 1;
            while (hi < n && (uint32_t)(sorted[hi] >> 32) == key) ++hi;
            for (size_t u = lo; u < hi; ++u) {
                uint32_t i0 = (uint32_t)sorted[u];
                for (size_t v = u + 1; v < hi; ++v) {
                    uint32_t i1 = (uint32_t)sorted[v];
                    uint32_t diff = i0 ^ i1;
                    if (!(diff & 0x000000ffu) || !(diff & 0x0000ff00u) ||
                        !(diff & 0x00ff0000u) || !(diff & 0xff000000u)) continue;
                    ++collisions;
                    uint32_t ids[4] = {i0, i1,
                        (i1 & 0xffffu) | (i0 & 0xffff0000u),
                        (i0 & 0xffffu) | (i1 & 0xffff0000u)};
                    uint8_t c2[16], c3[16];
                    encrypt_idx(c2, base_pt, ids[2], rk);
                    encrypt_idx(c3, base_pt, ids[3], rk);
                    if (rmd_aes_inv_diag_val(c2, d) != rmd_aes_inv_diag_val(c3, d)) continue;
                    ++valid;
                    int inactive = -1;
                    if (!is_case1(base_pt, ids, rk, &inactive)) continue;
                    /* Independently re-encrypt the base pair for the log. */
                    uint8_t c0[16], c1[16];
                    encrypt_idx(c0, base_pt, ids[0], rk);
                    encrypt_idx(c1, base_pt, ids[1], rk);
                    if (rmd_aes_inv_diag_val(c0, d) != rmd_aes_inv_diag_val(c1, d)) abort();
                    printf("WITNESS trial=%d d=%d indices=%08x,%08x,%08x,%08x "
                           "base_diag=%08x partner_diag=%08x X2_inactive=%d collisions=%" PRIu64
                           " valid=%" PRIu64 " elapsed=%.3fs\n",
                           trial, d, ids[0], ids[1], ids[2], ids[3], key,
                           rmd_aes_inv_diag_val(c2, d),
                           inactive, collisions, valid, omp_get_wtime() - start);
                    fflush(stdout);
                    return 1;
                }
            }
            lo = hi;
        }
        printf("TRIAL %d d=%d collisions=%" PRIu64 " valid=%" PRIu64
               " elapsed=%.3fs\n", trial, d, collisions, valid,
               omp_get_wtime() - dstart);
        fflush(stdout);
    }
    printf("NO_WITNESS trial=%d elapsed=%.3fs\n", trial, omp_get_wtime() - start);
    fflush(stdout);
    return 0;
}

int main(int argc, char **argv) {
    setbuf(stdout, NULL);
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <sample_bits> <trial_index> [trial_index ...]\n", argv[0]);
        return 2;
    }
    unsigned sample_bits = (unsigned)strtoul(argv[1], NULL, 10);
    if (sample_bits < 12 || sample_bits > 27) {
        fprintf(stderr, "sample_bits must be 12..27\n"); return 2;
    }
    size_t n = (size_t)1u << sample_bits;
    Record *records = (Record *)malloc(n * sizeof(Record));
    uint64_t *entries = (uint64_t *)malloc(n * sizeof(uint64_t));
    uint64_t *scratch = (uint64_t *)malloc(n * sizeof(uint64_t));
    if (!records || !entries || !scratch) {
        fprintf(stderr, "Out of memory for %zu samples (%.2f GiB requested)\n",
                n, (double)(n * (sizeof(Record) + 16)) / (1u << 30));
        return 3;
    }
    printf("MEMORY records=%zu bytes entries=%zu bytes scratch=%zu bytes\n",
           n * sizeof(Record), n * sizeof(uint64_t), n * sizeof(uint64_t));
    int found = 0;
    for (int a = 2; a < argc; ++a) {
        char *end;
        long trial = strtol(argv[a], &end, 10);
        if (*end || trial < 0 || trial > 1000000) {
            fprintf(stderr, "Invalid trial index: %s\n", argv[a]); return 2;
        }
        found += find_witness((int)trial, sample_bits, records, entries, scratch, n);
    }
    printf("SUMMARY found=%d/%d\n", found, argc - 2);
    free(scratch); free(entries); free(records);
    return found == argc - 2 ? 0 : 1;
}
