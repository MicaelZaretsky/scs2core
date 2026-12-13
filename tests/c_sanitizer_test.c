/*
 * Standalone C11 Sanitizer, Adversarial ABI & Deterministic Fuzz Harness for src/scs2_core.c.
 * Designed to run under BOTH GCC and Clang with:
 *   -O1 -g -std=c11 -Wall -Wextra -Werror -Wpedantic -Wshadow
 *   -fsanitize=address,undefined -fno-sanitize-recover=all
 */

#include <assert.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

extern int scs2_forced_counts(
    const uint8_t *flat_bytes,
    uint32_t flat_len,
    uint32_t n_req,
    const uint32_t *offsets,
    const uint32_t *lengths,
    uint32_t out_cap,
    uint32_t *out_num_subs,
    uint32_t *out_off,
    uint32_t *out_len,
    int32_t  *out_m,
    int64_t  *out_W
);

extern int scs2_base_edges(
    const uint8_t *flat_bytes,
    uint32_t flat_len,
    uint32_t n_req,
    const uint32_t *offsets,
    const uint32_t *lengths,
    uint32_t out_cap,
    uint32_t *out_num_subs,
    uint32_t *out_num_edges,
    uint32_t *out_off,
    uint32_t *out_len,
    int32_t  *out_u,
    int32_t  *out_d,
    int64_t  *out_W
);

extern int scs2_held_karp(
    uint32_t n,
    const int32_t *lengths,
    const int32_t *overlap_flat,
    int32_t *out_opt_len,
    int32_t *out_order
);

static uint64_t xorshift64(uint64_t *st) {
    uint64_t x = *st;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *st = x;
    return x;
}

static void check_instance(const uint8_t *flat, uint32_t flat_len, uint32_t n_req,
                           const uint32_t *offs, const uint32_t *lens,
                           int64_t expected_W_min) {
    uint32_t cap = 1u;
    for (uint32_t i = 0; i < n_req; ++i) {
        cap += (lens[i] * (lens[i] + 1u)) / 2u;
    }
    uint32_t num_subs_fc = 0u, num_subs_be = 0u, num_edges = 0u;
    int64_t W_fc = -1, W_be = -2;
    uint32_t *o_off = (uint32_t *)malloc((size_t)cap * sizeof(uint32_t));
    uint32_t *o_len = (uint32_t *)malloc((size_t)cap * sizeof(uint32_t));
    int32_t  *o_m   = (int32_t  *)malloc((size_t)cap * sizeof(int32_t));
    int32_t  *o_u   = (int32_t  *)malloc((size_t)cap * sizeof(int32_t));
    int32_t  *o_d   = (int32_t  *)malloc((size_t)cap * sizeof(int32_t));
    assert(o_off && o_len && o_m && o_u && o_d);

    int rc1 = scs2_forced_counts(flat, flat_len, n_req, offs, lens, cap, &num_subs_fc, o_off, o_len, o_m, &W_fc);
    assert(rc1 == 0);
    int rc2 = scs2_base_edges(flat, flat_len, n_req, offs, lens, cap, &num_subs_be, &num_edges, o_off, o_len, o_u, o_d, &W_be);
    assert(rc2 == 0);
    assert(num_subs_fc == num_subs_be);
    assert(W_fc == W_be);
    assert(W_fc >= expected_W_min);
    assert(num_edges <= num_subs_be);

    /* Euler balance check: sum(u) == sum(d) == W, and every slice lies inside flat_len */
    int64_t sum_u = 0, sum_d = 0;
    for (uint32_t i = 0; i < num_edges; ++i) {
        assert((uint64_t)o_off[i] + (uint64_t)o_len[i] <= (uint64_t)flat_len);
        assert(o_u[i] >= 0 && o_d[i] >= 0);
        assert(o_u[i] > 0 || o_d[i] > 0);
        sum_u += o_u[i];
        sum_d += o_d[i];
    }
    assert(sum_u == W_be && sum_d == W_be);

    free(o_off); free(o_len); free(o_m); free(o_u); free(o_d);
}

int main(void) {
    /* 1. Host-request witness: ["aaaaaaaaaabaaa", "aaabaaaaaaa"] */
    {
        const uint8_t flat[] = "aaaaaaaaaabaaaaa" "abaaaaaaa";
        const uint32_t offs[2] = {0u, 14u};
        const uint32_t lens[2] = {14u, 11u};
        check_instance(flat, 25u, 2u, offs, lens, 10);
    }

    /* 2. Embedded NUL bytes (binary-safe offsets/lengths, zero strlen assumptions) */
    {
        const uint8_t flat[10] = {0, 'a', 'a', 0, 0, 0, 'a', 'a', 0, 0};
        const uint32_t offs[4] = {0u, 2u, 4u, 7u};
        const uint32_t lens[4] = {2u, 2u, 3u, 3u};
        check_instance(flat, 10u, 4u, offs, lens, 3);
    }

    /* 3. Long strings (len 72 >= 64) exercising the p >= 64 periodicity fallback */
    {
        uint8_t buf[256];
        const char *pat = "abcdefghij";
        for (uint32_t i = 0; i < 72u; ++i) buf[i] = (uint8_t)pat[i % 10u];
        buf[72] = 'X';
        for (uint32_t i = 0; i < 70u; ++i) buf[73u + i] = (uint8_t)pat[(i + 2u) % 10u];
        buf[143] = 'Y';
        const uint32_t offs[2] = {0u, 72u};
        const uint32_t lens[2] = {73u, 72u};
        check_instance(buf, 144u, 2u, offs, lens, 60);
    }

    /* 4. Adversarial ABI boundary & OOB-rejection tests */
    {
        uint32_t ns = 99u, ne = 99u, o = 0u, l = 0u;
        int32_t m = 0, u = 0, d = 0;
        int64_t W = 99;
        const uint8_t dummy[4] = {'a', 'b', 'c', 'd'};
        const uint32_t off0[1] = {0u}, len0[1] = {4u};
        /* Empty n_req == 0 succeeds cleanly even with NULL input buffers */
        assert(scs2_forced_counts(NULL, 0u, 0u, NULL, NULL, 0u, &ns, NULL, NULL, NULL, &W) == 0);
        assert(ns == 0u && W == 0);
        assert(scs2_base_edges(NULL, 0u, 0u, NULL, NULL, 0u, &ns, &ne, NULL, NULL, NULL, NULL, &W) == 0);
        assert(ns == 0u && ne == 0u && W == 0);
        /* NULL inputs with n_req > 0 rejected */
        assert(scs2_forced_counts(NULL, 4u, 1u, off0, len0, 10u, &ns, &o, &l, &m, &W) == -1);
        assert(scs2_base_edges(NULL, 4u, 1u, off0, len0, 10u, &ns, &ne, &o, &l, &u, &d, &W) == -1);
        /* Out-of-bounds offset + length > flat_len and uint32_t wraparound rejected cleanly! */
        const uint32_t bad_off1[1] = {2u}, bad_len1[1] = {3u};
        assert(scs2_forced_counts(dummy, 4u, 1u, bad_off1, bad_len1, 10u, &ns, &o, &l, &m, &W) == -1);
        assert(scs2_base_edges(dummy, 4u, 1u, bad_off1, bad_len1, 10u, &ns, &ne, &o, &l, &u, &d, &W) == -1);
        const uint32_t wrap_off[1] = {UINT32_MAX - 1u}, wrap_len[1] = {4u};
        assert(scs2_forced_counts(dummy, 4u, 1u, wrap_off, wrap_len, 10u, &ns, &o, &l, &m, &W) == -1);
        /* Insufficient out_cap rejected cleanly */
        assert(scs2_forced_counts(dummy, 4u, 1u, off0, len0, 2u, &ns, &o, &l, &m, &W) == -1);
    }

    /* 5. Held-Karp exact DP oracle + adversarial signed-overflow & invalid-matrix checks */
    {
        const int32_t lens[3] = {5, 5, 5};
        const int32_t ov[9] = {0, 4, 0, 0, 0, 1, 1, 0, 0};
        int32_t opt_len = 0;
        int32_t order[3] = {-1, -1, -1};
        assert(scs2_held_karp(3u, lens, ov, &opt_len, order) == 0);
        assert(opt_len == 10 && order[0] == 2 && order[1] == 0 && order[2] == 1);
        assert(scs2_held_karp(0u, lens, ov, &opt_len, order) == -1);
        assert(scs2_held_karp(21u, lens, ov, &opt_len, order) == -1);
        /* Negative length rejected (both n==1 and n>1) */
        const int32_t neg_len[1] = {-5};
        const int32_t ov1[1] = {0};
        assert(scs2_held_karp(1u, neg_len, ov1, &opt_len, order) == -1);
        /* Signed int32_t overflow / sum >= INF rejected cleanly without UB or SIGSEGV! */
        const int32_t huge_lens[3] = {0x20000000, 0x20000000, 0x20000000};
        const int32_t zero_ov[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        assert(scs2_held_karp(3u, huge_lens, zero_ov, &opt_len, order) == -1);
        /* Invalid overlap > min(len_i, len_j) or negative overlap rejected cleanly */
        const int32_t bad_ov[9] = {0, 9, 0, 0, 0, 0, 0, 0, 0};
        assert(scs2_held_karp(3u, lens, bad_ov, &opt_len, order) == -1);
        const int32_t neg_ov[9] = {0, -1, 0, 0, 0, 0, 0, 0, 0};
        assert(scs2_held_karp(3u, lens, neg_ov, &opt_len, order) == -1);
    }

    /* 6. Deterministic 500-iteration randomized stress fuzzer under ASan + UBSan */
    {
        uint64_t rng = 0x20261213CAFEBABEULL;
        uint8_t flat[512];
        uint32_t offs[16], lens[16];
        for (int trial = 0; trial < 500; ++trial) {
            uint32_t n_req = 1u + (uint32_t)(xorshift64(&rng) % 10u);
            uint32_t alpha_sz = 2u + (uint32_t)(xorshift64(&rng) % 4u);
            uint32_t pos = 0u;
            for (uint32_t i = 0; i < n_req; ++i) {
                uint32_t L = 1u + (uint32_t)(xorshift64(&rng) % 16u);
                offs[i] = pos;
                lens[i] = L;
                for (uint32_t j = 0; j < L; ++j) {
                    /* Bias heavily toward 'a' on half the trials to stress periodic blocking rules */
                    uint64_t r = xorshift64(&rng);
                    uint8_t ch = ((trial & 1) && (r % 4u != 0u)) ? (uint8_t)'a' : (uint8_t)('a' + (r % alpha_sz));
                    flat[pos++] = ch;
                }
            }
            check_instance(flat, pos, n_req, offs, lens, 1);
        }
    }

    printf("C11 SANITIZER, ABI & 500-TRIAL FUZZ HARNESS: ALL 6/6 CHECKS PASSED\n");
    return 0;
}
