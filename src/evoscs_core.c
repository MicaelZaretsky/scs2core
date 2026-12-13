/*
 * EvoSCS — Native C11 High-Speed Accelerator for the Factor-2 Shortest Common Superstring Algorithm
 *
 * Implements in zero-dependency portable C11 (-O3 -std=c11 -Wall -Wextra -Werror):
 *   1. Exact forced substring occurrence counts m(s) & periodic blocking functional B_A(s; m)
 *      (OpenAI Sep 24, 2026, Section 2: Lemma 2.1, equations (2.1)-(2.7)), returning W <= OPT(S).
 *   2. Exact Held-Karp DP oracle (O(n^2 * 2^n) for n <= 20) for ground-truth OPT(S) verification.
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32) || defined(__CYGWIN__)
  #if defined(EVOSCS_BUILDING_DLL)
    #define EVOSCS_API __declspec(dllexport)
  #else
    #define EVOSCS_API
  #endif
#else
  #define EVOSCS_API __attribute__((visibility("default")))
#endif

/* =========================================================================
 * Fast FNV-1a 64-bit Hash Table for Substrings
 * ========================================================================= */

static inline uint64_t fnv1a_bytes(const uint8_t *p, uint32_t len) {
    uint64_t h = 14695981039346656037ULL;
    for (uint32_t i = 0; i < len; ++i) {
        h ^= (uint64_t)p[i];
        h *= 1099511628211ULL;
    }
    return h;
}

typedef struct {
    uint32_t off;     /* offset into flat text pool */
    uint32_t len;     /* substring length (>= 1) */
    uint64_t hash;
    int32_t  m_val;   /* forced occurrence count m(s) */
    uint8_t  is_req;  /* 1 iff s is a required input string */
} sub_entry_t;

typedef struct {
    int32_t *slots;   /* -1 = empty, else index into entries[] */
    uint32_t mask;
    uint32_t cap;
} sub_ht_t;

static int ht_init(sub_ht_t *ht, uint32_t min_cap) {
    uint32_t cap = 64u;
    while (cap < min_cap * 2u) {
        if (cap > (1u << 26)) return -1;
        cap <<= 1;
    }
    ht->slots = (int32_t *)malloc((size_t)cap * sizeof(int32_t));
    if (!ht->slots) return -1;
    for (uint32_t i = 0; i < cap; ++i) ht->slots[i] = -1;
    ht->cap = cap;
    ht->mask = cap - 1u;
    return 0;
}

static void ht_free(sub_ht_t *ht) {
    free(ht->slots);
    ht->slots = NULL;
}

static inline int32_t ht_find(const sub_ht_t *ht, const sub_entry_t *entries,
                              const uint8_t *pool, const uint8_t *s, uint32_t len, uint64_t h) {
    uint32_t idx = (uint32_t)h & ht->mask;
    for (;;) {
        int32_t id = ht->slots[idx];
        if (id < 0) return -1;
        if (entries[id].hash == h && entries[id].len == len &&
            memcmp(pool + entries[id].off, s, len) == 0) {
            return id;
        }
        idx = (idx + 1u) & ht->mask;
    }
}

static inline void ht_insert(sub_ht_t *ht, uint64_t h, int32_t id) {
    uint32_t idx = (uint32_t)h & ht->mask;
    while (ht->slots[idx] >= 0) {
        idx = (idx + 1u) & ht->mask;
    }
    ht->slots[idx] = id;
}

/* =========================================================================
 * Blocking Functional B_A(s; m) Cache & Fast Evaluator
 * ========================================================================= */

typedef struct {
    const uint8_t *pool;
    const sub_entry_t *entries;
    const int32_t *active_ids;
    uint32_t active_cnt;
} block_ctx_t;

/* Evaluate B_A(s; m) for period-p template P (length p) and inner word s (length ls).
 * Equations (2.1)-(2.3) of OpenAI (Sep 24, 2026). */
static int64_t eval_blocking_sum(const block_ctx_t *ctx,
                                 const uint8_t *P, uint32_t p,
                                 const uint8_t *s, uint32_t ls) {
    int64_t total = 0;
    const uint8_t *pool = ctx->pool;
    const sub_entry_t *entries = ctx->entries;
    const int32_t *act = ctx->active_ids;
    const uint32_t n_act = ctx->active_cnt;
    const uint8_t s0 = s[0];
    const uint8_t s_last = s[ls - 1u];

    /* active_ids is populated in strictly non-increasing order of length!
     * So as soon as lr < ls + 2, ALL remaining active words are also too short -> break! */
    for (uint32_t ai = 0; ai < n_act; ++ai) {
        const sub_entry_t *er = &entries[act[ai]];
        const uint32_t lr = er->len;
        if (lr < ls + 2u) {
            break;
        }
        const int32_t mr = er->m_val;
        if (mr <= 0) continue;

        const uint8_t *r = pool + er->off;
        const uint32_t j_max = lr - ls - 1u;
        const uint32_t mid_len = lr - 2u;

        /* Quick interior periodicity filter when mid_len > p:
         * if r[1..lr-2] is NOT period-p periodic, it can NEVER match any shift of P! */
        if (mid_len > p) {
            int per_ok = 1;
            for (uint32_t h = 1u + p; h < lr - 1u; ++h) {
                if (r[h] != r[h - p]) {
                    per_ok = 0;
                    break;
                }
            }
            if (!per_ok) continue;
        }

        /* Scan candidate offsets j in [1, j_max] */
        for (uint32_t j = 1u; j <= j_max; ++j) {
            if (r[j] != s0 || r[j + ls - 1u] != s_last) continue;
            /* Check (2.2) boundary mismatches FIRST (O(1) fast rejection!) */
            uint32_t neg_j_mod = (p - (j % p)) % p;
            uint32_t end_mod = (lr - 1u - j) % p;
            if (r[0] == P[neg_j_mod] || r[lr - 1u] == P[end_mod]) {
                continue;
            }
            /* Check full inner match s */
            if (ls > 2u && memcmp(r + j, s, ls) != 0) {
                continue;
            }
            /* Check (2.1) interior match r[h] == P[(h - j) % p] for 1 <= h <= lr - 2.
             * When mid_len > p we already verified mid is p-periodic, so checking only
             * one full period (or up to lr-2) suffices! */
            uint32_t check_lim = (mid_len > p) ? (1u + p) : (lr - 1u);
            if (check_lim > lr - 1u) check_lim = lr - 1u;
            int ok = 1;
            uint32_t ph = (p - ((j - 1u) % p)) % p; /* ((1 - j) mod p) */
            for (uint32_t h = 1u; h < check_lim; ++h) {
                if (r[h] != P[ph]) {
                    ok = 0;
                    break;
                }
                ph++;
                if (ph == p) ph = 0u;
            }
            if (ok) {
                total += (int64_t)mr;
            }
        }
    }
    return total;
}

/* Rule entry attached to a prefix w = v[:|v| - k*p]: (v_id, p, k). */
typedef struct {
    int32_t  v_id;
    uint32_t p;
    uint32_t k;
    int32_t  next;
} rule_node_t;

/*
 * Compute exact forced occurrence counts m(s) for all distinct nonempty substrings of req[0..n_req-1].
 * Inputs:
 *   flat_bytes: concatenated bytes of all n_req required strings
 *   offsets[0..n_req-1], lengths[0..n_req-1]: slice of each required string in flat_bytes
 *   out_cap: capacity of output arrays (caller can pass max_subs >= sum(L_i*(L_i+1)/2))
 * Outputs:
 *   out_num_subs: number of distinct nonempty substrings V \ {eps}
 *   out_off[0..V-1], out_len[0..V-1]: slice of each substring in flat_bytes
 *   out_m[0..V-1]: forced occurrence count m(s)
 *   out_W: sum_{c in Sigma} m(c) <= OPT(S)
 * Returns 0 on success, -1 on error / insufficient out_cap.
 */
EVOSCS_API int evoscs_forced_counts(
    const uint8_t *flat_bytes,
    uint32_t n_req,
    const uint32_t *offsets,
    const uint32_t *lengths,
    uint32_t out_cap,
    uint32_t *out_num_subs,
    uint32_t *out_off,
    uint32_t *out_len,
    int32_t  *out_m,
    int64_t  *out_W
) {
    if (!flat_bytes || !offsets || !lengths || !out_num_subs || !out_off || !out_len || !out_m || !out_W) {
        return -1;
    }
    if (n_req == 0u) {
        *out_num_subs = 0u;
        *out_W = 0;
        return 0;
    }

    uint32_t max_possible = 0u;
    uint32_t max_len = 0u;
    uint8_t alpha_present[256];
    memset(alpha_present, 0, sizeof(alpha_present));

    for (uint32_t i = 0; i < n_req; ++i) {
        uint32_t L = lengths[i];
        if (L > max_len) max_len = L;
        max_possible += (L * (L + 1u)) / 2u;
        for (uint32_t j = 0; j < L; ++j) {
            alpha_present[flat_bytes[offsets[i] + j]] = 1u;
        }
    }
    uint8_t alpha[256];
    uint32_t alpha_cnt = 0u;
    for (uint32_t c = 0; c < 256u; ++c) {
        if (alpha_present[c]) alpha[alpha_cnt++] = (uint8_t)c;
    }

    sub_entry_t *entries = (sub_entry_t *)malloc((size_t)(max_possible + 1u) * sizeof(sub_entry_t));
    sub_ht_t ht;
    if (!entries || ht_init(&ht, max_possible + 1u) != 0) {
        free(entries);
        return -1;
    }

    uint32_t num_subs = 0u;
    for (uint32_t i = 0; i < n_req; ++i) {
        uint32_t base = offsets[i];
        uint32_t L = lengths[i];
        for (uint32_t a = 0; a < L; ++a) {
            uint64_t h = 14695981039346656037ULL;
            for (uint32_t b = a; b < L; ++b) {
                h ^= (uint64_t)flat_bytes[base + b];
                h *= 1099511628211ULL;
                uint32_t slen = b - a + 1u;
                int32_t id = ht_find(&ht, entries, flat_bytes, flat_bytes + base + a, slen, h);
                if (id < 0) {
                    id = (int32_t)num_subs++;
                    entries[id].off = base + a;
                    entries[id].len = slen;
                    entries[id].hash = h;
                    entries[id].m_val = 0;
                    entries[id].is_req = 0u;
                    ht_insert(&ht, h, id);
                }
                if (a == 0u && slen == L) {
                    entries[id].is_req = 1u;
                }
            }
        }
    }

    if (num_subs > out_cap) {
        ht_free(&ht);
        free(entries);
        return -1;
    }

    /* Bucket substring IDs by length 1..max_len */
    uint32_t *len_counts = (uint32_t *)calloc((size_t)(max_len + 2u), sizeof(uint32_t));
    uint32_t *len_starts = (uint32_t *)malloc((size_t)(max_len + 2u) * sizeof(uint32_t));
    int32_t  *by_len = (int32_t *)malloc((size_t)(num_subs + 1u) * sizeof(int32_t));
    int32_t  *rule_head = (int32_t *)malloc((size_t)(num_subs + 1u) * sizeof(int32_t));
    if (!len_counts || !len_starts || !by_len || !rule_head) {
        free(len_counts); free(len_starts); free(by_len); free(rule_head);
        ht_free(&ht); free(entries);
        return -1;
    }
    for (uint32_t i = 0; i < num_subs; ++i) {
        len_counts[entries[i].len]++;
        rule_head[i] = -1;
    }
    uint32_t acc = 0u;
    for (uint32_t L = 0; L <= max_len; ++L) {
        len_starts[L] = acc;
        acc += len_counts[L];
        len_counts[L] = len_starts[L];
    }
    len_starts[max_len + 1u] = acc;
    for (uint32_t i = 0; i < num_subs; ++i) {
        uint32_t L = entries[i].len;
        by_len[len_counts[L]++] = (int32_t)i;
    }

    /* Build periodicity rules (2.6) linked list per w_id */
    uint32_t rule_cap = num_subs * 4u + 64u;
    uint32_t rule_cnt = 0u;
    rule_node_t *rules = (rule_node_t *)malloc((size_t)rule_cap * sizeof(rule_node_t));
    if (!rules) {
        free(len_counts); free(len_starts); free(by_len); free(rule_head);
        ht_free(&ht); free(entries);
        return -1;
    }

    for (uint32_t L = 2u; L <= max_len; ++L) {
        for (uint32_t idx = len_starts[L]; idx < len_starts[L + 1u]; ++idx) {
            int32_t vid = by_len[idx];
            const uint8_t *v = flat_bytes + entries[vid].off;
            for (uint32_t p = 1u; p < L; ++p) {
                /* Test if v has period p */
                int is_per = 1;
                for (uint32_t t = p; t < L; ++t) {
                    if (v[t] != v[t - p]) { is_per = 0; break; }
                }
                if (!is_per) continue;
                for (uint32_t k = 1u; k * p < L; ++k) {
                    uint32_t wlen = L - k * p;
                    uint64_t wh = fnv1a_bytes(v, wlen);
                    int32_t wid = ht_find(&ht, entries, flat_bytes, v, wlen, wh);
                    if (wid >= 0) {
                        if (rule_cnt >= rule_cap) {
                            rule_cap *= 2u;
                            rule_node_t *nr = (rule_node_t *)realloc(rules, (size_t)rule_cap * sizeof(rule_node_t));
                            if (!nr) {
                                free(rules); free(len_counts); free(len_starts); free(by_len); free(rule_head);
                                ht_free(&ht); free(entries);
                                return -1;
                            }
                            rules = nr;
                        }
                        rules[rule_cnt].v_id = vid;
                        rules[rule_cnt].p = p;
                        rules[rule_cnt].k = k;
                        rules[rule_cnt].next = rule_head[wid];
                        rule_head[wid] = (int32_t)rule_cnt++;
                    }
                }
            }
        }
    }

    /* Scratch buffer for building c+s and s+c lookups */
    uint8_t *tmp_word = (uint8_t *)malloc((size_t)(max_len + 4u));
    int32_t *active_ids = (int32_t *)malloc((size_t)(num_subs + 1u) * sizeof(int32_t));
    if (!tmp_word || !active_ids) {
        free(tmp_word); free(active_ids); free(rules);
        free(len_counts); free(len_starts); free(by_len); free(rule_head);
        ht_free(&ht); free(entries);
        return -1;
    }

    uint32_t active_cnt = 0u;
    block_ctx_t bctx;
    bctx.pool = flat_bytes;
    bctx.entries = entries;
    bctx.active_ids = active_ids;

    /* Descending length recursion: L = max_len .. 1 */
    for (uint32_t L = max_len; L >= 1u; --L) {
        bctx.active_cnt = active_cnt;
        for (uint32_t idx = len_starts[L]; idx < len_starts[L + 1u]; ++idx) {
            int32_t sid = by_len[idx];
            const uint8_t *s = flat_bytes + entries[sid].off;
            int64_t lb = entries[sid].is_req ? 1 : 0;

            /* Left extensions c + s */
            int64_t left_sum = 0;
            memcpy(tmp_word + 1u, s, L);
            for (uint32_t ci = 0; ci < alpha_cnt; ++ci) {
                tmp_word[0] = alpha[ci];
                uint64_t h = fnv1a_bytes(tmp_word, L + 1u);
                int32_t eid = ht_find(&ht, entries, flat_bytes, tmp_word, L + 1u, h);
                if (eid >= 0) left_sum += entries[eid].m_val;
            }
            if (left_sum > lb) lb = left_sum;

            /* Right extensions s + c */
            int64_t right_sum = 0;
            memcpy(tmp_word, s, L);
            for (uint32_t ci = 0; ci < alpha_cnt; ++ci) {
                tmp_word[L] = alpha[ci];
                uint64_t h = fnv1a_bytes(tmp_word, L + 1u);
                int32_t eid = ht_find(&ht, entries, flat_bytes, tmp_word, L + 1u, h);
                if (eid >= 0) right_sum += entries[eid].m_val;
            }
            if (right_sum > lb) lb = right_sum;

            /* Periodicity rules (2.6) constraining m(s) */
            for (int32_t rn = rule_head[sid]; rn >= 0; rn = rules[rn].next) {
                int32_t vid = rules[rn].v_id;
                uint32_t p = rules[rn].p;
                uint32_t k = rules[rn].k;
                const uint8_t *v = flat_bytes + entries[vid].off;
                uint32_t lv = entries[vid].len;
                int64_t mv = entries[vid].m_val;
                if (mv <= 0) continue;
                int64_t bv = eval_blocking_sum(&bctx, v, p, v, lv);
                if (mv > bv) {
                    int64_t bs = eval_blocking_sum(&bctx, v, p, s, L);
                    int64_t cand = bs + (int64_t)k + 1;
                    if (cand > lb) lb = cand;
                }
            }

            entries[sid].m_val = (int32_t)lb;
            if (lb > 0) {
                active_ids[active_cnt++] = sid;
            }
        }
        if (L == 1u) break;
    }

    int64_t W = 0;
    for (uint32_t i = 0; i < num_subs; ++i) {
        out_off[i] = entries[i].off;
        out_len[i] = entries[i].len;
        out_m[i] = entries[i].m_val;
        if (entries[i].len == 1u) {
            W += (int64_t)entries[i].m_val;
        }
    }
    *out_num_subs = num_subs;
    *out_W = W;

    free(tmp_word);
    free(active_ids);
    free(rules);
    free(len_counts);
    free(len_starts);
    free(by_len);
    free(rule_head);
    ht_free(&ht);
    free(entries);
    return 0;
}

/* =========================================================================
 * Native C11 Exact Held-Karp DP Oracle for SCS (n <= 20)
 * ========================================================================= */

EVOSCS_API int evoscs_held_karp(
    uint32_t n,
    const int32_t *lengths,
    const int32_t *overlap_flat,
    int32_t *out_opt_len,
    int32_t *out_order
) {
    if (!lengths || !overlap_flat || !out_opt_len || !out_order || n == 0u || n > 20u) {
        return -1;
    }
    if (n == 1u) {
        *out_opt_len = lengths[0];
        out_order[0] = 0;
        return 0;
    }
    const uint32_t states = 1u << n;
    const size_t total_cells = (size_t)states * (size_t)n;
    int32_t *dp = (int32_t *)malloc(total_cells * sizeof(int32_t));
    int8_t  *parent = (int8_t *)malloc(total_cells * sizeof(int8_t));
    if (!dp || !parent) {
        free(dp);
        free(parent);
        return -1;
    }
    const int32_t INF = 0x3FFFFFFF;
    for (size_t i = 0; i < total_cells; ++i) {
        dp[i] = INF;
        parent[i] = -1;
    }
    for (uint32_t i = 0; i < n; ++i) {
        dp[((size_t)1u << i) * n + i] = lengths[i];
    }
    const uint32_t full = states - 1u;
    for (uint32_t mask = 1u; mask < states; ++mask) {
        const size_t row = (size_t)mask * n;
        for (uint32_t last = 0; last < n; ++last) {
            int32_t cur = dp[row + last];
            if (cur >= INF) continue;
            uint32_t rem = full ^ mask;
            const int32_t *ov_row = overlap_flat + (size_t)last * n;
            while (rem) {
                uint32_t bit = rem & (0u - rem);
                uint32_t nxt = (uint32_t)__builtin_ctz(bit);
                rem ^= bit;
                int32_t cand = cur + lengths[nxt] - ov_row[nxt];
                size_t ncell = (size_t)(mask | bit) * n + nxt;
                if (cand < dp[ncell]) {
                    dp[ncell] = cand;
                    parent[ncell] = (int8_t)last;
                }
            }
        }
    }
    int32_t best_len = INF;
    int32_t best_last = 0;
    size_t frow = (size_t)full * n;
    for (uint32_t i = 0; i < n; ++i) {
        if (dp[frow + i] < best_len) {
            best_len = dp[frow + i];
            best_last = (int32_t)i;
        }
    }
    uint32_t mask = full;
    int32_t cur = best_last;
    for (int32_t pos = (int32_t)n - 1; pos >= 0; --pos) {
        out_order[pos] = cur;
        int32_t prev = (int32_t)parent[(size_t)mask * n + (uint32_t)cur];
        mask ^= (1u << (uint32_t)cur);
        cur = prev;
    }
    *out_opt_len = best_len;
    free(dp);
    free(parent);
    return 0;
}
