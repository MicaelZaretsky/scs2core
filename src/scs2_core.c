/*
 * SCS2-Core — Native C11 High-Speed Accelerator for the Factor-2 Shortest Common Superstring Algorithm
 *
 * Implements in zero-dependency portable C11 (-O3 -std=c11 -Wall -Wextra -Werror):
 *   1. Exact forced substring occurrence counts m(s) & periodic blocking functional B_A(s; m)
 *      (OpenAI Sep 24, 2026, Section 2: Lemma 2.1, equations (2.1)-(2.7)), returning W <= OPT(S).
 *   2. Direct sparse base-graph edge extraction u(s), d(s) (equation (2.8)) avoiding Python
 *      dictionary overhead over all O(|V|) substrings.
 *   3. Exact Held-Karp DP oracle (O(n^2 * 2^n) for n <= 20) for ground-truth OPT(S) verification.
 */

#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(_MSC_VER)
  #include <intrin.h>
#endif

#if defined(_WIN32) || defined(__CYGWIN__)
  #if defined(SCS2_BUILDING_DLL)
    #define SCS2_API __declspec(dllexport)
  #else
    #define SCS2_API
  #endif
#else
  #define SCS2_API __attribute__((visibility("default")))
#endif

static inline uint32_t scs2_ctz32(uint32_t x) {
#if defined(_MSC_VER)
    unsigned long idx = 0;
    _BitScanForward(&idx, x);
    return (uint32_t)idx;
#elif defined(__GNUC__) || defined(__clang__)
    return (uint32_t)__builtin_ctz(x);
#else
    uint32_t c = 0u;
    while ((x & 1u) == 0u) {
        x >>= 1;
        c++;
    }
    return c;
#endif
}

static inline uint64_t fnv1a_bytes(const uint8_t *p, uint32_t len) {
    uint64_t h = 14695981039346656037ULL;
    for (uint32_t i = 0; i < len; ++i) {
        h ^= (uint64_t)p[i];
        h *= 1099511628211ULL;
    }
    return h;
}

/* =========================================================================
 * Fast FNV-1a 64-bit Hash Table for Substrings
 * ========================================================================= */

typedef struct {
    uint32_t off;     /* offset into flat text pool */
    uint32_t len;     /* substring length (>= 1) */
    uint64_t hash;
    int32_t  pref_id; /* ID of s[0..len-2], or -1 if len == 1 */
    int32_t  suff_id; /* ID of s[1..len-1], or -1 if len == 1 */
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
 * Cache-Friendly Active Word Array & Blocking Functional B_A(s; m)
 * ========================================================================= */

/* Compact contiguous descriptor for active words with length >= 3 and m(r) > 0.
 * Stored in strictly non-increasing order of length for early loop exit and L1 locality. */
typedef struct {
    uint32_t off;
    uint32_t len;
    int32_t  m_val;
    uint32_t _pad;
    uint64_t mid_per_mask;  /* bit p (1..63) set iff r[1..len-2] has period p (when mid_len > p) */
    uint64_t mid_char_mask; /* 64-bit Bloom mask of chars in r[1..len-2] */
    uint64_t mid_bi_mask;   /* 64-bit Bloom mask of adjacent bigrams in r[1..len-2] */
} active_word_t;

typedef struct {
    const uint8_t       *pool;
    const active_word_t *active;
    uint32_t             active_cnt;
} block_ctx_t;

static inline uint64_t bigram_bit(uint8_t a, uint8_t b) {
    return 1ULL << ((((uint32_t)a * 31u) ^ ((uint32_t)b * 17u) ^ (uint32_t)b) & 63u);
}

static inline void compute_word_bloom(const uint8_t *s, uint32_t len,
                                      uint64_t *out_cmask, uint64_t *out_bmask) {
    uint64_t cm = 0ULL;
    uint64_t bm = 0ULL;
    for (uint32_t i = 0; i < len; ++i) {
        cm |= (1ULL << (s[i] & 63u));
        if (i + 1u < len) {
            bm |= bigram_bit(s[i], s[i + 1u]);
        }
    }
    *out_cmask = cm;
    *out_bmask = bm;
}

static inline void compute_cyclic_bloom(const uint8_t *P, uint32_t p,
                                        uint64_t *out_cmask, uint64_t *out_bmask) {
    uint64_t cm = 0ULL;
    uint64_t bm = 0ULL;
    for (uint32_t i = 0; i < p; ++i) {
        uint8_t c0 = P[i];
        uint8_t c1 = P[(i + 1u == p) ? 0u : (i + 1u)];
        cm |= (1ULL << (c0 & 63u));
        bm |= bigram_bit(c0, c1);
    }
    *out_cmask = cm;
    *out_bmask = bm;
}

/* Evaluate B_A(s; m) for period-p template P (length p) and inner word s (length ls).
 * Zero division inside the inner offset loop; O(1) bitmask pre-filtering on period & dual Bloom.
 * Equations (2.1)-(2.3) of OpenAI (Sep 24, 2026). */
static int64_t eval_blocking_sum(const block_ctx_t *ctx,
                                 const uint8_t *P, uint32_t p,
                                 const uint8_t *s, uint32_t ls,
                                 uint64_t s_cmask, uint64_t s_bmask) {
    int64_t total = 0;
    const uint8_t *pool = ctx->pool;
    const active_word_t *act = ctx->active;
    const uint32_t n_act = ctx->active_cnt;
    const uint32_t min_lr = ls + 2u;
    const uint8_t s0 = s[0];
    const uint8_t s_last = s[ls - 1u];
    const uint64_t p_bit = (p < 64u) ? (1ULL << p) : 0ULL;
    uint64_t P_cmask = 0ULL;
    uint64_t P_bmask = 0ULL;
    compute_cyclic_bloom(P, p, &P_cmask, &P_bmask);
    const uint64_t inv_P_cmask = ~P_cmask;
    const uint64_t inv_P_bmask = ~P_bmask;

    for (uint32_t ai = 0; ai < n_act; ++ai) {
        const active_word_t *aw = &act[ai];
        const uint32_t lr = aw->len;
        if (lr < min_lr) {
            break;
        }
        /* 1-cycle dual Bloom filters: s subseteq mid(r) subseteq P^inf */
        if ((aw->mid_char_mask & s_cmask) != s_cmask) continue;
        if ((aw->mid_char_mask & inv_P_cmask) != 0ULL) continue;
        if ((aw->mid_bi_mask & inv_P_bmask) != 0ULL) continue;
        if (ls >= 2u && (aw->mid_bi_mask & s_bmask) != s_bmask) continue;

        const uint32_t mid_len = lr - 2u;
        const uint8_t *r = pool + aw->off;

        /* 1-cycle precomputed KMP periodicity filter for p < 64, fallback for p >= 64 */
        if (mid_len > p) {
            if (p < 64u) {
                if ((aw->mid_per_mask & p_bit) == 0ULL) continue;
            } else {
                int per_ok = 1;
                for (uint32_t h = 1u + p; h < lr - 1u; ++h) {
                    if (r[h] != r[h - p]) {
                        per_ok = 0;
                        break;
                    }
                }
                if (!per_ok) continue;
            }
        }

        const int64_t mr = (int64_t)aw->m_val;
        const uint32_t j_max = lr - ls - 1u;
        const uint32_t check_lim = (mid_len > p) ? (1u + p) : (lr - 1u);

        /* Division-free modular stepping for (-j) mod p and (lr - 1 - j) mod p */
        uint32_t neg_j_mod = (p == 1u) ? 0u : (p - 1u);
        uint32_t end_mod = (lr - 2u) % p;

        for (uint32_t j = 1u; j <= j_max; ++j) {
            if (r[j] == s0 && r[j + ls - 1u] == s_last &&
                r[0] != P[neg_j_mod] && r[lr - 1u] != P[end_mod] &&
                (ls <= 2u || memcmp(r + j, s, ls) == 0)) {
                /* Check (2.1) interior match r[h] == P[(h - j) % p] for 1 <= h < check_lim */
                int ok = 1;
                uint32_t ph = neg_j_mod + 1u;
                if (ph == p) ph = 0u;
                for (uint32_t h = 1u; h < check_lim; ++h) {
                    if (r[h] != P[ph]) {
                        ok = 0;
                        break;
                    }
                    ph++;
                    if (ph == p) ph = 0u;
                }
                if (ok) {
                    total += mr;
                }
            }
            neg_j_mod = (neg_j_mod == 0u) ? (p - 1u) : (neg_j_mod - 1u);
            end_mod = (end_mod == 0u) ? (p - 1u) : (end_mod - 1u);
        }
    }
    return total;
}

/* Active rule entry attached to a prefix w = v[:|v| - k*p] ONLY when m(v) > B_A(v; m). */
typedef struct {
    int32_t  v_id;
    uint32_t p;
    uint32_t k;
    uint64_t p_hash; /* FNV-1a hash of template P = v[:p] for O(1) deduplication */
    int32_t  next;
} rule_node_t;

typedef struct {
    const uint8_t *P;
    uint64_t       p_hash;
    uint32_t       p;
    uint32_t       max_k;
} dedup_rule_t;

typedef struct {
    sub_entry_t *entries;
    int64_t     *left_sum;
    int64_t     *right_sum;
    uint32_t     num_subs;
    int64_t      W;
} forced_result_t;

static void forced_result_free(forced_result_t *res) {
    free(res->entries);
    free(res->left_sum);
    free(res->right_sum);
    res->entries = NULL;
    res->left_sum = NULL;
    res->right_sum = NULL;
    res->num_subs = 0u;
    res->W = 0;
}

/* Shared core engine: computes exact m(s), left_sum(s), right_sum(s), and W in O(|V|)
 * extension accumulation + O(L) KMP lazy periodicity rules + template-deduplicated B_A evaluation. */
static int scs2_solve_forced_internal(
    const uint8_t *flat_bytes,
    uint32_t flat_len,
    uint32_t n_req,
    const uint32_t *offsets,
    const uint32_t *lengths,
    forced_result_t *res
) {
    memset(res, 0, sizeof(*res));
    if (n_req == 0u) {
        return 0;
    }
    if (!flat_bytes || !offsets || !lengths) {
        return -1;
    }

    uint64_t max_possible64 = 0ULL;
    uint32_t max_len = 0u;
    for (uint32_t i = 0; i < n_req; ++i) {
        uint32_t off = offsets[i];
        uint32_t L = lengths[i];
        if ((uint64_t)off + (uint64_t)L > (uint64_t)flat_len) {
            return -1;
        }
        if (L > max_len) max_len = L;
        max_possible64 += ((uint64_t)L * ((uint64_t)L + 1ULL)) / 2ULL;
        if (max_possible64 > (1ULL << 24)) {
            return -1;
        }
    }
    if (max_len == 0u) {
        return 0;
    }
    uint32_t max_possible = (uint32_t)max_possible64;

    sub_entry_t *entries = (sub_entry_t *)malloc((size_t)(max_possible + 1u) * sizeof(sub_entry_t));
    int32_t *row_ids = (int32_t *)malloc((size_t)(max_len + 1u) * sizeof(int32_t));
    sub_ht_t ht;
    ht.slots = NULL;
    if (!entries || !row_ids || ht_init(&ht, max_possible + 1u) != 0) {
        ht_free(&ht);
        free(row_ids);
        free(entries);
        return -1;
    }

    /* Insert all distinct nonempty substrings while capturing exact O(1) pref_id and suff_id! */
    uint32_t num_subs = 0u;
    for (uint32_t i = 0; i < n_req; ++i) {
        uint32_t base = offsets[i];
        uint32_t L = lengths[i];
        if (L == 0u) continue;
        for (uint32_t rev = 0; rev < L; ++rev) {
            uint32_t a = L - 1u - rev;
            uint64_t h = 14695981039346656037ULL;
            int32_t prev_id = -1;
            for (uint32_t b = a; b < L; ++b) {
                h ^= (uint64_t)flat_bytes[base + b];
                h *= 1099511628211ULL;
                uint32_t slen = b - a + 1u;
                int32_t old_suff = (slen > 1u) ? row_ids[b] : -1;
                int32_t id = ht_find(&ht, entries, flat_bytes, flat_bytes + base + a, slen, h);
                if (id < 0) {
                    id = (int32_t)num_subs++;
                    entries[id].off = base + a;
                    entries[id].len = slen;
                    entries[id].hash = h;
                    entries[id].pref_id = (slen > 1u) ? prev_id : -1;
                    entries[id].suff_id = old_suff;
                    entries[id].m_val = 0;
                    entries[id].is_req = 0u;
                    ht_insert(&ht, h, id);
                }
                if (a == 0u && slen == L) {
                    entries[id].is_req = 1u;
                }
                row_ids[b] = id;
                prev_id = id;
            }
        }
    }

    free(row_ids);
    ht_free(&ht);

    /* Bucket substring IDs by length 1..max_len */
    uint32_t *len_counts = (uint32_t *)calloc((size_t)(max_len + 2u), sizeof(uint32_t));
    uint32_t *len_starts = (uint32_t *)malloc((size_t)(max_len + 2u) * sizeof(uint32_t));
    int32_t  *by_len     = (int32_t  *)malloc((size_t)(num_subs + 1u) * sizeof(int32_t));
    int32_t  *rule_head  = (int32_t  *)malloc((size_t)(num_subs + 1u) * sizeof(int32_t));
    int64_t  *left_sum   = (int64_t  *)calloc((size_t)(num_subs + 1u), sizeof(int64_t));
    int64_t  *right_sum  = (int64_t  *)calloc((size_t)(num_subs + 1u), sizeof(int64_t));
    active_word_t *active_arr = (active_word_t *)malloc((size_t)(num_subs + 1u) * sizeof(active_word_t));
    uint32_t *kmp_pi     = (uint32_t *)malloc((size_t)(max_len + 1u) * sizeof(uint32_t));
    uint32_t  rule_cap   = num_subs + 64u;
    uint32_t  rule_cnt   = 0u;
    rule_node_t *rules   = (rule_node_t *)malloc((size_t)rule_cap * sizeof(rule_node_t));
    uint32_t  dedup_cap  = 64u;
    dedup_rule_t *dedup  = (dedup_rule_t *)malloc((size_t)dedup_cap * sizeof(dedup_rule_t));

    if (!len_counts || !len_starts || !by_len || !rule_head || !left_sum ||
        !right_sum || !active_arr || !kmp_pi || !rules || !dedup) {
        free(len_counts); free(len_starts); free(by_len); free(rule_head);
        free(left_sum); free(right_sum); free(active_arr); free(kmp_pi);
        free(rules); free(dedup); free(entries);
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

    uint32_t active_cnt = 0u;
    block_ctx_t bctx;
    bctx.pool = flat_bytes;
    bctx.active = active_arr;

    /* Descending length recursion: L = max_len .. 1 */
    for (uint32_t L = max_len; L >= 1u; --L) {
        bctx.active_cnt = active_cnt;
        for (uint32_t idx = len_starts[L]; idx < len_starts[L + 1u]; ++idx) {
            int32_t sid = by_len[idx];
            const uint8_t *s = flat_bytes + entries[sid].off;
            int64_t lb = entries[sid].is_req ? 1 : 0;

            /* O(1) exact left/right extension sums already accumulated from length L+1! */
            if (left_sum[sid] > lb) lb = left_sum[sid];
            if (right_sum[sid] > lb) lb = right_sum[sid];

            uint64_t s_cmask = 0ULL;
            uint64_t s_bmask = 0ULL;
            int s_bloom_ready = 0;

            /* Deduplicate rules hitting `sid` by (p, P) keeping ONLY max k per distinct template! */
            if (rule_head[sid] >= 0) {
                uint32_t dedup_cnt = 0u;
                for (int32_t rn = rule_head[sid]; rn >= 0; rn = rules[rn].next) {
                    const uint8_t *P = flat_bytes + entries[rules[rn].v_id].off;
                    uint32_t p = rules[rn].p;
                    uint32_t k = rules[rn].k;
                    uint64_t ph = rules[rn].p_hash;
                    int found = 0;
                    for (uint32_t di = 0; di < dedup_cnt; ++di) {
                        if (dedup[di].p == p && dedup[di].p_hash == ph &&
                            memcmp(dedup[di].P, P, p) == 0) {
                            if (k > dedup[di].max_k) dedup[di].max_k = k;
                            found = 1;
                            break;
                        }
                    }
                    if (!found) {
                        if (dedup_cnt >= dedup_cap) {
                            dedup_cap *= 2u;
                            dedup_rule_t *nd = (dedup_rule_t *)realloc(dedup, (size_t)dedup_cap * sizeof(dedup_rule_t));
                            if (!nd) {
                                free(len_counts); free(len_starts); free(by_len); free(rule_head);
                                free(left_sum); free(right_sum); free(active_arr); free(kmp_pi);
                                free(rules); free(dedup); free(entries);
                                return -1;
                            }
                            dedup = nd;
                        }
                        dedup[dedup_cnt].P = P;
                        dedup[dedup_cnt].p_hash = ph;
                        dedup[dedup_cnt].p = p;
                        dedup[dedup_cnt].max_k = k;
                        dedup_cnt++;
                    }
                }
                compute_word_bloom(s, L, &s_cmask, &s_bmask);
                s_bloom_ready = 1;
                for (uint32_t di = 0; di < dedup_cnt; ++di) {
                    int64_t bs = eval_blocking_sum(&bctx, dedup[di].P, dedup[di].p, s, L, s_cmask, s_bmask);
                    int64_t cand = bs + (int64_t)dedup[di].max_k + 1;
                    if (cand > lb) lb = cand;
                }
            }

            if (lb > (int64_t)INT32_MAX) {
                free(len_counts); free(len_starts); free(by_len); free(rule_head);
                free(left_sum); free(right_sum); free(active_arr); free(kmp_pi);
                free(rules); free(dedup); free(entries);
                return -1;
            }
            entries[sid].m_val = (int32_t)lb;
            if (lb > 0) {
                if (L >= 2u) {
                    left_sum[entries[sid].suff_id] += lb;
                    right_sum[entries[sid].pref_id] += lb;

                    /* O(L) KMP border chain enumerates ALL periods 1 <= p < L of s! */
                    kmp_pi[0] = 0u;
                    uint32_t j = 0u;
                    for (uint32_t i = 1u; i < L; ++i) {
                        while (j > 0u && s[i] != s[j]) j = kmp_pi[j - 1u];
                        if (s[i] == s[j]) j++;
                        kmp_pi[i] = j;
                    }
                    uint32_t border = kmp_pi[L - 1u];
                    if (border > 0u && !s_bloom_ready) {
                        compute_word_bloom(s, L, &s_cmask, &s_bmask);
                        s_bloom_ready = 1;
                    }
                    while (border > 0u) {
                        uint32_t p = L - border;
                        int64_t bv = eval_blocking_sum(&bctx, s, p, s, L, s_cmask, s_bmask);
                        if (lb > bv) {
                            uint64_t p_hash = fnv1a_bytes(s, p);
                            int32_t cur_w = sid;
                            uint32_t rem = L;
                            for (uint32_t k = 1u; rem > p; ++k) {
                                for (uint32_t st = 0; st < p; ++st) {
                                    cur_w = entries[cur_w].pref_id;
                                }
                                rem -= p;
                                if (rule_cnt >= rule_cap) {
                                    if (rule_cap > (1u << 26)) {
                                        free(len_counts); free(len_starts); free(by_len); free(rule_head);
                                        free(left_sum); free(right_sum); free(active_arr); free(kmp_pi);
                                        free(rules); free(dedup); free(entries);
                                        return -1;
                                    }
                                    rule_cap *= 2u;
                                    rule_node_t *nr = (rule_node_t *)realloc(rules, (size_t)rule_cap * sizeof(rule_node_t));
                                    if (!nr) {
                                        free(len_counts); free(len_starts); free(by_len); free(rule_head);
                                        free(left_sum); free(right_sum); free(active_arr); free(kmp_pi);
                                        free(rules); free(dedup); free(entries);
                                        return -1;
                                    }
                                    rules = nr;
                                }
                                rules[rule_cnt].v_id = sid;
                                rules[rule_cnt].p = p;
                                rules[rule_cnt].k = k;
                                rules[rule_cnt].p_hash = p_hash;
                                rules[rule_cnt].next = rule_head[cur_w];
                                rule_head[cur_w] = (int32_t)rule_cnt++;
                            }
                        }
                        border = kmp_pi[border - 1u];
                    }
                }

                /* Only words of length >= 3 can EVER contribute to B_A(s; m) (since lr >= ls + 2 >= 3)! */
                if (L >= 3u) {
                    active_word_t *aw = &active_arr[active_cnt++];
                    aw->off = entries[sid].off;
                    aw->len = L;
                    aw->m_val = (int32_t)lb;
                    aw->_pad = 0u;
                    const uint8_t *mid = s + 1u;
                    const uint32_t mlen = L - 2u;
                    compute_word_bloom(mid, mlen, &aw->mid_char_mask, &aw->mid_bi_mask);
                    /* Precompute KMP period bitmask of mid = s[1..L-2] for O(1) filtering! */
                    uint64_t pmask = 0ULL;
                    if (mlen >= 2u) {
                        kmp_pi[0] = 0u;
                        uint32_t j2 = 0u;
                        for (uint32_t i2 = 1u; i2 < mlen; ++i2) {
                            while (j2 > 0u && mid[i2] != mid[j2]) j2 = kmp_pi[j2 - 1u];
                            if (mid[i2] == mid[j2]) j2++;
                            kmp_pi[i2] = j2;
                        }
                        uint32_t b2 = kmp_pi[mlen - 1u];
                        while (b2 > 0u) {
                            uint32_t mp = mlen - b2;
                            if (mp < 64u) pmask |= (1ULL << mp);
                            b2 = kmp_pi[b2 - 1u];
                        }
                    }
                    aw->mid_per_mask = pmask;
                }
            }
        }
        if (L == 1u) break;
    }

    int64_t W = 0;
    for (uint32_t idx = len_starts[1u]; idx < len_starts[2u]; ++idx) {
        W += (int64_t)entries[by_len[idx]].m_val;
    }

    free(len_counts);
    free(len_starts);
    free(by_len);
    free(rule_head);
    free(active_arr);
    free(kmp_pi);
    free(rules);
    free(dedup);

    res->entries = entries;
    res->left_sum = left_sum;
    res->right_sum = right_sum;
    res->num_subs = num_subs;
    res->W = W;
    return 0;
}

/*
 * Exported API #1: Full forced occurrence counts m(s) for all distinct nonempty substrings.
 */
SCS2_API int scs2_forced_counts(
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
) {
    if (!out_num_subs || !out_W) {
        return -1;
    }
    if (n_req == 0u) {
        *out_num_subs = 0u;
        *out_W = 0;
        return 0;
    }
    if (!flat_bytes || !offsets || !lengths || !out_off || !out_len || !out_m) {
        return -1;
    }
    forced_result_t res;
    if (scs2_solve_forced_internal(flat_bytes, flat_len, n_req, offsets, lengths, &res) != 0) {
        return -1;
    }
    if (res.num_subs > out_cap) {
        forced_result_free(&res);
        return -1;
    }
    for (uint32_t i = 0; i < res.num_subs; ++i) {
        out_off[i] = res.entries[i].off;
        out_len[i] = res.entries[i].len;
        out_m[i]   = res.entries[i].m_val;
    }
    *out_num_subs = res.num_subs;
    *out_W = res.W;
    forced_result_free(&res);
    return 0;
}

/*
 * Exported API #2: Direct sparse base-graph edge multiplicities u(s), d(s) (eq. 2.8).
 * Emits ONLY substrings where u(s) > 0 or d(s) > 0, plus total |V \ {eps}| and W.
 */
SCS2_API int scs2_base_edges(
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
) {
    if (!out_num_subs || !out_num_edges || !out_W) {
        return -1;
    }
    if (n_req == 0u) {
        *out_num_subs = 0u;
        *out_num_edges = 0u;
        *out_W = 0;
        return 0;
    }
    if (!flat_bytes || !offsets || !lengths || !out_off || !out_len || !out_u || !out_d) {
        return -1;
    }
    forced_result_t res;
    if (scs2_solve_forced_internal(flat_bytes, flat_len, n_req, offsets, lengths, &res) != 0) {
        return -1;
    }
    uint32_t ecnt = 0u;
    for (uint32_t i = 0; i < res.num_subs; ++i) {
        int64_t ms = (int64_t)res.entries[i].m_val;
        if (ms <= 0) continue;
        int64_t lu = ms - res.left_sum[i];
        int64_t ld = ms - res.right_sum[i];
        if (lu < 0 || ld < 0) {
            forced_result_free(&res);
            return -1;
        }
        if (lu > 0 || ld > 0) {
            if (ecnt >= out_cap) {
                forced_result_free(&res);
                return -1;
            }
            out_off[ecnt] = res.entries[i].off;
            out_len[ecnt] = res.entries[i].len;
            out_u[ecnt]   = (int32_t)lu;
            out_d[ecnt]   = (int32_t)ld;
            ecnt++;
        }
    }
    *out_num_subs = res.num_subs;
    *out_num_edges = ecnt;
    *out_W = res.W;
    forced_result_free(&res);
    return 0;
}

/* =========================================================================
 * Native C11 Exact Held-Karp DP Oracle for SCS (n <= 20)
 * ========================================================================= */

SCS2_API int scs2_held_karp(
    uint32_t n,
    const int32_t *lengths,
    const int32_t *overlap_flat,
    int32_t *out_opt_len,
    int32_t *out_order
) {
    if (!lengths || !overlap_flat || !out_opt_len || !out_order || n == 0u || n > 20u) {
        return -1;
    }
    const int32_t INF = 0x3FFFFFFF;
    /* Validate all lengths and overlap matrix entries upfront to prevent signed overflow UB */
    int64_t total_len_sum = 0;
    for (uint32_t i = 0; i < n; ++i) {
        if (lengths[i] < 0 || lengths[i] >= INF) {
            return -1;
        }
        total_len_sum += (int64_t)lengths[i];
        for (uint32_t j = 0; j < n; ++j) {
            int32_t ov = overlap_flat[(size_t)i * n + j];
            int32_t min_ij = (lengths[i] < lengths[j]) ? lengths[i] : lengths[j];
            if (ov < 0 || ov > min_ij) {
                return -1;
            }
        }
    }
    if (total_len_sum >= (int64_t)INF) {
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
                uint32_t nxt = scs2_ctz32(bit);
                rem ^= bit;
                int64_t cand64 = (int64_t)cur + (int64_t)lengths[nxt] - (int64_t)ov_row[nxt];
                if (cand64 < 0 || cand64 >= (int64_t)INF) continue;
                int32_t cand = (int32_t)cand64;
                size_t ncell = (size_t)(mask | bit) * n + nxt;
                if (cand < dp[ncell]) {
                    dp[ncell] = cand;
                    parent[ncell] = (int8_t)last;
                }
            }
        }
    }
    int32_t best_len = INF;
    int32_t best_last = -1;
    size_t frow = (size_t)full * n;
    for (uint32_t i = 0; i < n; ++i) {
        if (dp[frow + i] < best_len) {
            best_len = dp[frow + i];
            best_last = (int32_t)i;
        }
    }
    if (best_last < 0 || best_len >= INF) {
        free(dp);
        free(parent);
        return -1;
    }
    uint32_t mask = full;
    int32_t cur = best_last;
    for (int32_t pos = (int32_t)n - 1; pos >= 0; --pos) {
        if (cur < 0 || (uint32_t)cur >= n) {
            free(dp);
            free(parent);
            return -1;
        }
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
