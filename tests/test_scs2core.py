"""Comprehensive Oracle & Adversarial Verification Suite for SCS2-Core v1.0.0.

Suites:
  [1] C11 vs Pure-Python bit-exact parity (forced counts, sparse base edges, full solver,
      embedded NUL bytes, non-ASCII Unicode fallback, and long-period p >= 64 fallback)
  [2] Exact Held-Karp DP oracle: W <= OPT <= |T| <= 2*W <= 2*OPT across 500+ instances
  [3] Shibata (Sep 1, 2026, arXiv:2609.01365v1) & Chukhin et al. (Nov 6, 2026, v2) Greedy
      counterexamples: default Greedy AND step-verified worst-tie Greedy (> 2.0x OPT!) vs SCS2-Core (1.000x OPT)
  [4] Synthetic tandem-repeat DNA shotgun + real-world non-synthetic source-code reassembly
  [5] Direct unit tests of Section 4-6 subroutines (band join, collective link, short contact, host requests)
  [6] End-to-end adversarial branch-coverage witnesses exercising all 8 core Sections 5-6 paths
"""

from __future__ import annotations

from collections import Counter
import argparse
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scs2core.scs2 import (
    HostRequestBundle,
    Layer,
    Record,
    _compute_base_edges_fast,
    compute_forced_counts,
    compute_forced_counts_py,
    emit_band_join,
    emit_collective_link,
    emit_collective_short_contact_link,
    exact_scs_held_karp,
    fulfill_host_requests,
    greedy_scs,
    has_c11_accelerator,
    max_overlap,
    preprocess_strings,
    scs_2approx,
)


def _x_word(n: int) -> str:
    return ("yx" * (n // 2)) if (n % 2 == 0) else ("x" + "yx" * ((n - 1) // 2))


def _csubstr(w: str, k: int, j: int) -> str:
    p = len(w)
    reps = (j - 1 + k + p - 1) // p
    return (w * reps)[j - 1 : j - 1 + k]


def shibata_instance(s: int, t: int = 1) -> list[str]:
    """Construct Shibata (Sep 1, 2026, arXiv:2609.01365v1) k-SCS instance S_{k,t} for k = 2s >= 10."""
    k = 2 * s
    out: list[str] = []
    for i in range(t):
        bi = chr(ord("B") + i)
        U = "xa" + _x_word(s - 3) + bi + "xa" + _x_word(s - 3) + "y"
        V = "xa" + _x_word(s - 3) + bi
        W = "xa" + _x_word(s - 1) + bi
        for j in range(1, k + 1):
            out.append(_csubstr(U, k, j))
        for j in range(1, s + 1):
            out.append(_csubstr(V, k, j))
        for j in range(1, s + 3):
            out.append(_csubstr(W, k, j))
    return out


def certified_shibata_v1_greedy(s: int, t: int) -> tuple[str, int]:
    """Execute Shibata (arXiv:2609.01365v1, Section 5) valid maximum-overlap Greedy schedule.

    Verifies at phase transitions (and every Phase-2 merge) that the chosen pair attains the
    exact global maximum overlap over all distinct ordered pairs in the current pool.
    Returns (superstring, verified_merge_count).
    """
    k = 2 * s
    pool: list[str] = []
    u_groups: list[list[str]] = []
    v_groups: list[list[str]] = []
    w_groups: list[list[str]] = []
    for i in range(t):
        bi = chr(ord("B") + i)
        U = "xa" + _x_word(s - 3) + bi + "xa" + _x_word(s - 3) + "y"
        V = "xa" + _x_word(s - 3) + bi
        W = "xa" + _x_word(s - 1) + bi
        ug = [_csubstr(U, k, j) for j in list(range(4, k + 1)) + [1, 2, 3]]
        vg = [_csubstr(V, k, j) for j in list(range(2, s + 1)) + [1]]
        wg = [_csubstr(W, k, j) for j in list(range(6, s + 3)) + list(range(1, 6))]
        u_groups.append(ug)
        v_groups.append(vg)
        w_groups.append(wg)
        pool.extend(ug)
        pool.extend(vg)
        pool.extend(wg)

    merges = 0

    def verified_merge(a: str, b: str, expected_ov: int, *, check_global_max: bool) -> str:
        nonlocal merges
        ov_ab = max_overlap(a, b)
        assert ov_ab == expected_ov, f"Expected ov={expected_ov}, got {ov_ab}"
        if check_global_max:
            gmax = max(max_overlap(x, y) for x in pool for y in pool if x is not y)
            assert ov_ab == gmax, f"Invalid greedy move: ov={ov_ab} < global maxov={gmax}"
        merged = a + b[ov_ab:]
        pool.remove(a)
        pool.remove(b)
        assert not any(other in merged for other in pool)
        pool.append(merged)
        merges += 1
        return merged

    u_hats: list[str] = []
    v_hats: list[str] = []
    w_hats: list[str] = []
    first = True
    check_all_p1 = (t <= 2 and s <= 6)
    for i in range(t):
        for grp, dest in [(u_groups[i], u_hats), (v_groups[i], v_hats), (w_groups[i], w_hats)]:
            cur = grp[0]
            for nxt in grp[1:]:
                cur = verified_merge(cur, nxt, k - 1, check_global_max=(check_all_p1 or first))
                first = False
            dest.append(cur)

    for i in range(t):
        verified_merge(v_hats[i], u_hats[i], s - 3, check_global_max=True)

    while len(pool) > 1:
        best_ov = -1
        best_pair = (0, 1)
        for i in range(len(pool)):
            for j in range(len(pool)):
                if i != j:
                    o = max_overlap(pool[i], pool[j])
                    if o > best_ov:
                        best_ov = o
                        best_pair = (i, j)
        i, j = best_pair
        verified_merge(pool[i], pool[j], best_ov, check_global_max=False)

    return pool[0], merges


def test_1_c11_vs_python_parity_and_edge_cases() -> None:
    rng = random.Random(20261213)
    for t in range(200):
        alpha = rng.choice(["ab", "abc", "ACGT"])
        S = ["".join(rng.choice(alpha) for _ in range(rng.randint(2, 13))) for _ in range(rng.randint(2, 9))]
        req = preprocess_strings(S)
        Vc, mc, Wc = compute_forced_counts(req, use_c11=True)
        Vp, mp, Wp = compute_forced_counts_py(req)
        assert Vc == Vp and mc == mp and Wc == Wp, f"C11/Python forced_counts mismatch on trial {t}"
        be_c = _compute_base_edges_fast(req, use_c11=True)
        be_p = _compute_base_edges_fast(req, use_c11=False)
        assert be_c == be_p, f"C11/Python base_edges mismatch on trial {t}"

    # Edge cases: empty, NUL bytes, non-ASCII Unicode fallback, and period >= 64 fallback
    long_per = ("abcdefghij" * 7) + "X"
    edge_sets = [
        [],
        [""],
        ["a"],
        ["\x00", "\x00a", "a\x00", "\x00\x00a", "a\x00\x00"],
        ["привет", "ветмир", "мир!"],
        ["αβγαβγ", "βγαβγα", "γαβγαβ"],
        [long_per[:68], long_per[2:70], "Z" + long_per[:66] + "Q"],
    ]
    for S in edge_sets:
        rc = scs_2approx(S, use_c11=True)
        rp = scs_2approx(S, use_c11=False)
        assert rc == rp, f"C11/Python scs_2approx mismatch on edge case {S!r}"
        for s in preprocess_strings(S):
            assert s in rc.superstring

    assert isinstance(has_c11_accelerator(), bool)
    print(f"[1/6] C11 vs Python bit-exact parity (200 random + 7 NUL/Unicode/p>=64 edges, c11={has_c11_accelerator()}) -> PASS")


def test_2_exact_held_karp_oracle_500_instances() -> None:
    rng = random.Random(20261214)
    edge_cases = [
        [], [""], ["a"], ["aaaaaa"], ["abababa", "bababab"],
        ["caaaa", "aaaab", "baaac"], ["caaaaaaaa", "aaaaaaaab", "baaaaaaac"],
        ["abc" * 4, "bca" * 4, "cab" * 4, "ab" * 5],
        ["AAACCCGGGTTT", "CCGGGTTTAAA", "GGGTTTAAACCC", "TTTAAACCCGGG"],
    ]
    max_ratio_opt = 0.0
    total = 0

    for S in edge_cases:
        res = scs_2approx(S)
        opt, _ = exact_scs_held_karp(S)
        assert res.lower_bound_W <= opt <= res.length <= 2 * res.lower_bound_W <= 2 * opt
        if opt > 0:
            max_ratio_opt = max(max_ratio_opt, res.length / opt)
        total += 1

    for trial in range(500):
        alpha = rng.choice(["ab", "abc", "ACGT"])
        n = rng.randint(2, 10)
        if trial % 3 == 0:
            motifs = ["".join(rng.choice(alpha) for _ in range(rng.randint(1, 4))) for _ in range(rng.randint(2, 4))]
            S = [
                (rng.choice(motifs) * rng.randint(2, 5))[: rng.randint(4, 13)]
                + (rng.choice(motifs) * rng.randint(1, 3))[: rng.randint(0, 5)]
                for _ in range(n)
            ]
        else:
            S = ["".join(rng.choice(alpha) for _ in range(rng.randint(2, 10))) for _ in range(n)]
        res = scs_2approx(S)
        opt, _ = exact_scs_held_karp(S)
        assert res.lower_bound_W <= opt <= res.length <= 2 * res.lower_bound_W <= 2 * opt
        if opt > 0:
            max_ratio_opt = max(max_ratio_opt, res.length / opt)
        total += 1

    print(
        f"[2/6] Exact Held-Karp Oracle ({total} instances): 100% W <= OPT <= |T| <= 2*W <= 2*OPT "
        f"(max |T|/OPT={max_ratio_opt:.4f}) -> PASS"
    )


def test_3_shibata_2026_greedy_counterexamples() -> None:
    for s, t in [(5, 1), (5, 2), (6, 2), (7, 2), (8, 3)]:
        k = 2 * s
        S = shibata_instance(s, t)
        res = scs_2approx(S)
        g = greedy_scs(S)
        exact_lb = len(S) + (k - 1)
        assert res.length == exact_lb, f"Expected exact OPT={exact_lb} on Shibata({s},{t}), got {res.length}"
        assert res.length < len(g), f"SCS2-Core should strictly beat Greedy on Shibata({s},{t})"
        print(
            f"      - Shibata(s={s}, t={t}, k={k:2d}, |S|={len(S):3d}): "
            f"SCS2-Core={res.length:3d} (EXACT 1.000x OPT!) vs Greedy={len(g):3d} ({len(g)/res.length:.2f}x OPT)"
        )

    # Certified step-verified Shibata v1 worst-tie Greedy strictly exceeding 2.0x OPT!
    S_big = shibata_instance(10, 8)
    res_big = scs_2approx(S_big)
    g_cert, merges = certified_shibata_v1_greedy(10, 8)
    opt_big = len(S_big) + 19
    assert res_big.length == opt_big
    assert all(x in g_cert for x in S_big)
    assert len(g_cert) > 2 * opt_big, f"Expected certified worst-tie Greedy > 2*OPT, got {len(g_cert)} vs 2*{opt_big}"
    print(
        f"      - Shibata(s=10, t=8, k=20, |S|={len(S_big)}): "
        f"SCS2-Core={res_big.length} (1.000x OPT) vs CertWorstTieGreedy={len(g_cert)} "
        f"({len(g_cert)/opt_big:.4f}x OPT > 2.00!, {merges} verified merges)"
    )
    print("[3/6] Shibata (arXiv:2609.01365v1) Greedy Counterexamples -> PASS")


def test_4_dna_and_real_source_reassembly() -> None:
    rng = random.Random(20261215)
    for _ in range(15):
        genome = (
            "".join(rng.choice("ACGT") for _ in range(18))
            + ("ACG" * rng.randint(4, 7))
            + "".join(rng.choice("ACGT") for _ in range(16))
            + ("AT" * rng.randint(5, 8))
            + "".join(rng.choice("ACGT") for _ in range(18))
        )
        read_len = 14
        reads = [genome[i : i + read_len] for i in range(0, len(genome) - read_len + 1, 5)]
        reads.append(genome[-read_len:])
        rng.shuffle(reads)
        res = scs_2approx(reads)
        assert res.lower_bound_W <= len(genome)
        assert res.length <= 2 * res.lower_bound_W
        for r in reads:
            assert r in res.superstring

    # Non-synthetic real source-code windows from src/scs2_core.c & lean/SCS2CoreBridge.lean
    for rel_path, start, span, k, step in [
        ("src/scs2_core.c", 500, 360, 22, 11),
        ("lean/SCS2CoreBridge.lean", 1000, 360, 22, 11),
    ]:
        text = (ROOT / rel_path).read_text(encoding="utf-8")
        chunk = text[start : start + span]
        reads = [chunk[i : i + k] for i in range(0, len(chunk) - k + 1, step)] + [chunk[-k:]]
        res = scs_2approx(reads)
        assert res.lower_bound_W <= len(chunk)
        assert res.length <= 2 * res.lower_bound_W
        for r in reads:
            assert r in res.superstring

    print("[4/6] Tandem-repeat DNA shotgun (15 genomes) + real C11/Lean source reassembly -> PASS")


def test_5_section4_to_6_subroutine_units() -> None:
    l0 = Layer(0, 0, "ba", 2, [5, 6])
    l1 = Layer(1, 0, "ba", 2, [7, 8])
    edges: list[tuple[str, str, str]] = []
    assert emit_band_join("ba", 0, l1.f(0), l0.l(0), 2, edges) <= 2
    edges2: list[tuple[str, str, str]] = []
    assert emit_collective_link([l0, l1], 0, 5, edges2) == 4
    edges3: list[tuple[str, str, str]] = []
    c_sc, sc_word = emit_collective_short_contact_link([l0, l1], 0, -1, 2, 3, edges3)
    assert c_sc == 4 and len(sc_word) <= 3

    host = Layer(10, 2, "bababaaaa", 9, [9, 9, 9, 9, 9, 9, 9, 9, 9])
    c1_lyr = Layer(11, 0, "ba", 2, [3, 5])
    rec1 = Record(host, 0, 5, 0, 5, 0)
    bun1 = HostRequestBundle(0, "ba", 2, rec1, [c1_lyr], [3])

    c2_lyr = Layer(12, 1, "a", 1, [3])
    rec2 = Record(host, 5, 9, 0, 4, -5)
    bun2 = HostRequestBundle(1, "a", 1, rec2, [c2_lyr], [2])

    h_edges: list[tuple[str, str, str]] = []
    h_cost = fulfill_host_requests(host, [bun1, bun2], h_edges)
    assert h_cost <= 9 + 2 + 1
    assert host.rooted and c1_lyr.rooted and c2_lyr.rooted
    indeg: Counter[str] = Counter()
    outdeg: Counter[str] = Counter()
    for u, _, v in h_edges:
        outdeg[u] += 1
        indeg[v] += 1
    assert indeg == outdeg, "Host request edges not balanced!"
    print("[5/6] Section 4-6 subroutine unit tests (band/collective/short-contact/host-requests) -> PASS")


def test_6_end_to_end_branch_coverage_witnesses() -> None:
    """Minimal adversarial witnesses guaranteeing real end-to-end execution of all 8 core Sections 5-6 paths."""
    witnesses: dict[str, list[str]] = {
        "easy_upper_eps": ["XababababababaY"],
        "collective_blocks": ["aaabaaaaaa", "abaaaaaaaab"],
        "tree_links_executed": ["aaabaaaaaa", "abaaaaaaaab"],
        "requests_sent": ["aaaaaaaaaabaaa", "aaabaaaaaaa"],
        "host_requests_fulfilled": ["aaaaaaaaaabaaa", "aaabaaaaaaa"],
        "cycles_len2plus_opened": ["abbcabb", "bbcabbc", "bcabbcabcabca", "bcabcabcabbca"],
        "ind_root_eps": [
            "aaabaaabaaa", "aabaaabaaab", "abaaabaabababa", "abababaabaaaba",
            "abababaabababa", "ababababababa", "baaabaaabaa", "babababababab",
        ],
        "individual_blocks": [
            "aadbbaadbbaadb", "adbadbadbad", "adbbaadbbaadbb", "baadbbaadbbaad",
            "badbadbadba", "bbaadbbaadbbaa", "bdcdbdcdbd", "dbadbadbadb",
            "dbadbadbbaadbb", "dbadbadbdcdbd", "dbbaadbbdbadba", "dbdcdbdcdb",
            "dbdcdbddbadba",
        ],
    }
    totals: Counter[str] = Counter()
    for expected_branch, S in witnesses.items():
        rc = scs_2approx(S, use_c11=True)
        rp = scs_2approx(S, use_c11=False)
        assert rc == rp, f"C11/Py parity mismatch on branch witness {expected_branch}"
        assert rc.length <= 2 * rc.lower_bound_W
        for s in S:
            assert s in rc.superstring
        assert rc.branch_stats.get(expected_branch, 0) > 0, (
            f"Witness failed to trigger {expected_branch}: got {rc.branch_stats}"
        )
        totals.update(rc.branch_stats)

    print(f"[6/6] End-to-end Sections 5-6 branch coverage witnesses (8/8 triggered) -> PASS ({dict(sorted(totals.items()))})")


def run_adversarial_fuzz(trials: int) -> None:
    """Optional extended adversarial fuzz mode (`python tests/test_scs2core.py --fuzz 2000`)."""
    rng = random.Random(2026121388)
    hits: Counter[str] = Counter()
    for t in range(trials):
        if t % 2 == 0:
            pa = rng.uniform(0.65, 0.88)
            S = ["".join("a" if rng.random() < pa else "b" for _ in range(rng.randint(4, 15))) for _ in range(rng.randint(3, 12))]
        else:
            alpha = rng.choice(["ab", "abc", "ACGT"])
            S = ["".join(rng.choice(alpha) for _ in range(rng.randint(2, 13))) for _ in range(rng.randint(2, 10))]
        req = preprocess_strings(S)
        res = scs_2approx(req)
        assert res.length <= 2 * res.lower_bound_W
        for s in req:
            assert s in res.superstring
        if t % 5 == 0:
            assert _compute_base_edges_fast(req, use_c11=True) == _compute_base_edges_fast(req, use_c11=False)
        hits.update(res.branch_stats)
    print(f"[FUZZ] {trials}/{trials} adversarial fuzz instances PASSED (branches={dict(sorted(hits.items()))})")


def main() -> None:
    ap = argparse.ArgumentParser(description="SCS2-Core verification suite")
    ap.add_argument("--fuzz", type=int, default=0, help="Run N extra adversarial fuzz trials")
    args = ap.parse_args()
    t0 = time.perf_counter()
    print("=" * 84)
    print("SCS2-Core v1.0.0 — Factor-2 Shortest Common Superstring Verification Suite")
    print("=" * 84)
    test_1_c11_vs_python_parity_and_edge_cases()
    test_2_exact_held_karp_oracle_500_instances()
    test_3_shibata_2026_greedy_counterexamples()
    test_4_dna_and_real_source_reassembly()
    test_5_section4_to_6_subroutine_units()
    test_6_end_to_end_branch_coverage_witnesses()
    if args.fuzz > 0:
        run_adversarial_fuzz(args.fuzz)
    print("=" * 84)
    print(f"ALL 6/6 SCS2-CORE VERIFICATION SUITES PASSED (0 failures) in {time.perf_counter() - t0:.2f}s")
    print("=" * 84)


if __name__ == "__main__":
    main()
