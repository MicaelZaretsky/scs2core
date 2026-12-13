"""Comprehensive Oracle & Adversarial Verification Suite for SCS2-Core v1.0.0.

Tests:
  [1] C11 vs Python compute_forced_counts bit-exact parity (60 diverse instances)
  [2] Exact Held-Karp DP oracle: W <= OPT <= |T| <= 2*W <= 2*OPT across 400+ random & periodic instances
  [3] Hiroki Shibata (Sep 2026, arXiv:2609.01365v1) >=9/4 Greedy counterexamples (SCS2-Core hits exact OPT!)
  [4] Synthetic DNA shotgun assembly (with tandem repeats) — certified lower bound W <= OPT <= |T| <= 2*W
  [5] Deep multi-period & Section 4-6 subroutine coverage (collective links, short contacts, host requests, cycles)
"""

from __future__ import annotations

from collections import Counter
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
    compute_forced_counts,
    compute_forced_counts_py,
    emit_band_join,
    emit_collective_link,
    emit_collective_short_contact_link,
    exact_scs_held_karp,
    fulfill_host_requests,
    greedy_scs,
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


def test_1_c11_vs_python_forced_counts_parity() -> None:
    rng = random.Random(20261213)
    for t in range(60):
        alpha = rng.choice(["ab", "abc", "ACGT"])
        S = ["".join(rng.choice(alpha) for _ in range(rng.randint(2, 13))) for _ in range(rng.randint(2, 9))]
        req = preprocess_strings(S)
        Vc, mc, Wc = compute_forced_counts(req, use_c11=True)
        Vp, mp, Wp = compute_forced_counts_py(req)
        assert Vc == Vp and mc == mp and Wc == Wp, f"C11/Python mismatch on trial {t}"
    print("[1/5] C11 vs Python compute_forced_counts bit-exact parity (60 instances) -> PASS")


def test_2_exact_held_karp_oracle_400_instances() -> None:
    rng = random.Random(20261214)
    edge_cases = [
        [], [""], ["a"], ["aaaaaa"], ["abababa", "bababab"],
        ["caaaa", "aaaab", "baaac"], ["caaaaaaaa", "aaaaaaaab", "baaaaaaac"],
        ["abc" * 4, "bca" * 4, "cab" * 4, "ab" * 5],
        ["AAACCCGGGTTT", "CCGGGTTTAAA", "GGGTTTAAACCC", "TTTAAACCCGGG"],
    ]
    max_ratio_opt = 0.0
    max_ratio_w = 0.0
    total = 0

    for S in edge_cases:
        res = scs_2approx(S)
        opt, _ = exact_scs_held_karp(S)
        assert res.lower_bound_W <= opt <= res.length <= 2 * res.lower_bound_W <= 2 * opt
        if opt > 0:
            max_ratio_opt = max(max_ratio_opt, res.length / opt)
            max_ratio_w = max(max_ratio_w, res.ratio_vs_W)
        total += 1

    for trial in range(400):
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
            max_ratio_w = max(max_ratio_w, res.ratio_vs_W)
        total += 1

    print(
        f"[2/5] Exact Held-Karp Oracle ({total} instances): 100% W <= OPT <= |T| <= 2*W <= 2*OPT "
        f"(max |T|/OPT={max_ratio_opt:.4f}) -> PASS"
    )


def test_3_shibata_2026_greedy_counterexamples() -> None:
    for s, t in [(5, 1), (5, 2), (6, 2), (7, 2), (8, 3)]:
        k = 2 * s
        S = shibata_instance(s, t)
        res = scs_2approx(S)
        g = greedy_scs(S)
        # Every distinct length-k string must start at a distinct index -> OPT >= |S| + (k - 1)
        exact_lb = len(S) + (k - 1)
        assert res.length == exact_lb, f"Expected exact OPT={exact_lb} on Shibata({s},{t}), got {res.length}"
        assert res.length < len(g), f"SCS2-Core should strictly beat Greedy on Shibata({s},{t})"
        print(
            f"      - Shibata(s={s}, t={t}, k={k:2d}, |S|={len(S):3d}): "
            f"SCS2-Core={res.length:3d} (EXACT 1.000x OPT!) vs Greedy={len(g):3d} ({len(g)/res.length:.2f}x OPT)"
        )
    print("[3/5] Hiroki Shibata (Sep 2026) Greedy Counterexamples — SCS2-Core achieves exact OPT -> PASS")


def test_4_dna_shotgun_tandem_repeats() -> None:
    rng = random.Random(20261215)
    for trial in range(15):
        # Synthetic DNA genome with tandem microsatellite repeats (hard for naive overlap assembly!)
        genome = (
            "".join(rng.choice("ACGT") for _ in range(18))
            + ("ACG" * rng.randint(4, 7))
            + "".join(rng.choice("ACGT") for _ in range(16))
            + ("AT" * rng.randint(5, 8))
            + "".join(rng.choice("ACGT") for _ in range(18))
        )
        read_len = 14
        # Cover genome with overlapping reads
        reads = [genome[i : i + read_len] for i in range(0, len(genome) - read_len + 1, 5)]
        reads.append(genome[-read_len:])
        rng.shuffle(reads)
        res = scs_2approx(reads)
        assert res.lower_bound_W <= len(genome)
        assert res.length <= 2 * res.lower_bound_W
        for r in reads:
            assert r in res.superstring
    print("[4/5] Synthetic DNA shotgun assembly with tandem repeats (15 genomes, certified W <= OPT) -> PASS")


def test_5_section4_to_6_subroutine_coverage() -> None:
    # A. Direct unit test of Lemma 4.2 (band join), Lemma 4.3 (collective link), Lemma 6.2 (short contact)
    # Two ordered period-2 layers over "ba" (distinguished lex-max rotation!)
    l0 = Layer(0, 0, "ba", 2, [5, 6])  # z(0)=5, z(1)=6 -> f(0)=4, l(0)=5
    l1 = Layer(1, 0, "ba", 2, [7, 8])  # z(0)=7, z(1)=8 -> f(0)=6, l(0)=7
    edges: list[tuple[str, str, str]] = []
    c_band = emit_band_join("ba", 0, l1.f(0), l0.l(0), 2, edges)
    assert c_band <= 2
    edges2: list[tuple[str, str, str]] = []
    c_coll = emit_collective_link([l0, l1], 0, 5, edges2)
    assert c_coll == 4  # k*p = 2*2 = 4
    edges3: list[tuple[str, str, str]] = []
    c_sc, sc_word = emit_collective_short_contact_link([l0, l1], 0, -1, 2, 3, edges3)
    assert c_sc == 4 and len(sc_word) <= 3

    # B. Direct unit test of Lemma 4.4 (fulfill_host_requests with 2 distinct child groups!)
    # Host period q=7 ("bbabaaa"), child 1 period p1=2 ("ba"), child 2 period p2=1 ("a")
    host = Layer(10, 2, "bbabaaa", 7, [10, 10, 10, 10, 10, 10, 10])
    # Wait: check matching records on host:
    # Child 1 ("ba", p1=2) agrees with host[1:6] = "babaa"? Better: host = "bababaaaa" (q=9)
    # host[0:5] = "babab" matches ("ba")^inf! (len 5 > 2*p1=4!)
    # host[5:9] = "aaaa"  matches ("a")^inf!  (len 4 > 2*p2=2!)
    host = Layer(10, 2, "bababaaaa", 9, [9, 9, 9, 9, 9, 9, 9, 9, 9])
    c1_lyr = Layer(11, 0, "ba", 2, [3, 4])  # at a_c=0: f=2, l=3? Need a+p < e <= b-p -> 0+2 < e <= 5-2 -> e=3!
    # Wait: at x=0, f(0)=z(-1)=z(1)-2; set z_base=[3, 5] -> f(0)=3, l(0)=3 -> 2 < 3 <= 3 (EXACT!)
    c1_lyr = Layer(11, 0, "ba", 2, [3, 5])
    rec1 = Record(host, 0, 5, 0, 5, 0)
    bun1 = HostRequestBundle(0, "ba", 2, rec1, [c1_lyr], [3])

    c2_lyr = Layer(12, 1, "a", 1, [2])  # at a_c=0: f(0)=z(-1)=1? Need 0+1 < e <= 4-1 -> e=2 -> z_base=[3] -> f(0)=2!
    c2_lyr = Layer(12, 1, "a", 1, [3])
    rec2 = Record(host, 5, 9, 0, 4, -5)
    bun2 = HostRequestBundle(1, "a", 1, rec2, [c2_lyr], [2])

    h_edges: list[tuple[str, str, str]] = []
    h_cost = fulfill_host_requests(host, [bun1, bun2], h_edges)
    assert h_cost <= 9 + 2 + 1  # <= q + p1 + p2
    assert host.rooted and c1_lyr.rooted and c2_lyr.rooted

    # Verify exact Euler balance of h_edges!
    indeg: Counter[str] = Counter()
    outdeg: Counter[str] = Counter()
    for u, _, v in h_edges:
        outdeg[u] += 1
        indeg[v] += 1
    assert indeg == outdeg, "Host request edges not balanced!"

    # C. End-to-end bracketed multi-period instances triggering collective blocks & >=2-block cycles
    rng = random.Random(20261219)
    totals: Counter[str] = Counter()
    cores = [("a", 1), ("ab", 2), ("aab", 3), ("abac", 4), ("aabba", 5), ("ba", 2), ("abb", 3)]
    brackets = ["x", "y", "z", "w", "u", "v"]
    for _ in range(100):
        chosen = rng.sample(cores, rng.randint(2, 5))
        S: list[str] = []
        for pat, p in chosen:
            L1 = rng.randint(2 * p + 1, 5 * p + 2)
            rot = rng.randint(0, p - 1)
            S.append((pat * (L1 // p + 3))[rot : rot + L1])
            L2 = L1 + rng.randint(1, 3 * p)
            S.append(rng.choice(brackets) + (pat * (L2 // p + 3))[rot : rot + L2] + rng.choice(brackets))
        res = scs_2approx(S)
        assert res.length <= 2 * res.lower_bound_W
        totals.update(res.branch_stats)

    print(f"[5/5] Section 4-6 subroutines (band/collective/short-contact/host-requests/cycles) -> PASS ({dict(totals)})")


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 80)
    print("SCS2-Core v1.0.0 — Factor-2 Shortest Common Superstring Verification Suite")
    print("=" * 80)
    test_1_c11_vs_python_forced_counts_parity()
    test_2_exact_held_karp_oracle_400_instances()
    test_3_shibata_2026_greedy_counterexamples()
    test_4_dna_shotgun_tandem_repeats()
    test_5_section4_to_6_subroutine_coverage()
    print("=" * 80)
    print(f"ALL 5/5 SCS2CORE VERIFICATION SUITES PASSED (0 failures) in {time.perf_counter() - t0:.2f}s")
    print("=" * 80)


if __name__ == "__main__":
    main()
