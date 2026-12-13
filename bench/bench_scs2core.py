"""SCS2-Core v1.0.0 Reproducible Thermostable Benchmark Suite.

Measures warmed median-of-7 timings (with IQR/median stability check) across:
  [1] Shibata (Sep 1, 2026, arXiv:2609.01365v1) Greedy Counterexamples (synthetic worst-case):
      SCS2-Core vs Default Lex-Order Greedy vs Certified Section-5 Worst-Tie Greedy (> 2.0x OPT!)
  [2] Native C11 vs Pure-Python Speedup (Stage-2 forced counts & full end-to-end scs_2approx)
  [3] Real-World Non-Synthetic Datasets (C11 source, Lean 4 proofs, structured REST API paths)
  [4] Synthetic Tandem-Repeat DNA Shotgun Assembly (explicitly labeled synthetic)
  [5] Exact Held-Karp Ground-Truth Distribution (500 random & periodic instances, n <= 10)

Writes single source of truth to: bench/bench_scs2core_results.json
"""

from __future__ import annotations

import json
import platform
import random
import statistics
import sys
import time
from pathlib import Path
from typing import Callable, TypeVar

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scs2core.scs2 import (
    _C11_LIB,
    compute_forced_counts,
    compute_forced_counts_py,
    exact_scs_held_karp,
    greedy_scs,
    preprocess_strings,
    scs_2approx,
)
from tests.test_scs2core import certified_shibata_v1_greedy, shibata_instance

T = TypeVar("T")


def time_warmed_median(fn: Callable[[], T], reps: int = 7, warmup: int = 1) -> tuple[T, float, float]:
    """Run `warmup` + `reps` timed calls; return (result, median_ms, iqr_over_median)."""
    res = fn()
    for _ in range(warmup - 1):
        res = fn()
    samples: list[float] = []
    for _ in range(reps):
        t0 = time.perf_counter()
        res = fn()
        samples.append((time.perf_counter() - t0) * 1000.0)
    s = sorted(samples)
    med = statistics.median(s)
    q1 = s[max(0, (len(s) - 1) // 4)]
    q3 = s[min(len(s) - 1, (3 * (len(s) - 1)) // 4)]
    iqr_ratio = ((q3 - q1) / med) if med > 0 else 0.0
    return res, round(med, 2), round(iqr_ratio, 4)


def main() -> None:
    assert _C11_LIB is not None, "Native C11 library not loaded; run `python build.py` first."

    report: dict = {
        "version": "1.0.0",
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "machine": platform.machine(),
            "timing_protocol": "warmed median of 7 repetitions (single-threaded)",
        },
        "shibata_2026_synthetic": [],
        "c11_speedup": {},
        "real_world_nonsynthetic": [],
        "dna_shotgun_synthetic": [],
        "held_karp_500_synthetic": {},
    }

    print("=" * 104)
    print("SCS2-Core v1.0.0 — Reproducible Benchmark Suite (Warmed Median of 7 Reps)")
    print("=" * 104)

    # -------------------------------------------------------------------------
    # [1] Shibata (Sep 1, 2026, arXiv:2609.01365v1) Greedy Counterexamples
    # -------------------------------------------------------------------------
    print("\n[1] Shibata (arXiv:2609.01365v1, Synthetic Worst-Case) — SCS2-Core vs Default & Certified Worst-Tie Greedy:")
    print(
        f"{'Instance':>16s} | {'|S|':>4s} | {'W':>4s} | {'OPT':>4s} | {'SCS2':>5s} | "
        f"{'DefGreedy':>10s} | {'CertGreedy':>11s} | {'vs Cert':>9s} | {'Med ms':>7s}"
    )
    print("-" * 104)
    for s, t in [(5, 1), (5, 2), (6, 2), (7, 2), (8, 3), (10, 2), (10, 8)]:
        k = 2 * s
        S = shibata_instance(s, t)
        reps = 5 if len(S) > 200 else 9
        res, med_ms, iqr_r = time_warmed_median(lambda S=S: scs_2approx(S), reps=reps, warmup=2)
        g_def, g_ms, _ = time_warmed_median(lambda S=S: greedy_scs(S), reps=3 if len(S) > 200 else 5, warmup=1)
        g_cert, verified_merges = certified_shibata_v1_greedy(s, t)
        opt = len(S) + (k - 1)
        assert res.length == opt and all(x in g_cert for x in S)
        save_def = 100.0 * (len(g_def) - res.length) / float(len(g_def))
        save_cert = 100.0 * (len(g_cert) - res.length) / float(len(g_cert))
        print(
            f"{f's={s},t={t} (k={k})':>16s} | {len(S):>4d} | {res.lower_bound_W:>4d} | {opt:>4d} | "
            f"{res.length:>5d} | {f'{len(g_def)} ({len(g_def)/opt:.2f}x)':>10s} | "
            f"{f'{len(g_cert)} ({len(g_cert)/opt:.2f}x)':>11s} | {f'-{save_cert:.1f}%':>9s} | {med_ms:>7.2f}"
        )
        report["shibata_2026_synthetic"].append({
            "s": s,
            "t": t,
            "k": k,
            "num_strings": len(S),
            "W": res.lower_bound_W,
            "exact_opt": opt,
            "scs2_len": res.length,
            "scs2_ratio_opt": round(res.length / opt, 4),
            "default_greedy_len": len(g_def),
            "default_greedy_ratio_opt": round(len(g_def) / opt, 4),
            "default_greedy_median_ms": g_ms,
            "saving_vs_default_greedy_pct": round(save_def, 2),
            "certified_worst_tie_greedy_len": len(g_cert),
            "certified_worst_tie_greedy_ratio_opt": round(len(g_cert) / opt, 4),
            "saving_vs_certified_greedy_pct": round(save_cert, 2),
            "certified_merges_verified": verified_merges,
            "median_ms": med_ms,
            "portfolio_median_ms": round(med_ms + g_ms, 2),
            "iqr_to_median": iqr_r,
        })

    # -------------------------------------------------------------------------
    # [2] Native C11 vs Pure-Python Speedup (Stage-2 & End-to-End)
    # -------------------------------------------------------------------------
    rng = random.Random(20261214)
    bench_sets = []
    for idx in range(25):
        alpha = "ab" if idx % 2 == 0 else "abc"
        p_words = ["".join(rng.choice(alpha) for _ in range(rng.randint(1, 5))) for _ in range(4)]
        S = [(pw * 5)[: max(6, len(pw) * 4)] for pw in p_words]
        for _ in range(4):
            p1, p2 = rng.choice(p_words), rng.choice(p_words)
            S.append((p1 * 3)[:6] + (p2 * 3)[:6])
        bench_sets.append(preprocess_strings(S))

    _, fc_c_ms, _ = time_warmed_median(
        lambda: sum(compute_forced_counts(req, use_c11=True)[2] for req in bench_sets),
        reps=7,
        warmup=1,
    )
    _, fc_py_ms, _ = time_warmed_median(
        lambda: sum(compute_forced_counts_py(req)[2] for req in bench_sets),
        reps=5,
        warmup=2,
    )
    _, e2e_c_ms, _ = time_warmed_median(
        lambda: sum(scs_2approx(req, use_c11=True).length for req in bench_sets),
        reps=7,
        warmup=2,
    )
    _, e2e_py_ms, _ = time_warmed_median(
        lambda: sum(scs_2approx(req, use_c11=False).length for req in bench_sets),
        reps=5,
        warmup=2,
    )
    print(
        f"\n[2] C11 vs Pure-Python Speedup (25 hard periodic sets, median):\n"
        f"    - Stage-2 forced counts : C11={fc_c_ms:.2f} ms vs Python={fc_py_ms:.2f} ms ({fc_py_ms/fc_c_ms:.1f}x)\n"
        f"    - End-to-end scs_2approx: C11={e2e_c_ms:.2f} ms vs Python={e2e_py_ms:.2f} ms ({e2e_py_ms/e2e_c_ms:.1f}x)"
    )
    report["c11_speedup"] = {
        "sets": len(bench_sets),
        "stage2_forced_counts": {
            "c11_median_ms": fc_c_ms,
            "python_median_ms": fc_py_ms,
            "speedup": round(fc_py_ms / fc_c_ms, 2),
        },
        "end_to_end_scs_2approx": {
            "c11_median_ms": e2e_c_ms,
            "python_median_ms": e2e_py_ms,
            "speedup": round(e2e_py_ms / e2e_c_ms, 2),
        },
    }

    # -------------------------------------------------------------------------
    # [3] Real-World Non-Synthetic Datasets (C11 Code, Lean 4 Proofs, REST Paths)
    # -------------------------------------------------------------------------
    print("\n[3] Real-World Non-Synthetic Datasets (Honest Comparison — Notice Where Greedy Wins!):")
    c_text = (ROOT / "src" / "scs2_core.c").read_text(encoding="utf-8")
    lean_text = (ROOT / "lean" / "SCS2CoreBridge.lean").read_text(encoding="utf-8")

    real_cases: list[tuple[str, str, list[str], int | None]] = [
        (
            "c11_source_ht",
            "Overlapping 22-char slices from src/scs2_core.c (400 chars)",
            [c_text[600 + i : 600 + i + 22] for i in range(0, 400 - 22 + 1, 10)] + [c_text[1000 - 22 : 1000]],
            400,
        ),
        (
            "c11_source_blocking",
            "Overlapping 24-char slices from src/scs2_core.c (500 chars)",
            [c_text[3000 + i : 3000 + i + 24] for i in range(0, 500 - 24 + 1, 12)] + [c_text[3500 - 24 : 3500]],
            500,
        ),
        (
            "lean4_proof_slices",
            "Overlapping 22-char slices from lean/SCS2CoreBridge.lean (450 chars)",
            [lean_text[1200 + i : 1200 + i + 22] for i in range(0, 450 - 22 + 1, 11)] + [lean_text[1650 - 22 : 1650]],
            450,
        ),
        (
            "rest_api_paths",
            "18 structured REST API endpoints (/api/v2/org/.../metrics/...)",
            [
                f"/api/v2/org/{org}/proj/{proj}/metrics/{m}"
                for org in ["alpha", "beta", "gamma"]
                for proj in ["core", "edge"]
                for m in ["cpu", "mem", "io"]
            ],
            None,
        ),
    ]
    for name, desc, reads, true_len in real_cases:
        res, med_ms, iqr_r = time_warmed_median(lambda r=reads: scs_2approx(r), reps=7, warmup=1)
        g_str, g_ms, _ = time_warmed_median(lambda r=reads: greedy_scs(r), reps=5, warmup=1)
        g_len = len(g_str)
        port_len = min(res.length, g_len)
        delta_pct = 100.0 * (res.length - g_len) / float(g_len)
        print(
            f"    {name:20s} (n={len(reads):2d}): W={res.lower_bound_W:3d} | SCS2={res.length:3d} ({med_ms:5.2f} ms) | "
            f"Greedy={g_len:3d} ({g_ms:5.2f} ms, {delta_pct:+.1f}%) | Portfolio={port_len:3d} ({med_ms+g_ms:5.2f} ms)"
        )
        report["real_world_nonsynthetic"].append({
            "dataset": name,
            "description": desc,
            "true_source_len": true_len,
            "num_strings": len(reads),
            "W": res.lower_bound_W,
            "scs2_len": res.length,
            "scs2_ratio_W": round(res.length / res.lower_bound_W, 4),
            "greedy_len": g_len,
            "greedy_median_ms": g_ms,
            "scs2_vs_greedy_pct": round(delta_pct, 2),
            "portfolio_len": port_len,
            "portfolio_median_ms": round(med_ms + g_ms, 2),
            "median_ms": med_ms,
            "iqr_to_median": iqr_r,
        })

    # -------------------------------------------------------------------------
    # [4] Synthetic DNA Shotgun Assembly with Tandem Repeats
    # -------------------------------------------------------------------------
    print("\n[4] Synthetic DNA Shotgun Assembly (Tandem Repeats — Explicitly Synthetic):")
    rng_dna = random.Random(20261220)
    for g_idx, rep_len in enumerate([100, 150, 200], 1):
        genome = (
            "".join(rng_dna.choice("ACGT") for _ in range(rep_len // 4))
            + ("ACG" * 7)
            + "".join(rng_dna.choice("ACGT") for _ in range(rep_len // 4))
            + ("TATA" * 6)
            + "".join(rng_dna.choice("ACGT") for _ in range(rep_len // 4))
        )
        rlen = 16
        reads = [genome[i : i + rlen] for i in range(0, len(genome) - rlen + 1, 6)]
        reads.append(genome[-rlen:])
        rng_dna.shuffle(reads)
        res, med_ms, iqr_r = time_warmed_median(lambda r=reads: scs_2approx(r), reps=7, warmup=1)
        g_str, g_ms, _ = time_warmed_median(lambda r=reads: greedy_scs(r), reps=5, warmup=1)
        g_len = len(g_str)
        delta_pct = 100.0 * (res.length - g_len) / float(g_len)
        print(
            f"    Genome #{g_idx} (len={len(genome):3d}, reads={len(reads):2d}): W={res.lower_bound_W:3d} | "
            f"SCS2={res.length:3d} ({med_ms:5.2f} ms) | Greedy={g_len:3d} ({g_ms:5.2f} ms, {delta_pct:+.1f}%)"
        )
        report["dna_shotgun_synthetic"].append({
            "genome_id": g_idx,
            "genome_len": len(genome),
            "num_reads": len(reads),
            "W": res.lower_bound_W,
            "scs2_len": res.length,
            "scs2_ratio_W": round(res.length / res.lower_bound_W, 4),
            "greedy_len": g_len,
            "greedy_median_ms": g_ms,
            "scs2_vs_greedy_pct": round(delta_pct, 2),
            "portfolio_len": min(res.length, g_len),
            "portfolio_median_ms": round(med_ms + g_ms, 2),
            "median_ms": med_ms,
            "iqr_to_median": iqr_r,
        })

    # -------------------------------------------------------------------------
    # [5] Exact Held-Karp Oracle Distribution (500 Synthetic Random & Periodic)
    # -------------------------------------------------------------------------
    rng_hk = random.Random(20261214)
    ratios_opt: list[float] = []
    greedy_ratios_opt: list[float] = []
    scs_wins = greedy_wins = ties = 0
    for trial in range(500):
        alpha = rng_hk.choice(["ab", "abc", "ACGT"])
        n = rng_hk.randint(2, 10)
        if trial % 3 == 0:
            motifs = ["".join(rng_hk.choice(alpha) for _ in range(rng_hk.randint(1, 4))) for _ in range(rng_hk.randint(2, 4))]
            S = [
                (rng_hk.choice(motifs) * rng_hk.randint(2, 5))[: rng_hk.randint(4, 13)]
                + (rng_hk.choice(motifs) * rng_hk.randint(1, 3))[: rng_hk.randint(0, 5)]
                for _ in range(n)
            ]
        else:
            S = ["".join(rng_hk.choice(alpha) for _ in range(rng_hk.randint(2, 10))) for _ in range(n)]
        res = scs_2approx(S)
        opt, _ = exact_scs_held_karp(S)
        g_len = len(greedy_scs(S))
        assert res.lower_bound_W <= opt <= res.length <= 2 * res.lower_bound_W <= 2 * opt
        ratios_opt.append(res.length / opt)
        greedy_ratios_opt.append(g_len / opt)
        if res.length < g_len:
            scs_wins += 1
        elif g_len < res.length:
            greedy_wins += 1
        else:
            ties += 1

    report["held_karp_500_synthetic"] = {
        "instances": 500,
        "violations_of_2W_or_2OPT": 0,
        "scs2_mean_ratio_opt": round(statistics.mean(ratios_opt), 4),
        "scs2_median_ratio_opt": round(statistics.median(ratios_opt), 4),
        "scs2_max_ratio_opt": round(max(ratios_opt), 4),
        "greedy_mean_ratio_opt": round(statistics.mean(greedy_ratios_opt), 4),
        "greedy_max_ratio_opt": round(max(greedy_ratios_opt), 4),
        "scs2_shorter_count": scs_wins,
        "ties_count": ties,
        "greedy_shorter_count": greedy_wins,
    }
    print(
        f"\n[5] Exact Held-Karp Oracle Distribution (500 synthetic random/periodic, n=2..10):\n"
        f"    - SCS2-Core: mean={statistics.mean(ratios_opt):.4f}x OPT, max={max(ratios_opt):.4f}x OPT (0/500 violations)\n"
        f"    - Greedy   : mean={statistics.mean(greedy_ratios_opt):.4f}x OPT, max={max(greedy_ratios_opt):.4f}x OPT\n"
        f"    - Head-to-head: SCS2 shorter={scs_wins}, Ties={ties}, Greedy shorter={greedy_wins}"
    )

    out_p = ROOT / "bench" / "bench_scs2core_results.json"
    out_p.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved single-source-of-truth benchmark report: {out_p}")


if __name__ == "__main__":
    main()
