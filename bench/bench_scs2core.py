"""SCS2-Core v1.0.0 Reproducible Benchmark Suite (Shibata 2026, DNA Shotgun & C11 Speedup)."""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scs2core.scs2 import (
    compute_forced_counts,
    compute_forced_counts_py,
    greedy_scs,
    preprocess_strings,
    scs_2approx,
)
from tests.test_scs2core import shibata_instance


def main() -> None:
    report: dict = {"version": "1.0.0", "shibata_2026": [], "c11_speedup": {}, "dna_shotgun": []}
    print("=" * 84)
    print("SCS2-Core v1.0.0 — Factor-2 SCS Benchmark (OpenAI Sep 24, 2026 vs Greedy & Shibata 2026)")
    print("=" * 84)

    # 1. Shibata (Sep 1, 2026, arXiv:2609.01365v1) Greedy Counterexamples
    print("\n[1] Hiroki Shibata (Sep 2026) Greedy Counterexample Family:")
    print(f"{'Instance':>18s} | {'|S|':>4s} | {'W (LB)':>6s} | {'OPT':>5s} | {'SCS2-Core':>7s} | {'Greedy':>7s} | {'SCS2-Core vs Greedy':>16s} | {'Time ms':>8s}")
    print("-" * 84)
    for s, t in [(5, 1), (5, 2), (6, 2), (7, 2), (8, 3), (10, 2)]:
        k = 2 * s
        S = shibata_instance(s, t)
        t0 = time.perf_counter()
        res = scs_2approx(S)
        dt_ms = (time.perf_counter() - t0) * 1000.0
        g_len = len(greedy_scs(S))
        opt = len(S) + (k - 1)
        saving_pct = 100.0 * (g_len - res.length) / float(g_len)
        print(
            f"{f's={s},t={t} (k={k})':>18s} | {len(S):>4d} | {res.lower_bound_W:>6d} | {opt:>5d} | "
            f"{res.length:>7d} | {g_len:>7d} | {f'-{saving_pct:.1f}% shorter':>16s} | {dt_ms:>8.2f}"
        )
        report["shibata_2026"].append({
            "s": s, "t": t, "k": k, "num_strings": len(S),
            "W": res.lower_bound_W, "exact_opt": opt,
            "scs2_len": res.length, "greedy_len": g_len,
            "saving_vs_greedy_pct": round(saving_pct, 2),
            "elapsed_ms": round(dt_ms, 2),
        })

    # 2. C11 vs Pure Python Forced Counts Speedup
    rng = random.Random(20261214)
    bench_sets = []
    for t in range(25):
        alpha = "ab" if t % 2 == 0 else "abc"
        p_words = ["".join(rng.choice(alpha) for _ in range(rng.randint(1, 5))) for _ in range(4)]
        S = [(pw * 5)[: max(6, len(pw) * 4)] for pw in p_words]
        for _ in range(4):
            p1, p2 = rng.choice(p_words), rng.choice(p_words)
            S.append((p1 * 3)[:6] + (p2 * 3)[:6])
        bench_sets.append(preprocess_strings(S))

    t0 = time.perf_counter()
    for req in bench_sets:
        compute_forced_counts(req, use_c11=True)
    dt_c = (time.perf_counter() - t0) * 1000.0

    t1 = time.perf_counter()
    for req in bench_sets:
        compute_forced_counts_py(req)
    dt_py = (time.perf_counter() - t1) * 1000.0
    print(f"\n[2] Stage-2 Forced Occurrence Counts (25 hard periodic sets): C11={dt_c:.1f} ms vs Python={dt_py:.1f} ms ({dt_py/dt_c:.1f}x speedup)")
    report["c11_speedup"] = {
        "sets": len(bench_sets), "c11_ms": round(dt_c, 2), "python_ms": round(dt_py, 2),
        "speedup": round(dt_py / dt_c, 2),
    }

    # 3. Synthetic DNA Shotgun Assembly with Tandem Repeats
    print("\n[3] Synthetic DNA Shotgun Assembly (Tandem Repeats, Certified W <= OPT <= |T| <= 2W):")
    rng = random.Random(20261220)
    for g_idx, rep_len in enumerate([100, 150, 200], 1):
        genome = (
            "".join(rng.choice("ACGT") for _ in range(rep_len // 4))
            + ("ACG" * 7)
            + "".join(rng.choice("ACGT") for _ in range(rep_len // 4))
            + ("TATA" * 6)
            + "".join(rng.choice("ACGT") for _ in range(rep_len // 4))
        )
        rlen = 16
        reads = [genome[i : i + rlen] for i in range(0, len(genome) - rlen + 1, 6)]
        reads.append(genome[-rlen:])
        rng.shuffle(reads)
        t0 = time.perf_counter()
        res = scs_2approx(reads)
        dt_ms = (time.perf_counter() - t0) * 1000.0
        g_len = len(greedy_scs(reads))
        print(
            f"    Genome #{g_idx} (true_len={len(genome):3d}, reads={len(reads):2d}): "
            f"W={res.lower_bound_W:3d} | SCS2-Core={res.length:3d} ({res.length/res.lower_bound_W:.3f}x W) | "
            f"Greedy={g_len:3d} | {dt_ms:6.1f} ms"
        )
        report["dna_shotgun"].append({
            "genome_len": len(genome), "num_reads": len(reads), "W": res.lower_bound_W,
            "scs2_len": res.length, "greedy_len": g_len, "elapsed_ms": round(dt_ms, 2),
        })

    out_p = ROOT / "bench" / "bench_scs2_results.json"
    out_p.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\nSaved benchmark report: {out_p}")


if __name__ == "__main__":
    main()
