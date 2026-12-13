# SCS2-Core — Deterministic Polynomial-Time Factor-2 Shortest Common Superstring Engine (C11 + Python + Lean 4)

[![CI](https://img.shields.io/badge/CI-Linux%20%7C%20macOS%20%7C%20Windows%20%7C%20ASan%2FUBSan%20%7C%20Lean%204.24-brightgreen)](.github/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero%20(C11%20%2B%20Python%20stdlib)-informational)](pyproject.toml)

**`SCS2-Core`** is a standalone, zero-dependency **C11 + Python** implementation of the September 24, 2026 deterministic polynomial-time **Factor-2 Shortest Common Superstring (SCS)** algorithm (`github.com/openai/math`, `OAI.Computability.Superstring.Main`), accompanied by a compact standalone **Lean 4.24.0** proof bridge.

Unlike "galactic" theoretical algorithms that only kick in past $N > 2^{256}$, this algorithm has **zero galactic constants** and guarantees unconditionally for every finite string collection $S$:

$$W(S) \;\le\; \mathrm{OPT}(S) \;\le\; |T| \;\le\; 2\,W(S) \;\le\; 2\,\mathrm{OPT}(S)$$

where $W(S) = \sum_{c \in \Sigma} m(c)$ is a **per-instance certified lower bound** emitted alongside every superstring $T$.

> **Benchmark Transparency Note:** Section 1 (Shibata counterexamples), Section 4 (tandem-repeat DNA shotgun), and Section 5 (500 Held–Karp instances) below are **synthetic** benchmarks designed to stress worst-case guarantees and exact ground truth. Section 3 evaluates **non-synthetic** slices of real C11 source code, Lean 4 proofs, and structured REST API paths. All numbers below match [`bench/bench_scs2core_results.json`](bench/bench_scs2core_results.json) verbatim (warmed median of 5–9 single-threaded runs; `IQR/median ≤ 5.6%` on every row).

---

## Why This Matters: The Fall 2026 Turning Point in SCS

For 38 years, the **Greedy Superstring Conjecture** (Tarhio & Ukkonen, 1988) asked whether repeatedly merging the pair of strings with maximum overlap always achieves a factor-2 approximation. In late 2026, two breakthroughs resolved the story from opposite sides:

1. **Sep 1, 2026 — Greedy refuted (`arXiv:2609.01365v1`, Hiroki Shibata):** Constructed explicit uniform-length instances $S_{k,t}$ ($k = 2s \ge 10$) proving Greedy's worst-case ratio is at least $\rho_k \ge \frac{9k+2}{4k+4} \to \mathbf{2.25}$.
2. **Sep 24, 2026 — Factor-2 proved (`openai/math`, `OAI.Computability.Superstring.Main`):** Proved and Lean-4-formalized a completely different deterministic polynomial-time algorithm based on **all-substrings forced occurrence counts $m(s)$**, **periodic blocking functionals $B_A(s; m)$**, **pointwise-ordered periodic layers**, and **lex-max-rotation cycle opening**, unconditionally achieving $|T| \le 2W \le 2\,\mathrm{OPT}(S)$.
3. **Nov 6, 2026 — Joint Greedy bounds (`arXiv:2609.01365v2`, N. Chukhin, R. Gajjala, J. Harviainen, A. S. Kulikov, I. Mihajlin, H. Shibata, A. V. Smal):** Combined independent constructions to push Greedy's lower bound toward **$\mathbf{2.4}$ (`12/5`)**, proved Greedy is $3$-approximate, and proved $\rho_k \ge 2$ for all fixed $k \ge 6$.

**`SCS2-Core`** turns the Sep 24, 2026 theorem into working, auditable code — a ~49 KB C11 Stage-2 forced-count/base-edge kernel (`src/scs2_core.c`) paired with a ~1,300-line Python stdlib Sections 3–7 solver (`scs2core/scs2.py`) — and lets you watch a step-verified maximum-overlap Greedy cross **`2.05× OPT`** live on Shibata's $S_{20,8}$ instance while `SCS2-Core` returns exact **`1.000× OPT`**.

![SCS2-Core vs Greedy on Shibata 2026 Counterexamples](docs/shibata_comparison.svg)

---

## Quick Start (1 Minute)

Zero external Python dependencies (Python 3.10+ stdlib). Clone and run `python build.py` to compile the optional native C11 Stage-2 accelerator (`scs2core/scs2_core.dll` / `.so` / `.dylib`); without compiling, `scs2core` falls back cleanly to pure Python (note: `pip install .` installs the pure-Python package only — run `python build.py` in-tree if you want the C11 shared library). Use `scs2core.has_c11_accelerator()` to verify which backend is active:

```bash
python build.py                          # compiles optional native C11 Stage-2 accelerator
python tests/test_scs2core.py            # runs all 6/6 oracle, Shibata, parity & branch suites
python tests/test_scs2core.py --fuzz 1000  # optional extra 1,000-trial adversarial fuzz run
python bench/bench_scs2core.py           # reproduces bench/bench_scs2core_results.json
lean -DautoImplicit=false -DrelaxedAutoImplicit=false lean/SCS2CoreBridge.lean
```

```python
from scs2core import greedy_scs, has_c11_accelerator, scs_2approx

print("Native C11 Stage-2 active:", has_c11_accelerator())

# Classic factor-2 Greedy trap: {ab^n, b^(n+1), b^n c}
S = ["caaaaaaaa", "aaaaaaaab", "baaaaaaac"]
res = scs_2approx(S)
print(f"T = {res.superstring!r}, len={res.length}, certified OPT >= {res.lower_bound_W}")
assert res.length <= 2 * res.lower_bound_W

# Practical portfolio: guaranteed <= 2*OPT worst-case AND matches Greedy on average-case!
g = greedy_scs(S)
best = res.superstring if res.length <= len(g) else g
if len(best) == res.lower_bound_W:
    print("Certified EXACT global optimum (|T| == W <= OPT)!")
```

---

## Benchmarks (Single Source of Truth: [`bench/bench_scs2core_results.json`](bench/bench_scs2core_results.json))

Measured on Python 3.11.0, Windows x64, single-threaded, warmed median of 5–9 repetitions (`IQR/median` `1.0%–5.6%` across all rows).

### 1. Shibata 2026 Greedy Counterexamples (Synthetic Worst-Case, `arXiv:2609.01365v1`)

On every instance $S_{k,t}$ ($k=2s$), `CertGreedy` executes the exact Section 5 merge schedule of `arXiv:2609.01365v1` with runtime assertions verifying that every chosen pair achieves the **global maximum overlap** in the active pool. `DefGreedy` is our incremental $O(n^2 L)$ pure-Python reference Greedy (deterministic pool-order tie-breaking).

| Instance ($k=2s$) | $\|S\|$ | Certified $W$ | Exact $\mathrm{OPT}$ | **SCS2-Core** | Default Greedy | Certified Worst-Tie Greedy | SCS2 vs CertGreedy | SCS2 Med ms | Py Greedy Med ms |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `s=5, t=1` ($k=10$) | 22 | 22 | 31 | **31 (`1.000×`)** | 38 (`1.23×`) | 47 (`1.52×`) | **−34.0%** | 0.69 ms | 2.18 ms |
| `s=5, t=2` ($k=10$) | 44 | 44 | 53 | **53 (`1.000×`)** | 75 (`1.42×`) | 93 (`1.75×`) | **−43.0%** | 1.27 ms | 10.39 ms |
| `s=6, t=2` ($k=12$) | 52 | 52 | 63 | **63 (`1.000×`)** | 76 (`1.21×`) | 111 (`1.76×`) | **−43.2%** | 2.05 ms | 16.89 ms |
| `s=7, t=2` ($k=14$) | 60 | 60 | 73 | **73 (`1.000×`)** | 99 (`1.36×`) | 129 (`1.77×`) | **−43.4%** | 3.47 ms | 25.02 ms |
| `s=8, t=3` ($k=16$) | 102 | 102 | 117 | **117 (`1.000×`)** | 165 (`1.41×`) | 220 (`1.88×`) | **−46.8%** | 8.33 ms | 87.86 ms |
| `s=10, t=2` ($k=20$) | 84 | 84 | 103 | **103 (`1.000×`)** | 139 (`1.35×`) | 183 (`1.78×`) | **−43.7%** | 13.46 ms | 63.61 ms |
| **`s=10, t=8` ($k=20$)** | **336** | **336** | **355** | **355 (`1.000×`)** | **547 (`1.54×`)** | **729 (`2.05×` > 2.0!)** | **−51.3%** | **69.47 ms** | 1,617.94 ms* |

*\*Note on Greedy timing: `greedy_scs` in this repository is an incremental $O(n^2 L)$ pure-Python reference baseline, not an $O(\sum |s_i|)$ suffix-tree C implementation. Do not read `Py Greedy Med ms` as a native-C Greedy speed comparison — a linear-time C Greedy runs in `< 1 ms` at these sizes.*

### 2. Internal C11 Accelerator vs Own Pure-Python Fallback (25 Hard Periodic Sets)

This compares our native C11 Stage-2 kernel (`use_c11=True`) against our own pure-Python reference fallback (`use_c11=False`) on the exact same algorithm (not an external C baseline):

| Path | Native C11 (`scs2_core.c`, 48.9 KB DLL) | Own Pure-Python Fallback | Internal Speedup |
|---|---:|---:|---:|
| Stage-2 `compute_forced_counts` | **27.45 ms** | 1,230.82 ms | **44.8×** |
| End-to-end `scs_2approx` (via sparse `scs2_base_edges`) | **40.98 ms** | 1,228.08 ms* | **30.0×** |

*\*Within ~0.2% run-to-run jitter of Stage-2 Python median because Stage-2 dominates ~99% of pure-Python runtime.*

### 3. Real-World Non-Synthetic Datasets (Honest Comparison — Notice Where Greedy Wins)

| Dataset (Non-Synthetic) | $\|S\|$ | Certified $W$ | SCS2-Core (`ms`) | Py Greedy (`ms`) | SCS2 vs Greedy | Portfolio `min(SCS2, Greedy)` (`ms`) |
|---|---:|---:|---:|---:|---:|---:|
| `c11_source_ht` (`src/scs2_core.c`, 400 B) | 39 | **400** | 418 (`9.08 ms`) | **400** *(certified OPT!)* (`17.38 ms`) | +4.5% | **400** (`26.46 ms`) |
| `c11_source_blocking` (`src/scs2_core.c`, 500 B) | 41 | 456 | 469 (`20.79 ms`) | **468** (`17.45 ms`) | +0.2% | **468** (`38.24 ms`) |
| `lean4_proof_slices` (`SCS2CoreBridge.lean`, 450 B) | 40 | 450 | 475 (`10.01 ms`) | **461** (`19.01 ms`) | +3.0% | **461** (`29.02 ms`) |
| `rest_api_paths` (18 structured endpoints) | 18 | **690** | 724 (`9.22 ms`) | **690** *(certified OPT!)* (`6.56 ms`) | +4.9% | **690** (`15.78 ms`) |

Notice the practical bonus on `c11_source_ht` and `rest_api_paths`: because `SCS2-Core` computes $W \le \mathrm{OPT}$, observing $|\text{Greedy}| = W$ (`400 == 400` and `690 == 690`) **mathematically certifies that Greedy hit the exact global optimum on an NP-hard instance**.

### 4. Synthetic DNA Shotgun Assembly & 500-Instance Held–Karp Exact Oracle

- **Synthetic tandem-repeat DNA shotgun (3 genomes, 120–195 bp, 19–31 reads):** `SCS2-Core` runs in `4.21–8.20 ms` (`1.070×–1.109× W`), while Greedy runs in `2.56–8.14 ms` and is `1.7%–10.3%` shorter (`120/145/186` vs `122/160/198`; portfolio `6.77–16.34 ms`).
- **500 synthetic random & periodic instances vs exact Held–Karp DP (`n = 2..10`):**
  - **0 / 500** violations of $W \le \mathrm{OPT} \le |T| \le 2W \le 2\,\mathrm{OPT}$.
  - `SCS2-Core`: mean **`1.1821× OPT`**, median **`1.1429× OPT`**, max **`1.9167× OPT`**.
  - `Greedy`: mean **`1.0041× OPT`**, max **`1.1786× OPT`** (Greedy shorter on `404/500`, tied `86/500`, SCS2 shorter `10/500`).

---

## Honest Limitations & Where Classical Greedy Still Wins

We deliberately report where `SCS2-Core` is **not** the best standalone tool:

1. **Average-case compactness:** On random, non-adversarial, or weakly periodic strings, classical maximum-overlap Greedy is typically shorter (`1.004× OPT` mean vs `1.182× OPT` for `SCS2-Core`). In practice, **the portfolio `min(scs_2approx(S), greedy_scs(S))` strictly dominates both**: it preserves Greedy's average-case compactness, enforces the unconditional $\le 2W \le 2\,\mathrm{OPT}$ worst-case ceiling, and emits the optimality certificate $W \le \mathrm{OPT}$.
2. **All-substrings complexity & memory ceiling:** Computing forced counts over the full substring closure $V$ scales with $|V| \le \sum_{i} |s_i|(|s_i|+1)/2$ ($O(n L^2)$ distinct substrings) and periodic blocking checks. Both `scs2core/scs2.py` (pre-checked before any `ctypes` allocation) and `src/scs2_core.c` enforce a $2^{24}$ (`16.7M`) substring safety cap on the C11 fast path. `SCS2-Core` targets short-to-medium strings (tens to hundreds of strings of length $L \lesssim 100$–$200$); it is **not** intended for raw gigabase long-read genome assembly where linear-time suffix-tree / de-Bruijn heuristics are required.
3. **ASCII fast path vs Unicode fallback:** The native C11 kernel (`src/scs2_core.c`) operates directly on single-byte ASCII buffers (including embedded `\x00` bytes, with explicit `flat_len` bounds checking on every offset/length slice). Non-ASCII Unicode inputs transparently fall back to the bit-exact pure-Python implementation (`compute_forced_counts_py`).
4. **Scope of the Lean 4 proof bridge:** [`lean/SCS2CoreBridge.lean`](lean/SCS2CoreBridge.lean) is a compact standalone zero-Mathlib Lean 4.24.0 proof bridge checking 3 inductive periodicity lemmas (`periodic_eq_mod`, `periodic_agree_same_period`, `periodic_agree_pq` Fine–Wilf $p+q$), 1 collective-budget lemma (`one_free_period_budget`), and 4 algebraic `omega`-discharged accounting/inequality checks (`vertex_balance_identity`, `ordered_window_up_cost`, `factor_two_approximation_bound`, `shibata_greedy_exceeds_two`). It is **not** a re-formalization of the entire `openai/math` Lean proof and **not** a formally verified compiler/extraction proof of `src/scs2_core.c` or `scs2core/scs2.py`.

---

## Architecture & Verification Stack

| Component | Path | What It Does & How It Is Verified |
|---|---|---|
| **Native C11 Stage-2 & Held–Karp Kernel** | [`src/scs2_core.c`](src/scs2_core.c) | Zero-dep portable C11 (`-O3 -std=c11 -Wall -Wextra -Werror -Wpedantic -Wshadow`, plus `-fanalyzer` in Linux GCC CI): explicit `flat_len` slice bounds checks, $O(1)$ prefix/suffix ID capture, $O(L)$ KMP border chains, lazy periodicity rules, contiguous AoS `active_word_t` array (40 B/entry) with 64-bit KMP-period & dual char/bigram Bloom filters (`s ⊆ mid(r) ⊆ P^∞`), division-free modular inner loop, sparse `scs2_base_edges` export, and overflow-checked Held–Karp DP (`n ≤ 20`). Re-entrant (zero mutable `static` state); `48.9 KB` DLL on Windows importing strictly `KERNEL32.dll` + `msvcrt.dll`. |
| **Sections 3–7 Solver & Python API** | [`scs2core/scs2.py`](scs2core/scs2.py) | ~1,300-line Python stdlib implementation of Sections 2–7: pure-Python reference fallback, $O(|V|)$ base-graph builder, Hierholzer walk lifting & pointwise-ordered periodic layers, ordered-window closed walks, host requests (Lemma 4.4), collective/individual blocks, cycle opening via lex-max rotations (Lemma 6.2), Euler tour self-certification, and incremental $O(n^2 L)$ `greedy_scs`. |
| **Lean 4.24.0 Proof Bridge** | [`lean/SCS2CoreBridge.lean`](lean/SCS2CoreBridge.lean) | Standalone zero-Mathlib kernel check (`-DautoImplicit=false -DrelaxedAutoImplicit=false`, 0 `sorry`, standard axioms only: `propext`, `Classical.choice`, `Quot.sound`) of the periodicity and budget-accounting invariants listed above. |
| **Tests, C11 Fuzz & CI** | [`tests/test_scs2core.py`](tests/test_scs2core.py), [`tests/c_sanitizer_test.c`](tests/c_sanitizer_test.c), [`.github/workflows/ci.yml`](.github/workflows/ci.yml) | Python suite: 200 random + 7 edge (NUL/Unicode/$p\ge 64$) + 8 branch-witness C11==Python parity tests (`215` default), 509 Held–Karp exact oracle tests, Shibata default + `2.05×` step-verified worst-tie Greedy, tandem-repeat DNA + real C11/Lean source slices, Section 4–6 unit tests, **8/8 end-to-end branch-coverage witnesses**, plus `--fuzz N` CLI mode. C11 sanitizer harness: adversarial ABI/OOB/overflow rejection tests + **500-trial deterministic randomized C11 fuzzer** under both GCC and Clang `-fsanitize=address,undefined -fno-sanitize-recover=all`. |

---

## License

MIT — see [`LICENSE`](LICENSE).
