# SCS2-Core — Deterministic Factor-2 Shortest Common Superstring (C11 + Python)

[![CI](https://github.com/MicaelZaretsky/scs2core/actions/workflows/ci.yml/badge.svg)](https://github.com/MicaelZaretsky/scs2core/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero%20(C11%20%2B%20Python%20stdlib)-informational)](pyproject.toml)

`SCS2-Core` is a standalone, zero-dependency C11 + Python implementation of the September 24, 2026 deterministic polynomial-time **Factor-2 Shortest Common Superstring (SCS)** algorithm (`github.com/openai/math`, `OAI.Computability.Superstring.Main`).

For every finite string collection $S$, it returns a superstring $T$ together with a per-instance certified lower bound $W(S) = \sum_{c \in \Sigma} m(c)$ satisfying:

$$W(S) \;\le\; \mathrm{OPT}(S) \;\le\; |T| \;\le\; 2\,W(S) \;\le\; 2\,\mathrm{OPT}(S)$$

---

## Background (Fall 2026 SCS Results)

For 38 years, the Greedy Superstring Conjecture (Tarhio & Ukkonen, 1988) asked whether repeatedly merging the pair with maximum overlap always achieves a factor-2 approximation. Three results in late 2026 settled the question:

1. **Sep 1, 2026 (`arXiv:2609.01365v1`, Hiroki Shibata):** Constructed uniform-length instances $S_{k,t}$ ($k = 2s \ge 10$) proving Greedy's worst-case ratio reaches $\rho_k \ge \frac{9k+2}{4k+4} \to 2.25$.
2. **Sep 24, 2026 (`openai/math`, `OAI.Computability.Superstring.Main`):** Proved and Lean-4-formalized a deterministic polynomial-time algorithm based on all-substrings forced occurrence counts $m(s)$, periodic blocking functionals $B_A(s; m)$, pointwise-ordered periodic layers, and lex-max-rotation cycle opening, achieving $|T| \le 2W \le 2\,\mathrm{OPT}(S)$.
3. **Nov 6, 2026 (`arXiv:2609.01365v2`, N. Chukhin, R. Gajjala, J. Harviainen, A. S. Kulikov, I. Mihajlin, H. Shibata, A. V. Smal):** Pushed Greedy's lower bound toward $12/5 = 2.4$, proved Greedy is $3$-approximate, and proved $\rho_k \ge 2$ for all fixed $k \ge 6$.

`SCS2-Core` pairs a C11 Stage-2 kernel (`src/scs2_core.c`, ~820 lines, compiling to a ~48 KiB DLL) with a Python 3.10+ stdlib Sections 3–7 solver (`scs2core/scs2.py`, ~1,415 lines).

![SCS2-Core vs Greedy on Shibata 2026 Counterexamples](docs/shibata_comparison.svg)

---

## Quick Start

No external Python packages are required (Python 3.10+ stdlib). Note that `pip install .` installs the pure-Python package only; run `python build.py` in-tree to compile the optional native C11 Stage-2 library (`scs2core/scs2_core.dll` / `.so` / `.dylib`). Check `scs2core.has_c11_accelerator()` at runtime.

```bash
python build.py                          # compile optional native C11 Stage-2 accelerator
python tests/test_scs2core.py            # run all 6 oracle, Shibata, parity & branch suites
python tests/test_scs2core.py --fuzz 1000  # optional extra 1,000-trial adversarial fuzz run
python bench/bench_scs2core.py           # reproduce bench/bench_scs2core_results.json
```

```python
from scs2core import compute_forced_counts, greedy_scs, has_c11_accelerator, preprocess_strings, scs_2approx

print("Native C11 Stage-2 active:", has_c11_accelerator())

# Classic Tarhio-Ukkonen (1988) factor-2 Greedy trap: {a b^n, b^(n+1), b^n c}
# Worst-case Greedy merges (ab^8, b^8 c) -> ab^8 c, then appends b^9 -> length 19 (OPT = 11)
S = ["abbbbbbbb", "bbbbbbbbb", "bbbbbbbbc"]
res = scs_2approx(S)
print(f"T = {res.superstring!r}, len={res.length}, certified OPT >= {res.lower_bound_W}")
assert res.length <= 2 * res.lower_bound_W

# Lazy portfolio: compute Greedy + lower bound W first; skip Sections 3-7 when |T_g| <= 2*W
T_g = greedy_scs(S)
_, _, W = compute_forced_counts(preprocess_strings(S))
best = T_g if len(T_g) <= 2 * W else min(T_g, scs_2approx(S).superstring, key=len)
if len(best) == W:
    print("Certified exact global optimum (|T| == W <= OPT)")
```

---

## Benchmarks

All numbers match [`bench/bench_scs2core_results.json`](bench/bench_scs2core_results.json). Measured single-threaded on `Intel Core i5-7300HQ @ 2.50 GHz`, Windows x64, Python 3.11.0, `w64devkit GCC 16.2.0 -O3 -std=c11` (warmed median of 5–9 repetitions for SCS2 and 3–5 for Python Greedy; `IQR/median` `1.0%–5.6%`).

### 1. Shibata 2026 Greedy Counterexamples (Synthetic Worst-Case, `arXiv:2609.01365v1`)

`CertGreedy` executes the Section 5 merge schedule of `arXiv:2609.01365v1` with runtime assertions verifying maximum overlap (`assert ov_ab == gmax` on all Phase-2 merges, plus all Phase-1 merges for $s \le 6, t \le 2$ and the first Phase-1 merge for larger sizes). `Default Greedy` uses pool-order tie-breaking.

| Instance ($k=2s$) | $\lvert S \rvert$ | $W$ (LB) | Exact $\mathrm{OPT}$ | **SCS2-Core** | Default Greedy | Certified Worst-Tie Greedy | SCS2 vs CertGreedy | SCS2 Med ms |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `s=5, t=1` ($k=10$) | 22 | 22 | 31 | **31 (`1.00×`)** | 38 (`1.23×`) | 47 (`1.52×`) | −34.0% | 0.69 ms |
| `s=5, t=2` ($k=10$) | 44 | 44 | 53 | **53 (`1.00×`)** | 75 (`1.42×`) | 93 (`1.75×`) | −43.0% | 1.27 ms |
| `s=6, t=2` ($k=12$) | 52 | 52 | 63 | **63 (`1.00×`)** | 76 (`1.21×`) | 111 (`1.76×`) | −43.2% | 2.05 ms |
| `s=7, t=2` ($k=14$) | 60 | 60 | 73 | **73 (`1.00×`)** | 99 (`1.36×`) | 129 (`1.77×`) | −43.4% | 3.47 ms |
| `s=8, t=3` ($k=16$) | 102 | 102 | 117 | **117 (`1.00×`)** | 165 (`1.41×`) | 220 (`1.88×`) | −46.8% | 8.33 ms |
| `s=10, t=2` ($k=20$) | 84 | 84 | 103 | **103 (`1.00×`)** | 139 (`1.35×`) | 183 (`1.78×`) | −43.7% | 13.46 ms |
| `s=10, t=8` ($k=20$) | 336 | 336 | 355 | **355 (`1.00×`)** | 547 (`1.54×`) | 729 (`2.05×`) | −51.3% | 69.47 ms |

*(Note: `greedy_scs` in `scs2core/scs2.py` is an incremental $O(n^2 L)$ pure-Python reference, not a linear-time suffix-tree C implementation, so its wall-clock time is omitted from Table 1.)*

### 2. Internal C11 Accelerator vs Own Pure-Python Fallback (25 Hard Periodic Sets)

Compares `use_c11=True` against our own pure-Python reference `use_c11=False` on the same algorithm:

| Path | Native C11 (`scs2_core.c`) | Own Pure-Python Fallback | Internal Speedup |
|---|---:|---:|---:|
| Stage-2 `compute_forced_counts` | **27.45 ms** | 1,230.82 ms | **44.8×** |
| End-to-end `scs_2approx` (via sparse `scs2_base_edges`) | **40.98 ms** | 1,228.08 ms* | **30.0×** |

*\*Separate benchmark runs have ~1–1.5% inter-run median jitter on pure Python, which masks the ~1% share of Sections 3–7.*

### 3. Small Code Slices & Structured REST Route Template

Where Greedy wins in length — and where $W$ certifies optimality:

| Dataset | $\lvert S \rvert$ | $W$ (LB) | SCS2-Core (`ms`) | Py Greedy (`ms`) | SCS2 vs Greedy | Eager Portfolio (`ms`) |
|---|---:|---:|---:|---:|---:|---:|
| `c11_source_ht` (`src/scs2_core.c`, 400 B slice) | 39 | **400** | 418 (`9.08 ms`) | **400** *(certified OPT)* (`17.38 ms`) | +4.5% | **400** (`26.46 ms`) |
| `c11_source_blocking` (`src/scs2_core.c`, 500 B slice) | 41 | 456 | 469 (`20.79 ms`) | **468** (`17.45 ms`) | +0.2% | **468** (`38.24 ms`) |
| `lean4_proof_slices` (`lean/SCS2CoreBridge.lean`, 450 B) | 40 | 450 | 475 (`10.01 ms`) | **461** (`19.01 ms`) | +3.0% | **461** (`29.02 ms`) |
| `rest_api_paths` (18 generated route templates) | 18 | **690** | 724 (`9.22 ms`) | **690** *(certified OPT)* (`6.56 ms`) | +4.9% | **690** (`15.78 ms`) |

On `c11_source_ht` and `rest_api_paths`, observing $|\text{Greedy}| = W$ (`400 == 400`, `690 == 690`) proves Greedy achieved exact global $\mathrm{OPT}$.

### 4. Synthetic DNA Shotgun & 500-Instance Held–Karp Exact Oracle

- **Synthetic tandem-repeat DNA shotgun (3 genomes, 120–195 bp, 19–31 reads):** `SCS2-Core` takes `4.21–8.20 ms` (`1.070×–1.109× W`); Greedy is `1.6%–9.4%` shorter (`120/145/186` vs `122/160/198`, i.e. SCS2 is `1.7%–10.3%` longer).
- **500 synthetic random & periodic instances vs exact Held–Karp DP (`n = 2..10`):**
  - `0 / 500` violations of $W \le \mathrm{OPT} \le |T| \le 2W \le 2\,\mathrm{OPT}$.
  - `SCS2-Core`: mean `1.1821× OPT`, median `1.1429× OPT`, max `1.9167× OPT`.
  - `Greedy`: mean `1.0041× OPT`, max `1.1786× OPT` (Greedy shorter on `404/500`, tied `86/500`, SCS2 shorter `10/500`).

---

## Limitations & Scope

1. **Average-case length:** On random or non-adversarial inputs, Greedy is usually shorter (`1.004×` vs `1.182× OPT`). Running Greedy + Stage-2 (`W`) as a lazy portfolio preserves Greedy's length while enforcing the $\le 2\,\mathrm{OPT}$ ceiling (skipping Sections 3–7, ~33% of C11 runtime, whenever $|\text{Greedy}| \le 2W$).
2. **Complexity & memory:** Substring closure scales as $O(n L^2)$ substrings and Stage-2 blocking checks scale up to $O(|V| \cdot |\text{active}|)$. Both `scs2core/scs2.py` (pre-checked before `ctypes` allocation) and `src/scs2_core.c` cap the upper bound $\sum L(L+1)/2$ at $2^{24}$ (`16.7M`). This targets short-to-medium string sets, not gigabase long-read genome assembly.
3. **ASCII fast path:** `src/scs2_core.c` handles single-byte ASCII buffers (including embedded `\x00` bytes with explicit `flat_len` bounds checking). Non-ASCII Unicode inputs fall back transparently to pure Python.
4. **Standalone Lean 4 scratchpad:** [`lean/SCS2CoreBridge.lean`](lean/SCS2CoreBridge.lean) is a small 186-line zero-Mathlib Lean 4.24.0 scratchpad checking 1 inductive + 2 algebraic periodicity lemmas (`periodic_eq_mod`, `periodic_agree_same_period`, weakened `p+q` `periodic_agree_pq`) and 5 elementary `omega`/budget checks. It is **not** connected to or verifying `src/scs2_core.c` or `scs2core/scs2.py`.

---

## Architecture & Verification

| Component | Path | Summary |
|---|---|---|
| **Native C11 Stage-2 & Held–Karp** | [`src/scs2_core.c`](src/scs2_core.c) | Portable C11 (`-O3 -std=c11 -Wall -Wextra -Werror -Wpedantic -Wshadow`, plus `-fanalyzer` in GCC CI): `flat_len` bounds checks, $O(1)$ prefix/suffix IDs, $O(L)$ KMP border chains, contiguous 40 B `active_word_t` with 64-bit KMP-period & dual char/bigram Bloom filters, division-free inner loop, sparse `scs2_base_edges` export (skipping ~80–88% zero-edge nodes on Shibata/code slices), overflow-checked Held–Karp DP (`n ≤ 20`), zero mutable `static` state. |
| **Sections 3–7 Solver & Python API** | [`scs2core/scs2.py`](scs2core/scs2.py) | ~1,415-line Python 3.10+ stdlib implementation of Sections 2–7: pure-Python Stage-2 fallback, Hierholzer walk lifting & pointwise-ordered layers, host requests (Lemma 4.4), collective/individual blocks, lex-max cycle opening (Lemma 6.2), Euler tour self-check, and incremental $O(n^2 L)$ `greedy_scs`. |
| **Tests, C11 Fuzz & CI** | [`tests/test_scs2core.py`](tests/test_scs2core.py), [`tests/c_sanitizer_test.c`](tests/c_sanitizer_test.c), [`.github/workflows/ci.yml`](.github/workflows/ci.yml) | Python suite: 200 random + 7 edge (NUL/Unicode/$p\ge 64$) + 6 unique branch-witness parity tests (covering 8/12 instrumented Section 5–6 branches), 509 Held–Karp oracle checks, Shibata default + worst-tie Greedy (`2.05×`), DNA & code slices, `--fuzz N`. C11 harness: ABI/overflow rejection tests + 500-trial deterministic C11 fuzzer under GCC & Clang `-fsanitize=address,undefined -fno-sanitize-recover=all`. |
| **Lean 4 Scratchpad** | [`lean/SCS2CoreBridge.lean`](lean/SCS2CoreBridge.lean) | Standalone Lean 4.24.0 (`0 sorry`, Prelude only) periodicity & accounting lemmas checked in CI. |

---

## License

MIT — see [`LICENSE`](LICENSE).
