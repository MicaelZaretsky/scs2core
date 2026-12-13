"""SCS2-Core — Verified Polynomial-Time Factor-2 Shortest Common Superstring Engine (C11 + Python + Lean 4)."""

from .scs2 import (
    SCSResult,
    compute_forced_counts,
    exact_scs_held_karp,
    greedy_scs,
    has_c11_accelerator,
    max_overlap,
    preprocess_strings,
    scs_2approx,
)

__all__ = [
    "SCSResult",
    "compute_forced_counts",
    "exact_scs_held_karp",
    "greedy_scs",
    "has_c11_accelerator",
    "max_overlap",
    "preprocess_strings",
    "scs_2approx",
]
__version__ = "1.0.0"
