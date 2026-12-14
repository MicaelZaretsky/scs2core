"""SCS2-Core — Verified Implementation of the Polynomial-Time Factor-2 Shortest Common Superstring Algorithm.

Faithfully implements the deterministic polynomial-time factor-2 algorithm of:
  OpenAI (Sep 24, 2026), "A Polynomial-Time 2-Approximation for Shortest Common Superstring"
  (Lean 4 formalized in github.com/openai/math, OAI.Computability.Superstring.Main).

Guarantees for EVERY finite string collection S:
  1. Output T is a valid common superstring: every s in S is a contiguous substring of T.
  2. Computes a certified lower bound W <= OPT(S) via forced substring occurrence counts.
  3. |T| <= 2 * W <= 2 * OPT(S) unconditionally (zero galactic constants, zero randomness).

Also includes baselines & exact oracle:
  - greedy_scs(S): classical maximum-overlap Greedy
  - exact_scs_held_karp(S): exact O(n^2 * 2^n) DP oracle (C11 for n <= 20, Python fallback)
"""

from __future__ import annotations

from collections import defaultdict
import ctypes
from dataclasses import dataclass
from pathlib import Path
import sys
from typing import Dict, List, Optional, Sequence, Set, Tuple


def _load_c11_lib() -> Optional[ctypes.CDLL]:
    pkg = Path(__file__).resolve().parent
    names = ["scs2_core.dll"] if sys.platform == "win32" else (
        ["libscs2_core.dylib"] if sys.platform == "darwin" else ["libscs2_core.so"]
    )
    for name in names:
        p = pkg / name
        if p.is_file():
            try:
                lib = ctypes.CDLL(str(p))
                lib.scs2_forced_counts.argtypes = [
                    ctypes.c_void_p,
                    ctypes.c_uint32,
                    ctypes.c_uint32,
                    ctypes.POINTER(ctypes.c_uint32),
                    ctypes.POINTER(ctypes.c_uint32),
                    ctypes.c_uint32,
                    ctypes.POINTER(ctypes.c_uint32),
                    ctypes.POINTER(ctypes.c_uint32),
                    ctypes.POINTER(ctypes.c_uint32),
                    ctypes.POINTER(ctypes.c_int32),
                    ctypes.POINTER(ctypes.c_int64),
                ]
                lib.scs2_forced_counts.restype = ctypes.c_int
                if hasattr(lib, "scs2_base_edges"):
                    lib.scs2_base_edges.argtypes = [
                        ctypes.c_void_p,
                        ctypes.c_uint32,
                        ctypes.c_uint32,
                        ctypes.POINTER(ctypes.c_uint32),
                        ctypes.POINTER(ctypes.c_uint32),
                        ctypes.c_uint32,
                        ctypes.POINTER(ctypes.c_uint32),
                        ctypes.POINTER(ctypes.c_uint32),
                        ctypes.POINTER(ctypes.c_uint32),
                        ctypes.POINTER(ctypes.c_uint32),
                        ctypes.POINTER(ctypes.c_int32),
                        ctypes.POINTER(ctypes.c_int32),
                        ctypes.POINTER(ctypes.c_int64),
                    ]
                    lib.scs2_base_edges.restype = ctypes.c_int
                lib.scs2_held_karp.argtypes = [
                    ctypes.c_uint32,
                    ctypes.POINTER(ctypes.c_int32),
                    ctypes.POINTER(ctypes.c_int32),
                    ctypes.POINTER(ctypes.c_int32),
                    ctypes.POINTER(ctypes.c_int32),
                ]
                lib.scs2_held_karp.restype = ctypes.c_int
                return lib
            except OSError:
                return None
    return None


_C11_LIB = _load_c11_lib()
_C11_MAX_SUBSTRINGS = 1 << 24


def has_c11_accelerator() -> bool:
    """Return True iff the native C11 shared library was loaded successfully."""
    return _C11_LIB is not None


@dataclass(frozen=True)
class SCSResult:
    superstring: str
    length: int
    lower_bound_W: int
    ratio_vs_W: float
    num_required: int
    num_substrings_V: int
    num_layers: int
    num_groups: int
    added_up_cost: int
    branch_stats: Dict[str, int]


def preprocess_strings(strings: Sequence[str]) -> List[str]:
    """Remove empty strings, duplicates, and any string contained in another."""
    uniq = sorted({s for s in strings if s}, key=lambda x: (-len(x), x))
    kept: List[str] = []
    for s in uniq:
        if any(s in longer for longer in kept):
            continue
        kept.append(s)
    kept.sort()
    return kept


def least_period(s: str) -> int:
    """Return the least positive period p of cyclic string s (p | len(s))."""
    n = len(s)
    if n == 0:
        return 0
    # KMP prefix function: p = n - pi[n-1] divides n iff s is periodic with period p
    pi = [0] * n
    j = 0
    for i in range(1, n):
        while j > 0 and s[i] != s[j]:
            j = pi[j - 1]
        if s[i] == s[j]:
            j += 1
        pi[i] = j
    cand = n - pi[-1]
    return cand if (n % cand == 0) else n


def lex_max_rotation(s: str) -> Tuple[str, int]:
    """Return (lexicographically greatest rotation of s, starting index) in O(|s|) via Duval/Booth."""
    n = len(s)
    if n <= 1:
        return s, 0
    ss = s + s
    i, j, k = 0, 1, 0
    while i < n and j < n and k < n:
        a = ss[i + k]
        b = ss[j + k]
        if a == b:
            k += 1
        elif a < b:
            i += k + 1
            if i <= j:
                i = j + 1
            k = 0
        else:
            j += k + 1
            if j <= i:
                j = i + 1
            k = 0
    best = min(i, j)
    return ss[best : best + n], best


def lex_min_rotation(s: str) -> str:
    n = len(s)
    if n <= 1:
        return s
    ss = s + s
    i, j, k = 0, 1, 0
    while i < n and j < n and k < n:
        a = ss[i + k]
        b = ss[j + k]
        if a == b:
            k += 1
        elif a > b:
            i += k + 1
            if i <= j:
                i = j + 1
            k = 0
        else:
            j += k + 1
            if j <= i:
                j = i + 1
            k = 0
    best = min(i, j)
    return ss[best : best + n]


def compare_periodic_inf(p1: str, p2: str) -> int:
    """Compare infinite periodic words p1^inf vs p2^inf (-1, 0, +1) in <= |p1|+|p2| steps (Lemma 3.4)."""
    n1, n2 = len(p1), len(p2)
    for idx in range(n1 + n2):
        c1 = p1[idx % n1]
        c2 = p2[idx % n2]
        if c1 != c2:
            return -1 if c1 < c2 else 1
    return 0


def word_from_text(prim: str, start: int, end: int) -> str:
    """Spell window [start, end) of infinite periodic text defined by `prim`."""
    if end <= start:
        return ""
    p = len(prim)
    off = start % p
    length = end - start
    if off + length <= p:
        return prim[off : off + length]
    # Repeat prim cleanly
    reps = (off + length + p - 1) // p
    return (prim * reps)[off : off + length]


# ============================================================================
# Section 2: Forced Occurrence Counts m(s) & Blocking Functional B_A(s; m)
# ============================================================================

def compute_forced_counts_py(req: List[str]) -> Tuple[Set[str], Dict[str, int], int]:
    """Pure-Python reference for substring closure V, forced occurrence counts m(s), and W <= OPT(S)."""
    V: Set[str] = {""}
    alphabet: Set[str] = set()
    max_len = 0
    for s in req:
        max_len = max(max_len, len(s))
        for ch in s:
            alphabet.add(ch)
        for i in range(len(s)):
            for j in range(i + 1, len(s) + 1):
                V.add(s[i:j])

    req_set = set(req)
    by_len: List[List[str]] = [[] for _ in range(max_len + 1)]
    for w in V:
        by_len[len(w)].append(w)
    for lst in by_len:
        lst.sort()

    # Precompute periodic rules: for each v in V with |v| >= 2, and each period 1 <= p < |v|
    # such that v matches period-p template P = v[:p], record rules triggering on prefixes w = v[:|v|-k*p].
    # rules_for_w[w] = list of (v, P, k)
    rules_for_w: Dict[str, List[Tuple[str, str, int]]] = defaultdict(list)
    for L in range(2, max_len + 1):
        for v in by_len[L]:
            for p in range(1, L):
                # Check if v has period p (v[i] == v[i - p] for all i >= p)
                if v[p:] == v[:-p]:
                    P = v[:p]
                    k = 1
                    while L - k * p >= 1:
                        w = v[: L - k * p]
                        rules_for_w[w].append((v, P, k))
                        k += 1

    m: Dict[str, int] = {}
    # Active words with m(r) > 0, indexed by length (only words of len >= |s|+2 contribute to B_A(s; m))
    active_words: List[str] = []
    # Cache B_A(s; m) for (P, s) once all words strictly longer than s have been finalized
    ba_cache: Dict[Tuple[str, str], int] = {}

    def blocking_sum(P: str, s: str) -> int:
        key = (P, s)
        if key in ba_cache:
            return ba_cache[key]
        p = len(P)
        ls = len(s)
        total = 0
        for r in active_words:
            lr = len(r)
            if lr < ls + 2:
                continue
            mr = m[r]
            if mr == 0:
                continue
            mid = r[1 : lr - 1]
            # Check if s occurs inside mid
            pos = mid.find(s)
            if pos == -1:
                continue
            # All valid j in [1, lr - ls - 1] have j = pos + 1
            while pos != -1:
                j = pos + 1
                # Check (2.2) first (O(1) early rejection!)
                if r[0] != P[(-j) % p] and r[lr - 1] != P[(lr - 1 - j) % p]:
                    # Check (2.1): r[h] == P[(h - j) % p] for all 1 <= h <= lr - 2
                    ok = True
                    for h in range(1, lr - 1):
                        if r[h] != P[(h - j) % p]:
                            ok = False
                            break
                    if ok:
                        total += mr
                pos = mid.find(s, pos + 1)
        ba_cache[key] = total
        return total

    # Descending recursion on word length max_len .. 1
    alpha_sorted = sorted(alphabet)
    for L in range(max_len, 0, -1):
        for s in by_len[L]:
            lb = 1 if s in req_set else 0
            left_sum = 0
            right_sum = 0
            for c in alpha_sorted:
                cs = c + s
                if cs in m:
                    left_sum += m[cs]
                sc = s + c
                if sc in m:
                    right_sum += m[sc]
            if left_sum > lb:
                lb = left_sum
            if right_sum > lb:
                lb = right_sum

            # Apply periodicity rules (2.6) constraining m(s)
            if s in rules_for_w:
                for v, P, k in rules_for_w[s]:
                    if m[v] > blocking_sum(P, v):
                        cand = blocking_sum(P, s) + k + 1
                        if cand > lb:
                            lb = cand

            m[s] = lb
            if lb > 0:
                active_words.append(s)

    W = sum(m.get(c, 0) for c in alpha_sorted)
    return V, m, W


def compute_forced_counts(req: List[str], *, use_c11: bool = True) -> Tuple[Set[str], Dict[str, int], int]:
    """Compute substring closure V, forced occurrence counts m(s), and W = sum_c m(c) <= OPT(S).
    Automatically uses native C11 accelerator for ASCII strings.
    """
    if not req:
        return {""}, {}, 0
    if use_c11 and _C11_LIB is not None and all(s.isascii() for s in req):
        max_cap = sum((len(s) * (len(s) + 1)) // 2 for s in req)
        if max_cap <= _C11_MAX_SUBSTRINGS:
            parts = [s.encode("ascii") for s in req]
            flat = b"".join(parts)
            flat_buf = ctypes.create_string_buffer(flat, len(flat))
            n_req = len(parts)
            offs = (ctypes.c_uint32 * n_req)()
            lens = (ctypes.c_uint32 * n_req)()
            pos = 0
            for i, b in enumerate(parts):
                offs[i] = pos
                lens[i] = len(b)
                pos += len(b)
            out_num = ctypes.c_uint32(0)
            out_off = (ctypes.c_uint32 * (max_cap + 1))()
            out_len = (ctypes.c_uint32 * (max_cap + 1))()
            out_m = (ctypes.c_int32 * (max_cap + 1))()
            out_W = ctypes.c_int64(0)
            rc = _C11_LIB.scs2_forced_counts(
                flat_buf,
                ctypes.c_uint32(len(flat)),
                ctypes.c_uint32(n_req),
                offs,
                lens,
                ctypes.c_uint32(max_cap + 1),
                ctypes.byref(out_num),
                out_off,
                out_len,
                out_m,
                ctypes.byref(out_W),
            )
            if rc == 0:
                flat_str = "".join(req)
                V: Set[str] = {""}
                m: Dict[str, int] = {}
                cnt = int(out_num.value)
                for i in range(cnt):
                    o = int(out_off[i])
                    ln = int(out_len[i])
                    sub = flat_str[o : o + ln]
                    V.add(sub)
                    m[sub] = int(out_m[i])
                return V, m, int(out_W.value)
    return compute_forced_counts_py(req)


# ============================================================================
# Section 3: Balanced Base Graph, Walk Decomposition & Ordered Layers
# ============================================================================

@dataclass
class Layer:
    layer_id: int
    group_id: int
    prim: str          # Primitive periodic word aligned so x=0 is distinguished (lex-max rotation)
    p: int             # len(prim)
    z_base: List[int]  # z(0..p-1) satisfying z(x-1) <= z(x), z(x-1) >= x, z(x+p) = z(x) + p
    rooted: bool = False
    block_id: int = -1

    def z(self, x: int) -> int:
        q, r = divmod(x, self.p)
        return self.z_base[r] + q * self.p

    def f(self, x: int) -> int:
        return self.z(x - 1)

    def l(self, x: int) -> int:
        return self.z(x)

    def word(self, x: int, e: int) -> str:
        return word_from_text(self.prim, x, e)

    def min_vertex_window(self) -> Tuple[int, int, int]:
        """Return (min_len, x, e) over one period x in 0..p-1 (minimum vertex length occurs at f(x))."""
        best_len = 10**18
        best_x = 0
        best_e = 0
        for x in range(self.p):
            e = self.f(x)
            ln = e - x
            if ln < best_len:
                best_len = ln
                best_x = x
                best_e = e
        return best_len, best_x, best_e


@dataclass
class Group:
    group_id: int
    prim: str          # lex-max rotation (distinguished position t = 0!)
    lex_min: str       # lex-min rotation (for tie-breaking in Section 5)
    p: int
    layers: List[Layer]  # sorted pointwise increasing: layers[0] lowest .. layers[-1] highest


def build_base_edges(V: Set[str], m: Dict[str, int]) -> Tuple[Dict[str, int], Dict[str, int]]:
    """Compute u(s) and d(s) multiplicities (2.8) for nonempty s in V in O(|V|) time."""
    _ = V
    left_sum: Dict[str, int] = defaultdict(int)
    right_sum: Dict[str, int] = defaultdict(int)
    for s, ms in m.items():
        if ms > 0 and len(s) >= 2:
            left_sum[s[1:]] += ms
            right_sum[s[:-1]] += ms
    u_mult: Dict[str, int] = {}
    d_mult: Dict[str, int] = {}
    for s, ms in m.items():
        if ms <= 0:
            continue
        lu = ms - left_sum.get(s, 0)
        ld = ms - right_sum.get(s, 0)
        assert lu >= 0 and ld >= 0
        if lu > 0:
            u_mult[s] = lu
        if ld > 0:
            d_mult[s] = ld
    return u_mult, d_mult


def _compute_base_edges_fast(
    req: List[str],
    *,
    use_c11: bool = True,
) -> Tuple[int, Dict[str, int], Dict[str, int], int]:
    """Compute (|V|, u_mult, d_mult, W) directly via C11 sparse edge extraction when available."""
    if not req:
        return 1, {}, {}, 0
    if use_c11 and _C11_LIB is not None and hasattr(_C11_LIB, "scs2_base_edges") and all(s.isascii() for s in req):
        max_cap = sum((len(s) * (len(s) + 1)) // 2 for s in req)
        if max_cap <= _C11_MAX_SUBSTRINGS:
            parts = [s.encode("ascii") for s in req]
            flat = b"".join(parts)
            flat_buf = ctypes.create_string_buffer(flat, len(flat))
            n_req = len(parts)
            offs = (ctypes.c_uint32 * n_req)()
            lens = (ctypes.c_uint32 * n_req)()
            pos = 0
            for i, b in enumerate(parts):
                offs[i] = pos
                lens[i] = len(b)
                pos += len(b)
            out_num_subs = ctypes.c_uint32(0)
            out_num_edges = ctypes.c_uint32(0)
            out_off = (ctypes.c_uint32 * (max_cap + 1))()
            out_len = (ctypes.c_uint32 * (max_cap + 1))()
            out_u = (ctypes.c_int32 * (max_cap + 1))()
            out_d = (ctypes.c_int32 * (max_cap + 1))()
            out_W = ctypes.c_int64(0)
            rc = _C11_LIB.scs2_base_edges(
                flat_buf,
                ctypes.c_uint32(len(flat)),
                ctypes.c_uint32(n_req),
                offs,
                lens,
                ctypes.c_uint32(max_cap + 1),
                ctypes.byref(out_num_subs),
                ctypes.byref(out_num_edges),
                out_off,
                out_len,
                out_u,
                out_d,
                ctypes.byref(out_W),
            )
            if rc == 0:
                flat_str = "".join(req)
                u_mult: Dict[str, int] = {}
                d_mult: Dict[str, int] = {}
                ecnt = int(out_num_edges.value)
                for i in range(ecnt):
                    o = int(out_off[i])
                    ln = int(out_len[i])
                    sub = flat_str[o : o + ln]
                    uv = int(out_u[i])
                    dv = int(out_d[i])
                    if uv > 0:
                        u_mult[sub] = uv
                    if dv > 0:
                        d_mult[sub] = dv
                # +1 accounts for empty string "" in V
                return int(out_num_subs.value) + 1, u_mult, d_mult, int(out_W.value)
    V, m, W = compute_forced_counts(req, use_c11=use_c11)
    u_mult, d_mult = build_base_edges(V, m)
    return len(V), u_mult, d_mult, W


def decompose_into_layers(
    u_mult: Dict[str, int],
    d_mult: Dict[str, int],
    W: int,
) -> Tuple[List[Group], List[Layer]]:
    """Decompose balanced base graph into closed walks and sort into pointwise-ordered layers (Lemma 3.2)."""
    # Build mutable adjacency lists: edge = (kind 'U'|'D', target_word)
    adj: Dict[str, List[Tuple[str, str]]] = defaultdict(list)
    for s, cnt in sorted(u_mult.items()):
        pref = s[:-1]
        for _ in range(cnt):
            adj[pref].append(("U", s))
    for s, cnt in sorted(d_mult.items()):
        suf = s[1:]
        for _ in range(cnt):
            adj[s].append(("D", suf))

    # Extract edge-disjoint Eulerian closed walks from every connected component
    walks: List[List[Tuple[str, str, str]]] = []  # each step: (u_vert, kind, v_vert)
    verts_sorted = sorted(adj.keys())
    for start_v in verts_sorted:
        while adj[start_v]:
            # Hierholzer closed walk from start_v
            stack_v = [start_v]
            stack_e: List[Optional[Tuple[str, str, str]]] = [None]
            tour_edges: List[Tuple[str, str, str]] = []
            while stack_v:
                cur = stack_v[-1]
                if adj[cur]:
                    kind, nxt = adj[cur].pop()
                    stack_v.append(nxt)
                    stack_e.append((cur, kind, nxt))
                else:
                    stack_v.pop()
                    e_taken = stack_e.pop()
                    if e_taken is not None:
                        tour_edges.append(e_taken)
            tour_edges.reverse()
            if tour_edges:
                walks.append(tour_edges)

    # Lift each closed walk to periodic text + exit ends Z_j(x), grouped by primitive lex-max rotation
    group_exits: Dict[str, List[List[int]]] = {}  # prim -> list of E_x buckets for x in 0..p-1
    for w_edges in walks:
        # Rotate walk so it starts immediately after a DOWN edge (guaranteed >= 1 down edge!)
        down_idx = next(i for i, (_, kind, _) in enumerate(w_edges) if kind == "D")
        rot = w_edges[down_idx + 1 :] + w_edges[: down_idx + 1]
        # Now rot[-1] is a DOWN edge, so rot[0] begins at start x = 0 with word w0 = rot[0][0]
        w0 = rot[0][0]
        L0 = len(w0)
        up_chars: List[str] = []
        Z_walk: List[int] = []
        e_cur = L0
        for u_v, kind, v_v in rot:
            if kind == "U":
                up_chars.append(v_v[-1])
                e_cur += 1
            else:
                Z_walk.append(e_cur)
        P_len = len(up_chars)
        assert P_len == len(Z_walk) and P_len > 0

        # Reconstruct periodic text A_walk[0..P_len-1]: A_walk[(L0 + k) % P_len] = up_chars[k]
        A_arr = [""] * P_len
        for k, ch in enumerate(up_chars):
            A_arr[(L0 + k) % P_len] = ch
        A_str = "".join(A_arr)
        # Sanity assert: w0 matches A_str starting at 0
        assert word_from_text(A_str, 0, L0) == w0, "Walk lift word mismatch!"

        # Reduce to least period p and align to lex-max rotation (distinguished position t = 0!)
        p = least_period(A_str)
        dj = P_len // p
        prim_raw = A_str[:p]
        prim_max, shift = lex_max_rotation(prim_raw)
        # prim_max[x % p] == A_str[(x + shift) % P_len]
        # So aligned exit end at start x is Z_aligned(x) = Z_walk(x + shift) - shift!
        if prim_max not in group_exits:
            group_exits[prim_max] = [[] for _ in range(p)]

        def z_walk_fn(idx: int) -> int:
            q, r = divmod(idx, P_len)
            return Z_walk[r] + q * P_len

        for x in range(p):
            for r in range(dj):
                val = z_walk_fn(x + shift + r * p) - (shift + r * p)
                group_exits[prim_max][x].append(val)

    # Sort groups by (p, lex_min_rotation(prim)) as required in Section 5!
    group_specs = sorted(
        [(len(prim), lex_min_rotation(prim), prim) for prim in group_exits.keys()]
    )

    groups: List[Group] = []
    all_layers: List[Layer] = []
    for gid, (p, lmin, prim) in enumerate(group_specs):
        buckets = group_exits[prim]
        for x in range(p):
            buckets[x].sort()
        h = len(buckets[0])
        g_layers: List[Layer] = []
        for idx in range(h):
            z_base = [buckets[x][idx] for x in range(p)]
            lyr = Layer(layer_id=len(all_layers), group_id=gid, prim=prim, p=p, z_base=z_base)
            # Verify Lemma 3.2 invariants (3.1)
            for x in range(p):
                assert lyr.z(x - 1) <= lyr.z(x) and lyr.z(x - 1) >= x
            g_layers.append(lyr)
            all_layers.append(lyr)
        groups.append(Group(group_id=gid, prim=prim, lex_min=lmin, p=p, layers=g_layers))

    assert sum(lyr.p for lyr in all_layers) == W, "Layer period sum != W!"
    return groups, all_layers


# ============================================================================
# Section 4: Ordered-Window Closed Walk Materialization (Lemma 4.1..4.4)
# ============================================================================

def emit_ordered_walk(
    prim: str,
    windows: Sequence[Tuple[int, int]],
    added_edges: List[Tuple[str, str, str]],
) -> int:
    """Materialize an ordered list of windows [(a_0,b_0), ..., (a_m,b_m)] (Lemma 4.1).
    Returns exact up-edge cost (= b_m - b_0).
    """
    up_cost = 0
    for i in range(len(windows) - 1):
        a, b = windows[i]
        c, d = windows[i + 1]
        assert a <= c and b <= d, f"Unordered window transition ({a},{b}) -> ({c},{d})"
        if c <= b:
            # Down from [a, b) to [c, b)
            for x in range(a, c):
                u = word_from_text(prim, x, b)
                v = word_from_text(prim, x + 1, b)
                added_edges.append((u, "D", v))
            # Up from [c, b) to [c, d)
            for e in range(b, d):
                u = word_from_text(prim, c, e)
                v = word_from_text(prim, c, e + 1)
                added_edges.append((u, "U", v))
                up_cost += 1
        else:
            # Down from [a, b) to empty word ""
            for x in range(a, b):
                u = word_from_text(prim, x, b)
                v = word_from_text(prim, x + 1, b)
                added_edges.append((u, "D", v))
            # Gap letters [b, c): up "" -> A[k], down A[k] -> ""
            for k in range(b, c):
                ch = prim[k % len(prim)]
                added_edges.append(("", "U", ch))
                added_edges.append((ch, "D", ""))
                up_cost += 1
            # Up from "" to [c, d)
            for e in range(c, d):
                u = word_from_text(prim, c, e)
                v = word_from_text(prim, c, e + 1)
                added_edges.append((u, "U", v))
                up_cost += 1
    assert up_cost == windows[-1][1] - windows[0][1]
    return up_cost


def emit_round_trip_eps(word: str, added_edges: List[Tuple[str, str, str]]) -> int:
    """Round trip from `word` down to empty word and back up to `word` (cost == len(word))."""
    n = len(word)
    # Down: word -> word[1:] -> ... -> ""
    for i in range(n):
        added_edges.append((word[i:], "D", word[i + 1 :]))
    # Up: "" -> word[:1] -> ... -> word
    for i in range(n):
        added_edges.append((word[:i], "U", word[: i + 1]))
    return n


def emit_band_join(
    prim: str,
    t: int,
    H: int,
    E: int,
    h: int,
    added_edges: List[Tuple[str, str, str]],
) -> int:
    """Lemma 4.2: join ordered band at start t between bottom last end E and top first end H (cost <= h)."""
    if E >= H:
        return 0
    assert H - E <= h and h >= 0 and h % len(prim) == 0
    return emit_ordered_walk(prim, [(t, E), (t, H), (t + h, E + h)], added_edges)


def emit_collective_link(
    layers: Sequence[Layer],
    a: int,
    b: int,
    added_edges: List[Tuple[str, str, str]],
) -> int:
    """Lemma 4.3: collective cost-K closed walk based at R=[a,b) touching all k layers."""
    k = len(layers)
    p = layers[0].p
    prim = layers[0].prim
    K = k * p
    rH = layers[-1].f(a)
    rL = layers[0].l(a)
    assert rH <= b + K and rH - rL <= K and rL + K >= b
    Y = max(b, rH)
    wins: List[Tuple[int, int]] = [(a, b)]
    # Visit layers from top to bottom (pointwise order -> starts x_i are nondecreasing!)
    for lyr in reversed(layers):
        # Least x >= a with z_i(x) >= Y
        xi = a
        while lyr.z(xi) < Y:
            xi += 1
        assert xi <= a + K and lyr.f(xi) <= Y <= lyr.l(xi)
        wins.append((xi, Y))
    wins.append((a + K, b + K))
    return emit_ordered_walk(prim, wins, added_edges)


def emit_collective_short_contact_link(
    layers: Sequence[Layer],
    t: int,
    a: int,
    b: int,
    q: int,
    added_edges: List[Tuple[str, str, str]],
) -> Tuple[int, str]:
    """Lemma 6.2: realize collective link so connected piece contains a contact word of length <= q."""
    k = len(layers)
    p = layers[0].p
    prim = layers[0].prim
    K = k * p
    # Check if any constituent layer already has a vertex of length <= q
    for lyr in layers:
        mlen, mx, me = lyr.min_vertex_window()
        if mlen <= q:
            cost = emit_collective_link(layers, a, b, added_edges)
            return cost, lyr.word(mx, me)
    # Otherwise every vertex on constituent layers has length > q, and b - t < q by Lemma 3.5!
    x = min(t, a + K)
    assert a <= x <= a + K and x <= t < b and b - x < q
    F = layers[-1].f(x)
    assert b < F <= layers[-1].f(t) <= b + K
    cost = emit_ordered_walk(prim, [(a, b), (x, b), (x, F), (a + K, b + K)], added_edges)
    return cost, word_from_text(prim, x, b)


# ============================================================================
# Section 5 & 6: Group Processing, Host Requests, Block Cycle Opening
# ============================================================================

@dataclass
class Record:
    host_layer: Layer
    x_host: int       # normalized 0 <= x_host < host.p
    e_host: int
    a_child: int      # aligned start in child coordinates
    b_child: int      # aligned end in child coordinates
    delta: int        # x_child = x_host + delta  <=>  x_host = x_child - delta


@dataclass
class HostRequestBundle:
    child_group_id: int
    child_prim: str
    child_p: int
    record: Record
    requester_layers: List[Layer]
    requester_ends_child: List[int]  # e_child = f_i(a_child) for each requester


@dataclass
class OutgoingBlock:
    block_id: int
    group: Group
    layers: List[Layer]          # ordered lowest..highest
    is_collective: bool          # True: collective block; False: individual (1 layer)
    record: Record               # target record R on target layer
    ind_e_prime: int = 0         # for individual block: e' in [b, b+p] at start a+p


def find_covering_record(
    src_group: Group,
    t: int,
    w_end: int,
    all_layers: Sequence[Layer],
) -> Record:
    """Section 5.3 + Section 7: find actual window R=[a,b) on some layer D with aligned text != A."""
    A_prim = src_group.prim
    p = src_group.p
    w = word_from_text(A_prim, t, w_end)
    assert len(w) >= 1

    for D in all_layers:
        q = D.p
        D_prim = D.prim
        for xD in range(q):
            fD = D.f(xD)
            lD = D.l(xD)
            for eD in range(fD, lD + 1):
                if eD - xD < len(w):
                    continue
                win = D.word(xD, eD)
                pos = win.find(w)
                while pos != -1:
                    # Align D so xD + pos maps to t -> delta = (t - pos) - xD
                    a_child = t - pos
                    b_child = a_child + len(win)
                    delta = a_child - xD
                    # Check D_aligned != A (test p + q positions by Lemma 3.4)
                    same_text = True
                    for u in range(p + q):
                        if D_prim[(u - delta) % q] != A_prim[u % p]:
                            same_text = False
                            break
                    if not same_text:
                        # Check entire window agrees with A on [a_child, b_child)
                        if win == word_from_text(A_prim, a_child, b_child):
                            return Record(D, xD, eD, a_child, b_child, delta)
                    pos = win.find(w, pos + 1)

    raise RuntimeError(f"Lemma 3.3/5.1 guarantee violated: no covering record found for w={w!r}")


def fulfill_host_requests(
    host: Layer,
    bundles: List[HostRequestBundle],
    added_edges: List[Tuple[str, str, str]],
) -> int:
    """Lemma 4.4: fulfill all child-group request bundles at `host`, spending <= q + sum p_i."""
    q = host.p
    # Pick bundle j of minimum child period p_j
    j_idx = min(range(len(bundles)), key=lambda idx: (bundles[idx].child_p, bundles[idx].child_group_id))
    bj_bundle = bundles[j_idx]

    # Convert every bundle into HOST coordinates, wrapping cyclically after record j
    aj_h = bj_bundle.record.x_host
    bj_h = bj_bundle.record.e_host
    T_h = aj_h + q

    positioned: List[Tuple[int, int, int, HostRequestBundle, List[int]]] = []
    for idx, bun in enumerate(bundles):
        ah = bun.record.x_host
        bh = bun.record.e_host
        shift_q = 0
        if idx != j_idx:
            if (ah, bh) < (aj_h, bj_h):
                shift_q = q
        ah += shift_q
        bh += shift_q
        # Convert each requester end e_child to host coords: e_h = e_child - delta + shift_q
        req_ends_h = sorted(e_c - bun.record.delta + shift_q for e_c in bun.requester_ends_child)
        assert aj_h <= ah <= T_h and bj_h <= bh <= bj_h + q
        for eh in req_ends_h:
            assert ah + bun.child_p < eh <= bh - bun.child_p
        positioned.append((ah, bh, idx, bun, req_ends_h))

    # Order remaining bundles in increasing (ah, bh)
    others = [item for item in positioned if item[2] != j_idx]
    others.sort(key=lambda it: (it[0], it[1], it[2]))
    j_item = next(item for item in positioned if item[2] == j_idx)

    # Build host closed excursion (cost == q)
    host_wins: List[Tuple[int, int]] = []
    # First: visit all requester windows at j at start aj_h, then R_j = [aj_h, bj_h)
    e0_j = j_item[4][0]
    for eh in j_item[4]:
        host_wins.append((aj_h, eh))
    host_wins.append((aj_h, bj_h))

    # For each later bundle i != j: compute modified contact Q_{i,e} = [min(a_i + p_i, T), max(e, b_j))
    later_contacts: List[Tuple[HostRequestBundle, int, int, int, int]] = []  # (bun, a_h, e_h, s_h, h_h)
    for ah, bh, idx, bun, req_ends_h in others:
        pi = bun.child_p
        for eh in req_ends_h:
            si = min(ah + pi, T_h)
            hi = max(eh, bj_h)
            assert si < hi and ah <= si <= ah + pi and eh <= hi <= eh + pi
            host_wins.append((si, hi))
            later_contacts.append((bun, ah, eh, si, hi))

    # Return to translated first requester window [T_h, e0_j + q)
    host_wins.append((T_h, e0_j + q))
    total_cost = emit_ordered_walk(host.prim, host_wins, added_edges)

    # Short contact reached on final transition to start T_h:
    last_a, last_b = host_wins[-2]
    # Transition (last_a, last_b) -> (T_h, e0_j + q) passes through [T_h, last_b) if T_h <= last_b else ""
    if T_h <= last_b:
        short_contact = word_from_text(host.prim, T_h, last_b)
    else:
        short_contact = ""
    assert len(short_contact) < bj_bundle.child_p

    # Attach every requester from i != j using its own budget p_i
    for bun, ah, eh, si, hi in later_contacts:
        pi = bun.child_p
        # Translate Q_{i,e} and requester window into child i's text coordinates!
        # Since [si, hi) is inside R_i = [ah, bh), it agrees with child i's text shifted by delta_eff = a_child - ah!
        shift_child = bun.record.a_child - ah
        sc = si + shift_child
        hc = hi + shift_child
        ac = ah + shift_child
        ec = eh + shift_child
        total_cost += emit_ordered_walk(
            bun.child_prim,
            [(sc, hc), (ac + pi, ec + pi), (sc + pi, hc + pi)],
            added_edges,
        )

    # Spend one budget p_j from group j (already touched in vertical start!) to root short_contact to ""
    total_cost += emit_round_trip_eps(short_contact, added_edges)

    # Mark host and all requesters rooted
    host.rooted = True
    for bun in bundles:
        for lyr in bun.requester_layers:
            lyr.rooted = True

    budget = q + sum(len(bun.requester_layers) * bun.child_p for bun in bundles)
    assert total_cost <= budget, f"Host request cost {total_cost} > budget {budget}"
    return total_cost


def scs_2approx(strings: Sequence[str], *, use_c11: bool = True) -> SCSResult:
    """Run the deterministic polynomial-time Factor-2 Shortest Common Superstring algorithm."""
    req = preprocess_strings(strings)
    if not req:
        return SCSResult("", 0, 0, 1.0, 0, 1, 0, 0, 0, {})

    num_V, u_mult, d_mult, W = _compute_base_edges_fast(req, use_c11=use_c11)
    groups, all_layers = decompose_into_layers(u_mult, d_mult, W)

    added_edges: List[Tuple[str, str, str]] = []
    added_up_cost = 0
    stats: Dict[str, int] = defaultdict(int)

    # Incoming request map: host_layer_id -> list of HostRequestBundle
    pending_requests: Dict[int, List[HostRequestBundle]] = defaultdict(list)
    blocks: List[OutgoingBlock] = []

    # Section 5: Process groups in increasing (p, lex_min_rotation) order
    for grp in groups:
        p = grp.p
        prim = grp.prim
        t = 0  # Distinguished position (prim is lex-max rotation!)

        # 5.1 Fulfill incoming requests at every recipient layer in this group
        baseline_idx = -1
        for idx, lyr in enumerate(grp.layers):
            buns = pending_requests.get(lyr.layer_id)
            if buns:
                added_up_cost += fulfill_host_requests(lyr, buns, added_edges)
                stats["host_requests_fulfilled"] += 1
                baseline_idx = idx

        # Root every remaining layer below baseline_idx using its own budget p
        if baseline_idx >= 0:
            base_lyr = grp.layers[baseline_idx]
            # Find a baseline vertex S = [a_b, h_b) of length < 2p (guaranteed by record with child r < p!)
            # Choose the shortest actual vertex on base_lyr!
            blen, ba, bh = base_lyr.min_vertex_window()
            assert blen < 2 * p
            for idx in range(baseline_idx):
                lyr = grp.layers[idx]
                if lyr.rooted:
                    continue
                mlen, mx, me = lyr.min_vertex_window()
                if mlen <= p:
                    added_up_cost += emit_round_trip_eps(lyr.word(mx, me), added_edges)
                    stats["below_baseline_eps"] += 1
                else:
                    e_low = min(lyr.l(ba), bh)
                    assert p < e_low - ba <= bh - ba < 2 * p
                    added_up_cost += emit_ordered_walk(
                        prim, [(ba, bh), (ba + p, e_low + p), (ba + p, bh + p)], added_edges
                    )
                    stats["below_baseline_attach"] += 1
                lyr.rooted = True

        upper_layers = grp.layers[baseline_idx + 1 :]
        n = len(upper_layers)
        if n == 0:
            continue

        # 5.2 Easy connections for upper layers
        top_lyr = upper_layers[-1]
        H = top_lyr.f(t)
        if H - t <= n * p:
            added_up_cost += emit_round_trip_eps(top_lyr.word(t, H), added_edges)
            for lyr in upper_layers:
                lyr.rooted = True
            stats["easy_upper_eps"] += 1
            continue

        if baseline_idx >= 0:
            base_lyr = grp.layers[baseline_idx]
            E = base_lyr.l(t)
            if E >= H - n * p:
                added_up_cost += emit_band_join(prim, t, H, E, n * p, added_edges)
                for lyr in upper_layers:
                    lyr.rooted = True
                stats["easy_upper_band"] += 1
                continue

        # 5.3 Threshold search (Lemma 5.1) -> force covering record R on another aligned text
        k = 1
        while True:
            thresh = H - k * p
            qual = sum(1 for lyr in grp.layers if lyr.l(t) >= thresh)
            if qual > k:
                k += 1
            else:
                break
        assert 1 <= k <= n
        K = k * p
        coll_layers = upper_layers[n - k :]
        assert coll_layers[0].l(t) >= H - (k - 1) * p

        rec = find_covering_record(grp, t, H - K, all_layers)
        a_c, b_c = rec.a_child, rec.b_child

        # 5.4 Distribute remaining budgets
        rL = coll_layers[0].l(a_c)
        if rL + K >= b_c:
            # Collective block of top k layers
            bid = len(blocks)
            blk = OutgoingBlock(bid, grp, list(coll_layers), True, rec)
            for lyr in coll_layers:
                lyr.block_id = bid
            blocks.append(blk)
            rem_upper = upper_layers[: n - k]
            stats["collective_blocks"] += 1
        else:
            rem_upper = upper_layers

        req_layers_for_host: List[Layer] = []
        req_ends_for_host: List[int] = []
        for lyr in rem_upper:
            mlen, mx, me = lyr.min_vertex_window()
            if mlen <= p:
                added_up_cost += emit_round_trip_eps(lyr.word(mx, me), added_edges)
                lyr.rooted = True
                stats["ind_root_eps"] += 1
            elif lyr.l(a_c) + p >= b_c:
                # Individual block (5.9)
                f_ap = lyr.f(a_c + p)
                l_ap = lyr.l(a_c + p)
                e_prime = max(b_c, f_ap)
                assert b_c <= e_prime <= b_c + p and f_ap <= e_prime <= l_ap
                bid = len(blocks)
                blk = OutgoingBlock(bid, grp, [lyr], False, rec, ind_e_prime=e_prime)
                lyr.block_id = bid
                blocks.append(blk)
                stats["individual_blocks"] += 1
            else:
                # Request to host layer D at record R (guaranteed q > p!)
                e_req = lyr.f(a_c)
                assert a_c + p < e_req <= lyr.l(a_c) < b_c - p
                assert rec.host_layer.p > p
                req_layers_for_host.append(lyr)
                req_ends_for_host.append(e_req)

        if req_layers_for_host:
            pending_requests[rec.host_layer.layer_id].append(
                HostRequestBundle(grp.group_id, prim, p, rec, req_layers_for_host, req_ends_for_host)
            )
            stats["requests_sent"] += 1

    # Section 6: Resolve functional graph of planned outgoing blocks
    # Map each block -> target block_id (or -1 if target layer is already rooted)
    num_b = len(blocks)
    target_of = [-1] * num_b
    for b in blocks:
        hl = b.record.host_layer
        if hl.rooted:
            target_of[b.block_id] = -1
        else:
            assert hl.block_id >= 0
            target_of[b.block_id] = hl.block_id

    # Classify components via 3-color DFS: find all directed cycles and topological tree order
    state = [0] * num_b  # 0=unvisited, 1=visiting, 2=done
    executed = [False] * num_b

    def execute_standard_link(b: OutgoingBlock) -> int:
        if b.is_collective:
            return emit_collective_link(b.layers, b.record.a_child, b.record.b_child, added_edges)
        a_c, b_c = b.record.a_child, b.record.b_child
        p = b.group.p
        return emit_ordered_walk(
            b.group.prim,
            [(a_c, b_c), (a_c + p, b.ind_e_prime), (a_c + p, b_c + p)],
            added_edges,
        )

    def execute_internal_join(b: OutgoingBlock) -> int:
        if len(b.layers) <= 1:
            return 0
        p = b.group.p
        t = 0
        H = b.layers[-1].f(t)
        E = b.layers[0].l(t)
        return emit_band_join(b.group.prim, t, H, E, (len(b.layers) - 1) * p, added_edges)

    for start in range(num_b):
        if state[start] != 0:
            continue
        path: List[int] = []
        pos_in_path: Dict[int, int] = {}
        cur = start
        while cur != -1 and state[cur] == 0:
            state[cur] = 1
            pos_in_path[cur] = len(path)
            path.append(cur)
            cur = target_of[cur]
        if cur != -1 and state[cur] == 1:
            # Found a directed cycle!
            cyc = path[pos_in_path[cur] :]
            if len(cyc) == 1:
                # 1-block cycle: |R| < p -> internal join + round trip R <-> ""
                blk = blocks[cyc[0]]
                added_up_cost += execute_internal_join(blk)
                r_word = word_from_text(blk.group.prim, blk.record.a_child, blk.record.b_child)
                assert len(r_word) < blk.group.p
                added_up_cost += emit_round_trip_eps(r_word, added_edges)
                executed[cyc[0]] = True
                stats["cycles_len1_opened"] += 1
            else:
                # Cycle of length >= 2: choose block with lex-greatest distinguished rotation (Lemma 6.2)
                best_idx = 0
                for ci in range(1, len(cyc)):
                    if compare_periodic_inf(blocks[cyc[ci]].group.prim, blocks[cyc[best_idx]].group.prim) > 0:
                        best_idx = ci
                src_id = cyc[best_idx]
                tgt_id = target_of[src_id]
                src_blk = blocks[src_id]
                tgt_blk = blocks[tgt_id]
                q_tgt = tgt_blk.group.p

                # Realize src_blk's link with short contact of length <= q_tgt
                if src_blk.is_collective:
                    c_cost, short_contact = emit_collective_short_contact_link(
                        src_blk.layers, 0, src_blk.record.a_child, src_blk.record.b_child, q_tgt, added_edges
                    )
                    added_up_cost += c_cost
                else:
                    added_up_cost += execute_standard_link(src_blk)
                    a_c, b_c, p_s = src_blk.record.a_child, src_blk.record.b_child, src_blk.group.p
                    if a_c + p_s <= b_c:
                        short_contact = word_from_text(src_blk.group.prim, a_c + p_s, b_c)
                    else:
                        short_contact = ""
                    assert len(short_contact) <= q_tgt
                executed[src_id] = True

                # Omit tgt_blk's outgoing link, replace by internal join + root short_contact!
                added_up_cost += execute_internal_join(tgt_blk)
                added_up_cost += emit_round_trip_eps(short_contact, added_edges)
                executed[tgt_id] = True

                # Execute all other links on the cycle
                for bid in cyc:
                    if not executed[bid]:
                        added_up_cost += execute_standard_link(blocks[bid])
                        executed[bid] = True
                stats["cycles_len2plus_opened"] += 1
        for bid in path:
            state[bid] = 2

    # Execute all remaining tree links into rooted pieces
    for b in blocks:
        if not executed[b.block_id]:
            added_up_cost += execute_standard_link(b)
            executed[b.block_id] = True
            stats["tree_links_executed"] += 1

    assert added_up_cost <= W, f"Budget exceeded: added_up_cost={added_up_cost} > W={W}"

    # Section 7: Combine base graph + added closed walks and extract Hierholzer Euler tour from ""
    full_adj: Dict[str, List[Tuple[str, str]]] = defaultdict(list)
    in_deg: Dict[str, int] = defaultdict(int)
    out_deg: Dict[str, int] = defaultdict(int)
    total_up = 0

    for s, cnt in sorted(u_mult.items()):
        pref = s[:-1]
        for _ in range(cnt):
            full_adj[pref].append(("U", s))
            out_deg[pref] += 1
            in_deg[s] += 1
            total_up += 1
    for s, cnt in sorted(d_mult.items()):
        suf = s[1:]
        for _ in range(cnt):
            full_adj[s].append(("D", suf))
            out_deg[s] += 1
            in_deg[suf] += 1
    for u_v, kind, v_v in added_edges:
        full_adj[u_v].append((kind, v_v))
        out_deg[u_v] += 1
        in_deg[v_v] += 1
        if kind == "U":
            total_up += 1

    # Verify exact Eulerian balance at every vertex!
    for v in set(in_deg.keys()) | set(out_deg.keys()):
        assert in_deg[v] == out_deg[v], f"Unbalanced vertex {v!r}: in={in_deg[v]} != out={out_deg[v]}"
    assert total_up == W + added_up_cost <= 2 * W

    # Hierholzer Euler tour starting from ""
    stack_v = [""]
    stack_e: List[Optional[Tuple[str, str]]] = [None]
    tour_steps: List[Tuple[str, str]] = []
    while stack_v:
        cur = stack_v[-1]
        if full_adj[cur]:
            kind, nxt = full_adj[cur].pop()
            stack_v.append(nxt)
            stack_e.append((kind, nxt))
        else:
            stack_v.pop()
            et = stack_e.pop()
            if et is not None:
                tour_steps.append(et)
    tour_steps.reverse()

    # Check ALL edges were traversed (connectivity!)
    leftover = sum(len(lst) for lst in full_adj.values())
    assert leftover == 0, f"Final graph disconnected! leftover edges = {leftover}"

    # Spell output string from UP edges
    out_chars = [nxt[-1] for kind, nxt in tour_steps if kind == "U"]
    T = "".join(out_chars)

    # Final self-certification!
    assert len(T) == total_up <= 2 * W
    for s in req:
        assert s in T, f"Missing required substring {s!r} in output!"

    return SCSResult(
        superstring=T,
        length=len(T),
        lower_bound_W=W,
        ratio_vs_W=len(T) / float(W),
        num_required=len(req),
        num_substrings_V=num_V,
        num_layers=len(all_layers),
        num_groups=len(groups),
        added_up_cost=added_up_cost,
        branch_stats=dict(stats),
    )


# ============================================================================
# Baselines & Exact Held-Karp Oracle
# ============================================================================

def max_overlap(a: str, b: str) -> int:
    """Maximum length k < min(|a|, |b|) (or <= when equal) with a[-k:] == b[:k]."""
    lim = min(len(a), len(b))
    for k in range(lim, 0, -1):
        if a.endswith(b[:k]):
            return k
    return 0


def greedy_scs(strings: Sequence[str]) -> str:
    """Classical Tarhio-Ukkonen / BJLTY Maximum-Overlap Greedy algorithm (incremental O(n^2 * L) overlap table)."""
    pool = preprocess_strings(strings)
    if not pool:
        return ""
    n = len(pool)
    if n == 1:
        return pool[0]

    # Maintain exact pairwise overlap matrix (row i -> col j) and per-row best (ov, -j)
    # Tie-breaking matches lexicographically smallest (i, j) with maximum overlap.
    ov: List[List[int]] = [
        [0 if i == j else max_overlap(pool[i], pool[j]) for j in range(n)]
        for i in range(n)
    ]
    while len(pool) > 1:
        m = len(pool)
        best_ov = -1
        best_i = 0
        best_j = 1
        for i in range(m):
            row = ov[i]
            # Fast inner max scan preserving smallest j on ties
            r_best = -1
            r_j = -1
            for j in range(m):
                if i == j:
                    continue
                val = row[j]
                if val > r_best:
                    r_best = val
                    r_j = j
            if r_best > best_ov:
                best_ov = r_best
                best_i = i
                best_j = r_j

        merged = pool[best_i] + pool[best_j][best_ov:]
        hi, lo = (best_i, best_j) if best_i > best_j else (best_j, best_i)
        pool.pop(hi)
        pool.pop(lo)
        ov.pop(hi)
        ov.pop(lo)
        for row in ov:
            row.pop(hi)
            row.pop(lo)

        # Drop any string absorbed into merged (defensive; never triggers on substring-free pools)
        keep_idx = [k for k, s in enumerate(pool) if s not in merged]
        if len(keep_idx) != len(pool):
            pool = [pool[k] for k in keep_idx]
            ov = [[ov[r][c] for c in keep_idx] for r in keep_idx]

        # Append merged and compute only its new row and column (O(n * L))
        m_new = len(pool)
        new_row = [max_overlap(merged, pool[j]) for j in range(m_new)] + [0]
        for i in range(m_new):
            ov[i].append(max_overlap(pool[i], merged))
        ov.append(new_row)
        pool.append(merged)
    return pool[0]


def exact_scs_held_karp(strings: Sequence[str]) -> Tuple[int, str]:
    """Exact optimal SCS via O(n^2 * 2^n) Held-Karp DP (C11 for n <= 20, Python fallback)."""
    req = preprocess_strings(strings)
    n = len(req)
    if n == 0:
        return 0, ""
    if n == 1:
        return len(req[0]), req[0]
    ov = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                ov[i][j] = max_overlap(req[i], req[j])
    if _C11_LIB is not None and n <= 20:
        lens_c = (ctypes.c_int32 * n)(*(len(s) for s in req))
        ov_flat = (ctypes.c_int32 * (n * n))(*(ov[i][j] for i in range(n) for j in range(n)))
        opt_c = ctypes.c_int32(0)
        ord_c = (ctypes.c_int32 * n)()
        if _C11_LIB.scs2_held_karp(ctypes.c_uint32(n), lens_c, ov_flat, ctypes.byref(opt_c), ord_c) == 0:
            order = [int(ord_c[i]) for i in range(n)]
            out = req[order[0]]
            for k in range(1, n):
                out += req[order[k]][ov[order[k - 1]][order[k]] :]
            assert len(out) == int(opt_c.value)
            return int(opt_c.value), out
    full = (1 << n) - 1
    INF = 10**9
    dp = [[INF] * n for _ in range(1 << n)]
    parent = [[-1] * n for _ in range(1 << n)]
    for i in range(n):
        dp[1 << i][i] = len(req[i])
    for mask in range(1, 1 << n):
        for last in range(n):
            cur = dp[mask][last]
            if cur >= INF:
                continue
            rem = full ^ mask
            while rem:
                bit = rem & -rem
                nxt = bit.bit_length() - 1
                rem ^= bit
                cand = cur + len(req[nxt]) - ov[last][nxt]
                nmask = mask | bit
                if cand < dp[nmask][nxt]:
                    dp[nmask][nxt] = cand
                    parent[nmask][nxt] = last
    best_last = min(range(n), key=lambda i: dp[full][i])
    best_len = dp[full][best_last]
    # Reconstruct exact optimal string
    order: List[int] = []
    mask = full
    cur_i = best_last
    while cur_i != -1:
        order.append(cur_i)
        prev = parent[mask][cur_i]
        mask ^= (1 << cur_i)
        cur_i = prev
    order.reverse()
    out = req[order[0]]
    for k in range(1, len(order)):
        i, j = order[k - 1], order[k]
        out += req[j][ov[i][j]:]
    assert len(out) == best_len
    return best_len, out
