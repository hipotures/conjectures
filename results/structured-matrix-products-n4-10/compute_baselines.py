#!/usr/bin/env python3
"""Literature-only block/peeling rank baselines for the 19 ISSAC '26 structured
matrix multiplication formats, and comparison against a catalog snapshot.

Model: exact bilinear (non-commutative) rank upper bounds in characteristic 0,
computed separately over Q and over Z. Every bound is a sum of ranks of
explicitly identified sub-tensors, so each value is a valid upper bound
whenever the cited component ranks are.

Inputs (in data/):
  issac26_baseline.json             published structured ranks, n = 2..5
  baselines/general_mm_ranks.json   best known R(<a,b,c>), 2 <= a <= b <= c <= 10
                                    (Lille fmm_sota.json = Q, Perminov ranks.md = Z / Z_T)

Constructions (for every format f and size n = 1..10):
  * published ISSAC '26 value (n <= 5);
  * naive bound: number of non-zero tensor fibres (min over the three mode pairs);
  * relaxation to general multiplication: R(<n,n,n>);
  * exact isomorphisms uu ~ ut and ug ~ gt (signed mode permutations, any ring);
  * every 2x2 block split n = a + b (1 <= a <= n-1; a = n-1 or 1 is peeling):
    the product is split into block products A_ij * B'_jk -> C_ik; every block
    product is typed (general rectangular, structured x general, structured pair
    = an ISSAC format at a smaller size, triangular-output pieces) and bounded by
    the recursive baseline of its type; groups of block products may instead be
    merged into one larger product (common left/right block concatenation,
    complete grids relaxed to general <p,q,r>, triu(X Y^T) grids) or into a
    shared naive product set (identical parameter pairs counted once).  The best
    partition of the block products into groups is found exhaustively.

Rectangular sub-families: XG(x, m, r) = (m x m structured x) * (general m x r),
with x in {u, s, w, k}; triu(X Z^T) for X, Z general m x q is isomorphic to
XG(u, m, q) (swap of modes A and C, the rectangular form of ug ~ gt).
Matrix-vector bases: XG(u|s|w, m, 1) = T_m (exact constructions, integer),
XG(k, m, 1) <= (m-1)(m+2)/2 over Z[1/2] (explicit construction, the count of
Fawzi et al. 2022) and <= min(m(m-1), T_m) over Z.  All matrix-vector
constructions and all block decompositions are machine-checked by `--self-test`.

Usage (from this folder; all default paths are relative to it):
  python3 compute_baselines.py --self-test
      exact self-tests, then recompute every baseline and compare it with
      data/baselines/structured_baselines.json (exit status 0 on agreement)
  python3 compute_baselines.py baselines --self-test --out <file.json>
  python3 compute_baselines.py compare --manifest data/manifest.json --out-dir <dir>
  python3 compute_baselines.py import-general --lille <fmm_sota.json> \\
      --perminov <ranks.md> --lille-rev <sha> --perminov-rev <sha> --out <file.json>
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE))
import verify as V  # noqa: E402

INF = 10 ** 9
RINGS = ("Q", "Z")
NMAX = 10

FORMATS: Tuple[str, ...] = (
    "uu", "ut", "st", "kt", "wt",
    "ul", "us", "uw", "uk",
    "ug", "gt", "sg", "wg", "kg",
    "ss", "sw", "ww", "sk", "kk",
)

# fmt -> (kind of A, kind of B, triangular output, output uses B^T)
FORMAT_SPEC: Dict[str, Tuple[str, str, bool, bool]] = {
    "uu": ("u", "u", True, False),
    "ut": ("u", "u", True, True),
    "st": ("s", "s", True, True),
    "kt": ("k", "k", True, True),
    "wt": ("w", "w", True, True),
    "gt": ("g", "g", True, True),
}
for _f in ("ul", "us", "uw", "uk", "ug", "sg", "wg", "kg", "ss", "sw", "ww", "sk", "kk"):
    FORMAT_SPEC[_f] = (_f[0], _f[1], False, False)

KIND_T = {"u": "l", "l": "u", "s": "s", "k": "k", "w": "w", "g": "g"}
TWINS = {"uu": "ut", "ut": "uu", "ug": "gt", "gt": "ug"}
XG_FMT = {"u": "ug", "s": "sg", "w": "wg", "k": "kg"}


def tri(m: int) -> int:
    return m * (m + 1) // 2


def norm_xkind(x: str) -> str:
    """J-conjugation (index reversal) maps lower to upper triangular."""
    return "u" if x == "l" else x


def pair_fmt(x: str, y: str) -> Optional[str]:
    """ISSAC format equivalent to the full-output product X*Y of square structured kinds.

    Uses transposition ((XY)^T = Y^T X^T, swaps the input modes) and conjugation
    by the index-reversal permutation J (u <-> l, s/k/w/g preserved); both are
    signed permutations of the three modes, so ranks agree over every ring.
    """
    tri_k = {"u", "l"}
    if x in tri_k and y in tri_k:
        return "uu" if x == y else "ul"
    if x in tri_k:
        return "u" + y
    if y in tri_k:
        return "u" + x
    order = {"s": 0, "w": 1, "k": 2}
    a, b = sorted((x, y), key=lambda c: order[c])
    f = a + b
    return f if f in FORMAT_SPEC else None


def tri_fmt(x: str, y: str) -> Optional[str]:
    """ISSAC format equal to triu(X * Y') for square structured kinds."""
    return {("u", "u"): "uu", ("u", "l"): "ut", ("s", "s"): "st",
            ("k", "k"): "kt", ("w", "w"): "wt"}.get((x, y))


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def import_general(args: argparse.Namespace) -> int:
    lille = json.loads(Path(args.lille).read_text(encoding="utf-8"))
    lq = {tuple(e["format"]): int(e["rank"]) for e in lille["entries"]}
    perm: Dict[Tuple[int, int, int], Tuple[Optional[int], ...]] = {}
    for line in Path(args.perminov).read_text(encoding="utf-8").splitlines():
        m = re.match(r"\|\s*`(\d+)x(\d+)x(\d+)`\s*\|\s*([\d-]+)\s*\|\s*([\d-]+)\s*\|\s*([\d-]+)\s*\|", line)
        if m:
            key = tuple(sorted(int(t) for t in m.groups()[:3]))
            perm[key] = tuple(None if t == "-" else int(t) for t in m.groups()[3:])
    rows = []
    for a in range(2, NMAX + 1):
        for b in range(a, NMAX + 1):
            for c in range(b, NMAX + 1):
                key = (a, b, c)
                zt, z, q = perm.get(key, (None, None, None))
                lq_v = lq.get(key)
                cand_q = [v for v in (lq_v, q, z) if v is not None]
                cand_z = [v for v in (z, zt) if v is not None]
                rows.append({
                    "format": [a, b, c],
                    "rank_Q": min(cand_q) if cand_q else None,
                    "rank_Z": min(cand_z) if cand_z else None,
                    "rank_ZT": zt,
                    "lille_char0": lq_v,
                    "perminov_Q": q,
                })
    out = {
        "description": "Best known ranks of general matrix multiplication <a,b,c>, 2 <= a <= b <= c <= 10, "
                       "rank_Q = min(Lille char-0, Perminov Q), rank_Z = Perminov integer rank (min of Z, Z_T).",
        "sources": {
            "lille": {"repo": "https://github.com/sedoglavic/fmm_digest", "path": "fmm_sota.json",
                      "commit": args.lille_rev, "sha256": sha256_file(Path(args.lille)),
                      "createdAt": lille.get("createdAt"), "site": "https://fmm.univ-lille.fr/"},
            "perminov": {"repo": "https://github.com/dronperminov/FastMatrixMultiplication", "path": "docs/ranks.md",
                         "commit": args.perminov_rev, "sha256": sha256_file(Path(args.perminov))},
        },
        "entries": rows,
    }
    Path(args.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(f"wrote {len(rows)} formats to {args.out}")
    return 0


class Tables:
    def __init__(self, general_path: Path, issac_path: Path, ours: Optional[Dict[Tuple[str, int], Dict[str, int]]] = None):
        g = json.loads(general_path.read_text(encoding="utf-8"))
        self.general_meta = g["sources"]
        self.mm: Dict[str, Dict[Tuple[int, int, int], int]] = {"Q": {}, "Z": {}}
        for e in g["entries"]:
            key = tuple(e["format"])
            self.mm["Q"][key] = e["rank_Q"]
            self.mm["Z"][key] = e["rank_Z"]
        iss = json.loads(issac_path.read_text(encoding="utf-8"))
        self.issac_meta = {k: iss[k] for k in ("source_repo", "source_path", "commit", "citation")}
        self.issac: Dict[str, Dict[Tuple[str, int], int]] = {"Q": {}, "Z": {}}
        for e in iss["entries"].values():
            key = (e["fmt"], int(e["n"]))
            cands = [v for v in (e["z_rank"], e["q_rank"]) if v is not None]
            if cands:
                self.issac["Q"][key] = min(cands)
            if e["z_rank"] is not None:
                self.issac["Z"][key] = e["z_rank"]
        self.ours = ours or {}


# ---------------------------------------------------------------------------
# Tensors (for naive bounds and self-tests)
# ---------------------------------------------------------------------------

_TENSOR_CACHE: Dict[Tuple[str, int], Dict[Tuple[int, int, int], int]] = {}


def tensor(fmt: str, n: int) -> Dict[Tuple[int, int, int], int]:
    key = (fmt, n)
    if key not in _TENSOR_CACHE:
        _TENSOR_CACHE[key] = V.build_tensor(fmt, n)
    return _TENSOR_CACHE[key]


def fibre_bound(t: Dict[Tuple[int, int, int], int]) -> int:
    if not t:
        return 0
    return min(len({(k[0], k[1]) for k in t}), len({(k[0], k[2]) for k in t}), len({(k[1], k[2]) for k in t}))


def xg_tensor(x: str, m: int, r: int) -> Dict[Tuple[int, int, int], int]:
    """(m x m structured x) * (general m x r): modes (x params, G entries k*r+j, C entries i*r+j)."""
    t: Dict[Tuple[int, int, int], int] = {}
    for i in range(m):
        for k in range(m):
            pa = V.pol(x, m, i, k)
            if pa is None:
                continue
            for j in range(r):
                key = (pa[0], k * r + j, i * r + j)
                t[key] = t.get(key, 0) + pa[1]
    return {k: v for k, v in t.items() if v}


# ---------------------------------------------------------------------------
# Matrix-vector constructions (explicit, checked by --self-test)
# ---------------------------------------------------------------------------

def matvec_scheme(x: str, m: int, ring: str) -> List[Tuple[Dict[int, Fraction], Dict[int, Fraction], Dict[int, Fraction]]]:
    """Explicit scheme for y = X v (X structured m x m). Terms are sparse (u, v, w) dicts."""
    terms = []
    one = Fraction(1)

    def P(i: int, j: int) -> Tuple[int, int]:
        res = V.pol(x, m, i, j)
        assert res is not None
        return res

    if x == "u":
        for i in range(m):
            for j in range(i, m):
                terms.append(({P(i, j)[0]: one}, {j: one}, {i: one}))
        return terms
    if x in ("s", "w") or (x == "k" and (ring == "Z" or m <= 2)):
        if x == "k" and m <= 2:
            # naive m(m-1)
            for i in range(m):
                for j in range(m):
                    if i != j:
                        pi, sg = P(i, j)
                        terms.append(({pi: Fraction(sg)}, {j: one}, {i: one}))
            return terms
        # z_ij = x_ij (v_i + v_j) for i < j, plus one correction product per row.
        corr: Dict[int, Dict[int, Fraction]] = {i: {} for i in range(m)}
        for i in range(m):
            for j in range(i + 1, m):
                pij, sij = P(i, j)  # entry (i,j) = sij * param ; entry (j,i) = sji * param
                _, sji = P(j, i)
                # y_i needs sij*p*v_j, y_j needs sji*p*v_i.  z = p (v_i + v_j).
                terms.append(({pij: one}, {i: one, j: one}, {i: Fraction(sij), j: Fraction(sji)}))
                # remove the spurious sij*p*v_i from y_i and sji*p*v_j from y_j
                corr[i][pij] = corr[i].get(pij, Fraction(0)) - sij
                corr[j][pij] = corr[j].get(pij, Fraction(0)) - sji
        for i in range(m):
            lin = dict(corr[i])
            diag = V.pol(x, m, i, i)
            if diag is not None:
                lin[diag[0]] = lin.get(diag[0], Fraction(0)) + diag[1]
            lin = {k: v for k, v in lin.items() if v}
            if lin:
                terms.append((lin, {i: one}, {i: one}))
        return terms
    if x == "k":
        # Z[1/2] construction with (m-1)(m+2)/2 products.
        last = m - 1
        corr: Dict[int, Dict[int, Fraction]] = {i: {} for i in range(last)}
        for i in range(last):
            for j in range(i + 1, last):
                pij, sij = P(i, j)
                _, sji = P(j, i)
                terms.append(({pij: one}, {i: one, j: one}, {i: Fraction(sij), j: Fraction(sji)}))
                corr[i][pij] = corr[i].get(pij, Fraction(0)) - sij
                corr[j][pij] = corr[j].get(pij, Fraction(0)) - sji
        half = Fraction(1, 2)
        for i in range(last):
            pim, sim = P(i, last)   # entry (i,last)
            _, smi = P(last, i)     # entry (last,i) = -entry(i,last)
            c = {k: v for k, v in corr[i].items() if v}
            # y_i += c(v_i) + sim*p*v_last ; y_last += smi*p*v_i ; sum_i c_i = 0 (skew).
            # P = (c + sim p)(v_i + v_last), Q = (c - sim p)(v_i - v_last)
            lin_p = dict(c)
            lin_p[pim] = lin_p.get(pim, Fraction(0)) + sim
            lin_q = dict(c)
            lin_q[pim] = lin_q.get(pim, Fraction(0)) - sim
            # y_i = (P + Q)/2 ; y_last gets (P - Q)/2 * (-1) ... coefficients fitted below
            # (P+Q)/2 = c v_i + sim p v_last ; (P-Q)/2 = c v_last + sim p v_i
            # y_last needs smi p v_i = -sim p v_i  -> -(P-Q)/2, which also adds -c v_last (sums to 0 over i)
            terms.append((lin_p, {i: one, last: one}, {i: half, last: -half}))
            terms.append((lin_q, {i: one, last: -one}, {i: half, last: half}))
        return terms
    raise ValueError(x)


def check_matvec(x: str, m: int, ring: str) -> int:
    terms = matvec_scheme(x, m, ring)
    want = {k: Fraction(v) for k, v in xg_tensor(x, m, 1).items()}
    got: Dict[Tuple[int, int, int], Fraction] = {}
    for u, v, w in terms:
        for a, ca in u.items():
            for b, cb in v.items():
                for c, cc in w.items():
                    got[(a, b, c)] = got.get((a, b, c), Fraction(0)) + ca * cb * cc
    got = {k: val for k, val in got.items() if val}
    if got != want:
        raise AssertionError(f"matvec construction failed for {x}, m={m}, ring={ring}")
    if ring == "Z":
        for u, v, w in terms:
            for vec in (u, v, w):
                if any(c.denominator != 1 for c in vec.values()):
                    raise AssertionError(f"non-integer matvec construction for {x}, m={m}")
    return len(terms)


def matvec_rank(x: str, m: int, ring: str) -> int:
    x = norm_xkind(x)
    if m == 1:
        return 0 if x == "k" else 1
    if x == "k":
        if ring == "Q":
            return (m - 1) * (m + 2) // 2
        return min(m * (m - 1), tri(m))
    return tri(m)


# ---------------------------------------------------------------------------
# Block decomposition
# ---------------------------------------------------------------------------

def kind_blocks(kind: str, a: int, b: int) -> Dict[Tuple[int, int], Tuple[str, str]]:
    """Blocks of an n x n matrix of a given kind for the split n = a + b.

    Returns {(i, j): (block kind, parameter group)}; absent keys are zero blocks.
    Off-diagonal blocks of s/k/w matrices share one parameter group (P and +-P^T).
    """
    size = {1: a, 2: b}
    out: Dict[Tuple[int, int], Tuple[str, str]] = {}

    def diag(i: int) -> None:
        if kind == "g":
            out[(i, i)] = ("g", f"{i}{i}")
            return
        if size[i] == 1:
            if kind == "k":
                return
            out[(i, i)] = ("g", f"D{i}")
            return
        out[(i, i)] = (kind, f"D{i}")

    diag(1)
    diag(2)
    if kind == "g":
        out[(1, 2)] = ("g", "12")
        out[(2, 1)] = ("g", "21")
    elif kind == "u":
        out[(1, 2)] = ("g", "P")
    elif kind == "l":
        out[(2, 1)] = ("g", "P")
    else:
        out[(1, 2)] = ("g", "P")
        out[(2, 1)] = ("g", "P")
    return out


class Item:
    __slots__ = ("i", "j", "k", "ka", "ga", "kb", "gb", "triu", "p", "q", "r")

    def __init__(self, i, j, k, ka, ga, kb, gb, triu, p, q, r):
        self.i, self.j, self.k = i, j, k
        self.ka, self.ga, self.kb, self.gb = ka, ga, kb, gb
        self.triu = triu
        self.p, self.q, self.r = p, q, r

    def label(self) -> str:
        t = "triu" if self.triu else "full"
        return f"A{self.i}{self.j}[{self.ka}]*B'{self.j}{self.k}[{self.kb}]->C{self.i}{self.k}({t})"


def block_items(fmt: str, a: int, b: int) -> List[Item]:
    ka, kb, triu, transp = FORMAT_SPEC[fmt]
    size = {1: a, 2: b}
    A = kind_blocks(ka, a, b)
    Bb = kind_blocks(kb, a, b)
    if transp:
        Bp = {(j, k): (KIND_T[kind], grp) for (k, j), (kind, grp) in Bb.items()}
    else:
        Bp = dict(Bb)
    outs = [(1, 1), (1, 2), (2, 2)] if triu else [(1, 1), (1, 2), (2, 1), (2, 2)]
    items: List[Item] = []
    for (i, k) in outs:
        for j in (1, 2):
            if (i, j) in A and (j, k) in Bp:
                ak, ag = A[(i, j)]
                bk, bg = Bp[(j, k)]
                items.append(Item(i, j, k, ak, "A:" + ag, bk, "B:" + bg, triu and i == k, size[i], size[j], size[k]))
    return items


def item_pairs(fmt: str, n: int, a: int, it: Item) -> frozenset:
    """Naive (A-parameter, B-parameter) product pairs used by this block product."""
    ka, kb, _, transp = FORMAT_SPEC[fmt]
    off = {1: 0, 2: a}
    pairs = set()
    for x in range(it.p):
        for z in range(it.r):
            if it.triu and x > z:
                continue
            for y in range(it.q):
                R, Cc, K = off[it.i] + x, off[it.j] + y, off[it.k] + z
                pa = V.pol(ka, n, R, Cc)
                if pa is None:
                    continue
                pb = V.pol(kb, n, K, Cc) if transp else V.pol(kb, n, Cc, K)
                if pb is None:
                    continue
                pairs.add((pa[0], pb[0]))
    return frozenset(pairs)


def item_tensor(fmt: str, n: int, a: int, it: Item) -> Dict[Tuple[int, int, int], int]:
    """Contribution of one block product to the parent tensor (parent coordinates)."""
    ka, kb, triu, transp = FORMAT_SPEC[fmt]
    off = {1: 0, 2: a}
    t: Dict[Tuple[int, int, int], int] = {}
    for x in range(it.p):
        for z in range(it.r):
            if it.triu and x > z:
                continue
            I, K = off[it.i] + x, off[it.k] + z
            if triu:
                out = V.sym_idx(n, I, K)
            else:
                out = I * n + K
            for y in range(it.q):
                Cc = off[it.j] + y
                pa = V.pol(ka, n, I, Cc)
                if pa is None:
                    continue
                pb = V.pol(kb, n, K, Cc) if transp else V.pol(kb, n, Cc, K)
                if pb is None:
                    continue
                key = (pa[0], pb[0], out)
                t[key] = t.get(key, 0) + pa[1] * pb[1]
    return {k: v for k, v in t.items() if v}


def atomic_tensor(it: Item) -> Dict[Tuple[int, int, int], int]:
    """Canonical tensor of the type assigned to a block product (for self-tests)."""
    p, q, r = it.p, it.q, it.r
    if it.triu:
        if it.ka == "g" and it.kb == "g":
            t = xg_tensor("u", p, q)
            return {(c, bb, aa): v for (aa, bb, c), v in t.items()}
        return tensor(tri_fmt(it.ka, it.kb), p)
    if it.ka == "g" and it.kb == "g":
        return {(i * q + j, j * r + k, i * r + k): 1 for i in range(p) for j in range(q) for k in range(r)}
    if it.kb == "g":
        return xg_tensor(norm_xkind(it.ka), p, r)
    if it.ka == "g":
        t = xg_tensor(norm_xkind(KIND_T[it.kb]), q, p)
        return {(bb, aa, c): v for (aa, bb, c), v in t.items()}
    f = pair_fmt(it.ka, it.kb)
    t = tensor(f, p)
    if norm_xkind(it.ka) != f[0]:  # equivalence used a transposition: input modes swapped
        t = {(bb, aa, c): v for (aa, bb, c), v in t.items()}
    return t


def tensor_signature(t: Dict[Tuple[int, int, int], int]) -> Tuple[int, int, int, int, Tuple[int, ...]]:
    from collections import Counter
    vals = tuple(sorted(Counter(abs(v) for v in t.values()).items()))
    return (len(t), len({k[0] for k in t}), len({k[1] for k in t}), len({k[2] for k in t}), vals)


# ---------------------------------------------------------------------------
# Recursive baselines
# ---------------------------------------------------------------------------

class Engine:
    def __init__(self, tables: Tables, ring: str, use_ours: bool):
        self.t = tables
        self.ring = ring
        self.use_ours = use_ours
        self.sq: Dict[Tuple[str, int], int] = {}
        self.sq_how: Dict[Tuple[str, int], str] = {}
        self.xg_memo: Dict[Tuple[str, int, int], Tuple[int, str]] = {}
        self.done_n = 0

    # -- general rectangular
    def mm(self, p: int, q: int, r: int) -> int:
        if min(p, q, r) == 0:
            return 0
        if p == 1 or q == 1 or r == 1:
            return p * q * r
        key = tuple(sorted((p, q, r)))
        v = self.t.mm[self.ring].get(key)
        if v is None:
            raise KeyError(f"no general rank for {key}")
        return v

    # -- structured x general
    def xg(self, x: str, m: int, r: int) -> Tuple[int, str]:
        x = norm_xkind(x)
        assert m <= self.done_n, (x, m, r, self.done_n)
        key = (x, m, r)
        if key in self.xg_memo:
            return self.xg_memo[key]
        if r == 0:
            res = (0, "empty")
        elif m == 1:
            res = (0, "zero") if x == "k" else (r, f"scalar*row({r})")
        else:
            best = (self.mm(m, m, r), f"MM({m},{m},{r})")
            if r == 1:
                mv = matvec_rank(x, m, self.ring)
                if mv < best[0]:
                    best = (mv, f"matvec_{x}({m})")
            if r == m:
                v = self.sq[(XG_FMT[x], m)]
                if v < best[0]:
                    best = (v, f"{XG_FMT[x]}{m}")
            for r1 in range(1, r // 2 + 1):
                v = self.xg(x, m, r1)[0] + self.xg(x, m, r - r1)[0]
                if v < best[0]:
                    best = (v, f"cols {r1}+{r - r1}")
            for a in range(1, m):
                b = m - a
                if x == "u":
                    v = self.xg(x, a, r)[0] + self.mm(a, b, r) + self.xg(x, b, r)[0]
                else:
                    v = self.xg(x, a, r)[0] + self.mm(a, b, r) + self.mm(b, a, r) + self.xg(x, b, r)[0]
                if v < best[0]:
                    best = (v, f"rows {a}+{b}")
            res = best
        self.xg_memo[key] = res
        return res

    # -- one block product
    def atomic(self, it: Item) -> Tuple[int, str]:
        p, q, r = it.p, it.q, it.r
        if it.triu:
            if it.ka == "g" and it.kb == "g":
                v, _ = self.xg("u", p, q)
                return v, f"triuXZt({p},{q})={v}"
            f = tri_fmt(it.ka, it.kb)
            if f is None:
                v = self.mm(p, q, r)
                return v, f"MM({p},{q},{r})={v}"
            v = self.sq[(f, p)]
            return v, f"{f}{p}={v}"
        if it.ka == "g" and it.kb == "g":
            v = self.mm(p, q, r)
            return v, f"MM({p},{q},{r})={v}"
        if it.kb == "g":
            v, _ = self.xg(it.ka, p, r)
            return v, f"XG({norm_xkind(it.ka)},{p},{r})={v}"
        if it.ka == "g":
            v, _ = self.xg(KIND_T[it.kb], q, p)
            return v, f"XG({norm_xkind(KIND_T[it.kb])},{q},{p})^T={v}"
        f = pair_fmt(it.ka, it.kb)
        if f is None:
            v = self.mm(p, q, r)
            return v, f"MM({p},{q},{r})={v}"
        v = self.sq[(f, p)]
        return v, f"{f}{p}={v}"

    def group_cost(self, items: List[Item], all_items: List[Item], sizes: Dict[int, int],
                   pairs: List[frozenset], idx: List[int]) -> Tuple[int, str]:
        if len(items) == 1:
            best = self.atomic(items[0])
        else:
            best = (INF, "")
        # naive shared product set
        union = frozenset().union(*(pairs[t] for t in idx))
        if len(union) < best[0]:
            best = (len(union), f"naive-shared{len(items)}={len(union)}")
        I = {it.i for it in items}
        J = {it.j for it in items}
        K = {it.k for it in items}
        grid = [it for it in all_items if it.i in I and it.j in J and it.k in K]
        if len(grid) == len(items):
            P_, Q_, R_ = (sum(sizes[s] for s in I), sum(sizes[s] for s in J), sum(sizes[s] for s in K))
            if len(I) == 1 and I == K and items[0].triu:
                v, _ = self.xg("u", P_, Q_)
                if v < best[0]:
                    best = (v, f"grid-triuXZt({P_},{Q_})={v}")
            v = self.mm(P_, Q_, R_)
            if v < best[0]:
                best = (v, f"grid-MM({P_},{Q_},{R_})={v}")
        # common left block, general right blocks, concatenated columns
        if len(items) >= 2 and len({(it.i, it.j) for it in items}) == 1 and len(K) == len(items) \
                and all(it.kb == "g" for it in items):
            it0 = items[0]
            R_ = sum(sizes[s] for s in K)
            if it0.ka == "g":
                v, lab = self.mm(it0.p, it0.q, R_), f"rowcat-MM({it0.p},{it0.q},{R_})"
            else:
                v, lab = self.xg(it0.ka, it0.p, R_)[0], f"rowcat-XG({norm_xkind(it0.ka)},{it0.p},{R_})"
            if v < best[0]:
                best = (v, f"{lab}={v}")
        # common right block, general left blocks, stacked rows
        if len(items) >= 2 and len({(it.j, it.k) for it in items}) == 1 and len(I) == len(items) \
                and all(it.ka == "g" for it in items):
            it0 = items[0]
            P_ = sum(sizes[s] for s in I)
            if it0.kb == "g":
                v, lab = self.mm(P_, it0.q, it0.r), f"colcat-MM({P_},{it0.q},{it0.r})"
            else:
                v, lab = self.xg(KIND_T[it0.kb], it0.q, P_)[0], f"colcat-XG({norm_xkind(KIND_T[it0.kb])},{it0.q},{P_})^T"
            if v < best[0]:
                best = (v, f"{lab}={v}")
        return best

    def split_cost(self, fmt: str, n: int, a: int) -> Tuple[int, str]:
        b = n - a
        items = block_items(fmt, a, b)
        sizes = {1: a, 2: b}
        pairs = [item_pairs(fmt, n, a, it) for it in items]
        m = len(items)
        cost: List[Tuple[int, str]] = [(INF, "")] * (1 << m)
        for mask in range(1, 1 << m):
            idx = [t for t in range(m) if mask >> t & 1]
            cost[mask] = self.group_cost([items[t] for t in idx], items, sizes, pairs, idx)
        best: List[Tuple[int, List[str]]] = [(0, [])] + [(INF, [])] * ((1 << m) - 1)
        for mask in range(1, 1 << m):
            low = mask & -mask
            sub = mask
            bv: Tuple[int, List[str]] = (INF, [])
            while sub:
                if sub & low and cost[sub][0] < INF:
                    rest = best[mask ^ sub]
                    v = cost[sub][0] + rest[0]
                    if v < bv[0]:
                        bv = (v, rest[1] + [cost[sub][1]])
                sub = (sub - 1) & mask
            best[mask] = bv
        v, parts = best[(1 << m) - 1]
        return v, f"split {a}+{b}: " + " + ".join(sorted(parts))

    def compute(self) -> None:
        for n in range(1, NMAX + 1):
            for fmt in FORMATS:
                cands: List[Tuple[int, str]] = [(fibre_bound(tensor(fmt, n)), "naive-fibres")]
                if n >= 2:
                    cands.append((self.mm(n, n, n), f"MM({n},{n},{n})"))
                pub = self.t.issac[self.ring].get((fmt, n))
                if pub is not None:
                    cands.append((pub, "ISSAC'26"))
                if self.use_ours:
                    o = self.t.ours.get((fmt, n), {}).get(self.ring)
                    if o is not None:
                        cands.append((o, "ours"))
                for a in range(1, n):
                    cands.append(self.split_cost(fmt, n, a))
                v, how = min(cands, key=lambda c: (c[0], c[1]))
                self.sq[(fmt, n)] = v
                self.sq_how[(fmt, n)] = how
            for fmt, twin in TWINS.items():
                if self.sq[(twin, n)] < self.sq[(fmt, n)]:
                    self.sq[(fmt, n)] = self.sq[(twin, n)]
                    self.sq_how[(fmt, n)] = f"iso {twin}{n}"
            self.done_n = n


# ---------------------------------------------------------------------------
# Self-tests
# ---------------------------------------------------------------------------

def self_test() -> List[str]:
    log: List[str] = []
    for x in ("u", "s", "w", "k"):
        for m in range(1, NMAX + 1):
            for ring in RINGS:
                cnt = check_matvec(x, m, ring)
                if cnt != matvec_rank(x, m, ring) and not (x == "k" and m == 1):
                    raise AssertionError(f"matvec count {x} m={m} {ring}: {cnt} != {matvec_rank(x, m, ring)}")
    log.append("matvec constructions u/s/w (T_m, integer) and k (Z: min(m(m-1),T_m); Q: (m-1)(m+2)/2) exact for m = 1..10")
    checked = 0
    for fmt in FORMATS:
        for n in range(2, NMAX + 1):
            parent = tensor(fmt, n)
            for a in range(1, n):
                acc: Dict[Tuple[int, int, int], int] = {}
                for it in block_items(fmt, a, n - a):
                    ti = item_tensor(fmt, n, a, it)
                    if tensor_signature(ti) != tensor_signature(atomic_tensor(it)):
                        raise AssertionError(f"type mismatch {fmt}{n} split {a}: {it.label()}")
                    for kk, vv in ti.items():
                        if kk in acc:
                            raise AssertionError(f"overlapping block products {fmt}{n} split {a}")
                        acc[kk] = vv
                if acc != parent:
                    raise AssertionError(f"block products do not sum to the tensor: {fmt}{n} split {a}")
                checked += 1
    log.append(f"block decompositions: {checked} (format, n, split) cases sum exactly to the parent tensor; "
               "every block product matches its assigned type (nnz, mode supports, |coefficient| profile)")
    return log


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

def load_ours(manifest: Path) -> Dict[Tuple[str, int], Dict[str, Any]]:
    data = json.loads(manifest.read_text(encoding="utf-8"))
    ours: Dict[Tuple[str, int], Dict[str, Any]] = {}
    for e in data["entries"]:
        key = (e["fmt"], int(e["n"]))
        bo, bi, bz = e["best_overall"], e.get("best_int"), e.get("best_zt")
        ours[key] = {
            "Q": int(bo["rank"]), "Z": int(bi["rank"]) if bi else None,
            "overall_ring": bo["ring"], "overall_nnz": bo["nnz"],
            "int_ring": bi["ring"] if bi else None, "zt": int(bz["rank"]) if bz else None,
            "naive": e["naive"],
        }
    return ours


def run_engines(tables: Tables, use_ours: bool) -> Dict[str, Engine]:
    out = {}
    for ring in RINGS:
        eng = Engine(tables, ring, use_ours)
        eng.compute()
        out[ring] = eng
    return out


def cmd_baselines(args: argparse.Namespace) -> int:
    tables = Tables(Path(args.general), Path(args.issac))
    tests = self_test() if args.self_test else []
    engines = run_engines(tables, use_ours=False)
    entries = []
    for n in range(1, NMAX + 1):
        for fmt in FORMATS:
            e = {"fmt": fmt, "n": n, "naive_nnz": len(tensor(fmt, n))}
            for ring in RINGS:
                eng = engines[ring]
                e[f"baseline_{ring}"] = eng.sq[(fmt, n)]
                e[f"how_{ring}"] = eng.sq_how[(fmt, n)]
                pub = tables.issac[ring].get((fmt, n))
                e[f"issac26_{ring}"] = pub
            entries.append(e)
    out = {
        "description": "Literature-only rank upper bounds (block splits, peeling, general relaxation, naive) for the 19 "
                       "structured formats, n = 1..10, over Q and over Z. No scheme of ours enters these values.",
        "generator": "compute_baselines.py baselines",
        "inputs": {
            "issac26": tables.issac_meta,
            "general_mm": tables.general_meta,
            "general_mm_file": args.general,
            "general_mm_sha256": sha256_file(Path(args.general)),
            "issac26_file": args.issac,
            "issac26_sha256": sha256_file(Path(args.issac)),
        },
        "self_test": tests,
        "entries": entries,
    }
    Path(args.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    for line in tests:
        print("self-test:", line)
    print(f"wrote {len(entries)} baseline entries to {args.out}")
    return 0


def classify(ours: Optional[int], base: int) -> str:
    if ours is None:
        return "n/a"
    if ours < base:
        return "beats"
    if ours == base:
        return "matches"
    return "above"


def cmd_compare(args: argparse.Namespace) -> int:
    base = json.loads(Path(args.baselines).read_text(encoding="utf-8"))
    bmap = {(e["fmt"], e["n"]): e for e in base["entries"]}
    claims = json.loads(Path(args.claims).read_text(encoding="utf-8")) if args.claims else {"claims": []}
    cmap: Dict[Tuple[str, int], List[Dict[str, Any]]] = {}
    for c in claims["claims"]:
        cmap.setdefault((c["fmt"], int(c["n"])), []).append(c)
    ours = load_ours(Path(args.manifest))
    tables = Tables(Path(args.general), Path(args.issac), ours=ours)
    selfeng = run_engines(tables, use_ours=True)

    rows = []
    for fmt in FORMATS:
        for n in range(4, NMAX + 1):
            o = ours.get((fmt, n))
            if not o:
                continue
            b = bmap[(fmt, n)]
            row = {
                "fmt": fmt, "n": n, "naive_nnz": b["naive_nnz"],
                "issac26_Q": b["issac26_Q"], "issac26_Z": b["issac26_Z"],
                "baseline_Q": b["baseline_Q"], "baseline_Q_how": b["how_Q"],
                "baseline_Z": b["baseline_Z"], "baseline_Z_how": b["how_Z"],
                "ours_overall": o["Q"], "ours_overall_ring": o["overall_ring"],
                "ours_int": o["Z"], "ours_int_ring": o["int_ring"], "ours_zt": o["zt"],
                "delta_Q": o["Q"] - b["baseline_Q"],
                "delta_Z": (o["Z"] - b["baseline_Z"]) if o["Z"] is not None else None,
                "class_Q": classify(o["Q"], b["baseline_Q"]),
                "class_Z": classify(o["Z"], b["baseline_Z"]),
                "self_composition_Q": selfeng["Q"].sq[(fmt, n)],
                "self_composition_Q_how": selfeng["Q"].sq_how[(fmt, n)],
                "self_composition_Z": selfeng["Z"].sq[(fmt, n)],
                "self_composition_Z_how": selfeng["Z"].sq_how[(fmt, n)],
                "announced_claims": [f"{c['rank']} {c['ring']} ({c['source_short']})" for c in cmap.get((fmt, n), [])],
            }
            cl = [c for c in cmap.get((fmt, n), []) if c.get("char0", True)]
            row["beats_announced"] = all(o["Q"] < c["rank"] for c in cl) if cl else None
            rows.append(row)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "comparison.json").write_text(json.dumps({
        "baselines_file": args.baselines, "manifest": args.manifest,
        "manifest_sha256": sha256_file(Path(args.manifest)), "rows": rows}, indent=1) + "\n", encoding="utf-8")
    fields = ["fmt", "n", "naive_nnz", "issac26_Q", "issac26_Z", "baseline_Q", "baseline_Z", "ours_overall",
              "ours_overall_ring", "ours_int", "ours_int_ring", "ours_zt", "delta_Q", "delta_Z", "class_Q", "class_Z",
              "self_composition_Q", "self_composition_Z", "baseline_Q_how", "baseline_Z_how"]
    with (out_dir / "comparison.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    def fmt_lit(r: Dict[str, Any]) -> str:
        q, z = r["issac26_Q"], r["issac26_Z"]
        if q is None and z is None:
            parts = []
        elif q is not None and z is not None and q < z:
            parts = [f"{q} Q / {z} Z"]
        else:
            parts = [f"{z if z is not None else q} Z" if z is not None else f"{q} Q"]
        parts += [f"*{c}*" for c in r["announced_claims"]]
        return "; ".join(parts) if parts else "—"

    lines = [
        "| Cell | Naive (nnz) | ISSAC '26 / Lit. | Best Block/Peeling Baseline (Q / Z) | Ours (Overall + Ring) | Ours (Z / Z_T) | Δ vs Baseline (Q / Z) | Class (Q / Z) |",
        "|---|---:|---|---|---|---|---|---|",
    ]
    for r in rows:
        zs = "—"
        if r["ours_int"] is not None:
            zs = f"{r['ours_int']} `{r['ours_int_ring']}`"
            if r["ours_zt"] is not None and r["ours_zt"] != r["ours_int"]:
                zs += f" / {r['ours_zt']} `Z_T`"
        dz = f"{r['delta_Z']:+d}" if r["delta_Z"] is not None else "—"
        lines.append(
            f"| `{r['fmt']}{r['n']}` | {r['naive_nnz']} | {fmt_lit(r)} | {r['baseline_Q']} / {r['baseline_Z']} | "
            f"{r['ours_overall']} `{r['ours_overall_ring']}` | {zs} | {r['delta_Q']:+d} / {dz} | {r['class_Q']} / {r['class_Z']} |"
        )
    (out_dir / "comparison.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    def count(cls_key: str, val: str, nmin: int = 4) -> int:
        return sum(1 for r in rows if r[cls_key] == val and r["n"] >= nmin)

    print(f"cells: {len(rows)}; Q: beats={count('class_Q','beats')} matches={count('class_Q','matches')} "
          f"above={count('class_Q','above')}; Z: beats={count('class_Z','beats')} matches={count('class_Z','matches')} "
          f"above={count('class_Z','above')} n/a={count('class_Z','n/a')}")
    improv = [r for r in rows if r["self_composition_Q"] < r["ours_overall"]
              or (r["ours_int"] is not None and r["self_composition_Z"] < r["ours_int"])]
    for r in improv:
        print(f"self-composition improves {r['fmt']}{r['n']}: Q {r['self_composition_Q']} vs {r['ours_overall']} "
              f"({r['self_composition_Q_how']}); Z {r['self_composition_Z']} vs {r['ours_int']} ({r['self_composition_Z_how']})")
    return 0


def cmd_check() -> int:
    """`--self-test`: exact self-tests, then recompute all baselines and compare with the committed file."""
    committed_path = DATA / "baselines" / "structured_baselines.json"
    committed = json.loads(committed_path.read_text(encoding="utf-8"))
    tables = Tables(DATA / "baselines" / "general_mm_ranks.json", DATA / "issac26_baseline.json")
    tests = self_test()
    for line in tests:
        print("self-test:", line)
    engines = run_engines(tables, use_ours=False)
    entries = []
    for n in range(1, NMAX + 1):
        for fmt in FORMATS:
            e = {"fmt": fmt, "n": n, "naive_nnz": len(tensor(fmt, n))}
            for ring in RINGS:
                e[f"baseline_{ring}"] = engines[ring].sq[(fmt, n)]
                e[f"how_{ring}"] = engines[ring].sq_how[(fmt, n)]
                e[f"issac26_{ring}"] = tables.issac[ring].get((fmt, n))
            entries.append(e)
    bad = [(a["fmt"], a["n"]) for a, b in zip(entries, committed["entries"]) if a != b]
    if len(entries) != len(committed["entries"]) or bad or tests != committed["self_test"]:
        print(f"FAIL: recomputed baselines differ from {committed_path.relative_to(HERE)}: {bad[:10]}")
        return 1
    print(f"PASS: self-tests passed; {len(entries)} recomputed baselines (19 formats x n = 1..{NMAX}, "
          f"over Q and Z) equal {committed_path.relative_to(HERE)}")
    return 0


def main(argv: Sequence[str]) -> int:
    if list(argv) == ["--self-test"]:
        return cmd_check()
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("import-general", help="Build general_mm_ranks.json from fetched catalogs")
    g.add_argument("--lille", required=True)
    g.add_argument("--perminov", required=True)
    g.add_argument("--lille-rev", required=True)
    g.add_argument("--perminov-rev", required=True)
    g.add_argument("--out", required=True)
    b = sub.add_parser("baselines", help="Compute literature-only baselines")
    b.add_argument("--general", default=str(DATA / "baselines" / "general_mm_ranks.json"))
    b.add_argument("--issac", default=str(DATA / "issac26_baseline.json"))
    b.add_argument("--out", required=True)
    b.add_argument("--self-test", action="store_true")
    c = sub.add_parser("compare", help="Compare a snapshot manifest against the baselines")
    c.add_argument("--manifest", default=str(DATA / "manifest.json"))
    c.add_argument("--baselines", default=str(DATA / "baselines" / "structured_baselines.json"))
    c.add_argument("--general", default=str(DATA / "baselines" / "general_mm_ranks.json"))
    c.add_argument("--issac", default=str(DATA / "issac26_baseline.json"))
    c.add_argument("--claims", default=str(DATA / "baselines" / "announced_claims.json"))
    c.add_argument("--out-dir", required=True)
    args = ap.parse_args(argv)
    if args.cmd == "import-general":
        return import_general(args)
    if args.cmd == "baselines":
        return cmd_baselines(args)
    return cmd_compare(args)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
