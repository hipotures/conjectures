#!/usr/bin/env python3
"""Independent exact rational verifier for structured matrix multiplication schemes.

Zero third-party dependencies (Python 3 standard library only).
Constructs each of the 19 structured n x n multiplication tensors (matching the
ISSAC '26 flip-cpd convention) directly from matrix entry definitions, plus the
8x8x8 Cayley-Dickson octonion multiplication tensor (`oct`), and checks that
sum_r (u_r otimes v_r otimes w_r) equals the target tensor exactly over Q.

Supports:
  - fmm ternary Z_T format (`+`, `-`, `0` strings)
  - fmm rational Q format (`|`-separated comma lists of exact fractions)
  - ISSAC '26 flip-cpd published format (`m1 = (a1 + a2)(b3)`, `c1 = m1 - m2`)

Usage:
  python3 verify.py --manifest data/manifest.json     # every scheme file in both formats, with SHA-256
  python3 verify.py <op> <n> <scheme_file>
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import re
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

STRUCT_OPS: Tuple[str, ...] = (
    "uu", "ut", "st", "kt", "wt",
    "ul", "us", "uw", "uk",
    "ug", "gt", "sg", "wg", "kg",
    "ss", "sw", "ww", "sk", "kk",
)


def sym_idx(n: int, i: int, j: int) -> int:
    lo, hi = (i, j) if i <= j else (j, i)
    return lo * (2 * n - lo - 1) // 2 + hi


def kind_dim(kind: str, n: int) -> int:
    if kind == "g":
        return n * n
    if kind == "k":
        return n * (n - 1) // 2
    return n * (n + 1) // 2


def mode_dims(op: str, n: int) -> Tuple[int, int, int]:
    s = n * (n + 1) // 2
    if op == "oct":
        return (8, 8, 8)
    if op == "uu":
        return (s, s, s)
    if len(op) == 2 and op[1] == "t":
        d = kind_dim(op[0], n)
        return (d, d, s)
    if len(op) == 2:
        return (kind_dim(op[0], n), kind_dim(op[1], n), n * n)
    raise ValueError(f"unsupported op: {op!r}")


def pol(kind: str, n: int, r: int, c: int) -> Optional[Tuple[int, int]]:
    """Return (parameter_index, sign) of matrix entry (r, c), or None if structurally zero."""
    lo, hi = (r, c) if r <= c else (c, r)
    if kind == "g":
        return (r * n + c, 1)
    if kind == "u":
        return (sym_idx(n, r, c), 1) if c >= r else None
    if kind == "l":
        return (sym_idx(n, lo, hi), 1) if c <= r else None
    if kind == "s":
        return (sym_idx(n, lo, hi), 1)
    if kind == "w":
        return (sym_idx(n, lo, hi), 1 if r <= c else -1)
    if kind == "k":
        if r == c:
            return None
        idx = lo * (2 * n - lo - 1) // 2 + (hi - lo - 1)
        return (idx, 1 if r < c else -1)
    raise ValueError(f"unknown matrix class: {kind!r}")


def _cd_mul(x: Sequence[int], y: Sequence[int]) -> List[int]:
    n = len(x)
    if n == 1:
        return [x[0] * y[0]]
    h = n // 2
    a, b = x[:h], x[h:]
    c, d = y[:h], y[h:]
    conj = lambda v: [v[0]] + [-t for t in v[1:]]
    ac = _cd_mul(a, c)
    db = _cd_mul(conj(d), b)
    da = _cd_mul(d, a)
    bc = _cd_mul(b, conj(c))
    return [p - q for p, q in zip(ac, db)] + [p + q for p, q in zip(da, bc)]


def build_tensor(op: str, n: int) -> Dict[Tuple[int, int, int], int]:
    """Build exact integer tensor T[(a, b, c)] != 0 directly from matrix definitions."""
    t: Dict[Tuple[int, int, int], int] = defaultdict(int)
    if op == "oct":
        if n != 8:
            raise ValueError("oct requires n=8")
        for i in range(8):
            ei = [1 if m == i else 0 for m in range(8)]
            for j in range(8):
                ej = [1 if m == j else 0 for m in range(8)]
                prod = _cd_mul(ei, ej)
                for k, v in enumerate(prod):
                    if v != 0:
                        t[(i, j, k)] = v
    elif op in ("ut", "gt", "st", "kt", "wt"):
        kind = op[0]
        for i in range(n):
            for k in range(i, n):
                out = sym_idx(n, i, k)
                for j in range(n):
                    pa = pol(kind, n, i, j)
                    pb = pol(kind, n, k, j)
                    if pa is not None and pb is not None:
                        t[(pa[0], pb[0], out)] += pa[1] * pb[1]
    elif op == "uu":
        for i in range(n):
            for j in range(i, n):
                a = sym_idx(n, i, j)
                for k in range(j, n):
                    t[(a, sym_idx(n, j, k), sym_idx(n, i, k))] += 1
    elif len(op) == 2 and all(ch in "gulswk" for ch in op):
        ka, kb = op[0], op[1]
        for i in range(n):
            for j in range(n):
                pa = pol(ka, n, i, j)
                if pa is None:
                    continue
                a, sa = pa
                for k in range(n):
                    pb = pol(kb, n, j, k)
                    if pb is not None:
                        b, sb = pb
                        t[(a, b, i * n + k)] += sa * sb
    else:
        raise ValueError(f"unsupported op: {op!r}")
    return {k: v for k, v in t.items() if v != 0}


def _parse_linear(expr: str, var: str, dim: int) -> List[Fraction]:
    v = [Fraction(0)] * dim
    s = "".join(expr.split())
    if not s:
        return v
    parts: List[str] = []
    start = 0
    for p in range(1, len(s) + 1):
        if p == len(s) or (s[p] in "+-" and s[p - 1] != "/"):
            parts.append(s[start:p])
            start = p
    for term in parts:
        if not term:
            continue
        sign = 1
        body = term
        if body[0] == "-":
            sign = -1
            body = body[1:]
        elif body[0] == "+":
            body = body[1:]
        if body == "0":
            continue
        at = body.find(var)
        if at < 0:
            raise ValueError(f"term {term!r} missing variable {var!r}")
        coef = Fraction(1) if at == 0 else Fraction(body[:at])
        idx = int(body[at + 1:])
        if idx < 1 or idx > dim:
            raise ValueError(f"index {idx} out of range 1..{dim}")
        v[idx - 1] += sign * coef
    return v


def parse_scheme(text: str, op: str, n: int) -> Tuple[List[Tuple[List[Fraction], List[Fraction], List[Fraction]]], bool]:
    """Parse fmm or flip-cpd scheme text. Returns (terms, is_finite_field_header)."""
    lines = text.splitlines()
    is_finite_field = any(
        l.strip() in ("# field=F2", "# field=F3") for l in lines
    )
    published = any(
        re.match(r"^\s*m1\s*=", l) for l in lines
    )
    dims = mode_dims(op, n)
    if published:
        ms: List[Tuple[int, List[Fraction], List[Fraction]]] = []
        c_lines: List[Tuple[int, str]] = []
        for raw in lines:
            l = raw.strip()
            if "=" not in l or l.startswith("#"):
                continue
            lhs, rhs = l.split("=", 1)
            lhs, rhs = lhs.strip(), rhs.strip()
            if lhs.startswith("m") and lhs[1:].isdigit():
                r = int(lhs[1:])
                a_end = rhs.find(")")
                if a_end < 0:
                    raise ValueError(f"malformed m-line: {l!r}")
                a_part = rhs[:a_end].strip()
                b_part = rhs[a_end + 1:].strip()
                if not a_part.startswith("(") or not (b_part.startswith("(") and b_part.endswith(")")):
                    raise ValueError(f"malformed factors in {l!r}")
                ms.append((r, _parse_linear(a_part[1:], "a", dims[0]), _parse_linear(b_part[1:-1], "b", dims[1])))
            elif lhs.startswith("c") and lhs[1:].isdigit():
                c_lines.append((int(lhs[1:]), rhs))
        ms.sort(key=lambda x: x[0])
        rank = ms[-1][0] if ms else 0
        cs: Dict[int, List[Fraction]] = {g: _parse_linear(rhs, "m", rank) for g, rhs in c_lines}
        terms = []
        for r, a, b in ms:
            w = [cs[g + 1][r - 1] if (g + 1) in cs else Fraction(0) for g in range(dims[2])]
            terms.append((a, b, w))
        return terms, is_finite_field

    terms = []
    for raw in lines:
        l = raw.strip()
        if not l or l.startswith("#") or l.startswith("shape="):
            continue
        if ":" not in l:
            continue
        _, rest = l.split(":", 1)
        if "|" in rest:
            facs = [
                [Fraction(tok.strip()) for tok in part.strip().split(",")]
                for part in rest.split("|")
            ]
        else:
            cmap = {"+": Fraction(1), "-": Fraction(-1), "0": Fraction(0)}
            facs = [[cmap[ch] for ch in tok] for tok in rest.split()]
        if len(facs) != 3:
            raise ValueError(f"expected 3 factors, got {len(facs)}: {l!r}")
        for m_idx, (vec, d) in enumerate(zip(facs, dims)):
            if len(vec) != d:
                raise ValueError(f"mode {m_idx} length {len(vec)} != expected {d}")
        terms.append((facs[0], facs[1], facs[2]))
    return terms, is_finite_field


def prime_factors(n: int) -> List[int]:
    factors: List[int] = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            factors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        factors.append(n)
    return factors


def classify_ring(is_zt: bool, lcmden: int) -> str:
    if is_zt:
        return "Z_T"
    if lcmden == 1:
        return "Z"
    primes = prime_factors(lcmden)
    return f"Z[1/{'*'.join(str(p) for p in primes)}]"


def verify_scheme(op: str, n: int, path: Path) -> Dict[str, object]:
    """Verify a single scheme file in exact rational arithmetic over Q."""
    raw = path.read_bytes()
    sha256 = hashlib.sha256(raw).hexdigest()
    text = raw.decode("utf-8")
    terms, is_finite_field = parse_scheme(text, op, n)
    if is_finite_field:
        raise ValueError(f"{path}: finite-field header (# field=F2/F3), not a char-0 scheme")
    want = build_tensor(op, n)

    got: Dict[Tuple[int, int, int], Fraction] = defaultdict(Fraction)
    nnz = 0
    maxden = 1
    lcmden = 1
    maxabs_num = Fraction(0)
    is_zt = True

    for u, v, w in terms:
        nz_u = [(i, x) for i, x in enumerate(u) if x]
        nz_v = [(j, y) for j, y in enumerate(v) if y]
        nz_w = [(k, z) for k, z in enumerate(w) if z]
        nnz += len(nz_u) + len(nz_v) + len(nz_w)
        for lst in (nz_u, nz_v, nz_w):
            for _, val in lst:
                d = val.denominator
                if d > maxden:
                    maxden = d
                if d != 1:
                    lcmden = math.lcm(lcmden, d)
                    is_zt = False
                elif abs(val.numerator) != 1:
                    is_zt = False
                av = abs(val)
                if av > maxabs_num:
                    maxabs_num = av
        for i, x in nz_u:
            for j, y in nz_v:
                xy = x * y
                for k, z in nz_w:
                    got[(i, j, k)] += xy * z

    mismatches = 0
    all_keys = set(got.keys()) | set(want.keys())
    for key in all_keys:
        g = got.get(key, Fraction(0))
        wval = want.get(key, 0)
        if g != wval:
            mismatches += 1

    return {
        "op": op,
        "n": n,
        "file": str(path),
        "rank": len(terms),
        "naive": len(want),
        "nnz": nnz,
        "mismatches": mismatches,
        "is_zt": is_zt,
        "is_int": lcmden == 1,
        "maxden": maxden,
        "lcmden": lcmden,
        "maxabs": str(maxabs_num),
        "ring": classify_ring(is_zt, lcmden),
        "sha256": sha256,
    }


def _verify_job(job: Tuple[str, int, str, Optional[str], Optional[int]]) -> Tuple[bool, str]:
    op, n, file_path, expected_sha, expected_rank = job
    p = Path(file_path)
    try:
        res = verify_scheme(op, n, p)
    except Exception as exc:
        return False, f"ERROR {op}{n} {file_path}: {exc}"
    errs = []
    if res["mismatches"] != 0:
        errs.append(f"mismatches={res['mismatches']}")
    if expected_sha and res["sha256"] != expected_sha:
        errs.append(f"sha256 mismatch ({res['sha256'][:12]} != {expected_sha[:12]})")
    if expected_rank is not None and res["rank"] != expected_rank:
        errs.append(f"rank mismatch ({res['rank']} != {expected_rank})")
    if errs:
        return False, f"FAIL {op}{n} {file_path}: {', '.join(errs)}"
    return True, f"OK   {op}{n:2d} rank={res['rank']:3d} ring={res['ring']:12s} nnz={res['nnz']:4d} {p.name}"


def verify_manifest(manifest_path: Path, workers: int) -> int:
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    base_dir = manifest_path.parent
    repo_root_hint = data.get("path_base", "manifest_parent")
    if repo_root_hint == "topic_root":
        resolve_root = base_dir.parent
    else:
        resolve_root = base_dir

    seen: set[Tuple[str, int, str]] = set()
    jobs: List[Tuple[str, int, str, Optional[str], Optional[int]]] = []
    for entry in data["entries"]:
        op = entry["fmt"]
        n = int(entry["n"])
        for slot in ("best_overall", "best_int", "best_zt"):
            rec = entry.get(slot)
            if not rec:
                continue
            # Every scheme file of the record: the fmm-format file and, when exported, its flip-cpd twin.
            for file_key, sha_key in (("file", "sha256"), ("flipcpd_file", "flipcpd_sha256")):
                rel = rec.get(file_key)
                if not rel:
                    continue
                key = (op, n, rel)
                if key in seen:
                    continue
                seen.add(key)
                full = (resolve_root / rel).resolve()
                jobs.append((op, n, str(full), rec.get(sha_key), rec.get("rank")))

    failures = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        for ok, msg in ex.map(_verify_job, jobs):
            print(msg)
            if not ok:
                failures += 1

    print(f"\nVerified {len(jobs)} unique catalog scheme files: {len(jobs) - failures} passed, {failures} failed.")
    return 1 if failures else 0


def verify_rank_catalog(catalog_path: Path, workers: int) -> int:
    data = json.loads(catalog_path.read_text(encoding="utf-8"))
    topic_root = catalog_path.parent
    seen: set[Tuple[str, int, str]] = set()
    jobs: List[Tuple[str, int, str, Optional[str], Optional[int]]] = []
    for op, sizes in data.get("formats", {}).items():
        if op not in STRUCT_OPS:
            continue
        for n_str, cell in sizes.items():
            n = int(n_str)
            for slot in ("best_overall", "best_zt"):
                rec = cell.get(slot)
                if not rec or not rec.get("path"):
                    continue
                rel = rec["path"]
                key = (op, n, rel)
                if key in seen:
                    continue
                seen.add(key)
                full = (topic_root / rel).resolve()
                jobs.append((op, n, str(full), None, rec.get("rank")))

    failures = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        for ok, msg in ex.map(_verify_job, jobs):
            print(msg)
            if not ok:
                failures += 1

    print(f"\nVerified {len(jobs)} unique rank-catalog winners: {len(jobs) - failures} passed, {failures} failed.")
    return 1 if failures else 0


def main(argv: Sequence[str]) -> int:
    ap = argparse.ArgumentParser(description="Exact rational verifier for structured matrix multiplication schemes.")
    ap.add_argument("--manifest", type=Path, help="Verify all schemes listed in a catalog manifest.json")
    ap.add_argument("--rank-catalog", type=Path, help="Verify all winning schemes listed in rank-catalog.json")
    ap.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1), help="Parallel workers")
    ap.add_argument("pos", nargs="*", help="Single-file mode: <op> <n> <scheme_file>")
    args = ap.parse_args(argv)

    if args.manifest:
        return verify_manifest(args.manifest.resolve(), max(1, args.workers))
    if args.rank_catalog:
        return verify_rank_catalog(args.rank_catalog.resolve(), max(1, args.workers))

    if len(args.pos) != 3:
        ap.error("Provide --manifest <manifest.json>, --rank-catalog <rank-catalog.json>, or <op> <n> <scheme_file>")

    op, n_str, file_str = args.pos
    res = verify_scheme(op, int(n_str), Path(file_str))
    print(
        f"{res['file']}: op={res['op']} n={res['n']} rank={res['rank']} naive={res['naive']} "
        f"ring={res['ring']} nnz={res['nnz']} maxden={res['maxden']} lcmden={res['lcmden']} "
        f"mismatches={res['mismatches']}"
    )
    return 0 if res["mismatches"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
