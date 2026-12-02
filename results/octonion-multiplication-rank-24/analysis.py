#!/usr/bin/env python3
"""Supplementary analysis of the certified rank-24 point (not needed for the proof).

Standard library only.  Sections (run all by default, or name some):
  polish    Newton refinement of the certified zero x* to ~330 digits; writes
            data/oct_r24_xstar.txt (x* and the 24 terms to 60 digits)
  pslq      PSLQ search for integer polynomials of degree <= D (default 12)
            vanishing at each coordinate of x*
  reps      characters of S3 on O, orbit structure of the 512 index triples,
            the 88 equations by H/H-perp block, centralizer of S3 in G2
  blocks    the decomposition at x* restricted to the blocks of O = H + H-perp
  jacobian  numerical rank of the full 512 x 576 Jacobian at x*
  tangent   the kernel of that Jacobian against rescalings, G2 and the S3 family
"""
import os
import sys
import time
from decimal import Decimal, getcontext, ROUND_HALF_EVEN
from fractions import Fraction

import verify as V

HERE = os.path.dirname(os.path.abspath(__file__))
PREC = 360


def D(q):
    q = Fraction(q)
    return Decimal(q.numerator) / Decimal(q.denominator)


def deval(p, x):
    s = Decimal(0)
    for m, c in p.items():
        t = Decimal(int(c))
        for i in m:
            t *= x[i]
        s += t
    return s


def solve(A, b):
    """Gaussian elimination with partial pivoting (Decimal)."""
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        piv = M[k][k]
        for i in range(k + 1, n):
            f = M[i][k] / piv
            if f:
                Mi, Mk = M[i], M[k]
                for j in range(k, n + 1):
                    Mi[j] -= f * Mk[j]
    x = [Decimal(0)] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / M[i][i]
    return x


def polish(S, log=print, prec=PREC):
    getcontext().prec = prec
    F = S.F
    n = len(F)
    dF = [[V.deriv(F[i], j) for j in range(n)] for i in range(n)]
    x = [D(t) for t in S.x0]
    for it in range(16):
        Fx = [deval(F[i], x) for i in range(n)]
        res = max(abs(t) for t in Fx)
        log('    Newton step %d: max|F(x)| = %.3e' % (it, res))
        if res < Decimal(10) ** -(prec - 25):
            break
        J = [[deval(dF[i][j], x) for j in range(n)] for i in range(n)]
        dx = solve(J, Fx)
        x = [x[i] - dx[i] for i in range(n)]
    dist = max(abs(x[i] - D(S.x0[i])) for i in range(n))
    assert dist <= D(S.r), 'Newton limit left the certified box'
    log('    |x* - x0|_inf = %.6e <= r = %.6e: the Newton limit is the certified zero' % (dist, D(S.r)))
    return x


def full_point(S, xs):
    z = [D(t) for t in S.z0]
    for k, i in enumerate(S.free):
        z[i] = xs[k]
    return z


def term_vectors(S, z):
    """The 24 explicit rank-one terms (u, v, w) in R^8 at the parameter vector z."""
    out = []
    for t in S.terms:
        out.append(tuple([Decimal(0) if e is None else e[0] * z[e[1]] for e in x] for x in t))
    return out


def write_xstar(S, xs, path, digits=60):
    z = full_point(S, xs)
    terms = term_vectors(S, z)
    q = Decimal(10) ** -digits
    with open(path, 'w') as f:
        f.write('# Certified real zero x* of the S3-reduced system (Newton-refined; first %d digits)\n' % digits)
        f.write('# 108 parameters: index, pinned/free, value.  Then the 24 rank-one terms u (x) v (x) w.\n')
        f.write('# T_O = sum_t u_t (x) v_t (x) w_t to all digits shown (see analysis.py polish).\n')
        for i in range(108):
            f.write('x%-3d %s %s\n' % (i, 'free  ' if i in S.pos else 'pinned', z[i].quantize(q)))
        for k, (u, v, w) in enumerate(terms):
            for name, vec in (('u', u), ('v', v), ('w', w)):
                f.write('t%-2d %s %s\n' % (k, name, ' '.join(str(c.quantize(q)) for c in vec)))
    # sanity: the explicit terms reproduce T_O
    err = Decimal(0)
    for a in range(8):
        for b in range(8):
            for c in range(8):
                s = sum(u[a] * v[b] * w[c] for (u, v, w) in terms) - S.T[a][b][c]
                err = max(err, abs(s))
    return err


# ---------------------------------------------------------------------------
# PSLQ (Ferguson-Bailey-Arno) in Decimal arithmetic
# ---------------------------------------------------------------------------

def pslq(xs, tol, maxcoeff, maxiter=100000):
    n = len(xs)
    gam = (Decimal(4) / 3).sqrt()
    s = [None] * n
    for k in range(n):
        s[k] = sum(xs[j] * xs[j] for j in range(k, n)).sqrt()
    t = s[0]
    y = [xi / t for xi in xs]
    s = [sk / t for sk in s]
    H = [[Decimal(0)] * (n - 1) for _ in range(n)]
    for i in range(n):
        for j in range(min(i + 1, n - 1)):
            H[i][j] = s[j + 1] / s[j] if i == j else -y[i] * y[j] / (s[j] * s[j + 1])
    A = [[int(i == j) for j in range(n)] for i in range(n)]
    B = [[int(i == j) for j in range(n)] for i in range(n)]

    def reduce_row(i, jmax):
        for j in range(jmax, -1, -1):
            t = (H[i][j] / H[j][j]).to_integral_value(ROUND_HALF_EVEN)
            if not t:
                continue
            ti = int(t)
            y[j] += t * y[i]
            for k in range(j + 1):
                H[i][k] -= t * H[j][k]
            for k in range(n):
                A[i][k] -= ti * A[j][k]
                B[k][j] += ti * B[k][i]

    for i in range(1, n):
        reduce_row(i, i - 1)
    bound = Decimal(0)
    for it in range(maxiter):
        m = max(range(n - 1), key=lambda i: gam ** (i + 1) * abs(H[i][i]))
        y[m], y[m + 1] = y[m + 1], y[m]
        H[m], H[m + 1] = H[m + 1], H[m]
        A[m], A[m + 1] = A[m + 1], A[m]
        for k in range(n):
            B[k][m], B[k][m + 1] = B[k][m + 1], B[k][m]
        if m <= n - 3:
            t0 = (H[m][m] ** 2 + H[m][m + 1] ** 2).sqrt()
            t1, t2 = H[m][m] / t0, H[m][m + 1] / t0
            for i in range(m, n):
                t3, t4 = H[i][m], H[i][m + 1]
                H[i][m] = t1 * t3 + t2 * t4
                H[i][m + 1] = -t2 * t3 + t1 * t4
        for i in range(m + 1, n):
            reduce_row(i, min(i - 1, m + 1))
        for i in range(n):
            if abs(y[i]) < tol:
                return [B[k][i] for k in range(n)], bound, it
        hmax = max(abs(H[j][j]) for j in range(n - 1))
        bound = 1 / hmax
        if bound > maxcoeff:
            return None, bound, it
    return None, bound, maxiter


def pslq_one(xi, degree, digits):
    """PSLQ on (1, xi, ..., xi^degree) with `digits` significant digits.

    Returns (relation or None, B): if no relation is returned, every integer
    vector a != 0 with sum a_k xi^k = 0 has Euclidean norm >= B (the PSLQ
    bound 1/max|H_jj|).  The search stops once B exceeds 10^(0.8 digits/(degree+1)),
    beyond which relations found at this precision would not be meaningful."""
    getcontext().prec = digits + 30
    n = degree + 1
    vec = [Decimal(1)]
    for _ in range(degree):
        vec.append(vec[-1] * xi)
    maxcoeff = Decimal(10) ** int(0.8 * digits / n)
    tol = Decimal(10) ** -(digits - 10)
    rel, bound, it = pslq(vec, tol, maxcoeff)
    return rel, bound


def _pslq_job(args):
    k, xi_str, degree, digits = args
    getcontext().prec = digits + 60
    rel, bound = pslq_one(Decimal(xi_str), degree, digits)
    return k, rel, str(bound)


def run_pslq(xs, degree=12, digits=600, procs=1, log=print):
    jobs = [(k, str(xs[k]), degree, digits) for k in range(len(xs))]
    if procs > 1:
        from multiprocessing import Pool
        with Pool(procs) as pool:
            results = pool.map(_pslq_job, jobs)
    else:
        results = [_pslq_job(j) for j in jobs]
    found, bounds = [], []
    getcontext().prec = digits + 60
    for k, rel, bound in results:
        if rel is not None:
            val = sum(Decimal(c) * xs[k] ** i for i, c in enumerate(rel))
            found.append((k, rel, val))
            log('    x%d: candidate relation %s (value %.2e at full precision)' % (k, rel, val))
        else:
            bounds.append(Decimal(bound))
    return found, (min(bounds) if bounds else None)


# ---------------------------------------------------------------------------
# Representation theory of S3 on O, and the H / H-perp blocks
# ---------------------------------------------------------------------------

H_BASIS = [[1, 0, 0, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0, 0, 0],
           [0, 0, 1, 0, 1, 0, 1, 0], [0, 0, 0, 1, 0, 1, 0, -1]]
HP_BASIS = [[0, 0, 1, 0, -1, 0, 0, 0], [0, 0, 1, 0, 0, 0, -1, 0],   # orthogonal to H
            [0, 0, 0, 1, 0, -1, 0, 0], [0, 0, 0, 1, 0, 0, 0, 1]]


def matrix_of(g):
    pi, s = g
    M = [[0] * 8 for _ in range(8)]
    for i in range(8):
        M[pi[i]][i] = s[i]
    return M


def rank_q(rows):
    """Exact rank over Q (Fraction Gaussian elimination)."""
    M = [[Fraction(v) for v in r] for r in rows]
    rk, col, ncol = 0, 0, (len(M[0]) if M else 0)
    while rk < len(M) and col < ncol:
        p = next((i for i in range(rk, len(M)) if M[i][col]), None)
        if p is None:
            col += 1
            continue
        M[rk], M[p] = M[p], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][col]:
                f = M[i][col] / M[rk][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[rk])]
        rk += 1
        col += 1
    return rk


def nullspace_q(rows, ncol):
    M = [[Fraction(v) for v in r] for r in rows]
    piv, rk = [], 0
    for col in range(ncol):
        p = next((i for i in range(rk, len(M)) if M[i][col]), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        M[rk] = [a / M[rk][col] for a in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][col]:
                f = M[i][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[rk])]
        piv.append(col)
        rk += 1
    basis = []
    for fcol in (c for c in range(ncol) if c not in piv):
        v = [Fraction(0)] * ncol
        v[fcol] = Fraction(1)
        for r, pc in enumerate(piv):
            v[pc] = -M[r][fcol]
        basis.append(v)
    return basis


def reps_section(S, log=print):
    T, G = S.T, S.G
    P3sq = V.compose(V.P3, V.P3)
    classes = {'e': [V.IDENTITY], '3-cycles': [V.P3, P3sq],
               'transpositions': [g for g in G if g not in (V.IDENTITY, V.P3, P3sq)]}
    chi = {k: sum(sum(1 for i in range(8) if g[0][i] == i and g[1][i] == 1)
                  - sum(1 for i in range(8) if g[0][i] == i and g[1][i] == -1) for g in gs) // len(gs)
           for k, gs in classes.items()}
    for k, gs in classes.items():
        for g in gs:
            tr = sum(g[1][i] for i in range(8) if g[0][i] == i)
            assert tr == chi[k]
    sizes = {k: len(gs) for k, gs in classes.items()}
    irr = {'1+': {'e': 1, '3-cycles': 1, 'transpositions': 1},
           '1-': {'e': 1, '3-cycles': 1, 'transpositions': -1},
           '2': {'e': 2, '3-cycles': -1, 'transpositions': 0}}
    mult = {name: sum(sizes[k] * chi[k] * ch[k] for k in sizes) // 6 for name, ch in irr.items()}
    inv3 = sum(sizes[k] * chi[k] ** 3 for k in sizes) // 6
    log('    character of O: e -> %d, 3-cycles -> %d, transpositions -> %d' % (
        chi['e'], chi['3-cycles'], chi['transpositions']))
    log('    O = %d(1+) + %d(1-) + %d(2);  dim (O x O x O)^S3 = (8^3 + 2*2^3 + 3*0^3)/6 = %d'
        % (mult['1+'], mult['1-'], mult['2'], inv3))
    # orbits of S3 on index triples, with the sign character of the stabilizer
    seen, act_sizes, dead_sizes = set(), {}, {}
    for abc in sorted(S.P):
        if abc in seen:
            continue
        orb = {}
        frontier = [(abc, 1)]
        dead = False
        while frontier:
            (t, sg) = frontier.pop()
            if t in orb:
                if orb[t] != sg:
                    dead = True
                continue
            orb[t] = sg
            for g in G:
                pi, s = g
                frontier.append(((pi[t[0]], pi[t[1]], pi[t[2]]), sg * s[t[0]] * s[t[1]] * s[t[2]]))
        seen |= set(orb)
        d = dead_sizes if dead else act_sizes
        d[len(orb)] = d.get(len(orb), 0) + 1
        # agree with the polynomial classification of verify.py
        if dead:
            assert all(t in S.zero for t in orb)
        else:
            k0 = S.cls[abc][0]
            assert all(S.cls[t][0] == k0 for t in orb)
    log('    120 orbits on the 512 index triples: active %s (88), sign-cancelling %s (32)' % (
        dict(sorted(act_sizes.items())), dict(sorted(dead_sizes.items()))))
    # the 88 invariant equations by block of O = H + Hp
    hb = {'H': H_BASIS, 'P': HP_BASIS}
    Ms = [matrix_of(g) for g in G]
    def act(M, v):
        return [sum(M[i][j] * v[j] for j in range(8)) for i in range(8)]
    counts = {}
    for X in 'HP':
        for Y in 'HP':
            for Z in 'HP':
                # dimension of S3-invariants in X (x) Y (x) Z = rank of the averaging operator
                vecs = []
                for a in hb[X]:
                    for b in hb[Y]:
                        for c in hb[Z]:
                            avg = {}
                            for M in Ms:
                                ga, gb, gc = act(M, a), act(M, b), act(M, c)
                                for i in range(8):
                                    if ga[i]:
                                        for j in range(8):
                                            if gb[j]:
                                                for k in range(8):
                                                    if gc[k]:
                                                        avg[(i, j, k)] = avg.get((i, j, k), 0) + ga[i] * gb[j] * gc[k]
                            vecs.append([avg.get((i, j, k), 0) for i in range(8) for j in range(8) for k in range(8)])
                counts[X + Y + Z] = rank_q(vecs)
    log('    invariant equations by block (H = Fix P3, P = H-perp): %s, total %d'
        % (', '.join('%s:%d' % (k, v) for k, v in counts.items()), sum(counts.values())))
    # the octonion tensor by blocks
    nzb = []
    for X in 'HP':
        for Y in 'HP':
            for Z in 'HP':
                nz = any(sum(T[i][j][k] * a[i] * b[j] * c[k] for i in range(8) for j in range(8) for k in range(8))
                         for a in hb[X] for b in hb[Y] for c in hb[Z])
                if nz:
                    nzb.append(X + Y + Z)
    log('    blocks where T_O is nonzero: %s' % nzb)
    # centralizer of S3 in G2: derivations D of O commuting with P3 and P2
    nvar = 64
    eqs = []
    for a in range(8):
        for b in range(8):
            # D(e_a e_b) - D(e_a) e_b - e_a D(e_b) = 0, coordinate c
            for c in range(8):
                row = [0] * nvar
                for k in range(8):
                    if T[a][b][k]:
                        row[c * 8 + k] += T[a][b][k]          # D_{c,k} (e_a e_b)_k
                for k in range(8):
                    row[k * 8 + a] -= T[k][b][c]              # D(e_a) = sum_k D_{k,a} e_k
                    row[k * 8 + b] -= T[a][k][c]
                eqs.append(row)
    der = nullspace_q(eqs, nvar)
    log('    derivations of O: dim %d (Lie algebra of G2)' % len(der))
    for g in (V.P3, V.P2):
        M = matrix_of(g)
        for i in range(8):
            for j in range(8):
                row = [0] * nvar
                for k in range(8):
                    row[i * 8 + k] += M[k][j]    # (D M)_{ij}
                    row[k * 8 + j] -= M[i][k]    # (M D)_{ij}
                eqs.append(row)
    cent = nullspace_q(eqs, nvar)
    log('    derivations commuting with P3, P2: dim %d (so the centralizer of S3 in G2 is 1-dimensional)'
        % len(cent))
    Dm = [[cent[0][i * 8 + j] for j in range(8)] for i in range(8)]
    return counts, Dm


def blocks_section(S, xs, Dm, log=print):
    getcontext().prec = 60
    z = full_point(S, xs)
    terms = term_vectors(S, z)
    hb = {'H': H_BASIS, 'P': HP_BASIS}
    # orthonormalize each block basis (Gram-Schmidt in Decimal)
    def gs(vs):
        out = []
        for v in vs:
            w = [Decimal(t) for t in v]
            for e in out:
                d = sum(a * b for a, b in zip(w, e))
                w = [a - d * b for a, b in zip(w, e)]
            nrm = sum(a * a for a in w).sqrt()
            out.append([a / nrm for a in w])
        return out
    onb = {k: gs(v) for k, v in hb.items()}
    def coords(X, v):
        return [sum(a * b for a, b in zip(e, v)) for e in onb[X]]
    groups = {'fixed (6)': range(0, 6), 'orbit 1': range(6, 12), 'orbit 2': range(12, 18), 'orbit 3': range(18, 24)}
    def block_tensor(X, Y, Z, idx):
        Tb = [[[Decimal(0)] * 4 for _ in range(4)] for _ in range(4)]
        for t in idx:
            u, v, w = terms[t]
            cu, cv, cw = coords(X, u), coords(Y, v), coords(Z, w)
            for i in range(4):
                for j in range(4):
                    for k in range(4):
                        Tb[i][j][k] += cu[i] * cv[j] * cw[k]
        return Tb
    def fnorm(Tb):
        return sum(Tb[i][j][k] ** 2 for i in range(4) for j in range(4) for k in range(4)).sqrt()
    def flat_ranks(Tb, tol=Decimal('1e-30')):
        def rk(rows):
            M = [r[:] for r in rows]
            r = 0
            for c in range(len(M[0])):
                p = max(range(r, len(M)), key=lambda i: abs(M[i][c]), default=None)
                if p is None or abs(M[p][c]) < tol:
                    continue
                M[r], M[p] = M[p], M[r]
                for i in range(len(M)):
                    if i != r:
                        f = M[i][c] / M[r][c]
                        M[i] = [a - f * b for a, b in zip(M[i], M[r])]
                r += 1
                if r == len(M):
                    break
            return r
        f1 = [[Tb[i][j][k] for j in range(4) for k in range(4)] for i in range(4)]
        f2 = [[Tb[i][j][k] for i in range(4) for k in range(4)] for j in range(4)]
        f3 = [[Tb[i][j][k] for i in range(4) for j in range(4)] for k in range(4)]
        return rk(f1), rk(f2), rk(f3)
    log('    Frobenius norm of each group of terms restricted to each block (X,Y,Z), X,Y,Z in {H, P=H-perp}:')
    log('      block   T_O   ' + '  '.join('%-9s' % g for g in groups))
    table = {}
    for X in 'HP':
        for Y in 'HP':
            for Z in 'HP':
                full = block_tensor(X, Y, Z, range(24))
                row = [fnorm(block_tensor(X, Y, Z, idx)) for idx in groups.values()]
                table[X + Y + Z] = (fnorm(full), row)
                log('      %s   %5.3f   %s' % (X + Y + Z, float(fnorm(full)),
                                              '  '.join('%-9.3e' % float(v) for v in row)))
    fixH = block_tensor('H', 'H', 'H', range(0, 6))
    orbH = block_tensor('H', 'H', 'H', range(6, 24))
    log('    HHH block (quaternion product, real rank 8): fixed terms give a tensor with flattening')
    log('      ranks %s, the 18 orbit terms one with flattening ranks %s' % (flat_ranks(fixH), flat_ranks(orbH)))
    for name, idx in list(groups.items())[1:]:
        log('      %s alone on HHH: flattening ranks %s' % (name, flat_ranks(block_tensor('H', 'H', 'H', idx))))
    # infinitesimal action of the centralizer generator on x*: tangent to the solution set
    tang = []
    for (u, v, w) in terms:
        for vec in (u, v, w):
            tang.append([sum(D(Dm[i][j]) * vec[j] for j in range(8)) for i in range(8)])
    nrm = max(abs(c) for vec in tang for c in vec)
    # is it a pure rescaling of the terms?  (u, v, w) -> (a u, b v, -(a+b) w) infinitesimally
    pure = True
    for t in range(24):
        for f in range(3):
            vec, dv = terms[t][f], tang[3 * t + f]
            k = max(range(8), key=lambda i: abs(vec[i]))
            lam = dv[k] / vec[k]
            if max(abs(dv[i] - lam * vec[i]) for i in range(8)) > Decimal('1e-30'):
                pure = False
    log('    centralizer generator moves x* (|D.x*| = %.3e) and not by rescaling: %s' % (nrm, not pure))
    return table


def jacobian_rows(S, xs):
    """The 512 x 576 Jacobian of (u_t, v_t, w_t)_t -> sum_t u_t v_t w_t at the terms of x*
    (double precision); column 24 t + 8 f + i is coordinate i of factor f of term t."""
    z = full_point(S, xs)
    terms = [tuple([float(c) for c in vec] for vec in t) for t in term_vectors(S, z)]
    M = []
    for a in range(8):
        for b in range(8):
            for c in range(8):
                row = []
                for (u, v, w) in terms:
                    du, dv, dw = [0.0] * 8, [0.0] * 8, [0.0] * 8
                    du[a] = v[b] * w[c]
                    dv[b] = u[a] * w[c]
                    dw[c] = u[a] * v[b]
                    row += du + dv + dw
                M.append(row)
    return M


def float_rank(vectors, tol=1e-8):
    """Numerical rank of float vectors: elimination with complete pivoting, stopped when the
    largest remaining entry is below tol times the largest entry."""
    M = [list(v) for v in vectors]
    scale = max(abs(x) for r in M for x in r)
    rank = 0
    while M:
        best, bi, bj = 0.0, None, None
        for i, r in enumerate(M):
            j = max(range(len(r)), key=lambda j: abs(r[j]))
            if abs(r[j]) > best:
                best, bi, bj = abs(r[j]), i, j
        if best <= tol * scale:
            break
        pr = M.pop(bi)
        p = pr[bj]
        M = [[x - (r[bj] / p) * y for x, y in zip(r, pr)] if r[bj] else r for r in M]
        rank += 1
    return rank


def float_nullspace(A, tol=1e-9):
    """Basis of the numerical kernel of the float matrix A (reduced row echelon form with
    complete pivoting)."""
    M = [list(r) for r in A]
    n = len(M[0])
    scale = max(abs(x) for r in M for x in r)
    piv, pset, row = [], set(), 0
    while row < len(M):
        best, bi, bj = 0.0, None, None
        for i in range(row, len(M)):
            for j in range(n):
                if j not in pset and abs(M[i][j]) > best:
                    best, bi, bj = abs(M[i][j]), i, j
        if best <= tol * scale:
            break
        M[row], M[bi] = M[bi], M[row]
        p = M[row][bj]
        M[row] = [x / p for x in M[row]]
        for k in range(len(M)):
            if k != row and M[k][bj]:
                f = M[k][bj]
                M[k] = [x - f * y for x, y in zip(M[k], M[row])]
        piv.append(bj)
        pset.add(bj)
        row += 1
    basis = []
    for fj in (j for j in range(n) if j not in pset):
        v = [0.0] * n
        v[fj] = 1.0
        for r, pc in enumerate(piv):
            v[pc] = -M[r][fj]
        basis.append(v)
    return basis


def tangent_section(S, xs, log=print):
    """Known directions in the kernel of the 512 x 576 Jacobian at x*: rescalings of the
    factors of each term (48), the Lie algebra of G2 acting on all factors (14), and the
    tangent space of the S3 family itself (kernel of the 88 x 108 Jacobian, pushed
    forward to the 576 term coordinates)."""
    z = full_point(S, xs)
    zf = [float(t) for t in z]
    X = [[float(c) for vec in t for c in vec] for t in term_vectors(S, z)]   # 24 x 24
    def vec576(blocks):
        out = []
        for b in blocks:
            out += b
        return out
    sc = []
    for t in range(24):
        for f1 in (0, 1):
            blocks = [[0.0] * 24 for _ in range(24)]
            blocks[t][8 * f1:8 * f1 + 8] = X[t][8 * f1:8 * f1 + 8]
            blocks[t][16:24] = [-x for x in X[t][16:24]]
            sc.append(vec576(blocks))
    T = S.T
    eqs = []
    for a in range(8):
        for b in range(8):
            for c in range(8):
                row = [0] * 64
                for k in range(8):
                    if T[a][b][k]:
                        row[c * 8 + k] += T[a][b][k]
                for k in range(8):
                    row[k * 8 + a] -= T[k][b][c]
                    row[k * 8 + b] -= T[a][k][c]
                eqs.append(row)
    der = nullspace_q(eqs, 64)
    g2 = []
    for dv in der:
        Dm = [[float(dv[i * 8 + j]) for j in range(8)] for i in range(8)]
        blocks = []
        for t in range(24):
            blk = []
            for f in range(3):
                x = X[t][8 * f:8 * f + 8]
                blk += [sum(Dm[i][j] * x[j] for j in range(8)) for i in range(8)]
            blocks.append(blk)
        g2.append(vec576(blocks))
    # the 88 representative polynomials as functions of all 108 parameters
    J108 = []
    for abc in S.reps:
        row = [0.0] * 108
        for m, c in S.P[abc].items():
            for pos, j in enumerate(m):
                prod = float(c)
                for q, i in enumerate(m):
                    if q != pos:
                        prod *= zf[i]
                row[j] += prod
        J108.append(row)
    ker = float_nullspace(J108)
    fam = []
    for dz in ker:
        blocks = []
        for tt in S.terms:
            blocks.append([0.0 if e is None else e[0] * dz[e[1]] for vec in tt for e in vec])
        fam.append(vec576(blocks))
    J = jacobian_rows(S, xs)
    res = max(abs(sum(a * b for a, b in zip(row, v))) for v in sc + g2 + fam for row in J)
    r1, r2, r3 = float_rank(sc), float_rank(sc + g2), float_rank(sc + g2 + fam)
    log('    S3 family: 88 x 108 Jacobian at x* has rank %d, so the family has dimension %d'
        % (108 - len(ker), len(ker)))
    log('    max |J v| over the %d generated vectors: %.1e' % (len(sc + g2 + fam), res))
    log('    rank of rescalings %d; + G2 (%d derivations) %d; + S3 family %d' % (r1, len(der), r2, r3))
    return r1, r2, r3


def jacobian_section(S, xs, log=print):
    """Numerical rank of the 512 x 576 Jacobian of the Brent map at the 24 terms of x*.

    Gaussian elimination with complete pivoting in double precision (x* is known
    to ~330 digits, so the entries are correctly rounded); the rank is read off
    the gap in the pivot sequence."""
    M = jacobian_rows(S, xs)
    nr, nc = len(M), len(M[0])
    pivots = []
    for k in range(nr):
        bi, bj, best = None, None, 0.0
        for i in range(k, nr):
            Mi = M[i]
            j = max(range(k, nc), key=lambda j: abs(Mi[j]))
            if abs(Mi[j]) > best:
                best, bi, bj = abs(Mi[j]), i, j
        pivots.append(best)
        if best == 0.0:
            break
        M[k], M[bi] = M[bi], M[k]
        for row in M:
            row[k], row[bj] = row[bj], row[k]
        pk = M[k]
        inv = 1.0 / pk[k]
        for i in range(k + 1, nr):
            f = M[i][k] * inv
            if f:
                Mi = M[i]
                M[i] = Mi[:k] + [x - f * y for x, y in zip(Mi[k:], pk[k:])]
    gaps = [(pivots[i] / pivots[i + 1], i + 1) for i in range(len(pivots) - 1) if pivots[i + 1] > 0]
    big = max(gaps) if gaps else (0, len(pivots))
    rank = big[1] if big[0] > 1e6 else len([p for p in pivots if p > 0])
    log('    pivots %d..%d: %s' % (rank - 3, rank + 2, ['%.2e' % p for p in pivots[rank - 3:rank + 3]]))
    log('    numerical rank of the 512 x 576 Jacobian at x* = %d (largest pivot ratio %.1e at position %d)'
        % (rank, big[0], big[1]))
    log('    so x* is a critical point of the Brent map, and its kernel (dimension 576 - %d = %d)'
        % (rank, 576 - rank))
    log('    bounds the local dimension of the set of rank-24 decompositions at x* from above')
    return rank


def main():
    which = set(sys.argv[1:]) or {'polish', 'pslq', 'reps', 'blocks', 'jacobian', 'tangent'}
    cert = os.path.join(HERE, 'data', 'oct_r24_s3_krawczyk.cert.txt')
    if not os.path.exists(cert):
        cert = os.path.join(HERE, 'oct_r24_s3_krawczyk.cert.txt')
    S = V.load_system(cert, log=lambda *a: None)
    print('== polish')
    xs = polish(S)
    os.makedirs(os.path.join(HERE, 'data'), exist_ok=True)
    err = write_xstar(S, xs, os.path.join(HERE, 'data', 'oct_r24_xstar.txt'))
    print('    wrote data/oct_r24_xstar.txt; max |sum_t u_t v_t w_t - T_O| at x* = %.3e' % err)
    if 'pslq' in which:
        print('== pslq')
        t0 = time.time()
        procs = int(os.environ.get('PSLQ_PROCS', '1'))
        xs_hi = polish(S, log=lambda *a: None, prec=700)
        found, worst = run_pslq(xs_hi, degree=12, digits=600, procs=procs)
        print('    PSLQ, 600 digits, degree <= 12, all 88 free coordinates: %d candidate relations;'
              % len(found))
        print('    for each coordinate, every integer polynomial of degree <= 12 vanishing at it')
        print('    has coefficient vector of Euclidean norm >= %.3e  (%.0f s)' % (worst, time.time() - t0))
    Dm = None
    if 'reps' in which or 'blocks' in which:
        print('== reps')
        counts, Dm = reps_section(S)
    if 'blocks' in which:
        print('== blocks')
        blocks_section(S, xs, Dm)
    if 'jacobian' in which or 'tangent' in which:
        print('== jacobian')
        rank = jacobian_section(S, xs)
    if 'tangent' in which:
        print('== tangent')
        r1, r2, r3 = tangent_section(S, xs)
        print('    kernel dimension %d = %d (rescalings) + %d (G2) + %d (S3 family) + %d (not explained);'
              % (576 - rank, r1, r2 - r1, r3 - r2, 576 - rank - r3))
        print('    the orbits of the S3 family under rescalings and G2 give local dimension >= %d' % r3)


if __name__ == '__main__':
    main()
