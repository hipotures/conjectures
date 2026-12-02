#!/usr/bin/env python3
"""Independent exact check of the certificate for R_R(T_O) <= 24.

Standard library only; every quantity that enters a proof step is an exact
integer or fractions.Fraction (no floating point, floats only for printing).

Steps
  1. Build the octonion structure tensor T by Cayley-Dickson doubling, in two
     independent ways (list recursion, and a literal transcription of the
     Lean definition `OctonionMM.cdMul`), and check unit, alternativity and
     the Hurwitz identity N(xy) = N(x) N(y) as polynomial identities.
  2. Find an explicit signed-permutation isomorphism to Baez's Fano-plane
     convention e_i e_{i+1} = e_{i+3}.
  3. Check that P3, P2 are automorphisms generating a group of order 6 (S3).
  4. Build the 24 symbolic rank-one terms of the S3 ansatz (108 variables),
     expand all 512 Brent polynomials in Z[x_0..x_107] and check that each is
     identically 0 or identically +-(one of 88 representatives).
  5. Krawczyk test in exact rationals: kappa = ||I - Y J(x0)||_inf,
     omega >= sup_{z in box} ||Y (J(z) - J(x0))||_inf, K = kappa + omega < 1,
     eta = ||Y F(x0)||_inf <= (1 - K) r.
  6. No rank-one term vanishes on the box; full 512 residual at x0.
  7. If the Lean module lean/OctonionMM/OctR24.lean is present (it is in the
     repository), read its data as text and check that it is this certificate
     and this reduction: P3, P2, the representatives, the zero triples, the
     class table, x0, the free coordinates, the packed tables and Y; then
     recompute kappaNum, omegaNum, etaNum exactly as the Lean definitions do
     and compare them with the values the kernel checks. Finally check that
     kappa and eta of step 5, computed from this program's own derivatives,
     are exactly kappaNum / 2^68 and etaNum / 2^94.

Usage:  python3 verify.py [CERT] [LEAN]
"""
import itertools
import os
import re
import sys
from fractions import Fraction

# ---------------------------------------------------------------------------
# 1. The octonion tensor
# ---------------------------------------------------------------------------

def cd_conj(x):
    return [x[0]] + [-t for t in x[1:]]


def cd_mul(x, y):
    """Cayley-Dickson product (a,b)(c,d) = (ac - conj(d) b, d a + b conj(c))."""
    n = len(x)
    if n == 1:
        return [x[0] * y[0]]
    h = n // 2
    a, b, c, d = x[:h], x[h:], y[:h], y[h:]
    p, q = cd_mul(a, c), cd_mul(cd_conj(d), b)
    s, t = cd_mul(d, a), cd_mul(b, cd_conj(c))
    return [p[i] - q[i] for i in range(h)] + [s[i] + t[i] for i in range(h)]


def lean_cdmul(k, x, y, i):
    """Literal transcription of `OctonionMM.cdMul` (x, y : Nat -> Int)."""
    if k == 0:
        return x(0) * y(0) if i == 0 else 0
    h = 2 ** (k - 1)
    def conj(f):
        return lambda j: f(0) if j == 0 else -f(j)
    b = lambda j: x(j + h)
    d = lambda j: y(j + h)
    if i < h:
        return lean_cdmul(k - 1, x, y, i) - lean_cdmul(k - 1, conj(d), b, i)
    if i < 2 * h:
        return lean_cdmul(k - 1, d, x, i - h) + lean_cdmul(k - 1, b, conj(y), i - h)
    return 0


def basis(i, n=8):
    return [1 if j == i else 0 for j in range(n)]


def octonion_tensor():
    T = [[cd_mul(basis(a), basis(b)) for b in range(8)] for a in range(8)]
    for a in range(8):
        for b in range(8):
            ea = lambda j, a=a: 1 if j == a else 0
            eb = lambda j, b=b: 1 if j == b else 0
            for c in range(8):
                assert lean_cdmul(3, ea, eb, c) == T[a][b][c], "Lean transcription differs"
    return T


def poly_mul(p, q):
    r = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = tuple(sorted(m1 + m2))
            r[m] = r.get(m, 0) + c1 * c2
    return {m: c for m, c in r.items() if c}


def poly_add(p, q, s=1):
    r = dict(p)
    for m, c in q.items():
        r[m] = r.get(m, 0) + s * c
    return {m: c for m, c in r.items() if c}


def sym_product(T, X, Y):
    """Coordinates of X*Y for symbolic vectors (lists of polynomials)."""
    out = []
    for c in range(8):
        acc = {}
        for a in range(8):
            for b in range(8):
                if T[a][b][c] and X[a] and Y[b]:
                    acc = poly_add(acc, poly_mul(X[a], Y[b]), T[a][b][c])
        out.append(acc)
    return out


def check_octonion_axioms(T):
    nz = sum(1 for a in range(8) for b in range(8) for c in range(8) if T[a][b][c])
    assert nz == 64 and all(T[a][b][c] in (-1, 0, 1) for a in range(8) for b in range(8) for c in range(8))
    for a in range(8):
        for c in range(8):
            assert T[0][a][c] == T[a][0][c] == (1 if a == c else 0), "e0 is not the unit"
    for a in range(1, 8):
        assert T[a][a][0] == -1
    # e_a e_b = +- e_{a xor b}
    for a in range(8):
        for b in range(8):
            assert [c for c in range(8) if T[a][b][c]] == [a ^ b]
    X = [{('x%d' % i,): 1} for i in range(8)]
    Y = [{('y%d' % i,): 1} for i in range(8)]
    XY = sym_product(T, X, Y)
    # Hurwitz: N(xy) = N(x) N(y) as polynomials (all 8^4 quartic coefficients)
    lhs = {}
    for c in range(8):
        lhs = poly_add(lhs, poly_mul(XY[c], XY[c]))
    nx = {('x%d' % i, 'x%d' % i): 1 for i in range(8)}
    ny = {('y%d' % i, 'y%d' % i): 1 for i in range(8)}
    rhs = poly_mul(nx, ny)
    assert lhs == rhs, "Hurwitz identity fails"
    # alternativity: x(xy) = (xx)y and (yx)x = y(xx)
    XX = sym_product(T, X, X)
    assert sym_product(T, X, XY) == sym_product(T, XX, Y), "left alternativity fails"
    YX = sym_product(T, Y, X)
    assert sym_product(T, YX, X) == sym_product(T, Y, XX), "right alternativity fails"
    # non-commutative and non-associative
    assert T[1][2] != T[2][1]
    E = [basis(i) for i in range(8)]
    assert cd_mul(cd_mul(E[1], E[2]), E[4]) != cd_mul(E[1], cd_mul(E[2], E[4]))
    return len(lhs)


# ---------------------------------------------------------------------------
# 2. Baez's Fano-plane convention
# ---------------------------------------------------------------------------

def baez_tensor():
    """Baez (2002): e_i e_{i+1} = e_{i+3}, indices 1..7 mod 7."""
    T = [[[0] * 8 for _ in range(8)] for _ in range(8)]
    for a in range(8):
        T[0][a][a] = T[a][0][a] = 1
    for a in range(1, 8):
        T[a][a][0] = -1
    norm = lambda i: (i - 1) % 7 + 1
    for i in range(1, 8):
        a, b, c = norm(i), norm(i + 1), norm(i + 3)
        for (p, q, r) in ((a, b, c), (b, c, a), (c, a, b)):
            T[p][q][r] = 1
            T[q][p][r] = -1
    return T


def find_signed_iso(T, S):
    """Signed permutation phi(e_i) = s_i f_{pi(i)} with phi(e_a e_b) = phi(e_a) phi(e_b)."""
    for perm in itertools.permutations(range(1, 8)):
        pi = (0,) + perm
        for signs in itertools.product((1, -1), repeat=7):
            s = (1,) + signs
            ok = True
            for a in range(1, 8):
                for b in range(1, 8):
                    if a == b:
                        continue
                    c = a ^ b
                    if T[a][b][c] * s[c] != s[a] * s[b] * S[pi[a]][pi[b]][pi[c]]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                return pi, s
    return None


# ---------------------------------------------------------------------------
# 3. The group S3 < Aut(O)
# ---------------------------------------------------------------------------

def is_automorphism(T, g):
    pi, s = g
    return all(T[pi[a]][pi[b]][pi[c]] * s[a] * s[b] * s[c] == T[a][b][c]
               for a in range(8) for b in range(8) for c in range(8))


def compose(g, h):
    """(g h)(e_i) = g(h(e_i))."""
    (pg, sg), (ph, sh) = g, h
    return (tuple(pg[ph[i]] for i in range(8)), tuple(sh[i] * sg[ph[i]] for i in range(8)))


IDENTITY = (tuple(range(8)), (1,) * 8)


def group_closure(gens):
    G = {IDENTITY}
    frontier = [IDENTITY]
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = compose(g, x)
                if y not in G:
                    G.add(y)
                    new.append(y)
        frontier = new
    return G


def apply_vec(g, v):
    """g acting on a vector of coordinates: (g v)_{pi(i)} = s_i v_i."""
    pi, s = g
    out = [None] * 8
    for i in range(8):
        out[pi[i]] = None if v[i] is None else (s[i] * v[i][0], v[i][1])
    return out


# ---------------------------------------------------------------------------
# 4. The S3 ansatz and the 512 -> 88 reduction
# ---------------------------------------------------------------------------
# A symbolic coordinate is None (zero) or (sign, variable index).

FIX_P3 = [  # basis of Fix(P3) used for the fixed terms: e0, e1, e2+e4+e6, e3+e5-e7
    {0: 1}, {1: 1}, {2: 1, 4: 1, 6: 1}, {3: 1, 5: 1, 7: -1}]


def fixed_factor(base):
    v = [None] * 8
    for k, comb in enumerate(FIX_P3):
        for i, s in comb.items():
            v[i] = (s, base + k)
    return v


def ansatz_terms(P3, P2, G):
    terms = []  # (u, v, w) symbolic
    for k in range(3):
        base = 12 * k
        t = (fixed_factor(base), fixed_factor(base + 4), fixed_factor(base + 8))
        for x in t:  # P3 fixes each factor
            assert apply_vec(P3, x) == x
        terms.append(t)
        terms.append(tuple(apply_vec(P2, x) for x in t))
    for k in range(3):
        base = 36 + 24 * k
        t = tuple([(1, base + 8 * f + i) for i in range(8)] for f in range(3))
        for g in sorted(G):
            terms.append(tuple(apply_vec(g, x) for x in t))
    return terms


def brent_polys(T, terms):
    """B_abc = sum_t u_t[a] v_t[b] w_t[c] - T_abc as dict: sorted var tuple -> int."""
    P = {}
    for a in range(8):
        for b in range(8):
            for c in range(8):
                p = {}
                for (u, v, w) in terms:
                    if u[a] and v[b] and w[c]:
                        m = tuple(sorted((u[a][1], v[b][1], w[c][1])))
                        p[m] = p.get(m, 0) + u[a][0] * v[b][0] * w[c][0]
                if T[a][b][c]:
                    p[()] = p.get((), 0) - T[a][b][c]
                P[(a, b, c)] = {m: q for m, q in p.items() if q}
    return P


def reduce_512(P):
    """Classify the 512 polynomials: 0, or +-(a representative)."""
    zero, reps, cls = [], [], {}
    key = lambda p: tuple(sorted(p.items()))
    neg = lambda p: {m: -q for m, q in p.items()}
    index = {}
    for abc in sorted(P):
        p = P[abc]
        if not p:
            zero.append(abc)
            continue
        kp, kn = key(p), key(neg(p))
        if kp in index:
            cls[abc] = (index[kp], 1)
        elif kn in index:
            cls[abc] = (index[kn], -1)
        else:
            index[kp] = len(reps)
            reps.append(abc)
            cls[abc] = (len(reps) - 1, 1)
    return zero, reps, cls


# ---------------------------------------------------------------------------
# 5. Exact Krawczyk test
# ---------------------------------------------------------------------------

def read_cert(path):
    mask, x0, Y, meta = None, None, {}, {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('#'):
                for tok in line[1:].split():
                    if tok.startswith('shift_') and '=' in tok:
                        k, v = tok.split('=')
                        meta[k] = int(v)
                continue
            key, _, val = line.partition(':')
            if key == 'FREE_MASK':
                mask = val.strip()
            elif key == 'X0_NUM':
                x0 = [int(t) for t in val.split(',')]
            elif key.startswith('Y'):
                Y[int(key[1:])] = [int(t) for t in val.split(',')]
    n = len(Y)
    return mask, x0, [Y[i] for i in range(n)], meta


def evalpoly(p, z):
    s = Fraction(0)
    for m, c in p.items():
        t = Fraction(c)
        for i in m:
            t *= z[i]
        s += t
    return s


def deriv(p, j):
    """d/dx_j of a polynomial in sorted-tuple representation."""
    r = {}
    for m, c in p.items():
        e = m.count(j)
        if e:
            mm = list(m)
            mm.remove(j)
            mm = tuple(mm)
            r[mm] = r.get(mm, 0) + c * e
    return {m: c for m, c in r.items() if c}


def change_bound(p, absz, r):
    """sup over |h_i| <= r of |p(z+h) - p(z)| <= sum |c| (prod(|z_i|+r) - prod|z_i|)."""
    s = Fraction(0)
    for m, c in p.items():
        a, b = Fraction(1), Fraction(1)
        for i in m:
            a *= absz[i] + r
            b *= absz[i]
        s += abs(c) * (a - b)
    return s


def fmt(q):
    return '%.6e' % float(q)


P3 = ((0, 1, 4, 5, 6, 7, 2, 3), (1, 1, 1, 1, 1, -1, 1, -1))
P2 = ((0, 1, 2, 3, 6, 7, 4, 5), (1, 1, -1, -1, -1, 1, -1, 1))


class System:
    """Everything the checks need, built from scratch plus the certificate data."""


def load_system(cert, log=print):
    S = System()
    S.T = T = octonion_tensor()
    nq = check_octonion_axioms(T)
    log('[1] T_O by Cayley-Dickson doubling == Lean cdMul transcription; 64 entries +-1;')
    log('    unit e0, e_a e_b = +-e_(a xor b); alternativity x(xy) = (xx)y, (yx)x = y(xx)')
    log('    and the Hurwitz identity N(xy) = N(x)N(y) hold as polynomial identities')
    log('    (all 8^4 products expanded; %d monomials x_a^2 y_b^2 remain, coefficient 1)' % nq)

    S.iso = find_signed_iso(T, baez_tensor())
    assert S.iso is not None
    log('[2] signed isomorphism to Baez (f_i f_(i+1) = f_(i+3)): e_i -> s_i f_pi(i),')
    log('    pi = %s  s = %s' % (list(S.iso[0]), list(S.iso[1])))

    assert is_automorphism(T, P3) and is_automorphism(T, P2)
    P3sq = compose(P3, P3)
    assert P3 != IDENTITY and P3sq != IDENTITY and compose(P3, P3sq) == IDENTITY
    assert P2 != IDENTITY and compose(P2, P2) == IDENTITY
    assert compose(P2, compose(P3, P2)) == P3sq
    S.G = G = group_closure([P3, P2])
    assert len(G) == 6 and all(is_automorphism(T, g) for g in G)
    log('[3] P3, P2 are automorphisms; P3^3 = P2^2 = 1, P2 P3 P2 = P3^2; <P3,P2> has order 6')

    S.terms = terms = ansatz_terms(P3, P2, G)
    assert len(terms) == 24
    S.P = P = brent_polys(T, terms)
    S.zero, S.reps, S.cls = zero, reps, cls = reduce_512(P)
    assert len(zero) == 96 and len(reps) == 88 and len(cls) == 416
    assert all(len(set(m)) == len(m) for p in P.values() for m in p)  # multilinear
    log('[4] 512 Brent polynomials in Z[x0..x107]: %d identically 0, the other %d each'
        % (len(zero), len(cls)))
    log('    identically +-(one of %d distinct polynomials); all monomials squarefree' % len(reps))

    mask, x0num, Ynum, meta = read_cert(cert)
    S.sx, S.sy, S.sr = sx, sy, sr = meta['shift_x'], meta['shift_y'], meta['shift_r']
    assert len(mask) == 108 and len(x0num) == 108
    S.free = free = [i for i in range(108) if mask[i] == '1']
    S.pinned = pinned = [i for i in range(108) if mask[i] == '0']
    assert len(free) == 88 and len(Ynum) == 88 and all(len(row) == 88 for row in Ynum)
    S.z0 = z0 = [Fraction(v, 2 ** sx) for v in x0num]
    assert all(z0[i] in (0, 1) for i in pinned)
    log('    certificate: %d free, %d pinned (%d ones, %d zeros); x0 = p/2^%d, Y = q/2^%d, r = 2^-%d'
        % (len(free), len(pinned), sum(1 for i in pinned if z0[i] == 1),
           sum(1 for i in pinned if z0[i] == 0), sx, sy, sr))

    # substitute the pinned values: F_i as polynomials in the free variables (indices 0..87)
    S.pos = pos = {v: k for k, v in enumerate(free)}
    def restrict(p):
        q = {}
        for m, c in p.items():
            coef, mm = c, []
            for i in m:
                if i in pos:
                    mm.append(pos[i])
                else:
                    coef *= z0[i]
            if coef:
                mm = tuple(sorted(mm))
                q[mm] = q.get(mm, 0) + coef
        return {m: c for m, c in q.items() if c}
    F = [restrict(P[abc]) for abc in reps]
    assert all(c.denominator == 1 for p in F for c in map(Fraction, p.values()))
    S.x0 = x0 = [z0[i] for i in free]
    J0 = [[evalpoly(deriv(F[i], j), x0) for j in range(88)] for i in range(88)]
    S.Y = Y = [[Fraction(v, 2 ** sy) for v in row] for row in Ynum]

    # The certificate's equation order/sign convention is not documented in the file.
    # Read it off J0 * Y (close to a signed permutation if Y ~ J^-1 up to a relabelling);
    # whatever the result, the inequalities are then checked for this exact F.
    JY = [[sum(J0[i][k] * Y[k][j] for k in range(88)) for j in range(88)] for i in range(88)]
    order, signs = [None] * 88, [None] * 88
    for i in range(88):
        j = max(range(88), key=lambda j: abs(JY[i][j]))
        assert abs(abs(JY[i][j]) - 1) < Fraction(1, 10), 'Y does not invert J(x0) up to relabelling'
        order[j], signs[j] = i, (1 if JY[i][j] > 0 else -1)
    assert sorted(order) == list(range(88))
    S.F = [{m: signs[j] * c for m, c in F[order[j]].items()} for j in range(88)]
    S.eqs = [(reps[order[j]], signs[j]) for j in range(88)]
    S.canonical = (order == list(range(88)) and all(t == 1 for t in signs))
    log('    equation order of the certificate: %s' % (
        'canonical (first triple of each class in lexicographic order, sign +1)' if S.canonical
        else 'relabelled: %s' % list(zip(order, signs))))
    S.r = Fraction(1, 2 ** sr)
    return S


def krawczyk(F, x0, Y, r):
    """Exact Krawczyk quantities for F (list of polynomials), center x0, Y, radius r."""
    n = len(F)
    dF = [[deriv(F[i], j) for j in range(n)] for i in range(n)]
    J0 = [[evalpoly(dF[i][j], x0) for j in range(n)] for i in range(n)]
    YJ = [[sum(Y[i][k] * J0[k][j] for k in range(n) if J0[k][j]) for j in range(n)] for i in range(n)]
    kappa = max(sum(abs((1 if i == j else 0) - YJ[i][j]) for j in range(n)) for i in range(n))
    F0 = [evalpoly(F[i], x0) for i in range(n)]
    eta = max(abs(sum(Y[i][k] * F0[k] for k in range(n))) for i in range(n))
    absx = [abs(t) for t in x0]
    M = [[change_bound(dF[i][j], absx, r) for j in range(n)] for i in range(n)]
    omega = max(sum(sum(abs(Y[i][k]) * M[k][j] for k in range(n) if M[k][j]) for j in range(n))
                for i in range(n))
    return kappa, omega, eta


# ---------------------------------------------------------------------------
# 7. The Lean module checks this certificate
# ---------------------------------------------------------------------------

def lean_body(src, name):
    """The text of the declaration `name` up to the next blank or unindented line."""
    m = re.search(r'^(?:def|theorem) ' + re.escape(name) + r'\b(.*?)(?=\n\n|\n\S|\Z)', src,
                  re.S | re.M)
    assert m, 'no declaration %s in the Lean module' % name
    return m.group(1)


def lean_ints(text):
    return [int(t) for t in re.findall(r'-?\d+', text.split(':=', 1)[1])]


def digits(N, w, n, offset):
    out = []
    for _ in range(n):
        out.append(N % 2 ** w - offset)
        N //= 2 ** w
    assert N == 0
    return out


def lean_numbers(S, X, Ynum):
    """kappaNum, omegaNum, etaNum computed as in OctR24.lean: one monomial per term and
    index triple (not merged), x0 = X / 2^26, Y = Ynum / 2^16, radius 16 / 2^26 on the
    free coordinates."""
    rad = [16 if i in S.pos else 0 for i in range(108)]
    eqs = []
    for (a, b, c) in S.reps:
        eqs.append([(u[a][0] * v[b][0] * w[c][0], u[a][1], v[b][1], w[c][1])
                    for (u, v, w) in S.terms if u[a] and v[b] and w[c]])
    def occ(m):
        c, i, j, k = m
        return ((i, j, k), (j, i, k), (k, i, j))
    cols = [[0] * 88 for _ in range(88)]          # cols[v][k] = 2^52 dF_k/dz_v at x0
    M = [0] * 88
    for k, ms in enumerate(eqs):
        for m in ms:
            c = m[0]
            for (i, j, l) in occ(m):
                if i in S.pos:
                    cols[S.pos[i]][k] += c * X[j] * X[l]
                    M[k] += abs(c) * ((abs(X[j]) + rad[j]) * (abs(X[l]) + rad[l])
                                      - abs(X[j]) * abs(X[l]))
    F0 = [sum(c * X[i] * X[j] * X[l] for (c, i, j, l) in ms) - S.T[a][b][cc] * 2 ** 78
          for ms, (a, b, cc) in zip(eqs, S.reps)]
    dot = lambda x, y: sum(p * q for p, q in zip(x, y))
    kappa = max(sum(abs((2 ** 68 if i == j else 0) - dot(y, cols[j])) for j in range(88))
                for i, y in enumerate(Ynum))
    omega = max(dot([abs(t) for t in y], M) for y in Ynum)
    eta = max(abs(dot(y, F0)) for y in Ynum)
    return kappa, omega, eta


def check_lean(S, cert, path):
    src = open(path, encoding='utf-8').read()
    mask, X, Ynum, meta = read_cert(cert)
    for name, g in (('P3', P3), ('P2', P2)):
        v = lean_ints(lean_body(src, name))
        assert (tuple(v[:8]), tuple(v[8:])) == g, name
    triples = lambda v, n: [tuple(v[i:i + n]) for i in range(0, len(v), n)]
    assert triples(lean_ints(lean_body(src, 'reps')), 3) == S.reps
    assert triples(lean_ints(lean_body(src, 'zeroTriples')), 3) == S.zero
    table = triples(lean_ints(lean_body(src, 'classTable')), 5)
    assert {t[:3]: (t[3], t[4]) for t in table} == S.cls and len(table) == len(S.cls)
    assert lean_ints(lean_body(src, 'x0num')) == X
    assert lean_ints(lean_body(src, 'freeVars')) == S.free
    xp, = lean_ints(lean_body(src, 'x0packed'))
    assert digits(xp, 32, 108, 2 ** 31) == X
    pp, = lean_ints(lean_body(src, 'posPacked'))
    assert digits(pp, 8, 108, 0) == [S.pos.get(i, 88) for i in range(108)]
    assert [digits(N, 24, 88, 2 ** 23) for N in lean_ints(lean_body(src, 'Ypacked'))] == Ynum
    assert 'Ypacked.map (unpack 24 (2 ^ 23) 88)' in lean_body(src, 'Ynum')
    kappa, omega, eta = lean_numbers(S, X, Ynum)
    claimed = [int(re.search(r'^theorem %s_value : %sNum = (\d+) :=' % (n, n), src, re.M).group(1))
               for n in ('kappa', 'omega', 'eta')]
    assert claimed == [kappa, omega, eta], (claimed, [kappa, omega, eta])
    assert kappa + omega < 2 ** 68 and eta <= (2 ** 68 - kappa - omega) * 2 ** 4
    return kappa, omega, eta


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    cert = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'data', 'oct_r24_s3_krawczyk.cert.txt')
    S = load_system(cert)
    r = S.r
    kappa, omega, eta = krawczyk(S.F, S.x0, S.Y, r)
    K = kappa + omega
    print('[5] exact Krawczyk quantities on the box |x - x0|_inf <= r:')
    print('    kappa = ||I - Y J(x0)||_inf      = %s' % fmt(kappa))
    print('    omega >= sup ||Y(J(z) - J(x0))|| = %s' % fmt(omega))
    print('    K = kappa + omega               = %s  (< 1: %s)' % (fmt(K), K < 1))
    print('    eta = ||Y F(x0)||_inf            = %s' % fmt(eta))
    print('    (1 - K) r                       = %s  (eta <= (1-K) r: %s, margin %.2fx)'
          % (fmt((1 - K) * r), eta <= (1 - K) * r, float((1 - K) * r / eta)))
    assert kappa < 1 and K < 1 and eta <= (1 - K) * r

    # 6. every rank-one term is nonzero on the box; residual of all 512 at x0
    def factor_nonzero(x):
        for e in x:
            if e is None:
                continue
            i = e[1]
            if i in S.pos:
                if abs(S.z0[i]) > r:
                    return True
            elif S.z0[i] != 0:
                return True
        return False
    assert all(factor_nonzero(x) for t in S.terms for x in t)
    res = max(abs(evalpoly(S.P[abc], S.z0)) for abc in S.P)
    print('[6] all 24 terms are nonzero on the box (each factor has a coordinate bounded away from 0);')
    print('    max_abc |B_abc(x0)| over all 512 Brent equations = %s' % fmt(res))
    print('VERIFIED: T_O has a real decomposition with 24 rank-one terms, so R_R(T_O) <= 24.')

    lean = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
        here, '..', '..', 'lean', 'OctonionMM', 'OctR24.lean')
    if os.path.exists(lean):
        kn, on, en = check_lean(S, cert, lean)
        assert kappa * 2 ** 68 == kn and eta * 2 ** 94 == en
        print('[7] %s holds this certificate and this reduction (P3, P2,' % os.path.relpath(lean))
        print('    88 representatives, 96 zero triples, 416-entry class table, x0, free coordinates,')
        print('    packed tables, Y); its kernel-checked values kappaNum = %d,' % kn)
        print('    omegaNum = %d, etaNum = %d agree with this recomputation' % (on, en))
        print('    kappa and eta of step 5 are exactly kappaNum / 2^68 and etaNum / 2^94')
        print('    (K = %.6f, margin %.2fx)' % ((kn + on) / 2 ** 68, (2 ** 68 - kn - on) * 16 / en))
    else:
        print('[7] skipped: no Lean module at %s' % lean)


if __name__ == '__main__':
    main()
