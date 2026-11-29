//! `fmm verify-struct OP N FILE`: independent exact check of a structured scheme. The tensor is
//! built here from the matrix definition only; nothing from
//! fmm::scheme is used, so a bug in the search code cannot hide a wrong scheme.
//!
//! OP in ut, gt, st, kt, wt (packed X X^T, flip-cpd generator.py convention) or uu (U*V, both upper
//! triangular): T[alpha, beta, gamma] = sum over j of sign(alpha-entry (i,j)) * sign(beta-entry (k,j))
//! for i <= k, gamma = packed upper index of (i,k).
//! OP = oct (N ignored, use 8): octonion multiplication, T[i, j, k] = coordinate k of e_i e_j, with the
//! product built by Cayley-Dickson doubling (a, b)(c, d) = (ac - conj(d) b, da + b conj(c)) from the reals
//! (`cd_mul`), not from the sign table that the search uses.
//! Accepts fmm ZT text (+,-,0 strings), fmm rational `_q` text (comma-separated fractions, factors
//! split by `|`) and the published flip-cpd format (`m1 = (a1 - a2)(b3)`, `c1 = m1 + 2m3`, 1-based).

use std::collections::HashMap;
use std::ops::{Add, Mul, Neg};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Q {
    n: i128,
    d: i128,
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn ck(x: Option<i128>) -> i128 {
    x.expect("i128 overflow in exact rational arithmetic")
}

impl Q {
    const ZERO: Q = Q { n: 0, d: 1 };
    const ONE: Q = Q { n: 1, d: 1 };
    fn new(n: i128, d: i128) -> Q {
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Q { n: s * n / g, d: s * d / g }
    }
    fn parse(s: &str) -> Result<Q, String> {
        let s = s.trim();
        let (a, b) = s.split_once('/').unwrap_or((s, "1"));
        let n: i128 = a.trim().trim_start_matches('+').parse().map_err(|e| format!("bad number {s:?}: {e}"))?;
        let d: i128 = b.trim().parse().map_err(|e| format!("bad number {s:?}: {e}"))?;
        if d == 0 {
            return Err(format!("bad number {s:?}: zero denominator"));
        }
        Ok(Q::new(n, d))
    }
}

impl Add for Q {
    type Output = Q;
    fn add(self, o: Q) -> Q {
        let g = gcd(self.d, o.d);
        Q::new(ck(ck(self.n.checked_mul(o.d / g)).checked_add(ck(o.n.checked_mul(self.d / g)))), ck((self.d / g).checked_mul(o.d)))
    }
}

impl Neg for Q {
    type Output = Q;
    fn neg(self) -> Q {
        Q { n: -self.n, d: self.d }
    }
}

impl Mul for Q {
    type Output = Q;
    fn mul(self, o: Q) -> Q {
        let g1 = gcd(self.n, o.d).max(1);
        let g2 = gcd(o.n, self.d).max(1);
        Q::new(ck((self.n / g1).checked_mul(o.n / g2)), ck((self.d / g2).checked_mul(o.d / g1)))
    }
}

type Tensor = HashMap<(usize, usize, usize), Q>;

/// Packed index of the pair (i, j) in the upper triangle including the diagonal (row-major).
fn sym_idx(n: usize, i: usize, j: usize) -> usize {
    let (lo, hi) = (i.min(j), i.max(j));
    lo * (2 * n - lo - 1) / 2 + hi
}

/// (parameter index, sign) of entry (r, c) of the structured matrix X of kind g/u/s/w/k, or None when
/// structurally zero (flip-cpd generator.py convention).
fn pol(kind: u8, n: usize, r: usize, c: usize) -> Option<(usize, i128)> {
    let (lo, hi) = (r.min(c), r.max(c));
    match kind {
        b'g' => Some((r * n + c, 1)),
        b'u' => (c >= r).then(|| (sym_idx(n, r, c), 1)),
        b'l' => (c <= r).then(|| (sym_idx(n, lo, hi), 1)),
        b's' => Some((sym_idx(n, lo, hi), 1)),
        b'w' => Some((sym_idx(n, lo, hi), if r <= c { 1 } else { -1 })),
        _ => (r != c).then(|| (lo * (2 * n - lo - 1) / 2 + (hi - lo - 1), if r < c { 1 } else { -1 })),
    }
}

/// Cayley-Dickson product of two vectors of length 2^k over the integers:
/// (a, b)(c, d) = (ac - conj(d) b, da + b conj(c)), conj negating every coordinate but the first.
fn cd_mul(x: &[i128], y: &[i128]) -> Vec<i128> {
    let n = x.len();
    if n == 1 {
        return vec![x[0] * y[0]];
    }
    let h = n / 2;
    let (a, b) = x.split_at(h);
    let (c, d) = y.split_at(h);
    let conj = |v: &[i128]| -> Vec<i128> { v.iter().enumerate().map(|(i, &t)| if i == 0 { t } else { -t }).collect() };
    let (ac, db) = (cd_mul(a, c), cd_mul(&conj(d), b));
    let (da, bc) = (cd_mul(d, a), cd_mul(b, &conj(c)));
    ac.iter().zip(&db).map(|(p, q)| p - q).chain(da.iter().zip(&bc).map(|(p, q)| p + q)).collect()
}

fn build(op: &str, n: usize) -> Result<Tensor, String> {
    let sym = |i: usize, j: usize| sym_idx(n, i, j);
    let mut t: HashMap<(usize, usize, usize), i128> = HashMap::new();
    match op {
        "oct" => {
            let e = |i: usize| -> Vec<i128> { (0..8).map(|k| (k == i) as i128).collect() };
            for i in 0..8 {
                for j in 0..8 {
                    for (k, &v) in cd_mul(&e(i), &e(j)).iter().enumerate() {
                        if v != 0 {
                            t.insert((i, j, k), v);
                        }
                    }
                }
            }
        }
        "ut" | "gt" | "st" | "kt" | "wt" => {
            let kind = op.as_bytes()[0];
            let pol = |r: usize, c: usize| pol(kind, n, r, c);
            for i in 0..n {
                for k in i..n {
                    for j in 0..n {
                        if let (Some(pa), Some(pb)) = (pol(i, j), pol(k, j)) {
                            *t.entry((pa.0, pb.0, sym(i, k))).or_default() += pa.1 * pb.1;
                        }
                    }
                }
            }
        }
        "uu" => {
            for i in 0..n {
                for j in i..n {
                    for k in j..n {
                        *t.entry((sym(i, j), sym(j, k), sym(i, k))).or_default() += 1;
                    }
                }
            }
        }
        s if s.len() == 2 && s.bytes().all(|b| matches!(b, b'g' | b'u' | b'l' | b's' | b'k' | b'w')) => {
            let (ka, kb) = (s.as_bytes()[0], s.as_bytes()[1]);
            for i in 0..n {
                for j in 0..n {
                    if let Some((a, sa)) = pol(ka, n, i, j) {
                        for k in 0..n {
                            if let Some((b, sb)) = pol(kb, n, j, k) {
                                *t.entry((a, b, i * n + k)).or_default() += sa * sb;
                            }
                        }
                    }
                }
            }
        }
        _ => return Err(format!("unsupported op {op:?}")),
    }
    Ok(t.into_iter().filter(|e| e.1 != 0).map(|(k, v)| (k, Q::new(v, 1))).collect())
}

/// Signed terms of a linear form such as `1/2a1 - a3 + 2a10` (variable letter `var`, 1-based index).
fn linear(expr: &str, var: char, dim: usize) -> Result<Vec<Q>, String> {
    let mut v = vec![Q::ZERO; dim];
    let s: String = expr.chars().filter(|c| !c.is_whitespace()).collect();
    let mut start = 0;
    let bytes = s.as_bytes();
    for p in 1..=bytes.len() {
        if p == bytes.len() || ((bytes[p] == b'+' || bytes[p] == b'-') && bytes[p - 1] != b'/') {
            let term = &s[start..p];
            start = p;
            if term.is_empty() {
                continue;
            }
            let (sign, body) = match term.as_bytes()[0] {
                b'-' => (-1, &term[1..]),
                b'+' => (1, &term[1..]),
                _ => (1, term),
            };
            if body == "0" {
                continue;
            }
            let at = body.find(var).ok_or_else(|| format!("term {term:?} has no {var}"))?;
            let coef = if at == 0 { Q::ONE } else { Q::parse(&body[..at])? };
            let idx: usize = body[at + 1..].parse().map_err(|e| format!("term {term:?}: {e}"))?;
            if idx == 0 || idx > dim {
                return Err(format!("term {term:?}: index out of range 1..{dim}"));
            }
            let c = if sign < 0 { -coef } else { coef };
            v[idx - 1] = v[idx - 1] + c;
        }
    }
    Ok(v)
}

fn parse_published(text: &str, dims: [usize; 3]) -> Result<Vec<[Vec<Q>; 3]>, String> {
    let mut ms: Vec<(usize, Vec<Q>, Vec<Q>)> = Vec::new();
    let mut c_lines: Vec<(usize, &str)> = Vec::new();
    for line in text.lines() {
        let l = line.trim();
        let Some((lhs, rhs)) = l.split_once('=') else { continue };
        let lhs = lhs.trim();
        let num = |s: &str| s[1..].parse::<usize>().ok();
        if lhs.starts_with('m') && let Some(r) = num(lhs) {
            // `(A-form)(B-form)`: first group up to the first ')', second group up to the last ')'.
            let rhs = rhs.trim();
            let a_end = rhs.find(')').ok_or("missing ')'")?;
            let a = rhs[..a_end].trim().strip_prefix('(').ok_or("missing '('")?;
            let rest = rhs[a_end + 1..].trim();
            let b = rest.strip_prefix('(').and_then(|x| x.strip_suffix(')')).ok_or("bad second factor")?;
            ms.push((r, linear(a, 'a', dims[0])?, linear(b, 'b', dims[1])?));
        } else if lhs.starts_with('c') && let Some(g) = num(lhs) {
            c_lines.push((g, rhs));
        }
    }
    ms.sort_by_key(|m| m.0);
    let rank = ms.last().map_or(0, |m| m.0);
    let mut cs: HashMap<usize, Vec<Q>> = HashMap::new();
    for (g, rhs) in c_lines {
        cs.insert(g, linear(rhs, 'm', rank)?);
    }
    Ok(ms
        .into_iter()
        .map(|(r, a, b)| {
            let w = (0..dims[2]).map(|g| cs.get(&(g + 1)).and_then(|c| c.get(r - 1)).copied().unwrap_or(Q::ZERO)).collect();
            [a, b, w]
        })
        .collect())
}

fn parse_fmm(text: &str) -> Result<Vec<[Vec<Q>; 3]>, String> {
    let mut terms = Vec::new();
    for line in text.lines() {
        let l = line.trim();
        if l.is_empty() || l.starts_with('#') || l.starts_with("shape=") {
            continue;
        }
        let Some((_, rest)) = l.split_once(':') else { continue };
        let f: Vec<Vec<Q>> = if rest.contains('|') {
            rest.split('|').map(|s| s.trim().split(',').map(Q::parse).collect::<Result<_, _>>()).collect::<Result<_, _>>()?
        } else {
            rest.split_whitespace()
                .map(|s| {
                    s.chars()
                        .map(|ch| match ch {
                            '+' => Ok(Q::ONE),
                            '-' => Ok(-Q::ONE),
                            '0' => Ok(Q::ZERO),
                            _ => Err(format!("bad ZT character {ch:?}")),
                        })
                        .collect()
                })
                .collect::<Result<_, _>>()?
        };
        let [a, b, c]: [Vec<Q>; 3] = f.try_into().map_err(|_| format!("expected 3 factors: {l}"))?;
        terms.push([a, b, c]);
    }
    Ok(terms)
}

/// `fmm struct-symmetry OP N`: lists the signed-permutation symmetries of a structured tensor whose three
/// modes all have the packed pair basis {(x,y): x <= y} (ops st, ut, wt, uu). A candidate is
/// (sigma, pi, d): sigma permutes the three modes, pi permutes the matrix indices 0..n-1, d in {+-1}^n;
/// basis pair (x,y) maps to sorted(pi x, pi y) with sign d_x d_y in every mode. The candidate is a
/// symmetry when the transformed entry set equals the tensor exactly. Exhaustive: 6 * n! * 2^n candidates.
pub fn symmetry_main(args: &[String]) -> i32 {
    let [op, n] = args else {
        eprintln!("usage: fmm struct-symmetry OP N   (OP in st, ut, wt, uu)");
        return 2;
    };
    if !["st", "ut", "wt", "uu"].contains(&op.as_str()) {
        eprintln!("struct-symmetry: OP must be st, ut, wt or uu (all modes in the packed pair basis)");
        return 2;
    }
    let n: usize = match n.parse() {
        Ok(v) if (2..=7).contains(&v) => v,
        _ => {
            eprintln!("struct-symmetry: N must be 2..7");
            return 2;
        }
    };
    let t = match build(op, n) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("struct-symmetry: {e}");
            return 2;
        }
    };
    let sym = |i: usize, j: usize| {
        let (lo, hi) = (i.min(j), i.max(j));
        lo * (2 * n - lo - 1) / 2 + hi
    };
    let pairs: Vec<(usize, usize)> = (0..n).flat_map(|i| (i..n).map(move |j| (i, j))).collect();
    let entries: Vec<([usize; 3], i128)> = t.iter().map(|(&(a, b, c), q)| ([a, b, c], q.n)).collect();
    assert!(t.values().all(|q| q.d == 1), "tensor entries must be integers");
    let sigmas: [[usize; 3]; 6] = [[0, 1, 2], [1, 2, 0], [2, 0, 1], [1, 0, 2], [0, 2, 1], [2, 1, 0]];
    let names = ["id", "cyc(012)", "cyc(021)", "swap01", "swap12", "swap02"];
    // all permutations of 0..n
    let mut perms: Vec<Vec<usize>> = Vec::new();
    let mut p: Vec<usize> = (0..n).collect();
    loop {
        perms.push(p.clone());
        let Some(i) = (0..n - 1).rev().find(|&i| p[i] < p[i + 1]) else { break };
        let j = (i + 1..n).rev().find(|&j| p[j] > p[i]).unwrap();
        p.swap(i, j);
        p[i + 1..].reverse();
    }
    let mut found: Vec<(usize, Vec<usize>, u32)> = Vec::new();
    let mut count_by_sigma = [0usize; 6];
    let mut map = vec![(0usize, 0i128); pairs.len()];
    for perm in &perms {
        for dmask in 0u32..(1 << n) {
            let d = |x: usize| if dmask >> x & 1 == 1 { -1i128 } else { 1 };
            for (k, &(x, y)) in pairs.iter().enumerate() {
                map[k] = (sym(perm[x], perm[y]), d(x) * d(y));
            }
            for (si, s) in sigmas.iter().enumerate() {
                let ok = entries.iter().all(|(idx, v)| {
                    let mut new = [0usize; 3];
                    let mut sign = *v;
                    for m in 0..3 {
                        let (to, sg) = map[idx[m]];
                        new[s[m]] = to;
                        sign *= sg;
                    }
                    t.get(&(new[0], new[1], new[2])).is_some_and(|q| q.n == sign)
                });
                if ok {
                    count_by_sigma[si] += 1;
                    found.push((si, perm.clone(), dmask));
                }
            }
        }
    }
    let total = found.len();
    println!(
        "{op}{n}: nnz={} candidates={} symmetries={total} (as (sigma,pi,d) triples; d and -d act identically, so the acting group has order {})",
        entries.len(),
        6 * perms.len() * (1 << n),
        total / 2
    );
    for (si, name) in names.iter().enumerate() {
        println!("  sigma={name:9} count={}", count_by_sigma[si]);
    }
    let mut shown = 0;
    for (si, perm, dmask) in &found {
        if *dmask & 1 == 0 && !(perm.iter().enumerate().all(|(i, &v)| i == v) && *si == 0) && shown < 24 {
            let signs: String = (0..n).map(|x| if dmask >> x & 1 == 1 { '-' } else { '+' }).collect();
            println!("  example: sigma={} pi={:?} d={signs}", names[*si], perm);
            shown += 1;
        }
    }
    0
}

/// `fmm koszul-bound OP N [MAXDIM]`: Koszul-Young flattening lower bounds (Landsberg-Ottaviani) for the
/// border rank (hence the rank) over C of a structured tensor, or of the n x n matrix multiplication
/// tensor (OP = mm, sanity check: M_2 gives 6). Mode A is projected by a random integer map
/// phi: A -> C^(2p+1); the matrix T_A^{^p}: L^p C^(2p+1) (x) B* -> L^(p+1) C^(2p+1) (x) C has
/// rank <= R * binom(2p,p) for a tensor of rank R, so R >= ceil(rank / binom(2p,p)). The rank is computed
/// modulo the prime 4294967291; a rank mod p never exceeds the rank over Q, so the bound stays valid.
pub fn koszul_main(args: &[String]) -> i32 {
    if args.len() < 2 {
        eprintln!("usage: fmm koszul-bound OP N [MAXDIM]   (OP in ut, gt, st, kt, wt, uu, oct, mm)");
        return 2;
    }
    let op = args[0].as_str();
    let n: usize = args[1].parse().unwrap_or(0);
    let maxdim: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(3000);
    let ent: Vec<([usize; 3], i128)> = if op == "mm" {
        let mut v = Vec::new();
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    v.push(([i * n + j, j * n + k, k * n + i], 1));
                }
            }
        }
        v
    } else {
        match build(op, n) {
            Ok(t) => t.iter().map(|(&(a, b, c), q)| ([a, b, c], q.n)).collect(),
            Err(e) => {
                eprintln!("koszul-bound: {e}");
                return 2;
            }
        }
    };
    const P: u64 = 4_294_967_291;
    let md = |v: i128| (v.rem_euclid(P as i128)) as u64;
    let dims: Vec<usize> = (0..3).map(|m| ent.iter().map(|e| e.0[m] + 1).max().unwrap_or(0)).collect();
    let binom = |a: usize, b: usize| -> usize { (0..b).fold(1usize, |acc, i| acc * (a - i) / (i + 1)) };
    let mut rng: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut next = || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng % P
    };
    let mut best = 0usize;
    println!("{op}{n}: dims={dims:?} nnz={}", ent.len());
    for ma in 0..3 {
        let (mb, mc) = ((ma + 1) % 3, (ma + 2) % 3);
        let (da, db, dc) = (dims[ma], dims[mb], dims[mc]);
        let mut p = 0;
        while 2 * p + 1 <= da && binom(2 * p + 1, p) * db.max(dc) <= maxdim {
            let k = 2 * p + 1;
            let subs = |q: usize| -> Vec<u32> { (0u32..1 << k).filter(|s| s.count_ones() as usize == q).collect() };
            let (sp, sq) = (subs(p), subs(p + 1));
            let mut idx = vec![0usize; 1 << k];
            for (i, &s) in sq.iter().enumerate() {
                idx[s as usize] = i;
            }
            let mut rank = 0;
            for _trial in 0..2 {
                let phi: Vec<Vec<u64>> = (0..k).map(|_| (0..da).map(|_| next()).collect()).collect();
                let mut sl = vec![vec![0u64; db * dc]; k];
                for (e, v) in &ent {
                    let v = md(*v);
                    for j in 0..k {
                        let x = &mut sl[j][e[mb] * dc + e[mc]];
                        *x = (*x + phi[j][e[ma]] * v % P) % P;
                    }
                }
                let (rows, cols) = (sq.len() * dc, sp.len() * db);
                let mut m = vec![vec![0u64; cols]; rows];
                for (si, &s) in sp.iter().enumerate() {
                    for j in 0..k {
                        if s >> j & 1 == 1 {
                            continue;
                        }
                        let neg = (s & ((1 << j) - 1)).count_ones() % 2 == 1;
                        let t = idx[(s | 1 << j) as usize];
                        for b in 0..db {
                            for c in 0..dc {
                                let v = sl[j][b * dc + c];
                                let v = if neg { (P - v) % P } else { v };
                                let x = &mut m[t * dc + c][si * db + b];
                                *x = (*x + v) % P;
                            }
                        }
                    }
                }
                rank = rank.max(rank_mod(m, P));
            }
            let den = binom(2 * p, p);
            let bound = rank.div_ceil(den);
            best = best.max(bound);
            println!("  modeA={ma} p={p} matrix={}x{} rank={rank} /binom={den} -> bound {bound}", sq.len() * dc, sp.len() * db);
            p += 1;
        }
    }
    println!("{op}{n}: best Koszul-Young lower bound (border rank over C) = {best}");
    0
}

fn rank_mod(mut m: Vec<Vec<u64>>, p: u64) -> usize {
    let pw = |mut b: u64, mut e: u64| {
        let mut r = 1u64;
        while e > 0 {
            if e & 1 == 1 {
                r = r * b % p;
            }
            b = b * b % p;
            e >>= 1;
        }
        r
    };
    let (rows, cols) = (m.len(), m.first().map_or(0, |r| r.len()));
    let mut r = 0;
    for c in 0..cols {
        let Some(piv) = (r..rows).find(|&i| m[i][c] != 0) else { continue };
        m.swap(r, piv);
        let inv = pw(m[r][c], p - 2);
        let prow: Vec<u64> = m[r].iter().map(|&x| x * inv % p).collect();
        for i in r + 1..rows {
            let f = m[i][c];
            if f != 0 {
                for (x, &y) in m[i][c..].iter_mut().zip(&prow[c..]) {
                    *x = (*x + (p - f) * y) % p;
                }
            }
        }
        r += 1;
        if r == rows {
            break;
        }
    }
    r
}

fn kind_dim(k: u8, n: usize) -> usize {
    match k {
        b'g' => n * n,
        b'k' => n * (n - 1) / 2,
        _ => n * (n + 1) / 2,
    }
}

fn mode_dims(op: &str, n: usize) -> [usize; 3] {
    let s = n * (n + 1) / 2;
    let b = op.as_bytes();
    if op == "oct" {
        [8, 8, 8]
    } else if op == "uu" {
        [s, s, s]
    } else if b.len() == 2 && b[1] == b't' {
        let d = kind_dim(b[0], n);
        [d, d, s]
    } else if b.len() == 2 {
        [kind_dim(b[0], n), kind_dim(b[1], n), n * n]
    } else {
        [s, s, s]
    }
}

/// Parses an fmm (ZT or `_q`) or published flip-cpd scheme text into rank-one terms [u, v, w].
fn load_terms(op: &str, n: usize, text: &str) -> Result<Vec<[Vec<Q>; 3]>, String> {
    let published = text.lines().any(|l| {
        let l = l.trim_start();
        l.starts_with("m1") && l[2..].trim_start().starts_with('=')
    });
    if published { parse_published(text, mode_dims(op, n)) } else { parse_fmm(text) }
}

fn lcm(a: i128, b: i128) -> i128 {
    ck((a / gcd(a, b)).checked_mul(b))
}

/// `fmm emit-lean OP N SCHEME.txt NAME`: prints a Lean 4 module (core library only, no Mathlib) for the
/// `StructuredMM` library of github.com/hipotures/conjectures. Each rational term u (x) v (x) w is written
/// as c * U (x) V (x) W with integer U = du*u, V = dv*v, W = dw*w (du, dv, dw = lcm of the factor's
/// denominators) and c = D / (du*dv*dw), D = lcm over terms of du*dv*dw. The module states, and the kernel
/// checks by `decide`, that the sum of the terms equals D * T, where T (StructuredMM.Basic) is built from
/// the matrix definition alone. Nothing from this program enters the statement except the term list.
pub fn lean_main(args: &[String]) -> i32 {
    let [op, n, path, name] = args else {
        eprintln!("usage: fmm emit-lean OP N SCHEME.txt LEAN_NAME   (OP in st, ut, wt, kt, gt, uu, oct)");
        return 2;
    };
    let run = || -> Result<String, String> {
        let n: usize = n.parse().map_err(|e| format!("N: {e}"))?;
        let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let terms = load_terms(op, n, &text)?;
        let [da, db, dc] = mode_dims(op, n);
        for t in &terms {
            if t[0].len() != da || t[1].len() != db || t[2].len() != dc {
                return Err(format!("factor lengths {}/{}/{} do not match modes {da}/{db}/{dc}", t[0].len(), t[1].len(), t[2].len()));
            }
        }
        let oct = op == "oct";
        let (kind, tr) = match op.as_str() {
            "oct" => ("", false),
            "st" => (".symm", true),
            "ut" => (".upper", true),
            "uu" => (".upper", false),
            "wt" => (".skewDiag", true),
            "kt" => (".skew", true),
            "gt" => (".general", true),
            _ => return Err(format!("unsupported op {op:?}")),
        };
        let den = |f: &Vec<Q>| f.iter().fold(1i128, |acc, q| lcm(acc, q.d));
        let dens: Vec<[i128; 3]> = terms.iter().map(|t| [den(&t[0]), den(&t[1]), den(&t[2])]).collect();
        let d_all = dens.iter().fold(1i128, |acc, d| lcm(acc, ck(ck(d[0].checked_mul(d[1])).checked_mul(d[2]))));
        let sparse = |f: &Vec<Q>, d: i128| -> String {
            let e: Vec<String> = f
                .iter()
                .enumerate()
                .filter(|(_, q)| q.n != 0)
                .map(|(i, q)| format!("({i}, {})", ck(q.n.checked_mul(d / q.d))))
                .collect();
            format!("[{}]", e.join(", "))
        };
        let rank = terms.len();
        let file = std::path::Path::new(path).file_name().map_or(path.clone(), |f| f.to_string_lossy().into_owned());
        let ring = if d_all == 1 { "ℤ".to_string() } else { format!("ℤ[1/{d_all}]") };
        let lib = if oct { "OctonionMM" } else { "StructuredMM" };
        let label = if oct { op.to_string() } else { format!("{op}{n}") };
        // An F3 scheme (`# field=F3`, entries 0, 1, -1) is certified modulo 3 (`IsSchemeMod`).
        let f3 = oct && text.lines().any(|l| l.trim() == "# field=F3");
        if f3 && d_all != 1 {
            return Err("F3 scheme with denominators".into());
        }
        let what = if f3 {
            format!("# `{label}`: rank {rank} over 𝔽₃\n\nGenerated by `fmm emit-lean {op} {n} {file} {name}`.\nThe {rank} terms `c • u ⊗ v ⊗ w` below (entries 0, ±1) sum to `T` modulo 3 in every entry,\nso over 𝔽₃ the tensor `T` has rank at most {rank}. The kernel checks every entry.\n-/")
        } else {
            format!("# `{label}`: rank {rank} over {ring}\n\nGenerated by `fmm emit-lean {op} {n} {file} {name}`.\nThe sum of the {rank} integer terms `c • u ⊗ v ⊗ w` below equals `{d_all} • T`, so over ℚ\n`T = ∑ (c / {d_all}) • u ⊗ v ⊗ w` has rank at most {rank}. The kernel checks every entry.\n-/")
        };
        let targs = if oct { String::new() } else { format!("{n} {kind} {tr} ") };
        let (pred, suffix) = if f3 { (format!("IsSchemeMod {da} {db} {dc} 3"), "_mod3") } else { (format!("IsScheme {targs}{da} {db} {dc} {d_all}"), "") };
        let mut o = format!(
            "import {lib}.Basic\n\n/-!\n{what}\n\nnamespace {lib}\n\n/-- The {rank} terms `⟨c, u, v, w⟩` (sparse factors: `(index, coefficient)`). -/\ndef {name} : List Term := [\n"
        );
        let rows: Vec<String> = terms
            .iter()
            .zip(&dens)
            .map(|(t, d)| {
                let c = d_all / ck(ck(d[0].checked_mul(d[1])).checked_mul(d[2]));
                format!("  ⟨{c}, {}, {}, {}⟩", sparse(&t[0], d[0]), sparse(&t[1], d[1]), sparse(&t[2], d[2]))
            })
            .collect();
        o += &rows.join(",\n");
        // One kernel check per output entry gamma keeps the kernel's reduction cache (peak memory) small.
        o += "]\n\n";
        for g in 0..dc {
            o += &format!(
                "theorem {name}_out{g} : ∀ α, α < {da} → ∀ β, β < {db} →\n    {} := by decide +kernel\n\n",
                if f3 { format!("(eval {name} α β {g} - T α β {g}) % 3 = 0") } else { format!("eval {name} α β {g} = {d_all} * T {targs}α β {g}") }
            );
        }
        let cases: String = (0..dc).map(|g| format!("  | {g}, _ => exact {name}_out{g}\n")).collect();
        o += &format!(
            "theorem {name}_isScheme : {pred} {name} := by\n  refine ⟨by decide +kernel, ?_⟩\n  intro γ hγ\n  match γ, hγ with\n{cases}  | _ + {dc}, h => exact absurd h (by omega)\n\ntheorem"
        );
        o += &format!(
            " {label}_rank_le_{rank}{suffix} :\n    ∃ s : List Term, s.length = {rank} ∧ {pred} s :=\n  ⟨{name}, rfl, {name}_isScheme⟩\n\nend {lib}\n"
        );
        Ok(o)
    };
    match run() {
        Ok(s) => {
            print!("{s}");
            0
        }
        Err(e) => {
            eprintln!("emit-lean: {e}");
            2
        }
    }
}

/// `fmm to-f3 OP N SCHEME.txt`: converts a verified integer/3-adic-integral scheme (e.g. a published
/// flip-cpd file) into an `fmm` F3 scheme text (`0/+/-` mod 3) printed to stdout.
pub fn to_f3_main(args: &[String]) -> i32 {
    let [op, n, path] = args else {
        eprintln!("usage: fmm to-f3 OP N SCHEME.txt");
        return 2;
    };
    let run = || -> Result<String, String> {
        let n: usize = n.parse().map_err(|e| format!("N: {e}"))?;
        let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let terms = load_terms(op, n, &text)?;
        let mut o = format!("# name={op}{n}_pub_f3\n# rank={}\n# field=F3\nshape={op}{n}\n", terms.len());
        let mod3 = |q: Q| -> Result<char, String> {
            let d = q.d.rem_euclid(3);
            if d == 0 {
                return Err(format!("denominator {} divisible by 3", q.d));
            }
            let r = (q.n * d).rem_euclid(3); // d^-1 == d mod 3 for d in {1, 2}
            Ok(match r {
                0 => '0',
                1 => '+',
                _ => '-',
            })
        };
        for (i, t) in terms.iter().enumerate() {
            let mut parts = Vec::with_capacity(3);
            for f in t {
                let mut s = String::with_capacity(f.len());
                for &q in f {
                    s.push(mod3(q)?);
                }
                parts.push(s);
            }
            o.push_str(&format!("{i}: {} {} {}\n", parts[0], parts[1], parts[2]));
        }
        Ok(o)
    };
    match run() {
        Ok(s) => {
            print!("{s}");
            0
        }
        Err(e) => {
            eprintln!("to-f3: {e}");
            2
        }
    }
}

/// Returns 0 when the scheme matches the tensor, 1 otherwise (printed summary line as before).
pub fn main(args: &[String]) -> i32 {
    let [op, n, path] = args else {
        eprintln!("usage: fmm verify-struct OP N SCHEME.txt   (OP in ut, gt, st, kt, wt, uu, oct)");
        return 2;
    };
    let run = || -> Result<i32, String> {
        let n: usize = n.parse().map_err(|e| format!("N: {e}"))?;
        let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let terms = load_terms(op, n, &text)?;
        let want = build(op, n)?;
        let mut got: Tensor = HashMap::new();
        for [a, b, c] in &terms {
            let nz = |v: &Vec<Q>| v.iter().enumerate().filter(|x| !x.1.n.eq(&0)).map(|(i, &q)| (i, q)).collect::<Vec<_>>();
            let (ia, ib, ic) = (nz(a), nz(b), nz(c));
            for &(x, vx) in &ia {
                for &(y, vy) in &ib {
                    let p = vx * vy;
                    for &(z, vz) in &ic {
                        let e = got.entry((x, y, z)).or_insert(Q::ZERO);
                        *e = *e + p * vz;
                    }
                }
            }
        }
        got.retain(|_, v| v.n != 0);
        let keys: std::collections::HashSet<_> = got.keys().chain(want.keys()).collect();
        // `# field=F3` files are schemes over F3 (entries 0, 1, -1 read as integers): compare modulo 3.
        let f3 = text.lines().any(|l| l.trim() == "# field=F3");
        let differs = |a: Q, b: Q| if f3 { a.d != 1 || b.d != 1 || (a.n - b.n).rem_euclid(3) != 0 } else { a != b };
        let bad = keys.iter().filter(|k| differs(got.get(k).copied().unwrap_or(Q::ZERO), want.get(k).copied().unwrap_or(Q::ZERO))).count();
        let nnz: usize = terms.iter().flat_map(|t| t.iter()).map(|f| f.iter().filter(|q| q.n != 0).count()).sum();
        let mut dens: Vec<i128> = terms.iter().flat_map(|t| t.iter()).flat_map(|f| f.iter().map(|q| q.d)).collect();
        dens.sort_unstable();
        dens.dedup();
        let shown: Vec<String> = dens.iter().take(8).map(|d| d.to_string()).collect();
        println!(
            "{path}: op={op} n={n} rank={} nnz={nnz} denominators=[{}]{}{} mismatches={bad}",
            terms.len(),
            shown.join(", "),
            if dens.len() > 8 { "..." } else { "" },
            if f3 { " (compared modulo 3)" } else { "" }
        );
        Ok(if bad > 0 { 1 } else { 0 })
    };
    match run() {
        Ok(code) => code,
        Err(e) => {
            eprintln!("verify-struct: {e}");
            2
        }
    }
}

// ------------------------------------------------------------------------------------------------
// `fmm showcase-struct DATA_DIR OUT_DIR`: the README images of the structured-products paper in
// github.com/hipotures/conjectures (results/structured-matrix-products-n6). Ranks and the st6 term
// map are read from the scheme files in DATA_DIR and naive counts from the tensors built here; the
// previous values and lower bounds are the constants of Tables 1 and 2 of the paper. Colours follow
// the dark surface of the repository's other showcase images.

const BG: &str = "#191919";
const INK: &str = "#efefef";
const INK2: &str = "#9c9c9c";
const GRID: &str = "#383838";
const WELL: &str = "#262626";
const BLUE: &str = "#338ced";
const ORANGE: &str = "#e76624";
const AQUA: &str = "#00a888";

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

fn svg_open(w: f64, h: f64, title: &str) -> String {
    format!(
        "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}pt\" height=\"{h}pt\" viewBox=\"0 0 {w} {h}\" font-family=\"DejaVu Sans, Helvetica, Arial, sans-serif\">\n<title>{}</title>\n<rect width=\"{w}\" height=\"{h}\" fill=\"{BG}\"/>\n",
        esc(title)
    )
}

fn txt(x: f64, y: f64, size: f64, fill: &str, anchor: &str, s: &str) -> String {
    format!("<text x=\"{x:.1}\" y=\"{y:.1}\" font-size=\"{size}\" fill=\"{fill}\" text-anchor=\"{anchor}\">{}</text>\n", esc(s))
}

/// Horizontal bar from the baseline x0, square at the baseline and rounded (4 px) at the data end.
fn hbar(x0: f64, y: f64, w: f64, h: f64, fill: &str) -> String {
    let r = 4f64.min(h / 2.0).min(w);
    format!(
        "<path d=\"M{x0:.1},{y:.1} h{:.1} a{r},{r} 0 0 1 {r},{r} v{:.1} a{r},{r} 0 0 1 -{r},{r} h-{:.1} z\" fill=\"{fill}\"/>\n",
        w - r,
        h - 2.0 * r,
        w - r
    )
}

fn scheme_file(dir: &str, file: &str, op: &str, n: usize) -> Result<Vec<[Vec<Q>; 3]>, String> {
    let path = format!("{dir}/{file}");
    let text = std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?;
    load_terms(op, n, &text)
}

fn chart_bounds(dir: &str) -> Result<String, String> {
    // (label, op, n, file, ring, previous, previous note, best lower bound)
    let rows: [(&str, &str, usize, &str, &str, Option<u32>, u32); 6] = [
        ("st6", "st", 6, "st6_r56_q.scheme.txt", "ℤ[1/2]", Some(63), 35),
        ("wt6", "wt", 6, "wt6_r68_q.scheme.txt", "ℤ[1/14]", Some(77), 35),
        ("kt6", "kt", 6, "kt6_r57_q.scheme.txt", "ℤ", None, 26),
        ("ut6", "ut", 6, "ut6_r49_zt.scheme.txt", "{−1, 0, 1}", Some(50), 30),
        ("uu6", "uu", 6, "uu6_r50_zt.scheme.txt", "{−1, 0, 1}", Some(51), 36),
        ("wt5", "wt", 5, "wt5_r41_zt.scheme.txt", "{−1, 0, 1}; over ℚ 40 is known", Some(44), 24),
    ];
    let (w, h) = (504.0, 302.0);
    let (x0, x1, vmax) = (120.0, 470.0, 80.0);
    let sx = |v: f64| x0 + v / vmax * (x1 - x0);
    let (top, rh) = (62.0, 35.0);
    let mut o = svg_open(w, h, "Rank upper bounds for the six tensors");
    o += &txt(12.0, 20.0, 12.0, INK, "start", "Multiplications: previous schemes and this work");
    o += &hbar(12.0, 31.0, 14.0, 8.0, ORANGE);
    o += &txt(30.0, 38.5, 9.5, INK2, "start", "previous (n = 5: catalog; n = 6: announced)");
    o += &hbar(262.0, 31.0, 14.0, 8.0, BLUE);
    o += &txt(280.0, 38.5, 9.5, INK2, "start", "this work");
    o += &format!("<line x1=\"340\" y1=\"29\" x2=\"340\" y2=\"41\" stroke=\"{INK}\" stroke-width=\"1.5\" stroke-dasharray=\"3 2\"/>\n");
    o += &txt(346.0, 38.5, 9.5, INK2, "start", "best lower bound");
    let bottom = top + rh * rows.len() as f64;
    for t in (0..=80).step_by(20) {
        let x = sx(t as f64);
        o += &format!("<line x1=\"{x:.1}\" y1=\"{:.1}\" x2=\"{x:.1}\" y2=\"{bottom:.1}\" stroke=\"{GRID}\" stroke-width=\"1\"/>\n", top - 4.0);
        o += &txt(x, bottom + 12.0, 9.0, INK2, "middle", &t.to_string());
    }
    o += &txt((x0 + x1) / 2.0, bottom + 25.0, 9.0, INK2, "middle", "number of multiplications (tensor rank upper bound)");
    for (k, (label, op, n, file, ring, prev, lb)) in rows.iter().enumerate() {
        let y = top + rh * k as f64;
        let terms = scheme_file(dir, file, op, *n)?;
        let naive = build(op, *n)?.len();
        o += &txt(x0 - 8.0, y + 15.0, 11.0, INK, "end", label);
        o += &txt(x0 - 8.0, y + 27.0, 8.5, INK2, "end", &format!("naive {naive}"));
        match prev {
            Some(p) => {
                o += &hbar(x0, y + 4.0, sx(*p as f64) - x0, 11.0, ORANGE);
                o += &txt(sx(*p as f64) + 4.0, y + 13.0, 9.0, INK2, "start", &p.to_string());
            }
            None => o += &txt(x0 + 4.0, y + 13.0, 9.0, INK2, "start", "none published"),
        }
        let r = terms.len() as f64;
        o += &hbar(x0, y + 17.0, sx(r) - x0, 11.0, BLUE);
        o += &txt(sx(r) + 4.0, y + 26.0, 9.0, INK, "start", &format!("{} ({ring})", terms.len()));
        let xl = sx(*lb as f64);
        o += &format!("<line x1=\"{xl:.1}\" y1=\"{:.1}\" x2=\"{xl:.1}\" y2=\"{:.1}\" stroke=\"{INK}\" stroke-width=\"1.5\" stroke-dasharray=\"3 2\"/>\n", y + 1.0, y + 31.0);
    }
    o += "</svg>\n";
    Ok(o)
}

fn chart_st_family(dir: &str) -> Result<String, String> {
    let st6 = scheme_file(dir, "st6_r56_q.scheme.txt", "st", 6)?.len() as f64;
    let ns = [2usize, 3, 4, 5, 6];
    let upper = [4.0, 10.0, 20.0, 35.0, st6]; // n <= 5: catalog of Khoruzhii, Gelss, Pokutta (over Q)
    let lower: [(usize, f64); 4] = [(3, 9.0), (4, 16.0), (5, 24.0), (6, 35.0)]; // Koszul-Young, Table 2
    let mut naive = Vec::new();
    for &n in &ns {
        naive.push(build("st", n)?.len() as f64);
    }
    let binom = |n: usize| ((n + 2) * (n + 1) * n / 6) as f64;
    let (w, h) = (504.0, 302.0);
    let (x0, x1, y0, y1, vmax) = (48.0, 372.0, 62.0, 262.0, 130.0);
    let sx = |n: usize| x0 + (n - 2) as f64 / 4.0 * (x1 - x0);
    let sy = |v: f64| y1 - v / vmax * (y1 - y0);
    let mut o = svg_open(w, h, "The symmetric family st_n");
    o += &txt(12.0, 20.0, 12.0, INK, "start", "st\u{2099}: product of two symmetric n×n matrices (upper triangle)");
    o += &format!("<circle cx=\"18\" cy=\"35\" r=\"4\" fill=\"{BLUE}\"/>\n");
    o += &txt(26.0, 38.5, 9.5, INK2, "start", "best known scheme");
    o += &format!("<line x1=\"132\" y1=\"35\" x2=\"148\" y2=\"35\" stroke=\"{ORANGE}\" stroke-width=\"2\"/>\n");
    o += &txt(152.0, 38.5, 9.5, INK2, "start", "C(n+2, 3)");
    o += &format!("<circle cx=\"216\" cy=\"35\" r=\"3.5\" fill=\"none\" stroke=\"{INK2}\" stroke-width=\"1.5\"/>\n");
    o += &txt(224.0, 38.5, 9.5, INK2, "start", "naive");
    o += &format!("<circle cx=\"268\" cy=\"35\" r=\"4\" fill=\"{AQUA}\"/>\n");
    o += &txt(276.0, 38.5, 9.5, INK2, "start", "Koszul–Young lower bound");
    for t in (0..=125).step_by(25) {
        let y = sy(t as f64);
        o += &format!("<line x1=\"{x0}\" y1=\"{y:.1}\" x2=\"{x1}\" y2=\"{y:.1}\" stroke=\"{GRID}\" stroke-width=\"1\"/>\n");
        o += &txt(x0 - 6.0, y + 3.0, 9.0, INK2, "end", &t.to_string());
    }
    for &n in &ns {
        o += &txt(sx(n), y1 + 14.0, 9.0, INK2, "middle", &format!("n = {n}"));
    }
    let poly = |vals: &[(usize, f64)]| vals.iter().map(|&(n, v)| format!("{:.1},{:.1}", sx(n), sy(v))).collect::<Vec<_>>().join(" ");
    let nv: Vec<(usize, f64)> = ns.iter().copied().zip(naive.iter().copied()).collect();
    o += &format!("<polyline points=\"{}\" fill=\"none\" stroke=\"{INK2}\" stroke-width=\"1.5\"/>\n", poly(&nv));
    for &(n, v) in &nv {
        o += &format!("<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3.5\" fill=\"{BG}\" stroke=\"{INK2}\" stroke-width=\"1.5\"/>\n", sx(n), sy(v));
    }
    // Continuous curve x(x+1)(x+2)/6 for x in [2, 6], through the integer points C(n+2, 3).
    let curve: String = (0..=40)
        .map(|k| {
            let x = 2.0 + k as f64 / 10.0;
            format!("{:.1},{:.1}", x0 + k as f64 / 40.0 * (x1 - x0), sy(x * (x + 1.0) * (x + 2.0) / 6.0))
        })
        .collect::<Vec<_>>()
        .join(" ");
    o += &format!("<polyline points=\"{curve}\" fill=\"none\" stroke=\"{ORANGE}\" stroke-width=\"2\"/>\n");
    for &(n, v) in &lower {
        o += &format!("<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"4\" fill=\"{AQUA}\" stroke=\"{BG}\" stroke-width=\"2\"/>\n", sx(n), sy(v));
    }
    for (k, &n) in ns.iter().enumerate() {
        debug_assert_eq!(binom(n), upper[k]);
        let (x, y) = (sx(n), sy(upper[k]));
        o += &format!("<circle cx=\"{x:.1}\" cy=\"{y:.1}\" r=\"4.5\" fill=\"{BLUE}\" stroke=\"{BG}\" stroke-width=\"2\"/>\n");
        if (3..6).contains(&n) {
            o += &txt(x + 8.0, y + 13.0, 9.0, INK, "start", &format!("{}", upper[k]));
        }
    }
    let xl = x1 + 12.0;
    o += &txt(xl, sy(126.0) + 3.0, 9.0, INK2, "start", "naive 126");
    o += &txt(xl, sy(56.0) + 3.0, 9.0, INK, "start", "56 = C(8, 3), this work");
    o += &txt(xl, sy(35.0) + 3.0, 9.0, INK2, "start", "≥ 35 (lower bound)");
    o += &txt(xl, sy(56.0) + 15.0, 8.5, INK2, "start", "n ≤ 5: published catalog");
    o += "</svg>\n";
    Ok(o)
}

fn chart_st6_terms(dir: &str) -> Result<String, String> {
    let terms = scheme_file(dir, "st6_r56_q.scheme.txt", "st", 6)?;
    let (w, h) = (504.0, 340.0);
    let (left, top, pitch_x, pitch_y, gap) = (62.0, 52.0, 7.75, 4.0, 8.0);
    let mut o = svg_open(w, h, "The 56 products of the st6 scheme");
    o += &txt(12.0, 20.0, 12.0, INK, "start", &format!("st6: {} products m = (u·a)(v·b); entry γ of AB is Σ w[γ]·m", terms.len()));
    o += &format!("<rect x=\"12\" y=\"30\" width=\"9\" height=\"9\" fill=\"{BLUE}\"/>\n");
    o += &txt(25.0, 38.5, 9.5, INK2, "start", "positive coefficient");
    o += &format!("<rect x=\"128\" y=\"30\" width=\"9\" height=\"9\" fill=\"{ORANGE}\"/>\n");
    o += &txt(141.0, 38.5, 9.5, INK2, "start", "negative coefficient (magnitudes not shown)");
    let names = ["u: 21 entries of A", "v: 21 entries of B", "w: 21 entries of AB"];
    let ncols = terms.len() as f64;
    for (b, name) in names.iter().enumerate() {
        let by = top + b as f64 * (21.0 * pitch_y + gap);
        o += &format!("<rect x=\"{left}\" y=\"{by:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"{WELL}\"/>\n", ncols * pitch_x, 21.0 * pitch_y);
        let words: Vec<&str> = name.splitn(2, ": ").collect();
        o += &txt(left - 6.0, by + 21.0 * pitch_y / 2.0 - 1.0, 11.0, INK, "end", words[0]);
        o += &txt(left - 6.0, by + 21.0 * pitch_y / 2.0 + 10.0, 7.5, INK2, "end", words[1].trim_start_matches("21 entries of "));
        for (r, t) in terms.iter().enumerate() {
            for (i, q) in t[b].iter().enumerate() {
                if q.n == 0 {
                    continue;
                }
                let fill = if q.n > 0 { BLUE } else { ORANGE };
                o += &format!(
                    "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{fill}\"/>\n",
                    left + r as f64 * pitch_x + 0.5,
                    by + i as f64 * pitch_y + 0.5,
                    pitch_x - 1.0,
                    pitch_y - 1.0
                );
            }
        }
    }
    let bottom = top + 3.0 * 21.0 * pitch_y + 2.0 * gap;
    o += &txt(left + ncols * pitch_x / 2.0, bottom + 14.0, 9.0, INK2, "middle", &format!("product r = 1, …, {}", terms.len()));
    o += "</svg>\n";
    Ok(o)
}

pub fn showcase_main(args: &[String]) -> i32 {
    let [dir, out] = args else {
        eprintln!("usage: fmm showcase-struct DATA_DIR OUT_DIR");
        return 2;
    };
    let run = || -> Result<(), String> {
        std::fs::create_dir_all(out).map_err(|e| format!("{out}: {e}"))?;
        for (name, svg) in [("bounds.svg", chart_bounds(dir)?), ("st_family.svg", chart_st_family(dir)?), ("st6_terms.svg", chart_st6_terms(dir)?)] {
            let p = format!("{out}/{name}");
            std::fs::write(&p, svg).map_err(|e| format!("{p}: {e}"))?;
            println!("wrote {p}");
        }
        Ok(())
    };
    match run() {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("showcase-struct: {e}");
            2
        }
    }
}

// ------------------------------------------------------------------------------------------------
// `fmm showcase-oct DATA_DIR OUT_DIR`: the README images of the octonion paper in
// github.com/hipotures/conjectures (results/octonion-multiplication-rank-25). Ranks and the term map
// are read from the scheme files in DATA_DIR, the multiplication table from `cd_mul`; previous
// bounds are those cited in the paper.

const OCT25: &str = "oct_r25_z12.scheme.txt";
const OCT30: &str = "oct_r30_zt.scheme.txt";

fn chart_oct_bounds(dir: &str) -> Result<String, String> {
    let r25 = scheme_file(dir, OCT25, "oct", 8)?.len() as u32;
    let r30 = scheme_file(dir, OCT30, "oct", 8)?.len() as u32;
    let naive = build("oct", 8)?.len() as u32;
    // (label, note, rank, this work, explicit)
    let rows: [(&str, &str, u32, bool, bool); 5] = [
        ("naive", "8 × 8 products", naive, false, true),
        ("Cariow–Cariowa", "2015, explicit", 30, false, true),
        ("this work", "explicit over ℤ, coefficients 0, ±1", r30, true, true),
        ("Jain", "2026, exists over ℝ, not explicit", 25, false, false),
        ("this work", "explicit over ℤ[1/2]", r25, true, true),
    ];
    let (w, h) = (504.0, 272.0);
    let (x0, x1, vmax) = (196.0, 474.0, 70.0);
    let sx = |v: f64| x0 + v / vmax * (x1 - x0);
    let (top, rh) = (62.0, 30.0);
    let mut o = svg_open(w, h, "Upper and lower bounds for the rank of octonion multiplication");
    o += &txt(12.0, 20.0, 12.0, INK, "start", "Real multiplications for one octonion product");
    o += &hbar(12.0, 31.0, 14.0, 8.0, ORANGE);
    o += &txt(30.0, 38.5, 9.5, INK2, "start", "previous");
    o += &hbar(92.0, 31.0, 14.0, 8.0, BLUE);
    o += &txt(110.0, 38.5, 9.5, INK2, "start", "this work");
    o += &format!("<line x1=\"176\" y1=\"29\" x2=\"176\" y2=\"41\" stroke=\"{INK}\" stroke-width=\"1.5\" stroke-dasharray=\"3 2\"/>\n");
    o += &txt(182.0, 38.5, 9.5, INK2, "start", "lower bound 18 over ℝ (Jain 2026)");
    let bottom = top + rh * rows.len() as f64;
    for t in (0..=70).step_by(10) {
        let x = sx(t as f64);
        o += &format!("<line x1=\"{x:.1}\" y1=\"{:.1}\" x2=\"{x:.1}\" y2=\"{bottom:.1}\" stroke=\"{GRID}\" stroke-width=\"1\"/>\n", top - 4.0);
        o += &txt(x, bottom + 12.0, 9.0, INK2, "middle", &t.to_string());
    }
    o += &txt((x0 + x1) / 2.0, bottom + 25.0, 9.0, INK2, "middle", "tensor rank upper bound");
    for (k, (label, note, r, ours, explicit)) in rows.iter().enumerate() {
        let y = top + rh * k as f64;
        o += &txt(x0 - 8.0, y + 12.0, 11.0, INK, "end", label);
        o += &txt(x0 - 8.0, y + 23.0, 8.0, INK2, "end", note);
        let fill = if *ours { BLUE } else if *label == "naive" { INK2 } else { ORANGE };
        let bw = sx(*r as f64) - x0;
        if *explicit {
            o += &hbar(x0, y + 7.0, bw, 13.0, fill);
        } else {
            // Existence only: outlined bar.
            o += &format!(
                "<rect x=\"{x0:.1}\" y=\"{:.1}\" width=\"{bw:.1}\" height=\"12\" rx=\"3\" fill=\"none\" stroke=\"{fill}\" stroke-width=\"1.5\" stroke-dasharray=\"4 2\"/>\n",
                y + 7.5
            );
        }
        o += &txt(sx(*r as f64) + 5.0, y + 17.5, 10.0, if *ours { INK } else { INK2 }, "start", &r.to_string());
    }
    let xl = sx(18.0);
    o += &format!("<line x1=\"{xl:.1}\" y1=\"{:.1}\" x2=\"{xl:.1}\" y2=\"{bottom:.1}\" stroke=\"{INK}\" stroke-width=\"1.5\" stroke-dasharray=\"3 2\"/>\n", top - 4.0);
    o += "</svg>\n";
    Ok(o)
}

fn chart_oct_table() -> String {
    let e = |i: usize| -> Vec<i128> { (0..8).map(|k| (k == i) as i128).collect() };
    let (w, h) = (504.0, 300.0);
    let (left, top, c) = (60.0, 62.0, 26.0);
    let mut o = svg_open(w, h, "Octonion multiplication table");
    o += &txt(12.0, 20.0, 12.0, INK, "start", "The tensor: e_i · e_j = ± e_k (Cayley–Dickson doubling)");
    o += &format!("<rect x=\"12\" y=\"30\" width=\"9\" height=\"9\" fill=\"{BLUE}\"/>\n");
    o += &txt(25.0, 38.5, 9.5, INK2, "start", "+ e_k");
    o += &format!("<rect x=\"66\" y=\"30\" width=\"9\" height=\"9\" fill=\"{ORANGE}\"/>\n");
    o += &txt(79.0, 38.5, 9.5, INK2, "start", "− e_k (cell shows k)");
    for i in 0..8 {
        o += &txt(left - 8.0, top + c * i as f64 + c / 2.0 + 3.5, 10.0, INK2, "end", &format!("e{i}"));
        o += &txt(left + c * i as f64 + c / 2.0, top - 6.0, 10.0, INK2, "middle", &format!("e{i}"));
        for j in 0..8 {
            let p = cd_mul(&e(i), &e(j));
            let (k, v) = p.iter().enumerate().find(|x| *x.1 != 0).map(|(k, &v)| (k, v)).unwrap();
            let (x, y) = (left + c * j as f64, top + c * i as f64);
            let fill = if v > 0 { BLUE } else { ORANGE };
            o += &format!("<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" rx=\"2\" fill=\"{fill}\"/>\n", x + 1.0, y + 1.0, c - 2.0, c - 2.0);
            o += &txt(x + c / 2.0, y + c / 2.0 + 3.5, 10.0, BG, "middle", &k.to_string());
        }
    }
    o += &txt(left - 8.0, top + 8.0 * c + 16.0, 9.0, INK2, "end", "row · column");
    o += &txt(left + 8.0 * c + 14.0, top + 12.0, 9.0, INK2, "start", "e0 = 1; every other");
    o += &txt(left + 8.0 * c + 14.0, top + 24.0, 9.0, INK2, "start", "e_i squares to −1;");
    o += &txt(left + 8.0 * c + 14.0, top + 36.0, 9.0, INK2, "start", "k = i XOR j");
    o += "</svg>\n";
    o
}

fn chart_oct_terms(dir: &str) -> Result<String, String> {
    let terms = scheme_file(dir, OCT25, "oct", 8)?;
    let (w, h) = (504.0, 300.0);
    let (left, top, px, py, gap) = (96.0, 58.0, 15.0, 8.5, 10.0);
    let mut o = svg_open(w, h, "The 25 products of the rank-25 octonion scheme");
    o += &txt(12.0, 20.0, 12.0, INK, "start", &format!("{} products m = (u·x)(v·y); coordinate k of xy is Σ w[k]·m", terms.len()));
    let mut lx = 12.0;
    for (label, fill, op) in [("2", BLUE, 1.0), ("1", BLUE, 0.7), ("½", BLUE, 0.4), ("−½", ORANGE, 0.4), ("−1", ORANGE, 0.7), ("−2", ORANGE, 1.0)] {
        o += &format!("<rect x=\"{lx}\" y=\"30\" width=\"9\" height=\"9\" fill=\"{fill}\" fill-opacity=\"{op}\"/>\n");
        o += &txt(lx + 13.0, 38.5, 9.5, INK2, "start", label);
        lx += 40.0;
    }
    let names = ["u", "v", "w"];
    let notes = ["factor x", "factor y", "product xy"];
    let ncols = terms.len() as f64;
    for b in 0..3 {
        let by = top + b as f64 * (8.0 * py + gap);
        o += &format!("<rect x=\"{left}\" y=\"{by:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"{WELL}\"/>\n", ncols * px, 8.0 * py);
        o += &txt(left - 6.0, by + 4.0 * py - 1.0, 11.0, INK, "end", names[b]);
        o += &txt(left - 6.0, by + 4.0 * py + 10.0, 7.5, INK2, "end", notes[b]);
        for (r, t) in terms.iter().enumerate() {
            for (i, q) in t[b].iter().enumerate() {
                if q.n == 0 {
                    continue;
                }
                // Opacity by magnitude (Q is in lowest terms): 1/2, 1, 2 and more.
                let op = match (q.n.abs(), q.d) {
                    (1, 2) => 0.4,
                    (1, 1) => 0.7,
                    _ => 1.0,
                };
                let fill = if q.n > 0 { BLUE } else { ORANGE };
                o += &format!(
                    "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{fill}\" fill-opacity=\"{op}\"/>\n",
                    left + r as f64 * px + 0.5,
                    by + i as f64 * py + 0.5,
                    px - 1.0,
                    py - 1.0
                );
            }
        }
    }
    let bottom = top + 3.0 * 8.0 * py + 2.0 * gap;
    o += &txt(left + ncols * px / 2.0, bottom + 14.0, 9.0, INK2, "middle", &format!("product r = 1, …, {}", terms.len()));
    o += "</svg>\n";
    Ok(o)
}

pub fn showcase_oct_main(args: &[String]) -> i32 {
    let [dir, out] = args else {
        eprintln!("usage: fmm showcase-oct DATA_DIR OUT_DIR");
        return 2;
    };
    let run = || -> Result<(), String> {
        std::fs::create_dir_all(out).map_err(|e| format!("{out}: {e}"))?;
        for (name, svg) in [("bounds.svg", chart_oct_bounds(dir)?), ("table.svg", chart_oct_table()), ("terms.svg", chart_oct_terms(dir)?)] {
            let p = format!("{out}/{name}");
            std::fs::write(&p, svg).map_err(|e| format!("{p}: {e}"))?;
            println!("wrote {p}");
        }
        Ok(())
    };
    match run() {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("showcase-oct: {e}");
            2
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Cayley-Dickson tensor equals the sign table used by the search (`fmm::scheme::OCTO_SIGN`).
    #[test]
    fn octonion_doubling_matches_sign_table() {
        let t = build("oct", 8).unwrap();
        assert_eq!(t.len(), 64);
        for i in 0..8 {
            for j in 0..8 {
                assert_eq!(t[&(i, j, i ^ j)], Q::new(fmm::scheme::OCTO_SIGN[i][j] as i128, 1), "e{i} e{j}");
            }
        }
        // Composition: N(xy) = N(x) N(y) on integer witnesses.
        let x: Vec<i128> = vec![2, 3, 5, 7, -11, 13, -17, 19];
        let y: Vec<i128> = vec![-23, 29, 31, -37, 41, -43, 47, 53];
        let n = |v: &[i128]| v.iter().map(|a| a * a).sum::<i128>();
        assert_eq!(n(&cd_mul(&x, &y)), n(&x) * n(&y));
        assert_ne!(cd_mul(&x, &y), cd_mul(&y, &x));
    }
}
