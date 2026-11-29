//! Lifting F2 schemes to Z.
//!
//! A scheme with coefficients in {-1,0,1} reduces mod 2 to its support, so an F2 scheme `x0` has a
//! ternary lift iff signs can be chosen for its nonzero entries such that the Brent equations hold
//! exactly over Z. Write each sign as (-1)^e with a bit e. For a tensor position (a,b,c) covered by
//! K terms the equation is  sum_t (-1)^(e_ta + e_tb + e_tc) = T(a,b,c)  with T in {0,1} and
//! K = T (mod 2) because x0 is valid over F2. Mod 4 this is linear over F2:
//!     XOR_t (e_ta ^ e_tb ^ e_tc) = (K - T)/2 (mod 2),
//! and for K <= 2 it is already exact. Positions with K >= 3 need the exact count of negative
//! products, which is checked by enumeration (small solution spaces) or local search.
//! Each term has two rescalings (-u,-v,w) and (-u,v,-w); they are removed by fixing the sign of
//! the first nonzero entry of u and of v.
//!
//! [`general_mod4`] tests the weaker first-order condition for any lift x = x0 + 2d over the 2-adic
//! integers (entries outside the support may become even nonzero): J(x0) d = (T - K)/2 (mod 2).
//! If it fails, x0 has no lift to Z (nor to Q with odd denominators).

use crate::rng::Rng;
use crate::scheme::{Format, Ring, Scheme, zt};
use std::collections::HashMap;

/// Dense F2 linear system with Gaussian elimination; rows are bitsets over `n` unknowns + RHS bit.
struct F2System {
    n: usize,
    words: usize,
    rows: Vec<Vec<u64>>,
    rhs: Vec<bool>,
}

struct Solved {
    consistent: bool,
    /// Pivot column of each reduced row.
    pivots: Vec<usize>,
    free: Vec<usize>,
    rows: Vec<Vec<u64>>,
    rhs: Vec<bool>,
}

impl F2System {
    fn new(n: usize) -> Self {
        F2System { n, words: n.div_ceil(64).max(1), rows: Vec::new(), rhs: Vec::new() }
    }
    fn push(&mut self, vars: &[usize], rhs: bool) {
        let mut r = vec![0u64; self.words];
        for &v in vars {
            r[v / 64] ^= 1 << (v % 64);
        }
        self.rows.push(r);
        self.rhs.push(rhs);
    }
    fn solve(mut self) -> Solved {
        let (mut pivots, mut r) = (Vec::new(), 0);
        for col in 0..self.n {
            let (w, b) = (col / 64, 1u64 << (col % 64));
            let Some(p) = (r..self.rows.len()).find(|&i| self.rows[i][w] & b != 0) else { continue };
            self.rows.swap(r, p);
            self.rhs.swap(r, p);
            let (pr, prhs) = (self.rows[r].clone(), self.rhs[r]);
            for i in 0..self.rows.len() {
                if i != r && self.rows[i][w] & b != 0 {
                    for k in w..self.words {
                        self.rows[i][k] ^= pr[k];
                    }
                    self.rhs[i] ^= prhs;
                }
            }
            pivots.push(col);
            r += 1;
        }
        let consistent = (r..self.rows.len()).all(|i| !self.rhs[i]);
        let mut is_pivot = vec![false; self.n];
        pivots.iter().for_each(|&c| is_pivot[c] = true);
        let free = (0..self.n).filter(|&c| !is_pivot[c]).collect();
        self.rows.truncate(r);
        self.rhs.truncate(r);
        Solved { consistent, pivots, free, rows: self.rows, rhs: self.rhs }
    }
}

impl Solved {
    /// Solution for a choice of free variables (bit i of `f` = value of free[i]).
    fn solution(&self, f: &[bool]) -> Vec<bool> {
        let n = self.pivots.len() + self.free.len();
        let mut x = vec![false; n];
        for (i, &c) in self.free.iter().enumerate() {
            x[c] = f[i];
        }
        for (row, (&pc, &rhs)) in self.rows.iter().zip(self.pivots.iter().zip(&self.rhs)) {
            let mut v = rhs;
            for (i, &c) in self.free.iter().enumerate() {
                if f[i] && row[c / 64] >> (c % 64) & 1 == 1 {
                    v ^= true;
                }
            }
            x[pc] = v;
        }
        x
    }
}

#[derive(Debug, Default, Clone)]
pub struct LiftReport {
    pub vars: usize,
    pub equations: usize,
    /// Mod-4 linear sign system consistent (necessary for a ternary lift).
    pub mod4_consistent: bool,
    /// Dimension of its solution space.
    pub dim: usize,
    /// Positions covered by >= 3 terms (exact conditions beyond mod 4).
    pub hard_positions: usize,
    /// Fewest violated hard positions seen; 0 means a lift was found.
    pub best_violations: usize,
    pub exhaustive: bool,
    pub lifted: Option<Scheme>,
    /// Exact ternary `0/+/-` scheme text when any mode has > 32 entries (too wide for packed `Ring::ZT`).
    pub lifted_text: Option<String>,
}

/// Search for a ternary lift of an F2 scheme. `budget` bounds the work: exhaustive enumeration is
/// used when 2^dim <= budget, otherwise local search with about `budget` flip evaluations.
pub fn ternary_lift(s: &Scheme, budget: u64, seed: u64) -> LiftReport {
    assert_eq!(s.ring, Ring::F2);
    let fmt = s.fmt;
    let dims = fmt.dims();
    // Variables: sign bit of each nonzero entry, except two gauge-fixed entries per term.
    let mut var: HashMap<(usize, usize, usize), usize> = HashMap::new();
    let mut entries = Vec::new(); // (term, mode, index) per variable
    for (t, term) in s.terms.iter().enumerate() {
        for d in 0..3 {
            let mut first = d < 2;
            for e in 0..dims[d] {
                if term[d] >> e & 1 == 1 {
                    if first {
                        first = false;
                        continue;
                    }
                    var.insert((t, d, e), entries.len());
                    entries.push((t, d, e));
                }
            }
        }
    }
    let n = entries.len();
    // Positions covered by the support of at least one term.
    let mut cover: HashMap<(usize, usize, usize), Vec<usize>> = HashMap::new();
    for (t, term) in s.terms.iter().enumerate() {
        for a in bits(term[0]) {
            for b in bits(term[1]) {
                for c in bits(term[2]) {
                    cover.entry((a, b, c)).or_default().push(t);
                }
            }
        }
    }
    let mut sys = F2System::new(n);
    let mut hard: Vec<((usize, usize, usize), i32)> = Vec::new();
    let mut keys: Vec<_> = cover.keys().copied().collect();
    keys.sort_unstable();
    for &(a, b, c) in &keys {
        let ts = &cover[&(a, b, c)];
        let tgt = target(fmt, a, b, c);
        let k = ts.len() as i32;
        let mut vs = Vec::new();
        for &t in ts {
            for (d, e) in [(0, a), (1, b), (2, c)] {
                if let Some(&v) = var.get(&(t, d, e)) {
                    vs.push(v);
                }
            }
        }
        sys.push(&vs, ((k - tgt) / 2) & 1 == 1);
        if k >= 3 {
            hard.push(((a, b, c), tgt));
        }
    }
    let equations = sys.rows.len();
    let sol = sys.solve();
    let mut rep = LiftReport {
        vars: n,
        equations,
        mod4_consistent: sol.consistent,
        dim: sol.free.len(),
        hard_positions: hard.len(),
        best_violations: usize::MAX,
        ..Default::default()
    };
    if !sol.consistent {
        return rep;
    }
    // Each hard position: list of (term) products; a product's sign bit is the XOR of its entry bits.
    let hard_terms: Vec<(Vec<[Option<usize>; 3]>, i32)> = hard
        .iter()
        .map(|&((a, b, c), tgt)| {
            let prods = cover[&(a, b, c)]
                .iter()
                .map(|&t| [var.get(&(t, 0, a)).copied(), var.get(&(t, 1, b)).copied(), var.get(&(t, 2, c)).copied()])
                .collect();
            (prods, tgt)
        })
        .collect();
    let violations = |x: &[bool]| -> usize {
        hard_terms
            .iter()
            .filter(|(prods, tgt)| {
                let sum: i32 = prods
                    .iter()
                    .map(|p| if p.iter().flatten().fold(false, |acc, &v| acc ^ x[v]) { -1 } else { 1 })
                    .sum();
                sum != *tgt
            })
            .count()
    };
    let dim = sol.free.len();
    let mut best: Option<Vec<bool>> = None;
    if dim < 63 && (1u64 << dim) <= budget.max(1) {
        rep.exhaustive = true;
        let mut f = vec![false; dim];
        for code in 0..(1u64 << dim) {
            for (i, fi) in f.iter_mut().enumerate() {
                *fi = code >> i & 1 == 1;
            }
            let x = sol.solution(&f);
            let v = violations(&x);
            if v < rep.best_violations {
                rep.best_violations = v;
                best = Some(x);
                if v == 0 {
                    break;
                }
            }
        }
    } else {
        // Local search over the free variables: greedy single flips with random-walk noise and restarts.
        let mut rng = Rng::new(seed);
        let mut evals = 0u64;
        'outer: while evals < budget {
            let mut f: Vec<bool> = (0..dim).map(|_| rng.next_u64() & 1 == 1).collect();
            let mut cur = violations(&sol.solution(&f));
            evals += 1;
            let mut stall = 0;
            while evals < budget && stall < 4 * dim + 64 {
                if cur < rep.best_violations {
                    rep.best_violations = cur;
                    best = Some(sol.solution(&f));
                    if cur == 0 {
                        break 'outer;
                    }
                }
                let i = (rng.next_u64() % dim.max(1) as u64) as usize;
                f[i] = !f[i];
                let v = violations(&sol.solution(&f));
                evals += 1;
                if v <= cur || rng.next_u64() % 16 == 0 {
                    stall = if v < cur { 0 } else { stall + 1 };
                    cur = v;
                } else {
                    f[i] = !f[i];
                    stall += 1;
                }
            }
        }
    }
    if rep.best_violations == 0 {
        let x = best.expect("solution recorded");
        if dims.iter().all(|&d| d <= 32) {
            let mut terms = Vec::with_capacity(s.rank());
            for (t, term) in s.terms.iter().enumerate() {
                let mut out = [0u64; 3];
                for d in 0..3 {
                    let (mut p, mut q) = (0u32, 0u32);
                    for e in bits(term[d]) {
                        let neg = var.get(&(t, d, e)).is_some_and(|&v| x[v]);
                        if neg { q |= 1 << e } else { p |= 1 << e }
                    }
                    out[d] = zt::pack(p, q);
                }
                terms.push(out);
            }
            let z = Scheme { fmt, ring: Ring::ZT, terms };
            assert!(z.verify().is_ok(), "ternary lift failed exact verification");
            rep.lifted = Some(z);
        } else {
            let mut txt = format!("# name={}_r{}_zt\n# rank={}\n# field=ZT\nshape={}\n", fmt, s.rank(), s.rank(), fmt);
            let mut sum: HashMap<(usize, usize, usize), i32> = HashMap::new();
            for (t, term) in s.terms.iter().enumerate() {
                let mut fac: [Vec<(usize, i32)>; 3] = [Vec::new(), Vec::new(), Vec::new()];
                let mut strs: [String; 3] = [String::new(), String::new(), String::new()];
                for d in 0..3 {
                    let mut st = String::with_capacity(dims[d]);
                    for e in 0..dims[d] {
                        if term[d] >> e & 1 == 1 {
                            let neg = var.get(&(t, d, e)).is_some_and(|&v| x[v]);
                            st.push(if neg { '-' } else { '+' });
                            fac[d].push((e, if neg { -1 } else { 1 }));
                        } else {
                            st.push('0');
                        }
                    }
                    strs[d] = st;
                }
                for &(a, sa) in &fac[0] {
                    for &(b, sb) in &fac[1] {
                        for &(c, sc) in &fac[2] {
                            *sum.entry((a, b, c)).or_default() += sa * sb * sc;
                        }
                    }
                }
                txt.push_str(&format!("{t}: {} {} {}\n", strs[0], strs[1], strs[2]));
            }
            let [da, db, dc] = dims;
            for a in 0..da {
                for b in 0..db {
                    for c in 0..dc {
                        assert_eq!(sum.get(&(a, b, c)).copied().unwrap_or(0), target(fmt, a, b, c), "wide ternary lift failed exact verification");
                    }
                }
            }
            rep.lifted_text = Some(txt);
        }
    }
    rep
}

/// First-order 2-adic liftability: is J(x0) d = (T - K)/2 (mod 2) solvable over all entries?
pub fn general_mod4(s: &Scheme) -> bool {
    let fmt = s.fmt;
    let [da, db, dc] = fmt.dims();
    let r = s.rank();
    let off = [0, da, da + db];
    let width = da + db + dc;
    let n = r * width;
    let col = |t: usize, d: usize, e: usize| t * width + off[d] + e;
    let mut sys = F2System::new(n);
    let mut count = vec![0i32; da * db * dc];
    for term in &s.terms {
        for a in bits(term[0]) {
            for b in bits(term[1]) {
                for c in bits(term[2]) {
                    count[(a * db + b) * dc + c] += 1;
                }
            }
        }
    }
    let mut vs = Vec::new();
    for a in 0..da {
        for b in 0..db {
            for c in 0..dc {
                vs.clear();
                for (t, &[u, v, w]) in s.terms.iter().enumerate() {
                    let (ua, vb, wc) = (u >> a & 1 == 1, v >> b & 1 == 1, w >> c & 1 == 1);
                    if vb && wc {
                        vs.push(col(t, 0, a));
                    }
                    if ua && wc {
                        vs.push(col(t, 1, b));
                    }
                    if ua && vb {
                        vs.push(col(t, 2, c));
                    }
                }
                let k = count[(a * db + b) * dc + c];
                let rhs = ((target(fmt, a, b, c) - k) / 2) & 1 == 1;
                if vs.is_empty() {
                    if rhs {
                        return false;
                    }
                    continue;
                }
                sys.push(&vs, rhs);
            }
        }
    }
    sys.solve().consistent
}

/// Result of [`hensel_rational`].
#[derive(Debug, Clone)]
pub enum HenselOutcome {
    /// The linear system of step `k` (lifting mod 2^k to mod 2^(k+1)) had no solution with the
    /// free variables of every earlier step set to zero.
    Stuck { step: u32 },
    /// Lifted to mod 2^64 but some coordinate has no rational reconstruction with |p|, q < 2^31.
    NoReconstruction,
    /// Reconstructed, but the rational scheme fails the exact check (e.g. a wrong reconstruction).
    NotExact,
    /// Exact rational lift; `den` is the common denominator of all coefficients (odd).
    Lifted { den: u64, terms: Vec<[Vec<(i64, u64)>; 3]> },
}

/// Hensel lifting of an F2 scheme to the 2-adic integers with all free variables set to zero at
/// every step (Kauers-Moosbauer style), then rational reconstruction of every coefficient and an
/// exact check over Q. Attempt 0 uses zero free variables throughout; further attempts pick the
/// free variables of the first step at random (zeros afterwards). All entries of all factors are unknowns. J(x0) mod 2 is eliminated once;
/// each step solves J(x0) d = (T - T(x_k)) / 2^k (mod 2) and sets x_{k+1} = x_k + 2^k d.
pub fn hensel_rational(s: &Scheme, attempts: u32, seed: u64) -> HenselOutcome {
    let fmt = s.fmt;
    let dims = fmt.dims();
    let [da, db, dc] = dims;
    let r = s.rank();
    let off = [0, da, da + db];
    let width = da + db + dc;
    let n = r * width;
    let col = |t: usize, d: usize, e: usize| t * width + off[d] + e;
    // Jacobian rows over F2 (one per tensor position), with row-operation tracking.
    let positions = da * db * dc;
    let words = n.div_ceil(64);
    let pw = positions.div_ceil(64);
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(positions);
    for a in 0..da {
        for b in 0..db {
            for c in 0..dc {
                let mut row = vec![0u64; words];
                for (t, &[u, v, w]) in s.terms.iter().enumerate() {
                    let (ua, vb, wc) = (u >> a & 1 == 1, v >> b & 1 == 1, w >> c & 1 == 1);
                    for (cond, cidx) in [(vb && wc, col(t, 0, a)), (ua && wc, col(t, 1, b)), (ua && vb, col(t, 2, c))] {
                        if cond {
                            row[cidx / 64] ^= 1 << (cidx % 64);
                        }
                    }
                }
                rows.push(row);
            }
        }
    }
    let mut ops: Vec<Vec<u64>> = (0..positions)
        .map(|i| {
            let mut e = vec![0u64; pw];
            e[i / 64] |= 1 << (i % 64);
            e
        })
        .collect();
    let mut pivots = Vec::new();
    let mut rk = 0;
    for c in 0..n {
        let (w, b) = (c / 64, 1u64 << (c % 64));
        let Some(p) = (rk..positions).find(|&i| rows[i][w] & b != 0) else { continue };
        rows.swap(rk, p);
        ops.swap(rk, p);
        let (pr, po) = (rows[rk].clone(), ops[rk].clone());
        for i in 0..positions {
            if i != rk && rows[i][w] & b != 0 {
                for k in w..words {
                    rows[i][k] ^= pr[k];
                }
                for k in 0..pw {
                    ops[i][k] ^= po[k];
                }
            }
        }
        pivots.push(c);
        rk += 1;
    }
    // Null-space vector of free column f: x_f = 1, x_{pivot_i} = rows[i][f].
    let mut is_pivot = vec![false; n];
    pivots.iter().for_each(|&c| is_pivot[c] = true);
    let free: Vec<usize> = (0..n).filter(|&c| !is_pivot[c]).collect();
    let mut rng = Rng::new(seed);
    let mut first = None;
    for attempt in 0..attempts.max(1) {
        let out = hensel_attempt(s, &rows, &ops, &pivots, &free, rk, attempt > 0, &mut rng);
        if matches!(out, HenselOutcome::Lifted { .. }) {
            return out;
        }
        first.get_or_insert(out);
    }
    first.unwrap()
}

#[allow(clippy::too_many_arguments)]
fn hensel_attempt(
    s: &Scheme,
    rows: &[Vec<u64>],
    ops: &[Vec<u64>],
    pivots: &[usize],
    free: &[usize],
    rk: usize,
    randomize_first_step: bool,
    rng: &mut Rng,
) -> HenselOutcome {
    let fmt = s.fmt;
    let dims = fmt.dims();
    let [da, db, dc] = dims;
    let r = s.rank();
    let off = [0, da, da + db];
    let width = da + db + dc;
    let n = r * width;
    let positions = da * db * dc;
    let pw = positions.div_ceil(64);
    let col = |t: usize, d: usize, e: usize| t * width + off[d] + e;
    // x as 2-adic integers mod 2^64 (wrapping arithmetic).
    let mut x = vec![0u64; n];
    for (t, term) in s.terms.iter().enumerate() {
        for d in 0..3 {
            for e in bits(term[d]) {
                x[col(t, d, e)] = 1;
            }
        }
    }
    let residual = |x: &[u64]| -> Vec<u64> {
        let mut res = vec![0u64; positions];
        for a in 0..da {
            for b in 0..db {
                for c in 0..dc {
                    let mut sum = 0u64;
                    for t in 0..r {
                        let (u, v, w) = (x[col(t, 0, a)], x[col(t, 1, b)], x[col(t, 2, c)]);
                        if u != 0 && v != 0 && w != 0 {
                            sum = sum.wrapping_add(u.wrapping_mul(v).wrapping_mul(w));
                        }
                    }
                    res[(a * db + b) * dc + c] = (target(fmt, a, b, c) as u64).wrapping_sub(sum);
                }
            }
        }
        res
    };
    for k in 1..64u32 {
        let res = residual(&x);
        if res.iter().all(|&v| v == 0) {
            break;
        }
        let mut rhs = vec![0u64; pw];
        for (i, &v) in res.iter().enumerate() {
            if v >> k & 1 == 1 {
                rhs[i / 64] |= 1 << (i % 64);
            }
        }
        let apply = |i: usize| ops[i].iter().zip(&rhs).fold(0u32, |acc, (a, b)| acc ^ (a & b).count_ones()) & 1 == 1;
        if (rk..positions).any(apply) {
            return HenselOutcome::Stuck { step: k };
        }
        let mut d = vec![false; n];
        for (i, &c) in pivots.iter().enumerate() {
            d[c] = apply(i);
        }
        if randomize_first_step && k == 1 {
            for &f in free {
                if rng.coin() {
                    d[f] ^= true;
                    for (i, &c) in pivots.iter().enumerate() {
                        if rows[i][f / 64] >> (f % 64) & 1 == 1 {
                            d[c] ^= true;
                        }
                    }
                }
            }
        }
        for (c, &dc_) in d.iter().enumerate() {
            if dc_ {
                x[c] = x[c].wrapping_add(1u64 << k);
            }
        }
    }
    // Rational reconstruction p/q of each 2-adic coordinate (q odd, |p|, q < 2^31).
    let recon = |v: u64| -> Option<(i64, u64)> {
        let bound: i128 = 1 << 31;
        let (mut r0, mut r1): (i128, i128) = (1i128 << 64, v as i128);
        let (mut s0, mut s1): (i128, i128) = (0, 1);
        while r1 >= bound {
            let q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (s0, s1) = (s1, s0 - q * s1);
        }
        let (mut p, mut q) = (r1, s1);
        if q < 0 {
            (p, q) = (-p, -q);
        }
        (q > 0 && q < bound && q % 2 == 1).then_some((p as i64, q as u64))
    };
    let mut coef = Vec::with_capacity(n);
    for &v in &x {
        match recon(v) {
            Some(pq) => coef.push(pq),
            None => return HenselOutcome::NoReconstruction,
        }
    }
    fn gcd(a: u64, b: u64) -> u64 {
        if b == 0 { a } else { gcd(b, a % b) }
    }
    let mut den = 1u64;
    for &(_, q) in &coef {
        den = den / gcd(den, q) * q;
        if den > 1 << 20 {
            return HenselOutcome::NoReconstruction;
        }
    }
    // Exact check: sum_t (den u)(den v)(den w) = den^3 T over Z, with overflow-checked i128.
    let ints: Vec<i128> = coef.iter().map(|&(p, q)| p as i128 * (den / q) as i128).collect();
    let d3 = (den as i128).pow(3);
    for a in 0..da {
        for b in 0..db {
            for c in 0..dc {
                let mut sum: Option<i128> = Some(0);
                for t in 0..r {
                    sum = sum.and_then(|acc| {
                        ints[col(t, 0, a)]
                            .checked_mul(ints[col(t, 1, b)])
                            .and_then(|uv| uv.checked_mul(ints[col(t, 2, c)]))
                            .and_then(|uvw| acc.checked_add(uvw))
                    });
                }
                match sum {
                    None => return HenselOutcome::NoReconstruction,
                    Some(v) if v != d3 * target(fmt, a, b, c) as i128 => return HenselOutcome::NotExact,
                    _ => {}
                }
            }
        }
    }
    let terms = (0..r)
        .map(|t| [0, 1, 2].map(|d| (0..dims[d]).map(|e| coef[col(t, d, e)]).collect::<Vec<_>>()))
        .collect();
    HenselOutcome::Lifted { den, terms }
}

fn bits(mut m: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        (m != 0).then(|| {
            let i = m.trailing_zeros() as usize;
            m &= m - 1;
            i
        })
    })
}

/// Target tensor entry at `(a, b, c)`.
fn target(f: Format, a: usize, b: usize, c: usize) -> i32 {
    f.target_entry(a, b, c)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn f2_image(z: &Scheme) -> Scheme {
        let terms = z.terms.iter().map(|t| t.map(|u| (zt::pos(u) | zt::neg(u)) as u64)).collect();
        Scheme { fmt: z.fmt, ring: Ring::F2, terms }
    }

    #[test]
    fn naive_lifts() {
        let s = Scheme::naive(Format::new(3, 4, 5).unwrap());
        let r = ternary_lift(&s, 1 << 16, 1);
        assert!(r.mod4_consistent && r.lifted.is_some());
        assert!(general_mod4(&s));
        assert!(matches!(hensel_rational(&s, 1, 1), HenselOutcome::Lifted { den: 1, .. }));
    }

    #[test]
    fn strassen_image_lifts() {
        // F2 image of a ternary Strassen scheme must lift back.
        let zz = |p: &[usize], n: &[usize]| {
            zt::pack(p.iter().fold(0, |a, &i| a | 1 << i), n.iter().fold(0, |a, &i| a | 1 << i))
        };
        let terms = vec![
            [zz(&[0, 3], &[]), zz(&[0, 3], &[]), zz(&[0, 3], &[])],
            [zz(&[2, 3], &[]), zz(&[0], &[]), zz(&[2], &[3])],
            [zz(&[0], &[]), zz(&[1], &[3]), zz(&[1, 3], &[])],
            [zz(&[3], &[]), zz(&[2], &[0]), zz(&[0, 2], &[])],
            [zz(&[0, 1], &[]), zz(&[3], &[]), zz(&[1], &[0])],
            [zz(&[2], &[0]), zz(&[0, 1], &[]), zz(&[3], &[])],
            [zz(&[1], &[3]), zz(&[2, 3], &[]), zz(&[0], &[])],
        ];
        let z = Scheme { fmt: Format::new(2, 2, 2).unwrap(), ring: Ring::ZT, terms };
        z.verify().unwrap();
        let r = ternary_lift(&f2_image(&z), 1 << 16, 1);
        assert!(r.lifted.is_some(), "{r:?}");
        assert!(general_mod4(&f2_image(&z)));
        let h = hensel_rational(&f2_image(&z), 4, 1);
        assert!(matches!(h, HenselOutcome::Lifted { .. }), "{h:?}");
    }
}
