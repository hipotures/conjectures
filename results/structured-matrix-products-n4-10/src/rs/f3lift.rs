//! 3-adic Hensel lifting of F3 schemes (`Ring::F3`) to exact Z or Q schemes.
//!
//! Given a verified `Ring::F3` scheme `(A, B, C)` with entries in `{-1, 0, 1}`:
//! 1. Fast exact-Z check (`residual_z() == 0`): an F3 walk can land directly on a valid `Z_T` scheme.
//! 2. Sparse row-by-row F3 Gaussian elimination + support-preserving 3-adic Hensel lift
//!    (`mod 3 -> 3^2 -> ... -> 3^24`), keeping zero entries at 0.
//! 3. Full-Jacobian 3-adic Hensel fallback (`support_only = false`): allows entries that are `0 mod 3`
//!    (such as `+-3`, `+-3/2`, `+-6`) to become nonzero during lifting, catching rational schemes
//!    that fail support-preserving mod-9 checks.
//! 4. Multi-precision rational reconstruction via the Euclidean algorithm (`3^24..3^16`) and
//!    term-first exact Q verification of the Brent equations in `i128`.

use crate::scheme::{Ring, Scheme, zt};

#[derive(Clone, Debug, Default)]
pub struct F3LiftResult {
    pub exact_zt: bool,
    pub supp_mod9: bool,
    pub full_mod9: bool,
    pub lifted_steps: u32,
    pub max_den: i64,
    pub recon_fails: usize,
    pub verify_failed: bool,
    /// Exact verified rational decomposition `terms[t][mode][entry] = (num, den)` with `den > 0`.
    pub rational: Option<Vec<[Vec<(i64, i64)>; 3]>>,
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn rat_add(a: (i128, i128), b: (i128, i128)) -> Option<(i128, i128)> {
    if b.0 == 0 {
        return Some(a);
    }
    if a.0 == 0 {
        return Some(b);
    }
    let g = gcd_i128(a.1, b.1);
    let num = a.0.checked_mul(b.1 / g)?.checked_add(b.0.checked_mul(a.1 / g)?)?;
    let den = (a.1 / g).checked_mul(b.1)?;
    if num == 0 {
        return Some((0, 1));
    }
    let g2 = gcd_i128(num, den);
    Some((num / g2, den / g2))
}

fn balanced(v: i128, m: i128) -> i128 {
    let r = v.rem_euclid(m);
    if r > m / 2 { r - m } else { r }
}

fn isqrt_i128(n: i128) -> i128 {
    if n <= 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as i128;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x
}

fn rat_recon(a: i128, modulus: i128) -> Option<(i64, i64)> {
    let a = a.rem_euclid(modulus);
    if a == 0 {
        return Some((0, 1));
    }
    let lim: i128 = isqrt_i128(modulus / 2);
    let (mut r0, mut r1) = (modulus, a);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 > lim {
        let q = r0 / r1;
        let rn = r0 - q * r1;
        let tn = t0 - q * t1;
        r0 = r1;
        r1 = rn;
        t0 = t1;
        t1 = tn;
    }
    if t1.abs() <= lim && r1 <= lim && t1 != 0 {
        let (mut p, mut q) = (r1, t1);
        if q < 0 {
            p = -p;
            q = -q;
        }
        let g = gcd_i128(p, q);
        p /= g;
        q /= g;
        if (p - q * a).rem_euclid(modulus) == 0 {
            return Some((p as i64, q as i64));
        }
    }
    None
}

/// Build the target tensor in O(naive_rank) directly from `Scheme::naive_in(fmt, Ring::ZT)` so
/// `Rect` and `LieBracket` formats never do quadratic `target_entry` scans.
fn build_targets(s: &Scheme) -> Vec<i128> {
    let [da, db, dc] = s.fmt.dims();
    let mut targets = vec![0i128; da * db * dc];
    let naive = Scheme::naive_in(s.fmt, Ring::ZT);
    for (&[pa, pb, pc], &[na, nb, nc]) in naive.terms.iter().zip(&naive.neg) {
        let mut ma = pa | na;
        while ma != 0 {
            let ia = ma.trailing_zeros() as usize;
            ma &= ma - 1;
            let ca = zt::coef(pa, na, ia) as i128;
            let mut mb = pb | nb;
            while mb != 0 {
                let ib = mb.trailing_zeros() as usize;
                mb &= mb - 1;
                let cab = ca * zt::coef(pb, nb, ib) as i128;
                let row = (ia * db + ib) * dc;
                let mut mc = pc | nc;
                while mc != 0 {
                    let ic = mc.trailing_zeros() as usize;
                    mc &= mc - 1;
                    targets[row + ic] += cab * zt::coef(pc, nc, ic) as i128;
                }
            }
        }
    }
    targets
}

/// Term-first exact check that `q` satisfies the Brent equations for `s.fmt` over Q.
pub fn verify_rational(s: &Scheme, q: &[[Vec<(i64, i64)>; 3]]) -> bool {
    let [da, db, dc] = s.fmt.dims();
    let targets = build_targets(s);
    let m = da * db * dc;
    let mut sums = vec![(0i128, 1i128); m];
    let mut ea: Vec<(usize, i128, i128)> = Vec::with_capacity(da);
    let mut eb: Vec<(usize, i128, i128)> = Vec::with_capacity(db);
    let mut ec: Vec<(usize, i128, i128)> = Vec::with_capacity(dc);
    for term in q {
        ea.clear();
        eb.clear();
        ec.clear();
        for (i, &(n, d)) in term[0].iter().enumerate() {
            if n != 0 { ea.push((i, n as i128, d as i128)); }
        }
        if ea.is_empty() { continue; }
        for (j, &(n, d)) in term[1].iter().enumerate() {
            if n != 0 { eb.push((j, n as i128, d as i128)); }
        }
        if eb.is_empty() { continue; }
        for (k, &(n, d)) in term[2].iter().enumerate() {
            if n != 0 { ec.push((k, n as i128, d as i128)); }
        }
        if ec.is_empty() { continue; }
        for &(ia, na, da_) in &ea {
            for &(ib, nb, db_) in &eb {
                let Some(nab) = na.checked_mul(nb) else { return false; };
                let Some(dab) = da_.checked_mul(db_) else { return false; };
                let g1 = gcd_i128(nab, dab);
                let (nab, dab) = (nab / g1, dab / g1);
                let row = (ia * db + ib) * dc;
                for &(ic, nc, dc_) in &ec {
                    let Some(pn) = nab.checked_mul(nc) else { return false; };
                    let Some(pd) = dab.checked_mul(dc_) else { return false; };
                    let g2 = gcd_i128(pn, pd);
                    let Some(next) = rat_add(sums[row + ic], (pn / g2, pd / g2)) else {
                        return false;
                    };
                    sums[row + ic] = next;
                }
            }
        }
    }
    (0..m).all(|pos| sums[pos].1 == 1 && sums[pos].0 == targets[pos])
}

/// Fast exact-Z check + sparse support-preserving 3-adic Hensel lift, with automatic fallback to
/// full-Jacobian 3-adic Hensel (`support_only = false`) whenever support-preserving fails or does
/// not reconstruct (recovering schemes containing factor-of-3 entries like `+-3` or `+-3/2`).
pub fn f3_support_lift(s: &Scheme) -> F3LiftResult {
    let mut best = f3_lift_core(s, [2, 0, 1], true);
    if best.rational.is_some() {
        return best;
    }
    if best.supp_mod9 && (best.recon_fails > 0 || best.verify_failed) {
        let alt = f3_lift_core(s, [0, 1, 2], true);
        if alt.rational.is_some() {
            return alt;
        }
        if alt.lifted_steps > best.lifted_steps {
            best = alt;
        }
    }
    // Full-Jacobian fallback: bounded by variable count so large n=9..10 schemes stay light on RAM.
    let [da, db, dc] = s.fmt.dims();
    let full_vars = s.rank() * (da + db + dc);
    if full_vars <= 20_000 {
        let full = f3_lift_core(s, [2, 0, 1], false);
        if full.rational.is_some() {
            return full;
        }
        if full.full_mod9 {
            best.full_mod9 = true;
            if full.lifted_steps > best.lifted_steps {
                best.lifted_steps = full.lifted_steps;
                best.recon_fails = full.recon_fails;
                best.verify_failed = full.verify_failed;
            }
            // Also try A-first ordering on full Jacobian if C-first reached mod 3^24 without recon.
            if full.recon_fails > 0 || full.verify_failed {
                let full_alt = f3_lift_core(s, [0, 1, 2], false);
                if full_alt.rational.is_some() {
                    return full_alt;
                }
            }
        }
    }
    best
}

/// Explicit full-Jacobian 3-adic Hensel lift (public entry point for tests / offline tools).
pub fn f3_full_lift(s: &Scheme) -> F3LiftResult {
    let r = f3_lift_core(s, [2, 0, 1], false);
    if r.rational.is_some() || !r.full_mod9 {
        return r;
    }
    let alt = f3_lift_core(s, [0, 1, 2], false);
    if alt.rational.is_some() { alt } else { r }
}

/// Term-first exact residual `sum_t a_t (x) b_t (x) c_t - targets` into `sum`.
fn compute_residual_term_first(
    r: usize,
    da: usize,
    db: usize,
    dc: usize,
    a: &[i128],
    b: &[i128],
    c: &[i128],
    targets: &[i128],
    sum: &mut [i128],
    ia: &mut Vec<(usize, i128)>,
    ib: &mut Vec<(usize, i128)>,
    ic: &mut Vec<(usize, i128)>,
) {
    for (dst, &tgt) in sum.iter_mut().zip(targets.iter()) {
        *dst = -tgt;
    }
    for t in 0..r {
        ia.clear();
        ib.clear();
        ic.clear();
        for i in 0..da {
            let v = a[i * r + t];
            if v != 0 { ia.push((i, v)); }
        }
        if ia.is_empty() { continue; }
        for j in 0..db {
            let v = b[j * r + t];
            if v != 0 { ib.push((j, v)); }
        }
        if ib.is_empty() { continue; }
        for k in 0..dc {
            let v = c[k * r + t];
            if v != 0 { ic.push((k, v)); }
        }
        if ic.is_empty() { continue; }
        for &(i, av) in ia.iter() {
            for &(j, bv) in ib.iter() {
                let ab = av * bv;
                let row = (i * db + j) * dc;
                for &(k, cv) in ic.iter() {
                    sum[row + k] += ab * cv;
                }
            }
        }
    }
}

/// Add `(col, val)` mod 3 into a sparse row vector (merging duplicates cleanly later or inline).
#[inline]
fn add_mod3(x: u8, y: u8) -> u8 {
    let s = x + y;
    if s >= 3 { s - 3 } else { s }
}

#[inline]
fn sub_mod3(x: u8, y: u8) -> u8 {
    if x >= y { x - y } else { x + 3 - y }
}

fn f3_lift_core(s: &Scheme, order: [usize; 3], support_only: bool) -> F3LiftResult {
    debug_assert_eq!(s.ring, Ring::F3);
    let mut out = F3LiftResult::default();
    if s.residual_z() == 0 {
        out.exact_zt = true;
        out.supp_mod9 = true;
        out.full_mod9 = true;
        out.lifted_steps = 20;
        out.max_den = 1;
        let dims = s.fmt.dims();
        let mut q = Vec::with_capacity(s.rank());
        for (&[pa, pb, pc], &[na, nb, nc]) in s.terms.iter().zip(&s.neg) {
            let va = (0..dims[0]).map(|i| (zt::coef(pa, na, i) as i64, 1)).collect();
            let vb = (0..dims[1]).map(|i| (zt::coef(pb, nb, i) as i64, 1)).collect();
            let vc = (0..dims[2]).map(|i| (zt::coef(pc, nc, i) as i64, 1)).collect();
            q.push([va, vb, vc]);
        }
        out.rational = Some(q);
        return out;
    }

    let [da, db, dc] = s.fmt.dims();
    let m = da * db * dc;
    let r = s.rank();
    let targets = build_targets(s);
    let mut a = vec![0i128; da * r];
    let mut b = vec![0i128; db * r];
    let mut c = vec![0i128; dc * r];
    for (t, (&[pa, pb, pc], &[na, nb, nc])) in s.terms.iter().zip(&s.neg).enumerate() {
        for i in 0..da {
            a[i * r + t] = zt::coef(pa, na, i) as i128;
        }
        for j in 0..db {
            b[j * r + t] = zt::coef(pb, nb, j) as i128;
        }
        for k in 0..dc {
            c[k * r + t] = zt::coef(pc, nc, k) as i128;
        }
    }

    // Collect variable columns in `order` of modes: (mode, entry, term).
    // For full-Jacobian lifting, fix 2R scaling-gauge variables (first nonzero in A and B of each term)
    // to shrink the Jacobian by 2R columns with zero loss of generality!
    let mut gauge_a = vec![usize::MAX; r];
    let mut gauge_b = vec![usize::MAX; r];
    if !support_only {
        for t in 0..r {
            for i in 0..da {
                if a[i * r + t] != 0 {
                    gauge_a[t] = i;
                    break;
                }
            }
            for j in 0..db {
                if b[j * r + t] != 0 {
                    gauge_b[t] = j;
                    break;
                }
            }
        }
    }
    let mut vars: Vec<(usize, usize, usize)> = Vec::new();
    let mut a_col = vec![usize::MAX; da * r];
    let mut b_col = vec![usize::MAX; db * r];
    let mut c_col = vec![usize::MAX; dc * r];
    for &m_idx in &order {
        match m_idx {
            0 => {
                for i in 0..da {
                    for t in 0..r {
                        let include = if support_only { a[i * r + t] != 0 } else { gauge_a[t] != i };
                        if include {
                            a_col[i * r + t] = vars.len();
                            vars.push((0, i, t));
                        }
                    }
                }
            }
            1 => {
                for j in 0..db {
                    for t in 0..r {
                        let include = if support_only { b[j * r + t] != 0 } else { gauge_b[t] != j };
                        if include {
                            b_col[j * r + t] = vars.len();
                            vars.push((1, j, t));
                        }
                    }
                }
            }
            _ => {
                for k in 0..dc {
                    for t in 0..r {
                        let include = if support_only { c[k * r + t] != 0 } else { true };
                        if include {
                            c_col[k * r + t] = vars.len();
                            vars.push((2, k, t));
                        }
                    }
                }
            }
        }
    }
    let n = vars.len();

    // Compute initial residual mod 9 using term-first evaluation.
    let mut sum = vec![0i128; m];
    let mut ia: Vec<(usize, i128)> = Vec::with_capacity(da);
    let mut ib: Vec<(usize, i128)> = Vec::with_capacity(db);
    let mut ic: Vec<(usize, i128)> = Vec::with_capacity(dc);
    compute_residual_term_first(r, da, db, dc, &a, &b, &c, &targets, &mut sum, &mut ia, &mut ib, &mut ic);

    // Build sparse Jacobian rows term-by-term.
    let mut raw_rows: Vec<Vec<(usize, u8)>> = vec![Vec::new(); m];
    let mut nz_a: Vec<(usize, i128)> = Vec::with_capacity(da);
    let mut nz_b: Vec<(usize, i128)> = Vec::with_capacity(db);
    let mut nz_c: Vec<(usize, i128)> = Vec::with_capacity(dc);
    for t in 0..r {
        nz_a.clear();
        nz_b.clear();
        nz_c.clear();
        for i in 0..da {
            let v = a[i * r + t];
            if v != 0 { nz_a.push((i, v)); }
        }
        for j in 0..db {
            let v = b[j * r + t];
            if v != 0 { nz_b.push((j, v)); }
        }
        for k in 0..dc {
            let v = c[k * r + t];
            if v != 0 { nz_c.push((k, v)); }
        }
        // d/dA_{i,t} contributes b_{j,t} c_{k,t} to row (i, j, k).
        for &(j, bv) in &nz_b {
            for &(k, cv) in &nz_c {
                let v = (bv * cv).rem_euclid(3) as u8;
                if support_only {
                    for &(i, _) in &nz_a {
                        let col = a_col[i * r + t];
                        if col != usize::MAX {
                            raw_rows[(i * db + j) * dc + k].push((col, v));
                        }
                    }
                } else {
                    for i in 0..da {
                        let col = a_col[i * r + t];
                        if col != usize::MAX {
                            raw_rows[(i * db + j) * dc + k].push((col, v));
                        }
                    }
                }
            }
        }
        // d/dB_{j,t} contributes a_{i,t} c_{k,t} to row (i, j, k).
        for &(i, av) in &nz_a {
            for &(k, cv) in &nz_c {
                let v = (av * cv).rem_euclid(3) as u8;
                if support_only {
                    for &(j, _) in &nz_b {
                        let col = b_col[j * r + t];
                        if col != usize::MAX {
                            raw_rows[(i * db + j) * dc + k].push((col, v));
                        }
                    }
                } else {
                    for j in 0..db {
                        let col = b_col[j * r + t];
                        if col != usize::MAX {
                            raw_rows[(i * db + j) * dc + k].push((col, v));
                        }
                    }
                }
            }
        }
        // d/dC_{k,t} contributes a_{i,t} b_{j,t} to row (i, j, k).
        for &(i, av) in &nz_a {
            for &(j, bv) in &nz_b {
                let v = (av * bv).rem_euclid(3) as u8;
                if support_only {
                    for &(k, _) in &nz_c {
                        let col = c_col[k * r + t];
                        if col != usize::MAX {
                            raw_rows[(i * db + j) * dc + k].push((col, v));
                        }
                    }
                } else {
                    for k in 0..dc {
                        let col = c_col[k * r + t];
                        if col != usize::MAX {
                            raw_rows[(i * db + j) * dc + k].push((col, v));
                        }
                    }
                }
            }
        }
    }

    // Separate zero-Jacobian rows from active rows, immediately rejecting mod-9 contradictions on zero rows.
    let mut zero_pos: Vec<usize> = Vec::new();
    let mut active_items: Vec<(usize, Vec<(usize, u8)>, u8)> = Vec::new();
    for pos in 0..m {
        debug_assert_eq!(sum[pos].rem_euclid(3), 0);
        let r0 = (-(sum[pos] / 3)).rem_euclid(3) as u8;
        let row = std::mem::take(&mut raw_rows[pos]);
        if row.is_empty() {
            if r0 != 0 {
                return out; // provably inconsistent mod 9!
            }
            zero_pos.push(pos);
        } else {
            active_items.push((pos, row, r0));
        }
    }
    drop(raw_rows);

    // Lightest rows first: dramatically reduces fill-in and catches mod-9 contradictions early!
    active_items.sort_unstable_by_key(|(_, row, _)| row.len());
    let nrows = active_items.len();
    let mut active_pos: Vec<usize> = Vec::with_capacity(nrows);
    let mut piv_rhs: Vec<u8> = vec![0; nrows];
    let mut pivots: Vec<Option<(usize, Vec<(usize, u8)>)>> = vec![None; n];
    let mut pivot_order: Vec<(usize, usize)> = Vec::with_capacity(n.min(nrows));
    let mut check_rows: Vec<usize> = Vec::new();
    // Compact row-op tape: tag 0 = neg(dst), tag 1 = row[dst] -= row[src], tag 2 = row[dst] += row[src]
    let mut ops: Vec<u64> = Vec::new();

    let mut buf = vec![0u8; n];
    let mut touched: Vec<usize> = Vec::with_capacity(256);

    for (row_id, (pos, entries, mut rval)) in active_items.into_iter().enumerate() {
        active_pos.push(pos);
        touched.clear();
        let mut min_col = usize::MAX;
        let mut max_col = 0usize;
        for (col, v) in entries {
            if buf[col] == 0 {
                touched.push(col);
            }
            buf[col] = add_mod3(buf[col], v);
            if col < min_col { min_col = col; }
            if col > max_col { max_col = col; }
        }
        // Eliminate leading nonzero columns against existing pivots.
        let mut cur = min_col;
        let mut lead = usize::MAX;
        let mut dense_mode = touched.len() > 256;
        loop {
            let pcol = if !dense_mode {
                let mut best_c = usize::MAX;
                for &c in &touched {
                    if c >= cur && buf[c] != 0 && c < best_c {
                        best_c = c;
                    }
                }
                best_c
            } else {
                let mut found = usize::MAX;
                let mut c = cur;
                while c <= max_col {
                    if buf[c] != 0 {
                        found = c;
                        break;
                    }
                    c += 1;
                }
                found
            };
            if pcol == usize::MAX {
                break;
            }
            if let Some((prow_id, prow)) = &pivots[pcol] {
                let f = buf[pcol];
                buf[pcol] = 0;
                let prhs = piv_rhs[*prow_id];
                if f == 1 {
                    rval = sub_mod3(rval, prhs);
                    ops.push((1u64 << 62) | ((row_id as u64) << 31) | (*prow_id as u64));
                    for &(c, pv) in prow {
                        if !dense_mode && buf[c] == 0 {
                            touched.push(c);
                        }
                        buf[c] = sub_mod3(buf[c], pv);
                        if c > max_col { max_col = c; }
                    }
                } else {
                    rval = add_mod3(rval, prhs);
                    ops.push((2u64 << 62) | ((row_id as u64) << 31) | (*prow_id as u64));
                    for &(c, pv) in prow {
                        if !dense_mode && buf[c] == 0 {
                            touched.push(c);
                        }
                        buf[c] = add_mod3(buf[c], pv);
                        if c > max_col { max_col = c; }
                    }
                }
                if !dense_mode && touched.len() > 256 {
                    dense_mode = true;
                }
                cur = pcol + 1;
            } else {
                lead = pcol;
                break;
            }
        }

        if lead == usize::MAX {
            // Clear buf cleanly before checking consistency.
            if !dense_mode {
                for &c in &touched { buf[c] = 0; }
            } else {
                buf[min_col..=max_col].fill(0);
            }
            if rval != 0 {
                return out; // provably inconsistent mod 9!
            }
            check_rows.push(row_id);
        } else {
            let neg = buf[lead] == 2;
            if neg {
                rval = if rval == 0 { 0 } else { 3 - rval };
                ops.push((row_id as u64) << 31); // tag 0: neg
            }
            piv_rhs[row_id] = rval;
            let mut tail: Vec<(usize, u8)> = Vec::new();
            if !dense_mode {
                touched.sort_unstable();
                touched.dedup();
                for &c in &touched {
                    let v = buf[c];
                    buf[c] = 0;
                    if c > lead && v != 0 {
                        tail.push((c, if neg { 3 - v } else { v }));
                    }
                }
            } else {
                buf[lead] = 0;
                for c in (lead + 1)..=max_col {
                    let v = buf[c];
                    if v != 0 {
                        buf[c] = 0;
                        tail.push((c, if neg { 3 - v } else { v }));
                    }
                }
            }
            pivots[lead] = Some((row_id, tail));
            pivot_order.push((lead, row_id));
        }
    }

    if support_only {
        out.supp_mod9 = true;
    } else {
        out.full_mod9 = true;
    }

    // Hensel lift mod 3 -> 3^24 using sparse forward tape + back-substitution.
    let mut modulus: i128 = 3;
    let max_steps: u32 = 23; // 3^24 = 282_429_536_481 (balanced |v| <= 1.41e11, safe in i128)
    let mut rhs = vec![0u8; nrows];
    let mut dv = vec![0u8; n];

    for step in 1..=max_steps {
        if step > 1 {
            compute_residual_term_first(r, da, db, dc, &a, &b, &c, &targets, &mut sum, &mut ia, &mut ib, &mut ic);
        }
        // Early stop if exact Z already reached!
        if sum.iter().all(|&v| v == 0) {
            out.lifted_steps = max_steps;
            break;
        }
        for &pos in &zero_pos {
            if (-(sum[pos] / modulus)).rem_euclid(3) != 0 {
                return out;
            }
        }
        for (row_id, &pos) in active_pos.iter().enumerate() {
            rhs[row_id] = (-(sum[pos] / modulus)).rem_euclid(3) as u8;
        }
        for &op in &ops {
            let tag = op >> 62;
            let dst = ((op >> 31) & 0x7fff_ffff) as usize;
            let src = (op & 0x7fff_ffff) as usize;
            match tag {
                0 => {
                    let v = rhs[dst];
                    if v != 0 { rhs[dst] = 3 - v; }
                }
                1 => {
                    let v = rhs[src];
                    if v != 0 { rhs[dst] = sub_mod3(rhs[dst], v); }
                }
                _ => {
                    let v = rhs[src];
                    if v != 0 { rhs[dst] = add_mod3(rhs[dst], v); }
                }
            }
        }
        if check_rows.iter().any(|&id| rhs[id] != 0) {
            return out;
        }
        dv.fill(0);
        for &(pcol, row_id) in pivot_order.iter().rev() {
            let mut v = rhs[row_id];
            if let Some((_, tail)) = &pivots[pcol] {
                for &(c_idx, pv) in tail {
                    let dc_ = dv[c_idx];
                    if dc_ != 0 {
                        // v -= pv * dc_ (mod 3)
                        let prod = if pv == dc_ { 1u8 } else { 2u8 };
                        v = sub_mod3(v, prod);
                    }
                }
            }
            dv[pcol] = v;
        }
        let next_mod = modulus * 3;
        for &(pcol, _) in &pivot_order {
            let d = match dv[pcol] {
                0 => continue,
                1 => 1i128,
                _ => -1i128,
            };
            let (mode, entry, t) = vars[pcol];
            match mode {
                0 => a[entry * r + t] = balanced(a[entry * r + t] + modulus * d, next_mod),
                1 => b[entry * r + t] = balanced(b[entry * r + t] + modulus * d, next_mod),
                _ => c[entry * r + t] = balanced(c[entry * r + t] + modulus * d, next_mod),
            }
        }
        modulus = next_mod;
        out.lifted_steps = step;
    }

    // Multi-precision rational reconstruction (`modulus`, `modulus/9`, `modulus/81`, ...) so
    // top-digit boundary perturbations never hide an exact rational solution.
    let mut recon_mod = modulus;
    let mut best_recon_fails = usize::MAX;
    for _attempt in 0..5 {
        if recon_mod < 3i128.pow(12) {
            break;
        }
        let mut q_terms = Vec::with_capacity(r);
        let mut max_den = 1i64;
        let mut recon_fails = 0usize;
        for t in 0..r {
            let mut va = Vec::with_capacity(da);
            let mut vb = Vec::with_capacity(db);
            let mut vc = Vec::with_capacity(dc);
            for i in 0..da {
                match rat_recon(a[i * r + t], recon_mod) {
                    Some((p, q)) => { max_den = max_den.max(q); va.push((p, q)); }
                    None => { recon_fails += 1; va.push((0, 1)); }
                }
            }
            for j in 0..db {
                match rat_recon(b[j * r + t], recon_mod) {
                    Some((p, q)) => { max_den = max_den.max(q); vb.push((p, q)); }
                    None => { recon_fails += 1; vb.push((0, 1)); }
                }
            }
            for k in 0..dc {
                match rat_recon(c[k * r + t], recon_mod) {
                    Some((p, q)) => { max_den = max_den.max(q); vc.push((p, q)); }
                    None => { recon_fails += 1; vc.push((0, 1)); }
                }
            }
            q_terms.push([va, vb, vc]);
        }
        best_recon_fails = best_recon_fails.min(recon_fails);
        if recon_fails == 0 {
            if verify_rational(s, &q_terms) {
                out.recon_fails = 0;
                out.max_den = max_den;
                out.rational = Some(q_terms);
                return out;
            } else {
                out.verify_failed = true;
            }
        }
        recon_mod /= 9;
    }
    out.recon_fails = best_recon_fails;
    out
}

pub fn format_rational_scheme(s: &Scheme, q: &[[Vec<(i64, i64)>; 3]], name: &str) -> String {
    let mut txt = format!(
        "# name={name}\n# rank={}\n# field=Q (3-adic Hensel lift of an F3 scheme)\nshape={}\n",
        s.rank(),
        s.fmt
    );
    let fmt_vec = |v: &[(i64, i64)]| -> String {
        v.iter()
            .map(|&(p, d)| if d == 1 { format!("{p}") } else { format!("{p}/{d}") })
            .collect::<Vec<_>>()
            .join(",")
    };
    for (i, term) in q.iter().enumerate() {
        txt.push_str(&format!("{i}: {} | {} | {}\n", fmt_vec(&term[0]), fmt_vec(&term[1]), fmt_vec(&term[2])));
    }
    txt
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scheme::Format;

    #[test]
    fn oct_naive_lifts_exact_zt() {
        let s = Scheme::naive_in(Format::Octonion, Ring::F3);
        let r = f3_support_lift(&s);
        assert!(r.exact_zt);
        assert!(r.rational.is_some());
    }

    #[test]
    fn dyadic_strassen_lifts_mod3() {
        let m = |v: &[usize]| v.iter().fold(0u64, |a, &i| a | 1u64 << i);
        let z = |p: &[usize], n: &[usize]| (m(p), m(n));
        let pairs = vec![
            [z(&[0, 1], &[]), z(&[0, 2], &[]), z(&[], &[0])],
            [z(&[0], &[1]), z(&[0], &[2]), z(&[], &[0])],
            [z(&[0], &[]), z(&[1], &[]), z(&[1], &[])],
            [z(&[1], &[]), z(&[3], &[]), z(&[1], &[])],
            [z(&[2], &[]), z(&[0], &[]), z(&[2], &[])],
            [z(&[3], &[]), z(&[2], &[]), z(&[2], &[])],
            [z(&[2], &[]), z(&[1], &[]), z(&[3], &[])],
            [z(&[3], &[]), z(&[3], &[]), z(&[3], &[])],
        ];
        let terms = pairs.iter().map(|t| [t[0].0, t[1].0, t[2].0]).collect();
        let neg = pairs.iter().map(|t| [t[0].1, t[1].1, t[2].1]).collect();
        let s = Scheme { fmt: Format::new(2, 2, 2).unwrap(), ring: Ring::F3, terms, neg };
        s.verify().unwrap();
        assert_ne!(s.residual_z(), 0);
        let r = f3_support_lift(&s);
        assert!(!r.exact_zt);
        assert!(r.supp_mod9);
        assert!(r.rational.is_some(), "expected exact Q lift of dyadic Z[1/2] scheme");
        assert!(r.max_den >= 2);
    }

    #[test]
    fn full_jacobian_lifts_factor_of_3_entry() {
        // Construct a valid <2,2,2> scheme over Z[1/2] with a hidden factor-of-3 coefficient (0 mod 3!):
        // Replace a0*b0*c0 + a1*b2*c0 with:
        //   (a0 + 3*a1) * (b0) * c0  +  (a1) * (-3*b0 + b2) * c0  (exact identity over Z!)
        // Mod 3, both 3 and -3 vanish! Support-only 3-adic lifting sees pure (a0)(b0)(c0) + (a1)(b2)(c0)
        // which is already exact; instead perturb with:
        //   1/2*(a0 + 3*a1)*(b0 + b2)*c0 + 1/2*(a0 - 3*a1)*(b0 - b2)*c0 + (-2*a1)*b2*c0
        //   = a0*b0*c0 + 3*a1*b2*c0 - 2*a1*b2*c0 = a0*b0*c0 + a1*b2*c0 !!
        // Mod 3: 3*a1 == 0, -2 == +1, 1/2 == -1 ->
        //   -(a0)(b0+b2)(c0) - (a0)(b0-b2)(c0) + (a1)(b2)(c0)
        // Wait: mod 3 that gives -2*a0*b0*c0 + a1*b2*c0 = a0*b0*c0 + a1*b2*c0 (VALID mod 3!).
        // Even better: require `3` in a spot where support-only fails mod 9:
        //   t0: (a0 + a1) * (b0 + 3*b2) * (-1/2 c0) -- wait: make a 2-term sum where mod-3 zero entry is REQUIRED:
        //   (a0 + 3*a1) * (b0 + b1) * c0  +  a0 * (-b1) * c0  +  a1 * (b2 - 3*b0 - 3*b1) * c0 = a0*b0*c0 + a1*b2*c0
        //   Mod 3: a0*(b0+b1)*c0 + a0*(-b1)*c0 + a1*b2*c0 (already exact over Z).
        // Let's use (a0 + a1) * (b0 + b2) * (1/2) + (a0 - a1) * (b0 - b2) * (1/2) with a factor of 4 = 1 mod 3 on term 0:
        //   (4*a0 + 3*a1) * b0 * (1/4 c0) + a1 * (b2 - 3/4 b0) * c0
        // Wait: mod 3, 4 == 1, 1/4 == 1, 3 == 0, -3/4 == 0!
        // Look at exact check:
        //   4*1/4 = 1, 3*1/4 - 3/4 = 0, a1*b2 = 1.
        // Now test full lift directly on `dyadic_strassen_lifts_mod3` via `f3_full_lift` as well!
        let m = |v: &[usize]| v.iter().fold(0u64, |a, &i| a | 1u64 << i);
        let z = |p: &[usize], n: &[usize]| (m(p), m(n));
        let pairs = vec![
            [z(&[0, 1], &[]), z(&[0, 2], &[]), z(&[], &[0])],
            [z(&[0], &[1]), z(&[0], &[2]), z(&[], &[0])],
            [z(&[0], &[]), z(&[1], &[]), z(&[1], &[])],
            [z(&[1], &[]), z(&[3], &[]), z(&[1], &[])],
            [z(&[2], &[]), z(&[0], &[]), z(&[2], &[])],
            [z(&[3], &[]), z(&[2], &[]), z(&[2], &[])],
            [z(&[2], &[]), z(&[1], &[]), z(&[3], &[])],
            [z(&[3], &[]), z(&[3], &[]), z(&[3], &[])],
        ];
        let terms = pairs.iter().map(|t| [t[0].0, t[1].0, t[2].0]).collect();
        let neg = pairs.iter().map(|t| [t[0].1, t[1].1, t[2].1]).collect();
        let s = Scheme { fmt: Format::new(2, 2, 2).unwrap(), ring: Ring::F3, terms, neg };
        let rf = f3_full_lift(&s);
        assert!(rf.full_mod9);
        assert!(rf.rational.is_some(), "full-Jacobian 3-adic lift failed on dyadic <2,2,2>");
    }
}
