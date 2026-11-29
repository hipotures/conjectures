//! 3-adic Hensel lifting of F3 schemes (`Ring::F3`) to exact Z or Q schemes.
//!
//! Given a verified `Ring::F3` scheme `(A, B, C)` with entries in `{-1, 0, 1}`:
//! 1. Fast exact-Z check (`residual_z() == 0`): an F3 walk can land directly on a valid `Z_T` scheme.
//! 2. Support-preserving 3-adic Hensel lift (`mod 3 -> 3^2 -> ... -> 3^20`): keeps zero entries at 0
//!    and lifts only the non-zero support using the exact Jacobian mod 3.
//! 3. Rational reconstruction via the Euclidean algorithm (`|p|, |q| <= 29524`) and exact Q
//!    verification of the Brent equations in `i128`.

use crate::scheme::{Ring, Scheme, zt};

#[derive(Clone, Debug, Default)]
pub struct F3LiftResult {
    pub exact_zt: bool,
    pub supp_mod9: bool,
    pub lifted_steps: u32,
    pub max_den: i64,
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

fn rat_recon(a: i128, modulus: i128) -> Option<(i64, i64)> {
    let a = a.rem_euclid(modulus);
    if a == 0 {
        return Some((0, 1));
    }
    let lim: i128 = 29_524; // < sqrt(3^20) / 2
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
        // Must agree with `a mod modulus`
        if (p - q * a).rem_euclid(modulus) == 0 {
            return Some((p as i64, q as i64));
        }
    }
    None
}

/// Checks if `q` satisfies the exact Brent equations for `s.fmt` over Q.
pub fn verify_rational(s: &Scheme, q: &[[Vec<(i64, i64)>; 3]]) -> bool {
    let [da, db, dc] = s.fmt.dims();
    for ia in 0..da {
        for ib in 0..db {
            for ic in 0..dc {
                let mut sum = (0i128, 1i128);
                for term in q {
                    let (na, da_) = term[0][ia];
                    if na == 0 {
                        continue;
                    }
                    let (nb, db_) = term[1][ib];
                    if nb == 0 {
                        continue;
                    }
                    let (nc, dc_) = term[2][ic];
                    if nc == 0 {
                        continue;
                    }
                    let pnum = (na as i128).checked_mul(nb as i128).and_then(|v| v.checked_mul(nc as i128));
                    let pden = (da_ as i128).checked_mul(db_ as i128).and_then(|v| v.checked_mul(dc_ as i128));
                    let (Some(pn), Some(pd)) = (pnum, pden) else {
                        return false;
                    };
                    let g = gcd_i128(pn, pd);
                    let Some(next) = rat_add(sum, (pn / g, pd / g)) else {
                        return false;
                    };
                    sum = next;
                }
                let want = s.fmt.target_entry(ia, ib, ic) as i128;
                if sum.1 != 1 || sum.0 != want {
                    return false;
                }
            }
        }
    }
    true
}

/// Fast exact-Z check + support-preserving 3-adic Hensel lift (`mod 3 -> 3^20`).
pub fn f3_support_lift(s: &Scheme) -> F3LiftResult {
    debug_assert_eq!(s.ring, Ring::F3);
    let mut out = F3LiftResult::default();
    if s.residual_z() == 0 {
        out.exact_zt = true;
        out.supp_mod9 = true;
        out.lifted_steps = 20;
        out.max_den = 1;
        let dims = s.fmt.dims();
        let mut q = Vec::with_capacity(s.rank());
        for &[a, b, c] in &s.terms {
            let va = (0..dims[0]).map(|i| (zt::coef(a, i) as i64, 1)).collect();
            let vb = (0..dims[1]).map(|i| (zt::coef(b, i) as i64, 1)).collect();
            let vc = (0..dims[2]).map(|i| (zt::coef(c, i) as i64, 1)).collect();
            q.push([va, vb, vc]);
        }
        out.rational = Some(q);
        return out;
    }

    let [da, db, dc] = s.fmt.dims();
    let m = da * db * dc;
    let r = s.rank();
    let mut a = vec![0i128; da * r];
    let mut b = vec![0i128; db * r];
    let mut c = vec![0i128; dc * r];
    for (t, &[ta, tb, tc]) in s.terms.iter().enumerate() {
        for i in 0..da {
            a[i * r + t] = zt::coef(ta, i) as i128;
        }
        for j in 0..db {
            b[j * r + t] = zt::coef(tb, j) as i128;
        }
        for k in 0..dc {
            c[k * r + t] = zt::coef(tc, k) as i128;
        }
    }

    // Collect non-zero support indices: (mode, entry, term)
    let mut supp = Vec::new();
    let mut a_col = vec![usize::MAX; da * r];
    let mut b_col = vec![usize::MAX; db * r];
    let mut c_col = vec![usize::MAX; dc * r];
    for i in 0..da {
        for t in 0..r {
            if a[i * r + t] != 0 {
                a_col[i * r + t] = supp.len();
                supp.push((0usize, i, t));
            }
        }
    }
    for j in 0..db {
        for t in 0..r {
            if b[j * r + t] != 0 {
                b_col[j * r + t] = supp.len();
                supp.push((1usize, j, t));
            }
        }
    }
    for k in 0..dc {
        for t in 0..r {
            if c[k * r + t] != 0 {
                c_col[k * r + t] = supp.len();
                supp.push((2usize, k, t));
            }
        }
    }
    let n = supp.len();

    // Compute initial residual mod 9: res1[e] = (-(val / 3)) mod 3
    let mut res = vec![0u8; m];
    for ia in 0..da {
        for ib in 0..db {
            for ic in 0..dc {
                let mut val = -(s.fmt.target_entry(ia, ib, ic) as i128);
                for t in 0..r {
                    val += a[ia * r + t] * b[ib * r + t] * c[ic * r + t];
                }
                debug_assert_eq!(val.rem_euclid(3), 0);
                res[(ia * db + ib) * dc + ic] = (-(val / 3)).rem_euclid(3) as u8;
            }
        }
    }

    // Build augmented matrix [J | res] mod 3 for the fast mod-9 filter.
    let stride = n + 1;
    let mut mat = vec![0u8; m * stride];
    for ia in 0..da {
        for ib in 0..db {
            for ic in 0..dc {
                let e = (ia * db + ib) * dc + ic;
                let row = &mut mat[e * stride..(e + 1) * stride];
                for t in 0..r {
                    let av = a[ia * r + t];
                    let bv = b[ib * r + t];
                    let cv = c[ic * r + t];
                    let ca = a_col[ia * r + t];
                    if ca != usize::MAX {
                        let v = (bv * cv).rem_euclid(3) as u8;
                        if v != 0 {
                            row[ca] = (row[ca] + v) % 3;
                        }
                    }
                    let cb = b_col[ib * r + t];
                    if cb != usize::MAX {
                        let v = (av * cv).rem_euclid(3) as u8;
                        if v != 0 {
                            row[cb] = (row[cb] + v) % 3;
                        }
                    }
                    let cc = c_col[ic * r + t];
                    if cc != usize::MAX {
                        let v = (av * bv).rem_euclid(3) as u8;
                        if v != 0 {
                            row[cc] = (row[cc] + v) % 3;
                        }
                    }
                }
                row[n] = res[e];
            }
        }
    }

    // Row-reduce [J | res] mod 3; only if consistent do we build U for higher steps.
    let mut piv_cols = Vec::with_capacity(n.min(m));
    let mut rrow = 0usize;
    for col in 0..n {
        let Some(p) = (rrow..m).find(|&i| mat[i * stride + col] != 0) else {
            continue;
        };
        if p != rrow {
            for k in col..stride {
                mat.swap(rrow * stride + k, p * stride + k);
            }
        }
        if mat[rrow * stride + col] == 2 {
            for k in col..stride {
                let v = mat[rrow * stride + k];
                if v != 0 {
                    mat[rrow * stride + k] = 3 - v;
                }
            }
        }
        for i in 0..m {
            if i == rrow {
                continue;
            }
            let f = mat[i * stride + col];
            if f == 0 {
                continue;
            }
            if f == 1 {
                for k in col..stride {
                    let v = mat[rrow * stride + k];
                    if v != 0 {
                        let x = mat[i * stride + k];
                        mat[i * stride + k] = if x >= v { x - v } else { x + 3 - v };
                    }
                }
            } else {
                for k in col..stride {
                    let v = mat[rrow * stride + k];
                    if v != 0 {
                        let x = mat[i * stride + k] + v;
                        mat[i * stride + k] = if x >= 3 { x - 3 } else { x };
                    }
                }
            }
        }
        piv_cols.push(col);
        rrow += 1;
        if rrow == m {
            break;
        }
    }
    let rank_j = rrow;
    for i in rank_j..m {
        if mat[i * stride + n] != 0 {
            return out; // provably no support-preserving 3-adic lift
        }
    }
    out.supp_mod9 = true;

    // Passed mod 9! Now compute full transformation U (m x m) once and lift to 3^20.
    let mut jm = vec![0u8; m * n];
    let mut u = vec![0u8; m * m];
    for i in 0..m {
        u[i * m + i] = 1;
    }
    for ia in 0..da {
        for ib in 0..db {
            for ic in 0..dc {
                let e = (ia * db + ib) * dc + ic;
                let row = &mut jm[e * n..(e + 1) * n];
                for t in 0..r {
                    let av = a[ia * r + t];
                    let bv = b[ib * r + t];
                    let cv = c[ic * r + t];
                    let ca = a_col[ia * r + t];
                    if ca != usize::MAX {
                        row[ca] = (row[ca] + (bv * cv).rem_euclid(3) as u8) % 3;
                    }
                    let cb = b_col[ib * r + t];
                    if cb != usize::MAX {
                        row[cb] = (row[cb] + (av * cv).rem_euclid(3) as u8) % 3;
                    }
                    let cc = c_col[ic * r + t];
                    if cc != usize::MAX {
                        row[cc] = (row[cc] + (av * bv).rem_euclid(3) as u8) % 3;
                    }
                }
            }
        }
    }
    piv_cols.clear();
    rrow = 0;
    for col in 0..n {
        let Some(p) = (rrow..m).find(|&i| jm[i * n + col] != 0) else {
            continue;
        };
        if p != rrow {
            for k in col..n {
                jm.swap(rrow * n + k, p * n + k);
            }
            for k in 0..m {
                u.swap(rrow * m + k, p * m + k);
            }
        }
        if jm[rrow * n + col] == 2 {
            for k in col..n {
                let v = jm[rrow * n + k];
                if v != 0 {
                    jm[rrow * n + k] = 3 - v;
                }
            }
            for k in 0..m {
                let v = u[rrow * m + k];
                if v != 0 {
                    u[rrow * m + k] = 3 - v;
                }
            }
        }
        for i in 0..m {
            if i == rrow {
                continue;
            }
            let f = jm[i * n + col];
            if f == 0 {
                continue;
            }
            for k in col..n {
                let v = jm[rrow * n + k];
                if v != 0 {
                    jm[i * n + k] = (jm[i * n + k] + 3 - (f * v) % 3) % 3;
                }
            }
            for k in 0..m {
                let v = u[rrow * m + k];
                if v != 0 {
                    u[i * m + k] = (u[i * m + k] + 3 - (f * v) % 3) % 3;
                }
            }
        }
        piv_cols.push(col);
        rrow += 1;
        if rrow == m {
            break;
        }
    }

    let mut modulus: i128 = 3;
    let max_steps: u32 = 19; // reaches 3^20 = 3_486_784_401
    for step in 1..=max_steps {
        for ia in 0..da {
            for ib in 0..db {
                for ic in 0..dc {
                    let mut val = -(s.fmt.target_entry(ia, ib, ic) as i128);
                    for t in 0..r {
                        val += a[ia * r + t] * b[ib * r + t] * c[ic * r + t];
                    }
                    res[(ia * db + ib) * dc + ic] = (-(val / modulus)).rem_euclid(3) as u8;
                }
            }
        }
        // rhs = U * res mod 3
        let mut rhs = vec![0u8; m];
        for i in 0..m {
            let mut acc = 0u32;
            let urow = &u[i * m..(i + 1) * m];
            for k in 0..m {
                acc += (urow[k] as u32) * (res[k] as u32);
            }
            rhs[i] = (acc % 3) as u8;
        }
        if rhs[rank_j..m].iter().any(|&v| v != 0) {
            return out;
        }
        let next_mod = modulus * 3;
        for (idx, &col) in piv_cols.iter().enumerate() {
            let dv = match rhs[idx] {
                0 => 0i128,
                1 => 1i128,
                _ => -1i128,
            };
            if dv == 0 {
                continue;
            }
            let (mode, entry, t) = supp[col];
            match mode {
                0 => a[entry * r + t] = (a[entry * r + t] + modulus * dv).rem_euclid(next_mod),
                1 => b[entry * r + t] = (b[entry * r + t] + modulus * dv).rem_euclid(next_mod),
                _ => c[entry * r + t] = (c[entry * r + t] + modulus * dv).rem_euclid(next_mod),
            }
        }
        for v in a.iter_mut().chain(b.iter_mut()).chain(c.iter_mut()) {
            *v = v.rem_euclid(next_mod);
        }
        modulus = next_mod;
        out.lifted_steps = step;
    }

    // Attempt rational reconstruction
    let mut q_terms = Vec::with_capacity(r);
    let mut max_den = 1i64;
    for t in 0..r {
        let mut va = Vec::with_capacity(da);
        let mut vb = Vec::with_capacity(db);
        let mut vc = Vec::with_capacity(dc);
        for i in 0..da {
            let Some((p, q)) = rat_recon(a[i * r + t], modulus) else { return out; };
            max_den = max_den.max(q);
            va.push((p, q));
        }
        for j in 0..db {
            let Some((p, q)) = rat_recon(b[j * r + t], modulus) else { return out; };
            max_den = max_den.max(q);
            vb.push((p, q));
        }
        for k in 0..dc {
            let Some((p, q)) = rat_recon(c[k * r + t], modulus) else { return out; };
            max_den = max_den.max(q);
            vc.push((p, q));
        }
        q_terms.push([va, vb, vc]);
    }
    if verify_rational(s, &q_terms) {
        out.max_den = max_den;
        out.rational = Some(q_terms);
    }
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
        // Exact Strassen <2,2,2>:7 with term 0 scaled by (2, 1/2, 1):
        // mod 3, 2 == -1 and 1/2 == 2 == -1, so its F3 reduction is NOT valid over Z as Z_T,
        // but 3-adic support-preserving Hensel lifting recovers an exact Q scheme!
        let z = |p: &[usize], n: &[usize]| {
            zt::pack(p.iter().fold(0, |a, &i| a | 1 << i), n.iter().fold(0, |a, &i| a | 1 << i))
        };
        let terms = vec![
            // term 0: (-A11 - A22)(-B11 - B22)(C11 + C22) --Wait: (-1)*(-1) = +1 mod 3 AND over Z!
            // Instead flip sign of ONE factor by 2: (2*(A11+A22))*(1/2*(B11+B22)) -> mod 3 both are -(A11+A22), -(B11+B22)
            // That's still valid over Z; instead use 1/2 + 1/2 = 1: split M1 into two half-terms? No, keep rank 7:
            // Use (A11+A22) + (A21+A22) = A11+A21+2*A22 -> mod 3 that's +1,+1,-1 (not Z_T!).
            // Do a genuine Z[1/2] basis change: M1=(A11+A22)(B11+B22), M2=(A21+A22)B11;
            // replace with M1' = (A11 + A21 + 2*A22)(B11 + B22) and M2' = (A21 + A22)(-B22)... wait:
            // (A11+A22)(B11+B22) + (A21+A22)B11 = (A11+A21+2*A22)(B11+B22) - (A21+A22)B22
            // Only works if C1 == C2! In Strassen, C1=(1,0,0,1), C2=(0,0,1,-1) -- different.
            // Instead use term 0 scaled by 2 in A, 2 in B, 1/4 in C: mod 3 -> (-A)(-B)(+C), still valid over Z.
            // To make residual_z != 0 while valid mod 3, use 4*M1 = (2A)(2B)(C) - 3*M1? No, just use 1/2 in A and 2 in B on
            // two terms sharing C? Even simpler: 3-adic lift of (A11+A22)(B11+B22) with A0 += 3*A0? No, mod 3 is unchanged.
            // Use a real Z[1/2] scheme: <2,2,2> rank 8 where C00 = 1/2*(a0+a1)*(b0+b2) + 1/2*(a0-a1)*(b0-b2) + ...
            // i.e. polarize a0*b0 + a1*b2 = 1/2*(a0+a1)*(b0+b2) + 1/2*(a0-a1)*(b0-b2) (mod 3: -1*(a0+a1)*(b0+b2) - 1*(a0-a1)*(b0-b2))!
            [z(&[0, 1], &[]), z(&[0, 2], &[]), z(&[], &[0])],   // -(a0+a1)(b0+b2) c0  (true coeff 1/2 = -1 mod 3)
            [z(&[0], &[1]), z(&[0], &[2]), z(&[], &[0])],       // -(a0-a1)(b0-b2) c0  (true coeff 1/2 = -1 mod 3)
            [z(&[0], &[]), z(&[1], &[]), z(&[1], &[])],         // a0 b1 c1
            [z(&[1], &[]), z(&[3], &[]), z(&[1], &[])],         // a1 b3 c1
            [z(&[2], &[]), z(&[0], &[]), z(&[2], &[])],         // a2 b0 c2
            [z(&[3], &[]), z(&[2], &[]), z(&[2], &[])],         // a3 b2 c2
            [z(&[2], &[]), z(&[1], &[]), z(&[3], &[])],         // a2 b1 c3
            [z(&[3], &[]), z(&[3], &[]), z(&[3], &[])],         // a3 b3 c3
        ];
        let s = Scheme { fmt: Format::new(2, 2, 2).unwrap(), ring: Ring::F3, terms };
        s.verify().unwrap();
        assert_ne!(s.residual_z(), 0); // NOT valid over Z as Z_T!
        let r = f3_support_lift(&s);
        assert!(!r.exact_zt);
        assert!(r.supp_mod9);
        assert!(r.rational.is_some(), "expected exact Q lift of dyadic Z[1/2] scheme");
        assert!(r.max_den >= 2);
    }
}
