//! Hybrid ALS + dual Levenberg-Marquardt solver over R for the 8x8x8 Cayley-Dickson octonion
//! multiplication tensor T_O (Agent Opus Proposal 5: decide real rank 24 vs calibrated rank 25).
//!
//! Usage:
//!   fmm oct-lm RANK STARTS [--threads N] [--seed S] [--out PATH] [--lm-steps K] [--als-steps K]

use fmm::rng::Rng;
use fmm::scheme::Format;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

const D: usize = 8;
const M: usize = 512;

/// Nonzero entries (a, b, c, val) of T_O (64 entries in {-1, +1}).
fn oct_entries() -> Vec<(usize, usize, usize, f64)> {
    let fmt = Format::parse("oct").unwrap();
    let mut out = Vec::with_capacity(64);
    for a in 0..D {
        for b in 0..D {
            for c in 0..D {
                let v = fmt.target_entry(a, b, c);
                if v != 0 {
                    out.push((a, b, c, v as f64));
                }
            }
        }
    }
    out
}

fn oct_dense() -> [f64; M] {
    let mut t = [0.0f64; M];
    for (a, b, c, v) in oct_entries() {
        t[(a * D + b) * D + c] = v;
    }
    t
}

/// Box-Muller standard normal from Rng.
fn randn(rng: &mut Rng) -> f64 {
    let u1: f64 = ((rng.next_u64() >> 11) as f64 + 0.5) * (1.0 / (1u64 << 53) as f64);
    let u2: f64 = ((rng.next_u64() >> 11) as f64) * (1.0 / (1u64 << 53) as f64);
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// In-place Cholesky factorization A = L L^T on lower triangle of an n x n row-major SPD matrix.
fn cholesky(a: &mut [f64], n: usize) -> bool {
    for i in 0..n {
        let row_i = i * n;
        for j in 0..=i {
            let row_j = j * n;
            let mut sum = a[row_i + j];
            for k in 0..j {
                sum -= a[row_i + k] * a[row_j + k];
            }
            if i == j {
                if sum <= 1e-30 || !sum.is_finite() {
                    return false;
                }
                a[row_i + j] = sum.sqrt();
            } else {
                a[row_i + j] = sum / a[row_j + j];
            }
        }
    }
    true
}

/// Solve (L L^T) x = b in-place using lower-triangular Cholesky factor `l` (n x n row-major).
fn cholesky_solve(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let row_i = i * n;
        let mut s = b[i];
        for k in 0..i {
            s -= l[row_i + k] * b[k];
        }
        b[i] = s / l[row_i + i];
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for k in (i + 1)..n {
            s -= l[k * n + i] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
}

/// Rebalance column norms so ||u_r|| = ||v_r|| = ||w_r||, returning max_r (||u_r||*||v_r||*||w_r||).
fn rebalance(u: &mut [f64], v: &mut [f64], w: &mut [f64], r: usize) -> f64 {
    let mut max_term = 0.0f64;
    for k in 0..r {
        let mut nu = 0.0;
        let mut nv = 0.0;
        let mut nw = 0.0;
        for i in 0..D {
            nu += u[i * r + k] * u[i * r + k];
            nv += v[i * r + k] * v[i * r + k];
            nw += w[i * r + k] * w[i * r + k];
        }
        nu = nu.sqrt();
        nv = nv.sqrt();
        nw = nw.sqrt();
        let prod = nu * nv * nw;
        if prod > max_term {
            max_term = prod;
        }
        if nu > 1e-15 && nv > 1e-15 && nw > 1e-15 {
            let s = prod.cbrt();
            let su = s / nu;
            let sv = s / nv;
            let sw = s / nw;
            for i in 0..D {
                u[i * r + k] *= su;
                v[i * r + k] *= sv;
                w[i * r + k] *= sw;
            }
        }
    }
    max_term
}

/// Evaluate residual res[a,b,c] = sum_k u[a,k]*v[b,k]*w[c,k] - target[a,b,c], return ||res||_2^2.
fn eval_residual(u: &[f64], v: &[f64], w: &[f64], r: usize, target: &[f64; M], res: &mut [f64; M]) -> f64 {
    for i in 0..M {
        res[i] = -target[i];
    }
    for k in 0..r {
        for a in 0..D {
            let ua = u[a * r + k];
            if ua == 0.0 {
                continue;
            }
            for b in 0..D {
                let uab = ua * v[b * r + k];
                let base = (a * D + b) * D;
                for c in 0..D {
                    res[base + c] += uab * w[c * r + k];
                }
            }
        }
    }
    let mut sq = 0.0;
    for &x in res.iter() {
        sq += x * x;
    }
    sq
}

/// One regularized ALS update of factor `mode` (0=U, 1=V, 2=W).
fn als_step_mode(
    u: &mut [f64],
    v: &mut [f64],
    w: &mut [f64],
    r: usize,
    mode: usize,
    reg: f64,
    entries: &[(usize, usize, usize, f64)],
    gram: &mut [f64],
    rhs: &mut [f64],
) {
    let (f1, f2): (&[f64], &[f64]) = match mode {
        0 => (v, w),
        1 => (u, w),
        _ => (u, v),
    };
    // Gram = (F1^T F1) * (F2^T F2) + reg * I
    for p in 0..r {
        for q in 0..=p {
            let mut g1 = 0.0;
            let mut g2 = 0.0;
            for i in 0..D {
                g1 += f1[i * r + p] * f1[i * r + q];
                g2 += f2[i * r + p] * f2[i * r + q];
            }
            let val = g1 * g2 + if p == q { reg } else { 0.0 };
            gram[p * r + q] = val;
            gram[q * r + p] = val;
        }
    }
    if !cholesky(gram, r) {
        return;
    }
    rhs.fill(0.0);
    for &(a, b, c, val) in entries {
        let (row_idx, i1, i2) = match mode {
            0 => (a, b, c),
            1 => (b, a, c),
            _ => (c, a, b),
        };
        let off = row_idx * r;
        let o1 = i1 * r;
        let o2 = i2 * r;
        for k in 0..r {
            rhs[off + k] += val * f1[o1 + k] * f2[o2 + k];
        }
    }
    for row_idx in 0..D {
        cholesky_solve(gram, r, &mut rhs[row_idx * r..(row_idx + 1) * r]);
    }
    let dst = match mode {
        0 => u,
        1 => v,
        _ => w,
    };
    dst.copy_from_slice(rhs);
}

#[derive(Clone)]
struct RunResult {
    seed: u64,
    res_l2: f64,
    max_term_norm: f64,
    u: Vec<f64>,
    v: Vec<f64>,
    w: Vec<f64>,
}

fn solve_one(
    r: usize,
    seed: u64,
    als_steps: usize,
    lm_steps: usize,
    entries: &[(usize, usize, usize, f64)],
    target: &[f64; M],
) -> RunResult {
    let mut rng = Rng::new(seed);
    let mut u = vec![0.0f64; D * r];
    let mut v = vec![0.0f64; D * r];
    let mut w = vec![0.0f64; D * r];
    for x in u.iter_mut().chain(v.iter_mut()).chain(w.iter_mut()) {
        *x = 0.5 * randn(&mut rng);
    }

    let mut gram = vec![0.0f64; r * r];
    let mut rhs = vec![0.0f64; D * r];
    for it in 0..als_steps {
        let reg = if it < als_steps / 3 {
            1e-2
        } else if it < 2 * als_steps / 3 {
            1e-4
        } else {
            1e-6
        };
        als_step_mode(&mut u, &mut v, &mut w, r, 0, reg, entries, &mut gram, &mut rhs);
        als_step_mode(&mut u, &mut v, &mut w, r, 1, reg, entries, &mut gram, &mut rhs);
        als_step_mode(&mut u, &mut v, &mut w, r, 2, reg, entries, &mut gram, &mut rhs);
        rebalance(&mut u, &mut v, &mut w, r);
    }

    // Phase 2: Dual Levenberg-Marquardt using exact 3x(64x64) block structure of J J^T (512x512).
    let mut res = [0.0f64; M];
    let mut res_try = [0.0f64; M];
    let mut sq = eval_residual(&u, &v, &w, r, target, &mut res);
    let mut lam = 1e-3f64;

    let mut jjt = vec![0.0f64; M * M];
    let mut g_vw = vec![0.0f64; 64 * 64];
    let mut g_uw = vec![0.0f64; 64 * 64];
    let mut g_uv = vec![0.0f64; 64 * 64];
    let mut vw = vec![0.0f64; 64 * r];
    let mut uw = vec![0.0f64; 64 * r];
    let mut uv = vec![0.0f64; 64 * r];
    let mut y = [0.0f64; M];
    let mut u2 = vec![0.0f64; D * r];
    let mut v2 = vec![0.0f64; D * r];
    let mut w2 = vec![0.0f64; D * r];

    for _ in 0..lm_steps {
        if sq < 1e-26 {
            break;
        }
        // Precompute pair products (64 x R)
        for i in 0..D {
            for j in 0..D {
                let p = (i * D + j) * r;
                let oi = i * r;
                let oj = j * r;
                for k in 0..r {
                    vw[p + k] = v[oi + k] * w[oj + k];
                    uw[p + k] = u[oi + k] * w[oj + k];
                    uv[p + k] = u[oi + k] * v[oj + k];
                }
            }
        }
        // Compute 64x64 Gram blocks (lower triangle)
        for p in 0..64 {
            let pp = p * r;
            for q in 0..=p {
                let qq = q * r;
                let mut svw = 0.0;
                let mut suw = 0.0;
                let mut suv = 0.0;
                for k in 0..r {
                    svw += vw[pp + k] * vw[qq + k];
                    suw += uw[pp + k] * uw[qq + k];
                    suv += uv[pp + k] * uv[qq + k];
                }
                g_vw[p * 64 + q] = svw;
                g_vw[q * 64 + p] = svw;
                g_uw[p * 64 + q] = suw;
                g_uw[q * 64 + p] = suw;
                g_uv[p * 64 + q] = suv;
                g_uv[q * 64 + p] = suv;
            }
        }

        // Try LM damping updates without recomputing Gram blocks
        let mut accepted = false;
        for _ in 0..8 {
            jjt.fill(0.0);
            // Block 1: a1 == a2 -> g_vw[(b1,c1), (b2,c2)]
            for a in 0..D {
                let abase = a * 64;
                for p in 0..64 {
                    let row = (abase + p) * M + abase;
                    let gbase = p * 64;
                    for q in 0..=p {
                        jjt[row + q] += g_vw[gbase + q];
                    }
                }
            }
            // Block 2: b1 == b2 -> g_uw[(a1,c1), (a2,c2)]
            for b in 0..D {
                for a1 in 0..D {
                    for c1 in 0..D {
                        let idx1 = (a1 * D + b) * D + c1;
                        let p = a1 * D + c1;
                        let row = idx1 * M;
                        for a2 in 0..=a1 {
                            let c2_max = if a2 == a1 { c1 } else { D - 1 };
                            for c2 in 0..=c2_max {
                                let idx2 = (a2 * D + b) * D + c2;
                                jjt[row + idx2] += g_uw[p * 64 + a2 * D + c2];
                            }
                        }
                    }
                }
            }
            // Block 3: c1 == c2 -> g_uv[(a1,b1), (a2,b2)]
            for c in 0..D {
                for a1 in 0..D {
                    for b1 in 0..D {
                        let idx1 = (a1 * D + b1) * D + c;
                        let p = a1 * D + b1;
                        let row = idx1 * M;
                        for a2 in 0..=a1 {
                            let b2_max = if a2 == a1 { b1 } else { D - 1 };
                            for b2 in 0..=b2_max {
                                let idx2 = (a2 * D + b2) * D + c;
                                jjt[row + idx2] += g_uv[p * 64 + a2 * D + b2];
                            }
                        }
                    }
                }
            }
            for i in 0..M {
                jjt[i * M + i] += lam;
                y[i] = -res[i];
            }
            if !cholesky(&mut jjt, M) {
                lam *= 10.0;
                continue;
            }
            cholesky_solve(&jjt, M, &mut y);
            // dx = J^T y
            u2.copy_from_slice(&u);
            v2.copy_from_slice(&v);
            w2.copy_from_slice(&w);
            for a in 0..D {
                for b in 0..D {
                    let ab = a * D + b;
                    let base = ab * D;
                    for c in 0..D {
                        let yi = y[base + c];
                        let p_vw = (b * D + c) * r;
                        let p_uw = (a * D + c) * r;
                        let p_uv = ab * r;
                        let oa = a * r;
                        let ob = b * r;
                        let oc = c * r;
                        for k in 0..r {
                            u2[oa + k] += yi * vw[p_vw + k];
                            v2[ob + k] += yi * uw[p_uw + k];
                            w2[oc + k] += yi * uv[p_uv + k];
                        }
                    }
                }
            }
            let sq2 = eval_residual(&u2, &v2, &w2, r, target, &mut res_try);
            if sq2 < sq {
                u.copy_from_slice(&u2);
                v.copy_from_slice(&v2);
                w.copy_from_slice(&w2);
                rebalance(&mut u, &mut v, &mut w, r);
                sq = eval_residual(&u, &v, &w, r, target, &mut res);
                lam = (lam * 0.3).max(1e-14);
                accepted = true;
                break;
            } else {
                lam *= 5.0;
                if lam > 1e8 {
                    break;
                }
            }
        }
        if !accepted {
            break;
        }
    }

    let max_term_norm = rebalance(&mut u, &mut v, &mut w, r);
    RunResult { seed, res_l2: sq.sqrt(), max_term_norm, u, v, w }
}

pub fn main(args: &[String]) -> i32 {
    if args.len() < 2 {
        eprintln!("usage: fmm oct-lm RANK STARTS [--threads N] [--seed S] [--als-steps K] [--lm-steps K] [--out PATH]");
        return 2;
    }
    let rank: usize = args[0].parse().unwrap_or(0);
    let starts: usize = args[1].parse().unwrap_or(0);
    if rank == 0 || starts == 0 {
        eprintln!("oct-lm: invalid RANK or STARTS");
        return 2;
    }
    let mut threads = 8usize;
    let mut seed0 = 700001u64;
    let mut als_steps = 250usize;
    let mut lm_steps = 80usize;
    let mut out_path: Option<String> = None;
    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "--threads" => { threads = args[i + 1].parse().unwrap_or(8); i += 2; }
            "--seed" => { seed0 = args[i + 1].parse().unwrap_or(700001); i += 2; }
            "--als-steps" => { als_steps = args[i + 1].parse().unwrap_or(250); i += 2; }
            "--lm-steps" => { lm_steps = args[i + 1].parse().unwrap_or(80); i += 2; }
            "--out" => { out_path = Some(args[i + 1].clone()); i += 2; }
            other => { eprintln!("oct-lm: unknown flag {other}"); return 2; }
        }
    }

    let entries = Arc::new(oct_entries());
    let target = Arc::new(oct_dense());
    let next_idx = Arc::new(AtomicUsize::new(0));
    let stats = Arc::new(Mutex::new((
        0usize,            // converged_bounded (res < 1e-9 && max_norm < 50)
        0usize,            // converged_unbounded (res < 1e-9 && max_norm >= 50)
        0usize,            // near (res < 1e-4)
        Option::<RunResult>::None,
    )));
    let t0 = Instant::now();

    let handles: Vec<_> = (0..threads)
        .map(|_| {
            let entries = entries.clone();
            let target = target.clone();
            let next_idx = next_idx.clone();
            let stats = stats.clone();
            std::thread::spawn(move || {
                loop {
                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= starts {
                        break;
                    }
                    let seed = seed0.wrapping_add((idx as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15));
                    let r = solve_one(rank, seed, als_steps, lm_steps, &entries, &target);
                    let mut st = stats.lock().unwrap();
                    if r.res_l2 < 1e-9 {
                        if r.max_term_norm < 50.0 {
                            st.0 += 1;
                        } else {
                            st.1 += 1;
                        }
                    } else if r.res_l2 < 1e-4 {
                        st.2 += 1;
                    }
                    let better = match &st.3 {
                        None => true,
                        Some(b) => r.res_l2 < b.res_l2,
                    };
                    if better {
                        st.3 = Some(r);
                    }
                }
            })
        })
        .collect();
    for h in handles {
        h.join().unwrap();
    }

    let st = stats.lock().unwrap();
    let el = t0.elapsed().as_secs_f64();
    let best = st.3.as_ref().unwrap();
    println!(
        "{{\"rank\":{},\"starts\":{},\"threads\":{},\"als_steps\":{},\"lm_steps\":{},\"seconds\":{:.3},\"converged_bounded\":{},\"converged_blowup\":{},\"near_1e4\":{},\"best_res_l2\":{:.6e},\"best_max_term_norm\":{:.4},\"best_seed\":{}}}",
        rank, starts, threads, als_steps, lm_steps, el, st.0, st.1, st.2, best.res_l2, best.max_term_norm, best.seed
    );
    if let Some(path) = out_path {
        let mut s = format!(
            "# oct-lm rank={} res_l2={:.6e} max_term_norm={:.4} seed={}\nshape=oct\n",
            rank, best.res_l2, best.max_term_norm, best.seed
        );
        for k in 0..rank {
            let fv = |m: &[f64]| (0..D).map(|i| format!("{:.12}", m[i * rank + k])).collect::<Vec<_>>().join(",");
            s.push_str(&format!("{k}: {} | {} | {}\n", fv(&best.u), fv(&best.v), fv(&best.w)));
        }
        if let Err(e) = std::fs::write(&path, s) {
            eprintln!("oct-lm: write {path}: {e}");
            return 2;
        }
    }
    0
}

// ================================================================================================
// Z_3-equivariant Octonion solver (`fmm oct-z3`):
// Uses the order-3 signed-permutation automorphism P3 in PSL(2,7) < G2 = Aut(O):
//   P3(e_i) = S3[i] * e_{PI3[i]},  PI3 = [0,1,4,5,6,7,2,3],  S3 = [1,1,1,1,1,-1,1,-1].
// Fix(P3) = span(e_0, e_1, e_2+e_4+e_6, e_3+e_5-e_7) is a 4D rational quaternion subalgebra H < O.
// Ansatz: n_fixed terms in Fix(P3) (12 vars each) + n_orb Z_3-orbits of 3 terms (24 vars each),
// total rank = n_fixed + 3*n_orb, solving all 512 Brent equations via the 176 Z_3-orbit equations.
// ================================================================================================

const PI3: [usize; D] = [0, 1, 4, 5, 6, 7, 2, 3];
const S3: [i32; D] = [1, 1, 1, 1, 1, -1, 1, -1];

struct Z3TermMap {
    /// For each mode m in 0..3 and coord a in 0..8: `(var_index, sign in {-1.0, +1.0})`.
    var: [[usize; D]; 3],
    sgn: [[f64; D]; 3],
}

fn verify_p3_automorphism() -> Result<(), String> {
    use fmm::scheme::OCTO_SIGN;
    // Check order 3
    for i in 0..D {
        let j = PI3[i];
        let k = PI3[j];
        let l = PI3[k];
        if l != i || S3[i] * S3[j] * S3[k] != 1 {
            return Err(format!("P3^3 != I at e_{i}"));
        }
    }
    // Check algebra automorphism: P3(e_i * e_j) == P3(e_i) * P3(e_j)
    for i in 0..D {
        for j in 0..D {
            let k = i ^ j;
            let lhs_idx = PI3[k];
            let lhs_sgn = OCTO_SIGN[i][j] * S3[k];
            let pi = PI3[i];
            let pj = PI3[j];
            let rhs_idx = pi ^ pj;
            let rhs_sgn = S3[i] * S3[j] * OCTO_SIGN[pi][pj];
            if lhs_idx != rhs_idx || lhs_sgn != rhs_sgn {
                return Err(format!("P3 fails automorphism at ({i},{j})"));
            }
        }
    }
    Ok(())
}

/// Build the 176 Z_3-orbit representatives `(a, b, c, target_val, orbit_size)` of {0..7}^3.
fn build_z3_equations(target: &[f64; M]) -> Vec<(usize, usize, usize, f64, usize)> {
    let mut seen = [false; M];
    let mut eqs = Vec::with_capacity(176);
    for a in 0..D {
        for b in 0..D {
            for c in 0..D {
                let idx = (a * D + b) * D + c;
                if seen[idx] {
                    continue;
                }
                let mut cur = (a, b, c);
                let mut sz = 0usize;
                for _ in 0..3 {
                    let id = (cur.0 * D + cur.1) * D + cur.2;
                    if !seen[id] {
                        seen[id] = true;
                        sz += 1;
                    }
                    cur = (PI3[cur.0], PI3[cur.1], PI3[cur.2]);
                }
                eqs.push((a, b, c, target[idx], sz));
            }
        }
    }
    assert_eq!(eqs.len(), 176);
    eqs
}

/// Build linear expansion maps from `n_vars = 12*n_fixed + 24*n_orb` reduced variables
/// to `rank = n_fixed + 3*n_orb` full 8D rank-1 terms.
fn build_z3_maps(n_fixed: usize, n_orb: usize) -> Vec<Z3TermMap> {
    let mut maps = Vec::with_capacity(n_fixed + 3 * n_orb);
    // Fixed basis: expand([c0, c1, c2, c3]) = [c0, c1, c2, c3, c2, c3, c2, -c3]
    const FIX_OFF: [usize; D] = [0, 1, 2, 3, 2, 3, 2, 3];
    const FIX_SGN: [f64; D] = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0];
    for j in 0..n_fixed {
        let base = j * 12;
        let mut var = [[0usize; D]; 3];
        let mut sgn = [[0.0f64; D]; 3];
        for m in 0..3 {
            for a in 0..D {
                var[m][a] = base + m * 4 + FIX_OFF[a];
                sgn[m][a] = FIX_SGN[a];
            }
        }
        maps.push(Z3TermMap { var, sgn });
    }
    // Precompute P3^p inverse maps: for p in 0..3, `(P3^p v)[dst] = s_p[src] * v[src]`
    let mut inv_src = [[0usize; D]; 3];
    let mut inv_sgn = [[1.0f64; D]; 3];
    for i in 0..D {
        let mut idx = i;
        let mut sg = 1i32;
        for p in 0..3 {
            inv_src[p][idx] = i;
            inv_sgn[p][idx] = sg as f64;
            sg *= S3[idx];
            idx = PI3[idx];
        }
    }
    let orb_base = n_fixed * 12;
    for k in 0..n_orb {
        let base = orb_base + k * 24;
        for p in 0..3 {
            let mut var = [[0usize; D]; 3];
            let mut sgn = [[0.0f64; D]; 3];
            for m in 0..3 {
                for a in 0..D {
                    var[m][a] = base + m * 8 + inv_src[p][a];
                    sgn[m][a] = inv_sgn[p][a];
                }
            }
            maps.push(Z3TermMap { var, sgn });
        }
    }
    maps
}

fn rebalance_z3(x: &mut [f64], n_fixed: usize, n_orb: usize) -> f64 {
    let mut max_term = 0.0f64;
    // Fixed terms (norm in R^8 uses weights [1,1,3,3] for [c0,c1,c2,c3])
    const FW: [f64; 4] = [1.0, 1.0, 3.0, 3.0];
    for j in 0..n_fixed {
        let b = j * 12;
        let mut n = [0.0f64; 3];
        for m in 0..3 {
            for i in 0..4 {
                n[m] += FW[i] * x[b + m * 4 + i] * x[b + m * 4 + i];
            }
            n[m] = n[m].sqrt();
        }
        let prod = n[0] * n[1] * n[2];
        if prod > max_term { max_term = prod; }
        if n[0] > 1e-15 && n[1] > 1e-15 && n[2] > 1e-15 {
            let s = prod.cbrt();
            for m in 0..3 {
                let sc = s / n[m];
                for i in 0..4 { x[b + m * 4 + i] *= sc; }
            }
        }
    }
    let ob = n_fixed * 12;
    for k in 0..n_orb {
        let b = ob + k * 24;
        let mut n = [0.0f64; 3];
        for m in 0..3 {
            for i in 0..8 {
                n[m] += x[b + m * 8 + i] * x[b + m * 8 + i];
            }
            n[m] = n[m].sqrt();
        }
        let prod = n[0] * n[1] * n[2];
        if prod > max_term { max_term = prod; }
        if n[0] > 1e-15 && n[1] > 1e-15 && n[2] > 1e-15 {
            let s = prod.cbrt();
            for m in 0..3 {
                let sc = s / n[m];
                for i in 0..8 { x[b + m * 8 + i] *= sc; }
            }
        }
    }
    max_term
}

fn eval_z3_res_and_jac(
    x: &[f64],
    maps: &[Z3TermMap],
    eqs: &[(usize, usize, usize, f64, usize)],
    res: &mut [f64],
    jac: Option<&mut [f64]>,
) -> f64 {
    let _n_eq = eqs.len();
    let n_var = x.len();
    let r = maps.len();
    let mut u = vec![[0.0f64; D]; r];
    let mut v = vec![[0.0f64; D]; r];
    let mut w = vec![[0.0f64; D]; r];
    for t in 0..r {
        for a in 0..D {
            u[t][a] = maps[t].sgn[0][a] * x[maps[t].var[0][a]];
            v[t][a] = maps[t].sgn[1][a] * x[maps[t].var[1][a]];
            w[t][a] = maps[t].sgn[2][a] * x[maps[t].var[2][a]];
        }
    }
    let mut jac_opt = jac;
    if let Some(jmat) = jac_opt.as_deref_mut() {
        jmat.fill(0.0);
    }
    let mut sq = 0.0f64;
    for (ei, &(a, b, c, tgt, sz)) in eqs.iter().enumerate() {
        let wt = if sz == 3 { 3.0f64.sqrt() } else { 1.0 };
        let mut val = -tgt;
        for t in 0..r {
            let ua = u[t][a];
            let vb = v[t][b];
            let wc = w[t][c];
            val += ua * vb * wc;
            if let Some(jmat) = jac_opt.as_deref_mut() {
                let row = ei * n_var;
                jmat[row + maps[t].var[0][a]] += wt * maps[t].sgn[0][a] * vb * wc;
                jmat[row + maps[t].var[1][b]] += wt * ua * maps[t].sgn[1][b] * wc;
                jmat[row + maps[t].var[2][c]] += wt * ua * vb * maps[t].sgn[2][c];
            }
        }
        let rv = wt * val;
        res[ei] = rv;
        sq += rv * rv;
    }
    sq
}

fn eval_z3_full512_linf(x: &[f64], maps: &[Z3TermMap], target: &[f64; M]) -> (f64, f64) {
    let r = maps.len();
    let mut u = vec![0.0f64; D * r];
    let mut v = vec![0.0f64; D * r];
    let mut w = vec![0.0f64; D * r];
    for t in 0..r {
        for a in 0..D {
            u[a * r + t] = maps[t].sgn[0][a] * x[maps[t].var[0][a]];
            v[a * r + t] = maps[t].sgn[1][a] * x[maps[t].var[1][a]];
            w[a * r + t] = maps[t].sgn[2][a] * x[maps[t].var[2][a]];
        }
    }
    let mut res = [0.0f64; M];
    let sq = eval_residual(&u, &v, &w, r, target, &mut res);
    let linf = res.iter().map(|z| z.abs()).fold(0.0f64, f64::max);
    (sq.sqrt(), linf)
}

#[derive(Clone)]
struct Z3Result {
    seed: u64,
    res_l2: f64,
    res_linf: f64,
    max_term_norm: f64,
    min_chol_diag: f64,
    x: Vec<f64>,
}

fn solve_one_z3(
    n_fixed: usize,
    n_orb: usize,
    seed: u64,
    lm_steps: usize,
    maps: &[Z3TermMap],
    eqs: &[(usize, usize, usize, f64, usize)],
    target: &[f64; M],
) -> Z3Result {
    let n_var = 12 * n_fixed + 24 * n_orb;
    let n_eq = eqs.len();
    let mut rng = Rng::new(seed);
    let mut x = vec![0.0f64; n_var];
    for v in &mut x {
        *v = 0.5 * randn(&mut rng);
    }
    let mut x2 = vec![0.0f64; n_var];
    let mut res = vec![0.0f64; n_eq];
    let mut res2 = vec![0.0f64; n_eq];
    let mut jac = vec![0.0f64; n_eq * n_var];
    let mut jjt = vec![0.0f64; n_eq * n_eq];
    let mut jjt_work = vec![0.0f64; n_eq * n_eq];
    let mut y = vec![0.0f64; n_eq];

    let mut sq = eval_z3_res_and_jac(&x, maps, eqs, &mut res, None);
    let mut lam = 1e-2f64;

    for _ in 0..lm_steps {
        if sq < 1e-29 {
            break;
        }
        sq = eval_z3_res_and_jac(&x, maps, eqs, &mut res, Some(&mut jac));
        // Compute symmetric J J^T (176 x 176)
        for i in 0..n_eq {
            let ri = i * n_var;
            for j in 0..=i {
                let rj = j * n_var;
                let mut s = 0.0;
                for k in 0..n_var {
                    s += jac[ri + k] * jac[rj + k];
                }
                jjt[i * n_eq + j] = s;
                jjt[j * n_eq + i] = s;
            }
        }
        let mut accepted = false;
        for _ in 0..10 {
            jjt_work.copy_from_slice(&jjt);
            for i in 0..n_eq {
                jjt_work[i * n_eq + i] += lam;
                y[i] = -res[i];
            }
            if !cholesky(&mut jjt_work, n_eq) {
                lam *= 10.0;
                continue;
            }
            cholesky_solve(&jjt_work, n_eq, &mut y);
            // x2 = x + J^T y
            x2.copy_from_slice(&x);
            for i in 0..n_eq {
                let yi = y[i];
                let ri = i * n_var;
                for k in 0..n_var {
                    x2[k] += yi * jac[ri + k];
                }
            }
            let sq2 = eval_z3_res_and_jac(&x2, maps, eqs, &mut res2, None);
            if sq2 < sq {
                x.copy_from_slice(&x2);
                rebalance_z3(&mut x, n_fixed, n_orb);
                sq = eval_z3_res_and_jac(&x, maps, eqs, &mut res, None);
                lam = (lam * 0.25).max(1e-15);
                accepted = true;
                break;
            } else {
                lam *= 5.0;
                if lam > 1e8 {
                    break;
                }
            }
        }
        if !accepted {
            break;
        }
    }

    let max_term_norm = rebalance_z3(&mut x, n_fixed, n_orb);
    let (res_l2, res_linf) = eval_z3_full512_linf(&x, maps, target);
    // Check full row rank of J (176 x n_var) via unregularized Cholesky of J J^T
    let mut min_chol_diag = 0.0f64;
    if res_l2 < 1e-10 {
        eval_z3_res_and_jac(&x, maps, eqs, &mut res, Some(&mut jac));
        for i in 0..n_eq {
            let ri = i * n_var;
            for j in 0..=i {
                let rj = j * n_var;
                let mut s = 0.0;
                for k in 0..n_var {
                    s += jac[ri + k] * jac[rj + k];
                }
                jjt[i * n_eq + j] = s;
                jjt[j * n_eq + i] = s;
            }
        }
        if cholesky(&mut jjt, n_eq) {
            min_chol_diag = (0..n_eq).map(|i| jjt[i * n_eq + i]).fold(f64::INFINITY, f64::min);
        }
    }
    Z3Result { seed, res_l2, res_linf, max_term_norm, min_chol_diag, x }
}

pub fn z3_main(args: &[String]) -> i32 {
    if args.len() < 3 {
        eprintln!("usage: fmm oct-z3 N_FIXED N_ORB STARTS [--threads N] [--seed S] [--lm-steps K] [--out PATH]");
        return 2;
    }
    if let Err(e) = verify_p3_automorphism() {
        eprintln!("oct-z3: {e}");
        return 2;
    }
    let n_fixed: usize = args[0].parse().unwrap_or(0);
    let n_orb: usize = args[1].parse().unwrap_or(0);
    let starts: usize = args[2].parse().unwrap_or(0);
    if n_fixed + 3 * n_orb == 0 || starts == 0 {
        eprintln!("oct-z3: invalid N_FIXED/N_ORB/STARTS");
        return 2;
    }
    let mut threads = 8usize;
    let mut seed0 = 700001u64;
    let mut lm_steps = 200usize;
    let mut out_path: Option<String> = None;
    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--threads" => { threads = args[i + 1].parse().unwrap_or(8); i += 2; }
            "--seed" => { seed0 = args[i + 1].parse().unwrap_or(700001); i += 2; }
            "--lm-steps" => { lm_steps = args[i + 1].parse().unwrap_or(200); i += 2; }
            "--out" => { out_path = Some(args[i + 1].clone()); i += 2; }
            other => { eprintln!("oct-z3: unknown flag {other}"); return 2; }
        }
    }

    let target = Arc::new(oct_dense());
    let eqs = Arc::new(build_z3_equations(&target));
    let maps = Arc::new(build_z3_maps(n_fixed, n_orb));
    let next_idx = Arc::new(AtomicUsize::new(0));
    let stats = Arc::new(Mutex::new((0usize, 0usize, 0usize, Option::<Z3Result>::None)));
    let t0 = Instant::now();

    let handles: Vec<_> = (0..threads)
        .map(|_| {
            let (target, eqs, maps, next_idx, stats) = (target.clone(), eqs.clone(), maps.clone(), next_idx.clone(), stats.clone());
            std::thread::spawn(move || {
                loop {
                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= starts { break; }
                    let seed = seed0.wrapping_add((idx as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15));
                    let r = solve_one_z3(n_fixed, n_orb, seed, lm_steps, &maps, &eqs, &target);
                    let mut st = stats.lock().unwrap();
                    if r.res_l2 < 1e-11 {
                        if r.max_term_norm < 50.0 { st.0 += 1; } else { st.1 += 1; }
                    } else if r.res_l2 < 1e-4 {
                        st.2 += 1;
                    }
                    let better = match &st.3 {
                        None => true,
                        Some(b) => (r.res_l2 < 1e-11 && b.res_l2 >= 1e-11)
                            || (r.res_l2 < 1e-11 && b.res_l2 < 1e-11 && r.max_term_norm < b.max_term_norm)
                            || (r.res_l2 >= 1e-11 && r.res_l2 < b.res_l2),
                    };
                    if better { st.3 = Some(r); }
                }
            })
        })
        .collect();
    for h in handles { h.join().unwrap(); }

    let st = stats.lock().unwrap();
    let el = t0.elapsed().as_secs_f64();
    let best = st.3.as_ref().unwrap();
    let rank = n_fixed + 3 * n_orb;
    println!(
        "{{\"cmd\":\"oct-z3\",\"n_fixed\":{},\"n_orb\":{},\"rank\":{},\"n_vars\":{},\"n_eqs\":{},\"starts\":{},\"seconds\":{:.3},\"converged_bounded\":{},\"converged_blowup\":{},\"near_1e4\":{},\"best_res_l2\":{:.6e},\"best_res_linf\":{:.6e},\"best_max_term_norm\":{:.4},\"best_min_chol_diag\":{:.6e},\"best_seed\":{}}}",
        n_fixed, n_orb, rank, 12 * n_fixed + 24 * n_orb, eqs.len(), starts, el,
        st.0, st.1, st.2, best.res_l2, best.res_linf, best.max_term_norm, best.min_chol_diag, best.seed
    );
    if let Some(path) = out_path {
        let mut s = format!(
            "# oct-z3 n_fixed={} n_orb={} rank={} res_l2={:.6e} res_linf={:.6e} max_term_norm={:.4} min_chol_diag={:.6e} seed={}\nshape=oct\n",
            n_fixed, n_orb, rank, best.res_l2, best.res_linf, best.max_term_norm, best.min_chol_diag, best.seed
        );
        for (t, mp) in maps.iter().enumerate() {
            let fv = |m: usize| (0..D).map(|a| format!("{:.16}", mp.sgn[m][a] * best.x[mp.var[m][a]])).collect::<Vec<_>>().join(",");
            s.push_str(&format!("{t}: {} | {} | {}\n", fv(0), fv(1), fv(2)));
        }
        if let Err(e) = std::fs::write(&path, s) {
            eprintln!("oct-z3: write {path}: {e}");
            return 2;
        }
    }
    0
}

/// Build kappa-symmetric Z3 ansatz: `n_fix_pairs` conjugate pairs of fixed terms (2*n_fix_pairs terms)
/// + `n_orb_pairs` conjugate pairs of Z3-orbits (6*n_orb_pairs terms), where conjugation
/// kappa(e_0) = +e_0, kappa(e_i) = -e_i (i >= 1) sends (u, v, w) -> (kappa(v), kappa(u), kappa(w)).
fn build_z3_kappa_maps(n_fix_pairs: usize, n_orb_pairs: usize) -> (Vec<Z3TermMap>, usize) {
    const FIX_OFF: [usize; D] = [0, 1, 2, 3, 2, 3, 2, 3];
    const FIX_SGN: [f64; D] = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0];
    const KAP: [f64; D] = [1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0, -1.0];
    let mut maps = Vec::with_capacity(2 * n_fix_pairs + 6 * n_orb_pairs);
    for j in 0..n_fix_pairs {
        let base = j * 12;
        let (mut v0, mut s0) = ([[0usize; D]; 3], [[0.0f64; D]; 3]);
        let (mut v1, mut s1) = ([[0usize; D]; 3], [[0.0f64; D]; 3]);
        for m in 0..3 {
            let m_swap = match m { 0 => 1, 1 => 0, _ => 2 };
            for a in 0..D {
                v0[m][a] = base + m * 4 + FIX_OFF[a];
                s0[m][a] = FIX_SGN[a];
                v1[m][a] = base + m_swap * 4 + FIX_OFF[a];
                s1[m][a] = KAP[a] * FIX_SGN[a];
            }
        }
        maps.push(Z3TermMap { var: v0, sgn: s0 });
        maps.push(Z3TermMap { var: v1, sgn: s1 });
    }
    let mut inv_src = [[0usize; D]; 3];
    let mut inv_sgn = [[1.0f64; D]; 3];
    for i in 0..D {
        let mut idx = i;
        let mut sg = 1i32;
        for p in 0..3 {
            inv_src[p][idx] = i;
            inv_sgn[p][idx] = sg as f64;
            sg *= S3[idx];
            idx = PI3[idx];
        }
    }
    let orb_base = n_fix_pairs * 12;
    for k in 0..n_orb_pairs {
        let base = orb_base + k * 24;
        for p in 0..3 {
            let (mut v0, mut s0) = ([[0usize; D]; 3], [[0.0f64; D]; 3]);
            let (mut v1, mut s1) = ([[0usize; D]; 3], [[0.0f64; D]; 3]);
            for m in 0..3 {
                let m_swap = match m { 0 => 1, 1 => 0, _ => 2 };
                for a in 0..D {
                    v0[m][a] = base + m * 8 + inv_src[p][a];
                    s0[m][a] = inv_sgn[p][a];
                    v1[m][a] = base + m_swap * 8 + inv_src[p][a];
                    s1[m][a] = KAP[a] * inv_sgn[p][a];
                }
            }
            maps.push(Z3TermMap { var: v0, sgn: s0 });
            maps.push(Z3TermMap { var: v1, sgn: s1 });
        }
    }
    (maps, n_fix_pairs * 12 + n_orb_pairs * 24)
}

/// Find signed-permutation involutions P2 in Aut(O) normalizing <P3> (P2*P3*P2 = P3^-1).
fn find_s3_involution() -> Option<([usize; D], [i32; D])> {
    use fmm::scheme::OCTO_SIGN;
    // P2 fixes e_0 (sign +1) and permutes {1..7}. Search involutions on {1..7} normalizing PI3.
    // Cycles of PI3 on {1..7}: {1}, (2,4,6), (3,5,7).
    // P2*PI3*P2 = PI3^2 requires: P2 fixes 1, and either fixes each 3-cycle (reversing it) or swaps the two 3-cycles.
    // Let's try reversing both 3-cycles (fixing 2, 4<->6 or fixing 4, 2<->6, etc.) and swapping 3-cycles.
    let mut cands: Vec<[usize; D]> = Vec::new();
    let c1 = [2usize, 4, 6];
    let c2 = [3usize, 5, 7];
    // Type A: preserve each 3-cycle and reverse it
    for i in 0..3 {
        for j in 0..3 {
            let mut p = [0, 1, 0, 0, 0, 0, 0, 0];
            p[c1[i]] = c1[i];
            p[c1[(i + 1) % 3]] = c1[(i + 2) % 3];
            p[c1[(i + 2) % 3]] = c1[(i + 1) % 3];
            p[c2[j]] = c2[j];
            p[c2[(j + 1) % 3]] = c2[(j + 2) % 3];
            p[c2[(j + 2) % 3]] = c2[(j + 1) % 3];
            cands.push(p);
        }
    }
    // Type B: swap the two 3-cycles with reversal
    for sh in 0..3 {
        let mut p = [0, 1, 0, 0, 0, 0, 0, 0];
        for i in 0..3 {
            let j = (sh + 3 - i) % 3;
            p[c1[i]] = c2[j];
            p[c2[j]] = c1[i];
        }
        cands.push(p);
    }
    for pi2 in cands {
        for mask in 0u32..128 {
            let mut s2 = [1i32; D];
            for i in 1..D {
                if (mask >> (i - 1)) & 1 == 1 { s2[i] = -1; }
            }
            // Check P2^2 == I
            let mut ok = true;
            for i in 0..D {
                if pi2[pi2[i]] != i || s2[i] * s2[pi2[i]] != 1 { ok = false; break; }
            }
            if !ok { continue; }
            // Check P2 * P3 * P2 == P3^2
            for i in 0..D {
                let a = pi2[i];
                let b = PI3[a];
                let c = pi2[b];
                let lhs_s = s2[i] * S3[a] * s2[b];
                let r1 = PI3[i];
                let r2 = PI3[r1];
                let rhs_s = S3[i] * S3[r1];
                if c != r2 || lhs_s != rhs_s { ok = false; break; }
            }
            if !ok { continue; }
            // Check algebra automorphism
            for i in 0..D {
                for j in 0..D {
                    let k = i ^ j;
                    if pi2[k] != (pi2[i] ^ pi2[j]) || OCTO_SIGN[i][j] * s2[k] != s2[i] * s2[j] * OCTO_SIGN[pi2[i]][pi2[j]] {
                        ok = false;
                        break;
                    }
                }
                if !ok { break; }
            }
            if ok {
                return Some((pi2, s2));
            }
        }
    }
    None
}

/// Build S3-equivariant ansatz (generated by P3 and P2 with P2*P3*P2 = P3^2):
/// `n_fix_pairs` P2-pairs in Fix(P3) (2*n_fix_pairs terms) + `n_s3_orbs` full S3-orbits of size 6 (6*n_s3_orbs terms).
fn build_s3_maps(pi2: [usize; D], s2: [i32; D], n_fix_pairs: usize, n_s3_orbs: usize) -> (Vec<Z3TermMap>, usize) {
    const FIX_OFF: [usize; D] = [0, 1, 2, 3, 2, 3, 2, 3];
    const FIX_SGN: [f64; D] = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0];
    // Compute 6 elements of S3: g = P2^q * P3^p (q in 0..2, p in 0..3)
    let mut inv_src = [[0usize; D]; 6];
    let mut inv_sgn = [[1.0f64; D]; 6];
    for i in 0..D {
        let mut idx = i;
        let mut sg = 1i32;
        for p in 0..3 {
            inv_src[p][idx] = i;
            inv_sgn[p][idx] = sg as f64;
            let idx2 = pi2[idx];
            let sg2 = sg * s2[idx];
            inv_src[3 + p][idx2] = i;
            inv_sgn[3 + p][idx2] = sg2 as f64;
            sg *= S3[idx];
            idx = PI3[idx];
        }
    }
    let mut maps = Vec::with_capacity(2 * n_fix_pairs + 6 * n_s3_orbs);
    for j in 0..n_fix_pairs {
        let base = j * 12;
        let (mut v0, mut s0) = ([[0usize; D]; 3], [[0.0f64; D]; 3]);
        let (mut v1, mut s1) = ([[0usize; D]; 3], [[0.0f64; D]; 3]);
        for m in 0..3 {
            for a in 0..D {
                v0[m][a] = base + m * 4 + FIX_OFF[a];
                s0[m][a] = FIX_SGN[a];
                // Apply P2 to fixed vector: (P2 v)[a] = s2[pi2[a]] * v[pi2[a]]
                let src = pi2[a];
                v1[m][a] = base + m * 4 + FIX_OFF[src];
                s1[m][a] = (s2[src] as f64) * FIX_SGN[src];
            }
        }
        maps.push(Z3TermMap { var: v0, sgn: s0 });
        maps.push(Z3TermMap { var: v1, sgn: s1 });
    }
    let orb_base = n_fix_pairs * 12;
    for k in 0..n_s3_orbs {
        let base = orb_base + k * 24;
        for g in 0..6 {
            let (mut v, mut s) = ([[0usize; D]; 3], [[0.0f64; D]; 3]);
            for m in 0..3 {
                for a in 0..D {
                    v[m][a] = base + m * 8 + inv_src[g][a];
                    s[m][a] = inv_sgn[g][a];
                }
            }
            maps.push(Z3TermMap { var: v, sgn: s });
        }
    }
    (maps, n_fix_pairs * 12 + n_s3_orbs * 24)
}

fn solve_generic_maps(
    n_var: usize,
    maps: &[Z3TermMap],
    eqs: &[(usize, usize, usize, f64, usize)],
    target: &[f64; M],
    seed: u64,
    lm_steps: usize,
) -> (f64, f64, f64, Vec<f64>) {
    let n_eq = eqs.len();
    let mut rng = Rng::new(seed);
    let mut x: Vec<f64> = (0..n_var).map(|_| 0.5 * randn(&mut rng)).collect();
    let mut x2 = vec![0.0f64; n_var];
    let mut res = vec![0.0f64; n_eq];
    let mut res2 = vec![0.0f64; n_eq];
    let mut jac = vec![0.0f64; n_eq * n_var];
    let mut jjt = vec![0.0f64; n_eq * n_eq];
    let mut jjt_w = vec![0.0f64; n_eq * n_eq];
    let mut y = vec![0.0f64; n_eq];
    let mut sq = eval_z3_res_and_jac(&x, maps, eqs, &mut res, None);
    let mut lam = 1e-2f64;
    for _ in 0..lm_steps {
        if sq < 1e-29 { break; }
        sq = eval_z3_res_and_jac(&x, maps, eqs, &mut res, Some(&mut jac));
        for i in 0..n_eq {
            let ri = i * n_var;
            for j in 0..=i {
                let rj = j * n_var;
                let mut s = 0.0;
                for k in 0..n_var { s += jac[ri + k] * jac[rj + k]; }
                jjt[i * n_eq + j] = s;
                jjt[j * n_eq + i] = s;
            }
        }
        let mut accepted = false;
        for _ in 0..10 {
            jjt_w.copy_from_slice(&jjt);
            for i in 0..n_eq {
                jjt_w[i * n_eq + i] += lam;
                y[i] = -res[i];
            }
            if !cholesky(&mut jjt_w, n_eq) { lam *= 10.0; continue; }
            cholesky_solve(&jjt_w, n_eq, &mut y);
            x2.copy_from_slice(&x);
            for i in 0..n_eq {
                let yi = y[i];
                let ri = i * n_var;
                for k in 0..n_var { x2[k] += yi * jac[ri + k]; }
            }
            let sq2 = eval_z3_res_and_jac(&x2, maps, eqs, &mut res2, None);
            if sq2 < sq {
                x.copy_from_slice(&x2);
                sq = sq2;
                lam = (lam * 0.25).max(1e-15);
                accepted = true;
                break;
            } else {
                lam *= 5.0;
                if lam > 1e8 { break; }
            }
        }
        if !accepted { break; }
    }
    let (l2, linf) = eval_z3_full512_linf(&x, maps, target);
    let max_abs = x.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
    (l2, linf, max_abs, x)
}

/// Projected L1 sparsification + greedy zero-pinning along the 40D Z3 rank-24 manifold.
fn sparsify_z3_solution(
    x_init: &[f64],
    n_fixed: usize,
    n_orb: usize,
    maps: &[Z3TermMap],
    eqs: &[(usize, usize, usize, f64, usize)],
    target: &[f64; M],
) -> (Vec<f64>, usize, usize, f64, f64) {
    let n_var = x_init.len();
    let n_eq = eqs.len();
    let mut x = x_init.to_vec();
    let mut pinned = vec![false; n_var];

    // Step 1: Gauge-fix 24 coords (largest entry in u and v of each of the 12 generators -> +1.0)
    let mut gauge_pin = |base: usize, len: usize| {
        for m in 0..2 {
            let mut best_i = 0;
            let mut best_v = 0.0;
            for i in 0..len {
                let a = x[base + m * len + i].abs();
                if a > best_v { best_v = a; best_i = i; }
            }
            let sc = x[base + m * len + best_i];
            if sc.abs() > 1e-12 {
                for i in 0..len { x[base + m * len + i] /= sc; }
                for i in 0..len { x[base + 2 * len + i] *= sc; }
                x[base + m * len + best_i] = 1.0;
                pinned[base + m * len + best_i] = true;
            }
        }
    };
    for j in 0..n_fixed { gauge_pin(j * 12, 4); }
    for k in 0..n_orb { gauge_pin(n_fixed * 12 + k * 24, 8); }

    let mut res = vec![0.0f64; n_eq];
    let mut jac = vec![0.0f64; n_eq * n_var];
    let mut g = vec![0.0f64; n_eq * n_eq];
    let mut y = vec![0.0f64; n_eq];

    let newton_retract = |xv: &mut [f64], pin: &[bool], res: &mut [f64], jac: &mut [f64], g: &mut [f64], y: &mut [f64], steps: usize| -> Option<f64> {
        let free: Vec<usize> = (0..n_var).filter(|&c| !pin[c]).collect();
        let mut last_min_d = 0.0;
        for _ in 0..steps {
            let sq = eval_z3_res_and_jac(xv, maps, eqs, res, Some(jac));
            for i in 0..n_eq {
                let ri = i * n_var;
                for j in 0..=i {
                    let rj = j * n_var;
                    let mut s = 0.0;
                    for &c in &free { s += jac[ri + c] * jac[rj + c]; }
                    g[i * n_eq + j] = s;
                    g[j * n_eq + i] = s;
                }
            }
            if !cholesky(g, n_eq) { return None; }
            last_min_d = (0..n_eq).map(|i| g[i * n_eq + i]).fold(f64::INFINITY, f64::min);
            if last_min_d < 1e-5 { return None; }
            for i in 0..n_eq { y[i] = -res[i]; }
            cholesky_solve(g, n_eq, y);
            let mut step_sq = 0.0;
            for &c in &free {
                let mut d = 0.0;
                for i in 0..n_eq { d += jac[i * n_var + c] * y[i]; }
                xv[c] += d;
                step_sq += d * d;
            }
            if sq < 1e-28 && step_sq < 1e-28 { break; }
        }
        let sq = eval_z3_res_and_jac(xv, maps, eqs, res, None);
        if sq < 1e-24 { Some(last_min_d) } else { None }
    };

    // Step 2: Projected L1 flow + greedy zero-pinning
    for _round in 0..30 {
        let free: Vec<usize> = (0..n_var).filter(|&c| !pinned[c]).collect();
        if free.len() <= n_eq { break; }
        // Run 40 projected L1 flow steps along the manifold
        for it in 0..40 {
            let eps = if it < 20 { 5e-2 } else { 5e-3 };
            eval_z3_res_and_jac(&x, maps, eqs, &mut res, Some(&mut jac));
            for i in 0..n_eq {
                let ri = i * n_var;
                for j in 0..=i {
                    let rj = j * n_var;
                    let mut s = 0.0;
                    for &c in &free { s += jac[ri + c] * jac[rj + c]; }
                    g[i * n_eq + j] = s;
                    g[j * n_eq + i] = s;
                }
            }
            if !cholesky(&mut g, n_eq) { break; }
            // L1 negative gradient on free coords
            let mut grad = vec![0.0f64; free.len()];
            for (idx, &c) in free.iter().enumerate() {
                grad[idx] = -x[c] / (x[c].abs() + eps);
            }
            // Project onto ker(J_free): d = grad - J_free^T G^{-1} (J_free grad)
            for i in 0..n_eq {
                let ri = i * n_var;
                let mut s = 0.0;
                for (idx, &c) in free.iter().enumerate() { s += jac[ri + c] * grad[idx]; }
                y[i] = s;
            }
            cholesky_solve(&g, n_eq, &mut y);
            let mut max_d = 0.0f64;
            for (idx, &c) in free.iter().enumerate() {
                let mut corr = 0.0;
                for i in 0..n_eq { corr += jac[i * n_var + c] * y[i]; }
                grad[idx] -= corr;
                max_d = max_d.max(grad[idx].abs());
            }
            if max_d < 1e-12 { break; }
            let mut step = 0.08 / max_d;
            for _ in 0..5 {
                let mut x_try = x.clone();
                for (idx, &c) in free.iter().enumerate() { x_try[c] += step * grad[idx]; }
                if let Some(_) = newton_retract(&mut x_try, &pinned, &mut res, &mut jac, &mut g, &mut y, 6) {
                    let max_a = x_try.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
                    if max_a < 25.0 {
                        x = x_try;
                        break;
                    }
                }
                step *= 0.4;
            }
        }
        // Try greedily pinning the smallest free coordinate to exact 0.0
        let mut order: Vec<usize> = free.clone();
        order.sort_by(|&a, &b| x[a].abs().partial_cmp(&x[b].abs()).unwrap());
        let mut pinned_one = false;
        for &c in order.iter().take(12) {
            let mut p_try = pinned.clone();
            p_try[c] = true;
            let mut x_try = x.clone();
            // Homotopy in 4 steps from x[c] -> 0
            let v0 = x_try[c];
            let mut ok = true;
            for s in 1..=4 {
                x_try[c] = v0 * (1.0 - (s as f64) / 4.0);
                if newton_retract(&mut x_try, &p_try, &mut res, &mut jac, &mut g, &mut y, 8).is_none() {
                    ok = false;
                    break;
                }
            }
            if ok {
                let max_a = x_try.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
                if max_a < 25.0 {
                    x = x_try;
                    pinned = p_try;
                    pinned_one = true;
                    break;
                }
            }
        }
        if !pinned_one { break; }
    }

    let n_zeros = x.iter().filter(|&&v| v.abs() < 1e-10).count();
    let n_ones = x.iter().filter(|&&v| (v.abs() - 1.0).abs() < 1e-10).count();
    let (l2, linf) = eval_z3_full512_linf(&x, maps, target);
    (x, n_zeros, n_ones, l2, linf)
}

pub fn z3_opt_main(args: &[String]) -> i32 {
    if let Err(e) = verify_p3_automorphism() {
        eprintln!("oct-z3-opt: {e}");
        return 2;
    }
    let mode = args.first().map(|s| s.as_str()).unwrap_or("all");
    let target = oct_dense();
    let eqs = build_z3_equations(&target);

    if mode == "sym" || mode == "all" {
        // 1. Test kappa-symmetric Z3 (3 fixed pairs + 3 orbit pairs = 24 terms, 108 vars)
        let (kmaps, kvar) = build_z3_kappa_maps(3, 3);
        let mut best_k = (1e9f64, 1e9f64, 0.0f64, 0u64);
        let mut conv_k = 0usize;
        for s in 0..80u64 {
            let seed = 810001u64.wrapping_add(s.wrapping_mul(0x9e37_79b9_7f4a_7c15));
            let (l2, linf, ma, _) = solve_generic_maps(kvar, &kmaps, &eqs, &target, seed, 200);
            if l2 < 1e-11 && ma < 50.0 { conv_k += 1; }
            if l2 < best_k.0 { best_k = (l2, linf, ma, seed); }
        }
        println!(
            "kappa-Z3 (3+3 pairs, rank=24, vars={kvar}): conv={conv_k}/80 best_l2={:.3e} linf={:.3e} max_abs={:.3}",
            best_k.0, best_k.1, best_k.2
        );

        // 2. Test S3-equivariant (find P2 normalizing P3)
        if let Some((pi2, s2)) = find_s3_involution() {
            println!("Found S3 involution P2: pi2={pi2:?} s2={s2:?}");
            let (smaps, svar) = build_s3_maps(pi2, s2, 3, 3);
            let mut best_s = (1e9f64, 1e9f64, 0.0f64, 0u64);
            let mut conv_s = 0usize;
            for s in 0..80u64 {
                let seed = 820001u64.wrapping_add(s.wrapping_mul(0x9e37_79b9_7f4a_7c15));
                let (l2, linf, ma, _) = solve_generic_maps(svar, &smaps, &eqs, &target, seed, 200);
                if l2 < 1e-11 && ma < 50.0 { conv_s += 1; }
                if l2 < best_s.0 { best_s = (l2, linf, ma, seed); }
            }
            println!(
                "S3 (3 fix-pairs + 3 S3-orbs, rank=24, vars={svar}): conv={conv_s}/80 best_l2={:.3e} linf={:.3e} max_abs={:.3}",
                best_s.0, best_s.1, best_s.2
            );
        } else {
            println!("No signed-permutation S3 involution found normalizing P3.");
        }
    }

    if mode == "sparse" || mode == "all" {
        let maps = build_z3_maps(6, 6);
        let mut tried = 0usize;
        for s in 0..40u64 {
            let seed = 700001u64.wrapping_add(s.wrapping_mul(0x9e37_79b9_7f4a_7c15));
            let r = solve_one_z3(6, 6, seed, 200, &maps, &eqs, &target);
            if r.res_l2 < 1e-12 && r.max_term_norm < 25.0 && r.min_chol_diag > 1e-2 {
                tried += 1;
                let (xs, nz, n1, l2, linf) = sparsify_z3_solution(&r.x, 6, 6, &maps, &eqs, &target);
                // Count near-rationals with den <= 12
                let mut near_q = 0usize;
                for &v in &xs {
                    if v.abs() < 1e-10 { near_q += 1; continue; }
                    for d in 1..=12 {
                        let p = (v * (d as f64)).round();
                        if (v - p / (d as f64)).abs() < 1e-7 { near_q += 1; break; }
                    }
                }
                let max_a = xs.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
                println!(
                    "sparse#{tried} seed={seed}: zeros={nz}/216 ones={n1} near_Q12={near_q}/216 res_l2={l2:.3e} linf={linf:.3e} max_abs={max_a:.3}"
                );
                if tried >= 8 { break; }
            }
        }
    }
    0
}

/// Build the 88 non-trivial S3-orbit representatives `(a, b, c, target_val, orbit_size)` of {0..7}^3
/// under <P3, P2>, skipping the 32 orbits whose stabilizer contains a sign-reversing element
/// (where every S3-equivariant tensor vanishes identically).
fn build_s3_equations(pi2: [usize; D], s2: [i32; D], target: &[f64; M]) -> Vec<(usize, usize, usize, f64, usize)> {
    // Build all 6 signed permutations g = P2^q * P3^p
    let mut gp = [[0usize; D]; 6];
    let mut gs = [[1i32; D]; 6];
    for i in 0..D {
        let mut idx = i;
        let mut sg = 1i32;
        for p in 0..3 {
            gp[p][i] = idx;
            gs[p][i] = sg;
            gp[3 + p][i] = pi2[idx];
            gs[3 + p][i] = sg * s2[idx];
            sg *= S3[idx];
            idx = PI3[idx];
        }
    }
    let mut seen = [false; M];
    let mut eqs = Vec::with_capacity(88);
    for a in 0..D {
        for b in 0..D {
            for c in 0..D {
                let idx = (a * D + b) * D + c;
                if seen[idx] { continue; }
                let mut sz = 0usize;
                let mut anti_fixed = false;
                for g in 0..6 {
                    let (ta, tb, tc) = (gp[g][a], gp[g][b], gp[g][c]);
                    if ta == a && tb == b && tc == c && gs[g][a] * gs[g][b] * gs[g][c] == -1 {
                        anti_fixed = true;
                    }
                    let id = (ta * D + tb) * D + tc;
                    if !seen[id] { seen[id] = true; sz += 1; }
                }
                if anti_fixed {
                    assert_eq!(target[idx], 0.0, "target nonzero on sign-canceling S3 orbit");
                } else {
                    eqs.push((a, b, c, target[idx], sz));
                }
            }
        }
    }
    assert_eq!(eqs.len(), 88);
    eqs
}

/// Invert a square n x n row-major f64 matrix using Gaussian elimination with partial pivoting.
fn invert_square_f64(a_in: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut a = a_in.to_vec();
    let mut inv = vec![0.0f64; n * n];
    for i in 0..n { inv[i * n + i] = 1.0; }
    for col in 0..n {
        let mut piv = col;
        let mut best = a[col * n + col].abs();
        for r in (col + 1)..n {
            let v = a[r * n + col].abs();
            if v > best { best = v; piv = r; }
        }
        if best < 1e-13 { return None; }
        if piv != col {
            for c in 0..n {
                a.swap(col * n + c, piv * n + c);
                inv.swap(col * n + c, piv * n + c);
            }
        }
        let diag = a[col * n + col];
        for c in 0..n {
            a[col * n + c] /= diag;
            inv[col * n + c] /= diag;
        }
        for r in 0..n {
            if r == col { continue; }
            let f = a[r * n + col];
            if f != 0.0 {
                for c in 0..n {
                    a[r * n + c] -= f * a[col * n + c];
                    inv[r * n + c] -= f * inv[col * n + c];
                }
            }
        }
    }
    Some(inv)
}

/// Pure exact `i128` (zero floating point!) Krawczyk / Banach Fixed-Point verifier for an 88x88
/// S3-equivariant octonion rank-24 square polynomial system.
///
/// Variables `0..108`: each variable k is fixed (`is_free[k] == false`) or free (`is_free[k] == true`,
/// exactly 88 free variables). Center `x0_num[k] / 2^SHIFT_X` (`SHIFT_X = 26`).
/// Approximate inverse `Y[i,k] = y_num[i*88 + k] / 2^SHIFT_Y` (`SHIFT_Y = 16`).
/// Radius `r = 1 / 2^shift_r`.
///
/// Proves in checked exact `i128` arithmetic:
///   1) K = kappa + omega(r) < 1
///   2) eta + K * r <= r
/// which by Banach's Fixed-Point Theorem on B_inf(x0, r) certifies a unique exact real root x*
/// of all 88 S3-orbit equations and therefore all 512 octonion Brent equations over R.
fn verify_krawczyk_exact_i128(
    maps: &[Z3TermMap],
    eqs: &[(usize, usize, usize, i32)],
    x0_num: &[i128],
    is_free: &[bool],
    y_num: &[i128],
    shift_x: u32,
    shift_y: u32,
    shift_r: u32,
) -> Result<(f64, f64, f64, f64), String> {
    const NEQ: usize = 88;
    assert_eq!(eqs.len(), NEQ);
    let free_cols: Vec<usize> = (0..x0_num.len()).filter(|&k| is_free[k]).collect();
    assert_eq!(free_cols.len(), NEQ);
    let mut col_to_free = vec![usize::MAX; x0_num.len()];
    for (idx, &c) in free_cols.iter().enumerate() { col_to_free[c] = idx; }

    let dx: i128 = 1i128 << shift_x;
    let dx2: i128 = dx.checked_mul(dx).ok_or("dx2 overflow")?;
    let dx3: i128 = dx2.checked_mul(dx).ok_or("dx3 overflow")?;
    let dy: i128 = 1i128 << shift_y;
    let dydx2: i128 = dy.checked_mul(dx2).ok_or("dydx2 overflow")?;
    let dr: i128 = 1i128 << shift_r;

    // Precompute exact integer signs {-1, +1} and expanded term entries at x0 (scaled by dx)
    let r = maps.len();
    let mut u0 = vec![[0i128; D]; r];
    let mut v0 = vec![[0i128; D]; r];
    let mut w0 = vec![[0i128; D]; r];
    let mut sgn_i = vec![[[0i128; D]; 3]; r];
    for t in 0..r {
        for m in 0..3 {
            for a in 0..D {
                let sg: i128 = if maps[t].sgn[m][a] > 0.0 { 1 } else { -1 };
                sgn_i[t][m][a] = sg;
            }
        }
        for a in 0..D {
            u0[t][a] = sgn_i[t][0][a] * x0_num[maps[t].var[0][a]];
            v0[t][a] = sgn_i[t][1][a] * x0_num[maps[t].var[1][a]];
            w0[t][a] = sgn_i[t][2][a] * x0_num[maps[t].var[2][a]];
        }
    }

    // 1. Exact F(x0) = f_num / dx^3, exact J(x0) = g_num / dx^2,
    //    and exact Lipschitz row sums sum_j A_{k,j} = a_row[k] / dx, sum_j B_{k,j} = b_row[k]
    let mut f_num = vec![0i128; NEQ];
    let mut g_num = vec![0i128; NEQ * NEQ];
    let mut a_row = vec![0i128; NEQ];
    let mut b_row = vec![0i128; NEQ];
    for (ei, &(a, b, c, tgt)) in eqs.iter().enumerate() {
        let mut f_acc: i128 = -(tgt as i128).checked_mul(dx3).ok_or("tgt*dx3 overflow")?;
        let mut a_acc: i128 = 0;
        let mut b_acc: i128 = 0;
        for t in 0..r {
            let ua = u0[t][a];
            let vb = v0[t][b];
            let wc = w0[t][c];
            let prod = ua.checked_mul(vb).ok_or("uv overflow")?.checked_mul(wc).ok_or("uvw overflow")?;
            f_acc = f_acc.checked_add(prod).ok_or("f_acc overflow")?;

            let vu = maps[t].var[0][a];
            let vv = maps[t].var[1][b];
            let vw = maps[t].var[2][c];
            let fu = col_to_free[vu];
            let fv = col_to_free[vv];
            let fw = col_to_free[vw];

            if fu != usize::MAX {
                let d = sgn_i[t][0][a] * vb.checked_mul(wc).ok_or("vw overflow")?;
                g_num[ei * NEQ + fu] = g_num[ei * NEQ + fu].checked_add(d).ok_or("g overflow")?;
                if fv != usize::MAX { a_acc = a_acc.checked_add(wc.abs()).ok_or("a overflow")?; }
                if fw != usize::MAX { a_acc = a_acc.checked_add(vb.abs()).ok_or("a overflow")?; }
                if fv != usize::MAX && fw != usize::MAX { b_acc = b_acc.checked_add(1).ok_or("b overflow")?; }
            }
            if fv != usize::MAX {
                let d = sgn_i[t][1][b] * ua.checked_mul(wc).ok_or("uw overflow")?;
                g_num[ei * NEQ + fv] = g_num[ei * NEQ + fv].checked_add(d).ok_or("g overflow")?;
                if fu != usize::MAX { a_acc = a_acc.checked_add(wc.abs()).ok_or("a overflow")?; }
                if fw != usize::MAX { a_acc = a_acc.checked_add(ua.abs()).ok_or("a overflow")?; }
                if fu != usize::MAX && fw != usize::MAX { b_acc = b_acc.checked_add(1).ok_or("b overflow")?; }
            }
            if fw != usize::MAX {
                let d = sgn_i[t][2][c] * ua.checked_mul(vb).ok_or("uv overflow")?;
                g_num[ei * NEQ + fw] = g_num[ei * NEQ + fw].checked_add(d).ok_or("g overflow")?;
                if fu != usize::MAX { a_acc = a_acc.checked_add(vb.abs()).ok_or("a overflow")?; }
                if fv != usize::MAX { a_acc = a_acc.checked_add(ua.abs()).ok_or("a overflow")?; }
                if fu != usize::MAX && fv != usize::MAX { b_acc = b_acc.checked_add(1).ok_or("b overflow")?; }
            }
        }
        f_num[ei] = f_acc;
        a_row[ei] = a_acc;
        b_row[ei] = b_acc;
    }

    // 2. Exact eta_num = max_i |sum_k y_num[i,k] * f_num[k]|, so eta = eta_num / (dy * dx^3)
    let mut eta_num: i128 = 0;
    for i in 0..NEQ {
        let mut s: i128 = 0;
        for k in 0..NEQ {
            let term = y_num[i * NEQ + k].checked_mul(f_num[k]).ok_or("y*f overflow")?;
            s = s.checked_add(term).ok_or("yf sum overflow")?;
        }
        eta_num = eta_num.max(s.abs());
    }

    // 3. Exact kappa_num = max_i sum_j |delta_{i,j}*dy*dx^2 - sum_k y_num[i,k]*g_num[k,j]|,
    //    so kappa = kappa_num / (dy * dx^2)
    let mut kappa_num: i128 = 0;
    for i in 0..NEQ {
        let mut row_l1: i128 = 0;
        for j in 0..NEQ {
            let mut s: i128 = 0;
            for k in 0..NEQ {
                let term = y_num[i * NEQ + k].checked_mul(g_num[k * NEQ + j]).ok_or("y*g overflow")?;
                s = s.checked_add(term).ok_or("yg sum overflow")?;
            }
            let diff = if i == j { dydx2.checked_sub(s).ok_or("I-yg overflow")? } else { s.checked_neg().ok_or("neg overflow")? };
            row_l1 = row_l1.checked_add(diff.abs()).ok_or("row_l1 overflow")?;
        }
        kappa_num = kappa_num.max(row_l1);
    }

    // 4. Exact omega(r) <= omega_num / (dy * dx * dr^2):
    //    omega(r) = (1/dy) * max_i sum_k |y_num[i,k]| * (a_row[k]/(dx*dr) + b_row[k]/dr^2)
    //             = (1/(dy*dx*dr^2)) * max_i sum_k |y_num[i,k]| * (a_row[k]*dr + b_row[k]*dx)
    let mut omega_num: i128 = 0;
    for i in 0..NEQ {
        let mut s: i128 = 0;
        for k in 0..NEQ {
            let lip_k = a_row[k].checked_mul(dr).ok_or("a*dr overflow")?
                .checked_add(b_row[k].checked_mul(dx).ok_or("b*dx overflow")?).ok_or("lip_k overflow")?;
            let term = y_num[i * NEQ + k].abs().checked_mul(lip_k).ok_or("|y|*lip overflow")?;
            s = s.checked_add(term).ok_or("omega sum overflow")?;
        }
        omega_num = omega_num.max(s);
    }

    // Exact integer check of the two Banach/Krawczyk inequalities!
    // Common denominator for K = kappa + omega(r):
    //   kappa = kappa_num / (dy * dx^2)
    //   omega = omega_num / (dy * dx * dr^2)
    // Choose shift_r <= shift_x so dx = dr * 2^(shift_x - shift_r), or simply use a common power-of-2 den:
    // Let S = max(2*shift_x, shift_x + 2*shift_r) + shift_y; verify S <= 125!
    let s_kap = shift_y + 2 * shift_x;
    let s_omg = shift_y + shift_x + 2 * shift_r;
    let s_k = s_kap.max(s_omg);
    if s_k > 125 {
        return Err(format!("common K shift {s_k} > 125"));
    }
    let k_den: i128 = 1i128 << s_k;
    let k_num: i128 = kappa_num.checked_shl(s_k - s_kap).ok_or("kap shl overflow")?
        .checked_add(omega_num.checked_shl(s_k - s_omg).ok_or("omg shl overflow")?)
        .ok_or("k_num overflow")?;
    if k_num >= k_den {
        return Err(format!("contraction failed: K = {:.6e} >= 1", (k_num as f64) / (k_den as f64)));
    }
    // Check eta <= (1 - K) * r  <=>  eta_num / 2^(shift_y + 3*shift_x) <= (k_den - k_num) / 2^(s_k + shift_r)
    let s_eta = shift_y + 3 * shift_x;
    let s_rhs = s_k + shift_r;
    let s_tot = s_eta.max(s_rhs);
    if s_tot > 125 {
        return Err(format!("common eta shift {s_tot} > 125"));
    }
    let lhs = eta_num.checked_shl(s_tot - s_eta).ok_or("lhs shl overflow")?;
    let rhs = (k_den - k_num).checked_shl(s_tot - s_rhs).ok_or("rhs shl overflow")?;
    if lhs > rhs {
        return Err(format!(
            "self-map failed: eta={:.6e} > (1-K)*r={:.6e}",
            (eta_num as f64) / ((1u128 << s_eta) as f64),
            ((k_den - k_num) as f64) / ((1u128 << s_rhs) as f64)
        ));
    }

    let eta_f = (eta_num as f64) / (2.0f64.powi(s_eta as i32));
    let kap_f = (kappa_num as f64) / (2.0f64.powi(s_kap as i32));
    let omg_f = (omega_num as f64) / (2.0f64.powi(s_omg as i32));
    let k_f = (k_num as f64) / (2.0f64.powi(s_k as i32));
    Ok((eta_f, kap_f, omg_f, k_f))
}

/// `fmm oct-cert-s3 [--out CERT_PATH]`: finds a sparse S3-equivariant rank-24 octonion solution
/// (88 equations in 108 variables, pinning 20 variables to exact integers {0, 1}), runs a pure
/// exact `checked_i128` Krawczyk/Banach Fixed-Point proof (zero floating-point trust!), and
/// optionally writes the self-contained exact certificate file.
pub fn cert_s3_main(args: &[String]) -> i32 {
    if let Err(e) = verify_p3_automorphism() {
        eprintln!("oct-cert-s3: {e}");
        return 2;
    }
    let mut out_path: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            i += 1;
        }
    }
    let Some((pi2, s2)) = find_s3_involution() else {
        eprintln!("oct-cert-s3: no S3 involution found");
        return 2;
    };
    let target = oct_dense();
    let eqs_f = build_s3_equations(pi2, s2, &target);
    let eqs_i: Vec<(usize, usize, usize, i32)> = eqs_f.iter().map(|&(a, b, c, t, _)| (a, b, c, t.round() as i32)).collect();
    // Unweighted equations for square Newton/Krawczyk
    let eqs_u: Vec<(usize, usize, usize, f64, usize)> = eqs_f.iter().map(|&(a, b, c, t, _)| (a, b, c, t, 1)).collect();
    let (maps, n_var) = build_s3_maps(pi2, s2, 3, 3);
    assert_eq!(n_var, 108);
    assert_eq!(maps.len(), 24);

    // Search for well-conditioned S3 rank-24 solution
    let mut best_x: Option<Vec<f64>> = None;
    let mut best_norm = f64::INFINITY;
    let mut best_seed = 0u64;
    for s in 0..80u64 {
        let seed = 820001u64.wrapping_add(s.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let (l2, _linf, ma, x) = solve_generic_maps(n_var, &maps, &eqs_u, &target, seed, 220);
        if l2 < 1e-12 && ma < best_norm {
            best_norm = ma;
            best_x = Some(x);
            best_seed = seed;
        }
    }
    let Some(mut x) = best_x else {
        eprintln!("oct-cert-s3: no S3 rank-24 solution converged");
        return 1;
    };
    println!("S3 rank-24 converged seed={best_seed} max_abs={best_norm:.4}");

    // Gauge-fix 12 coords (largest entry in u and v of each of the 6 generators -> exact +1.0)
    let mut is_free = vec![true; n_var];
    let mut gauge_pin = |base: usize, len: usize| {
        for m in 0..2 {
            let mut bi = 0;
            let mut bv = 0.0;
            for j in 0..len {
                let a = x[base + m * len + j].abs();
                if a > bv { bv = a; bi = j; }
            }
            let sc = x[base + m * len + bi];
            for j in 0..len { x[base + m * len + j] /= sc; }
            for j in 0..len { x[base + 2 * len + j] *= sc; }
            x[base + m * len + bi] = 1.0;
            is_free[base + m * len + bi] = false;
        }
    };
    for j in 0..3 { gauge_pin(j * 12, 4); }
    for k in 0..3 { gauge_pin(36 + k * 24, 8); }

    // Greedily pin 8 more geometric coordinates to exact 0.0 (reducing 96 -> 88 free variables!)
    const NEQ: usize = 88;
    let mut res = vec![0.0f64; NEQ];
    let mut jac = vec![0.0f64; NEQ * n_var];
    let mut g = vec![0.0f64; NEQ * NEQ];
    let mut y = vec![0.0f64; NEQ];
    let retract = |xv: &mut [f64], free_mask: &[bool], res: &mut [f64], jac: &mut [f64], g: &mut [f64], y: &mut [f64]| -> bool {
        let free: Vec<usize> = (0..n_var).filter(|&c| free_mask[c]).collect();
        for _ in 0..12 {
            let sq = eval_z3_res_and_jac(xv, &maps, &eqs_u, res, Some(jac));
            for i in 0..NEQ {
                let ri = i * n_var;
                for j in 0..=i {
                    let rj = j * n_var;
                    let mut s = 0.0;
                    for &c in &free { s += jac[ri + c] * jac[rj + c]; }
                    g[i * NEQ + j] = s;
                    g[j * NEQ + i] = s;
                }
            }
            if !cholesky(g, NEQ) { return false; }
            let min_d = (0..NEQ).map(|i| g[i * NEQ + i]).fold(f64::INFINITY, f64::min);
            if min_d < 1e-4 { return false; }
            for i in 0..NEQ { y[i] = -res[i]; }
            cholesky_solve(g, NEQ, y);
            for &c in &free {
                let mut d = 0.0;
                for i in 0..NEQ { d += jac[i * n_var + c] * y[i]; }
                xv[c] += d;
            }
            if sq < 1e-29 { break; }
        }
        eval_z3_res_and_jac(xv, &maps, &eqs_u, res, None) < 1e-26
    };

    for _ in 0..8 {
        let mut free: Vec<usize> = (0..n_var).filter(|&c| is_free[c]).collect();
        free.sort_by(|&a, &b| x[a].abs().partial_cmp(&x[b].abs()).unwrap());
        let mut ok_any = false;
        for &c in free.iter().take(16) {
            let mut fm = is_free.clone();
            fm[c] = false;
            let mut xt = x.clone();
            let v0 = xt[c];
            let mut ok = true;
            for step in 1..=4 {
                xt[c] = v0 * (1.0 - (step as f64) / 4.0);
                if !retract(&mut xt, &fm, &mut res, &mut jac, &mut g, &mut y) { ok = false; break; }
            }
            if ok && xt.iter().map(|v| v.abs()).fold(0.0f64, f64::max) < 15.0 {
                x = xt;
                is_free = fm;
                ok_any = true;
                break;
            }
        }
        if !ok_any {
            // Fall back to pinning smallest-magnitude free coordinate to its nearest 1/16 rational!
            let c = free[0];
            let target_q = (x[c] * 16.0).round() / 16.0;
            let mut fm = is_free.clone();
            fm[c] = false;
            let mut xt = x.clone();
            xt[c] = target_q;
            if retract(&mut xt, &fm, &mut res, &mut jac, &mut g, &mut y) {
                x = xt;
                is_free = fm;
            } else {
                eprintln!("oct-cert-s3: failed to pin coordinate {c}");
                return 1;
            }
        }
    }

    let free_cols: Vec<usize> = (0..n_var).filter(|&c| is_free[c]).collect();
    assert_eq!(free_cols.len(), NEQ);
    let n_zeros = x.iter().filter(|&&v| v == 0.0).count();
    let n_ones = x.iter().filter(|&&v| v == 1.0).count();
    let (l2, linf) = eval_z3_full512_linf(&x, &maps, &target);
    println!("Pinned 88x88 square S3 system: zeros={n_zeros} ones={n_ones} res_l2={l2:.3e} linf={linf:.3e}");

    // Build exact 88x88 Jacobian at x and invert in f64
    eval_z3_res_and_jac(&x, &maps, &eqs_u, &mut res, Some(&mut jac));
    let mut jsq = vec![0.0f64; NEQ * NEQ];
    for r in 0..NEQ {
        for (ci, &c) in free_cols.iter().enumerate() {
            jsq[r * NEQ + ci] = jac[r * n_var + c];
        }
    }
    let Some(y_inv) = invert_square_f64(&jsq, NEQ) else {
        eprintln!("oct-cert-s3: Jacobian inversion failed");
        return 1;
    };

    // Quantize x0 to 2^-26 and Y to 2^-16, then run pure exact checked_i128 Krawczyk verifier!
    const SHIFT_X: u32 = 26;
    const SHIFT_Y: u32 = 16;
    let dx_f = (1u64 << SHIFT_X) as f64;
    let dy_f = (1u64 << SHIFT_Y) as f64;
    let x0_num: Vec<i128> = x.iter().map(|&v| (v * dx_f).round() as i128).collect();
    let y_num: Vec<i128> = y_inv.iter().map(|&v| (v * dy_f).round() as i128).collect();

    let mut certified = None;
    for shift_r in [22u32, 20, 18, 16] {
        match verify_krawczyk_exact_i128(&maps, &eqs_i, &x0_num, &is_free, &y_num, SHIFT_X, SHIFT_Y, shift_r) {
            Ok((eta, kap, omg, k)) => {
                println!(
                    "EXACT i128 KRAWCZYK PROOF PASSED (r = 2^-{shift_r} = {:.3e}): eta={eta:.3e} kappa={kap:.3e} omega(r)={omg:.3e} K={k:.6e} < 1, (1-K)*r/eta={:.1}x",
                    2.0f64.powi(-(shift_r as i32)),
                    (1.0 - k) * 2.0f64.powi(-(shift_r as i32)) / eta.max(1e-30)
                );
                certified = Some((shift_r, eta, kap, omg, k));
                break;
            }
            Err(e) => println!("  shift_r={shift_r}: {e}"),
        }
    }
    let Some((shift_r, eta, kap, omg, k)) = certified else {
        eprintln!("oct-cert-s3: Krawczyk certification failed");
        return 1;
    };

    if let Some(path) = out_path {
        let mut s = format!(
            "# Exact i128 Krawczyk / Banach Fixed-Point Certificate for R_R(Octonion) <= 24\n\
             # Group: S3 = <P3, P2> < PSL(2,7) < G2 = Aut(O)\n\
             # PI3={PI3:?} S3={S3:?}\n\
             # PI2={pi2:?} S2={s2:?}\n\
             # Ansatz: 3 P2-pairs in Fix(P3) (6 terms) + 3 S3-orbits of size 6 (18 terms) = 24 rank-1 terms\n\
             # Variables: 108 total (20 pinned exact integers: {n_ones} ones, {n_zeros} zeros; 88 free)\n\
             # Equations: 88 S3-orbit representatives (implies all 512 Brent equations identically)\n\
             # shift_x={SHIFT_X} shift_y={SHIFT_Y} shift_r={shift_r}\n\
             # Verified exact i128 bounds: eta={eta:.6e} kappa={kap:.6e} omega={omg:.6e} K={k:.6e} < 1\n\
             # seed={best_seed}\n"
        );
        s.push_str("FREE_MASK:");
        for &f in &is_free { s.push(if f { '1' } else { '0' }); }
        s.push('\n');
        s.push_str("X0_NUM:");
        s.push_str(&x0_num.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(","));
        s.push('\n');
        for row in 0..NEQ {
            let line = y_num[row * NEQ..(row + 1) * NEQ].iter().map(|v| v.to_string()).collect::<Vec<_>>().join(",");
            s.push_str(&format!("Y{row}: {line}\n"));
        }
        if let Err(e) = std::fs::write(&path, s) {
            eprintln!("oct-cert-s3: write {path}: {e}");
            return 2;
        }
        println!("Wrote exact self-contained certificate to {path}");
    }
    0
}

/// Standalone pure-exact `checked_i128` verifier for an `oct_r24_s3_krawczyk.cert.txt` file:
/// `fmm oct-verify-cert CERT_PATH`
/// Re-checks P3 & P2 group/automorphism axioms on OCTO_SIGN, verifies all 512 tensor entries are
/// partitioned into 32 sign-canceling zero orbits + 88 active orbits, verifies exact S3-equivariance
/// of the 24-term ansatz, and runs the pure `checked_i128` Krawczyk/Banach contraction proof.
pub fn verify_cert_s3_main(args: &[String]) -> i32 {
    let [path] = args else {
        eprintln!("usage: fmm oct-verify-cert CERT_PATH");
        return 2;
    };
    let run = || -> Result<String, String> {
        verify_p3_automorphism()?;
        let (pi2, s2) = find_s3_involution().ok_or("S3 involution P2 not found")?;
        // Independently verify all 64 pairs for P2 and P2*P3*P2 = P3^2
        for i in 0..D {
            if pi2[pi2[i]] != i || s2[i] * s2[pi2[i]] != 1 {
                return Err("P2^2 != I".into());
            }
            for j in 0..D {
                let k = i ^ j;
                if pi2[k] != (pi2[i] ^ pi2[j])
                    || fmm::scheme::OCTO_SIGN[i][j] * s2[k] != s2[i] * s2[j] * fmm::scheme::OCTO_SIGN[pi2[i]][pi2[j]]
                {
                    return Err(format!("P2 fails automorphism at ({i},{j})"));
                }
            }
        }

        let txt = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let mut shift_x: Option<u32> = None;
        let mut shift_y: Option<u32> = None;
        let mut shift_r: Option<u32> = None;
        let mut is_free: Option<Vec<bool>> = None;
        let mut x0_num: Option<Vec<i128>> = None;
        let mut y_rows: Vec<Vec<i128>> = vec![Vec::new(); 88];

        for line in txt.lines() {
            let l = line.trim();
            if let Some(rest) = l.strip_prefix("# shift_x=") {
                for tok in rest.split_whitespace() {
                    if let Some(v) = tok.strip_prefix("shift_y=") { shift_y = v.parse().ok(); }
                    else if let Some(v) = tok.strip_prefix("shift_r=") { shift_r = v.parse().ok(); }
                    else if shift_x.is_none() { shift_x = tok.parse().ok(); }
                }
            } else if let Some(rest) = l.strip_prefix("FREE_MASK:") {
                is_free = Some(rest.chars().map(|c| c == '1').collect());
            } else if let Some(rest) = l.strip_prefix("X0_NUM:") {
                let vals: Result<Vec<i128>, _> = rest.split(',').map(|s| s.trim().parse::<i128>()).collect();
                x0_num = Some(vals.map_err(|e| format!("bad X0_NUM: {e}"))?);
            } else if let Some(rest) = l.strip_prefix('Y') {
                if let Some((idx_s, body)) = rest.split_once(':') {
                    let row: usize = idx_s.trim().parse().map_err(|e| format!("bad Y row: {e}"))?;
                    if row >= 88 { return Err(format!("Y row {row} >= 88")); }
                    let vals: Result<Vec<i128>, _> = body.split(',').map(|s| s.trim().parse::<i128>()).collect();
                    y_rows[row] = vals.map_err(|e| format!("bad Y{row}: {e}"))?;
                }
            }
        }
        let (sx, sy, sr) = (
            shift_x.ok_or("missing shift_x")?,
            shift_y.ok_or("missing shift_y")?,
            shift_r.ok_or("missing shift_r")?,
        );
        let is_free = is_free.ok_or("missing FREE_MASK")?;
        let x0_num = x0_num.ok_or("missing X0_NUM")?;
        if is_free.len() != 108 || x0_num.len() != 108 {
            return Err(format!("expected 108 vars, got {}/{}", is_free.len(), x0_num.len()));
        }
        let mut y_num = Vec::with_capacity(88 * 88);
        for (r, row) in y_rows.iter().enumerate() {
            if row.len() != 88 { return Err(format!("Y{r} has {} cols != 88", row.len())); }
            y_num.extend_from_slice(row);
        }

        let target = oct_dense();
        let eqs_f = build_s3_equations(pi2, s2, &target);
        let eqs_i: Vec<(usize, usize, usize, i32)> = eqs_f.iter().map(|&(a, b, c, t, _)| (a, b, c, t.round() as i32)).collect();
        let (maps, n_var) = build_s3_maps(pi2, s2, 3, 3);
        assert_eq!(n_var, 108);
        assert_eq!(maps.len(), 24);

        // Deterministic symbolic S3-equivariance check:
        // Verify that both generators g in {P3, P2} act as exact bijections on the 24 term maps
        // up to factor signs (su, sv, sw) in {-1, +1}^3 with su * sv * sw == +1.
        // This proves symbolically that T(x) is S3-invariant for ALL x in R^108 (not merely at x0).
        let apply_gen_map = |pi: [usize; D], sgn_g: [i32; D], mp: &Z3TermMap| -> ([[usize; D]; 3], [[i32; D]; 3]) {
            // (g * v)[pi[i]] = sgn_g[i] * v[i]  =>  (g * v)[dst] = sgn_g[src] * v[src] where pi[src] == dst
            let mut inv_p = [0usize; D];
            for i in 0..D { inv_p[pi[i]] = i; }
            let mut var = [[0usize; D]; 3];
            let mut sgn = [[0i32; D]; 3];
            for m in 0..3 {
                for dst in 0..D {
                    let src = inv_p[dst];
                    var[m][dst] = mp.var[m][src];
                    let ms = if mp.sgn[m][src] > 0.0 { 1 } else if mp.sgn[m][src] < 0.0 { -1 } else { 0 };
                    sgn[m][dst] = sgn_g[src] * ms;
                }
            }
            (var, sgn)
        };
        for (gname, pi_g, sgn_g) in [("P3", PI3, S3), ("P2", pi2, s2)] {
            let mut used = [false; 24];
            for (t, mp) in maps.iter().enumerate() {
                let (gv, gs) = apply_gen_map(pi_g, sgn_g, mp);
                let mut matched = None;
                for (t2, mp2) in maps.iter().enumerate() {
                    if used[t2] { continue; }
                    // Check if for each mode m, (gv[m], gs[m]) == +- (mp2.var[m], mp2.sgn[m])
                    let mut mode_sgn = [0i32; 3];
                    let mut ok = true;
                    for m in 0..3 {
                        let mut ms = 0i32;
                        for a in 0..D {
                            let s2a = if mp2.sgn[m][a] > 0.0 { 1 } else if mp2.sgn[m][a] < 0.0 { -1 } else { 0 };
                            if gs[m][a] == 0 && s2a == 0 { continue; }
                            if gv[m][a] != mp2.var[m][a] || gs[m][a] == 0 || s2a == 0 { ok = false; break; }
                            let rel = gs[m][a] * s2a;
                            if ms == 0 { ms = rel; } else if ms != rel { ok = false; break; }
                        }
                        if !ok || ms == 0 { ok = false; break; }
                        mode_sgn[m] = ms;
                    }
                    if ok && mode_sgn[0] * mode_sgn[1] * mode_sgn[2] == 1 {
                        matched = Some(t2);
                        break;
                    }
                }
                let Some(t2) = matched else {
                    return Err(format!("symbolic S3-equivariance failed for {gname} on term {t}"));
                };
                used[t2] = true;
            }
        }
        // Verify exact partition of all 512 tensor coordinates into 88 active + 32 anti-fixed orbits
        let active_cover: usize = eqs_f.iter().map(|e| e.4).sum();
        if active_cover + 32 != M {
            // Count exact anti-fixed orbit size to be certain active + anti_fixed == 512
            let mut gp = [[0usize; D]; 6];
            let mut gs = [[1i32; D]; 6];
            for i in 0..D {
                let mut idx = i;
                let mut sg = 1i32;
                for p in 0..3 {
                    gp[p][i] = idx; gs[p][i] = sg;
                    gp[3 + p][i] = pi2[idx]; gs[3 + p][i] = sg * s2[idx];
                    sg *= S3[idx]; idx = PI3[idx];
                }
            }
            let mut seen = [false; M];
            let mut anti_entries = 0usize;
            for a in 0..D {
                for b in 0..D {
                    for c in 0..D {
                        let idx = (a * D + b) * D + c;
                        if seen[idx] { continue; }
                        let mut sz = 0usize;
                        let mut anti = false;
                        for g in 0..6 {
                            let (ta, tb, tc) = (gp[g][a], gp[g][b], gp[g][c]);
                            if ta == a && tb == b && tc == c && gs[g][a] * gs[g][b] * gs[g][c] == -1 { anti = true; }
                            let id = (ta * D + tb) * D + tc;
                            if !seen[id] { seen[id] = true; sz += 1; }
                        }
                        if anti { anti_entries += sz; }
                    }
                }
            }
            if active_cover + anti_entries != M {
                return Err(format!("orbit coverage mismatch: {active_cover} + {anti_entries} != {M}"));
            }
        }

        let (eta, kap, omg, k) = verify_krawczyk_exact_i128(&maps, &eqs_i, &x0_num, &is_free, &y_num, sx, sy, sr)?;
        let r_f = 2.0f64.powi(-(sr as i32));
        Ok(format!(
            "VERIFIED EXACT i128 KRAWCZYK CERTIFICATE {path}: R_R(Octonion) <= 24 (S3-equivariant, 88 eqs -> 512 Brent eqs, r=2^-{sr}={r_f:.3e}, eta={eta:.3e}, kappa={kap:.3e}, omega={omg:.3e}, K={k:.6e} < 1, margin={:.1}x)",
            (1.0 - k) * r_f / eta.max(1e-30)
        ))
    };
    match run() {
        Ok(msg) => { println!("{msg}"); 0 }
        Err(e) => { eprintln!("oct-verify-cert FAILED: {e}"); 1 }
    }
}

/// Quick probe of S3-equivariant octonion rank 23, 22, 21 using all 4 P2-eigenvalue types of
/// S3-fixed rank-1 terms (`+++`, `+--`, `-+-`, `--+`) plus P2-pairs and S3-orbits.
pub fn s3_probe_main(_args: &[String]) -> i32 {
    if let Err(e) = verify_p3_automorphism() { eprintln!("{e}"); return 2; }
    let Some((pi2, s2)) = find_s3_involution() else { return 2; };
    let target = oct_dense();
    let eqs_f = build_s3_equations(pi2, s2, &target);
    let eqs_u: Vec<(usize, usize, usize, f64, usize)> = eqs_f.iter().map(|&(a, b, c, t, _)| (a, b, c, t, 1)).collect();

    // S3-fixed 1-term types in Fix(P3):
    //   even (+1 under P2): span(e0, e1) -> [c0, c1, 0, 0, 0, 0, 0, 0]
    //   odd  (-1 under P2): span(e2+e4+e6, e3+e5-e7) -> [0, 0, c0, c1, c0, c1, c0, -c1]
    let build_combo = |fix_types: &[[bool; 3]], n_pairs: usize, n_orbs: usize| -> (Vec<Z3TermMap>, usize) {
        let (mut maps, mut nv) = build_s3_maps(pi2, s2, n_pairs, n_orbs);
        for &ft in fix_types {
            let base = nv;
            nv += 6;
            let (mut v, mut s) = ([[0usize; D]; 3], [[0.0f64; D]; 3]);
            for m in 0..3 {
                if ft[m] {
                    // even (+1): e0, e1
                    v[m][0] = base + m * 2;     s[m][0] = 1.0;
                    v[m][1] = base + m * 2 + 1; s[m][1] = 1.0;
                    for a in 2..D { v[m][a] = base + m * 2; s[m][a] = 0.0; }
                } else {
                    // odd (-1): e2+e4+e6, e3+e5-e7
                    v[m][0] = base + m * 2; s[m][0] = 0.0;
                    v[m][1] = base + m * 2; s[m][1] = 0.0;
                    v[m][2] = base + m * 2;     s[m][2] = 1.0;
                    v[m][4] = base + m * 2;     s[m][4] = 1.0;
                    v[m][6] = base + m * 2;     s[m][6] = 1.0;
                    v[m][3] = base + m * 2 + 1; s[m][3] = 1.0;
                    v[m][5] = base + m * 2 + 1; s[m][5] = 1.0;
                    v[m][7] = base + m * 2 + 1; s[m][7] = -1.0;
                }
            }
            maps.push(Z3TermMap { var: v, sgn: s });
        }
        (maps, nv)
    };

    const PPP: [bool; 3] = [true, true, true];
    const PMM: [bool; 3] = [true, false, false];
    const MPM: [bool; 3] = [false, true, false];
    const MMP: [bool; 3] = [false, false, true];

    let configs: &[(&str, &[[bool; 3]], usize, usize)] = &[
        ("r23: 1(+++)+2p+3o", &[PPP], 2, 3),
        ("r23: 1(+--)+2p+3o", &[PMM], 2, 3),
        ("r23: 1(--+)+2p+3o", &[MMP], 2, 3),
        ("r23: 3(+++,+-,-+)+1p+3o", &[PPP, PMM, MPM], 1, 3),
        ("r22: 0+2p+3o", &[], 2, 3),
        ("r22: 2(+++,--+)+1p+3o", &[PPP, MMP], 1, 3),
        ("r22: 4(all4)+0p+3o", &[PPP, PMM, MPM, MMP], 0, 3),
        ("r24: 2(+++,--+)+2p+3o", &[PPP, MMP], 2, 3),
        ("r24: 4(all4)+1p+3o", &[PPP, PMM, MPM, MMP], 1, 3),
    ];
    for &(label, fts, np, no) in configs {
        let (maps, nv) = build_combo(fts, np, no);
        let mut conv = 0usize;
        let mut best_l2 = f64::INFINITY;
        let mut best_ma = 0.0f64;
        for s in 0..40u64 {
            let seed = 850001u64.wrapping_add(s.wrapping_mul(0x9e37_79b9_7f4a_7c15));
            let (l2, _linf, ma, _) = solve_generic_maps(nv, &maps, &eqs_u, &target, seed, 180);
            if l2 < 1e-11 && ma < 50.0 { conv += 1; }
            if l2 < best_l2 { best_l2 = l2; best_ma = ma; }
        }
        println!("{label:<24} rank={} vars={nv:<3} conv={conv}/40 best_l2={best_l2:.3e} max_abs={best_ma:.3}", maps.len());
    }
    0
}
