//! Cyclic-group (Z_g) orbit flip graph over F2 for S_n-invariant structured matrix products
//! (ss, sw, ww, sk, kk, sg, wg, kg) with instant multi-target ternary & sparse-Hensel lifting
//! (Agent Opus Proposal 4).
//!
//! Usage:
//!   fmm orbit-walk FMT GROUP [--seconds S] [--threads N] [--slack K] [--seed S]
//!                  [--lift-as FMT[:MAXRANK],...] [--hensel-rank R] [--out DIR]
//!
//! GROUP: zn (full n-cycle, order n, zero fixed terms), z2, z3, z4, z5, z6, z7, z8.

use fmm::lift::{HenselOutcome, hensel_support_rational, ternary_lift};
use fmm::rng::Rng;
use fmm::scheme::{Format, Kind, Ring, Scheme, StructOp};
use std::collections::HashSet;
use std::sync::{Arc, Mutex};
use std::time::Instant;

struct GroupAction {
    g: usize,
    /// pow_map[s][mode][bit] = image bit of `bit` under sigma^s in `mode`
    pow_map: Vec<[[Vec<usize>; 3]; 1]>,
}

impl GroupAction {
    fn build(fmt: Format, group: &str) -> Result<Self, String> {
        let (ka, kb, n) = match fmt {
            Format::Struct(StructOp::Mul(ka, kb), n)
                if matches!(ka, Kind::S | Kind::K | Kind::W | Kind::G)
                    && matches!(kb, Kind::S | Kind::K | Kind::W | Kind::G) =>
            {
                (ka, kb, n)
            }
            _ => return Err(format!("orbit-walk: {fmt} is not an S_n-invariant Mul(S|K|W|G, S|K|W|G) format")),
        };

        let (g, pi): (usize, Vec<usize>) = match group {
            "zn" => (n, (0..n).map(|i| (i + 1) % n).collect()),
            "z2" => {
                let mut p: Vec<usize> = (0..n).collect();
                for i in (0..n / 2).map(|k| 2 * k) {
                    p.swap(i, i + 1);
                }
                (2, p)
            }
            "z3" => {
                if n < 3 { return Err("z3 requires n >= 3".into()); }
                let mut p: Vec<usize> = (0..n).collect();
                for blk in 0..(n / 3) {
                    let b = blk * 3;
                    p[b] = b + 1;
                    p[b + 1] = b + 2;
                    p[b + 2] = b;
                }
                (3, p)
            }
            "z4" => {
                if n < 4 { return Err("z4 requires n >= 4".into()); }
                let mut p: Vec<usize> = (0..n).collect();
                for blk in 0..(n / 4) {
                    let b = blk * 4;
                    p[b] = b + 1;
                    p[b + 1] = b + 2;
                    p[b + 2] = b + 3;
                    p[b + 3] = b;
                }
                (4, p)
            }
            s if s.starts_with('z') => {
                let k: usize = s[1..].parse().map_err(|_| format!("invalid group {group}"))?;
                if k < 2 || k > n {
                    return Err(format!("group {group} requires 2 <= k <= n ({n})"));
                }
                let mut p: Vec<usize> = (0..n).collect();
                for blk in 0..(n / k) {
                    let b = blk * k;
                    for j in 0..k {
                        p[b + j] = b + (j + 1) % k;
                    }
                }
                (k, p)
            }
            _ => return Err(format!("unknown group {group} (use zn, z2, z3, z4, ...)")),
        };

        let mode_map = |kind: Kind, perm: &[usize]| -> Vec<usize> {
            let ut = |i: usize, j: usize| {
                let (lo, hi) = (i.min(j), i.max(j));
                lo * (2 * n - lo - 1) / 2 + hi
            };
            let sk = |i: usize, j: usize| {
                let (lo, hi) = (i.min(j), i.max(j));
                lo * (2 * n - lo - 1) / 2 + (hi - lo - 1)
            };
            match kind {
                Kind::G => {
                    let mut m = vec![0; n * n];
                    for r in 0..n {
                        for c in 0..n {
                            m[r * n + c] = perm[r] * n + perm[c];
                        }
                    }
                    m
                }
                Kind::S | Kind::W => {
                    let mut m = vec![0; n * (n + 1) / 2];
                    for r in 0..n {
                        for c in r..n {
                            m[ut(r, c)] = ut(perm[r], perm[c]);
                        }
                    }
                    m
                }
                Kind::K => {
                    let mut m = vec![0; n * (n - 1) / 2];
                    for r in 0..n {
                        for c in (r + 1)..n {
                            m[sk(r, c)] = sk(perm[r], perm[c]);
                        }
                    }
                    m
                }
                _ => unreachable!(),
            }
        };

        let mut pow_map = Vec::with_capacity(g);
        let mut cur: Vec<usize> = (0..n).collect();
        for _ in 0..g {
            let ma = mode_map(ka, &cur);
            let mb = mode_map(kb, &cur);
            let mc = mode_map(Kind::G, &cur);
            pow_map.push([[ma, mb, mc]]);
            cur = cur.iter().map(|&x| pi[x]).collect();
        }
        debug_assert_eq!(cur, (0..n).collect::<Vec<_>>());
        Ok(GroupAction { g, pow_map })
    }

    #[inline]
    fn apply(&self, s: usize, mode: usize, mut mask: u64) -> u64 {
        if s == 0 {
            return mask;
        }
        let mp = &self.pow_map[s][0][mode];
        let mut out = 0u64;
        while mask != 0 {
            let b = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            out |= 1u64 << mp[b];
        }
        out
    }

    #[inline]
    fn apply_term(&self, s: usize, t: [u64; 3]) -> [u64; 3] {
        [self.apply(s, 0, t[0]), self.apply(s, 1, t[1]), self.apply(s, 2, t[2])]
    }

    /// Canonical representative of a single-mode vector `v`: returns `(min_img, s_star, stab_period)`
    /// where `apply(s_star, mode, v) == min_img` and `stab_period` is the smallest `d >= 1` with `apply(d, mode, v) == v`.
    #[inline]
    fn canon_vec(&self, mode: usize, v: u64) -> (u64, u8, u8) {
        let mut best = v;
        let mut bs = 0u8;
        let mut stab = self.g as u8;
        for s in 1..self.g {
            let img = self.apply(s, mode, v);
            if img == v && stab == self.g as u8 {
                stab = s as u8;
            }
            if img < best {
                best = img;
                bs = s as u8;
            }
        }
        (best, bs, stab)
    }

    /// Period (orbit size) of a term `t`.
    fn term_orbit_size(&self, t: [u64; 3]) -> usize {
        for s in 1..self.g {
            if self.apply_term(s, t) == t {
                return s;
            }
        }
        self.g
    }

    /// Expand free orbits (size g) + fixed terms (size 1) into a full F2 Scheme.
    fn expand(&self, fmt: Format, orbits: &[[u64; 3]], fixed: &[[u64; 3]]) -> Scheme {
        let mut terms = Vec::with_capacity(orbits.len() * self.g + fixed.len());
        for &t in orbits {
            for s in 0..self.g {
                terms.push(self.apply_term(s, t));
            }
        }
        terms.extend_from_slice(fixed);
        Scheme { fmt, ring: Ring::F2, terms, neg: Vec::new() }
    }
}

/// Decompose naive F2 scheme into free orbits (size g) and fixed terms (size 1).
fn naive_orbits(fmt: Format, act: &GroupAction) -> Result<(Vec<[u64; 3]>, Vec<[u64; 3]>), String> {
    let naive = Scheme::naive(fmt);
    let mut used: HashSet<[u64; 3]> = HashSet::new();
    let mut orbits = Vec::new();
    let mut fixed = Vec::new();
    for &t in &naive.terms {
        if used.contains(&t) {
            continue;
        }
        let sz = act.term_orbit_size(t);
        for s in 0..sz {
            used.insert(act.apply_term(s, t));
        }
        if sz == act.g {
            orbits.push(t);
        } else if sz == 1 {
            fixed.push(t);
        } else {
            return Err(format!("intermediate orbit size {sz} (g={}) not supported", act.g));
        }
    }
    let exp = act.expand(fmt, &orbits, &fixed);
    exp.verify().map_err(|e| format!("naive orbit expansion invalid: {e}"))?;
    Ok((orbits, fixed))
}

type CanonTriple = [(u64, u8, u8); 3];

/// Fast O(R) settle using cached canonical vectors: removes zero/short terms and merges any
/// orbits sharing 2 modes under the same shift.
fn settle_fast(
    act: &GroupAction,
    orbits: &mut Vec<[u64; 3]>,
    canon: &mut Vec<CanonTriple>,
    fixed: &mut Vec<[u64; 3]>,
    dirty: &mut Vec<usize>,
) {
    let g = act.g;
    let recache = |idx: usize, orbits: &[[u64; 3]], canon: &mut [CanonTriple]| {
        let t = orbits[idx];
        canon[idx] = [act.canon_vec(0, t[0]), act.canon_vec(1, t[1]), act.canon_vec(2, t[2])];
    };
    while let Some(i) = dirty.pop() {
        if i >= orbits.len() {
            continue;
        }
        let t = orbits[i];
        if t[0] == 0 || t[1] == 0 || t[2] == 0 {
            orbits.swap_remove(i);
            canon.swap_remove(i);
            if i < orbits.len() {
                dirty.push(i);
            }
            continue;
        }
        let sz = act.term_orbit_size(t);
        if sz < g {
            orbits.swap_remove(i);
            canon.swap_remove(i);
            let mult = g / sz;
            if mult % 2 == 1 {
                for k in 0..sz {
                    fixed.push(act.apply_term(k, t));
                }
            }
            if i < orbits.len() {
                dirty.push(i);
            }
            continue;
        }
        recache(i, orbits, canon);
        let ci = canon[i];
        let mut merged = false;
        for j in 0..orbits.len() {
            if j == i {
                continue;
            }
            let cj = canon[j];
            let m0 = ci[0].0 == cj[0].0;
            let m1 = ci[1].0 == cj[1].0;
            let m2 = ci[2].0 == cj[2].0;
            if (m0 as u8 + m1 as u8 + m2 as u8) < 2 {
                continue;
            }
            // Check exact shift match across all shifts s in 0..g
            for s in 0..g {
                let tj = act.apply_term(s, orbits[j]);
                let e0 = t[0] == tj[0];
                let e1 = t[1] == tj[1];
                let e2 = t[2] == tj[2];
                let eq = e0 as u8 + e1 as u8 + e2 as u8;
                if eq == 3 {
                    let (hi, lo) = if i > j { (i, j) } else { (j, i) };
                    orbits.swap_remove(hi);
                    canon.swap_remove(hi);
                    orbits.swap_remove(lo);
                    canon.swap_remove(lo);
                    if lo < orbits.len() { dirty.push(lo); }
                    if hi < orbits.len() { dirty.push(hi); }
                    merged = true;
                    break;
                } else if eq == 2 {
                    let diff = if !e0 { 0 } else if !e1 { 1 } else { 2 };
                    orbits[i][diff] ^= tj[diff];
                    orbits.swap_remove(j);
                    canon.swap_remove(j);
                    let new_i = if i == orbits.len() { j } else { i };
                    dirty.push(new_i);
                    merged = true;
                    break;
                }
            }
            if merged {
                break;
            }
        }
    }
    // Settle fixed terms (rare / tiny)
    loop {
        let f0 = fixed.len();
        fixed.retain(|t| t[0] != 0 && t[1] != 0 && t[2] != 0);
        let mut ch = fixed.len() != f0;
        'mf: for i in 0..fixed.len() {
            for j in (i + 1)..fixed.len() {
                let e0 = fixed[i][0] == fixed[j][0];
                let e1 = fixed[i][1] == fixed[j][1];
                let e2 = fixed[i][2] == fixed[j][2];
                let eq = e0 as u8 + e1 as u8 + e2 as u8;
                if eq == 3 {
                    fixed.swap_remove(j);
                    fixed.swap_remove(i);
                    ch = true;
                    break 'mf;
                } else if eq == 2 {
                    let diff = if !e0 { 0 } else if !e1 { 1 } else { 2 };
                    fixed[i][diff] ^= fixed[j][diff];
                    fixed.swap_remove(j);
                    ch = true;
                    break 'mf;
                }
            }
        }
        if !ch {
            break;
        }
    }
}

/// Fast zero-allocation O(R) random-probe orbit flip. Returns true if a flip happened.
fn step_orbit_fast(
    act: &GroupAction,
    orbits: &mut Vec<[u64; 3]>,
    canon: &mut Vec<CanonTriple>,
    fixed: &mut Vec<[u64; 3]>,
    dirty: &mut Vec<usize>,
    rng: &mut Rng,
) -> bool {
    let g = act.g;
    let n_orb = orbits.len();
    if n_orb < 2 && fixed.len() < 2 {
        return false;
    }
    // Try up to 16 random probes for a matching factor (zero allocations, L1 cache resident!)
    for _ in 0..16 {
        let mode = (rng.next_u64() as usize) % 3;
        if !fixed.is_empty() && (rng.next_u64() & 7) == 0 {
            // Try fixed-fixed or free-fixed flip
            let f = (rng.next_u64() as usize) % fixed.len();
            let fv = fixed[f][mode];
            let (m1, m2) = match mode { 0 => (1, 2), 1 => (0, 2), _ => (0, 1) };
            let (m1, m2) = if (rng.next_u64() & 1) == 0 { (m1, m2) } else { (m2, m1) };
            for f2 in 0..fixed.len() {
                if f2 != f && fixed[f2][mode] == fv {
                    fixed[f][m1] ^= fixed[f2][m1];
                    fixed[f2][m2] ^= fixed[f][m2];
                    dirty.clear();
                    settle_fast(act, orbits, canon, fixed, dirty);
                    return true;
                }
            }
            if act.term_orbit_size(fixed[f]) == 1 {
                for p in 0..n_orb {
                    if orbits[p][mode] == fv {
                        let mut np = orbits[p];
                        np[m1] ^= fixed[f][m1];
                        let ok_p = np[m1] == 0 || { let sz = act.term_orbit_size(np); sz == g || sz == 1 };
                        if !ok_p { continue; }
                        let mut orb_sum = 0u64;
                        for k in 0..g {
                            orb_sum ^= act.apply(k, m2, orbits[p][m2]);
                        }
                        orbits[p] = np;
                        fixed[f][m2] ^= orb_sum;
                        dirty.clear();
                        dirty.push(p);
                        settle_fast(act, orbits, canon, fixed, dirty);
                        return true;
                    }
                }
            }
            continue;
        }
        if n_orb < 2 {
            continue;
        }
        let p = (rng.next_u64() as usize) % n_orb;
        let (cv, sp_u8, stab_u8) = canon[p][mode];
        let sp = sp_u8 as usize;
        let stab = stab_u8 as usize;
        // Scan from random offset for a partner q != p with matching canonical factor
        let start = (rng.next_u64() as usize) % n_orb;
        let mut found_q = None;
        for step in 0..n_orb {
            let q = (start + step) % n_orb;
            if q != p && canon[q][mode].0 == cv {
                found_q = Some(q);
                break;
            }
        }
        let Some(q) = found_q else { continue };
        let sq = canon[q][mode].1 as usize;
        let base_s = (sq + g - sp) % g;
        let s = if stab < g {
            let n_valid = g / stab;
            (base_s + ((rng.next_u64() as usize) % n_valid) * stab) % g
        } else {
            base_s
        };
        if act.apply(s, mode, orbits[q][mode]) != orbits[p][mode] {
            continue;
        }
        let (m1, m2) = match mode { 0 => (1, 2), 1 => (0, 2), _ => (0, 1) };
        let (m1, m2) = if (rng.next_u64() & 1) == 0 { (m1, m2) } else { (m2, m1) };
        let old_p = orbits[p];
        let old_q = orbits[q];
        let s_inv = (g - s) % g;
        let mut np = old_p;
        let mut nq = old_q;
        np[m1] ^= act.apply(s, m1, old_q[m1]);
        nq[m2] ^= act.apply(s_inv, m2, old_p[m2]);
        let ok_p = np[m1] == 0 || { let sz = act.term_orbit_size(np); sz == g || sz == 1 };
        let ok_q = nq[m2] == 0 || { let sz = act.term_orbit_size(nq); sz == g || sz == 1 };
        if !ok_p || !ok_q {
            continue;
        }
        orbits[p] = np;
        orbits[q] = nq;
        dirty.clear();
        dirty.push(p);
        dirty.push(q);
        settle_fast(act, orbits, canon, fixed, dirty);
        return true;
    }
    false
}

/// Orbit plus transition: pick two distinct free orbits p != q and random shift s, split into 3 orbits (+g rank).
fn plus_orbit(
    act: &GroupAction,
    orbits: &mut Vec<[u64; 3]>,
    canon: &mut Vec<CanonTriple>,
    fixed: &mut Vec<[u64; 3]>,
    dirty: &mut Vec<usize>,
    rng: &mut Rng,
) -> bool {
    if orbits.len() < 2 {
        return false;
    }
    let g = act.g;
    let p = (rng.next_u64() as usize) % orbits.len();
    let mut q = (rng.next_u64() as usize) % (orbits.len() - 1);
    if q >= p { q += 1; }
    let s = (rng.next_u64() as usize) % g;
    let m0 = (rng.next_u64() as usize) % 3;
    let m1 = (m0 + 1) % 3;
    let m2 = (m0 + 2) % 3;
    let a = orbits[p];
    let b = act.apply_term(s, orbits[q]);
    let mut na = a;
    na[m2] = a[m2] ^ b[m2];
    let mut nb = b;
    nb[m0] = a[m0] ^ b[m0];
    let mut nc = a;
    nc[m1] = a[m1] ^ b[m1];
    nc[m2] = b[m2];
    if na[m2] == 0 || nb[m0] == 0 || nc[m1] == 0 {
        return false;
    }
    if act.term_orbit_size(na) != g || act.term_orbit_size(nb) != g || act.term_orbit_size(nc) != g {
        return false;
    }
    orbits[p] = na;
    orbits[q] = nb;
    orbits.push(nc);
    canon.push([(0, 0, 0); 3]);
    let new_idx = orbits.len() - 1;
    dirty.clear();
    dirty.push(p);
    dirty.push(q);
    dirty.push(new_idx);
    settle_fast(act, orbits, canon, fixed, dirty);
    true
}

pub fn main(args: &[String]) -> i32 {
    if args.len() < 2 {
        eprintln!("usage: fmm orbit-walk FMT GROUP [--seconds S] [--threads N] [--slack K] [--seed S] [--lift-as FMT[:MAXR],...] [--hensel-rank R] [--out DIR]");
        return 2;
    }
    let fmt = match Format::parse(&args[0]) {
        Ok(f) => f,
        Err(e) => { eprintln!("orbit-walk: {e}"); return 2; }
    };
    let group = args[1].clone();
    let act = match GroupAction::build(fmt, &group) {
        Ok(a) => Arc::new(a),
        Err(e) => { eprintln!("orbit-walk: {e}"); return 2; }
    };
    let (init_orbits, init_fixed) = match naive_orbits(fmt, &act) {
        Ok(x) => x,
        Err(e) => { eprintln!("orbit-walk: {e}"); return 2; }
    };
    let mut seconds = 30.0f64;
    let mut threads = 8usize;
    let mut slack = 2usize; // in orbits!
    let mut stale_lim = 2000u64;
    let mut seed0 = 77001u64;
    let mut hensel_rank = 0usize;
    let mut lift_targets: Vec<(Format, usize)> = Vec::new();
    let mut out_dir: Option<std::path::PathBuf> = None;

    let mut i = 2;
    while i < args.len() {
        match args[i].as_str() {
            "--seconds" => { seconds = args[i + 1].parse().unwrap_or(30.0); i += 2; }
            "--threads" => { threads = args[i + 1].parse().unwrap_or(8); i += 2; }
            "--slack" => { slack = args[i + 1].parse().unwrap_or(2); i += 2; }
            "--stale" => { stale_lim = args[i + 1].parse().unwrap_or(2000); i += 2; }
            "--seed" => { seed0 = args[i + 1].parse().unwrap_or(77001); i += 2; }
            "--hensel-rank" => { hensel_rank = args[i + 1].parse().unwrap_or(0); i += 2; }
            "--out" => { out_dir = Some(args[i + 1].clone().into()); i += 2; }
            "--lift-as" => {
                for p in args[i + 1].split(',').filter(|s| !s.is_empty()) {
                    if let Some((fs, rs)) = p.split_once(':') {
                        let tf = Format::parse(fs).unwrap_or_else(|e| { eprintln!("{e}"); std::process::exit(2); });
                        let mr = rs.parse::<usize>().unwrap_or(9999);
                        lift_targets.push((tf, mr));
                    } else {
                        let tf = Format::parse(p).unwrap_or_else(|e| { eprintln!("{e}"); std::process::exit(2); });
                        lift_targets.push((tf, 9999));
                    }
                }
                i += 2;
            }
            other => { eprintln!("orbit-walk: unknown option {other}"); return 2; }
        }
    }
    if let Some(d) = &out_dir {
        let _ = std::fs::create_dir_all(d.join("lifted"));
    }
    let init_rank = init_orbits.len() * act.g + init_fixed.len();
    eprintln!(
        "orbit-walk: fmt={} group={} (g={}) init_orbits={} init_fixed={} init_rank={} threads={} secs={}",
        fmt, group, act.g, init_orbits.len(), init_fixed.len(), init_rank, threads, seconds
    );

    let shared_best = Arc::new(Mutex::new((
        init_rank,
        init_orbits.clone(),
        init_fixed.clone(),
        HashSet::<u64>::new(),
        0u64, // total flips
        0u64, // lifts tested
        0u64, // lifts found
    )));
    let lift_targets = Arc::new(lift_targets);
    let out_dir = Arc::new(out_dir);
    let group_arc = Arc::new(group.clone());
    let t0 = Instant::now();

    let handles: Vec<_> = (0..threads)
        .map(|tid| {
            let act = act.clone();
            let shared_best = shared_best.clone();
            let lift_targets = lift_targets.clone();
            let out_dir = out_dir.clone();
            let group = group_arc.clone();
            let mut orbits = init_orbits.clone();
            let mut fixed = init_fixed.clone();
    let build_canon = |act: &GroupAction, orbs: &[[u64; 3]]| -> Vec<CanonTriple> {
        orbs.iter().map(|&t| [act.canon_vec(0, t[0]), act.canon_vec(1, t[1]), act.canon_vec(2, t[2])]).collect()
    };
    let mut canon = build_canon(&act, &orbits);
            let mut dirty: Vec<usize> = Vec::with_capacity(16);
            let mut rng = Rng::new(seed0.wrapping_add((tid as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)));
            std::thread::spawn(move || {
                let mut local_best = init_rank;
                let mut best_o = orbits.clone();
                let mut best_f = fixed.clone();
                let mut stale = 0u64;
                let mut flips = 0u64;
                let harvest_cap = lift_targets.iter().map(|&(_, r)| r).max().unwrap_or(0);
                while t0.elapsed().as_secs_f64() < seconds {
                    if step_orbit_fast(&act, &mut orbits, &mut canon, &mut fixed, &mut dirty, &mut rng) {
                        flips += 1;
                        let rk = orbits.len() * act.g + fixed.len();
                        if rk < local_best {
                            local_best = rk;
                            best_o = orbits.clone();
                            best_f = fixed.clone();
                            stale = 0;
                            let mut sb = shared_best.lock().unwrap();
                            if rk < sb.0 {
                                let exp = act.expand(fmt, &orbits, &fixed);
                                assert!(exp.verify().is_ok(), "orbit expansion invalid!");
                                sb.0 = rk;
                                sb.1 = orbits.clone();
                                sb.2 = fixed.clone();
                                eprintln!(
                                    "[{:7.2}s] tid {tid}: NEW BEST orbit rank {rk} (orbits={} fixed={}) verified",
                                    t0.elapsed().as_secs_f64(),
                                    orbits.len(),
                                    fixed.len()
                                );
                                if let Some(d) = out_dir.as_ref() {
                                    let _ = std::fs::write(
                                        d.join(format!("{fmt}_{group}_r{rk}_{:016x}.f2.txt", exp.fingerprint())),
                                        exp.to_text(&format!("{fmt}_{group}_r{rk}"), "fmm orbit-walk"),
                                    );
                                }
                            }
                        } else {
                            stale += 1;
                        }
                        if harvest_cap > 0 && rk <= harvest_cap {
                            let exp = act.expand(fmt, &orbits, &fixed);
                            let fp = exp.fingerprint();
                            let is_new = {
                                let mut sb = shared_best.lock().unwrap();
                                if sb.3.insert(fp) { sb.5 += 1; true } else { false }
                            };
                            if is_new {
                                for &(tf, max_r) in lift_targets.iter() {
                                    if rk > max_r { continue; }
                                    let mut s2 = exp.clone();
                                    s2.fmt = tf;
                                    let r = ternary_lift(&s2, 1 << 18, fp);
                                    if let Some(z) = &r.lifted {
                                        shared_best.lock().unwrap().6 += 1;
                                        eprintln!(
                                            "[{:7.2}s] LIFT Z_T: {tf}_r{rk}_{fp:016x} (from {fmt}/{group})!",
                                            t0.elapsed().as_secs_f64()
                                        );
                                        if let Some(d) = out_dir.as_ref() {
                                            let _ = std::fs::write(
                                                d.join("lifted").join(format!("{tf}_r{rk}_{fp:016x}_zt.scheme.txt")),
                                                z.to_text(&format!("{tf}_r{rk}_{fp:016x}_zt"), "fmm orbit-walk + lift"),
                                            );
                                        }
                                    } else if r.mod4_consistent && rk <= hensel_rank {
                                        if let HenselOutcome::Lifted { den, terms } = hensel_support_rational(&s2, 1, fp) {
                                            shared_best.lock().unwrap().6 += 1;
                                            eprintln!(
                                                "[{:7.2}s] LIFT Q(den={den}): {tf}_r{rk}_{fp:016x} (from {fmt}/{group})!",
                                                t0.elapsed().as_secs_f64()
                                            );
                                            if let Some(d) = out_dir.as_ref() {
                                                let mut txt = format!("# name={tf}_r{rk}_{fp:016x}_q\n# rank={rk}\n# field=Q\nshape={tf}\n");
                                                for (ti, term) in terms.iter().enumerate() {
                                                    let fv = |v: &Vec<(i64, u64)>| v.iter().map(|&(p, q)| if q == 1 { p.to_string() } else { format!("{p}/{q}") }).collect::<Vec<_>>().join(",");
                                                    txt.push_str(&format!("{ti}: {} | {} | {}\n", fv(&term[0]), fv(&term[1]), fv(&term[2])));
                                                }
                                                let _ = std::fs::write(d.join("lifted").join(format!("{tf}_r{rk}_{fp:016x}_q.txt")), txt);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    } else {
                        stale += 50;
                    }
                    if stale >= stale_lim {
                        let rk = orbits.len() * act.g + fixed.len();
                        let mut did_plus = false;
                        if rk + act.g <= local_best + slack * act.g {
                            for _ in 0..8 {
                                if plus_orbit(&act, &mut orbits, &mut canon, &mut fixed, &mut dirty, &mut rng) {
                                    did_plus = true;
                                    break;
                                }
                            }
                        }
                        if did_plus {
                            stale = 0;
                        } else {
                            // Restart from global best or local best
                            let sb = shared_best.lock().unwrap();
                            if sb.0 < local_best && (rng.next_u64() & 1) == 0 {
                                local_best = sb.0;
                                best_o = sb.1.clone();
                                best_f = sb.2.clone();
                            }
                            drop(sb);
                            orbits = best_o.clone();
                            fixed = best_f.clone();
                            canon = build_canon(&act, &orbits);
                            stale = 0;
                        }
                    }
                }
                shared_best.lock().unwrap().4 += flips;
            })
        })
        .collect();
    for h in handles {
        h.join().unwrap();
    }
    let sb = shared_best.lock().unwrap();
    println!(
        "{{\"fmt\":\"{}\",\"group\":\"{}\",\"g\":{},\"init_rank\":{},\"best_rank\":{},\"best_orbits\":{},\"best_fixed\":{},\"flips\":{},\"tested\":{},\"lifted\":{},\"seconds\":{:.2}}}",
        fmt, group, act.g, init_rank, sb.0, sb.1.len(), sb.2.len(), sb.4, sb.5, sb.6, t0.elapsed().as_secs_f64()
    );
    0
}
