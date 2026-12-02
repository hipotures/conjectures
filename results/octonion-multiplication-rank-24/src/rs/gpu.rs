//! Safe wrapper over the CUDA warp-per-walk F2 search (cuda/walk.cu).

use crate::scheme::{Ring, Scheme, Term};
use crate::walk::Walker;
use std::ffi::{CStr, c_char, c_void};

#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct GpuParams {
    pub walks: u32,
    /// 1 if any matrix of the format has more than 32 entries (u64 factors), else 0 (u32).
    pub wide: u32,
    /// Probe rounds per step.
    pub probes: u32,
    pub slack: u32,
    pub target: u32,
    /// Plus transition with probability 1/plus_denom after a step without a flip (0 = off).
    pub plus_denom: u32,
    /// Bit 0: full settle (pairwise reduction scan after every move); bit 1: group reductions.
    pub flags: u32,
    /// 0 = F2, 1 = ZT, 2 = F3 (set from the start scheme by `GpuSearch::new`).
    pub ring: u32,
    /// Plus transition after this many steps without a reduction (0 = off).
    pub plateau: u64,
    pub seed: u64,
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct GpuCounters {
    pub flips: u64,
    pub misses: u64,
    pub plus: u64,
    pub resets: u64,
    pub reductions: u64,
    pub groups: u64,
}

unsafe extern "C" {
    fn fg_last_error() -> *const c_char;
    fn fg_create(p: *const GpuParams, start: *const u64, rank: u32, out: *mut *mut c_void) -> i32;
    fn fg_slots(h: *mut c_void) -> i32;
    fn fg_kernel_info(h: *mut c_void, out: *mut i32);
    fn fg_build_flags() -> i32;
    fn fg_step(h: *mut c_void, steps: u64, best: *mut i32, walk: *mut i32, c: *mut GpuCounters, ms: *mut f32) -> i32;
    fn fg_get_best(h: *mut c_void, walk: i32, out: *mut u64, cap: u32, n: *mut u32) -> i32;
    fn fg_best_ranks(h: *mut c_void, out: *mut i32) -> i32;
    fn fg_word_bytes(h: *mut c_void) -> i32;
    fn fg_get_all(h: *mut c_void, which: i32, out: *mut c_void, ranks: *mut i32) -> i32;
    fn fg_copy_walks(h: *mut c_void, pairs: *const i32, n: i32) -> i32;
    fn fg_destroy(h: *mut c_void);
}

fn err() -> String {
    unsafe { CStr::from_ptr(fg_last_error()) }.to_string_lossy().into_owned()
}

pub struct GpuSearch {
    h: *mut c_void,
    fmt: crate::scheme::Format,
    ring: Ring,
    pub slots: usize,
    pub walks: usize,
}

pub struct StepResult {
    pub best_rank: usize,
    pub best_walk: i32,
    pub counters: GpuCounters,
    pub kernel_ms: f32,
}

impl GpuSearch {
    /// `start` is reduced on the host first (same invariant as the kernel maintains).
    pub fn new(start: &Scheme, mut p: GpuParams) -> Result<Self, String> {
        let big = start.fmt.dims().iter().any(|&d| d > 32);
        p.ring = match start.ring {
            Ring::F2 => 0,
            Ring::ZT => 1,
            Ring::F3 => 2,
        };
        p.wide = u32::from(big);
        let (flat, start_rank): (Vec<u64>, u32) = if start.ring == Ring::F2 {
            let reduced = Walker::new(start, 0).terms;
            let r = reduced.len() as u32;
            (reduced.iter().flatten().copied().collect(), r)
        } else if big {
            let mut v = Vec::with_capacity(start.rank() * 6);
            for (pos, neg) in start.terms.iter().zip(&start.neg) {
                for c in 0..3 {
                    v.push(pos[c]);
                    v.push(neg[c]);
                }
            }
            (v, start.rank() as u32)
        } else {
            let mut v = Vec::with_capacity(start.rank() * 3);
            for (pos, neg) in start.terms.iter().zip(&start.neg) {
                for c in 0..3 {
                    v.push((pos[c] as u32 as u64) | ((neg[c] as u32 as u64) << 32));
                }
            }
            (v, start.rank() as u32)
        };
        let mut h = std::ptr::null_mut();
        if unsafe { fg_create(&p, flat.as_ptr(), start_rank, &mut h) } != 0 {
            return Err(err());
        }
        let slots = unsafe { fg_slots(h) } as usize;
        Ok(GpuSearch { h, fmt: start.fmt, ring: start.ring, slots, walks: p.walks as usize })
    }

    pub fn step(&mut self, steps: u64) -> Result<StepResult, String> {
        let (mut best, mut walk, mut c, mut ms) = (0i32, 0i32, GpuCounters::default(), 0f32);
        if unsafe { fg_step(self.h, steps, &mut best, &mut walk, &mut c, &mut ms) } != 0 {
            return Err(err());
        }
        Ok(StepResult { best_rank: best as usize, best_walk: walk, counters: c, kernel_ms: ms })
    }

    /// [registers per thread, resident blocks per SM, warps per block, SMs, shared memory per block]
    /// of the launched kernel; zeros before the first step.
    /// Walk-changing build macros (bit 0 FMM_COMPACT, 1 lean warp draw, 2 lean lane RNG,
    /// 3 FMM_SPEC_RNG, 4 FMM_SPLITMIX).
    pub fn build_flags() -> i32 {
        unsafe { fg_build_flags() }
    }

    pub fn kernel_info(&self) -> [i32; 5] {
        let mut v = [0i32; 5];
        unsafe { fg_kernel_info(self.h, v.as_mut_ptr()) };
        v
    }

    pub fn best_ranks(&self) -> Result<Vec<i32>, String> {
        let mut v = vec![0i32; self.walks];
        if unsafe { fg_best_ranks(self.h, v.as_mut_ptr()) } != 0 {
            return Err(err());
        }
        Ok(v)
    }

    /// Replace each `dst` walk by a copy of the best scheme of its `src` walk (disjoint sets).
    pub fn copy_walks(&mut self, pairs: &[(i32, i32)]) -> Result<(), String> {
        let flat: Vec<i32> = pairs.iter().flat_map(|&(d, s)| [d, s]).collect();
        if unsafe { fg_copy_walks(self.h, flat.as_ptr(), pairs.len() as i32) } != 0 {
            return Err(err());
        }
        Ok(())
    }

    /// Every walk's scheme: `best = false` its current state, `true` its best scheme so far.
    pub fn all_schemes(&self, best: bool) -> Result<Vec<Scheme>, String> {
        let per = self.slots * 3 * 32;
        let cells = self.walks * per;
        let mut ranks = vec![0i32; self.walks];
        let wb = unsafe { fg_word_bytes(self.h) };
        let mut out = Vec::with_capacity(self.walks);
        if wb == 16 {
            let mut words = vec![0u64; cells * 2];
            if unsafe { fg_get_all(self.h, best as i32, words.as_mut_ptr().cast(), ranks.as_mut_ptr()) } != 0 {
                return Err(err());
            }
            for w in 0..self.walks {
                let base = &words[w * per * 2..(w + 1) * per * 2];
                let (mut terms, mut neg) = (Vec::new(), Vec::new());
                for slot in 0..self.slots {
                    for lane in 0..32 {
                        let (mut tp, mut tn) = ([0u64; 3], [0u64; 3]);
                        for c in 0..3 {
                            let idx = ((slot * 3 + c) * 32 + lane) * 2;
                            tp[c] = base[idx];
                            tn[c] = base[idx + 1];
                        }
                        if tp.iter().chain(&tn).any(|&x| x != 0) {
                            terms.push(tp);
                            neg.push(tn);
                        }
                    }
                }
                debug_assert_eq!(terms.len(), ranks[w] as usize);
                out.push(Scheme { fmt: self.fmt, ring: self.ring, terms, neg });
            }
            return Ok(out);
        }
        let words: Vec<u64> = if wb == 8 {
            let mut v = vec![0u64; cells];
            if unsafe { fg_get_all(self.h, best as i32, v.as_mut_ptr().cast(), ranks.as_mut_ptr()) } != 0 {
                return Err(err());
            }
            v
        } else {
            let mut v = vec![0u32; cells];
            if unsafe { fg_get_all(self.h, best as i32, v.as_mut_ptr().cast(), ranks.as_mut_ptr()) } != 0 {
                return Err(err());
            }
            v.into_iter().map(u64::from).collect()
        };
        for w in 0..self.walks {
            let base = &words[w * per..(w + 1) * per];
            let (mut terms, mut neg) = (Vec::new(), Vec::new());
            for slot in 0..self.slots {
                for lane in 0..32 {
                    let t = [0, 1, 2].map(|c| base[(slot * 3 + c) * 32 + lane]);
                    if t.iter().any(|&x| x != 0) {
                        if self.ring.is_signed() {
                            terms.push([t[0] as u32 as u64, t[1] as u32 as u64, t[2] as u32 as u64]);
                            neg.push([(t[0] >> 32) as u32 as u64, (t[1] >> 32) as u32 as u64, (t[2] >> 32) as u32 as u64]);
                        } else {
                            terms.push(t);
                        }
                    }
                }
            }
            debug_assert_eq!(terms.len(), ranks[w] as usize);
            out.push(Scheme { fmt: self.fmt, ring: self.ring, terms, neg });
        }
        Ok(out)
    }

    pub fn best_scheme(&self, walk: i32) -> Result<Scheme, String> {
        let cap = 32 * self.slots as u32;
        let wb = unsafe { fg_word_bytes(self.h) };
        let stride = if wb == 16 { 6 } else { 3 };
        let mut buf = vec![0u64; stride * cap as usize];
        let mut n = 0u32;
        if unsafe { fg_get_best(self.h, walk, buf.as_mut_ptr(), cap, &mut n) } != 0 {
            return Err(err());
        }
        if wb == 16 {
            let (mut terms, mut neg) = (Vec::with_capacity(n as usize), Vec::with_capacity(n as usize));
            for c in buf[..6 * n as usize].chunks(6) {
                terms.push([c[0], c[2], c[4]]);
                neg.push([c[1], c[3], c[5]]);
            }
            Ok(Scheme { fmt: self.fmt, ring: self.ring, terms, neg })
        } else if self.ring.is_signed() {
            let (mut terms, mut neg) = (Vec::with_capacity(n as usize), Vec::with_capacity(n as usize));
            for c in buf[..3 * n as usize].chunks(3) {
                terms.push([c[0] as u32 as u64, c[1] as u32 as u64, c[2] as u32 as u64]);
                neg.push([(c[0] >> 32) as u32 as u64, (c[1] >> 32) as u32 as u64, (c[2] >> 32) as u32 as u64]);
            }
            Ok(Scheme { fmt: self.fmt, ring: self.ring, terms, neg })
        } else {
            let terms: Vec<Term> = buf[..3 * n as usize].chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            Ok(Scheme { fmt: self.fmt, ring: self.ring, terms, neg: Vec::new() })
        }
    }
}

impl Drop for GpuSearch {
    fn drop(&mut self) {
        unsafe { fg_destroy(self.h) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scheme::Format;

    fn params(target: u32, plateau: u64, plus_denom: u32) -> GpuParams {
        GpuParams { walks: 64, wide: 0, probes: 8, slack: 3, target, plus_denom, flags: 3, ring: 0, plateau, seed: 5 }
    }

    /// Every walk's best scheme must verify and have the reported rank, under both plus policies,
    /// for a narrow (u32) and a wide (u64) format.
    #[test]
    fn gpu_best_schemes_are_valid() {
        for (fmt, plateau, denom, flags) in [((3, 3, 3), 200, 0, 1), ((4, 4, 4), 0, 4, 2), ((6, 6, 3), 300, 4, 3), ((5, 5, 5), 500, 4, 2)] {
            let f = Format::new(fmt.0, fmt.1, fmt.2).unwrap();
            let mut g = GpuSearch::new(&Scheme::naive(f), GpuParams { flags, ..params(0, plateau, denom) }).unwrap();
            for _ in 0..3 {
                let r = g.step(20_000).unwrap();
                assert!(r.counters.flips > 0);
                for w in [0, 17, 63, r.best_walk] {
                    let s = g.best_scheme(w).unwrap();
                    s.verify().unwrap_or_else(|e| panic!("{f} walk {w}: {e}"));
                }
                let s = g.best_scheme(r.best_walk).unwrap();
                assert_eq!(s.rank(), r.best_rank);
            }
        }
    }

    #[test]
    fn gpu_all_schemes_are_valid() {
        let start = Scheme::naive(Format::new(3, 3, 4).unwrap());
        let mut g = GpuSearch::new(&start, params(0, 1000, 4)).unwrap();
        g.step(20_000).unwrap();
        for best in [false, true] {
            let all = g.all_schemes(best).unwrap();
            assert_eq!(all.len(), 64);
            for s in &all {
                s.verify().unwrap();
            }
        }
    }

    #[test]
    fn gpu_copy_walks_keeps_validity() {
        let f = Format::new(4, 4, 4).unwrap();
        let mut g = GpuSearch::new(&Scheme::naive(f), params(0, 1000, 4)).unwrap();
        g.step(20_000).unwrap();
        let br = g.best_ranks().unwrap();
        let src = (0..br.len()).min_by_key(|&i| br[i]).unwrap() as i32;
        let pairs: Vec<(i32, i32)> = (0..64).filter(|&w| w != src).map(|w| (w, src)).collect();
        g.copy_walks(&pairs).unwrap();
        let br2 = g.best_ranks().unwrap();
        assert!(br2.iter().all(|&r| r == br[src as usize]));
        g.step(20_000).unwrap();
        for w in 0..64 {
            g.best_scheme(w).unwrap().verify().unwrap();
        }
    }

    /// ZT: every walk's best scheme is valid over Z, for several formats; finds Strassen's 7.
    #[test]
    fn gpu_zt_schemes_are_valid() {
        for (fmt, plateau, denom) in [((2, 2, 2), 200, 4), ((3, 3, 3), 300, 4), ((4, 4, 4), 1000, 4), ((3, 4, 5), 500, 0)] {
            let f = Format::new(fmt.0, fmt.1, fmt.2).unwrap();
            let start = Scheme::naive_in(f, Ring::ZT);
            let mut g = GpuSearch::new(&start, GpuParams { flags: 1, ..params(0, plateau, denom) }).unwrap();
            for _ in 0..3 {
                let r = g.step(20_000).unwrap();
                assert!(r.counters.flips > 0, "{f}: no flips");
                for w in [0, 31, 63, r.best_walk] {
                    let s = g.best_scheme(w).unwrap();
                    assert_eq!(s.ring, Ring::ZT);
                    s.verify().unwrap_or_else(|e| panic!("{f} walk {w}: {e}"));
                }
                assert_eq!(g.best_scheme(r.best_walk).unwrap().rank(), r.best_rank);
            }
        }
        let f = Format::new(2, 2, 2).unwrap();
        let mut g = GpuSearch::new(&Scheme::naive_in(f, Ring::ZT), GpuParams { flags: 1, ..params(7, 200, 4) }).unwrap();
        let mut best = 8;
        for _ in 0..20 {
            best = g.step(20_000).unwrap().best_rank;
            if best <= 7 {
                break;
            }
        }
        assert_eq!(best, 7, "Strassen rank over Z not found");
    }

    /// Shared-memory term storage (flags bit 3) runs exactly the same walk as register storage:
    /// identical counters, ranks and schemes after several launches, for u32, u64 and ZT, with
    /// random and cyclic probing and with lane shuffles (flags bit 4); all schemes stay valid.
    #[test]
    fn gpu_smem_matches_registers() {
        if GpuSearch::build_flags() & 1 != 0 {
            eprintln!("skipped: FMM_COMPACT remaps slots in the shared-memory kernels only");
            return;
        }
        let cases = [((4, 4, 4), Ring::F2), ((5, 5, 5), Ring::F2), ((6, 6, 6), Ring::F2), ((4, 4, 5), Ring::ZT)];
        for (fmt, ring) in cases {
            for cyclic in [0u32, 4, 16, 20] {
                let f = Format::new(fmt.0, fmt.1, fmt.2).unwrap();
                let start = Scheme::naive_in(f, ring);
                let run = |flags: u32| {
                    let mut g = GpuSearch::new(&start, GpuParams { flags, ..params(0, 2000, 4) }).unwrap();
                    let mut out = Vec::new();
                    for _ in 0..3 {
                        let c = g.step(20_000).unwrap().counters;
                        out.push((c.flips, c.misses, c.plus, c.resets, c.reductions));
                    }
                    (out, g.best_ranks().unwrap(), g.all_schemes(false).unwrap())
                };
                let (cr, rr, sr) = run(1 | cyclic);
                let (cs, rs, ss) = run(1 | cyclic | 8);
                assert_eq!(cr, cs, "{f} {ring:?} cyclic={cyclic}: counters differ");
                assert_eq!(rr, rs, "{f} {ring:?} cyclic={cyclic}: best ranks differ");
                assert!(sr.iter().zip(&ss).all(|(a, b)| a.terms == b.terms), "{f}: schemes differ");
                for s in &ss {
                    s.verify().unwrap_or_else(|e| panic!("{f} {ring:?} cyclic={cyclic}: {e}"));
                }
                assert!(cr[2].0 > 0);
            }
        }
    }

    /// Full-settle invariant over F2 after many launches, for every storage/probe variant built in
    /// (and for FMM_COMPACT builds, whose removals move terms between slots): no zero factor and
    /// no two terms of a walk's current scheme agree in two modes; every scheme verifies.
    #[test]
    fn gpu_settle_invariant_holds() {
        for (fmt, flags) in [((4, 4, 4), 9u32), ((5, 5, 5), 9), ((6, 6, 6), 9), ((4, 4, 4), 13), ((5, 5, 4), 25), ((4, 4, 4), 1), ((5, 5, 5), 11), ((4, 4, 4), 11)] {
            let f = Format::new(fmt.0, fmt.1, fmt.2).unwrap();
            let mut g = match GpuSearch::new(&Scheme::naive(f), GpuParams { flags, ..params(0, 500, 4) }) {
                // FMM_COMPACT builds reject lane shuffle with shared memory
                Err(e) if flags & 16 != 0 && format!("{e}").contains("lane shuffle") => continue,
                r => r.unwrap(),
            };
            for _ in 0..4 {
                g.step(20_000).unwrap();
            }
            for s in g.all_schemes(false).unwrap() {
                s.verify().unwrap_or_else(|e| panic!("{f} flags {flags}: {e}"));
                for (i, a) in s.terms.iter().enumerate() {
                    assert!(a.iter().all(|&x| x != 0), "{f} flags {flags}: zero factor");
                    for b in &s.terms[i + 1..] {
                        let same = (0..3).filter(|&d| a[d] == b[d]).count();
                        assert!(same < 2, "{f} flags {flags}: two terms agree in {same} modes");
                    }
                }
            }
        }
    }

    /// ZT version of the settle invariant (covers ZT + shared memory, and ZT + compaction in
    /// FMM_COMPACT builds): no zero factor, and no pair agreeing up to sign in two modes whose
    /// merge (the kernel's rule: u_k += s_i s_j q_k on the remaining mode k) stays ternary.
    #[test]
    fn gpu_zt_settle_invariant_holds() {
        let zneg = |(p, n): (u64, u64)| (n, p);
        let zeq = |u: (u64, u64), v: (u64, u64)| if u == v { 1 } else if u == zneg(v) { -1 } else { 0 };
        let ternary_sum = |u: (u64, u64), v: (u64, u64)| ((u.0 & v.0) | (u.1 & v.1)) == 0;
        for (fmt, flags) in [((4, 4, 4), 9u32), ((4, 4, 5), 9), ((3, 4, 5), 13), ((4, 4, 4), 1), ((4, 4, 4), 29)] {
            let f = Format::new(fmt.0, fmt.1, fmt.2).unwrap();
            let mut g = GpuSearch::new(&Scheme::naive_in(f, Ring::ZT), GpuParams { flags, ..params(0, 2000, 0) }).unwrap();
            for _ in 0..4 {
                g.step(20_000).unwrap();
            }
            for sch in g.all_schemes(false).unwrap() {
                sch.verify().unwrap_or_else(|e| panic!("{f} flags {flags}: {e}"));
                let items: Vec<[(u64, u64); 3]> = sch.terms.iter().zip(&sch.neg).map(|(p, n)| [(p[0], n[0]), (p[1], n[1]), (p[2], n[2])]).collect();
                for (i, q) in items.iter().enumerate() {
                    assert!(q.iter().all(|&(p, n)| (p | n) != 0), "{f} flags {flags}: zero factor");
                    for u in &items[i + 1..] {
                        let sg = [zeq(u[0], q[0]), zeq(u[1], q[1]), zeq(u[2], q[2])];
                        if sg.iter().filter(|&&x| x != 0).count() < 2 {
                            continue;
                        }
                        let k = if sg[0] == 0 { 0 } else if sg[1] == 0 { 1 } else { 2 };
                        let sig = (0..3).filter(|&j| j != k).map(|j| sg[j]).product::<i32>();
                        let add = if sig > 0 { q[k] } else { zneg(q[k]) };
                        let add2 = if sig > 0 { u[k] } else { zneg(u[k]) };
                        assert!(!ternary_sum(u[k], add) && !ternary_sum(q[k], add2), "{f} flags {flags}: mergeable pair left");
                    }
                }
            }
        }
    }

    #[test]
    fn gpu_finds_rank_23() {
        let f = Format::new(3, 3, 3).unwrap();
        let mut g = GpuSearch::new(&Scheme::naive(f), params(23, 1000, 0)).unwrap();
        let mut best = 27;
        for _ in 0..50 {
            best = g.step(50_000).unwrap().best_rank;
            if best <= 23 {
                break;
            }
        }
        assert_eq!(best, 23);
    }

    #[test]
    fn gpu_f3_schemes_are_valid() {
        for (fmt, flags) in [
            (Format::new(3, 3, 3).unwrap(), 9u32),
            (Format::Octonion, 9),
            (Format::Octonion, 29),
            (Format::new(3, 3, 3).unwrap(), 31),
            (Format::Octonion, 31),
        ] {
            let start = Scheme::naive_in(fmt, Ring::F3);
            let mut g = GpuSearch::new(&start, GpuParams { flags, ..params(0, 200, 4) }).unwrap();
            let r = g.step(5000).unwrap();
            assert!(r.counters.flips > 0);
            if flags & 2 != 0 {
                assert!(r.counters.groups > 0, "{fmt} flags {flags}: expected F3 group reductions");
            }
            for w in 0..8 {
                let s = g.best_scheme(w).unwrap();
                assert_eq!(s.ring, Ring::F3);
                s.verify().unwrap();
            }
        }
    }

    #[test]
    fn gpu_wide_signed_schemes_are_valid() {
        for (name, ring, flags) in [("uw6", Ring::ZT, 29u32), ("uk6", Ring::ZT, 9), ("uw6", Ring::F3, 9), ("kk6", Ring::F3, 29)] {
            let f = Format::parse(name).unwrap();
            let start = Scheme::naive_in(f, ring);
            let mut g = GpuSearch::new(&start, GpuParams { walks: 32, flags, ..params(0, 200, 4) }).unwrap();
            let r = g.step(5_000).unwrap();
            assert!(r.counters.flips > 0, "{name} {ring:?}: expected flips");
            for w in [0, 7, r.best_walk] {
                let s = g.best_scheme(w).unwrap();
                assert_eq!(s.ring, ring);
                s.verify().unwrap_or_else(|e| panic!("{name} {ring:?} walk {w}: {e}"));
            }
            let all = g.all_schemes(true).unwrap();
            assert_eq!(all.len(), 32);
            all[0].verify().unwrap();
            g.copy_walks(&[(1, 0)]).unwrap();
            assert_eq!(g.best_scheme(1).unwrap().rank(), g.best_scheme(0).unwrap().rank());
        }
    }
}
