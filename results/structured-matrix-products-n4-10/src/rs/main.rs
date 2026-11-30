//! `fmm` command line.
//!
//!   fmm verify FILE...                      check F2 schemes (artifact text format)
//!   fmm naive MxNxP [OUT]                   write the standard algorithm
//!   fmm walk  --start FILE|MxNxP [options]  multi-threaded CPU flip-graph search
//!   fmm bench --format MxNxP [options]      flips/s of the CPU walker on the naive scheme
//!   fmm gpu   --start FILE|MxNxP [options]  CUDA warp-per-walk search (feature `gpu`)
//!   fmm lift  [--budget N] [--out DIR] [--hensel] FILE...  ternary sign lift (and with --hensel a
//!             2-adic Hensel lift + rational reconstruction) of F2 schemes, one JSON line each
//!
//! walk/bench options: --threads N (default 4) --seconds S --target R --probes K
//!   --plateau L --slack S --seed X --out DIR (walk/gpu: improvements are written there)
//! gpu options: --walks W (default 4096) --plus-denom N (0 = off) --launch-steps N (steps per
//!   walk per kernel launch, default 200000); --plateau 0 disables plateau-triggered plus;
//!   --ring F2|ZT|F3 (naive start in that ring; a start file carries its own field=);
//!   --launches N: stop after N kernel launches (deterministic runs for A/B identity checks);
//!   --flags F: bit 0 full settle after every move (default 1), bit 1 group reductions, bit 2
//!   cyclic probe modes (one random mode per step, then d+1, d+2, ...), bit 3 terms in shared
//!   memory instead of registers (all F2 flag combinations and ZT), bit 4 lane shuffle (every
//!   1024 steps one slot is exchanged between lanes l and l^m; rejected with shared memory in
//!   FMM_COMPACT builds). ZT requires bits 0-1 = 1 (full settle, no groups);
//!   --pool-delta D (0 = off): every --pool-every launches, walks whose best rank exceeds the
//!   global best by more than D restart from the best scheme of a random walk at the global best.
//!   A file named STOP in the --out directory ends a gpu run early (summary still printed).
//!   --harvest R (F2 only, needs --out): every --harvest-every launches, the current scheme of every
//!   walk with rank <= R is deduplicated and tested for a ternary lift to Z by --lift-threads CPU
//!   workers (budget --lift-budget); one JSON line per scheme in OUT/lift.jsonl, lifts in OUT/lifted/.
//!   --hensel-rank H: schemes of rank <= H that pass the general mod-4 test also get a full Hensel
//!   lift with rational reconstruction (exact rational lifts written as OUT/lifted/*_q.txt).

use fmm::scheme::{Format, Ring, Scheme, Term};
use fmm::walk::{WalkParams, WalkStats, Walker};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

mod octlift;
mod structcheck;

/// Background ternary-lift testing of harvested F2 schemes. Lower ranks are tested first; each rank
/// holds at most `PER_RANK` queued schemes (the rest are counted as skipped and may be offered again).
struct Harvester {
    shared: Arc<(Mutex<HarvestQueue>, std::sync::Condvar)>,
    workers: Vec<std::thread::JoinHandle<()>>,
    stats: Arc<Mutex<[u64; 7]>>, // submitted, skipped, tested, general_mod4, ternary_mod4, lifted, dropped
    tested_by_rank: Arc<Mutex<std::collections::BTreeMap<usize, [u64; 4]>>>, // tested, gen4, tern4, lifted
}

#[derive(Default)]
struct HarvestQueue {
    heap: std::collections::BinaryHeap<std::cmp::Reverse<(usize, u64)>>,
    items: std::collections::HashMap<u64, (Scheme, f64)>,
    per_rank: std::collections::HashMap<usize, usize>,
    seq: u64,
    closed: bool,
    /// After close, queued schemes of rank <= keep_rank are still tested (bounded by drain_left).
    keep_rank: usize,
    drain_left: usize,
}

impl Harvester {
    const PER_RANK: usize = 4000;

    fn new(dir: std::path::PathBuf, threads: usize, budget: u64, hensel_rank: usize) -> Self {
        std::fs::create_dir_all(dir.join("lifted")).unwrap_or_else(|e| die(e.to_string()));
        std::fs::create_dir_all(dir.join("mod4")).unwrap_or_else(|e| die(e.to_string()));
        let log = Arc::new(Mutex::new(
            std::fs::OpenOptions::new().create(true).append(true).open(dir.join("lift.jsonl")).unwrap_or_else(|e| die(e.to_string())),
        ));
        let shared = Arc::new((Mutex::new(HarvestQueue::default()), std::sync::Condvar::new()));
        let stats = Arc::new(Mutex::new([0u64; 7]));
        let tested_by_rank = Arc::new(Mutex::new(std::collections::BTreeMap::<usize, [u64; 4]>::new()));
        let workers = (0..threads)
            .map(|_| {
                let (shared, log, dir, stats, by_rank) = (shared.clone(), log.clone(), dir.clone(), stats.clone(), tested_by_rank.clone());
                std::thread::spawn(move || {
                    loop {
                        let (s, t) = {
                            let (m, cv) = &*shared;
                            let mut q = m.lock().unwrap();
                            loop {
                                if q.closed {
                                    let have_best = by_rank.lock().unwrap().range(..=q.keep_rank).map(|(_, e)| e[3]).sum::<u64>();
                                    if q.heap.peek().is_none_or(|top| top.0.0 > q.keep_rank) || q.drain_left == 0 || have_best >= 5 {
                                        return;
                                    }
                                }
                                if let Some(std::cmp::Reverse((rank, id))) = q.heap.pop() {
                                    *q.per_rank.get_mut(&rank).unwrap() -= 1;
                                    if q.closed { q.drain_left = q.drain_left.saturating_sub(1); }
                                    break q.items.remove(&id).unwrap();
                                }
                                q = cv.wait(q).unwrap();
                            }
                        };
                        let t1 = Instant::now();
                        let fp = s.fingerprint();
                        let name = format!("{}_r{}_{fp:016x}", s.fmt, s.rank());
                        if s.ring == Ring::F3 {
                            let r = fmm::f3lift::f3_support_lift(&s);
                            if r.supp_mod9 {
                                std::fs::write(dir.join("mod4").join(format!("{name}.scheme.txt")), s.to_text(&name, "fmm gpu f3 harvest"))
                                    .unwrap_or_else(|e| die(e.to_string()));
                            }
                            if let Some(q) = &r.rational {
                                let kind = if r.exact_zt { "EXACT ZT" } else { "EXACT Q" };
                                eprintln!("[{t:9.3}s] {kind} LIFT (F3): {name} max_den={}", r.max_den);
                                std::fs::write(
                                    dir.join("lifted").join(format!("{name}_q.txt")),
                                    fmm::f3lift::format_rational_scheme(&s, q, &format!("{name}_q")),
                                )
                                .unwrap_or_else(|e| die(e.to_string()));
                            }
                            let line = format!(
                                "{{\"t\":{t:.3},\"fingerprint\":\"{fp:016x}\",\"ring\":\"F3\",\"rank\":{},\"supp_mod9\":{},\"lifted_steps\":{},\"exact_zt\":{},\"lifted\":{},\"max_den\":{},\"lift_ms\":{:.1}}}\n",
                                s.rank(), r.supp_mod9, r.lifted_steps, r.exact_zt, r.rational.is_some(), r.max_den,
                                t1.elapsed().as_secs_f64() * 1e3
                            );
                            {
                                use std::io::Write;
                                log.lock().unwrap().write_all(line.as_bytes()).unwrap_or_else(|e| die(e.to_string()));
                            }
                            let mut st = stats.lock().unwrap();
                            st[2] += 1;
                            st[3] += r.supp_mod9 as u64;
                            st[4] += r.exact_zt as u64;
                            st[5] += r.rational.is_some() as u64;
                            let mut br = by_rank.lock().unwrap();
                            let e = br.entry(s.rank()).or_insert([0u64; 4]);
                            e[0] += 1;
                            e[1] += r.supp_mod9 as u64;
                            e[2] += r.exact_zt as u64;
                            e[3] += r.rational.is_some() as u64;
                            continue;
                        }
                        let gen4 = fmm::lift::general_mod4(&s);
                        // A ternary lift is a special 2-adic lift (d = sign bits on the support, 0
                        // elsewhere), so failing the general mod-4 test rules it out as well.
                        let r = if gen4 { fmm::lift::ternary_lift(&s, budget, fp) } else { fmm::lift::LiftReport::default() };
                        let hj = if gen4 && s.rank() <= hensel_rank {
                            let h = hensel_json(&s, Some(&dir.join("lifted")), &name);
                            if h.starts_with("\"lifted") {
                                eprintln!("[{t:9.3}s] RATIONAL LIFT: {name} {h}");
                            }
                            h
                        } else {
                            "null".into()
                        };
                        if r.mod4_consistent || gen4 {
                            std::fs::write(dir.join("mod4").join(format!("{name}.scheme.txt")), s.to_text(&name, "fmm gpu harvest"))
                                .unwrap_or_else(|e| die(e.to_string()));
                        }
                        if let Some(z) = &r.lifted {
                            eprintln!("[{t:9.3}s] LIFT: {name} has a ternary lift over Z");
                            std::fs::write(dir.join("lifted").join(format!("{name}_zt.scheme.txt")), z.to_text(&format!("{name}_zt"), "fmm gpu harvest + lift"))
                                .unwrap_or_else(|e| die(e.to_string()));
                        }
                        let line = format!(
                            "{{\"t\":{t:.3},\"fingerprint\":\"{fp:016x}\",\"rank\":{},\"general_mod4\":{gen4},\"hensel\":{hj},\"ternary_mod4\":{},\"vars\":{},\"dim\":{},\"hard_positions\":{},\"best_violations\":{},\"exhaustive\":{},\"lifted\":{},\"lift_ms\":{:.1}}}\n",
                            s.rank(), r.mod4_consistent, r.vars, r.dim, r.hard_positions,
                            if r.mod4_consistent { r.best_violations as i64 } else { -1 }, r.exhaustive, r.lifted.is_some(),
                            t1.elapsed().as_secs_f64() * 1e3
                        );
                        {
                            use std::io::Write;
                            log.lock().unwrap().write_all(line.as_bytes()).unwrap_or_else(|e| die(e.to_string()));
                        }
                        let mut st = stats.lock().unwrap();
                        st[2] += 1;
                        st[3] += gen4 as u64;
                        st[4] += r.mod4_consistent as u64;
                        st[5] += r.lifted.is_some() as u64;
                        let mut br = by_rank.lock().unwrap();
                        let e = br.entry(s.rank()).or_insert([0u64; 4]);
                        e[0] += 1;
                        e[1] += gen4 as u64;
                        e[2] += r.mod4_consistent as u64;
                        e[3] += r.lifted.is_some() as u64;
                    }
                })
            })
            .collect();
        Harvester { shared, workers, stats, tested_by_rank }
    }

    /// Queue a scheme; returns false if its rank's queue is full (the caller may offer it again later).
    fn submit(&self, s: Scheme, t: f64) -> bool {
        let rank = s.rank();
        let (m, cv) = &*self.shared;
        let mut q = m.lock().unwrap();
        let n = q.per_rank.entry(rank).or_insert(0);
        if *n >= Self::PER_RANK {
            drop(q);
            self.stats.lock().unwrap()[1] += 1;
            return false;
        }
        *n += 1;
        q.seq += 1;
        let id = q.seq;
        q.items.insert(id, (s, t));
        q.heap.push(std::cmp::Reverse((rank, id)));
        drop(q);
        cv.notify_one();
        self.stats.lock().unwrap()[0] += 1;
        true
    }

    /// Stops: queued schemes of rank <= `keep_rank` are still tested, the rest are dropped (counted).
    fn finish(mut self, keep_rank: usize) -> String {
        {
            let (m, cv) = &*self.shared;
            let mut q = m.lock().unwrap();
            q.closed = true;
            q.keep_rank = keep_rank;
            q.drain_left = 32;
            cv.notify_all();
        }
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        self.stats.lock().unwrap()[6] = self.shared.0.lock().unwrap().items.len() as u64;
        let st = *self.stats.lock().unwrap();
        let by_rank: Vec<String> = self
            .tested_by_rank
            .lock()
            .unwrap()
            .iter()
            .map(|(r, e)| format!("\"{r}\":{{\"tested\":{},\"general_mod4\":{},\"ternary_mod4\":{},\"lifted\":{}}}", e[0], e[1], e[2], e[3]))
            .collect();
        format!(
            ",\"harvest_unique\":{},\"harvest_skipped\":{},\"harvest_dropped_at_stop\":{},\"lift_tested\":{},\"general_mod4_pass\":{},\"ternary_mod4_pass\":{},\"lifted\":{},\"lift_by_rank\":{{{}}}",
            st[0], st[1], st[6], st[2], st[3], st[4], st[5], by_rank.join(",")
        )
    }
}

/// Hensel outcome as a JSON value; a rational lift is also written to `dir/name_q.txt` if given.
fn hensel_json(s: &Scheme, dir: Option<&std::path::Path>, name: &str) -> String {
    use fmm::lift::HenselOutcome::*;
    match fmm::lift::hensel_rational(s, 1, s.fingerprint()) {
        Stuck { step } => format!("\"stuck_step_{step}\""),
        NoReconstruction => "\"no_reconstruction\"".into(),
        NotExact => "\"not_exact\"".into(),
        Lifted { den, terms } => {
            if let Some(d) = dir {
                let mut txt = format!("# name={name}_q\n# rank={}\n# field=Q (exact rational lift of an F2 scheme, coefficients p/q per entry, row-major A, B, C)\nshape={}\n", s.rank(), s.fmt);
                for (t, term) in terms.iter().enumerate() {
                    let f = |v: &Vec<(i64, u64)>| v.iter().map(|&(p, q)| if q == 1 { p.to_string() } else { format!("{p}/{q}") }).collect::<Vec<_>>().join(",");
                    txt.push_str(&format!("{t}: {} | {} | {}\n", f(&term[0]), f(&term[1]), f(&term[2])));
                }
                std::fs::write(d.join(format!("{name}_q.txt")), txt).unwrap_or_else(|e| die(e.to_string()));
            }
            format!("\"lifted_den_{den}\"")
        }
    }
}

fn die(msg: impl AsRef<str>) -> ! {
    eprintln!("error: {}", msg.as_ref());
    std::process::exit(2)
}

struct Opts {
    threads: usize,
    seconds: f64,
    target: usize,
    params: WalkParams,
    seed: u64,
    out: Option<std::path::PathBuf>,
    start: Option<String>,
    format: Option<Format>,
    chunk: u64,
    walks: u32,
    plus_denom: u32,
    launch_steps: u64,
    max_launches: u64,
    flags: u32,
    pool_delta: usize,
    pool_every: u64,
    islands: usize,
    ring: Ring,
    harvest: usize,
    harvest_every: u64,
    lift_threads: usize,
    lift_budget: u64,
    hensel_rank: usize,
}

fn parse_opts(args: &[String]) -> Opts {
    let mut o = Opts {
        threads: 4,
        seconds: 10.0,
        target: 0,
        params: WalkParams::default(),
        seed: 1,
        out: None,
        start: None,
        format: None,
        chunk: 20_000,
        walks: 4096,
        plus_denom: 0,
        launch_steps: 200_000,
        max_launches: 0,
        flags: 1,
        pool_delta: 0,
        pool_every: 1,
        islands: 1,
        ring: Ring::F2,
        harvest: 0,
        harvest_every: 1,
        lift_threads: 4,
        lift_budget: 1 << 20,
        hensel_rank: 0,
    };
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || it.next().unwrap_or_else(|| die(format!("{a} needs a value"))).clone();
        let num = |s: String| -> u64 {
            let s = s.replace('_', "");
            if let Some(h) = s.strip_prefix("0x") { u64::from_str_radix(h, 16) } else { s.parse() }
                .unwrap_or_else(|e| die(format!("{a}: {e}")))
        };
        match a.as_str() {
            "--threads" => o.threads = num(val()) as usize,
            "--seconds" => o.seconds = val().parse().unwrap_or_else(|e| die(format!("--seconds: {e}"))),
            "--target" => o.target = num(val()) as usize,
            "--probes" => o.params.probes = num(val()) as u32,
            "--plateau" => o.params.plateau = num(val()),
            "--slack" => o.params.slack = num(val()) as usize,
            "--seed" => o.seed = num(val()),
            "--chunk" => o.chunk = num(val()),
            "--walks" => o.walks = num(val()) as u32,
            "--plus-denom" => o.plus_denom = num(val()) as u32,
            "--launch-steps" => o.launch_steps = num(val()),
            "--launches" => o.max_launches = num(val()),
            "--flags" => o.flags = num(val()) as u32,
            "--pool-delta" => o.pool_delta = num(val()) as usize,
            "--pool-every" => o.pool_every = num(val()),
            "--islands" => o.islands = num(val()).max(1) as usize,
            "--harvest" => o.harvest = num(val()) as usize,
            "--harvest-every" => o.harvest_every = num(val()).max(1),
            "--lift-threads" => o.lift_threads = num(val()).max(1) as usize,
            "--lift-budget" => o.lift_budget = num(val()),
            "--hensel-rank" => o.hensel_rank = num(val()) as usize,
            "--ring" => o.ring = Ring::parse(&val()).unwrap_or_else(|e| die(e)),
            "--out" => o.out = Some(val().into()),
            "--start" => o.start = Some(val()),
            "--format" => o.format = Some(Format::parse(&val()).unwrap_or_else(|e| die(e))),
            _ => die(format!("unknown option {a}")),
        }
    }
    o
}

fn load_start(spec: &str, ring: Ring) -> Scheme {
    if let Ok(f) = Format::parse(spec) {
        return Scheme::naive_in(f, ring);
    }
    let text = std::fs::read_to_string(spec).unwrap_or_else(|e| die(format!("{spec}: {e}")));
    let s = Scheme::parse(&text).unwrap_or_else(|e| die(format!("{spec}: {e}")));
    s.verify().unwrap_or_else(|e| die(format!("{spec}: start scheme invalid: {e}")));
    s
}

/// Shared search: `threads` independent walkers from `start`, until `seconds` or `target`.
fn search(start: &Scheme, o: &Opts, record: bool) -> (usize, WalkStats, f64) {
    let fmt = start.fmt;
    let global_best = Arc::new(AtomicUsize::new(start.rank()));
    let best_scheme: Arc<Mutex<Vec<Term>>> = Arc::new(Mutex::new(start.terms.clone()));
    let stop = Arc::new(AtomicBool::new(false));
    let t0 = Instant::now();
    let mut handles = Vec::new();
    for th in 0..o.threads {
        let (start, gb, bs, stop) = (start.clone(), global_best.clone(), best_scheme.clone(), stop.clone());
        let (params, target, chunk, seconds) = (o.params, o.target, o.chunk, o.seconds);
        let seed = o.seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (th as u64 + 1);
        let out = o.out.clone();
        handles.push(std::thread::spawn(move || {
            let mut w = Walker::new(&start, seed);
            let mut best = w.terms.clone();
            while !stop.load(Ordering::Relaxed) {
                w.run(chunk, &params, &mut best, target, |terms| {
                    if !record {
                        return;
                    }
                    let r = terms.len();
                    if gb.fetch_min(r, Ordering::AcqRel) > r {
                        let s = Scheme { fmt, ring: start.ring, terms: terms.to_vec(), neg: Vec::new() };
                        if let Err(e) = s.verify() {
                            eprintln!("BUG: walker produced invalid scheme: {e}");
                            std::process::exit(3);
                        }
                        let el = t0.elapsed().as_secs_f64();
                        eprintln!("[{el:9.3}s] thread {th}: rank {r}");
                        *bs.lock().unwrap() = terms.to_vec();
                        if let Some(dir) = &out {
                            let name = format!("{fmt}_r{r}_{:016x}", s.fingerprint());
                            let src = format!("fmm walk seed={seed:#x} thread={th} t={el:.3}s");
                            let _ = std::fs::write(dir.join(format!("{name}.scheme.txt")), s.to_text(&name, &src));
                        }
                    }
                });
                if w.rank() <= target || best.len() <= target {
                    stop.store(true, Ordering::Relaxed);
                }
                if t0.elapsed().as_secs_f64() >= seconds {
                    stop.store(true, Ordering::Relaxed);
                }
            }
            w.stats
        }));
    }
    let mut total = WalkStats::default();
    for h in handles {
        let s = h.join().unwrap();
        total.flips += s.flips;
        total.probe_misses += s.probe_misses;
        total.reductions += s.reductions;
        total.plus += s.plus;
        total.resets += s.resets;
    }
    (global_best.load(Ordering::Acquire), total, t0.elapsed().as_secs_f64())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(String::as_str).unwrap_or("");
    match cmd {
        "verify-struct" => std::process::exit(structcheck::main(&args[2..])),
        "to-f3" => std::process::exit(structcheck::to_f3_main(&args[2..])),
        "block6" => std::process::exit(structcheck::block6_main(&args[2..])),
        "block6-s40" => std::process::exit(structcheck::block6_s40_main(&args[2..])),
        "block8" => std::process::exit(structcheck::block8_main(&args[2..])),
        "block8-wide" => std::process::exit(structcheck::block8_wide_main(&args[2..])),
        "border" => std::process::exit(structcheck::border_main(&args[2..])),
        "mpl-to-f3" => std::process::exit(structcheck::mpl_to_f3_main(&args[2..])),
        "struct-symmetry" => std::process::exit(structcheck::symmetry_main(&args[2..])),
        "koszul-bound" => std::process::exit(structcheck::koszul_main(&args[2..])),
        "lift-oct" => std::process::exit(octlift::main(&args[2..])),
        "lift-f3" => {
            let (mut out_dir, mut files) = (None::<String>, Vec::new());
            let mut i = 2;
            while i < args.len() {
                if args[i] == "--out" { out_dir = Some(args[i + 1].clone()); i += 2; }
                else { files.push(args[i].clone()); i += 1; }
            }
            for f in &files {
                let text = std::fs::read_to_string(f).unwrap_or_else(|e| die(format!("{f}: {e}")));
                let s = Scheme::parse(&text).and_then(|s| s.verify().map(|_| s)).unwrap_or_else(|e| die(format!("{f}: {e}")));
                if s.ring != Ring::F3 { die(format!("{f}: lift-f3 needs an F3 scheme")); }
                let t0 = Instant::now();
                let res = fmm::f3lift::f3_support_lift(&s);
                if let (Some(q), Some(dir)) = (&res.rational, &out_dir) {
                    std::fs::create_dir_all(dir).unwrap_or_else(|e| die(format!("{dir}: {e}")));
                    let name = format!("{}_r{}_{:016x}_q", s.fmt, s.rank(), s.fingerprint());
                    let txt = fmm::f3lift::format_rational_scheme(&s, q, &name);
                    std::fs::write(format!("{dir}/{name}.txt"), txt).unwrap_or_else(|e| die(e.to_string()));
                }
                println!(
                    "{{\"file\":\"{f}\",\"format\":\"{}\",\"rank\":{},\"supp_mod9\":{},\"lifted_steps\":{},\"exact_zt\":{},\"lifted\":{},\"max_den\":{},\"recon_fails\":{},\"verify_failed\":{},\"seconds\":{:.3}}}",
                    s.fmt, s.rank(), res.supp_mod9, res.lifted_steps, res.exact_zt, res.rational.is_some(), res.max_den, res.recon_fails, res.verify_failed, t0.elapsed().as_secs_f64()
                );
            }
        }
        "emit-lean" => std::process::exit(structcheck::lean_main(&args[2..])),
        "showcase-struct" => std::process::exit(structcheck::showcase_main(&args[2..])),
        "showcase-oct" => std::process::exit(structcheck::showcase_oct_main(&args[2..])),
        "verify" => {
            let mut bad = 0;
            for f in &args[2..] {
                let text = std::fs::read_to_string(f).unwrap_or_else(|e| die(format!("{f}: {e}")));
                match Scheme::parse(&text).and_then(|s| s.verify().map(|_| s)) {
                    Ok(s) => println!(
                        "OK   {f}: rank {} {} over {}",
                        s.rank(),
                        s.fmt,
                        match s.ring {
                            Ring::F2 => "F2",
                            Ring::ZT => "Z (ternary)",
                            Ring::F3 => "F3",
                        }
                    ),
                    Err(e) => {
                        println!("FAIL {f}: {e}");
                        bad += 1;
                    }
                }
            }
            std::process::exit(if bad > 0 { 1 } else { 0 });
        }
        "lift" => {
            let (mut budget, mut out, mut files, mut hensel) = (1u64 << 22, None::<String>, Vec::new(), false);
            let mut i = 2;
            while i < args.len() {
                match args[i].as_str() {
                    "--budget" => { budget = args[i + 1].parse().unwrap_or_else(|e| die(format!("--budget: {e}"))); i += 1; }
                    "--out" => { out = Some(args[i + 1].clone()); i += 1; }
                    "--hensel" => hensel = true,
                    f => files.push(f.to_string()),
                }
                i += 1;
            }
            for f in &files {
                let text = std::fs::read_to_string(f).unwrap_or_else(|e| die(format!("{f}: {e}")));
                let s = Scheme::parse(&text).and_then(|s| s.verify().map(|_| s)).unwrap_or_else(|e| die(format!("{f}: {e}")));
                if s.ring != Ring::F2 { die(format!("{f}: lift needs an F2 scheme")); }
                let t0 = Instant::now();
                let g = fmm::lift::general_mod4(&s);
                let r = fmm::lift::ternary_lift(&s, budget, s.fingerprint());
                if let (Some(z), Some(dir)) = (&r.lifted, &out) {
                    std::fs::create_dir_all(dir).unwrap_or_else(|e| die(format!("{dir}: {e}")));
                    let name = format!("{}_r{}_{:016x}_zt", s.fmt, s.rank(), z.fingerprint());
                    std::fs::write(format!("{dir}/{name}.scheme.txt"), z.to_text(&name, &format!("fmm lift of {f}")))
                        .unwrap_or_else(|e| die(format!("{dir}: {e}")));
                }
                let hj = if hensel && g {
                    if let Some(dir) = &out { std::fs::create_dir_all(dir).unwrap_or_else(|e| die(format!("{dir}: {e}"))); }
                    hensel_json(&s, out.as_deref().map(std::path::Path::new), &format!("{}_r{}_{:016x}", s.fmt, s.rank(), s.fingerprint()))
                } else { "null".into() };
                println!(
                    "{{\"file\":\"{f}\",\"format\":\"{}\",\"rank\":{},\"general_mod4\":{g},\"hensel\":{hj},\"ternary_mod4\":{},\"vars\":{},\"equations\":{},\"dim\":{},\"hard_positions\":{},\"best_violations\":{},\"exhaustive\":{},\"lifted\":{},\"seconds\":{:.3}}}",
                    s.fmt, s.rank(), r.mod4_consistent, r.vars, r.equations, r.dim, r.hard_positions,
                    if r.mod4_consistent { r.best_violations as i64 } else { -1 }, r.exhaustive, r.lifted.is_some(), t0.elapsed().as_secs_f64()
                );
            }
        }
        "liftdecay" => {
            // fmm liftdecay START.scheme.txt WALKS SEED THREADS: independent flip-only CPU walks from
            // an F2 scheme; at flip counts 1,2,4,...,4096 each walk's scheme gets the general mod-4
            // and ternary mod-4 tests. One JSON line per checkpoint (pass counts over walks).
            let f = args.get(2).unwrap_or_else(|| die("liftdecay START WALKS SEED THREADS"));
            let walks: usize = args.get(3).and_then(|x| x.parse().ok()).unwrap_or(64);
            let seed: u64 = args.get(4).and_then(|x| x.parse().ok()).unwrap_or(1);
            let threads: usize = args.get(5).and_then(|x| x.parse().ok()).unwrap_or(4);
            let text = std::fs::read_to_string(f).unwrap_or_else(|e| die(format!("{f}: {e}")));
            let start = Scheme::parse(&text).and_then(|s| s.verify().map(|_| s)).unwrap_or_else(|e| die(e));
            let checkpoints: Vec<u64> = (0..13).map(|i| 1u64 << i).collect();
            let results = Arc::new(Mutex::new(vec![[0u64; 5]; checkpoints.len()])); // walks, gen4, tern4, rank_sum, exact ternary lift
            let next = Arc::new(AtomicUsize::new(0));
            std::thread::scope(|sc| {
                for _ in 0..threads {
                    let (results, next, start, checkpoints) = (results.clone(), next.clone(), start.clone(), checkpoints.clone());
                    sc.spawn(move || {
                        let p = WalkParams { probes: 64, plateau: u64::MAX, slack: 0 };
                        loop {
                            let w = next.fetch_add(1, Ordering::Relaxed);
                            if w >= walks {
                                break;
                            }
                            let mut walker = Walker::new(&start, seed.wrapping_mul(0x9E37_79B9).wrapping_add(w as u64));
                            let mut best = walker.terms.clone();
                            let mut done = 0u64;
                            for (ci, &c) in checkpoints.iter().enumerate() {
                                while walker.stats.flips < c && done < 64 * c {
                                    walker.run(1, &p, &mut best, 0, |_| {});
                                    done += 1;
                                }
                                let s = walker.scheme(start.fmt);
                                let g = fmm::lift::general_mod4(&s);
                                let tl = if g { fmm::lift::ternary_lift(&s, 1 << 16, 1) } else { fmm::lift::LiftReport::default() };
                                let t = tl.mod4_consistent;
                                let mut r = results.lock().unwrap();
                                r[ci][0] += 1;
                                r[ci][1] += g as u64;
                                r[ci][2] += t as u64;
                                r[ci][3] += s.rank() as u64;
                                r[ci][4] += tl.lifted.is_some() as u64;
                            }
                        }
                    });
                }
            });
            for (ci, r) in results.lock().unwrap().iter().enumerate() {
                println!(
                    "{{\"start\":\"{f}\",\"flips\":{},\"walks\":{},\"general_mod4\":{},\"ternary_mod4\":{},\"ternary_lift\":{},\"mean_rank\":{:.2}}}",
                    checkpoints[ci], r[0], r[1], r[2], r[4], r[3] as f64 / r[0].max(1) as f64
                );
            }
        }
        "liftevents" => {
            // fmm liftevents START WALKS SEED THREADS [EVENTS]: CPU walks (probes 16, plateau 1000,
            // slack 2) from an F2 scheme; for every plus transition and every reduction step the
            // scheme before and after the step gets the lift tests. Prints one JSON line per
            // (event kind, rank before, class before, class after) with counts. Classes: 0 no
            // general mod-4 lift, 1 general mod 4 only, 2 ternary mod 4 but no exact lift, 3 exact
            // ternary lift.
            let f = args.get(2).unwrap_or_else(|| die("liftevents START WALKS SEED THREADS [EVENTS]"));
            let walks: usize = args.get(3).and_then(|x| x.parse().ok()).unwrap_or(16);
            let seed: u64 = args.get(4).and_then(|x| x.parse().ok()).unwrap_or(1);
            let threads: usize = args.get(5).and_then(|x| x.parse().ok()).unwrap_or(4);
            let max_events: usize = args.get(6).and_then(|x| x.parse().ok()).unwrap_or(40);
            let text = std::fs::read_to_string(f).unwrap_or_else(|e| die(format!("{f}: {e}")));
            let start = Scheme::parse(&text).and_then(|s| s.verify().map(|_| s)).unwrap_or_else(|e| die(e));
            let class = |s: &Scheme| -> u8 {
                if !fmm::lift::general_mod4(s) {
                    return 0;
                }
                let t = fmm::lift::ternary_lift(s, 1 << 16, 1);
                if t.lifted.is_some() { 3 } else if t.mod4_consistent { 2 } else { 1 }
            };
            let counts = Arc::new(Mutex::new(std::collections::BTreeMap::<(&'static str, usize, u8, u8), u64>::new()));
            let next = Arc::new(AtomicUsize::new(0));
            std::thread::scope(|sc| {
                for _ in 0..threads {
                    let (counts, next, start) = (counts.clone(), next.clone(), start.clone());
                    sc.spawn(move || {
                        let p = WalkParams { probes: 16, plateau: 1000, slack: 2 };
                        loop {
                            let w = next.fetch_add(1, Ordering::Relaxed);
                            if w >= walks {
                                break;
                            }
                            let mut walker = Walker::new(&start, seed.wrapping_mul(0x5851_F42D).wrapping_add(w as u64));
                            let mut best = walker.terms.clone();
                            let (mut nplus, mut nred, mut steps) = (0usize, 0usize, 0u64);
                            while (nplus < max_events || nred < max_events) && steps < 50_000_000 {
                                let before = walker.terms.clone();
                                let (p0, r0) = (walker.stats.plus, walker.stats.reductions);
                                walker.run(1, &p, &mut best, 0, |_| {});
                                steps += 1;
                                let (dp, dr) = (walker.stats.plus - p0, walker.stats.reductions - r0);
                                let kind = match (dp, dr) {
                                    (1, 0) if nplus < max_events => "plus",
                                    (0, d) if d > 0 && nred < max_events => "reduction",
                                    _ => continue,
                                };
                                let a = Scheme { fmt: start.fmt, ring: Ring::F2, terms: before, neg: Vec::new() };
                                let b = walker.scheme(start.fmt);
                                let (ca, cb) = (class(&a), class(&b));
                                if kind == "plus" { nplus += 1 } else { nred += 1 }
                                *counts.lock().unwrap().entry((kind, a.rank(), ca, cb)).or_insert(0) += 1;
                            }
                        }
                    });
                }
            });
            for ((kind, rank, ca, cb), n) in counts.lock().unwrap().iter() {
                println!("{{\"start\":\"{f}\",\"event\":\"{kind}\",\"rank_before\":{rank},\"class_before\":{ca},\"class_after\":{cb},\"count\":{n}}}");
            }
        }
        "naive" => {
            let f = Format::parse(args.get(2).unwrap_or_else(|| die("naive MxNxP [OUT]"))).unwrap_or_else(|e| die(e));
            let s = Scheme::naive(f);
            let text = s.to_text(&format!("naive_{f}"), "standard algorithm");
            match args.get(3) {
                Some(p) => std::fs::write(p, text).unwrap_or_else(|e| die(e.to_string())),
                None => print!("{text}"),
            }
        }
        "walk" | "bench" => {
            let o = parse_opts(&args[2..]);
            let start = match (&o.start, o.format) {
                (Some(s), _) => load_start(s, o.ring),
                (None, Some(f)) => Scheme::naive_in(f, o.ring),
                _ => die("need --start FILE|MxNxP or --format MxNxP"),
            };
            if start.ring != Ring::F2 {
                die("the CPU walker supports F2 only (use `fmm gpu --ring zt`)");
            }
            if let Some(d) = &o.out {
                std::fs::create_dir_all(d).unwrap_or_else(|e| die(e.to_string()));
            }
            let record = cmd == "walk";
            eprintln!(
                "{cmd}: format {} start rank {} threads {} target {} probes {} plateau {} slack {} seed {:#x}",
                start.fmt, start.rank(), o.threads, o.target, o.params.probes, o.params.plateau, o.params.slack, o.seed
            );
            let (best, st, el) = search(&start, &o, record);
            let fps = st.flips as f64 / el;
            println!(
                "{{\"cmd\":\"{cmd}\",\"format\":\"{}\",\"start_rank\":{},\"best_rank\":{},\"threads\":{},\"seconds\":{:.3},\
\"flips\":{},\"flips_per_s\":{:.0},\"flips_per_s_per_thread\":{:.0},\"probe_misses\":{},\"reductions\":{},\"plus\":{},\"resets\":{}}}",
                start.fmt, start.rank(), best, o.threads, el, st.flips, fps, fps / o.threads as f64,
                st.probe_misses, st.reductions, st.plus, st.resets
            );
        }
        #[cfg(feature = "gpu")]
        "gpu" => gpu_main(&args[2..]),
        _ => die("usage: fmm verify|naive|walk|bench|gpu ... (see source header)"),
    }
}

#[cfg(feature = "gpu")]
fn gpu_main(args: &[String]) {
    use fmm::gpu::{GpuParams, GpuSearch};
    let o = parse_opts(args);
    let start = match (&o.start, o.format) {
        (Some(s), _) => load_start(s, o.ring),
        (None, Some(f)) => Scheme::naive_in(f, o.ring),
        _ => die("need --start FILE|MxNxP or --format MxNxP"),
    };
    if let Some(d) = &o.out {
        std::fs::create_dir_all(d).unwrap_or_else(|e| die(e.to_string()));
    }
    let p = GpuParams {
        walks: o.walks,
        wide: 0,
        probes: o.params.probes,
        slack: o.params.slack as u32,
        target: o.target as u32,
        plus_denom: o.plus_denom,
        flags: o.flags,
        ring: 0,
        plateau: o.params.plateau,
        seed: o.seed,
    };
    let mut g = GpuSearch::new(&start, p).unwrap_or_else(|e| die(format!("gpu init: {e}")));
    eprintln!(
        "gpu: ring {} format {} start rank {} walks {} slots {} probes {} plateau {} plus-denom {} slack {} flags {} target {} seed {:#x}",
        start.ring.name(), start.fmt, start.rank(), o.walks, g.slots, p.probes, p.plateau, p.plus_denom, p.slack, p.flags, p.target, p.seed
    );
    let harvester = (o.harvest > 0).then(|| {
        if start.ring == Ring::ZT {
            die("--harvest needs an F2 or F3 search");
        }
        let dir = o.out.clone().unwrap_or_else(|| die("--harvest needs --out DIR"));
        Harvester::new(dir, o.lift_threads, o.lift_budget, o.hensel_rank)
    });
    let mut seen = std::collections::HashSet::new();
    let mut stopped = false;
    let t0 = Instant::now();
    let mut best = start.rank();
    let mut kernel_ms = 0f64;
    let mut last: fmm::gpu::GpuCounters;
    let mut launches = 0u64;
    let mut time_to_target = None;
    let mut pool_rng = fmm::rng::Rng::new(o.seed ^ 0x9001);
    let mut pool_copies = 0u64;
    loop {
        let r = g.step(o.launch_steps).unwrap_or_else(|e| die(format!("gpu step: {e}")));
        launches += 1;
        if o.pool_delta > 0 && launches % o.pool_every == 0 {
            let br = g.best_ranks().unwrap_or_else(|e| die(e));
            let n = br.len();
            let k = o.islands.min(n).max(1);
            let mut pairs: Vec<(i32, i32)> = Vec::new();
            for isl in 0..k {
                let lo = isl * n / k;
                let hi = (isl + 1) * n / k;
                let lmin = *br[lo..hi].iter().min().unwrap();
                let elites: Vec<i32> = (lo..hi).filter(|&w| br[w] == lmin).map(|w| w as i32).collect();
                for w in lo..hi {
                    if br[w] as usize > lmin as usize + o.pool_delta {
                        pairs.push((w as i32, elites[pool_rng.below(elites.len())]));
                    }
                }
            }
            pool_copies += pairs.len() as u64;
            g.copy_walks(&pairs).unwrap_or_else(|e| die(e));
        }
        if let Some(h) = &harvester
            && launches % o.harvest_every == 0
        {
            for sch in g.all_schemes(false).unwrap_or_else(|e| die(e)) {
                let fp = sch.fingerprint();
                if sch.rank() <= o.harvest && !seen.contains(&fp) && h.submit(sch, t0.elapsed().as_secs_f64()) {
                    seen.insert(fp);
                }
            }
        }
        kernel_ms += r.kernel_ms as f64;
        last = r.counters;
        if r.best_rank < best {
            let s = g.best_scheme(r.best_walk).unwrap_or_else(|e| die(e));
            if s.rank() != r.best_rank {
                die(format!("BUG: walk {} reports rank {} but holds {} terms", r.best_walk, r.best_rank, s.rank()));
            }
            if let Err(e) = s.verify() {
                die(format!("BUG: GPU produced an invalid scheme (walk {}): {e}", r.best_walk));
            }
            best = r.best_rank;
            let el = t0.elapsed().as_secs_f64();
            eprintln!("[{el:9.3}s] walk {}: rank {best} (verified)", r.best_walk);
            if let Some(h) = &harvester
                && best <= o.harvest
                && seen.insert(s.fingerprint())
            {
                // Make sure every new best scheme is lift-tested, even between harvest launches.
                h.submit(s.clone(), el);
            }
            if let Some(dir) = &o.out {
                let name = format!("{}_r{best}_{:016x}", s.fmt, s.fingerprint());
                let src = format!("fmm gpu seed={:#x} walk={} t={el:.3}s", o.seed, r.best_walk);
                std::fs::write(dir.join(format!("{name}.scheme.txt")), s.to_text(&name, &src))
                    .unwrap_or_else(|e| die(e.to_string()));
            }
            if best <= o.target {
                time_to_target = Some(el);
                break;
            }
        }
        if t0.elapsed().as_secs_f64() >= o.seconds || (o.max_launches > 0 && launches >= o.max_launches) {
            break;
        }
        if o.out.as_ref().is_some_and(|d| d.join("STOP").exists()) {
            eprintln!("[{:9.3}s] STOP file found, ending the run", t0.elapsed().as_secs_f64());
            stopped = true;
            break;
        }
    }
    let harvest_json = harvester.map_or(String::new(), |h| h.finish(best));
    let el = t0.elapsed().as_secs_f64();
    let c = last;
    let ks = kernel_ms / 1e3;
    let ki = g.kernel_info();
    println!(
        "{{\"cmd\":\"gpu\",\"ring\":\"{}\",\"format\":\"{}\",\"start_rank\":{},\"best_rank\":{},\"target\":{},\"time_to_target_s\":{},\"seconds\":{:.3},\
\"kernel_seconds\":{:.3},\"launches\":{},\"walks\":{},\"slots\":{},\"probes\":{},\"plateau\":{},\"plus_denom\":{},\"slack\":{},\"flags\":{},\"pool_delta\":{},\"pool_every\":{},\"islands\":{},\"pool_copies\":{},\"seed\":{},\
\"flips\":{},\"misses\":{},\"plus\":{},\"resets\":{},\"reductions\":{},\"groups\":{},\"flips_per_s\":{:.0},\"steps_per_s\":{:.0},\"stopped_by_file\":{stopped},\
\"regs\":{},\"blocks_per_sm\":{},\"warps_per_block\":{},\"sms\":{},\"smem_per_block\":{},\"waves\":{:.3}{harvest_json}}}",
        start.ring.name(), start.fmt, start.rank(), best, o.target,
        time_to_target.map_or("null".to_string(), |t| format!("{t:.3}")),
        el, ks, launches, o.walks, g.slots, p.probes, p.plateau, p.plus_denom, p.slack, p.flags, o.pool_delta, o.pool_every, o.islands, pool_copies, o.seed,
        c.flips, c.misses, c.plus, c.resets, c.reductions, c.groups,
        c.flips as f64 / ks, (c.flips + c.misses) as f64 / ks,
        ki[0], ki[1], ki[2], ki[3], ki[4],
        o.walks as f64 / (ki[1] * ki[2] * ki[3]).max(1) as f64
    );
}
