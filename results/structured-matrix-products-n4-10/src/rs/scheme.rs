//! Matrix multiplication formats and F2 schemes.
//!
//! Convention (identical to the ALENEX 2027 artifact of Medley et al., generalised to
//! rectangular formats): for `<m,n,p>` (A is m x n, B is n x p, C = AB is m x p) a scheme is a
//! list of rank-one terms `(a, b, c)` of bitmasks, with bit `i*n+j` of `a` the coefficient of
//! `A[i,j]`, bit `j*p+k` of `b` that of `B[j,k]`, and bit `i*p+k` of `c` that of `C[i,k]`.
//! The scheme is valid over F2 iff `sum_t a_t (x) b_t (x) c_t` equals the tensor with ones at
//! `(i*n+j, j*p+k, i*p+k)` for all i, j, k. (No transposition of C.)
//!
//! Ring `ZT` (coefficients in {-1,0,1}, schemes valid over Z): each factor is packed into one
//! u64 as `pos | neg << 32` (bit i of pos / neg: coefficient +1 / -1 at entry i), so every matrix
//! must have at most 32 entries. Validity is the exact integer Brent check. Text form: each factor
//! is a string over {+,-,0} of the matrix length (row-major), with a `field=ZT` header line.

use std::fmt;

/// Sign table of Cayley-Dickson octonion multiplication:
/// `e_i * e_j = OCTO_SIGN[i][j] * e_{i ^ j}` for `0 <= i, j < 8`
/// (matches Jain, arXiv:2608.16649, `OctoRank/Oct18Table.lean`).
pub const OCTO_SIGN: [[i32; 8]; 8] = [
    [1,  1,  1,  1,  1,  1,  1,  1],
    [1, -1,  1, -1,  1, -1, -1,  1],
    [1, -1, -1,  1,  1,  1, -1, -1],
    [1,  1, -1, -1,  1, -1,  1, -1],
    [1, -1, -1, -1, -1,  1,  1,  1],
    [1,  1, -1,  1, -1, -1, -1,  1],
    [1,  1,  1, -1, -1,  1, -1, -1],
    [1, -1,  1,  1, -1, -1,  1, -1],
];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Format {
    MatMul { m: usize, n: usize, p: usize },
    /// Cayley-Dickson octonion multiplication tensor `T_O` in `R^8 x R^8 x R^8`.
    Octonion,
    /// Upper-triangular `n x n` matrix product `U * V -> W` (`2 <= n <= 10`, dims `n(n+1)/2`).
    UpperTri(usize),
    /// Structured `n x n` product (`ug6`, `ul6`, `us6`, ...) or `X X^T` (`gt6`, `ut6`, ...), see `StructOp`.
    Struct(StructOp, usize),
}

/// Matrix structure codes of the ISSAC 2026 structured catalog (`khoruzhii/flip-cpd`, `generators.md`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    /// General matrix.
    G,
    /// Upper triangular (with diagonal).
    U,
    /// Lower triangular (with diagonal).
    L,
    /// Symmetric.
    S,
    /// Skew-symmetric (zero diagonal).
    K,
    /// Skew off the diagonal, independent diagonal.
    W,
}

impl Kind {
    fn from_char(c: char) -> Option<Kind> {
        Some(match c.to_ascii_lowercase() {
            'g' => Kind::G,
            'u' => Kind::U,
            'l' => Kind::L,
            's' => Kind::S,
            'k' => Kind::K,
            'w' => Kind::W,
            _ => return None,
        })
    }
    fn to_char(self) -> char {
        match self {
            Kind::G => 'g',
            Kind::U => 'u',
            Kind::L => 'l',
            Kind::S => 's',
            Kind::K => 'k',
            Kind::W => 'w',
        }
    }
    /// Number of parameters of an `n x n` matrix of this structure.
    pub fn params(self, n: usize) -> usize {
        match self {
            Kind::G => n * n,
            Kind::K => n * (n - 1) / 2,
            _ => n * (n + 1) / 2,
        }
    }
    /// Parameter index and sign of matrix entry `(r, c)` (`None` when the entry is structurally zero).
    fn pol(self, n: usize, r: usize, c: usize) -> Option<(usize, i32)> {
        let (lo, hi) = (r.min(c), r.max(c));
        match self {
            Kind::G => Some((r * n + c, 1)),
            Kind::U => (c >= r).then(|| (ut_idx(n, r, c), 1)),
            Kind::L => (c <= r).then(|| (ut_idx(n, lo, hi), 1)),
            Kind::S => Some((ut_idx(n, lo, hi), 1)),
            Kind::K => (r != c).then(|| (lo * (2 * n - lo - 1) / 2 + (hi - lo - 1), if r < c { 1 } else { -1 })),
            Kind::W => Some((ut_idx(n, lo, hi), if r <= c { 1 } else { -1 })),
        }
    }
}

/// Product operation: `Mul(a, b)` is `C = A B` with a general `n x n` result, `T(x)` is the packed
/// symmetric `C = X X^T` (upper triangle, `n(n+1)/2` outputs).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum StructOp {
    Mul(Kind, Kind),
    T(Kind),
}

impl StructOp {
    fn name(self) -> String {
        match self {
            StructOp::Mul(a, b) => format!("{}{}", a.to_char(), b.to_char()),
            StructOp::T(x) => format!("{}t", x.to_char()),
        }
    }

    pub fn dims(self, n: usize) -> [usize; 3] {
        match self {
            StructOp::Mul(a, b) => [a.params(n), b.params(n), n * n],
            StructOp::T(x) => [x.params(n), x.params(n), n * (n + 1) / 2],
        }
    }

    /// All nonzero tensor entries `(alpha, beta, gamma, sign)`; every entry occurs exactly once.
    pub fn entries(self, n: usize) -> Vec<(usize, usize, usize, i32)> {
        let mut v = Vec::new();
        match self {
            StructOp::Mul(ka, kb) => {
                for i in 0..n {
                    for j in 0..n {
                        let Some((a, sa)) = ka.pol(n, i, j) else { continue };
                        for k in 0..n {
                            if let Some((b, sb)) = kb.pol(n, j, k) {
                                v.push((a, b, i * n + k, sa * sb));
                            }
                        }
                    }
                }
            }
            StructOp::T(kx) => {
                for i in 0..n {
                    for k in i..n {
                        for j in 0..n {
                            if let (Some((a, sa)), Some((b, sb))) = (kx.pol(n, i, j), kx.pol(n, k, j)) {
                                v.push((a, b, ut_idx(n, i, k), sa * sb));
                            }
                        }
                    }
                }
            }
        }
        v
    }

    fn entry(self, n: usize, a: usize, b: usize, c: usize) -> i32 {
        let mut tot = 0;
        match self {
            StructOp::Mul(ka, kb) => {
                let (i, k) = (c / n, c % n);
                for j in 0..n {
                    if let (Some((x, sx)), Some((y, sy))) = (ka.pol(n, i, j), kb.pol(n, j, k)) {
                        if x == a && y == b {
                            tot += sx * sy;
                        }
                    }
                }
            }
            StructOp::T(kx) => {
                let (i, k) = ut_pair(n, c);
                for j in 0..n {
                    if let (Some((x, sx)), Some((y, sy))) = (kx.pol(n, i, j), kx.pol(n, k, j)) {
                        if x == a && y == b {
                            tot += sx * sy;
                        }
                    }
                }
            }
        }
        tot
    }
}

/// Row-major index of `(i, j)` (`0 <= i <= j < n`) in the upper triangle of an `n x n` matrix.
#[inline]
pub fn ut_idx(n: usize, i: usize, j: usize) -> usize {
    debug_assert!(i <= j && j < n);
    i * n - i * (i.saturating_sub(1)) / 2 + (j - i)
}

/// Inverse of `ut_idx`: returns `(i, j)` with `0 <= i <= j < n`.
#[inline]
pub fn ut_pair(n: usize, mut idx: usize) -> (usize, usize) {
    for i in 0..n {
        let len = n - i;
        if idx < len {
            return (i, i + idx);
        }
        idx -= len;
    }
    unreachable!("upper-triangular index out of range")
}

impl Format {
    pub fn new(m: usize, n: usize, p: usize) -> Result<Self, String> {
        let f = Format::MatMul { m, n, p };
        if m == 0 || n == 0 || p == 0 {
            return Err(format!("format {f} has a zero dimension"));
        }
        if f.dims().iter().any(|&d| d > 64) {
            return Err(format!("format {f}: each matrix must have at most 64 entries (u64 masks)"));
        }
        Ok(f)
    }

    /// Parses `MxNxP` (also accepts `M,N,P` and `<M,N,P>`), `oct`/`octonion`, or `uuN` (`2 <= N <= 10`).
    pub fn parse(s: &str) -> Result<Self, String> {
        let t = s.trim().trim_start_matches('<').trim_end_matches('>');
        if t.eq_ignore_ascii_case("oct") || t.eq_ignore_ascii_case("octonion") {
            return Ok(Format::Octonion);
        }
        if let Some(rest) = t.strip_prefix("uu").or_else(|| t.strip_prefix("UU")) {
            let n: usize = rest.parse().map_err(|e| format!("bad format {s:?}: {e}"))?;
            if !(2..=10).contains(&n) {
                return Err(format!("bad format {s:?}: uuN requires 2 <= N <= 10 (<= 55 entries)"));
            }
            return Ok(Format::UpperTri(n));
        }
        if let Some(f) = Self::parse_struct(t) {
            return f;
        }
        let v: Vec<usize> = t
            .split(['x', ','])
            .map(|x| x.trim().parse::<usize>().map_err(|e| format!("bad format {s:?}: {e}")))
            .collect::<Result<_, _>>()?;
        if v.len() != 3 {
            return Err(format!("bad format {s:?}: expected MxNxP, oct or uuN"));
        }
        Format::new(v[0], v[1], v[2])
    }

    /// `<op><n>` with a two-letter op (`ug`, `ul`, `us`, `sg`, `ss`, `gt`, `ut`, ...) and `2 <= n <= 8`.
    /// Returns `None` when the text is not of this form (`uu`/`gg` map to `UpperTri`/`MatMul`).
    fn parse_struct(t: &str) -> Option<Result<Self, String>> {
        let mut ch = t.chars();
        let (c0, c1) = (ch.next()?, ch.next()?);
        let rest = ch.as_str();
        let n: usize = rest.parse().ok()?;
        let k0 = Kind::from_char(c0)?;
        let op = if c1.eq_ignore_ascii_case(&'t') {
            StructOp::T(k0)
        } else {
            StructOp::Mul(k0, Kind::from_char(c1)?)
        };
        if !(2..=10).contains(&n) {
            return Some(Err(format!("bad format {t:?}: structured formats require 2 <= n <= 10")));
        }
        match op {
            StructOp::Mul(Kind::U, Kind::U) => return Some(Ok(Format::UpperTri(n))),
            StructOp::Mul(Kind::G, Kind::G) => return Some(Format::new(n, n, n)),
            _ => {}
        }
        if op.dims(n).iter().any(|&d| d > 64) {
            return Some(Err(format!("bad format {t:?}: a mode has more than 64 entries (u64 masks)")));
        }
        Some(Ok(Format::Struct(op, n)))
    }

    /// Number of entries in each of the three modes.
    pub fn dims(&self) -> [usize; 3] {
        match *self {
            Format::MatMul { m, n, p } => [m * n, n * p, m * p],
            Format::Octonion => [8, 8, 8],
            Format::UpperTri(n) => {
                let d = n * (n + 1) / 2;
                [d, d, d]
            }
            Format::Struct(op, n) => op.dims(n),
        }
    }

    pub fn masks(&self) -> [u64; 3] {
        self.dims().map(|d| if d == 64 { u64::MAX } else { (1u64 << d) - 1 })
    }

    pub fn naive_rank(&self) -> usize {
        match *self {
            Format::MatMul { m, n, p } => m * n * p,
            Format::Octonion => 64,
            Format::UpperTri(n) => n * (n + 1) * (n + 2) / 6,
            Format::Struct(op, n) => op.entries(n).len(),
        }
    }

    /// Exact integer target tensor entry at `(a, b, c)`.
    pub fn target_entry(&self, a: usize, b: usize, c: usize) -> i32 {
        match *self {
            Format::MatMul { n, p, .. } => {
                let (i, j) = (a / n, a % n);
                let (j2, k) = (b / p, b % p);
                let (i2, k2) = (c / p, c % p);
                (i == i2 && j == j2 && k == k2) as i32
            }
            Format::Octonion => {
                if (a ^ b) == c { OCTO_SIGN[a][b] } else { 0 }
            }
            Format::UpperTri(n) => {
                let (i, j) = ut_pair(n, a);
                let (j2, k) = ut_pair(n, b);
                let (i2, k2) = ut_pair(n, c);
                (i == i2 && j == j2 && k == k2) as i32
            }
            Format::Struct(op, n) => op.entry(n, a, b, c),
        }
    }
}

impl fmt::Display for Format {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Format::MatMul { m, n, p } => write!(f, "{m}x{n}x{p}"),
            Format::Octonion => write!(f, "oct"),
            Format::UpperTri(n) => write!(f, "uu{n}"),
            Format::Struct(op, n) => write!(f, "{}{n}", op.name()),
        }
    }
}

pub type Term = [u64; 3];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum Ring {
    /// Coefficients mod 2 (one bit per entry).
    #[default]
    F2,
    /// Coefficients in {-1,0,1}, validity over Z (packed `pos | neg << 32`).
    ZT,
    /// Coefficients mod 3 (`{-1,0,1} mod 3`, packed `pos | neg << 32`).
    F3,
}

impl Ring {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_uppercase().as_str() {
            "F2" | "GF2" | "Z2" => Ok(Ring::F2),
            "ZT" | "Z_T" | "TERNARY" => Ok(Ring::ZT),
            "F3" | "GF3" | "Z3" => Ok(Ring::F3),
            _ => Err(format!("unknown ring {s:?} (F2, ZT or F3)")),
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Ring::F2 => "F2",
            Ring::ZT => "ZT",
            Ring::F3 => "F3",
        }
    }
    pub fn is_signed(self) -> bool {
        matches!(self, Ring::ZT | Ring::F3)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Scheme {
    pub fmt: Format,
    pub ring: Ring,
    /// For `Ring::F2`: entry bitmasks. For `Ring::ZT` / `Ring::F3`: `+1` entry bitmasks.
    pub terms: Vec<Term>,
    /// Empty for `Ring::F2`. For `Ring::ZT` / `Ring::F3`: `-1` entry bitmasks (same length as `terms`).
    pub neg: Vec<Term>,
}

/// Signed ternary factor helpers (up to 64 entries per mode: separate `pos` and `neg` u64 masks).
pub mod zt {
    /// Coefficient at entry i (-1, 0 or 1).
    #[inline]
    pub fn coef(p: u64, n: u64, i: usize) -> i32 {
        ((p >> i) & 1) as i32 - ((n >> i) & 1) as i32
    }
    pub fn to_string(p: u64, n: u64, len: usize) -> String {
        (0..len).map(|i| match coef(p, n, i) { 1 => '+', -1 => '-', _ => '0' }).collect()
    }
    pub fn from_str(s: &str) -> Option<(u64, u64)> {
        let (mut p, mut n) = (0u64, 0u64);
        for (i, ch) in s.chars().enumerate() {
            if i >= 64 {
                return None;
            }
            match ch {
                '+' => p |= 1u64 << i,
                '-' => n |= 1u64 << i,
                '0' => {}
                _ => return None,
            }
        }
        Some((p, n))
    }
}

fn bits(mut x: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if x == 0 {
            None
        } else {
            let b = x.trailing_zeros() as usize;
            x &= x - 1;
            Some(b)
        }
    })
}

impl Scheme {
    /// The standard algorithm over F2.
    pub fn naive(fmt: Format) -> Self {
        Self::naive_in(fmt, Ring::F2)
    }

    /// The standard algorithm: one term per nonzero tensor entry.
    pub fn naive_in(fmt: Format, ring: Ring) -> Self {
        let mut terms = Vec::with_capacity(fmt.naive_rank());
        let mut neg = if ring.is_signed() { Vec::with_capacity(fmt.naive_rank()) } else { Vec::new() };
        match fmt {
            Format::MatMul { m, n, p } => {
                for i in 0..m {
                    for j in 0..n {
                        for k in 0..p {
                            terms.push([1u64 << (i * n + j), 1u64 << (j * p + k), 1u64 << (i * p + k)]);
                            if ring.is_signed() {
                                neg.push([0, 0, 0]);
                            }
                        }
                    }
                }
            }
            Format::Octonion => {
                for i in 0..8 {
                    for j in 0..8 {
                        let k = i ^ j;
                        if ring.is_signed() {
                            if OCTO_SIGN[i][j] > 0 {
                                terms.push([1u64 << i, 1u64 << j, 1u64 << k]);
                                neg.push([0, 0, 0]);
                            } else {
                                terms.push([1u64 << i, 1u64 << j, 0]);
                                neg.push([0, 0, 1u64 << k]);
                            }
                        } else {
                            terms.push([1u64 << i, 1u64 << j, 1u64 << k]);
                        }
                    }
                }
            }
            Format::UpperTri(n) => {
                for i in 0..n {
                    for j in i..n {
                        for k in j..n {
                            terms.push([1u64 << ut_idx(n, i, j), 1u64 << ut_idx(n, j, k), 1u64 << ut_idx(n, i, k)]);
                            if ring.is_signed() {
                                neg.push([0, 0, 0]);
                            }
                        }
                    }
                }
            }
            Format::Struct(op, n) => {
                for (a, b, c, sg) in op.entries(n) {
                    if ring.is_signed() {
                        if sg > 0 {
                            terms.push([1u64 << a, 1u64 << b, 1u64 << c]);
                            neg.push([0, 0, 0]);
                        } else {
                            terms.push([1u64 << a, 1u64 << b, 0]);
                            neg.push([0, 0, 1u64 << c]);
                        }
                    } else {
                        terms.push([1u64 << a, 1u64 << b, 1u64 << c]);
                    }
                }
            }
        }
        Scheme { fmt, ring, terms, neg }
    }

    pub fn rank(&self) -> usize {
        self.terms.len()
    }

    /// Number of tensor entries (over F2) where the scheme differs from the target tensor.
    /// Zero means the Brent equations hold mod 2.
    pub fn residual(&self) -> usize {
        let [da, db, _] = self.fmt.dims();
        // t[a * db + b] = mask over C-indices
        let mut t = vec![0u64; da * db];
        for &[a, b, c] in &self.terms {
            for ia in bits(a) {
                for ib in bits(b) {
                    t[ia * db + ib] ^= c;
                }
            }
        }
        match self.fmt {
            Format::MatMul { m, n, p } => {
                for i in 0..m {
                    for j in 0..n {
                        for k in 0..p {
                            t[(i * n + j) * db + j * p + k] ^= 1u64 << (i * p + k);
                        }
                    }
                }
            }
            Format::Octonion => {
                for i in 0..8 {
                    for j in 0..8 {
                        t[i * db + j] ^= 1u64 << (i ^ j);
                    }
                }
            }
            Format::UpperTri(n) => {
                for i in 0..n {
                    for j in i..n {
                        for k in j..n {
                            t[ut_idx(n, i, j) * db + ut_idx(n, j, k)] ^= 1u64 << ut_idx(n, i, k);
                        }
                    }
                }
            }
            Format::Struct(op, n) => {
                for (ia, ib, ic, _) in op.entries(n) {
                    t[ia * db + ib] ^= 1u64 << ic;
                }
            }
        }
        t.iter().map(|x| x.count_ones() as usize).sum()
    }

    /// Number of tensor entries where a signed (ZT or F3) scheme differs from the target tensor
    /// over Z (`mod3 = false`) or mod 3 (`mod3 = true`).
    pub fn residual_signed(&self, mod3: bool) -> usize {
        let [da, db, dc] = self.fmt.dims();
        let mut t = vec![0i32; da * db * dc];
        for (&[pa, pb, pc], &[na, nb, nc]) in self.terms.iter().zip(&self.neg) {
            for ia in bits(pa | na) {
                let ca = zt::coef(pa, na, ia);
                for ib in bits(pb | nb) {
                    let cab = ca * zt::coef(pb, nb, ib);
                    let row = (ia * db + ib) * dc;
                    for ic in bits(pc | nc) {
                        t[row + ic] += cab * zt::coef(pc, nc, ic);
                    }
                }
            }
        }
        match self.fmt {
            Format::MatMul { m, n, p } => {
                for i in 0..m {
                    for j in 0..n {
                        for k in 0..p {
                            t[((i * n + j) * db + j * p + k) * dc + i * p + k] -= 1;
                        }
                    }
                }
            }
            Format::Octonion => {
                for i in 0..8 {
                    for j in 0..8 {
                        t[(i * db + j) * dc + (i ^ j)] -= OCTO_SIGN[i][j];
                    }
                }
            }
            Format::UpperTri(n) => {
                for i in 0..n {
                    for j in i..n {
                        for k in j..n {
                            t[(ut_idx(n, i, j) * db + ut_idx(n, j, k)) * dc + ut_idx(n, i, k)] -= 1;
                        }
                    }
                }
            }
            Format::Struct(op, n) => {
                for (ia, ib, ic, sg) in op.entries(n) {
                    t[(ia * db + ib) * dc + ic] -= sg;
                }
            }
        }
        if mod3 {
            t.iter().filter(|&&x| x.rem_euclid(3) != 0).count()
        } else {
            t.iter().filter(|&&x| x != 0).count()
        }
    }

    /// Number of tensor entries where the ZT scheme differs from the target tensor over Z.
    pub fn residual_z(&self) -> usize {
        self.residual_signed(false)
    }

    /// Full structural and Brent-equation check (over F2, mod 3 for F3, or exact Z for ZT).
    pub fn verify(&self) -> Result<(), String> {
        if self.ring.is_signed() {
            if self.neg.len() != self.terms.len() {
                return Err(format!("signed scheme neg length {} != terms length {}", self.neg.len(), self.terms.len()));
            }
            let masks = self.fmt.masks();
            for (t, (pos, neg)) in self.terms.iter().zip(&self.neg).enumerate() {
                for d in 0..3 {
                    let (p, n) = (pos[d], neg[d]);
                    if p | n == 0 {
                        return Err(format!("term {t} has a zero factor"));
                    }
                    if p & n != 0 || (p | n) & !masks[d] != 0 {
                        return Err(format!("term {t} mode {d}: malformed signed factor"));
                    }
                }
            }
            let r = self.residual_signed(self.ring == Ring::F3);
            if r != 0 {
                let dom = if self.ring == Ring::F3 { "mod 3" } else { "over Z" };
                return Err(format!("Brent equations fail {dom} at {r} tensor entries"));
            }
            return Ok(());
        }
        let masks = self.fmt.masks();
        for (t, term) in self.terms.iter().enumerate() {
            for d in 0..3 {
                if term[d] == 0 {
                    return Err(format!("term {t} has a zero factor"));
                }
                if term[d] & !masks[d] != 0 {
                    return Err(format!("term {t} has bits outside the {} format", self.fmt));
                }
            }
        }
        let r = self.residual();
        if r != 0 {
            return Err(format!("Brent equations fail mod 2 at {r} tensor entries"));
        }
        Ok(())
    }

    /// Parses the artifact text format (F2: hex masks) or the ZT form (strings over {+,-,0}).
    /// Comment lines are ignored except `shape=` and `field=`.
    pub fn parse(text: &str) -> Result<Self, String> {
        let mut fmt = None;
        let mut ring = Ring::F2;
        let mut terms = Vec::new();
        let mut neg = Vec::new();
        for (ln, line) in text.lines().enumerate() {
            let l = line.trim().trim_start_matches('#').trim();
            if let Some(s) = l.strip_prefix("shape=") {
                fmt = Some(Format::parse(s)?);
                continue;
            }
            if let Some(s) = l.strip_prefix("field=") {
                ring = Ring::parse(s.trim())?;
                continue;
            }
            if line.trim_start().starts_with('#') || l.is_empty() {
                continue;
            }
            let Some((_, rest)) = l.split_once(':') else {
                return Err(format!("line {}: expected `idx: hexA hexB hexC`", ln + 1));
            };
            let parts: Vec<&str> = rest.split_whitespace().collect();
            if parts.len() != 3 {
                return Err(format!("line {}: expected three factors", ln + 1));
            }
            match ring {
                Ring::F2 => {
                    let mut t = [0u64; 3];
                    for (d, h) in parts.iter().enumerate() {
                        t[d] = u64::from_str_radix(h, 16).map_err(|e| format!("line {}: {e}", ln + 1))?;
                    }
                    terms.push(t);
                }
                Ring::ZT | Ring::F3 => {
                    let (mut tp, mut tn) = ([0u64; 3], [0u64; 3]);
                    for (d, h) in parts.iter().enumerate() {
                        let (p, n) = zt::from_str(h).ok_or(format!("line {}: bad signed factor {h:?}", ln + 1))?;
                        tp[d] = p;
                        tn[d] = n;
                    }
                    terms.push(tp);
                    neg.push(tn);
                }
            }
        }
        let fmt = fmt.ok_or("no shape= line")?;
        Ok(Scheme { fmt, ring, terms, neg })
    }

    pub fn to_text(&self, name: &str, source: &str) -> String {
        let mut s = format!(
            "# name={name}\n# rank={}\n# field={}\n# source={source}\nshape={}\n",
            self.rank(),
            self.ring.name(),
            self.fmt
        );
        let dims = self.fmt.dims();
        match self.ring {
            Ring::F2 => {
                for (i, [a, b, c]) in self.terms.iter().enumerate() {
                    s.push_str(&format!("{i}: {a:x} {b:x} {c:x}\n"));
                }
            }
            Ring::ZT | Ring::F3 => {
                for (i, ([pa, pb, pc], [na, nb, nc])) in self.terms.iter().zip(&self.neg).enumerate() {
                    s.push_str(&format!(
                        "{i}: {} {} {}\n",
                        zt::to_string(*pa, *na, dims[0]),
                        zt::to_string(*pb, *nb, dims[1]),
                        zt::to_string(*pc, *nc, dims[2])
                    ));
                }
            }
        }
        s
    }

    /// Order-independent 64-bit fingerprint (for file names / deduplication of identical term sets).
    pub fn fingerprint(&self) -> u64 {
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        if self.ring.is_signed() {
            let mut pairs: Vec<(Term, Term)> = self.terms.iter().copied().zip(self.neg.iter().copied()).collect();
            pairs.sort_unstable();
            for (p, n) in pairs {
                for v in p.into_iter().chain(n) {
                    h = (h ^ v).wrapping_mul(0x0000_0100_0000_01B3).rotate_left(17);
                }
            }
        } else {
            let mut terms = self.terms.clone();
            terms.sort_unstable();
            for t in terms.iter().flatten() {
                h = (h ^ t).wrapping_mul(0x0000_0100_0000_01B3).rotate_left(17);
            }
        }
        h
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn naive_is_valid() {
        for (m, n, p) in [(2, 2, 2), (3, 4, 5), (4, 4, 4), (8, 8, 8), (2, 8, 4)] {
            let s = Scheme::naive(Format::new(m, n, p).unwrap());
            assert_eq!(s.rank(), m * n * p);
            s.verify().unwrap();
        }
    }

    #[test]
    fn strassen_is_valid() {
        // A = [a0 a1; a2 a3], B = [b0 b1; b2 b3], C = [c0 c1; c2 c3] (row-major bits)
        let t = |a: &[usize], b: &[usize], c: &[usize]| {
            let m = |v: &[usize]| v.iter().fold(0u64, |acc, &i| acc | 1 << i);
            [m(a), m(b), m(c)]
        };
        let s = Scheme {
            fmt: Format::new(2, 2, 2).unwrap(),
            ring: Ring::F2,
            terms: vec![
                t(&[0, 3], &[0, 3], &[0, 3]),
                t(&[2, 3], &[0], &[2, 3]),
                t(&[0], &[1, 3], &[1, 3]),
                t(&[3], &[2, 0], &[0, 2]),
                t(&[0, 1], &[3], &[0, 1]),
                t(&[2, 0], &[0, 1], &[3]),
                t(&[1, 3], &[2, 3], &[0]),
            ],
            neg: Vec::new(),
        };
        s.verify().unwrap();
        let mut bad = s.clone();
        bad.terms.pop();
        assert!(bad.verify().is_err());
    }

    /// Strassen with its true signs is valid over Z; flipping one sign breaks it over Z but not mod 2.
    #[test]
    fn strassen_over_z() {
        let m = |v: &[usize]| v.iter().fold(0u64, |a, &i| a | 1u64 << i);
        let z = |p: &[usize], n: &[usize]| (m(p), m(n));
        // M1=(A11+A22)(B11+B22) M2=(A21+A22)B11 M3=A11(B12-B22) M4=A22(B21-B11)
        // M5=(A11+A12)B22 M6=(A21-A11)(B11+B12) M7=(A12-A22)(B21+B22)
        // C11=M1+M4-M5+M7 C12=M3+M5 C21=M2+M4 C22=M1-M2+M3+M6
        let pairs = vec![
            [z(&[0, 3], &[]), z(&[0, 3], &[]), z(&[0, 3], &[])],
            [z(&[2, 3], &[]), z(&[0], &[]), z(&[2], &[3])],
            [z(&[0], &[]), z(&[1], &[3]), z(&[1, 3], &[])],
            [z(&[3], &[]), z(&[2], &[0]), z(&[0, 2], &[])],
            [z(&[0, 1], &[]), z(&[3], &[]), z(&[1], &[0])],
            [z(&[2], &[0]), z(&[0, 1], &[]), z(&[3], &[])],
            [z(&[1], &[3]), z(&[2, 3], &[]), z(&[0], &[])],
        ];
        let terms: Vec<Term> = pairs.iter().map(|t| [t[0].0, t[1].0, t[2].0]).collect();
        let neg: Vec<Term> = pairs.iter().map(|t| [t[0].1, t[1].1, t[2].1]).collect();
        let fmt = Format::new(2, 2, 2).unwrap();
        let s = Scheme { fmt, ring: Ring::ZT, terms, neg };
        s.verify().unwrap();
        let back = Scheme::parse(&s.to_text("strassen", "test")).unwrap();
        assert_eq!(back, s);
        let mut bad = s.clone();
        bad.terms[6][2] = 0;
        bad.neg[6][2] = 1;
        assert!(bad.verify().is_err());
        // mod 2 the sign is invisible: the F2 image (pos | neg) still verifies
        let f2: Vec<Term> = bad.terms.iter().zip(&bad.neg).map(|(p, n)| [p[0] | n[0], p[1] | n[1], p[2] | n[2]]).collect();
        Scheme { fmt, ring: Ring::F2, terms: f2, neg: Vec::new() }.verify().unwrap();
        Scheme::naive_in(Format::new(3, 4, 5).unwrap(), Ring::ZT).verify().unwrap();
    }

    #[test]
    fn text_roundtrip() {
        let s = Scheme::naive(Format::new(3, 4, 5).unwrap());
        let back = Scheme::parse(&s.to_text("t", "test")).unwrap();
        assert_eq!(s, back);
    }

    #[test]
    fn octonion_table_and_scheme() {
        let mul = |x: &[i64; 8], y: &[i64; 8]| -> [i64; 8] {
            let mut z = [0i64; 8];
            for i in 0..8 {
                for j in 0..8 {
                    z[i ^ j] += OCTO_SIGN[i][j] as i64 * x[i] * y[j];
                }
            }
            z
        };
        let norm = |x: &[i64; 8]| -> i64 { x.iter().map(|v| v * v).sum() };
        // Two-sided unit e0
        for i in 0..8 {
            assert_eq!(OCTO_SIGN[0][i], 1);
            assert_eq!(OCTO_SIGN[i][0], 1);
        }
        // Exact norm multiplicativity N(xy) = N(x)N(y) and non-commutativity (same witnesses as Oct18Table.lean)
        let x0 = [2, 3, 5, 7, -11, 13, -17, 19];
        let y0 = [-23, 29, 31, -37, 41, -43, 47, 53];
        let xy = mul(&x0, &y0);
        let yx = mul(&y0, &x0);
        assert_eq!(norm(&xy), norm(&x0) * norm(&y0));
        assert_eq!(norm(&yx), norm(&y0) * norm(&x0));
        assert_ne!(xy, yx);

        assert_eq!(Format::parse("oct").unwrap(), Format::Octonion);
        let s = Scheme::naive_in(Format::Octonion, Ring::ZT);
        assert_eq!(s.rank(), 64);
        s.verify().unwrap();
        let back = Scheme::parse(&s.to_text("oct_naive", "test")).unwrap();
        assert_eq!(back, s);
        let mut bad = s.clone();
        std::mem::swap(&mut bad.terms[9][2], &mut bad.neg[9][2]);
        assert!(bad.verify().is_err());
    }

    #[test]
    fn upper_tri_schemes() {
        for (n, dim, rk) in [(4, 10, 20), (5, 15, 35), (6, 21, 56)] {
            let f = Format::parse(&format!("uu{n}")).unwrap();
            assert_eq!(f.dims(), [dim, dim, dim]);
            assert_eq!(f.naive_rank(), rk);
            for ring in [Ring::F2, Ring::ZT, Ring::F3] {
                let s = Scheme::naive_in(f, ring);
                assert_eq!(s.rank(), rk);
                s.verify().unwrap();
                assert_eq!(Scheme::parse(&s.to_text("uu", "test")).unwrap(), s);
            }
            for idx in 0..dim {
                let (i, j) = ut_pair(n, idx);
                assert_eq!(ut_idx(n, i, j), idx);
            }
        }
    }

    #[test]
    fn structured_formats() {
        // uu / gg are routed to the dedicated formats; the rest use Format::Struct.
        assert_eq!(Format::parse("uu5").unwrap(), Format::UpperTri(5));
        assert_eq!(Format::parse("gg3").unwrap(), Format::new(3, 3, 3).unwrap());
        // (name, n, dims, naive rank)
        let cases: &[(&str, usize, [usize; 3], usize)] = &[
            ("ug3", 3, [6, 9, 9], 18),
            ("ul4", 4, [10, 10, 16], 30),
            ("gt3", 3, [9, 9, 6], 18),
            ("ut4", 4, [10, 10, 10], 20),
            ("st4", 4, [10, 10, 10], 40),
            ("kt4", 4, [6, 6, 10], 24),
            ("wt4", 4, [10, 10, 10], 40),
            ("ss3", 3, [6, 6, 9], 27),
            ("kk3", 3, [3, 3, 9], 12),
            ("gt6", 6, [36, 36, 21], 126),
        ];
        for &(name, n, dims, rank) in cases {
            let f = Format::parse(name).unwrap();
            assert_eq!(f.dims(), dims, "{name}");
            assert_eq!(f.naive_rank(), rank, "{name}");
            assert_eq!(f.to_string(), format!("{name}"));
            assert_eq!(Format::parse(&f.to_string()).unwrap(), f);
            for &ring in &[Ring::F2, Ring::ZT, Ring::F3] {
                let s = Scheme::naive_in(f, ring);
                assert_eq!(s.rank(), rank, "{name}");
                s.verify().unwrap_or_else(|e| panic!("{name} {ring:?}: {e}"));
                assert_eq!(Scheme::parse(&s.to_text(name, "test")).unwrap(), s);
            }
            // target_entry agrees with the entry list and is zero elsewhere
            if let Format::Struct(op, _) = f {
                let ents = op.entries(n);
                let mut dense = std::collections::HashMap::new();
                for &(a, b, c, sg) in &ents {
                    assert!(dense.insert((a, b, c), sg).is_none(), "{name}: duplicate entry");
                }
                for a in 0..dims[0] {
                    for b in 0..dims[1] {
                        for c in 0..dims[2] {
                            assert_eq!(f.target_entry(a, b, c), dense.get(&(a, b, c)).copied().unwrap_or(0), "{name} {a} {b} {c}");
                        }
                    }
                }
            }
        }
    }
}
