# Bilinear algorithms for structured matrix products of sizes 4 to 10, with Lean certificates

Release v1.8.0, [doi:10.5281/zenodo.24760753](https://doi.org/10.5281/zenodo.24760753) (replaces v1.6.0, [doi:10.5281/zenodo.24688884](https://doi.org/10.5281/zenodo.24688884)).
Paper: [`paper.pdf`](paper.pdf) ([TeX](paper.tex)). The data are release v1.0.0 of the
scheme catalog `structured-mm-catalog`.

**Category A** covers the bounds of Table 1, `kt6 ≤ 55` and the relations between families:
each is a theorem of the Lean kernel. The other entries of Table 2 are checked by two
independent exact programs, not in Lean.

> **Theorem.** R(kk5) ≤ 45, R(uw5) ≤ 53, R(wt5) ≤ 41, R(sw4) ≤ 33 and R(kt6) ≤ 55
> over every commutative ring (coefficients 0, ±1); R(sw5) ≤ 60 over ℤ[1/2];
> R(ss5) ≤ 58 and R(ww5) ≤ 66 over ℚ.
>
> Five of these bounds (kk5, uw5, ss5, sw5, ww5) are below every published scheme of the
> flip-cpd catalog (Khoruzhii, Gelß, Pokutta, ISSAC 2026) over ℤ and over ℚ; the published
> ranks are 48, 54, 59, 64, 68. The bounds for wt5 and sw4 improve the published integer schemes.

The tensors are those of the flip-cpd catalog. Matrix kinds: `g` general, `u` upper
triangular, `l` lower triangular, `s` symmetric, `w` skew-symmetric off the diagonal with a
free diagonal, `k` skew-symmetric.
- `xy` is the product X(a)·Y(b) of an `x`-matrix and a `y`-matrix, with all n² outputs.
- `xt` is the upper triangle of X(a)·X(b)ᵀ.
- `uu` is the upper triangular algebra.

Table 2 of the paper gives schemes for all 19 families at n = 6, 7, 8 and for `ut`, `st`,
`wt`, `kt`, `uu` at n = 9, 10. Section 6 (Table 3) compares every cell with the best bound
that 2×2 block splittings and peeling give from published schemes alone:

| Ring | Strictly below that bound | Equal |
|---|---|---|
| ℚ | 66 of the 67 cells with n ≥ 6 | `ul8` (170) |
| ℤ | 61 of the 63 cells with an integer scheme | `uu10`, `ut10` (190) |

## What is checked, and by what

| Claim | Checked by |
|---|---|
| Table 1 and `kt6 ≤ 55` | Lean 4 kernel, `lean/StructuredMM/{Kk5R45,Uw5R53,Ss5R58,Ww5R66,Sw5R60,Sw4R33,Kt6R55}.lean` (and `Wt5R41.lean` from the n = 6 paper); only the axioms `propext`, `Quot.sound`; no `native_decide` |
| The Lean tensor of a product is the intended one | `lean/StructuredMM/Product.lean` (`TP`), built from the entry map `ent` of `Basic.lean` |
| T(gt_n) equals T(ug_n) with modes 1 and 3 exchanged, for every n | `T_gt_eq_TP_ug`, `ug_gt_same_length` in `lean/StructuredMM/Iso.lean` (the same relation for `uu`/`ut` is proved in the paper, not in Lean) |
| For 2 ≤ n ≤ 10, a scheme for wg_n gives one for kg_n, and one for ww_n gives one for kk_n, by deleting the diagonal of a w-type factor (also sw → sk, uw → uk) | `kg_le_wg`, `kk_le_ww`, `dropL_le`, `dropR_le` in `lean/StructuredMM/Iso.lean` |
| Every scheme file (204 files: 102 schemes in two formats) | two exact rational checkers that build each tensor from the matrix definition: `fmm verify-struct` ([`src/rs/structcheck.rs`](src/rs/structcheck.rs), Rust) and [`verify.py`](verify.py) (Python standard library only). Both also verify the twelve published flip-cpd schemes used for comparison |
| The block/peeling bounds of Table 3 | [`compute_baselines.py`](compute_baselines.py) `--self-test`: exact checks of all matrix–vector constructions and of the 855 block splittings, then recomputation of every bound |

## Data and code

[`data/`](data/) is the frozen catalog snapshot:

| Path | Contents |
|---|---|
| `schemes/` | the 102 schemes in the format of `fmm`, one term per line: `u \| v \| w` (rational) or ternary strings (`+`, `-`, `0`) |
| `schemes_flipcpd/` | the same schemes in the flip-cpd text format (`m1 = (a1 + a2)(b3)`, `c1 = m1 - m2`) |
| `manifest.json` | for each of the 77 cells (n = 4..10): best scheme over any ring, best integer and best {−1, 0, 1} scheme, with rank, ring, nnz, SHA-256, provenance, and the bound of Section 6 |
| `SHA256SUMS` | checksums of all 204 scheme files (`cd data && sha256sum -c SHA256SUMS`) |
| `issac26_baseline.json` | published ranks of the flip-cpd catalog (commit `9eeb17f4`), n ≤ 5 |
| `baselines/` | best known general ranks ⟨a,b,c⟩, a, b, c ≤ 10 (Lille catalogue and Perminov's tables, pinned commits); the bounds of Table 3; ranks announced without scheme files (flip-cpd PR #1) |

The flip-cpd text format and the published ranks are from
[khoruzhii/flip-cpd](https://github.com/khoruzhii/flip-cpd) (MIT license).

[`src/`](src/) is the program `fmm` (Rust; the search kernels are CUDA):

| Command | Purpose |
|---|---|
| `fmm gpu` | flip-graph search on the GPU over F2, F3 or {−1, 0, 1}, with Hensel lifting |
| `fmm verify-struct OP N FILE` | exact check of a scheme in either format; also prints `naive` (nonzero tensor entries) and `lcmden` (the scheme is exact over ℤ[1/lcmden]) |
| `fmm emit-lean OP N FILE NAME` | writes the Lean module of a scheme (`lean/StructuredMM/*.lean`) |
| `fmm st-tower N` | the explicit scheme of rank C(N+2, 3) for `stN` over ℤ[1/2] (Section 7) |
| `fmm assemble OP N SPLIT FILES` | assembles a scheme from structured and rectangular blocks |

`src/scripts/iso_twin.sh` maps a scheme for `uu`/`ug` to one for `ut`/`gt` and back.
`src/scripts/restrict_index.sh` restricts an `st`/`wt`/`ut`/`uu` scheme of size n to size n − 1.

The Lean modules of Table 1 and `Kt6R55.lean` are the output of `fmm emit-lean` on the
corresponding files of `data/schemes/`. `Kk5R45.lean` is identical byte for byte. The modules
from earlier releases differ only in the file name in their header comment, which is the
working name the file had then.

Later improvements, checked automatically, appear in the live catalog:
<https://hipotures.github.io/machina-visualis/bilinear/live-catalog.html>.
They are not part of this release.

## Reproduce

```bash
cd lean && lake build StructuredMM                          # Lean proofs
cd ../results/structured-matrix-products-n4-10
python3 verify.py --manifest data/manifest.json             # 204 passed, 0 failed (exact, with SHA-256)
python3 compute_baselines.py --self-test                    # PASS: 190 recomputed bounds equal data/baselines
(cd data && sha256sum -c SHA256SUMS)                        # 204 OK
cd src && cargo build --release --no-default-features       # checker and generator, no GPU needed
B=$PWD/target/release/fmm
for f in ../data/schemes/*.txt ../data/schemes_flipcpd/*.txt; do
  b=$(basename "$f"); d=${b:3}; d=${d%%-*}                  # d = "555", ..., "101010"
  $B verify-struct "${b:0:2}" "${d:0:$((${#d} / 3))}" "$f"; done   # all report mismatches=0
$B emit-lean kk 5 ../data/schemes/kk-555-r45-zt.scheme.txt kk5_r45   # identical to lean/StructuredMM/Kk5R45.lean
```

`cargo build --release` (default feature `gpu`) also builds the CUDA search and
needs `CUDA_HOME`.
