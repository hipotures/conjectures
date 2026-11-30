# Bilinear algorithms for structured matrix products of sizes 4 to 10, with Lean certificates

Release v1.6.0, [doi:10.5281/zenodo.24688884](https://doi.org/10.5281/zenodo.24688884).
Paper: [`paper.pdf`](paper.pdf) ([TeX](paper.tex)).

**Category A** for the bounds of Table 1 and for `kt6 ≤ 55` (every one is a
theorem of the Lean kernel) and for the two relations between families; the
other entries of Table 2 are checked by an exact rational program, not in Lean.

> **Theorem.** R(kk5) ≤ 47 over ℤ[1/2], R(uw5) ≤ 53, R(ss5) ≤ 58,
> R(sw5) ≤ 60 over ℤ[1/2], R(ww5) ≤ 66; R(wt5) ≤ 41, R(sw4) ≤ 33,
> R(kt6) ≤ 55 over ℤ. The first five are below every published scheme of the
> flip-cpd catalog (Khoruzhii, Gelß, Pokutta, ISSAC 2026) over ℤ and over ℚ
> (48, 54, 59, 64, 68); the last three improve the published integer schemes.

The tensors are those of the flip-cpd catalog: `xy` is the product X(a)·Y(b) of
an `x`-matrix and a `y`-matrix with all n² outputs, where `g` is general, `u`
upper and `l` lower triangular, `s` symmetric, `w` skew-symmetric off the
diagonal with a free diagonal, `k` skew-symmetric; `xt` is the upper triangle of
X(a)·X(b)ᵀ and `uu` the upper triangular algebra. Table 2 of the paper gives
schemes for all 19 families at n = 6, 7, 8 and for `ut`, `st`, `wt`, `kt`, `uu`
at n = 9, 10.

## What is checked, and by what

| Claim | Checked by |
|---|---|
| Table 1 and `kt6 ≤ 55` | Lean 4 kernel, `lean/StructuredMM/{Kk5R47,Uw5R53,Ss5R58,Ww5R66,Sw5R60,Sw4R33,Kt6R55}.lean` (and `Wt5R41.lean` from the n = 6 paper); only the axioms `propext`, `Quot.sound`; no `native_decide` |
| The Lean tensor of a product is the intended one | `lean/StructuredMM/Product.lean` (`TP`), built from the entry map `ent` of `Basic.lean` |
| T(gt_n) equals T(ug_n) with modes 1 and 3 exchanged, every n | `T_gt_eq_TP_ug`, `ug_gt_same_length` in `lean/StructuredMM/Iso.lean` |
| a scheme for wg_n gives one for kg_n, and one for ww_n gives one for kk_n, 2 ≤ n ≤ 10 (deleting the diagonal of a w-type factor; also sw → sk, uw → uk) | `kg_le_wg`, `kk_le_ww`, `dropL_le`, `dropR_le` in `lean/StructuredMM/Iso.lean` |
| Every entry of Table 2 | exact rational checker `fmm verify-struct` ([`src/rs/structcheck.rs`](src/rs/structcheck.rs)), which builds each tensor from the matrix definition; it also verifies the twelve published flip-cpd schemes used for comparison |

## Data and code

[`data/`](data/) holds 84 schemes as produced by the search, one term per line,
`u | v | w` (rational files) or ternary strings (`+`, `-`, `0`). File names give
the format, the rank and the coefficients (`_zt`: −1, 0, 1; `_z`: integers;
`_q`: rationals).

[`src/`](src/) is the program `fmm` (Rust; the search kernels are CUDA):

| Command | Purpose |
|---|---|
| `fmm gpu` | flip-graph search on the GPU over F2, F3 or {−1, 0, 1}, with Hensel lifting |
| `fmm verify-struct OP N FILE` | exact check of a scheme; also prints `naive` (nonzero tensor entries) and `lcmden` (the scheme is exact over ℤ[1/lcmden]) |
| `fmm emit-lean OP N FILE NAME` | writes the Lean module of a scheme (`lean/StructuredMM/*.lean`) |

## Reproduce

```bash
cd lean && lake build StructuredMM           # Lean proofs
cd ../results/structured-matrix-products-n4-10/src
cargo build --release --no-default-features  # checker and generator, no GPU needed
B=target/release/fmm
$B verify-struct kk 5 ../data/kk5_r47_q.scheme.txt     # mismatches=0 naive=80
for f in ../data/*.scheme.txt; do b=$(basename "$f"); op=${b%%[0-9]*}; n=${b#$op}; n=${n%%_*}
  $B verify-struct "$op" "$n" "$f"; done           # all report mismatches=0
$B emit-lean kk 5 ../data/kk5_r47_q.scheme.txt kk5_r47 # identical to lean/StructuredMM/Kk5R47.lean
```

`cargo build --release` (default feature `gpu`) also builds the CUDA search and
needs `CUDA_HOME`.
