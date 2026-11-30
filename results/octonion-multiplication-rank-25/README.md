# An explicit rank-25 algorithm for octonion multiplication, with a Lean certificate

**Category A**: every bound is a theorem of the Lean kernel. Paper:
[`paper.pdf`](paper.pdf) ([TeX](paper.tex)).
Release v1.5.1, [doi:10.5281/zenodo.24688614](https://doi.org/10.5281/zenodo.24688614), with wording corrections to v1.5.0 ([doi:10.5281/zenodo.24687588](https://doi.org/10.5281/zenodo.24687588)). Version 1.5 adds Section 5, *Local structure*: the octonions split over ℚ_ℓ for every prime ℓ, so R_ℚ(T_O) ≥ R_ℚ_ℓ(T_split). This proposition is a short argument from classical theorems on quadratic forms and is not formalized in Lean, like the Koszul–Young lower bound of Section 6. Version v1.4.0, without Section 5: [doi:10.5281/zenodo.24669297](https://doi.org/10.5281/zenodo.24669297).

> **Theorem.** For the tensor T_O of octonion multiplication (e_i e_j = ± e_k,
> Cayley–Dickson doubling): R(T_O) ≤ 25 over ℤ[1/2], hence over ℝ, ℂ and every
> commutative ring in which 2 is invertible; R(T_O) ≤ 30 over ℤ (coefficients
> 0, ±1), hence over every commutative ring; R(T_O) ≤ 21 over F₃.

Jain (arXiv:2608.16649, 2026) proved 18 ≤ R(T_O) ≤ 25 over ℝ; the rank-25
decomposition there is known only to exist within 10⁻⁶ of a numerical one,
with coordinates that are "not rational", and its certificate inequalities are
checked by scripts outside the Lean kernel. The best explicit algorithm before
used 30 multiplications (Cariow–Cariowa 2015). The scheme here has
coefficients 0, ±½, ±1, ±2 and is printed in full in Table 1 of the paper.

## What is checked, and by what

| Claim | Checked by |
|---|---|
| Each scheme decomposes the tensor | Lean 4 kernel, `lean/OctonionMM/*.lean` (`oct_rank_le_25`, `oct_rank_le_30`, `oct_rank_le_21_mod3`); only the axioms `propext`, `Quot.sound`; no `native_decide` |
| The Lean tensor is octonion multiplication | `lean/OctonionMM/Basic.lean` defines the product by Cayley–Dickson doubling and proves N(xy) = N(x)N(y) on an integer example, non-commutativity and non-associativity |
| The same, outside Lean | exact rational checker `fmm verify-struct oct 8` ([`src/rs/structcheck.rs`](src/rs/structcheck.rs)), which builds the tensor by doubling, independently of the sign table used by the search (modulo 3 for the F₃ scheme) |
| Lower bound over ℂ (border rank ≥ 14) | `fmm koszul-bound oct 8`, Koszul–Young flattenings; not formalized |
| ℚ_ℓ-splitting, R_ℚ(T_O) ≥ R_ℚ_ℓ(T_split) (Section 5) | short proof from classical theorems on quadratic forms (Serre; Springer–Veldkamp); not formalized |
| The F₃ scheme lifts 3-adically to an integer scheme correct modulo 3²⁵ (all coordinates free; Jacobian rank 433 of 512, so not a proof of a lift to ℤ₃ or ℚ) | `fmm lift-oct` ([`src/rs/octlift.rs`](src/rs/octlift.rs)); not formalized |

## Data and code

[`data/`](data/) holds the three schemes, one term per line:
`idx: u | v | w` with comma-separated rational entries (`oct_r25_z12`), or
`idx: u v w` with strings over `+`, `-`, `0` (`oct_r30_zt` over ℤ,
`oct_r21_f3` over F₃).

[`src/`](src/) is the program `fmm` (Rust; the search kernels are CUDA):

| Command | Purpose |
|---|---|
| `fmm gpu` | flip-graph search on the GPU over F₂, F₃ or {−1, 0, 1}, with Hensel lifting |
| `fmm verify-struct oct 8 FILE` | independent exact check of a scheme against the tensor |
| `fmm emit-lean oct 8 FILE NAME` | writes the Lean module of a scheme (`lean/OctonionMM/*.lean`) |
| `fmm koszul-bound oct 8` | Koszul–Young lower bound |
| `fmm lift-oct FILE [STEPS]` | 3-adic lifting of an F₃ scheme with all coordinates free |
| `fmm showcase-oct data/ OUT` | the README images |

## Reproduce

```bash
cd lean && lake build OctonionMM            # Lean proofs, seconds
cd ../results/octonion-multiplication-rank-25/src
cargo build --release --no-default-features # checker and generators, no GPU needed
B=target/release/fmm
$B verify-struct oct 8 ../data/oct_r25_z12.scheme.txt     # mismatches=0
$B emit-lean oct 8 ../data/oct_r25_z12.scheme.txt oct_r25 # identical to lean/OctonionMM/OctR25.lean
$B koszul-bound oct 8                                     # 14
$B lift-oct ../data/oct_r21_f3.scheme.txt                 # ... modulo 3^25: true
```

`cargo build --release` (default feature `gpu`) also builds the CUDA search and
needs `CUDA_HOME`.
