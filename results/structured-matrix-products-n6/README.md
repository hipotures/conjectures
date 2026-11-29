# Bilinear algorithms for structured 6×6 matrix products, with Lean certificates

**Category A** for the upper bounds (every scheme is a theorem of the Lean
kernel); the lower bounds in Table 2 of the paper are computer-assisted and not
formalized. Paper: [`paper.pdf`](paper.pdf) ([TeX](paper.tex)).
Release v1.3.0, [doi:10.5281/zenodo.24662710](https://doi.org/10.5281/zenodo.24662710).

> **Theorem.** R(st6) ≤ 56 over ℤ[1/2], R(wt6) ≤ 68 over ℤ[1/14],
> R(kt6) ≤ 57 over ℤ, R(ut6) ≤ 49, R(uu6) ≤ 50 and R(wt5) ≤ 41 with
> coefficients in {−1, 0, 1}.

The tensors are those of the flip-cpd catalog (Khoruzhii, Gelß, Pokutta,
ISSAC 2026), which stops at n = 5: `st` is the upper triangle of the product of
two symmetric matrices, `ut` of U Vᵀ with U, V upper triangular, `uu` is the
upper triangular algebra, `kt` uses skew-symmetric factors and `wt` factors that
are skew-symmetric off the diagonal with a free diagonal. 56 = C(8,3) for `st6`
continues the catalogued values 4, 10, 20, 35 = C(n+2,3) for n = 2..5.

## What is checked, and by what

| Claim | Checked by |
|---|---|
| Each scheme computes its tensor | Lean 4 kernel, `lean/StructuredMM/*.lean` (`st6_rank_le_56`, `wt6_rank_le_68`, `kt6_rank_le_57`, `ut6_rank_le_49`, `uu6_rank_le_50`, `wt5_rank_le_41`); only the axioms `propext`, `Quot.sound`; no `native_decide` |
| The Lean tensor is the intended one | `lean/StructuredMM/Basic.lean` defines it from the matrix definition (entry map `ent`, packed index `pk`, sum over j); `pk_bij_5`, `pk_bij_6` |
| The same, outside Lean | exact rational checker `fmm verify-struct` ([`src/rs/structcheck.rs`](src/rs/structcheck.rs)), which builds the tensors from the matrix definition and also reproduces the published n = 5 catalog schemes |
| Lower bounds (Table 2) | `fmm koszul-bound`, Koszul–Young flattenings with ranks modulo 4294967291; not formalized |

## Data and code

[`data/`](data/) holds the six schemes as produced by the search, one term per
line, `u | v | w` (rational files) or ternary strings (`+`, `-`, `0`).

[`src/`](src/) is the program `fmm` (Rust; the search kernels are CUDA):

| Command | Purpose |
|---|---|
| `fmm gpu` | flip-graph search on the GPU over F2, F3 or {−1, 0, 1}, with Hensel lifting |
| `fmm verify-struct OP N FILE` | independent exact check of a scheme against the tensor |
| `fmm emit-lean OP N FILE NAME` | writes the Lean module of a scheme (`lean/StructuredMM/*.lean`) |
| `fmm koszul-bound OP N` | Koszul–Young lower bounds (Table 2) |
| `fmm showcase-struct data/ OUT` | the README images |

## Reproduce

```bash
cd lean && lake build StructuredMM          # Lean proofs, about 5 minutes
cd ../results/structured-matrix-products-n6/src
cargo build --release --no-default-features # checker and generators, no GPU needed
B=target/release/fmm
$B verify-struct st 6 ../data/st6_r56_q.scheme.txt       # mismatches=0, likewise for the other five
$B emit-lean st 6 ../data/st6_r56_q.scheme.txt st6_r56   # identical to lean/StructuredMM/St6R56.lean
$B koszul-bound st 6                                     # 35
```

`cargo build --release` (default feature `gpu`) also builds the CUDA search and
needs `CUDA_HOME`.
