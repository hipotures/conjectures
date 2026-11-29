# Bilinear algorithms for structured 6×6 matrix products, with Lean certificates

**Category A** for the upper bounds (every scheme is a theorem of the Lean
kernel); the lower bounds in Table 2 of the paper are computer-assisted and not
formalized. Paper: [`paper.pdf`](paper.pdf) ([TeX](paper.tex)). Status: draft.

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
| The same, outside Lean | exact rational checker `fmm verify-struct` (rad repository), which also reproduces the published n = 5 catalog schemes |
| Lower bounds (Table 2) | `fmm koszul-bound`, Koszul–Young flattenings with ranks modulo 4294967291; not formalized |

## Data

[`data/`](data/) holds the six schemes as produced by the search, one term per
line, `u | v | w` (rational files) or ternary strings (`+`, `-`, `0`). The Lean
modules are generated from them by `fmm emit-lean OP N FILE NAME`.

## Reproduce

```bash
cd lean && lake build StructuredMM   # about 4 minutes, 1.3 GB peak per module
```

The search code, the checker, the Lean generator and the run records are in
[hipotures/rad](https://github.com/hipotures/rad), directory
`matrix-multiplication-flip-graph`.
