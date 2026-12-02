# Octonion multiplication has real tensor rank at most 24

**Category B.** The Lean kernel proves two things:

- the reduction of the 512 equations to 88, over every commutative ring;
- the certificate inequalities, evaluated in exact integers.

Two steps are proved in the paper and are not formalized:

- the existence theorem (a Krawczyk-type test), which turns these inequalities into a real
  solution;
- the link between the integers evaluated by Lean and the Jacobian of the equations, that is,
  formal differentiation, unpacking, and the bound ω of Lemma 4.2.

Release v1.7.0, [doi:10.5281/zenodo.24750948](https://doi.org/10.5281/zenodo.24750948).
Paper: [`paper.pdf`](paper.pdf) ([TeX](paper.tex)).

> **Theorem.** For the tensor T_O of octonion multiplication (e_i e_j = ±e_k, Cayley–Dickson
> doubling), R_ℝ(T_O) ≤ 24. The decomposition is defined over a real number field, so the
> bound also holds over every real closed field. Previously 18 ≤ R_ℝ(T_O) ≤ 25
> (Jain, arXiv:2608.16649, 2026). Over ℂ or ℚ(i) the octonions split, and a preprint of
> Pullagurla (2026) gives a decomposition with 21 terms there.

The decomposition is invariant under a group S₃ = ⟨P₃, P₂⟩ of signed-permutation automorphisms.
It has two kinds of terms:

- three pairs {t, P₂t} with t in H⊗H⊗H, where H = Fix(P₃) ≅ ℍ;
- three S₃-orbits of six terms each.

Under this symmetry, the 512 Brent equations reduce to 88 equations in 108 parameters. Fixing
20 parameters to 0 or 1 makes the system square. A Krawczyk certificate then proves that the
square system has a real zero within 2⁻²² of a dyadic point x₀. The certificate consists of:

- the centre x₀ = X/2²⁶;
- the matrix Y = Y′/2¹⁶, an approximate inverse of the Jacobian;
- the radius r = 2⁻²².

The kernel checks the following:

| Quantity | Value |
|---|---|
| κ = ‖I − Y J(x₀)‖ | 2.857·10⁻³ |
| ω | 3.236·10⁻² |
| K = κ + ω | 0.0352 < 1 |
| η = ‖Y F(x₀)‖ | 7.43·10⁻⁹ |
| (1 − K) r | 2.30·10⁻⁷ |

So η ≤ (1 − K) r with a margin of 31.

The ansatz needs the denominator 2. Over a commutative ring in which 2 is not a unit, for
example ℤ or F₂, the 88 equations have no solution, because the equation for (0,0,0) reads
2Q − 1 = 0. This is a Lean theorem, `oct_r24_two_unit`.

## What is checked, and by what

| Claim | Checked by |
|---|---|
| T_O is octonion multiplication | [`lean/OctonionMM/Basic.lean`](../../lean/OctonionMM/Basic.lean) (Cayley–Dickson doubling) and `norm_omul` (Hurwitz identity, all integer octonions). `verify.py` also checks a Lean transcription, alternativity, the Hurwitz identity and an isomorphism to Baez's Fano-plane convention. |
| P₃, P₂ are automorphisms generating S₃ | Lean `S3_relations`, `S3_aut`; `verify.py` |
| 512 → 88 reduction over every commutative ring | Lean `reduction`, `decomp_of_F` (kernel: `zeros_ok`, `classes_ok`, `covered`); `verify.py`, by expansion in ℤ[z₀, …, z₁₀₇] |
| Krawczyk inequalities | Lean `contraction`, `self_map` (kernel evaluation of `kappaNum`, `omegaNum`, `etaNum`); `verify.py`, in exact rationals and with a sharper ω (K = 0.0327) |
| These integers are 2⁶⁸κ, 2⁶⁸ω, 2⁹⁴η for F (formal derivatives, base-2⁹² unpacking) | paper, Section 5; `verify.py` step 7: its own κ and η equal `kappaNum`/2⁶⁸ and `etaNum`/2⁹⁴ exactly; not formalized |
| ω bounds Y(J(z) − J(x₀)) on the box (Lemma 4.2) | proof in Section 4 of the paper; not formalized |
| The Lean data is this certificate | `verify.py` step 7: reads [`OctR24.lean`](../../lean/OctonionMM/OctR24.lean), compares every table and recomputes the three integers; `src/emit_lean_data.py --check` |
| Existence theorem (Krawczyk-type test: the inequalities give a real zero) | proof in Section 4 of the paper; not formalized |
| 2 must be a unit | Lean `oct_r24_two_unit` |
| Structure of the solution (Section 6) | `analysis.py`: numerical, or exact where stated; not formalized |

The headline Lean statements are:

- `OctonionMM.oct_r24_certificate`, which states the reduction together with the two
  inequalities (printed in Section 5 of the paper);
- `OctonionMM.oct_r24_two_unit`.

Both depend only on `propext`, `Classical.choice` and `Quot.sound`. They are proved in core
Lean 4.36.0, without Mathlib and without `native_decide`. The module builds in 48 s and
needs 2.7 GB of memory.

`verify.py` uses only the Python standard library. It was written independently of the program
that found the certificate and runs in 2 s. CI runs it on every push.

## Data and code

| Path | Contents |
|---|---|
| [`data/oct_r24_s3_krawczyk.cert.txt`](data/oct_r24_s3_krawczyk.cert.txt) | the certificate. `FREE_MASK` lists the 88 free parameters among the 108, `X0_NUM` holds X (x₀ = X/2²⁶), and `Y0` … `Y87` are the rows of Y′ (Y = Y′/2¹⁶). |
| [`data/oct_r24_xstar.txt`](data/oct_r24_xstar.txt) | the zero x\* and the 24 terms, to 60 digits |
| [`verify.py`](verify.py) | independent exact checker, steps 1–7 |
| [`analysis.py`](analysis.py) | Section 6: Newton polishing, PSLQ, representations, blocks, the triality algebra (exact), the Jacobian, the kernel against the symmetries and the P₃-invariant family, trilinear signatures |
| [`src/`](src/) | the program `fmm` (Rust); `fmm oct-cert-s3` produced the certificate |
| [`src/emit_lean_data.py`](src/emit_lean_data.py) | writes the data block of the Lean module (`--check` compares it) |

The parameters are laid out as follows:

- z₀ … z₃₅ are the three fixed-space terms, in the basis e₀, e₁, e₂+e₄+e₆, e₃+e₅−e₇ of H;
- z₃₆ … z₁₀₇ are the three general terms that generate the orbits.

The order of the S₃ elements is 1, P₃, P₃², P₂, P₂P₃, P₂P₃², as in `terms24` in the Lean module.

## Reproduce

```bash
cd lean && lake build OctonionMM               # kernel check, 48 s
cd ../results/octonion-multiplication-rank-24
python3 verify.py                               # VERIFIED ... [7] ... agree, 2 s
python3 src/emit_lean_data.py --check           # OK
python3 analysis.py polish reps blocks triality jacobian tangent   # 30 s
python3 analysis.py pslq                        # PSLQ at 600 digits; PSLQ_PROCS=16 for 1 min
cd src && cargo build --release --no-default-features
./target/release/fmm oct-cert-s3 --out new.cert.txt       # 5 s
cmp new.cert.txt ../data/oct_r24_s3_krawczyk.cert.txt     # identical
./target/release/fmm oct-verify-cert ../data/oct_r24_s3_krawczyk.cert.txt
```

`fmm oct-verify-cert` is the certificate's own checker, written with the program that found the
certificate. It uses exact 128-bit integer arithmetic. `cargo build --release`, with the default
feature `gpu`, also builds the CUDA flip-graph search of the earlier octonion paper and needs
`CUDA_HOME`.
