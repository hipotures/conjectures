![MACHINA MUNDI — machine-checked results on open problems](assets/banner.svg)

Results on open problems in mathematics. Each one is published with a paper,
the code and data needed to reproduce it, and an independent check; how much of
it is proved by the Lean kernel is stated by its category (below).

**Author:** Andrzej Marszałek (Independent Researcher, ORCID
[0009-0006-6148-2965](https://orcid.org/0009-0006-6148-2965)) ·
**License:** CC0 1.0 (public domain), except code adapted from MIT-licensed work, which keeps its MIT license ([details](results/cubic-bipartite-power-of-two-cycles/src/LICENSE)) ·
[![verify](https://github.com/hipotures/conjectures/actions/workflows/verify.yml/badge.svg)](https://github.com/hipotures/conjectures/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24588312.svg)](https://doi.org/10.5281/zenodo.24588312)

## Catalog

| Problem | Result | Status | Category | Artifacts |
|---|---|---|:-:|---|
| [Erdős–Gyárfás](#erdősgyárfás-conjecture) | [Small graphs without cycles of length a power of two](results/small-graphs-power-of-two-cycles/) | preprint, v1.0.0 | A | [PDF](results/small-graphs-power-of-two-cycles/paper.pdf) · [TeX](results/small-graphs-power-of-two-cycles/paper.tex) · [Lean](lean/ErdosGyarfas) · [Python](results/small-graphs-power-of-two-cycles/verify.py) · [Data](results/small-graphs-power-of-two-cycles/data) |
| [Erdős–Gyárfás](#erdősgyárfás-conjecture) | [Cubic bipartite graphs on at most 88 vertices have a cycle of length 4, 8 or 16](results/cubic-bipartite-power-of-two-cycles/) | preprint, v1.2.0 | B | [PDF](results/cubic-bipartite-power-of-two-cycles/paper.pdf) · [TeX](results/cubic-bipartite-power-of-two-cycles/paper.tex) · [Lean](lean/ErdosGyarfas/CubicBipartite.lean) · [C++](results/cubic-bipartite-power-of-two-cycles/src) · [Python](results/cubic-bipartite-power-of-two-cycles/independent_check.py) · [Data](results/cubic-bipartite-power-of-two-cycles/data) |
| [Erdős–Gyárfás](#erdősgyárfás-conjecture) | [Cycles of length 4, 8, 16 and 32 in censuses of cubic graphs](results/cubic-census-power-of-two-cycles/) | preprint, v1.2.0 | C | [PDF](results/cubic-census-power-of-two-cycles/paper.pdf) · [TeX](results/cubic-census-power-of-two-cycles/paper.tex) · [C++](results/cubic-census-power-of-two-cycles/src) · [Python](results/cubic-census-power-of-two-cycles/check_witnesses.py) · [Data](results/cubic-census-power-of-two-cycles/data) |
| [Erdős–Gyárfás](#erdősgyárfás-conjecture) | [The smallest Tutte–Coxeter lifts without cycles of length 32](results/tutte-coxeter-lifts-without-32-cycles/) | preprint, v1.2.0 | B | [PDF](results/tutte-coxeter-lifts-without-32-cycles/paper.pdf) · [TeX](results/tutte-coxeter-lifts-without-32-cycles/paper.tex) · [Lean](lean/ErdosGyarfas/TutteCoxeter.lean) · [Python](results/tutte-coxeter-lifts-without-32-cycles/encode.py) · [Data](results/tutte-coxeter-lifts-without-32-cycles/data) |
| [Structured matrix multiplication](#structured-matrix-multiplication) | [Bilinear algorithms for structured 6×6 matrix products, with Lean certificates](results/structured-matrix-products-n6/) | preprint, v1.3.0 | A (upper bounds) | [PDF](results/structured-matrix-products-n6/paper.pdf) · [TeX](results/structured-matrix-products-n6/paper.tex) · [Lean](lean/StructuredMM) · [Rust/CUDA](results/structured-matrix-products-n6/src) · [Data](results/structured-matrix-products-n6/data) |
| [Structured matrix multiplication](#structured-matrix-multiplication) | [Bilinear algorithms for structured matrix products of sizes 4 to 10, with Lean certificates](results/structured-matrix-products-n4-10/) | preprint, v1.8.0 | A (Table 1) | [PDF](results/structured-matrix-products-n4-10/paper.pdf) · [TeX](results/structured-matrix-products-n4-10/paper.tex) · [Lean](lean/StructuredMM) · [Rust/CUDA](results/structured-matrix-products-n4-10/src) · [Python](results/structured-matrix-products-n4-10/verify.py) · [Data](results/structured-matrix-products-n4-10/data) |
| [Octonion multiplication](#octonion-multiplication) | [An explicit rank-25 algorithm for octonion multiplication, with a Lean certificate](results/octonion-multiplication-rank-25/) | preprint, v1.5.1 | A | [PDF](results/octonion-multiplication-rank-25/paper.pdf) · [TeX](results/octonion-multiplication-rank-25/paper.tex) · [Lean](lean/OctonionMM) · [Rust/CUDA](results/octonion-multiplication-rank-25/src) · [Data](results/octonion-multiplication-rank-25/data) |
| [Octonion multiplication](#octonion-multiplication) | [Octonion multiplication has real tensor rank at most 24](results/octonion-multiplication-rank-24/) | preprint, v1.7.0 | B | [PDF](results/octonion-multiplication-rank-24/paper.pdf) · [TeX](results/octonion-multiplication-rank-24/paper.tex) · [Lean](lean/OctonionMM/OctR24.lean) · [Rust](results/octonion-multiplication-rank-24/src) · [Python](results/octonion-multiplication-rank-24/verify.py) · [Data](results/octonion-multiplication-rank-24/data) |

**Figures.** Interactive figures for these results are at
[hipotures.github.io/machina-visualis](https://hipotures.github.io/machina-visualis/)
([source](https://github.com/hipotures/machina-visualis)): a gallery that draws every bilinear
scheme in `results/*/data` and re-checks it exactly in the browser, the flip-graph search drawn
as a tree, and the figures of every paper.

**Categories.** **A**: every claim is proved by the Lean kernel; no external
computation is trusted. **B**: computer-assisted; Lean proves the reductions
and the soundness of the certificate checkers, while the exhaustive search runs
outside Lean and is reproducible from the published code. **C**: a computation
over published lists of graphs; every positive answer is an explicit object
checked by a separately written program, and no Lean is involved.

Each result lives in its own folder under `results/`, and each problem has its
own Lean library under `lean/`. New problems are added the same way.

## Papers

<table>
<tr>
<td width="42%" valign="top"><a href="results/small-graphs-power-of-two-cycles/paper.pdf"><img src="assets/small-graphs-power-of-two-cycles/page1.png" alt="First page of the paper"></a></td>
<td valign="top">

### [Small graphs without cycles of length a power of two](results/small-graphs-power-of-two-cycles/paper.pdf)

Erdős–Gyárfás conjecture · category A · 9 pages ·
[v1.0.0, doi:10.5281/zenodo.24588313](https://doi.org/10.5281/zenodo.24588313)

A new eight-vertex gadget gives graphs of minimum degree 3 on **73** vertices
without cycles of length 4, 8, 16, and on **345** vertices without cycles of
length 4, 8, 16, 32 (the best cubic graphs have 78 and 370). A source-packing
theorem applied to Poláček's 702-vertex cubic graph of girth 16 gives a cubic
graph on **10,498** vertices without cycles of length 4, 8, 16, 32, 64.

Every statement, including the girth of the 702-vertex graph, is a theorem of
the Lean kernel; `#print axioms` shows only `propext`, `Classical.choice`,
`Quot.sound`.

[PDF](results/small-graphs-power-of-two-cycles/paper.pdf) ·
[TeX](results/small-graphs-power-of-two-cycles/paper.tex) ·
[Lean](lean/ErdosGyarfas) ·
[checker](results/small-graphs-power-of-two-cycles/verify.py) ·
[data](results/small-graphs-power-of-two-cycles/data) ·
[certificates](results/small-graphs-power-of-two-cycles/certificates)

</td>
</tr>
<tr>
<td width="42%" valign="top"><a href="results/cubic-bipartite-power-of-two-cycles/paper.pdf"><img src="assets/cubic-bipartite-power-of-two-cycles/page1.png" alt="First page of the paper"></a></td>
<td valign="top">

### [Every cubic bipartite graph on at most 88 vertices has a cycle of length 4, 8 or 16](results/cubic-bipartite-power-of-two-cycles/paper.pdf)

Erdős–Gyárfás conjecture · category B · 8 pages ·
[v1.2.0, doi:10.5281/zenodo.24624865](https://doi.org/10.5281/zenodo.24624865)

A cubic bipartite counterexample needs at least **90** vertices (previously 60
and 70). Graphs with a 6-cycle go through Tranquilli's triangle-rooted search
at a larger cap; graphs of girth at least 10 go through a new search from a
forced 15-block root, which also shows that every cubic bipartite graph of
girth ≥ 10 on at most 88 vertices has a 16-cycle.

About 8·10¹⁰ candidate blocks at the largest cap; every rejection carries a witness cycle checked
separately. The counters match Tranquilli's original program and an
independent Python implementation; the case split and witness soundness are
proved in Lean.

[PDF](results/cubic-bipartite-power-of-two-cycles/paper.pdf) ·
[TeX](results/cubic-bipartite-power-of-two-cycles/paper.tex) ·
[how it is checked](results/cubic-bipartite-power-of-two-cycles/README.md) ·
[Lean](lean/ErdosGyarfas/CubicBipartite.lean) ·
[C++](results/cubic-bipartite-power-of-two-cycles/src) ·
[data](results/cubic-bipartite-power-of-two-cycles/data)

</td>
</tr>
<tr>
<td width="42%" valign="top"><a href="results/cubic-census-power-of-two-cycles/paper.pdf"><img src="assets/cubic-census-power-of-two-cycles/page1.png" alt="First page of the paper"></a></td>
<td valign="top">

### [Cycles of length 4, 8, 16 and 32 in censuses of cubic graphs](results/cubic-census-power-of-two-cycles/paper.pdf)

Erdős–Gyárfás conjecture · category C · 6 pages ·
[v1.2.0, doi:10.5281/zenodo.24624865](https://doi.org/10.5281/zenodo.24624865)

All **1,436,474** connected cubic graphs of girth ≥ 9 on 58–64 vertices have a
16-cycle. Every graph in the census of cubic vertex-transitive graphs up to
1280 vertices (**111,360** graphs) and in Conder's list of cubic symmetric
graphs up to 10,000 vertices (**3,815** graphs) has a cycle of length 4, 8, 16
or 32.

A 32-cycle is needed by 100 vertex-transitive graphs (smallest: 180 vertices)
and by 689 symmetric graphs (smallest: C1050.1). Among symmetric graphs this
share grows from 1% below 1280 vertices to 25% near 10,000. Every cycle is
checked by a separate program that reads the census files itself.

[PDF](results/cubic-census-power-of-two-cycles/paper.pdf) ·
[TeX](results/cubic-census-power-of-two-cycles/paper.tex) ·
[how it is checked](results/cubic-census-power-of-two-cycles/README.md) ·
[C++](results/cubic-census-power-of-two-cycles/src) ·
[data](results/cubic-census-power-of-two-cycles/data)

</td>
</tr>
<tr>
<td width="42%" valign="top"><a href="results/tutte-coxeter-lifts-without-32-cycles/paper.pdf"><img src="assets/tutte-coxeter-lifts-without-32-cycles/page1.png" alt="First page of the paper"></a></td>
<td valign="top">

### [The smallest Tutte–Coxeter lifts without cycles of length 32](results/tutte-coxeter-lifts-without-32-cycles/paper.pdf)

Erdős–Gyárfás conjecture · category B · 6 pages ·
[v1.2.0, doi:10.5281/zenodo.24624865](https://doi.org/10.5281/zenodo.24624865)

The graphs behind f_δ≥3(5) ≤ 345 and f_cubic(5) ≤ 370 replace each vertex of
the Tutte–Coxeter graph by a small gadget. Among all **18³⁰** such lifts with
the gadgets H7, H8\*, H15, none without a 32-cycle has fewer than **345**
vertices, and none of the cubic ones fewer than **370**: both constructions are
optimal in their family.

A double-counting identity over the 90 eight-cycles (proved in Lean) leaves
three cases; CaDiCaL refutes them in 58 formulas, and drat-trim checks every
proof. An independent test suite compares the encoding with 300 lifts built as
graphs.

[PDF](results/tutte-coxeter-lifts-without-32-cycles/paper.pdf) ·
[TeX](results/tutte-coxeter-lifts-without-32-cycles/paper.tex) ·
[how it is checked](results/tutte-coxeter-lifts-without-32-cycles/README.md) ·
[Python](results/tutte-coxeter-lifts-without-32-cycles) ·
[results](results/tutte-coxeter-lifts-without-32-cycles/data/results.json)

</td>
</tr>
<tr>
<td width="42%" valign="top"><a href="results/structured-matrix-products-n6/paper.pdf"><img src="assets/structured-matrix-products-n6/page1.png" alt="First page of the paper"></a></td>
<td valign="top">

### [Bilinear algorithms for structured 6×6 matrix products, with Lean certificates](results/structured-matrix-products-n6/paper.pdf)

Structured matrix multiplication · category A (upper bounds) · 5 pages ·
[v1.3.0, doi:10.5281/zenodo.24662710](https://doi.org/10.5281/zenodo.24662710)

The product of two symmetric 6×6 matrices (upper triangle of the result) needs
at most **56 = C(8,3)** multiplications, continuing the published values
4, 10, 20, 35 = C(n+2,3) for n = 2…5. Five more bounds: **49** (U Vᵀ, U, V upper
triangular), **50** (upper triangular algebra), **57** (skew-symmetric),
**68** (wt6) and **41** for integer wt5 (previously 44). The published catalog
stops at n = 5.

The schemes were found by flip-graph search on a GPU over F₂, F₃ and
{−1, 0, 1} and lifted to ℤ or ℚ. Each is a theorem of the Lean kernel, checked
entry by entry against a tensor defined from the matrix definition alone.
Koszul–Young flattenings give lower bounds 26–36 (not formalized).

[PDF](results/structured-matrix-products-n6/paper.pdf) ·
[TeX](results/structured-matrix-products-n6/paper.tex) ·
[how it is checked](results/structured-matrix-products-n6/README.md) ·
[Lean](lean/StructuredMM) ·
[Rust/CUDA](results/structured-matrix-products-n6/src) ·
[data](results/structured-matrix-products-n6/data)

</td>
</tr>
<tr>
<td width="42%" valign="top"><a href="results/octonion-multiplication-rank-25/paper.pdf"><img src="assets/octonion-multiplication-rank-25/page1.png" alt="First page of the paper"></a></td>
<td valign="top">

### [An explicit rank-25 algorithm for octonion multiplication, with a Lean certificate](results/octonion-multiplication-rank-25/paper.pdf)

Octonion multiplication · category A · 6 pages ·
[v1.5.1, doi:10.5281/zenodo.24688614](https://doi.org/10.5281/zenodo.24688614)

The product of two octonions needs at most **25** real multiplications with an
explicit algorithm whose coefficients are 0, ±½, ±1, ±2; it is exact over
ℤ[1/2], so it works over ℝ, ℂ and every commutative ring in which 2 is
invertible. Jain (2026) proved 18 ≤ R(T_O) ≤ 25 over ℝ, but the rank-25
decomposition there is known only to exist near a numerical one; the best
explicit algorithm used 30. Also: **30** with coefficients 0, ±1 over every
commutative ring, and **21** over F₃. Version 1.5.0 adds a section showing
that the octonions split over ℚ_ℓ for every prime ℓ, so ℓ-adic lifting cannot
tell them from the split octonions; only the real place can.

The schemes were found by flip-graph search on a GPU over {−1, 0, 1} and F₃
with 3-adic Hensel lifting. Each bound is a theorem of the Lean kernel, with
the octonion product defined by Cayley–Dickson doubling.

[PDF](results/octonion-multiplication-rank-25/paper.pdf) ·
[TeX](results/octonion-multiplication-rank-25/paper.tex) ·
[how it is checked](results/octonion-multiplication-rank-25/README.md) ·
[Lean](lean/OctonionMM) ·
[Rust/CUDA](results/octonion-multiplication-rank-25/src) ·
[data](results/octonion-multiplication-rank-25/data)

</td>
</tr>
<tr>
<td width="42%" valign="top"><a href="results/structured-matrix-products-n4-10/paper.pdf"><img src="assets/structured-matrix-products-n4-10/page1.png" alt="First page of the paper"></a></td>
<td valign="top">

### [Bilinear algorithms for structured matrix products of sizes 4 to 10, with Lean certificates](results/structured-matrix-products-n4-10/paper.pdf)

Structured matrix multiplication · category A (Table 1) · 9 pages ·
[v1.8.0, doi:10.5281/zenodo.24760753](https://doi.org/10.5281/zenodo.24760753)
(replaces [v1.6.0, doi:10.5281/zenodo.24688884](https://doi.org/10.5281/zenodo.24688884))

Seven entries of the ISSAC 2026 catalog of structured products improve at
n = 4, 5. Five are below every published scheme over ℤ and over ℚ: **45** for
two skew-symmetric 5×5 matrices, with coefficients 0, ±1 (was 48), and
**53**, **58**, **60**, **66** (were 54, 59, 64, 68). Two improve the
published integer schemes: **41** (was 44) and **33** (was 35). The
skew-symmetric Gram product at n = 6 drops from 57 to **55**.

Explicit schemes for all 19 families of the catalog at n = 6, 7, 8 and for five
of them at n = 9, 10, for example **235** instead of the naive 448 for a
symmetric times a skew-symmetric 8×8 matrix. Compared with the best bound that
block splittings and peeling give from published schemes, they are lower in 66
of 67 cells over ℚ. The improvements are theorems of the Lean kernel, as are
two relations between families; every scheme is checked by two independent
exact programs (Rust and dependency-free Python).

[PDF](results/structured-matrix-products-n4-10/paper.pdf) ·
[TeX](results/structured-matrix-products-n4-10/paper.tex) ·
[how it is checked](results/structured-matrix-products-n4-10/README.md) ·
[Lean](lean/StructuredMM) ·
[Rust/CUDA](results/structured-matrix-products-n4-10/src) ·
[data](results/structured-matrix-products-n4-10/data)

</td>
</tr>
<tr>
<td width="42%" valign="top"><a href="results/octonion-multiplication-rank-24/paper.pdf"><img src="assets/octonion-multiplication-rank-24/page1.png" alt="First page of the paper"></a></td>
<td valign="top">

### [Octonion multiplication has real tensor rank at most 24](results/octonion-multiplication-rank-24/paper.pdf)

Octonion multiplication · category B · 11 pages ·
[v1.7.0, doi:10.5281/zenodo.24750948](https://doi.org/10.5281/zenodo.24750948)

The product of two octonions needs at most **24** real multiplications, one
fewer than the bound 25 of Jain (2026). The decomposition is invariant under a
group S₃ of automorphisms. It consists of three pairs of terms in a quaternion
subalgebra and three orbits of six terms. By symmetry, the 512 equations for
the decomposition reduce to 88 equations in 88 unknowns. A Krawczyk
certificate proves that these equations have a real solution. The certificate
consists of a dyadic centre, a dyadic approximate inverse of the Jacobian and
a box of radius 2⁻²². The coefficients are real algebraic numbers with no small
minimal polynomials. The ansatz needs 1/2: over ℤ or F₂ it has no solution.

In core Lean without Mathlib, the kernel proves the reduction over every
commutative ring and evaluates the certificate inequalities exactly, in
48 s. Krawczyk's theorem is proved in the paper. A separately written exact
checker repeats every step and checks that the Lean module holds this
certificate.

[PDF](results/octonion-multiplication-rank-24/paper.pdf) ·
[TeX](results/octonion-multiplication-rank-24/paper.tex) ·
[how it is checked](results/octonion-multiplication-rank-24/README.md) ·
[Lean](lean/OctonionMM/OctR24.lean) ·
[Python](results/octonion-multiplication-rank-24/verify.py) ·
[Rust](results/octonion-multiplication-rank-24/src) ·
[data](results/octonion-multiplication-rank-24/data)

</td>
</tr>
</table>

---

## Erdős–Gyárfás conjecture

> **Conjecture (Erdős–Gyárfás, 1995).** Every finite simple graph with minimum
> degree at least 3 contains a cycle whose length is a power of two.

`f_δ≥3(k)` and `f_cubic(k)` denote the least order of a graph with minimum
degree at least 3 (respectively, a cubic graph) that has no cycle of length
4, 8, …, 2^k.

| Bound | Previous | Lean theorem | Notes |
|---|---|---|---|
| f_δ≥3(4)&nbsp;≤&nbsp;**73** | 78 (cubic; Exoo, Ripatti) | `f_delta3_4_le_73`, `f_delta3_4_le_73_alt` | new gadget H8\* |
| f_δ≥3(5)&nbsp;≤&nbsp;**345** | 370 (cubic; Henry 2026) | `f_delta3_5_le_345` | new |
| f_cubic(6)&nbsp;≤&nbsp;**10,498** | 10,522 (Henry&nbsp;2026, conditional) | `f_cubic_6_le_10498` | source-packing theorem; girth of the 702-vertex base proved in Lean |
| f_cubic(5)&nbsp;≤&nbsp;370 | Henry 2026 (first) | `f_cubic_5_le_370` | independent rediscovery; formal proof |
| f_cubic(4)&nbsp;≤&nbsp;78 | Exoo | `f_cubic_4_le_78` | formal proof of a known bound |

The cycle-projection lemma for gadget lifts and the gadgets H7 and H15 are due
to García (2026) and Henry (2026); this repository formalizes them. All
category-A witnesses are proved 2-connected.

| Lower bound | Previous | Status | Notes |
|---|---|---|---|
| a cubic bipartite graph without C4, C8, C16 has ≥ **90** vertices | 60 (Tranquilli), 70 (Zhuge) | category B, preprint v1.2.0 | Lean: case split and witness soundness |
| a lift of the Tutte–Coxeter graph by H7, H8\*, H15 without C32 has ≥ **345** vertices (≥ **370** if cubic) | — | category B, preprint v1.2.0 | Lean: counting identity; SAT with drat-trim-checked DRAT proofs |

| Census | Graphs | Result | Status |
|---|--:|---|---|
| cubic, girth ≥ 9, 58–64 vertices | 1,436,474 | all have C16 | category C, preprint v1.2.0 |
| cubic vertex-transitive, ≤ 1280 vertices | 111,360 | all have C4, C8, C16 or C32; 100 need C32 | category C, preprint v1.2.0 |
| cubic symmetric, ≤ 10,000 vertices | 3,815 | all have C4, C8, C16 or C32; 689 need C32 | category C, preprint v1.2.0 |

## Structured matrix multiplication

> **Problem.** What is the tensor rank (the least number of multiplications of
> a bilinear algorithm) of the product of two structured n×n matrices
> (triangular, symmetric, skew-symmetric)? Khoruzhii, Gelß and Pokutta
> (ISSAC 2026) catalogue schemes for n ≤ 5.

| Bound | Previous | Lean theorem | Notes |
|---|---|---|---|
| R(st6)&nbsp;≤&nbsp;**56** over ℤ[1/2] | 63 (announced, no scheme) | `st6_rank_le_56` | 56 = C(8,3); catalog: C(n+2,3) for n ≤ 5 |
| R(wt6)&nbsp;≤&nbsp;**68** over ℤ[1/14] | 77 (announced) | `wt6_rank_le_68` | |
| R(kt6)&nbsp;≤&nbsp;**57** over ℤ | — | `kt6_rank_le_57` | skew-symmetric factors |
| R(ut6)&nbsp;≤&nbsp;**49**, coefficients ±1 | 50 (announced) | `ut6_rank_le_49` | U Vᵀ, U and V upper triangular |
| R(uu6)&nbsp;≤&nbsp;**50**, coefficients ±1 | 51 (announced) | `uu6_rank_le_50` | upper triangular algebra |
| R(wt5)&nbsp;≤&nbsp;**41**, coefficients ±1 | 44 over ℤ (40 over ℚ) | `wt5_rank_le_41` | |

Sizes 4 to 10 (v1.8.0; `xy` is X(a)·Y(b) with kinds `g` general, `u` upper
triangular, `s` symmetric, `w` skew-symmetric off the diagonal, `k`
skew-symmetric; `xt` is the upper triangle of X(a)·X(b)ᵀ):

| Bound | Previous | Lean theorem | Notes |
|---|---|---|---|
| R(kk5)&nbsp;≤&nbsp;**45**, coefficients ±1 | 48 | `kk5_rank_le_45` | 47 over ℤ[1/2] in v1.6.0 |
| R(uw5)&nbsp;≤&nbsp;**53**, coefficients ±1 | 54 | `uw5_rank_le_53` | |
| R(ss5)&nbsp;≤&nbsp;**58** over ℚ | 59 (58 announced over F₃) | `ss5_rank_le_58` | |
| R(sw5)&nbsp;≤&nbsp;**60** over ℤ[1/2] | 64 (61 announced) | `sw5_rank_le_60` | |
| R(ww5)&nbsp;≤&nbsp;**66** over ℚ | 68 (67 announced) | `ww5_rank_le_66` | |
| R(sw4)&nbsp;≤&nbsp;**33**, coefficients ±1 | 35 over ℤ (31 over ℚ) | `sw4_rank_le_33` | |
| R(kt6)&nbsp;≤&nbsp;**55**, coefficients ±1 | 57 (v1.3.0) | `kt6_rank_le_55` | |

Table 2 of that paper gives schemes for all 19 families at n = 6, 7, 8 and five
at n = 9, 10, checked by two exact programs, not in Lean. Table 3 compares each
with the best bound from published schemes by 2×2 block splittings and peeling:
lower in 66 of 67 cells over ℚ (equal for ul8) and in 61 of 63 over ℤ. For st_n
an explicit construction gives C(n+2, 3) over ℤ[1/2] (checked for n ≤ 14).
Newer, automatically checked values are in the
[live catalog](https://hipotures.github.io/machina-visualis/bilinear/live-catalog.html). Lean also
proves R(ug_n) = R(gt_n) for every n (`ug_gt_same_length`) and, for n ≤ 10,
that deleting the diagonal of a `w`-type factor keeps the rank bound
(`kg_le_wg`, `kk_le_ww`).

Lower bounds (border rank, Koszul–Young flattenings, not formalized): st6, wt6
≥ 35; ut6, uu6 ≥ 30 (uu6 ≥ 36 for rank, Alder–Strassen); kt6 ≥ 26.

---

## Octonion multiplication

> **Problem.** What is the tensor rank (the least number of multiplications of
> a bilinear algorithm) of octonion multiplication? Over ℝ it lies between 18
> and 24. The lower bound and the earlier upper bound 25 are due to Jain
> (arXiv:2608.16649, 2026); the upper bound 24 is below (v1.7.0).

| Bound | Previous | Lean theorem | Notes |
|---|---|---|---|
| R(T_O)&nbsp;≤&nbsp;**25** over ℤ[1/2] | 25 over ℝ, not explicit (Jain); 30 explicit (Cariow–Cariowa) | `oct_rank_le_25` | coefficients 0, ±½, ±1, ±2 |
| R(T_O)&nbsp;≤&nbsp;**30** over ℤ | 30 (Cariow–Cariowa) | `oct_rank_le_30` | coefficients 0, ±1; every commutative ring |
| R(T_O)&nbsp;≤&nbsp;**21** over F₃ | — | `oct_rank_le_21_mod3` | split octonions; does not lift to ℤ₃ |
| R(T_O)&nbsp;≤&nbsp;**24** over ℝ | 25 over ℝ (Jain) | `oct_r24_certificate` (category B) | S₃-symmetric; real algebraic coefficients; Krawczyk certificate, theorem proved in the paper; the ansatz needs 1/2 (`oct_r24_two_unit`) |

Lower bounds: 18 over ℝ (Jain, formalized in Lean with Mathlib); over ℂ,
Koszul–Young flattenings give only border rank ≥ 14 (not formalized).

---
## Verification

Every push runs [`verify.yml`](.github/workflows/verify.yml):

1. **Kernel build.** `lake build` checks every proof (Lean 4.36.0, no Mathlib,
   about a minute for `ErdosGyarfas`, about five more for `StructuredMM`,
   about one more for `OctonionMM`).
2. **Axiom audit.** [`scripts/check_axioms.py`](scripts/check_axioms.py) runs
   `#print axioms` over [`lean/Audit.lean`](lean/Audit.lean) and accepts only
   `propext`, `Classical.choice`, `Quot.sound`.
3. **Forbidden constructs.** [`scripts/check_forbidden.py`](scripts/check_forbidden.py)
   rejects `sorry`, `native_decide`, `implemented_by`, `extern` and `axiom` in
   the code of all three libraries.
4. **Independent checks.** For category A, each result's `verify.py` rebuilds
   the constructions from data extracted from the Lean sources and checks them
   with separately written code. For category B, CI runs the independent
   reimplementation and the search programs at small caps; the full computation
   is reproduced with `reproduce.py` (see the result's README). For category C,
   CI runs the checker's negative controls and a small search; the census
   computation is reproduced with `run_census.py`. For the Tutte–Coxeter lifts,
   CI runs the encoding tests and the smallest SAT case with its DRAT check;
   `prove.py` reproduces all cases. For the octonion rank-24 certificate, CI
   runs the independent exact checker `verify.py`. That run also confirms that
   the Lean module holds this certificate. For the structured products of sizes
   4 to 10, CI runs the dependency-free checker `verify.py` on all 204 scheme
   files of the catalog snapshot (with their SHA-256 checksums) and the
   self-test of `compute_baselines.py`, which recomputes the block bounds.

To reproduce locally:

```bash
cd lean && lake build && cd ..
python3 scripts/check_axioms.py
python3 scripts/check_forbidden.py
python3 results/small-graphs-power-of-two-cycles/verify.py
```

## Use of AI

These results were obtained with substantial help from AI systems, mainly
Gemini 4 Neon (Google) and Claude Opus 5.5 (Anthropic), working through the
Antigravity and Claude Code tools. AI systems are not authors. Category-A
statements are checked by the Lean kernel. The author takes responsibility for
the statements, their attribution, and their presentation.

## Citation

See [`CITATION.cff`](CITATION.cff). Tagged releases are archived on Zenodo with
a DOI.
