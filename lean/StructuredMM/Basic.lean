/-!
# Structured matrix products as trilinear tensors

Definitions shared by the rank upper bounds of this library. Only the Lean 4 core
library is used, and every finite computation is reduced by the kernel.

A structured `n × n` matrix `X(p)` has every entry equal to `0` or to `± p q` for a
parameter `q` (`ent`, the convention of the flip-cpd catalog of Khoruzhii et al.,
arXiv:2511.10786). The bilinear map `(a, b) ↦ (X(a) · X(b)ᵀ)_{i k}`, `i ≤ k`
(or `X(a) · X(b)` for two upper triangular matrices) has the coefficient tensor
`T`: `T α β γ` is the coefficient of `a α * b β` in output `γ`.

A scheme is a list of integer rank-one terms `c • u ⊗ v ⊗ w`. `IsScheme … D s`
says that the factor indices are in range and that the terms sum to `D • T`;
then `T = ∑ (c / D) • u ⊗ v ⊗ w` over `ℚ` (indeed over `ℤ[1/D]`), so the tensor
rank of `T` over `ℚ` is at most `s.length`.
-/

namespace StructuredMM

/-- The structure of `X(p)`: general, upper triangular, symmetric, skew-symmetric
off the diagonal with a free diagonal, or skew-symmetric (zero diagonal). -/
inductive Kind where
  | general
  | upper
  | symm
  | skewDiag
  | skew
  deriving DecidableEq, Repr

/-- Position of the entry `(i, j)`, `i ≤ j`, in the row-major upper triangle of an
`n × n` matrix: `(0,0), (0,1), …, (0,n-1), (1,1), …`. -/
def pk (n i j : Nat) : Nat := i * (2 * n - i - 1) / 2 + j

/-- Entry `(r, c)` of `X(p)` is `s * p q` when `ent n κ r c = some (q, s)` and `0`
when it is `none`. -/
def ent (n : Nat) : Kind → Nat → Nat → Option (Nat × Int)
  | .general, r, c => some (r * n + c, 1)
  | .upper, r, c => if r ≤ c then some (pk n r c, 1) else none
  | .symm, r, c => some (pk n (min r c) (max r c), 1)
  | .skewDiag, r, c => some (pk n (min r c) (max r c), if r ≤ c then 1 else -1)
  | .skew, r, c =>
      if r = c then none
      else
        some (min r c * (2 * n - min r c - 1) / 2 + (max r c - min r c - 1),
          if r < c then 1 else -1)

/-- Coefficient of the parameter `p q` in entry `(r, c)` of `X(p)`. -/
def coef (n : Nat) (κ : Kind) (r c q : Nat) : Int :=
  match ent n κ r c with
  | some (q', s) => if q' = q then s else 0
  | none => 0

/-- `sumBelow m f = f 0 + f 1 + ⋯ + f (m - 1)`. -/
def sumBelow : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | m + 1, f => sumBelow m f + f m

/-- The coefficient tensor: `T n κ tr α β γ` is the coefficient of `a α * b β` in
the entry `(i, k)`, `i ≤ k`, `pk n i k = γ`, of `X(a) · X(b)ᵀ` (`tr = true`) or of
`X(a) · X(b)` (`tr = false`). -/
def T (n : Nat) (κ : Kind) (tr : Bool) (α β γ : Nat) : Int :=
  sumBelow n fun i => sumBelow n fun k =>
    if i ≤ k ∧ pk n i k = γ then
      sumBelow n fun j =>
        coef n κ i j α * (if tr then coef n κ k j β else coef n κ j k β)
    else 0

/-- A rank-one term `c • u ⊗ v ⊗ w`; factors are sparse lists of
`(index, coefficient)` with distinct indices. -/
structure Term where
  c : Int
  u : List (Nat × Int)
  v : List (Nat × Int)
  w : List (Nat × Int)

/-- Coordinate `j` of a sparse vector. -/
def look : List (Nat × Int) → Nat → Int
  | [], _ => 0
  | (i, x) :: t, j => if i = j then x else look t j

/-- Entry `(α, β, γ)` of `∑ t ∈ s, t.c • t.u ⊗ t.v ⊗ t.w`. -/
def eval : List Term → Nat → Nat → Nat → Int
  | [], _, _, _ => 0
  | t :: s, α, β, γ => t.c * look t.u α * look t.v β * look t.w γ + eval s α β γ

/-- Every index of the sparse vector is below `d`. -/
def inDim (d : Nat) (l : List (Nat × Int)) : Bool := l.all fun e => decide (e.1 < d)

/-- `s` is a scheme for the `dA × dB × dC` tensor `T n κ tr` with common
denominator `D`: indices are in range and `∑ c • u ⊗ v ⊗ w = D • T`. -/
def IsScheme (n : Nat) (κ : Kind) (tr : Bool) (dA dB dC : Nat) (D : Int)
    (s : List Term) : Prop :=
  s.all (fun t => inDim dA t.u && inDim dB t.v && inDim dC t.w) = true ∧
    ∀ γ, γ < dC → ∀ α, α < dA → ∀ β, β < dB →
      eval s α β γ = D * T n κ tr α β γ

/-- `pk n` enumerates the upper triangle bijectively onto `0, …, n(n+1)/2 - 1`. -/
def pkList (n : Nat) : List Nat :=
  (List.range n).flatMap fun i => (List.range (n - i)).map fun d => pk n i (i + d)

theorem pk_bij_6 : pkList 6 = List.range 21 := by decide
theorem pk_bij_5 : pkList 5 = List.range 15 := by decide

end StructuredMM
