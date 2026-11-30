import StructuredMM.Basic

/-!
# Products of two structured matrices of different kinds

The flip-cpd catalog (Khoruzhii, Gelß, Pokutta, arXiv:2511.10786) also lists products
`X(a) · Y(b)` of two structured `n × n` matrices of possibly different kinds, with all `n²`
entries of the result as outputs. Its two-letter names give the kinds of `X` and `Y`:
`g` general, `u` upper triangular, `s` symmetric, `w` skew-symmetric off the diagonal with a
free diagonal, `k` skew-symmetric (for example `sw`: `X` symmetric, `Y` of `w`-type).
The parameters of each factor are numbered by `ent` (`StructuredMM.Basic`).

`TP n κa κb α β γ` is the coefficient of `a α * b β` in entry `(γ / n, γ % n)` of
`X(a) · Y(b)`. `IsSchemeP … D s` says that the factor indices are in range and that the
terms sum to `D • TP`; then `TP = ∑ (c / D) • u ⊗ v ⊗ w` over `ℤ[1/D]`.

`StructuredMM.Iso` relates two pairs of families: `ug ↔ gt` by a permutation of the three
modes, and `wg → kg` by deleting the diagonal parameters.
-/

namespace StructuredMM

/-- Coefficient of `a α * b β` in entry `(γ / n, γ % n)` of `X(a) · Y(b)`, where `X` has kind
`κa` and `Y` has kind `κb`. Outputs `γ ≥ n²` are zero. -/
def TP (n : Nat) (κa κb : Kind) (α β γ : Nat) : Int :=
  if γ < n * n then
    sumBelow n fun j => coef n κa (γ / n) j α * coef n κb j (γ % n) β
  else 0

/-- `s` is a scheme for the `dA × dB × dC` tensor `TP n κa κb` with common denominator `D`:
indices are in range and `∑ c • u ⊗ v ⊗ w = D • TP`. -/
def IsSchemeP (n : Nat) (κa κb : Kind) (dA dB dC : Nat) (D : Int) (s : List Term) : Prop :=
  s.all (fun t => inDim dA t.u && inDim dB t.v && inDim dC t.w) = true ∧
    ∀ γ, γ < dC → ∀ α, α < dA → ∀ β, β < dB →
      eval s α β γ = D * TP n κa κb α β γ

theorem pk_bij_4 : pkList 4 = List.range 10 := by decide

end StructuredMM
