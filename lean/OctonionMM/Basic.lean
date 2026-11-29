/-!
# Octonion multiplication as a trilinear tensor

Definitions shared by the rank upper bounds of this library. Only the Lean 4 core
library is used, and every finite computation is reduced by the kernel.

Vectors are functions `Nat → Int`; a vector of level `k` uses the coordinates
`0, …, 2^k - 1`. The Cayley–Dickson product of level `k + 1` splits `x = (a, b)`,
`y = (c, d)` into halves of level `k` and sets
`(a, b)(c, d) = (a c - conj(d) b, d a + b conj(c))`, where `conj` negates every
coordinate except the first. Starting from the integers (level 0), level 1 gives the
complex numbers, level 2 the quaternions and level 3 the octonions, all with
integer coordinates.

`T α β γ` is coordinate `γ` of `e_α e_β`, the coefficient tensor of octonion
multiplication. A scheme is a list of integer rank-one terms `c • u ⊗ v ⊗ w`;
`IsScheme … D s` says that the factor indices are in range and that the terms
sum to `D • T`. Then `T = ∑ (c / D) • u ⊗ v ⊗ w` over `ℤ[1/D]`, so the tensor rank
of `T` over every commutative ring in which `D` is invertible is at most
`s.length`.
-/

namespace OctonionMM

/-- Conjugation: the first coordinate is kept, every other one is negated. -/
def conj (x : Nat → Int) : Nat → Int := fun i => if i = 0 then x 0 else -x i

/-- The Cayley–Dickson product of level `k`. -/
def cdMul : Nat → (Nat → Int) → (Nat → Int) → (Nat → Int)
  | 0, x, y => fun i => if i = 0 then x 0 * y 0 else 0
  | k + 1, x, y => fun i =>
      let h := 2 ^ k
      let b : Nat → Int := fun j => x (j + h)
      let d : Nat → Int := fun j => y (j + h)
      if i < h then cdMul k x y i - cdMul k (conj d) b i
      else if i < 2 * h then cdMul k d x (i - h) + cdMul k b (conj y) (i - h)
      else 0

/-- The octonion product. -/
def omul (x y : Nat → Int) : Nat → Int := cdMul 3 x y

/-- The basis vector `e_i`. -/
def basis (i : Nat) : Nat → Int := fun j => if j = i then 1 else 0

/-- The coefficient tensor: `T α β γ` is coordinate `γ` of `e_α e_β`. -/
def T (α β γ : Nat) : Int := omul (basis α) (basis β) γ

/-- `sumBelow m f = f 0 + f 1 + ⋯ + f (m - 1)`. -/
def sumBelow : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | m + 1, f => sumBelow m f + f m

/-- The squared norm of an octonion. -/
def norm (x : Nat → Int) : Int := sumBelow 8 fun i => x i * x i

/-- The vector with coordinates `l`. -/
def vec (l : List Int) : Nat → Int := fun i => l.getD i 0

/-- The product is the octonion product: it is a composition (`N(xy) = N(x) N(y)`)
and neither commutative nor associative. Integer witnesses. -/
theorem norm_mul_witness :
    norm (omul (vec [2, 3, 5, 7, -11, 13, -17, 19]) (vec [-23, 29, 31, -37, 41, -43, 47, 53])) =
      norm (vec [2, 3, 5, 7, -11, 13, -17, 19]) * norm (vec [-23, 29, 31, -37, 41, -43, 47, 53]) := by
  decide

theorem not_comm_witness : omul (basis 1) (basis 2) 3 = -omul (basis 2) (basis 1) 3 ∧
    omul (basis 1) (basis 2) 3 ≠ 0 := by decide

theorem not_assoc_witness :
    omul (omul (basis 1) (basis 2)) (basis 4) 7 = -omul (basis 1) (omul (basis 2) (basis 4)) 7 ∧
      omul (omul (basis 1) (basis 2)) (basis 4) 7 ≠ 0 := by decide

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

/-- `s` is a scheme for the `dA × dB × dC` tensor `T` with common denominator `D`:
indices are in range and `∑ c • u ⊗ v ⊗ w = D • T`. -/
def IsScheme (dA dB dC : Nat) (D : Int) (s : List Term) : Prop :=
  s.all (fun t => inDim dA t.u && inDim dB t.v && inDim dC t.w) = true ∧
    ∀ γ, γ < dC → ∀ α, α < dA → ∀ β, β < dB → eval s α β γ = D * T α β γ

/-- `s` is a scheme for `T` modulo `p`: indices are in range and every entry of
`∑ c • u ⊗ v ⊗ w - T` is divisible by `p`. For a prime `p`, reducing the integer
terms modulo `p` gives a decomposition of `T` over `𝔽_p` with `s.length` terms. -/
def IsSchemeMod (dA dB dC : Nat) (p : Int) (s : List Term) : Prop :=
  s.all (fun t => inDim dA t.u && inDim dB t.v && inDim dC t.w) = true ∧
    ∀ γ, γ < dC → ∀ α, α < dA → ∀ β, β < dB → (eval s α β γ - T α β γ) % p = 0

end OctonionMM
