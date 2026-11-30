import StructuredMM.Product

/-!
# Two relations between families of the catalog

* `ug ↔ gt`. For an upper triangular `U` and a general `G`, the tensor of `(a, b) ↦ U(a) · G(b)`
  (all `n²` outputs) is the tensor of `(a, b) ↦ (G(a) · G(b)ᵀ)_{ik}`, `i ≤ k`, with the first and
  third modes exchanged: `T n .general true x y z = TP n .upper .general z y x`
  (`T_gt_eq_TP_ug`, every `n`). Hence a scheme for one is a scheme for the other, with the same
  number of terms (`gt_of_ug`, `ug_of_gt`).
* `w → k`. Setting the diagonal parameters of a `w`-type matrix to zero leaves a skew-symmetric
  matrix. If the coefficients agree after renumbering the parameters (`CoefDrop`, checked by the
  kernel for each `n` up to 10), every scheme for a product with a `w`-type first factor gives
  one with a skew-symmetric first factor and the same number of terms (`dropL_scheme`), and
  likewise for the second factor (`dropR_scheme`). Instances: `kg_le_wg` (`wg → kg`) and
  `kk_le_ww` (`ww → kk`, both factors); `dropR_le` gives `sw → sk` and `uw → uk`. The families
  `wt → kt`, defined by `IsScheme` rather than `IsSchemeP`, are not covered.
-/

namespace StructuredMM

/-! ## Finite sums -/

theorem sumBelow_congr {m : Nat} {f g : Nat → Int} (h : ∀ i, i < m → f i = g i) :
    sumBelow m f = sumBelow m g := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [sumBelow]
    rw [ih (fun i hi => h i (by omega)), h m (by omega)]

/-- A sum with at most one nonzero summand. -/
theorem sumBelow_single {m a : Nat} {f : Nat → Int} (h : ∀ i, i < m → i ≠ a → f i = 0) :
    sumBelow m f = if a < m then f a else 0 := by
  induction m with
  | zero => simp [sumBelow]
  | succ m ih =>
    simp only [sumBelow]
    rw [ih (fun i hi hne => h i (by omega) hne)]
    by_cases hm : m = a
    · subst hm; simp
    · rw [h m (by omega) hm]
      by_cases ha : a < m
      · simp [ha, show a < m + 1 by omega]
      · simp [ha, show ¬ a < m + 1 by omega]

/-! ## Division with remainder -/

theorem mul_add_div_of_lt {n a b : Nat} (hb : b < n) : (a * n + b) / n = a := by
  have hn : 0 < n := by omega
  rw [Nat.add_comm, Nat.add_mul_div_right _ _ hn, Nat.div_eq_of_lt hb, Nat.zero_add]

theorem mul_add_mod_of_lt {n a b : Nat} (hb : b < n) : (a * n + b) % n = b := by
  rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt hb]

theorem divmod_eq {n a b x : Nat} (hb : b < n) (h : a * n + b = x) : a = x / n ∧ b = x % n := by
  subst h
  exact ⟨(mul_add_div_of_lt hb).symm, (mul_add_mod_of_lt hb).symm⟩

theorem divmod_split (n x : Nat) : x / n * n + x % n = x := by
  rw [Nat.mul_comm]; exact Nat.div_add_mod x n

/-! ## `ug ↔ gt` -/

theorem coef_general (n r c q : Nat) :
    coef n .general r c q = if r * n + c = q then 1 else 0 := rfl

theorem coef_upper (n r c q : Nat) :
    coef n .upper r c q = if r ≤ c ∧ pk n r c = q then 1 else 0 := by
  by_cases h : r ≤ c <;> by_cases h' : pk n r c = q <;> simp [coef, ent, h, h']

theorem ite_t {c : Prop} [Decidable c] {a b : Int} (h : c) : (if c then a else b) = a := by
  simp [h]

theorem ite_f {c : Prop} [Decidable c] {a b : Int} (h : ¬ c) : (if c then a else b) = b := by
  simp [h]

theorem sumBelow_zero (m : Nat) : sumBelow m (fun _ => 0) = 0 := by
  induction m with
  | zero => rfl
  | succ m ih => simp [sumBelow, ih]

/-- Indicator of `r * n + c = x` for `c < n`: it holds exactly for `r = x / n`, `c = x % n`. -/
theorem ind_eq {n r c x : Nat} (hc : c < n) :
    (if r * n + c = x then (1 : Int) else 0) =
      if r = x / n ∧ c = x % n then 1 else 0 := by
  by_cases h : r * n + c = x
  · rw [ite_t h, ite_t (divmod_eq hc h)]
  · rw [ite_f h, ite_f]
    rintro ⟨h1, h2⟩
    exact h (by rw [h1, h2]; exact divmod_split n x)

theorem T_true (n : Nat) (κ : Kind) (α β γ : Nat) :
    T n κ true α β γ = sumBelow n fun i => sumBelow n fun k =>
      if i ≤ k ∧ pk n i k = γ then
        sumBelow n fun j => coef n κ i j α * coef n κ k j β
      else 0 := rfl

/-- The innermost sum of `T n .general true x y z`. -/
theorem gt_inner {n x y : Nat} (hx : x < n * n) (i k : Nat) :
    sumBelow n (fun j => coef n .general i j x * coef n .general k j y) =
      if i = x / n ∧ k = y / n ∧ x % n = y % n then 1 else 0 := by
  have hn : 0 < n := Nat.pos_of_ne_zero (by rintro rfl; simp at hx)
  have hxm : x % n < n := Nat.mod_lt _ hn
  simp only [coef_general]
  rw [sumBelow_single (a := x % n) (fun j hj hne => by
    rw [ind_eq (x := x) hj]; simp [hne]), ite_t hxm,
    ind_eq (x := x) hxm, ind_eq (x := y) hxm]
  by_cases h1 : i = x / n <;> by_cases h2 : k = y / n <;> by_cases h3 : x % n = y % n <;>
    simp [h1, h2, h3]

theorem T_gt_eq_TP_ug (n x y z : Nat) (hx : x < n * n) (hy : y < n * n) :
    T n .general true x y z = TP n .upper .general z y x := by
  have hn : 0 < n := Nat.pos_of_ne_zero (by rintro rfl; simp at hx)
  have hxn : x / n < n := (Nat.div_lt_iff_lt_mul hn).2 hx
  have hyn : y / n < n := (Nat.div_lt_iff_lt_mul hn).2 hy
  have hxm : x % n < n := Nat.mod_lt _ hn
  rw [T_true]
  unfold TP
  rw [ite_t hx]
  simp only [gt_inner hx]
  -- left side: only `i = x / n`, then only `k = y / n`
  rw [sumBelow_single (a := x / n) (fun i _ hne => by
    rw [sumBelow_congr (g := fun _ => 0) (fun k _ => by simp [hne]), sumBelow_zero]),
    ite_t hxn]
  rw [sumBelow_single (a := y / n) (fun k _ hne => by simp [hne]), ite_t hyn]
  -- right side: only `j = y / n`
  simp only [coef_general, coef_upper]
  rw [sumBelow_single (a := y / n) (fun j _ hne => by
    rw [ind_eq (x := y) hxm]; simp [hne]), ite_t hyn, ind_eq (x := y) hxm]
  by_cases h1 : x / n ≤ y / n ∧ pk n (x / n) (y / n) = z <;>
    by_cases h3 : x % n = y % n <;> simp [h1, h3]

/-- Exchange the first and third factor of a term. -/
def swapAC (t : Term) : Term := ⟨t.c, t.w, t.v, t.u⟩

theorem eval_swapAC (s : List Term) (α β γ : Nat) :
    eval (s.map swapAC) α β γ = eval s γ β α := by
  induction s with
  | nil => rfl
  | cons t s ih =>
    simp only [List.map, eval, swapAC, ih, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]

theorem all_swapAC {dA dB dC : Nat} {s : List Term}
    (h : s.all (fun t => inDim dA t.u && inDim dB t.v && inDim dC t.w) = true) :
    (s.map swapAC).all (fun t => inDim dC t.u && inDim dB t.v && inDim dA t.w) = true := by
  simp only [List.all_eq_true, Bool.and_eq_true, List.mem_map] at h ⊢
  rintro _ ⟨t, ht, rfl⟩
  have := h t ht
  exact ⟨⟨this.2, this.1.2⟩, this.1.1⟩

/-- A scheme for `ug` with its first and third factors exchanged is a scheme for `gt`. -/
theorem gt_of_ug {n : Nat} {D : Int} {s : List Term}
    (h : IsSchemeP n .upper .general (n * (n + 1) / 2) (n * n) (n * n) D s) :
    IsScheme n .general true (n * n) (n * n) (n * (n + 1) / 2) D (s.map swapAC) := by
  refine ⟨all_swapAC h.1, fun γ hγ α hα β hβ => ?_⟩
  rw [eval_swapAC, h.2 α hα γ hγ β hβ, T_gt_eq_TP_ug n α β γ hα hβ]

/-- A scheme for `gt` with its first and third factors exchanged is a scheme for `ug`. -/
theorem ug_of_gt {n : Nat} {D : Int} {s : List Term}
    (h : IsScheme n .general true (n * n) (n * n) (n * (n + 1) / 2) D s) :
    IsSchemeP n .upper .general (n * (n + 1) / 2) (n * n) (n * n) D (s.map swapAC) := by
  refine ⟨all_swapAC h.1, fun γ hγ α hα β hβ => ?_⟩
  rw [eval_swapAC, h.2 α hα γ hγ β hβ, T_gt_eq_TP_ug n γ β α hγ hβ]

/-! ## `wg → kg` -/

/-- The parameters of a `w`-type matrix that lie above the diagonal, in the order of the
parameters of a skew-symmetric matrix: `(0,1), (0,2), …, (0,n-1), (1,2), …`. -/
def offDiag (n : Nat) : List Nat :=
  (List.range n).flatMap fun i => (List.range (n - i - 1)).map fun d => pk n i (i + 1 + d)

/-- Parameter `q` of a skew-symmetric matrix as a parameter of a `w`-type matrix. -/
def kToW (n q : Nat) : Nat := (offDiag n).getD q 0

/-- Deleting the diagonal parameters of a `w`-type matrix gives the skew-symmetric matrix:
coefficients agree after renumbering, and the renumbered parameters are in range. -/
def CoefDrop (n : Nat) : Prop :=
  ∀ q, q < n * (n - 1) / 2 → kToW n q < n * (n + 1) / 2 ∧
    ∀ r, r < n → ∀ c, c < n → coef n .skew r c q = coef n .skewDiag r c (kToW n q)

/-- The dense sparse vector `[(0, g 0), …, (m-1, g (m-1))]`, listed from the top. -/
def tab (g : Nat → Int) : Nat → List (Nat × Int)
  | 0 => []
  | m + 1 => (m, g m) :: tab g m

theorem look_tab (g : Nat → Int) (m j : Nat) : look (tab g m) j = if j < m then g j else 0 := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [tab, look, ih]
    by_cases h : m = j
    · subst h; simp
    · by_cases hj : j < m
      · simp [h, hj, show j < m + 1 by omega]
      · simp [h, hj, show ¬ j < m + 1 by omega]

theorem inDim_tab (g : Nat → Int) (m : Nat) : inDim m (tab g m) = true := by
  suffices ∀ d, m ≤ d → inDim d (tab g m) = true from this m (Nat.le_refl m)
  induction m with
  | zero => intros; rfl
  | succ m ih =>
    intro d hd
    simp only [tab, inDim, List.all_cons, Bool.and_eq_true, decide_eq_true_eq]
    exact ⟨by omega, ih d (by omega)⟩

/-- Restrict the first factor of a term to the off-diagonal parameters of a `w`-type matrix. -/
def dropDiag (n : Nat) (t : Term) : Term :=
  ⟨t.c, tab (fun q => look t.u (kToW n q)) (n * (n - 1) / 2), t.v, t.w⟩

/-- Restrict the second factor of a term to the off-diagonal parameters of a `w`-type matrix. -/
def dropDiagR (n : Nat) (t : Term) : Term :=
  ⟨t.c, t.u, tab (fun q => look t.v (kToW n q)) (n * (n - 1) / 2), t.w⟩

theorem eval_dropDiag (n : Nat) (s : List Term) {q : Nat} (hq : q < n * (n - 1) / 2)
    (β γ : Nat) : eval (s.map (dropDiag n)) q β γ = eval s (kToW n q) β γ := by
  induction s with
  | nil => rfl
  | cons t s ih => simp only [List.map, eval, dropDiag, ih, look_tab, ite_t hq]

theorem eval_dropDiagR (n : Nat) (s : List Term) (α : Nat) {q : Nat}
    (hq : q < n * (n - 1) / 2) (γ : Nat) :
    eval (s.map (dropDiagR n)) α q γ = eval s α (kToW n q) γ := by
  induction s with
  | nil => rfl
  | cons t s ih => simp only [List.map, eval, dropDiagR, ih, look_tab, ite_t hq]

theorem TP_drop {n : Nat} (hd : CoefDrop n) (κb : Kind) {q : Nat}
    (hq : q < n * (n - 1) / 2) (β γ : Nat) :
    TP n .skew κb q β γ = TP n .skewDiag κb (kToW n q) β γ := by
  unfold TP
  by_cases hγ : γ < n * n
  · have hn : 0 < n := Nat.pos_of_ne_zero (by rintro rfl; simp at hγ)
    have hr : γ / n < n := (Nat.div_lt_iff_lt_mul hn).2 hγ
    rw [ite_t hγ, ite_t hγ]
    exact sumBelow_congr fun j hj => by rw [(hd q hq).2 _ hr j hj]
  · rw [ite_f hγ, ite_f hγ]

theorem TP_dropR {n : Nat} (hd : CoefDrop n) (κa : Kind) {q : Nat}
    (hq : q < n * (n - 1) / 2) (α γ : Nat) :
    TP n κa .skew α q γ = TP n κa .skewDiag α (kToW n q) γ := by
  unfold TP
  by_cases hγ : γ < n * n
  · have hn : 0 < n := Nat.pos_of_ne_zero (by rintro rfl; simp at hγ)
    have hc : γ % n < n := Nat.mod_lt _ hn
    rw [ite_t hγ, ite_t hγ]
    exact sumBelow_congr fun j hj => by rw [(hd q hq).2 j hj _ hc]
  · rw [ite_f hγ, ite_f hγ]

/-- A scheme for `X(a) · Y(b)` with `X` of `w`-type gives one for `X` skew-symmetric,
for every kind of `Y` (`wg → kg`, `ww → kw`, …). -/
theorem dropL_scheme {n : Nat} (hd : CoefDrop n) {κb : Kind} {dB : Nat} {D : Int}
    {s : List Term} (h : IsSchemeP n .skewDiag κb (n * (n + 1) / 2) dB (n * n) D s) :
    IsSchemeP n .skew κb (n * (n - 1) / 2) dB (n * n) D (s.map (dropDiag n)) := by
  refine ⟨?_, fun γ hγ α hα β hβ => ?_⟩
  · have h1 := h.1
    simp only [List.all_eq_true, Bool.and_eq_true, List.mem_map] at h1 ⊢
    rintro _ ⟨t, ht, rfl⟩
    exact ⟨⟨inDim_tab _ _, (h1 t ht).1.2⟩, (h1 t ht).2⟩
  · rw [eval_dropDiag n s hα, h.2 γ hγ _ (hd α hα).1 β hβ, TP_drop hd κb hα]

/-- A scheme for `X(a) · Y(b)` with `Y` of `w`-type gives one for `Y` skew-symmetric,
for every kind of `X` (`sw → sk`, `uw → uk`, `ww → wk`, …). -/
theorem dropR_scheme {n : Nat} (hd : CoefDrop n) {κa : Kind} {dA : Nat} {D : Int}
    {s : List Term} (h : IsSchemeP n κa .skewDiag dA (n * (n + 1) / 2) (n * n) D s) :
    IsSchemeP n κa .skew dA (n * (n - 1) / 2) (n * n) D (s.map (dropDiagR n)) := by
  refine ⟨?_, fun γ hγ α hα β hβ => ?_⟩
  · have h1 := h.1
    simp only [List.all_eq_true, Bool.and_eq_true, List.mem_map] at h1 ⊢
    rintro _ ⟨t, ht, rfl⟩
    exact ⟨⟨(h1 t ht).1.1, inDim_tab _ _⟩, (h1 t ht).2⟩
  · rw [eval_dropDiagR n s α hβ, h.2 γ hγ α hα _ (hd β hβ).1, TP_dropR hd κa hβ]

/-- Every scheme for `wg` gives a scheme for `kg` with the same number of terms. -/
theorem kg_of_wg {n : Nat} (hd : CoefDrop n) {D : Int} {s : List Term}
    (h : IsSchemeP n .skewDiag .general (n * (n + 1) / 2) (n * n) (n * n) D s) :
    IsSchemeP n .skew .general (n * (n - 1) / 2) (n * n) (n * n) D (s.map (dropDiag n)) :=
  dropL_scheme hd h

/-- Every scheme for `ww` gives a scheme for `kk` with the same number of terms. -/
theorem kk_of_ww {n : Nat} (hd : CoefDrop n) {D : Int} {s : List Term}
    (h : IsSchemeP n .skewDiag .skewDiag (n * (n + 1) / 2) (n * (n + 1) / 2) (n * n) D s) :
    IsSchemeP n .skew .skew (n * (n - 1) / 2) (n * (n - 1) / 2) (n * n) D
      ((s.map (dropDiagR n)).map (dropDiag n)) :=
  dropL_scheme hd (dropR_scheme hd h)

theorem coefDrop_2 : CoefDrop 2 := by unfold CoefDrop; decide +kernel
theorem coefDrop_3 : CoefDrop 3 := by unfold CoefDrop; decide +kernel
theorem coefDrop_4 : CoefDrop 4 := by unfold CoefDrop; decide +kernel
theorem coefDrop_5 : CoefDrop 5 := by unfold CoefDrop; decide +kernel
theorem coefDrop_6 : CoefDrop 6 := by unfold CoefDrop; decide +kernel
theorem coefDrop_7 : CoefDrop 7 := by unfold CoefDrop; decide +kernel
theorem coefDrop_8 : CoefDrop 8 := by unfold CoefDrop; decide +kernel
theorem coefDrop_9 : CoefDrop 9 := by unfold CoefDrop; decide +kernel
theorem coefDrop_10 : CoefDrop 10 := by unfold CoefDrop; decide +kernel

theorem coefDrop_le_10 (n : Nat) (hn : 2 ≤ n ∧ n ≤ 10) : CoefDrop n := by
  obtain ⟨h2, h10⟩ := hn
  match n, h2, h10 with
  | 2, _, _ => exact coefDrop_2
  | 3, _, _ => exact coefDrop_3
  | 4, _, _ => exact coefDrop_4
  | 5, _, _ => exact coefDrop_5
  | 6, _, _ => exact coefDrop_6
  | 7, _, _ => exact coefDrop_7
  | 8, _, _ => exact coefDrop_8
  | 9, _, _ => exact coefDrop_9
  | 10, _, _ => exact coefDrop_10

/-- `ug` and `gt` have schemes with the same numbers of terms over every `ℤ[1/D]`. -/
theorem ug_gt_same_length (n : Nat) (D : Int) (r : Nat) :
    (∃ s : List Term, s.length = r ∧
      IsSchemeP n .upper .general (n * (n + 1) / 2) (n * n) (n * n) D s) ↔
    (∃ s : List Term, s.length = r ∧
      IsScheme n .general true (n * n) (n * n) (n * (n + 1) / 2) D s) :=
  ⟨fun ⟨s, hl, h⟩ => ⟨s.map swapAC, by rw [List.length_map, hl], gt_of_ug h⟩,
   fun ⟨s, hl, h⟩ => ⟨s.map swapAC, by rw [List.length_map, hl], ug_of_gt h⟩⟩

/-- For `2 ≤ n ≤ 10`: deleting the diagonal of a `w`-type first factor, `X = w → k`,
keeps the number of terms, for every kind of the second factor. -/
theorem dropL_le (n : Nat) (hn : 2 ≤ n ∧ n ≤ 10) (κb : Kind) (dB : Nat) (D : Int) (r : Nat)
    (h : ∃ s : List Term, s.length = r ∧
      IsSchemeP n .skewDiag κb (n * (n + 1) / 2) dB (n * n) D s) :
    ∃ s : List Term, s.length = r ∧
      IsSchemeP n .skew κb (n * (n - 1) / 2) dB (n * n) D s := by
  obtain ⟨s, hl, hs⟩ := h
  exact ⟨s.map (dropDiag n), by rw [List.length_map, hl], dropL_scheme (coefDrop_le_10 n hn) hs⟩

/-- For `2 ≤ n ≤ 10`: the same for a `w`-type second factor, for every kind of the first. -/
theorem dropR_le (n : Nat) (hn : 2 ≤ n ∧ n ≤ 10) (κa : Kind) (dA : Nat) (D : Int) (r : Nat)
    (h : ∃ s : List Term, s.length = r ∧
      IsSchemeP n κa .skewDiag dA (n * (n + 1) / 2) (n * n) D s) :
    ∃ s : List Term, s.length = r ∧
      IsSchemeP n κa .skew dA (n * (n - 1) / 2) (n * n) D s := by
  obtain ⟨s, hl, hs⟩ := h
  exact ⟨s.map (dropDiagR n), by rw [List.length_map, hl], dropR_scheme (coefDrop_le_10 n hn) hs⟩

/-- For `n ≤ 10`, a scheme for `wg` with `r` terms gives one for `kg` with `r` terms. -/
theorem kg_le_wg (n : Nat) (hn : 2 ≤ n ∧ n ≤ 10) (D : Int) (r : Nat)
    (h : ∃ s : List Term, s.length = r ∧
      IsSchemeP n .skewDiag .general (n * (n + 1) / 2) (n * n) (n * n) D s) :
    ∃ s : List Term, s.length = r ∧
      IsSchemeP n .skew .general (n * (n - 1) / 2) (n * n) (n * n) D s :=
  dropL_le n hn .general (n * n) D r h

/-- For `n ≤ 10`, a scheme for `ww` with `r` terms gives one for `kk` with `r` terms. -/
theorem kk_le_ww (n : Nat) (hn : 2 ≤ n ∧ n ≤ 10) (D : Int) (r : Nat)
    (h : ∃ s : List Term, s.length = r ∧
      IsSchemeP n .skewDiag .skewDiag (n * (n + 1) / 2) (n * (n + 1) / 2) (n * n) D s) :
    ∃ s : List Term, s.length = r ∧
      IsSchemeP n .skew .skew (n * (n - 1) / 2) (n * (n - 1) / 2) (n * n) D s :=
  dropL_le n hn .skew _ D r (dropR_le n hn .skewDiag _ D r h)

end StructuredMM
