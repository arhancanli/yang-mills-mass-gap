import Mathlib
import Trace
import Fock
import Lattice
import YMBox
import Wilson
import YMThreshold
import YMWeakBox
import Reorder
import Shapes

/-!
# One-box criteria for the mass gap of four-dimensional Wilson lattice gauge theory

`G` is a compact second countable topological group, `dU` its invariant probability measure,
`ρ : G → U(N)` a continuous unitary representation and `β ≥ 0`.  The partition function `Z` of
the periodic box with sides `n 0, n 1, n 2, n 3` is written out in full in section 1.

* Section 2: the weights of the transfer matrix.  For transverse sides `w` there is exactly one
  decreasing nonnegative summable sequence `x` with `Z (T, w) = ∑ i, x i ^ T` for all `T ≥ 1`.
* Section 4: the theorems.  A numerical test on two boxes (`gap_of_one_box`, `gap_of_two_cubes`),
  or on finitely many boxes (`gap_of_weak_test`), gives a bound on the weights which is uniform
  over all boxes obtained by repeated doubling.
* Section 5: checks.  The hypotheses hold for `SU(N)`, and the test does hold for
  `β ≤ 1/8832`.

Nothing here says that the test holds at any larger `β`, and nothing concerns the continuum
limit.
-/

namespace QV.LatticeGauge

open MeasureTheory Finset

noncomputable section

/-! ## 1. The partition function -/

section Definitions

/-- Sites of the periodic box with sides `n 0, …, n 3`: points `x` with `0 ≤ x μ < n μ`. -/
abbrev Site (n : Fin 4 → ℕ) : Type := (μ : Fin 4) → Fin (n μ)

/-- The neighbour of the site `x` in direction `μ`: coordinate `μ` goes up by one modulo `n μ`. -/
def next {n : Fin 4 → ℕ} (μ : Fin 4) (x : Site n) : Site n := fun i =>
  ⟨if i = μ then (x i + 1) % n i else x i, by
    split_ifs
    · exact Nat.mod_lt _ (x i).pos
    · exact (x i).2⟩

/-- Link variables: `U (x, μ)` is the group element on the link from `x` to `next μ x`. -/
abbrev Links (G : Type*) (n : Fin 4 → ℕ) := Site n × Fin 4 → G

variable {G : Type*} [Group G] {n : Fin 4 → ℕ}

/-- The product of the link variables around the plaquette at `x` in the plane `μ, ν`. -/
def plaquette (U : Links G n) (x : Site n) (μ ν : Fin 4) : G :=
  U (x, μ) * U (next μ x, ν) * (U (next ν x, μ))⁻¹ * (U (x, ν))⁻¹

variable {N : ℕ} (ρ : G →* Matrix.unitaryGroup (Fin N) ℂ)

/-- The Wilson action `β ∑_p (1 - Re tr ρ(U_p) / N)`, one term for each plaquette `p`,
that is, for each site `x` and each pair of directions `μ < ν`. -/
def wilsonAction (β : ℝ) (U : Links G n) : ℝ :=
  β * ∑ x : Site n, ∑ μ : Fin 4, ∑ ν ∈ Ioi μ,
    (1 - (Matrix.trace (ρ (plaquette U x μ ν) : Matrix (Fin N) (Fin N) ℂ)).re / N)

/-- **The partition function** `Z = ∫ exp (-S(U)) ∏_links dU`, the integral over one group
element for every link of the box with sides `n`. -/
def Z [MeasurableSpace G] (dU : Measure G) (β : ℝ) (n : Fin 4 → ℕ) : ℝ :=
  ∫ U : Links G n, Real.exp (-wilsonAction ρ β U) ∂(Measure.pi fun _ => dU)

end Definitions

/-! ## 2. The weights of the transfer matrix -/

/-- `x` lists the weights of the transfer matrix for the transverse sides `w`: a decreasing
sequence of nonnegative numbers with finite sum such that the box with sides `T, w 0, w 1, w 2`
has `Z = ∑ i, x i ^ T` for every `T ≥ 1`.  The first weight is `x 0`, the second `x 1`.
Existence and uniqueness are proved below. -/
structure IsTransferWeights {G : Type*} [Group G] [MeasurableSpace G] {N : ℕ}
    (ρ : G →* Matrix.unitaryGroup (Fin N) ℂ) (dU : Measure G) (β : ℝ)
    (w : Fin 3 → ℕ) (x : ℕ → ℝ) : Prop where
  nonneg : ∀ i, 0 ≤ x i
  decreasing : Antitone x
  summable : Summable x
  trace : ∀ T : ℕ, 1 ≤ T → HasSum (fun i => x i ^ T) (Z ρ dU β (Matrix.vecCons T w))

/-- The sequence of weights; `weights_exist` and `weights_unique` below justify the name. -/
def weights {G : Type*} [Group G] [MeasurableSpace G] {N : ℕ}
    (ρ : G →* Matrix.unitaryGroup (Fin N) ℂ) (dU : Measure G) (β : ℝ) (w : Fin 3 → ℕ) : ℕ → ℝ :=
  Classical.epsilon (IsTransferWeights ρ dU β w)

/-! The two quantities in the weak test. -/

/-- Newton's recursion: `newton p k` is the elementary symmetric function `e_k` of a sequence
with power sums `p 1, p 2, …`, for instance `newton p 2 = (p 1 ^ 2 - p 2) / 2`. -/
def newton (p : ℕ → ℝ) : ℕ → ℝ
  | 0 => 1
  | k + 1 => (∑ i : Fin (k + 1), (-1) ^ (i : ℕ) * newton p (k - i) * p (i + 1)) / (k + 1)
termination_by k => k
decreasing_by omega

lemma newton_eq (p : ℕ → ℝ) (k : ℕ) : newton p k = WeakBox.newt p k := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    cases k with
    | zero => rw [newton, WeakBox.newt]
    | succ k =>
      rw [newton, WeakBox.newt]
      congr 1
      exact sum_congr rfl fun i _ => by rw [ih (k - i) (by omega)]

/-- `newton p 2 = (p₁² - p₂)/2` and `newton p 3 = (p₁³ - 3 p₁ p₂ + 2 p₃)/6`. -/
theorem newton_two_three (p : ℕ → ℝ) : newton p 2 = (p 1 ^ 2 - p 2) / 2 ∧
    newton p 3 = (p 1 ^ 3 - 3 * p 1 * p 2 + 2 * p 3) / 6 := by
  rw [newton_eq, newton_eq]; exact ⟨WeakBox.newt_two p, WeakBox.newt_three p⟩

/-- The constant `A = (2q)^(q+1) · 3 · 9^B · (q+1)^(q+2)` of the weak test. -/
def constA (q B : ℕ) : ℝ := (2 * (q : ℝ)) ^ (q + 1) * (3 * 9 ^ B * ((q : ℝ) + 1) ^ (q + 2))

/-! Standing assumptions: `G` is a compact second countable topological group with its Borel
sets, `ρ : G → U(N)` is a continuous homomorphism, `dU` is a left invariant probability measure
on `G` (so `dU` is the Haar measure), and `β ≥ 0`. -/

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {N : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin N) ℂ} (hρ : Continuous ρ)
  {dU : Measure G} [IsProbabilityMeasure dU] {β : ℝ} (hβ : 0 ≤ β)

section Bridge

lemma finRotate_val (n : ℕ) (a : Fin n) : ((finRotate n a : Fin n) : ℕ) = (a + 1) % n := by
  cases n with
  | zero => exact a.elim0
  | succ k => rw [finRotate_succ_apply, Fin.val_add, Fin.val_one', Nat.add_mod_mod]

omit [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [BorelSpace G] [IsProbabilityMeasure dU] in
/-- `Z` is the partition function of `transfer/Wilson.lean`. -/
lemma Z_eq (n : Fin 4 → ℕ) : Z ρ dU β n = YangMills.Transfer.wilsonZ ρ dU β n := by
  have h1 : ∀ (μ : Fin 4) (x : Site n), next μ x = YangMills.Transfer.shift μ x := by
    intro μ x
    funext i
    apply Fin.ext
    by_cases h : i = μ
    · subst h
      simp only [next, if_true, YangMills.Transfer.shift, Function.update_self, finRotate_val]
    · simp only [next, if_neg h, YangMills.Transfer.shift, Function.update_of_ne h]
  unfold Z YangMills.Transfer.wilsonZ
  congr 1
  funext U
  simp only [wilsonAction, plaquette, h1, YangMills.Transfer.plaq, YangMills.Transfer.chi, neg_mul]

end Bridge

include hρ hβ

lemma Z_pos (n : Fin 4 → ℕ) : 0 < Z ρ dU β n := by
  rw [Z_eq]; exact YangMills.Transfer.wilsonZ_pos ρ hρ dU β hβ n

/-- The four directions are equivalent. -/
theorem Z_symm (σ : Equiv.Perm (Fin 4)) (n : Fin 4 → ℕ) : Z ρ dU β (n ∘ σ) = Z ρ dU β n := by
  rw [Z_eq, Z_eq]; exact YangMills.Transfer.wilsonZ_symm ρ hρ dU β hβ σ n

omit [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [BorelSpace G] [IsProbabilityMeasure dU] hρ hβ in
/-- The weights are unique. -/
theorem weights_unique {w : Fin 3 → ℕ} {x y : ℕ → ℝ}
    (hx : IsTransferWeights ρ dU β w x) (hy : IsTransferWeights ρ dU β w y) : x = y :=
  unique_of_power_sums hx.nonneg hx.decreasing hx.summable hy.nonneg hy.decreasing hy.summable
    fun a ha => (hx.trace a ha).tsum_eq.trans (hy.trace a ha).tsum_eq.symm

variable [dU.IsMulLeftInvariant]

/-- The weights exist, for all transverse sides. -/
theorem weights_exist (w : Fin 3 → ℕ) : ∃ x, IsTransferWeights ρ dU β w x := by
  obtain ⟨q, q0, qs, hq⟩ :=
    YangMills.Transfer.wilson_rect ρ hρ dU β hβ 0 (Matrix.vecCons 0 w)
  obtain ⟨x, x0, xa, xs, hx⟩ := exists_reorder q0 qs
  refine ⟨x, x0, xa, xs, fun T hT => hx T _ hT ?_⟩
  have e : Function.update (Matrix.vecCons 0 w : Fin 4 → ℕ) 0 T = Matrix.vecCons T w := by
    funext i
    refine Fin.cases ?_ (fun j => ?_) i
    · simp
    · simp [Function.update_of_ne (Fin.succ_ne_zero j)]
  have h := hq T hT
  rwa [e, ← Z_eq] at h

/-! ## 3. The boxes with sides in multiples of `m` form the abstract families -/

lemma weights_spec (w : Fin 3 → ℕ) : IsTransferWeights ρ dU β w (weights ρ dU β w) :=
  Classical.epsilon_spec (weights_exist hρ hβ w)

omit hρ hβ in
lemma cons_mul (m a : ℕ) (w : Fin 3 → ℕ) :
    (fun i => (Matrix.vecCons a w : Fin 4 → ℕ) i * m) =
      Matrix.vecCons (a * m) fun j => w j * m := by
  funext i; refine Fin.cases ?_ (fun j => ?_) i <;> simp

lemma trace_mul {m : ℕ} (hm : 1 ≤ m) (a : ℕ) (w : Fin 3 → ℕ) (ha : 1 ≤ a) :
    Z ρ dU β (fun i => (Matrix.vecCons a w : Fin 4 → ℕ) i * m) =
      ∑' i, (weights ρ dU β (fun j => w j * m) i ^ m) ^ a := by
  rw [cons_mul, ← ((weights_spec hρ hβ _).trace (a * m) (Nat.mul_pos ha hm)).tsum_eq]
  refine tsum_congr fun i => ?_
  rw [← pow_mul, mul_comm m a]

/-- The Wilson boxes with sides `a μ * m` satisfy the axioms of `threshold/YMThreshold.lean`. -/
def boxT (m : ℕ) (hm : 1 ≤ m) : Threshold.BoxFamily where
  Z a := Z ρ dU β fun i => a i * m
  symm σ a := Z_symm hρ hβ σ fun i => a i * m
  pos _ _ := Z_pos hρ hβ _
  x w i := weights ρ dU β (fun j => w j * m) i ^ m
  nonneg w _ i := pow_nonneg ((weights_spec hρ hβ _).nonneg i) m
  summable w _ := ((weights_spec hρ hβ _).trace m hm).summable
  anti w _ i j hij := pow_le_pow_left₀ ((weights_spec hρ hβ _).nonneg j)
    ((weights_spec hρ hβ _).decreasing hij) m
  trace a w ha _ := trace_mul hρ hβ hm a w ha

/-- The Wilson boxes with sides `a μ * m` satisfy the axioms of `weak-test/YMWeakBox.lean`. -/
def boxW (m : ℕ) (hm : 1 ≤ m) : WeakBox.BoxFamily where
  Z a := Z ρ dU β fun i => a i * m
  symm σ a := Z_symm hρ hβ σ fun i => a i * m
  pos _ _ := Z_pos hρ hβ _
  x w i := weights ρ dU β (fun j => w j * m) i ^ m
  nonneg w _ i := pow_nonneg ((weights_spec hρ hβ _).nonneg i) m
  summable w _ := ((weights_spec hρ hβ _).trace m hm).summable
  anti w _ i j hij := pow_le_pow_left₀ ((weights_spec hρ hβ _).nonneg j)
    ((weights_spec hρ hβ _).decreasing hij) m
  trace a w ha _ := trace_mul hρ hβ hm a w ha

/-! ## 4. The theorems -/

/-- The first weight is positive. -/
theorem first_weight_pos {w : Fin 3 → ℕ} {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x) :
    0 < x 0 := by
  by_contra hcon
  have hz : ∀ i, x i = 0 := fun i =>
    le_antisymm ((hx.decreasing (Nat.zero_le i)).trans (not_lt.mp hcon)) (hx.nonneg i)
  have h1 := hx.trace 1 le_rfl
  simp only [hz, pow_one] at h1
  exact absurd (h1.unique hasSum_zero) (Z_pos hρ hβ _).ne'

/-- The tail of the abstract family, written with ratios of weights. -/
lemma tail_ratio {w : Fin 3 → ℕ} {x : ℕ → ℝ} {T : ℕ} (hT : 1 ≤ T)
    (hx : IsTransferWeights ρ dU β w x) {c : ℝ}
    (h : (boxT hρ hβ (dU := dU) 1 le_rfl).t T w ≤ c) :
    Summable (fun i => (x (i + 1) / x 0) ^ T) ∧ ∑' i, (x (i + 1) / x 0) ^ T ≤ c := by
  simp only [Threshold.BoxFamily.t, boxT, mul_one, pow_one] at h
  rw [weights_unique (weights_spec hρ hβ _) hx] at h
  have hs : Summable fun i => x (i + 1) ^ T := (summable_nat_add_iff 1).mpr (hx.trace T hT).summable
  simp only [div_pow]
  exact ⟨hs.div_const _, by rwa [tsum_div_const]⟩

/-- **Theorem 1 (test on one pair of boxes).**  Suppose that at one integer `L ≥ 1`

  `2 log Z(L, 2L, 2L, 2L) - log Z(2L, 2L, 2L, 2L) ≤ 1/46`.

Then for every `k`, on the box with transverse sides `2^(k+1) L`, every weight after the first
is at most `exp(-0.0109/L)` times the first.  The bound does not depend on `k`. -/
theorem gap_of_one_box {L : ℕ} (hL : 1 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46)
    (k : ℕ) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β (fun _ => 2 ^ (k + 1) * L) x)
    {i : ℕ} (hi : 1 ≤ i) :
    x i ≤ Real.exp (-0.0109 / L) * x 0 := by
  have h := Threshold.BoxFamily.gap_P (F := boxT hρ hβ (dU := dU) 1 le_rfl) hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test) k
  simp only [boxT, mul_one, pow_one] at h
  rw [weights_unique (weights_spec hρ hβ _) hx] at h
  refine (hx.decreasing hi).trans (h.trans (le_of_eq ?_))
  norm_num

/-- **Theorem 1, sum over all higher weights.**  Under the same test, for every `k` and every
time `T ≥ 2^k L`, on the box with transverse sides `2^(k+1) L` the sum over all weights after the
first of `(x i / x 0) ^ T` converges and is at most `0.9891^(2^k) / 90`. -/
theorem tail_of_one_box {L : ℕ} (hL : 1 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46)
    (k : ℕ) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β (fun _ => 2 ^ (k + 1) * L) x)
    {T : ℕ} (hT : 2 ^ k * L ≤ T) :
    Summable (fun i => (x (i + 1) / x 0) ^ T) ∧
      ∑' i, (x (i + 1) / x 0) ^ T ≤ 0.9891 ^ 2 ^ k / 90 := by
  have hN : 1 ≤ 2 ^ k * L := Nat.mul_pos (by positivity) hL
  have h := Threshold.BoxFamily.threshold_P (F := boxT hρ hβ (dU := dU) 1 le_rfl) hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)
  have h0 : 0 ≤ (boxT hρ hβ (dU := dU) 1 le_rfl).t L (fun _ => 2 * L) :=
    Threshold.BoxFamily.t_nonneg fun _ => show 1 ≤ 2 * L by omega
  have h1 := (Threshold.BoxFamily.t_anti hN hT fun _ => Nat.mul_pos (by positivity) hL).trans
    (h.2 k).1
  have h2 : (90 * (boxT hρ hβ (dU := dU) 1 le_rfl).t L (fun _ => 2 * L)) ^ 2 ^ k / 90 ≤
      0.9891 ^ 2 ^ k / 90 := by
    have := h.1
    refine div_le_div_of_nonneg_right (pow_le_pow_left₀ (by positivity) ?_ _) (by norm_num)
    norm_num at this ⊢; linarith
  exact tail_ratio hρ hβ (hN.trans hT) hx (h1.trans h2)

/-- **Theorem 1, all shapes.**  Under the test of Theorem 1 the same bound holds on every box
whose transverse sides `w 0, w 1, w 2` are at least `2L` and differ from each other by a factor
of at most two.  (The sides need not be multiples of `L`.) -/
theorem gap_all_shapes {L : ℕ} (hL : 1 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46)
    {w : Fin 3 → ℕ} (h1 : ∀ j, 2 * L ≤ w j) (h2 : ∀ i j, w i ≤ 2 * w j)
    {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x) {i : ℕ} (hi : 1 ≤ i) :
    x i ≤ Real.exp (-0.0109 / L) * x 0 := by
  have h := Threshold.BoxFamily.gap_shapes (F := boxT hρ hβ (dU := dU) 1 le_rfl) hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test) h1 h2
  simp only [boxT, mul_one, pow_one] at h
  rw [weights_unique (weights_spec hρ hβ _) hx] at h
  refine (hx.decreasing hi).trans (h.trans (le_of_eq ?_))
  norm_num

/-- **Theorem 1, all shapes, sum over all higher weights.**  Under the same test, if all
transverse sides lie between `2^(k+1) L` and `2^(k+3) L` and `T ≥ 2^(k+1) L`, then the sum over
all weights after the first of `(x i / x 0) ^ T` is at most `0.9891^(2^(k+1))`. -/
theorem tail_all_shapes {L : ℕ} (hL : 1 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46)
    (k : ℕ) {w : Fin 3 → ℕ} (hw : ∀ j, 2 ^ (k + 1) * L ≤ w j ∧ w j ≤ 2 ^ (k + 3) * L)
    {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x) {T : ℕ} (hT : 2 ^ (k + 1) * L ≤ T) :
    Summable (fun i => (x (i + 1) / x 0) ^ T) ∧
      ∑' i, (x (i + 1) / x 0) ^ T ≤ 0.9891 ^ 2 ^ (k + 1) := by
  have hN : 1 ≤ 2 ^ (k + 1) * L := Nat.mul_pos (by positivity) hL
  have h := Threshold.BoxFamily.t_of_P (F := boxT hρ hβ (dU := dU) 1 le_rfl) hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)
  have h0 : 0 ≤ (boxT hρ hβ (dU := dU) 1 le_rfl).t L (fun _ => 2 * L) :=
    Threshold.BoxFamily.t_nonneg fun _ => show 1 ≤ 2 * L by omega
  have h1 := (Threshold.BoxFamily.t_anti hN hT fun j => hN.trans (hw j).1).trans
    (Threshold.BoxFamily.shapes hL (h.trans (by norm_num)) k hw)
  refine tail_ratio hρ hβ (hN.trans hT) hx (h1.trans (pow_le_pow_left₀ (by positivity) ?_ _))
  norm_num at h ⊢; linarith

/-- **Theorem 2 (test on two cubes).**  The same conclusion if at one integer `L ≥ 1`

  `16 log Z(L, L, L, L) - log Z(2L, 2L, 2L, 2L) ≤ 1/46`. -/
theorem gap_of_two_cubes {L : ℕ} (hL : 1 ≤ L)
    (test : 16 * Real.log (Z ρ dU β ![L, L, L, L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46)
    (k : ℕ) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β (fun _ => 2 ^ (k + 1) * L) x)
    {i : ℕ} (hi : 1 ≤ i) :
    x i ≤ Real.exp (-0.0109 / L) * x 0 := by
  refine gap_of_one_box hρ hβ hL ?_ k hx hi
  have h := Threshold.BoxFamily.P_le_D (F := boxT hρ hβ (dU := dU) 1 le_rfl) hL
  simp only [Threshold.BoxFamily.P, Threshold.BoxFamily.D, boxT, mul_one] at h
  exact h.trans test

/-- **Theorem 3 (the weaker test with `q` levels).**  Fix `q ≥ 1`, a unit of length `m ≥ 1`,
an integer `B ≥ q + (q+1)^(q+1) - 1` and `η` with `A^6 η < 1`, `A = constA q B`.  Suppose that for
the `B^3` choices of `w ∈ {1, …, B}^3`, with `p c = Z(c m, w 0 m, w 1 m, w 2 m)`,

  `newton p (q+1) ≤ (2q)^(-(q+1)) η (p 1)^(q+1)`.

(The left side is a polynomial in `p 1, …, p (q+1)`: it is the sum of the products of `q+1`
different terms of `p 1 = ∑ x i ^ m`.)  Then for every `k` and every such `w`, on the box with
transverse sides `2^k w j m`, at most `q` weights exceed `(A^6 η)^(1/(q m))` times the first.
The bound does not depend on `k`. -/
theorem gap_of_weak_test {q B m : ℕ} (hq : 1 ≤ q) (hB : q + (q + 1) ^ (q + 1) ≤ B + 1)
    (hm : 1 ≤ m) {η : ℝ} (hη : constA q B ^ 6 * η < 1)
    (test : ∀ w : Fin 3 → ℕ, (∀ j, 1 ≤ w j ∧ w j ≤ B) →
      newton (fun c => Z ρ dU β (Matrix.vecCons (c * m) fun j => w j * m)) (q + 1) ≤
        ((2 * (q : ℝ)) ^ (q + 1))⁻¹ * η *
          Z ρ dU β (Matrix.vecCons m fun j => w j * m) ^ (q + 1))
    (k : ℕ) (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j ∧ w j ≤ B)
    {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β (fun j => 2 ^ k * w j * m) x)
    {i : ℕ} (hi : q ≤ i) :
    x i ≤ (constA q B ^ 6 * η) ^ (1 / ((q : ℝ) * m)) * x 0 := by
  let F := boxW hρ hβ (dU := dU) m hm
  have hT : F.Test q B η := by
    refine F.test_of_partition_functions hq hη fun v hv => ?_
    have h1 := test v hv
    have hc : ∀ c, F.Z (Matrix.vecCons c v) = Z ρ dU β (Matrix.vecCons (c * m) fun j => v j * m) :=
      fun c => congrArg (Z ρ dU β) (cons_mul m c v)
    unfold WeakBox.BoxFamily.r
    simp only [hc, one_mul]
    rw [← newton_eq, div_le_iff₀ (pow_pos (Z_pos hρ hβ _) _)]
    exact h1
  have h : weights ρ dU β (fun j => 2 ^ k * w j * m) q ≤
      (constA q B ^ 6 * η) ^ (1 / ((q : ℝ) * m)) * weights ρ dU β (fun j => 2 ^ k * w j * m) 0 :=
    F.weak_test_gap hq hB hη hT m hm (fun v => weights ρ dU β fun j => v j * m)
      (fun v i => (weights_spec hρ hβ _).nonneg i) (fun v _ i => rfl) k w hw
  rw [weights_unique (weights_spec hρ hβ _) hx] at h
  exact (hx.decreasing hi).trans h

/-! ## 5. Checks: the test holds for small `β`, and the hypotheses hold for `SU(N)` -/

omit [MeasurableSpace G] [BorelSpace G] [SecondCountableTopology G] [CompactSpace G] hβ in
lemma action_cont (n : Fin 4 → ℕ) :
    Continuous fun U : Links G n => Real.exp (-wilsonAction ρ β U) := by
  have h1 : Continuous fun g : G => (Matrix.trace (ρ g : Matrix (Fin N) (Fin N) ℂ)).re :=
    Complex.continuous_re.comp (continuous_subtype_val.comp hρ).matrix_trace
  have h2 : ∀ (x : Site n) (μ ν : Fin 4), Continuous fun U : Links G n => plaquette U x μ ν := by
    intro x μ ν; unfold plaquette; fun_prop
  refine Real.continuous_exp.comp (Continuous.neg (continuous_const.mul ?_))
  exact continuous_finsetSum _ fun x _ => continuous_finsetSum _ fun μ _ =>
    continuous_finsetSum _ fun ν _ =>
      continuous_const.sub ((h1.comp (h2 x μ ν)).div_const _)

omit [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G] [SecondCountableTopology G]
  [MeasurableSpace G] [BorelSpace G] hρ hβ in
/-- Each plaquette term lies in `[0, 2]`. -/
lemma term_bounds (g : G) :
    0 ≤ 1 - (Matrix.trace (ρ g : Matrix (Fin N) (Fin N) ℂ)).re / N ∧
    1 - (Matrix.trace (ρ g : Matrix (Fin N) (Fin N) ℂ)).re / N ≤ 2 := by
  have h1 : |(Matrix.trace (ρ g : Matrix (Fin N) (Fin N) ℂ)).re| ≤ N := by
    refine (Complex.abs_re_le_norm _).trans ((norm_sum_le _ _).trans ?_)
    refine (sum_le_sum fun i _ => entry_norm_bound_of_unitary (ρ g).2 i i).trans ?_
    simp
  have h2 : |(Matrix.trace (ρ g : Matrix (Fin N) (Fin N) ℂ)).re / N| ≤ 1 := by
    rw [abs_div, Nat.abs_cast]; exact div_le_one_of_le₀ h1 (Nat.cast_nonneg N)
  have h3 := abs_le.mp h2
  constructor <;> linarith [h3.1, h3.2]

omit [dU.IsMulLeftInvariant] in
/-- `-12 β n₀n₁n₂n₃ ≤ log Z ≤ 0`. -/
lemma log_Z_bounds (n : Fin 4 → ℕ) :
    -(12 * β * ∏ μ, (n μ : ℝ)) ≤ Real.log (Z ρ dU β n) ∧ Real.log (Z ρ dU β n) ≤ 0 := by
  have hS : ∀ U : Links G n, 0 ≤ wilsonAction ρ β U ∧
      wilsonAction ρ β U ≤ 12 * β * ∏ μ, (n μ : ℝ) := by
    intro U
    refine ⟨mul_nonneg hβ (sum_nonneg fun x _ => sum_nonneg fun μ _ => sum_nonneg fun ν _ =>
      (term_bounds _).1), ?_⟩
    have h1 : ∑ x : Site n, ∑ μ : Fin 4, ∑ ν ∈ Ioi μ,
        (1 - (Matrix.trace (ρ (plaquette U x μ ν) : Matrix (Fin N) (Fin N) ℂ)).re / N) ≤
        ∑ _x : Site n, ∑ μ : Fin 4, ∑ _ν ∈ Ioi μ, (2 : ℝ) :=
      sum_le_sum fun x _ => sum_le_sum fun μ _ => sum_le_sum fun ν _ => (term_bounds _).2
    have h2 : ∑ _x : Site n, ∑ μ : Fin 4, ∑ _ν ∈ Ioi μ, (2 : ℝ) = 12 * ∏ μ, (n μ : ℝ) := by
      have h3 : ∑ μ : Fin 4, ∑ _ν ∈ Ioi μ, (2 : ℝ) = 12 := by
        simp [Fin.sum_univ_four, Fin.card_Ioi]; norm_num
      rw [h3, sum_const, card_univ, Fintype.card_pi, nsmul_eq_mul]
      push_cast [Fintype.card_fin]; ring
    calc _ ≤ β * (12 * ∏ μ, (n μ : ℝ)) := mul_le_mul_of_nonneg_left (h1.trans h2.le) hβ
      _ = _ := by ring
  have hint := YangMills.Transfer.integrable_of_cont (Measure.pi fun _ : Site n × Fin 4 => dU)
    (action_cont (ρ := ρ) (β := β) hρ n)
  have hZ := Z_pos (dU := dU) hρ hβ n
  constructor
  · rw [← Real.exp_le_exp, Real.exp_log hZ]
    have h := integral_mono (integrable_const _) hint
      fun U => Real.exp_le_exp.mpr (neg_le_neg (hS U).2)
    simpa using h
  · refine Real.log_nonpos hZ.le ?_
    have h := integral_mono hint (integrable_const (1 : ℝ))
      fun U => Real.exp_le_one_iff.mpr (neg_nonpos.mpr (hS U).1)
    simpa using h

/-- **Check.**  For `0 ≤ β ≤ 1/8832` the test of Theorem 1 holds at `L = 1`, so the gap holds on
all boxes with transverse sides `2^(k+1)`, with no hypothesis left.  (This is a very small part
of the strong coupling region, where a gap is classical.) -/
theorem small_beta_gap (hβ' : β ≤ 1 / 8832) (k : ℕ) {x : ℕ → ℝ}
    (hx : IsTransferWeights ρ dU β (fun _ => 2 ^ (k + 1)) x) {i : ℕ} (hi : 1 ≤ i) :
    x i ≤ Real.exp (-0.0109) * x 0 := by
  have h1 := (log_Z_bounds (dU := dU) hρ hβ ![1, 2 * 1, 2 * 1, 2 * 1]).2
  have h2 := (log_Z_bounds (dU := dU) hρ hβ ![2 * 1, 2 * 1, 2 * 1, 2 * 1]).1
  have h3 : ∏ μ, ((![2 * 1, 2 * 1, 2 * 1, 2 * 1] : Fin 4 → ℕ) μ : ℝ) = 16 := by
    simp [Fin.prod_univ_four]; norm_num
  rw [h3] at h2
  have h := gap_of_one_box (dU := dU) hρ hβ le_rfl (by linarith) k (by simpa using hx) hi
  simpa using h

end

/-! ### The group `SU(N)` with its Haar measure -/

section SUN

variable (N : ℕ)

/-- `SU(N)`. -/
abbrev SU := Matrix.specialUnitaryGroup (Fin N) ℂ

/-- The defining representation of `SU(N)`. -/
def SU.incl : SU N →* Matrix.unitaryGroup (Fin N) ℂ :=
  Submonoid.inclusion Matrix.specialUnitaryGroup_le_unitaryGroup

lemma SU.incl_cont : Continuous (SU.incl N) :=
  Continuous.subtype_mk continuous_subtype_val _

instance : IsTopologicalGroup (SU N) where
  continuous_inv := Continuous.subtype_mk (continuous_star.comp continuous_subtype_val) _

instance : SecondCountableTopology (SU N) :=
  haveI : SecondCountableTopology (Matrix (Fin N) (Fin N) ℂ) :=
    inferInstanceAs (SecondCountableTopology (Fin N → Fin N → ℂ))
  inferInstance

instance : CompactSpace (SU N) := by
  rw [← isCompact_iff_compactSpace]
  have hK : IsCompact (Set.univ.pi fun _ : Fin N => Set.univ.pi fun _ : Fin N =>
      Metric.closedBall (0 : ℂ) 1) :=
    isCompact_univ_pi fun _ => isCompact_univ_pi fun _ => isCompact_closedBall _ _
  refine IsCompact.of_isClosed_subset (X := Matrix (Fin N) (Fin N) ℂ) hK ?_ ?_
  · have h : ((Matrix.specialUnitaryGroup (Fin N) ℂ : Submonoid _) :
        Set (Matrix (Fin N) (Fin N) ℂ)) = {A | A * star A = 1} ∩ {A | A.det = 1} := by
      ext A
      simp only [SetLike.mem_coe, Matrix.mem_specialUnitaryGroup_iff, Matrix.mem_unitaryGroup_iff,
        Set.mem_inter_iff, Set.mem_setOf_eq]
    rw [h]
    exact (isClosed_eq (continuous_id.mul continuous_star) continuous_const).inter
      (isClosed_eq (Continuous.matrix_det continuous_id) continuous_const)
  · intro A hA i _ j _
    rw [mem_closedBall_zero_iff]
    exact entry_norm_bound_of_unitary (Matrix.mem_specialUnitaryGroup_iff.mp hA).1 i j

instance : MeasurableSpace (SU N) := borel _
instance : BorelSpace (SU N) := ⟨rfl⟩

/-- The Haar measure of `SU(N)` with total mass one. -/
def SU.haar : Measure (SU N) := Measure.haarMeasure ⊤

instance : IsProbabilityMeasure (SU.haar N) :=
  ⟨by simpa [SU.haar] using Measure.haarMeasure_self (K₀ := (⊤ : TopologicalSpace.PositiveCompacts (SU N)))⟩

instance : (SU.haar N).IsMulLeftInvariant := by unfold SU.haar; infer_instance

/-- **Theorem 1 for `SU(N)`** with the usual Wilson action. -/
theorem gap_SU {β : ℝ} (hβ : 0 ≤ β) {L : ℕ} (hL : 1 ≤ L)
    (test : 2 * Real.log (Z (SU.incl N) (SU.haar N) β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z (SU.incl N) (SU.haar N) β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46) (k : ℕ) :
    ∃ x, IsTransferWeights (SU.incl N) (SU.haar N) β (fun _ => 2 ^ (k + 1) * L) x ∧
      ∀ i, 1 ≤ i → x i ≤ Real.exp (-0.0109 / L) * x 0 := by
  obtain ⟨x, hx⟩ := weights_exist (dU := SU.haar N) (SU.incl_cont N) hβ fun _ => 2 ^ (k + 1) * L
  exact ⟨x, hx, fun i hi => gap_of_one_box (SU.incl_cont N) hβ hL test k hx hi⟩

/-- **`SU(2)`** with its defining representation, Haar measure and the usual Wilson action: under
the test at one `L`, on every box with transverse sides at least `2L` and within a factor two of
each other, all weights after the first are at most `exp(-0.0109/L)` times the first. -/
theorem gap_SU2 {β : ℝ} (hβ : 0 ≤ β) {L : ℕ} (hL : 1 ≤ L)
    (test : 2 * Real.log (Z (SU.incl 2) (SU.haar 2) β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z (SU.incl 2) (SU.haar 2) β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46)
    {w : Fin 3 → ℕ} (h1 : ∀ j, 2 * L ≤ w j) (h2 : ∀ i j, w i ≤ 2 * w j) :
    ∃ x, IsTransferWeights (SU.incl 2) (SU.haar 2) β w x ∧
      ∀ i, 1 ≤ i → x i ≤ Real.exp (-0.0109 / L) * x 0 := by
  obtain ⟨x, hx⟩ := weights_exist (dU := SU.haar 2) (SU.incl_cont 2) hβ w
  exact ⟨x, hx, fun i hi => gap_all_shapes (SU.incl_cont 2) hβ hL test h1 h2 hx hi⟩

end SUN

end QV.LatticeGauge

#print axioms QV.LatticeGauge.weights_exist
#print axioms QV.LatticeGauge.weights_unique
#print axioms QV.LatticeGauge.gap_of_one_box
#print axioms QV.LatticeGauge.tail_of_one_box
#print axioms QV.LatticeGauge.gap_all_shapes
#print axioms QV.LatticeGauge.tail_all_shapes
#print axioms QV.LatticeGauge.gap_of_two_cubes
#print axioms QV.LatticeGauge.gap_of_weak_test
#print axioms QV.LatticeGauge.small_beta_gap
#print axioms QV.LatticeGauge.gap_SU
#print axioms QV.LatticeGauge.gap_SU2
