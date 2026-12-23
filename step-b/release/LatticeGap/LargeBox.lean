import LatticeGap.OneBox
import LatticeGap.Wilson58

/-!
# The threshold `0.058` on a very large box, with the rate `0.07/L`

`one_box_058` has the rate `0.01/L`: it uses the closed form of `Growth.lean` once, with constants
for `L ≥ 256`, and tables for smaller `L`.  On a large box the closed form can be used several times:
once the box has grown from `k L` to `k' L`, the number `r` is smaller, the constant `C` in `Data`
may be taken smaller, and the rate grows.
Seven stages, at the sizes `L, 2L, 3L, 5L, 8L, 14L, 25L`, give `0.07/L` for every `L ≥ 10^6`.

This is what the passage to the continuum needs: there `L = R₀/a` tends to infinity.
-/

namespace QV.Growth

open Real Finset QV.Threshold QV.Threshold.BoxFamily

variable {F : BoxFamily} {L : ℕ}

/-- One stage: the closed form with rate `δ/L`, started at the size `k L`. -/
theorem stage_all {ζ b C δ y : ℝ} {L0 k : ℕ} (D : Data ζ b C) (hδ : 0 ≤ δ) (hL0 : 1 ≤ L0)
    (hL : L0 ≤ L) (hk : 1 ≤ k) (h0 : ζ ≤ δ * k + 3 * C) (hy : δ * k + 3 * C * (1 + 1 / L0) ≤ y)
    (h : Inv F L (k * L) (exp (-y))) :
    ∀ s : ℕ, k * L ≤ s → Inv F L s (exp (-(δ / L * s + 3 * C * (1 + 1 / s)))) := by
  have p0 : (0 : ℝ) < L0 := by exact_mod_cast hL0
  have p1 : (L0 : ℝ) ≤ L := by exact_mod_cast hL
  have pL : (0 : ℝ) < L := p0.trans_le p1
  have hkL : L ≤ k * L := Nat.le_mul_of_pos_left L hk
  have hC := D.hC
  have e : δ / L * ((k * L : ℕ) : ℝ) = δ * k := by push_cast; field_simp
  have h2 : 1 / ((k * L : ℕ) : ℝ) ≤ 1 / L0 :=
    one_div_le_one_div_of_le p0 (p1.trans (by exact_mod_cast hkL))
  have h3 := mul_le_mul_of_nonneg_left h2 (show 0 ≤ 3 * C by linarith)
  have h4 : 0 ≤ 3 * C * (1 / ((k * L : ℕ) : ℝ)) := by positivity
  have h5 : 0 ≤ δ * k := by positivity
  refine closed D (div_nonneg hδ pL.le) (hL0.trans hL) hkL (by rw [e]; exact h0) ?_
  rw [e]
  exact h.mono (exp_pos _).le (exp_le_exp.mpr (by linarith)) (exp_le_one_iff.mpr (by linarith))

/-- From the size `k L` to the size `k' L`. -/
theorem next_stage {ζ b C δ y y' : ℝ} {L0 k k' : ℕ} (D : Data ζ b C) (hδ : 0 ≤ δ) (hL0 : 1 ≤ L0)
    (hL : L0 ≤ L) (hk : 1 ≤ k) (hk' : k ≤ k') (h0 : ζ ≤ δ * k + 3 * C)
    (hy : δ * k + 3 * C * (1 + 1 / L0) ≤ y) (h1 : 0 ≤ y') (h2 : y' ≤ δ * k' + 3 * C)
    (h : Inv F L (k * L) (exp (-y))) : Inv F L (k' * L) (exp (-y')) := by
  have pL : (0 : ℝ) < L := by exact_mod_cast hL0.trans hL
  have hC := D.hC
  have e : δ / L * ((k' * L : ℕ) : ℝ) = δ * k' := by push_cast; field_simp
  have i := stage_all D hδ hL0 hL hk h0 hy h (k' * L) (Nat.mul_le_mul_right L hk')
  rw [e] at i
  have h4 : 0 ≤ 3 * C * (1 / ((k' * L : ℕ) : ℝ)) := by positivity
  exact i.mono (exp_pos _).le (exp_le_exp.mpr (by linarith)) (exp_le_one_iff.mpr (by linarith))

/-- `concl_of_inv` for any `c > 0`, without the factor `1/30` in the bound for the sum. -/
theorem gap_of_inv {c m : ℝ} (hL : 1 ≤ L) {s0 : ℕ} (hs0 : L ≤ s0) (hm : 0 ≤ m) (hc : 0 < c)
    (h : ∀ s : ℕ, s0 ≤ s → Inv F L s (exp (-(m * s + c * (1 + 1 / s))))) :
    (∀ w : Fin 3 → ℕ, (∀ j, 2 * L ≤ w j) → F.x w 1 ≤ exp (-m) * F.x w 0) ∧
    ∀ (w : Fin 3 → ℕ) (n : ℕ), (∀ j, 2 * L ≤ w j) → s0 ≤ n → (∀ j, w j ≤ 2 * n) →
      F.t n w ≤ exp (-(m * n)) := by
  have key : ∀ (w : Fin 3 → ℕ) (n : ℕ), (∀ j, 2 * L ≤ w j) → s0 ≤ n → (∀ j, w j ≤ 2 * n) →
      F.t n w ≤ exp (-(m * n)) := by
    intro w n w1 hn w2
    have hn1 : 1 ≤ n := (hL.trans hs0).trans hn
    have e1 : 0 ≤ c * (1 / (n : ℝ)) := by positivity
    have e2 : 0 ≤ m * (n : ℝ) := by positivity
    have h1 := tail_le hn1 (fun j => by have := w1 j; omega) (exp_pos _).le
      (lt_of_lt_of_eq (exp_lt_exp.mpr (show _ < (0 : ℝ) by linarith)) exp_zero) (h n hn w w1 w2)
    exact h1.trans (exp_le_exp.mpr (by linarith))
  refine ⟨fun w w1 => ?_, key⟩
  have wp : ∀ j, 1 ≤ w j := fun j => by have := w1 j; omega
  have w3 : ∀ j, w j ≤ w 0 + w 1 + w 2 := by
    intro j; fin_cases j <;> simp <;> omega
  have h1 := key w (s0 + (w 0 + w 1 + w 2)) w1 (by omega) (fun j => by have := w3 j; omega)
  obtain ⟨n, hn⟩ : ∃ n, n = s0 + (w 0 + w 1 + w 2) := ⟨_, rfl⟩
  rw [← hn] at h1
  have hn1 : 1 ≤ n := by omega
  have h2 : rat F w 0 ≤ exp (-m) := by
    refine le_of_pow_le_pow_left₀ (n := n) (by omega) (exp_pos _).le
      ((rat_pow_le hn1 wp 0).trans (h1.trans ?_))
    rw [← exp_nat_mul, show (n : ℝ) * -m = -(m * n) by ring]
  rw [rat, div_le_iff₀ (lead_pos wp)] at h2
  exact h2

/-! ## The constants of the seven stages -/

lemma E1 : Data 3.51023 0.0298901 1.158922 := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma E2 : Data 3.54378 0.0289039 1.1544 := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma E3 : Data 3.58412 0.0277611 1.149138 := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma E5 : Data 3.67531 0.0253416 1.13791 := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma E8 : Data 3.83232 0.0216594 1.120555 := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma E14 : Data 4.18538 0.0152165 1.08915 := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma E25 : Data 4.894 0.0074914 1.048613 := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]

/-- The first six stages: from `P(L) ≤ 0.058` to the size `25 L`. -/
lemma inv_25 (hL : 1000000 ≤ L) (h : F.P L ≤ 0.058) : Inv F L (25 * L) (exp (-4.906775)) := by
  have r1 : (0.0298867 : ℝ) ≤ exp (-3.51033) := by
    apply le_exp_neg <;> norm_num [sum_range_succ, Nat.factorial]
  have i1 : Inv F L (1 * L) (exp (-3.51033)) := by
    rw [one_mul]
    exact (inv_base (by omega) (P_le_phi (r := 0.0298867) (by norm_num) h (by norm_num))).mono
      (by norm_num) r1 (exp_le_one_iff.mpr (by norm_num))
  have i2 : Inv F L (2 * L) (exp (-3.543886)) :=
    next_stage (δ := 0.03356) E1 (by norm_num) (by norm_num) hL (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num) i1
  have i3 : Inv F L (3 * L) (exp (-3.584223)) :=
    next_stage (δ := 0.040341) E2 (by norm_num) (by norm_num) hL (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num) i2
  have i5 : Inv F L (5 * L) (exp (-3.675419)) :=
    next_stage (δ := 0.045601) E3 (by norm_num) (by norm_num) hL (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num) i3
  have i8 : Inv F L (8 * L) (exp (-3.832426)) :=
    next_stage (δ := 0.052337) E5 (by norm_num) (by norm_num) hL (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num) i5
  have i14 : Inv F L (14 * L) (exp (-4.185481)) :=
    next_stage (δ := 0.058844) E8 (by norm_num) (by norm_num) hL (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num) i8
  exact next_stage (δ := 0.065573) E14 (by norm_num) (by norm_num) hL (by norm_num) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) i14

/-- **`P(L) ≤ 0.058` at one `L ≥ 10^6`.**  On every transverse box with sides at least `2L` the second
weight is at most `exp(-0.07/L)` times the first; at every time `n ≥ 25 L` with `2n` at least the
largest side the sum over all higher weights of `(x i / x 0) ^ n` is at most `exp(-0.07 n/L)`. -/
theorem large_box_058 (hL : 1000000 ≤ L) (h : F.P L ≤ 0.058) :
    (∀ w : Fin 3 → ℕ, (∀ j, 2 * L ≤ w j) → F.x w 1 ≤ exp (-(0.07 / L)) * F.x w 0) ∧
    ∀ (w : Fin 3 → ℕ) (n : ℕ), (∀ j, 2 * L ≤ w j) → 25 * L ≤ n → (∀ j, w j ≤ 2 * n) →
      F.t n w ≤ exp (-(0.07 / L * n)) :=
  gap_of_inv (c := 3 * 1.048613) (by omega) (by omega)
    (div_nonneg (by norm_num) (Nat.cast_nonneg _)) (by norm_num)
    (stage_all E25 (by norm_num) (by norm_num) hL (by norm_num) (by norm_num) (by norm_num)
      (inv_25 hL h))

end QV.Growth

namespace QV.LatticeGauge

open MeasureTheory Finset QV.Growth

noncomputable section

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {N : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin N) ℂ} (hρ : Continuous ρ)
  {dU : Measure G} [IsProbabilityMeasure dU] {β : ℝ} (hβ : 0 ≤ β) [dU.IsMulLeftInvariant]

include hρ hβ

/-- **Test on one pair of boxes, threshold `0.058`, one integer `L ≥ 10^6`.**  On every box with
transverse sides at least `2L`, every weight after the first is at most `exp(-0.07/L)` times the
first. -/
theorem gap_of_large_box_058 {L : ℕ} (hL : 1000000 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {i : ℕ} (hi : 1 ≤ i) : x i ≤ Real.exp (-(0.07 / L)) * x 0 := by
  have h1 := (large_box_058 (F := boxT hρ hβ (dU := dU) 1 le_rfl) hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)).1 w hw
  simp only [boxT, mul_one, pow_one] at h1
  rw [weights_unique (weights_spec hρ hβ _) hx] at h1
  exact (hx.decreasing hi).trans h1

/-- **Sum over all higher weights of `(x i / x 0) ^ T`**, `L ≥ 10^6`: for `T ≥ 25 L` and transverse
sides in `[2L, 2T]` it is at most `exp(-0.07 T/L)`. -/
theorem tail_of_large_box_058 {L : ℕ} (hL : 1000000 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {T : ℕ} (hT : 25 * L ≤ T) (hwT : ∀ j, w j ≤ 2 * T) :
    Summable (fun i => (x (i + 1) / x 0) ^ T) ∧
      ∑' i, (x (i + 1) / x 0) ^ T ≤ Real.exp (-(0.07 / L * T)) :=
  tail_ratio hρ hβ (by omega) hx ((large_box_058 (F := boxT hρ hβ (dU := dU) 1 le_rfl) hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)).2 w T hw hT hwT)

end

end QV.LatticeGauge
