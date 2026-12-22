import YMFinal
/-! Referee 1: four consequences that README.md or the comments state but YMFinal.lean does not export.
They compile as written, so they can be pasted at the end of section 5 of YMFinal.lean. -/
namespace QV.LatticeGauge
open MeasureTheory Finset
noncomputable section
variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {N : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin N) ℂ} (hρ : Continuous ρ)
  {dU : Measure G} [IsProbabilityMeasure dU] {β : ℝ} (hβ : 0 ≤ β) [dU.IsMulLeftInvariant]
include hρ hβ

/-- The test on two cubes implies the test of Theorem 1 at the same `L`. -/
theorem test_of_two_cubes {L : ℕ} (hL : 1 ≤ L)
    (test : 16 * Real.log (Z ρ dU β ![L, L, L, L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46) :
    2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46 := by
  have h := Threshold.BoxFamily.P_le_D (F := boxT hρ hβ (dU := dU) 1 le_rfl) hL
  simp only [Threshold.BoxFamily.P, Threshold.BoxFamily.D, boxT, mul_one] at h
  exact h.trans test

omit [dU.IsMulLeftInvariant] in
/-- For `0 ≤ β ≤ 1/8832` the test of Theorem 1 holds at `L = 1`. -/
theorem small_beta_test (hβ' : β ≤ 1 / 8832) :
    2 * Real.log (Z ρ dU β ![1, 2, 2, 2]) - Real.log (Z ρ dU β ![2, 2, 2, 2]) ≤ 1 / 46 := by
  have h1 := (log_Z_bounds (dU := dU) hρ hβ ![1, 2, 2, 2]).2
  have h2 := (log_Z_bounds (dU := dU) hρ hβ ![2, 2, 2, 2]).1
  have h3 : ∏ μ, ((![2, 2, 2, 2] : Fin 4 → ℕ) μ : ℝ) = 16 := by
    simp [Fin.prod_univ_four]; norm_num
  rw [h3] at h2
  linarith

/-- The ratio bound on the wider windows of `tail_all_shapes`. -/
theorem gap_window {L : ℕ} (hL : 1 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46)
    (k : ℕ) {w : Fin 3 → ℕ} (hw : ∀ j, 2 ^ (k + 1) * L ≤ w j ∧ w j ≤ 2 ^ (k + 3) * L)
    {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x) {i : ℕ} (hi : 1 ≤ i) :
    x i ≤ Real.exp (-0.0109 / L) * x 0 := by
  obtain ⟨hs, ht⟩ := tail_all_shapes hρ hβ hL test k hw hx le_rfl
  have h0 := first_weight_pos hρ hβ hx
  have hnn : ∀ j, 0 ≤ x j / x 0 := fun j => div_nonneg (hx.nonneg j) h0.le
  obtain ⟨j, rfl⟩ : ∃ j, i = j + 1 := ⟨i - 1, by omega⟩
  have h1 := (hs.le_tsum j fun l _ => pow_nonneg (hnn _) _).trans ht
  rw [mul_comm, pow_mul] at h1
  have h2 : (x (j + 1) / x 0) ^ L ≤ 0.9891 :=
    le_of_pow_le_pow_left₀ (by positivity) (by norm_num) h1
  have hL0 : (L : ℝ) ≠ 0 := by exact_mod_cast (by omega : L ≠ 0)
  have h3 : (0.9891 : ℝ) ≤ Real.exp (-0.0109 / L) ^ L := by
    rw [← Real.exp_nat_mul, mul_div_cancel₀ _ hL0]
    have := Real.add_one_le_exp (-0.0109 : ℝ)
    norm_num at this ⊢; linarith
  have h4 := le_of_pow_le_pow_left₀ (by omega : L ≠ 0) (Real.exp_pos _).le (h2.trans h3)
  rwa [div_le_iff₀ h0] at h4

/-- The hypotheses of `gap_of_weak_test` can hold (`q = 1`, `B = 4`, `η = 0`, here at `β = 0`). -/
theorem weak_test_at_zero (m : ℕ) (w : Fin 3 → ℕ) :
    newton (fun c => Z ρ dU 0 (Matrix.vecCons (c * m) fun j => w j * m)) 2 = 0 := by
  have h : ∀ n : Fin 4 → ℕ, Z ρ dU 0 n = 1 := fun n => by simp [Z, wilsonAction]
  rw [(newton_two_three _).1]; simp only [h]; norm_num
end
end QV.LatticeGauge
#print axioms QV.LatticeGauge.test_of_two_cubes
#print axioms QV.LatticeGauge.small_beta_test
#print axioms QV.LatticeGauge.gap_window
#print axioms QV.LatticeGauge.weak_test_at_zero
