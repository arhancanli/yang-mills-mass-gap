import LatticeGap.YMFinal

/-!
# Consequences of `YMFinal.lean`

Statements that are used inside proofs of `YMFinal.lean`, or follow from them, written out as
theorems (added by the referee of the statements).  `tail_of_weak_test` is the bound on the sum over
the weights after the first `q`; it completes `gap_of_weak_test`.
-/

namespace QV.LatticeGauge
open MeasureTheory Finset
noncomputable section
/-- The sum over the weights after the first `q`, for the abstract family. -/
theorem WeakBox.BoxFamily.weak_tail (F : WeakBox.BoxFamily) {q B : ℕ} (hq : 1 ≤ q)
    (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {η : ℝ} (hη : WeakBox.cA q B ^ 6 * η < 1)
    (h : F.Test q B η) (k : ℕ) (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j ∧ w j ≤ B) {b : ℕ} (hb : q ≤ b) :
    ∑' i, (F.x (fun j => 2 ^ k * w j) (i + q) ^ 2 ^ k) ^ b ≤
      (WeakBox.cA q B ^ 6)⁻¹ * (WeakBox.cA q B ^ 6 * η) ^ 2 ^ k *
        (F.x (fun j => 2 ^ k * w j) 0 ^ 2 ^ k) ^ b := by
  have h1 := (F.weak_test hq hB hη h k w hw).1
  have hv1 : ∀ j, 1 ≤ (fun j => 2 ^ k * w j : Fin 3 → ℕ) j := fun j =>
    Nat.mul_pos (by positivity) (hw j).1
  have hX0 := F.lead_pos _ hv1
  unfold WeakBox.BoxFamily.R at h1
  rw [div_le_iff₀ (pow_pos hX0 _), pow_mul (F.x _ 0)] at h1
  exact WeakBox.L2_tail (x := fun i => F.x (fun j => 2 ^ k * w j) i ^ 2 ^ k)
    (fun i => pow_nonneg (F.nonneg _ hv1 i) _)
    (WeakBox.summable_pow (F.nonneg _ hv1) (F.summable _ hv1) Nat.one_le_two_pow)
    (fun i j hij => pow_le_pow_left₀ (F.nonneg _ hv1 j) (F.anti _ hv1 hij) _) (pow_pos hX0 _) hq h1 hb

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

/-- **Theorem 3, sum over the weights after the first `q`.**  Under the test of `gap_of_weak_test`, for
every `k`, every `w ∈ {1, …, B}^3` and every `b ≥ q`, on the box with transverse sides `2^k w j m` the
sum over `i ≥ q` of `(x i / x 0) ^ (2^k m b)` converges and is at most `(A^6 η)^(2^k) / A^6`. -/
theorem tail_of_weak_test {q B m : ℕ} (hq : 1 ≤ q) (hB : q + (q + 1) ^ (q + 1) ≤ B + 1)
    (hm : 1 ≤ m) {η : ℝ} (hη : constA q B ^ 6 * η < 1)
    (test : ∀ w : Fin 3 → ℕ, (∀ j, 1 ≤ w j ∧ w j ≤ B) →
      newton (fun c => Z ρ dU β (Matrix.vecCons (c * m) fun j => w j * m)) (q + 1) ≤
        ((2 * (q : ℝ)) ^ (q + 1))⁻¹ * η *
          Z ρ dU β (Matrix.vecCons m fun j => w j * m) ^ (q + 1))
    (k : ℕ) (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j ∧ w j ≤ B)
    {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β (fun j => 2 ^ k * w j * m) x)
    {b : ℕ} (hb : q ≤ b) :
    Summable (fun i => (x (i + q) / x 0) ^ (2 ^ k * m * b)) ∧
      ∑' i, (x (i + q) / x 0) ^ (2 ^ k * m * b) ≤
        (constA q B ^ 6)⁻¹ * (constA q B ^ 6 * η) ^ 2 ^ k := by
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
  have h2 : ∑' i, ((weights ρ dU β (fun j => 2 ^ k * w j * m) (i + q) ^ m) ^ 2 ^ k) ^ b ≤
      (constA q B ^ 6)⁻¹ * (constA q B ^ 6 * η) ^ 2 ^ k *
        ((weights ρ dU β (fun j => 2 ^ k * w j * m) 0 ^ m) ^ 2 ^ k) ^ b :=
    WeakBox.BoxFamily.weak_tail F hq hB hη hT k w hw hb
  rw [weights_unique (weights_spec hρ hβ _) hx] at h2
  generalize (constA q B ^ 6)⁻¹ * (constA q B ^ 6 * η) ^ 2 ^ k = c at h2 ⊢
  have e2 : ∀ y : ℝ, ((y ^ m) ^ 2 ^ k) ^ b = y ^ (2 ^ k * m * b) := fun y => by
    rw [← pow_mul, ← pow_mul]; congr 1; ring
  simp only [e2] at h2
  have hT1 : 1 ≤ 2 ^ k * m * b := Nat.mul_pos (Nat.mul_pos (by positivity) hm) (hq.trans hb)
  have hs : Summable fun i => x (i + q) ^ (2 ^ k * m * b) :=
    (summable_nat_add_iff q).mpr (hx.trace _ hT1).summable
  have h0 := pow_pos (first_weight_pos hρ hβ hx) (2 ^ k * m * b)
  simp only [div_pow]
  exact ⟨hs.div_const _, by rw [tsum_div_const, div_le_iff₀ h0]; exact h2⟩

omit [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G] [SecondCountableTopology G]
  [BorelSpace G] [dU.IsMulLeftInvariant] hρ hβ in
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
#print axioms QV.LatticeGauge.tail_of_weak_test
#print axioms QV.LatticeGauge.weak_test_at_zero
