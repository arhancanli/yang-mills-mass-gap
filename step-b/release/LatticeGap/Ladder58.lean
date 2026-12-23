import Mathlib
import LatticeGap.YMFinal
import LatticeGap.Ladder
import LatticeGap.YMLadder
import LatticeGap.Wilson58

/-!
# The ladder with the threshold `0.058`

The conditional theorem of `YMLadder.lean` with `0.058` in place of `1/46`.  The starting size must be
at least `256`, because `P(T) ≤ 0.058` implies `P(2T) ≤ 0.058` is proved here for `T ≥ 256` only.  In
return the threshold is 2.7 times larger and the conclusion holds for transverse boxes of every
shape.  The transport statement is a hypothesis; it is not proved for any rate `κ > 0`.  As with the
threshold `1/46` (see `YMLadder.lean`), it is false for some groups and some `κ` (not proved here),
and there the theorem says nothing.
-/

namespace QV.LatticeGauge

open MeasureTheory Set QV.Ladder

noncomputable section

/-- **Transport, range form, threshold `0.058`** (the open hypothesis): for every `b ≥ b0`, if the box
`2^j T0` passes on all of `[0, b]`, then the box of twice the size passes on `(b, b + κ log 2]`. -/
def RangeTransport058 (P : ℕ → ℝ → ℝ) (κ b0 : ℝ) (T0 : ℕ) : Prop :=
  ∀ (j : ℕ) (b : ℝ), b0 ≤ b → (∀ b' ∈ Icc 0 b, P (2 ^ j * T0) b' ≤ 0.058) →
    ∀ b' ∈ Ioc b (b + κ * Real.log 2), P (2 ^ (j + 1) * T0) b' ≤ 0.058

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {N : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin N) ℂ}
  {dU : Measure G} [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant]

/-- **One hypothesis, a gap at every coupling with a rate, threshold `0.058`.**  Assume range
transport with some `κ > 0` from the size `T0 ≥ 256`.  Then for every `b ≥ 0` the box
`T = boxSize κ T0 b` satisfies `T ≤ 2 T0 exp(b/κ)` and `P(T;b) ≤ 0.058`, and on every box with
transverse sides at least `2T` every weight after the first is at most
`exp(-(0.01/(2 T0)) exp(-b/κ))` times the first. -/
theorem gap_of_transport_058 (hρ : Continuous ρ) {κ : ℝ} (hκ : 0 < κ) {T0 : ℕ} (hT0 : 256 ≤ T0)
    (H : RangeTransport058 (boxNumber ρ dU) κ (1 / (3311 * (T0 : ℝ) ^ 4)) T0)
    {b : ℝ} (hb : 0 ≤ b) :
    (boxSize κ T0 b : ℝ) ≤ 2 * T0 * Real.exp (b / κ) ∧
    boxNumber ρ dU (boxSize κ T0 b) b ≤ 0.058 ∧
    ∀ w : Fin 3 → ℕ, (∀ j, 2 * boxSize κ T0 b ≤ w j) →
      ∀ x, IsTransferWeights ρ dU b w x → ∀ i, 1 ≤ i →
        x i ≤ Real.exp (-(0.01 / (2 * T0) * Real.exp (-(b / κ)))) * x 0 := by
  have t0 : (0 : ℝ) < T0 := by exact_mod_cast (by omega : 0 < T0)
  obtain ⟨P', hP'⟩ : ∃ P' : ℕ → ℝ → ℝ, P' = fun T b => boxNumber ρ dU (T * T0) b / 2.668 :=
    ⟨_, rfl⟩
  have iff : ∀ T b, P' T b ≤ 1 / 46 ↔ boxNumber ρ dU (T * T0) b ≤ 0.058 := by
    intro T b
    rw [hP', div_le_iff₀ (by norm_num), show (1 / 46 * 2.668 : ℝ) = 0.058 by norm_num]
  have free : FreeDoubling P' := by
    intro T b hT hb h
    rw [iff] at h ⊢
    rw [mul_assoc]
    exact test_double_058 hρ hb (hT0.trans (Nat.le_mul_of_pos_left _ hT)) h
  have base : ∀ b ∈ Icc (0 : ℝ) (1 / (3311 * (T0 : ℝ) ^ 4)), P' 1 b ≤ 1 / 46 := by
    intro b hb
    rw [iff, one_mul]
    have h1 := (le_div_iff₀ (by positivity)).mp hb.2
    have h2 := boxNumber_le (dU := dU) hρ hb.1 T0
    norm_num at h1 h2 ⊢
    linarith
  have H' : RangeTransport P' κ (1 / (3311 * (T0 : ℝ) ^ 4)) 1 := by
    intro j b hb h b' hb'
    rw [iff, mul_one]
    refine H j b hb (fun c hc => ?_) b' hb'
    have := h c hc
    rwa [iff, mul_one] at this
  have h1 := passes_boxSize le_rfl hκ (by positivity) free base H' hb
  have e : boxSize κ 1 b * T0 = boxSize κ T0 b := by unfold boxSize; ring
  rw [iff, e] at h1
  have hS : 256 ≤ boxSize κ T0 b := by
    rw [← e]; exact hT0.trans (Nat.le_mul_of_pos_left _ (one_le_boxSize le_rfl))
  have h2 : (boxSize κ T0 b : ℝ) ≤ 2 * T0 * Real.exp (b / κ) := boxSize_le hκ hb
  refine ⟨h2, h1, fun w hw x hx i hi => ?_⟩
  refine (gap_of_one_box_058 hρ hb (by omega) h1 hw hx hi).trans
    (mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr ?_) (hx.nonneg 0))
  have hS' : (0 : ℝ) < boxSize κ T0 b := by exact_mod_cast (by omega : 0 < boxSize κ T0 b)
  rw [neg_le_neg_iff, Real.exp_neg, ← div_eq_mul_inv, div_div]
  exact div_le_div_of_nonneg_left (by norm_num) hS' h2

end

/-- **`SU(2)`**, the same. -/
theorem SU2_gap_of_transport_058 {κ : ℝ} (hκ : 0 < κ) {T0 : ℕ} (hT0 : 256 ≤ T0)
    (H : RangeTransport058 (boxNumber (SU.incl 2) (SU.haar 2)) κ (1 / (3311 * (T0 : ℝ) ^ 4)) T0)
    {b : ℝ} (hb : 0 ≤ b) :
    ∃ T : ℕ, 1 ≤ T ∧ (T : ℝ) ≤ 2 * T0 * Real.exp (b / κ) ∧
      ∀ w : Fin 3 → ℕ, (∀ j, 2 * T ≤ w j) →
        ∃ x, IsTransferWeights (SU.incl 2) (SU.haar 2) b w x ∧ ∀ i, 1 ≤ i →
          x i ≤ Real.exp (-(0.01 / (2 * T0) * Real.exp (-(b / κ)))) * x 0 := by
  obtain ⟨h1, -, h3⟩ := gap_of_transport_058 (dU := SU.haar 2) (SU.incl_cont 2) hκ hT0 H hb
  refine ⟨boxSize κ T0 b, one_le_boxSize (by omega), h1, fun w hw => ?_⟩
  obtain ⟨x, hx⟩ := weights_exist (dU := SU.haar 2) (SU.incl_cont 2) hb w
  exact ⟨x, hx, h3 w hw x hx⟩

end QV.LatticeGauge
