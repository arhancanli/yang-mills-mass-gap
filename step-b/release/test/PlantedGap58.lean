import ContinuumGap.Gap58

/-!
# Planted variants of the new files: this file must NOT compile

The two controls repeat a statement with its proof and must pass.  Each planted theorem changes one
number.  `check.sh` requires an error in both and none elsewhere.  The errors show that the proof
does not give these numbers.  They do not show that the statements are false.
-/

namespace QV.Growth

open Real Finset QV.Threshold QV.Threshold.BoxFamily

variable {F : BoxFamily} {L : ℕ}

/-- Unchanged statement and proof of `large_box_058`: must pass. -/
theorem control_rate (hL : 1000000 ≤ L) (h : F.P L ≤ 0.058) :
    (∀ w : Fin 3 → ℕ, (∀ j, 2 * L ≤ w j) → F.x w 1 ≤ exp (-(0.07 / L)) * F.x w 0) ∧
    ∀ (w : Fin 3 → ℕ) (n : ℕ), (∀ j, 2 * L ≤ w j) → 25 * L ≤ n → (∀ j, w j ≤ 2 * n) →
      F.t n w ≤ exp (-(0.07 / L * n)) :=
  gap_of_inv (c := 3 * 1.048613) (by omega) (by omega)
    (div_nonneg (by norm_num) (Nat.cast_nonneg _)) (by norm_num)
    (stage_all E25 (by norm_num) (by norm_num) hL (by norm_num) (by norm_num) (by norm_num)
      (inv_25 hL h))

/-- PLANTED: the rate `0.08/L` in place of `0.07/L`. -/
theorem planted_rate_058 (hL : 1000000 ≤ L) (h : F.P L ≤ 0.058) :
    (∀ w : Fin 3 → ℕ, (∀ j, 2 * L ≤ w j) → F.x w 1 ≤ exp (-(0.08 / L)) * F.x w 0) ∧
    ∀ (w : Fin 3 → ℕ) (n : ℕ), (∀ j, 2 * L ≤ w j) → 25 * L ≤ n → (∀ j, w j ≤ 2 * n) →
      F.t n w ≤ exp (-(0.08 / L * n)) :=
  gap_of_inv (c := 3 * 1.048613) (by omega) (by omega)
    (div_nonneg (by norm_num) (Nat.cast_nonneg _)) (by norm_num)
    (stage_all E25 (by norm_num) (by norm_num) hL (by norm_num) (by norm_num) (by norm_num)
      (inv_25 hL h))

end QV.Growth

namespace QV.Continuum.Wilson

open Filter Topology MeasureTheory QV.LatticeGauge

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {K : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin K) ℂ} {dU : Measure G}
  [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant]
  {W : Type*} [AddCommGroup W] [Module ℂ W] {T : TimeOrdered W}

/-- Unchanged statement of `decay_of_test_058`: must pass. -/
theorem control_units (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    T.Decay C.S (0.07 / R₀) :=
  decay_of_test_058 C hρ hR₀ test

/-- PLANTED: the rate `0.07` in place of `0.07 / R₀`. -/
theorem planted_units (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    T.Decay C.S 0.07 :=
  decay_of_test_058 C hρ hR₀ test

end QV.Continuum.Wilson
