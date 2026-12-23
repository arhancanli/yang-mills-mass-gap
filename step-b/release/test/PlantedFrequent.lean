import ContinuumGap.Frequent

/-!
# Planted variant of the theorem with infinitely many periods: this file must NOT compile

The control repeats the statement of `mass_gap_of_frequent_test_058` with its proof and must pass.
In the planted theorem the test is assumed at one period only; the rest is the same.  `check.sh`
requires an error there and none elsewhere.  The error shows that the proof needs infinitely many
periods.  It does not show that the statement is false.
-/

namespace QV.Continuum.Wilson

open Filter Topology MeasureTheory QV.LatticeGauge
open scoped NNReal InnerProductSpace

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {K : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin K) ℂ} {dU : Measure G}
  [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant]
  {W : Type*} [AddCommGroup W] [Module ℂ W] {T : TimeOrdered W}

/-- Unchanged statement and proof of `mass_gap_of_frequent_test_058`: must pass. -/
theorem control_frequent (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∃ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.07 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.07 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.07 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) := by
  obtain ⟨φ, hφ, h⟩ := extraction_of_frequently_atTop test
  exact mass_gap_of_test_058 (C.subseq φ hφ.tendsto_atTop) hρ hR₀ (Eventually.of_forall h)

/-- PLANTED: the test at one period in place of infinitely many. -/
theorem planted_one_period (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∃ j, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.07 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.07 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.07 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) := by
  obtain ⟨φ, hφ, h⟩ := extraction_of_frequently_atTop test
  exact mass_gap_of_test_058 (C.subseq φ hφ.tendsto_atTop) hρ hR₀ (Eventually.of_forall h)

end QV.Continuum.Wilson
