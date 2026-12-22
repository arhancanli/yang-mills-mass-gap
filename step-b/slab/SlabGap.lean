import Join
import SlabWilson

/-!
# The mass gap from the box test, without the slab formula as a hypothesis

`mass_gap_of_test` is the theorem of the same name in `../Join.lean` with the hypothesis
`SlabFormula ρ dU` removed: it is proved in `SlabWilson.lean`.  What remains assumed is the
structure `Construction` (facts about the continuum construction) and the box test itself, which is
an **open hypothesis** at the couplings that matter.
-/

namespace QV.Continuum.Wilson

open Filter Topology MeasureTheory QV.LatticeGauge
open scoped ComplexConjugate NNReal InnerProductSpace

noncomputable section

variable {W : Type*} [AddCommGroup W] [Module ℂ W] {T : TimeOrdered W}

section General

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {K : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin K) ℂ} {dU : Measure G}
  [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant]

/-- The continuum state is normalised, hermitian, reflection positive and invariant under
translation in time. -/
theorem osState (C : Construction ρ dU T) (hρ : Continuous ρ) : T.OSState C.S :=
  C.osState hρ (Slab.slabFormula_wilson hρ)

/-- From the test to exponential decay in the continuum. -/
theorem decay_of_test (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    T.Decay C.S (0.0109 / R₀) :=
  C.decay_of_test hρ (Slab.slabFormula_wilson hρ) hR₀ test

/-- **The mass gap of the continuum theory, from the test.**  On the Hilbert space `Hil` that is
reconstructed from the continuum correlations, with vacuum `Ω` and semigroup `E t = exp (-t H)`:
1. `‖E t v‖ ≤ exp (-(0.0109/R₀) t) ‖v‖` for `v` orthogonal to `Ω`;
2. a vector fixed by some `E t`, `t > 0`, is a multiple of `Ω`;
3. the spectrum of `E t` lies in `{1} ∪ {|z| ≤ exp (-(0.0109/R₀) t)}`;
4. `(0.0109/R₀) ‖v‖² ≤ ⟨v, H v⟩` for `v ⟂ Ω` in the domain of `H`. -/
theorem mass_gap_of_test (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.0109 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.0109 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.0109 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) :=
  C.mass_gap_of_test hρ (Slab.slabFormula_wilson hρ) hR₀ test

end General

/-- **The case of `SU(N)`** in the defining representation. -/
theorem mass_gap_SU (N : ℕ) (C : Construction (SU.incl N) (SU.haar N) T) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ n in atTop,
      BoxTest (SU.incl N) (SU.haar N) (C.β n (C.R j)) (R₀ * C.n n)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.0109 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.0109 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.0109 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) :=
  mass_gap_of_test C (SU.incl_cont N) hR₀ test

/-- **The case of `SU(2)`.** -/
theorem mass_gap_SU2 (C : Construction (SU.incl 2) (SU.haar 2) T) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ n in atTop,
      BoxTest (SU.incl 2) (SU.haar 2) (C.β n (C.R j)) (R₀ * C.n n)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.0109 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.0109 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.0109 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) :=
  mass_gap_SU 2 C hR₀ test

end

end QV.Continuum.Wilson

#print axioms QV.Continuum.Wilson.osState
#print axioms QV.Continuum.Wilson.mass_gap_of_test
#print axioms QV.Continuum.Wilson.mass_gap_SU
#print axioms QV.Continuum.Wilson.mass_gap_SU2
