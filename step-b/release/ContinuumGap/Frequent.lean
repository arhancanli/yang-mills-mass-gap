import ContinuumGap.Gap58

/-!
# The test at infinitely many periods is enough

The theorems of `Gap58.lean` ask for the test at every large period `R j` of the sequence.  Here it
is asked for infinitely many of these periods only, and at each of them for infinitely many cutoffs.

* `Construction.subseq`: a `Construction` restricted to infinitely many of its periods is again a
  `Construction`, with the same state `S` of the continuum theory.
* **`Wilson.mass_gap_of_frequent_test_058`**, `Wilson.mass_gap_SU_frequent_058`,
  `Wilson.mass_gap_SU2_frequent_058`: the strongest form of the final theorem in this package.  The
  theorems of `Gap58.lean` are special cases.  As there, `Construction` is **assumed** and the test
  is an **open hypothesis** at the couplings that matter.

The form with infinitely many periods is in the Lean files of J. C. da Silva Junior (`README.md`,
section "Credit").  An internal referee of this package pointed out that it follows here by passing
to a subsequence of the periods.
-/

namespace QV.Continuum

open Filter Topology MeasureTheory QV.LatticeGauge
open scoped ComplexConjugate NNReal InnerProductSpace

noncomputable section

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {K : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin K) ℂ} {dU : Measure G}
  {W : Type*} [AddCommGroup W] [Module ℂ W] {T : TimeOrdered W}

/-- **The same construction along the periods `R (φ 0), R (φ 1), …`**, where `φ j → ∞`.  Every field
is the old one with `φ j` in place of `j`; `n`, `β` and the state `S` do not change. -/
def Construction.subseq (C : Construction ρ dU T) (φ : ℕ → ℕ) (hφ : Tendsto φ atTop atTop) :
    Construction ρ dU T where
  n := C.n
  n_pos := C.n_pos
  n_dvd := C.n_dvd
  n_large := C.n_large
  R j := C.R (φ j)
  R_large := C.R_large.comp hφ
  β := C.β
  β_nonneg := hφ.eventually C.β_nonneg
  fn N j := C.fn N (φ j)
  fn_cont N j := C.fn_cont N (φ j)
  fn_one N j := C.fn_one N (φ j)
  fn_slab F hF := by
    obtain ⟨d, hd⟩ := C.fn_slab F hF
    exact ⟨d, fun e he => hφ.eventually (hd e he)⟩
  fn_move A m i := hφ.eventually (C.fn_move A m i)
  fn_pair F hF H hH m i := hφ.eventually (C.fn_pair F hF H hH m i)
  Sper j := C.Sper (φ j)
  S := C.S
  lim_cutoff A := hφ.eventually (C.lim_cutoff A)
  lim_period A := (C.lim_period A).comp hφ
  cont_move := C.cont_move
  cont_pair := C.cont_pair

namespace Wilson

section General

variable [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant]

/-- From the test at infinitely many periods to exponential decay in the continuum, with the rate
`0.07/R₀`. -/
theorem decay_of_frequent_test_058 (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ}
    (hR₀ : 1 ≤ R₀)
    (test : ∃ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    T.Decay C.S (0.07 / R₀) := by
  obtain ⟨φ, hφ, h⟩ := extraction_of_frequently_atTop test
  exact decay_of_test_058 (C.subseq φ hφ.tendsto_atTop) hρ hR₀ (Eventually.of_forall h)

/-- **The mass gap of the continuum theory, from the test at infinitely many periods.**  `R₀` is a
fixed physical size, `C.n N = 1/a_N` the number of lattice steps in one unit of length.  Suppose
that for infinitely many periods `C.R j` of the sequence there are infinitely many cutoffs `N` where
the box `L = R₀/a_N`, at the coupling of that period, passes the test
`2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) ≤ 0.058`.  Then, on the Hilbert space `Hil` that is
reconstructed from the continuum correlations, with vacuum `Ω` and semigroup `E t = exp (-t H)`:
1. `‖E t v‖ ≤ exp (-(0.07/R₀) t) ‖v‖` for `v` orthogonal to `Ω`;
2. a vector fixed by some `E t`, `t > 0`, is a multiple of `Ω`;
3. the spectrum of `E t` lies in `{1} ∪ {|z| ≤ exp (-(0.07/R₀) t)}`;
4. `(0.07/R₀) ‖v‖² ≤ ⟨v, H v⟩` for `v ⟂ Ω` in the domain of `H`. -/
theorem mass_gap_of_frequent_test_058 (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ}
    (hR₀ : 1 ≤ R₀)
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

end General

/-- **The case of `SU(N)`** in the defining representation, with Haar measure. -/
theorem mass_gap_SU_frequent_058 (N : ℕ) (C : Construction (SU.incl N) (SU.haar N) T) {R₀ : ℕ}
    (hR₀ : 1 ≤ R₀) (test : ∃ᶠ j in atTop, ∃ᶠ n in atTop,
      BoxTest058 (SU.incl N) (SU.haar N) (C.β n (C.R j)) (R₀ * C.n n)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.07 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.07 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.07 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) :=
  mass_gap_of_frequent_test_058 C (SU.incl_cont N) hR₀ test

/-- **The case of `SU(2)`.** -/
theorem mass_gap_SU2_frequent_058 (C : Construction (SU.incl 2) (SU.haar 2) T) {R₀ : ℕ}
    (hR₀ : 1 ≤ R₀) (test : ∃ᶠ j in atTop, ∃ᶠ n in atTop,
      BoxTest058 (SU.incl 2) (SU.haar 2) (C.β n (C.R j)) (R₀ * C.n n)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.07 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.07 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.07 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) :=
  mass_gap_SU_frequent_058 2 C hR₀ test

end Wilson

end

end QV.Continuum
