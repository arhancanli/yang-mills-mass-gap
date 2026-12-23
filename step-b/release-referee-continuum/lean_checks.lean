import ContinuumGap.Gap58
import ContinuumGap.AnyGroup

/-! Referee checks on the final theorem.  Not part of the release.
1. `sub`: every subsequence of periods of a `Construction` is a `Construction` with the same `S`.
2. `gap_of_frequent_periods`: so the test at infinitely many periods (not all large ones) is enough.
3. `old_from_new`: the decay statement with 1/46 and 0.0109 follows from the one with 0.058 and 0.07.
4. `any_group_058`: the hypotheses of the final theorem hold for constants, every group, coupling 0.
5. `constants_vacuum_only`: there the Hilbert space is the vacuum line. -/

namespace RefCont
open Filter Topology MeasureTheory QV.LatticeGauge QV.Continuum
open scoped ComplexConjugate NNReal InnerProductSpace
noncomputable section

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {K : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin K) ℂ} {dU : Measure G}
  {W : Type*} [AddCommGroup W] [Module ℂ W] {T : TimeOrdered W}

def sub (C : Construction ρ dU T) (φ : ℕ → ℕ) (h : Tendsto φ atTop atTop) :
    Construction ρ dU T where
  n := C.n
  n_pos := C.n_pos
  n_dvd := C.n_dvd
  n_large := C.n_large
  R j := C.R (φ j)
  R_large := C.R_large.comp h
  β := C.β
  β_nonneg := h.eventually C.β_nonneg
  fn N j := C.fn N (φ j)
  fn_cont N j := C.fn_cont N (φ j)
  fn_one N j := C.fn_one N (φ j)
  fn_slab F hF := by
    obtain ⟨d, hd⟩ := C.fn_slab F hF
    exact ⟨d, fun e he => h.eventually (hd e he)⟩
  fn_move A m i := h.eventually (C.fn_move A m i)
  fn_pair F hF H hH m i := h.eventually (C.fn_pair F hF H hH m i)
  Sper j := C.Sper (φ j)
  S := C.S
  lim_cutoff A := h.eventually (C.lim_cutoff A)
  lim_period A := (C.lim_period A).comp h
  cont_move := C.cont_move
  cont_pair := C.cont_pair

variable [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant]

theorem gap_of_frequent_periods (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ}
    (hR₀ : 1 ≤ R₀)
    (test : ∃ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    T.Decay C.S (0.07 / R₀) := by
  obtain ⟨φ, hφ, h⟩ := extraction_of_frequently_atTop test
  exact Wilson.decay_of_test_058 (sub C φ hφ.tendsto_atTop) hρ hR₀ (Eventually.of_forall h)

lemma decay_mono {S : W →ₗ[ℂ] ℂ} {m m' : ℝ} (h : m ≤ m') (hd : T.Decay S m') : T.Decay S m :=
  fun F hF H hH t ht => (hd F hF H hH t ht).trans (mul_le_mul_of_nonneg_right
    (Real.exp_le_exp.mpr (neg_le_neg (mul_le_mul_of_nonneg_right h ht))) (by positivity))

theorem old_from_new (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    T.Decay C.S (0.0109 / R₀) := by
  have hR : (0 : ℝ) < R₀ := by exact_mod_cast hR₀
  exact decay_mono (div_le_div_of_nonneg_right (by norm_num) hR.le)
    (Wilson.decay_of_test_058 C hρ hR₀ (test.mono fun j h => h.mono fun N h => h.to_058))

theorem any_group_058 (hρ : Continuous ρ) :
    RefereeTest.T₀.Decay
      (RefereeTest.constC (dU := dU) hρ (fun _ _ => 0) (fun _ _ => le_rfl)).S (0.07 / (1 : ℕ)) :=
  Wilson.decay_of_test_058 (RefereeTest.constC (dU := dU) hρ (fun _ _ => 0) (fun _ _ => le_rfl)) hρ
    le_rfl (Eventually.of_forall fun _ =>
      (Eventually.of_forall fun _ => (RefereeTest.zero_test _).to_058).frequently)

theorem constants_vacuum_only {S : ℂ →ₗ[ℂ] ℂ} (hS : TimeOrdered.OSContr RefereeTest.T₀ S)
    (v : TimeOrdered.Hil hS) : v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS := by
  have hc : Continuous fun v : TimeOrdered.Hil hS => ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS := by
    fun_prop
  refine (TimeOrdered.vec_dense hS).induction_on v (isClosed_eq continuous_id hc) fun F => ?_
  have h1 : (F : ℂ) = (F : ℂ) • (RefereeTest.T₀.one) := by
    change (F : ℂ) = (F : ℂ) * 1; rw [mul_one]
  have h2 : TimeOrdered.vec hS F = (F : ℂ) • TimeOrdered.Ω hS := by
    have h3 := TimeOrdered.vec_sub_smul hS F (F : ℂ)
    have h4 : F - (F : ℂ) • (⟨RefereeTest.T₀.one, RefereeTest.T₀.one_mem⟩ : RefereeTest.T₀.pos) = 0 :=
      Subtype.ext (sub_eq_zero.mpr h1)
    rw [h4] at h3
    have h5 : TimeOrdered.vec hS (0 : RefereeTest.T₀.pos) = 0 := by
      rw [TimeOrdered.vec, map_zero]; rfl
    rw [h5] at h3
    exact sub_eq_zero.mp h3
  have h6 : ⟪TimeOrdered.Ω hS, TimeOrdered.Ω hS⟫_ℂ = 1 := by
    rw [inner_self_eq_norm_sq_to_K, TimeOrdered.norm_Ω]; simp
  rw [h2, inner_smul_right, h6, mul_one]

#print axioms gap_of_frequent_periods
#print axioms old_from_new
#print axioms any_group_058
#print axioms constants_vacuum_only
end
end RefCont
