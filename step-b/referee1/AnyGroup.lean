import Join

/-!
# Referee test: a `Construction` with constants only exists for every group and every coupling

`constC`: for every compact group, every representation, every probability measure and every table
of nonnegative couplings, the constant functions alone form a `Construction`.
`zero_test`: at coupling zero the one-box test holds at every size.

Consequences.  (1) The fields of `Construction` together with the test do not contradict each other
for any group, so for example not for `SU(2)`.  (2) An element of `Construction` need not contain
any field: that `W` contains the gauge fields is said in words only.
-/

namespace QV.Continuum.RefereeTest

open Filter Topology MeasureTheory QV.LatticeGauge QV.Continuum
open scoped ComplexConjugate

noncomputable section

/-- constants, as in `Trivial.lean` -/
def T₀ : TimeOrdered ℂ where
  pos := ⊤
  one := 1
  τ _ := LinearMap.id
  prod := LinearMap.mk₂'ₛₗ (starRingEnd ℂ) (RingHom.id ℂ) (fun F H => conj F * H)
    (fun F G H => by simp [add_mul]) (fun c F H => by simp [mul_assoc])
    (fun F G H => by simp [mul_add]) (fun c F H => by simp [mul_left_comm])
  one_mem := trivial
  τ_zero _ := rfl
  τ_add _ _ _ := rfl
  τ_one _ := rfl
  τ_mem _ _ := trivial
  one_prod H _ := by simp
  prod_τ _ _ _ := rfl
  dur _ _ := ⟨0, fun _ _ _ _ => trivial⟩

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {K : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin K) ℂ} {dU : Measure G} [IsProbabilityMeasure dU]

lemma expect_const (hρ : Continuous ρ) {β : ℝ} (hβ : 0 ≤ β) (n : Fin 4 → ℕ) (c : ℂ) :
    expect ρ dU β (fun _ : Links G n => c) = c := by
  have hZ : ((Z ρ dU β n : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (Z_pos hρ hβ _).ne'
  rw [expect, integral_const_mul, integral_complex_ofReal]
  exact mul_div_cancel_right₀ c hZ

/-- the constant functions, for every group and every table of nonnegative couplings -/
def constC (hρ : Continuous ρ) (b : ℕ → ℕ → ℝ) (hb : ∀ N R, 0 ≤ b N R) :
    Construction ρ dU T₀ where
  n N := 3 ^ N
  n_pos N := by positivity
  n_dvd N := ⟨3, pow_succ 3 N⟩
  n_large := tendsto_pow_atTop_atTop_of_one_lt (by norm_num)
  R j := 4 * j
  R_large := tendsto_id.const_mul_atTop' (by norm_num)
  β := b
  β_nonneg := Eventually.of_forall fun _ => Eventually.of_forall fun _ => hb _ _
  fn _ _ A _ := A
  fn_cont _ _ _ := continuous_const
  fn_one _ _ _ := rfl
  fn_slab _ _ := ⟨0, fun _ _ => Eventually.of_forall fun _ => Eventually.of_forall
    fun _ _ _ _ => rfl⟩
  fn_move _ _ _ := Eventually.of_forall fun _ => Eventually.of_forall fun _ _ => rfl
  fn_pair _ _ _ _ _ _ := Eventually.of_forall fun _ => Eventually.of_forall fun _ _ => rfl
  Sper _ A := A
  S := LinearMap.id
  lim_cutoff A := Eventually.of_forall fun j => by
    simp only [expect_const hρ (hb _ _)]; exact tendsto_const_nhds
  lim_period _ := tendsto_const_nhds
  cont_move _ := continuous_const
  cont_pair F _ H _ := by
    change ContinuousOn (fun _ : ℝ => T₀.prod F H) _
    exact continuousOn_const

lemma zero_test (L : ℕ) : BoxTest ρ dU 0 L := by
  have h : ∀ n : Fin 4 → ℕ, Z ρ dU 0 n = 1 := fun n => by simp [Z, wilsonAction]
  rw [BoxTest, h, h]; norm_num

/-- The hypotheses of `mass_gap_of_test` for an arbitrary group, given the slab formula. -/
theorem any_group [dU.IsMulLeftInvariant] (hρ : Continuous ρ) (hslab : SlabFormula ρ dU) :
    T₀.Decay (constC (dU := dU) hρ (fun _ _ => 0) (fun _ _ => le_rfl)).S (0.0109 / (1 : ℕ)) :=
  (constC (dU := dU) hρ (fun _ _ => 0) (fun _ _ => le_rfl)).decay_of_test hρ hslab le_rfl
    (Eventually.of_forall fun _ => (Eventually.of_forall fun _ => zero_test _).frequently)

end

end QV.Continuum.RefereeTest

#print axioms QV.Continuum.RefereeTest.constC
#print axioms QV.Continuum.RefereeTest.any_group
