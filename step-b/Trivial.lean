import Join

/-!
# The assumptions of `Join.lean` are not contradictory

For the trivial group the slab formula (`trivial_slab`), a `Construction` (`trivialC`) and the
one-box test (`trivial_test`) all exist together.  This example has only the vacuum.  It shows
that the hypotheses of `mass_gap_of_test` can hold at the same time, and nothing more; a model of
the limit theorem with an excited vector is in `Model.lean`.
-/

namespace QV.Continuum.Trivial

open Filter Topology MeasureTheory QV.LatticeGauge QV.Continuum
open scoped ComplexConjugate

noncomputable section

/-- the trivial representation of the trivial group -/
def ρ₀ : Unit →* Matrix.unitaryGroup (Fin 1) ℂ := 1

/-- the measure of mass one on the trivial group -/
def dU₀ : Measure Unit := Measure.dirac ()

instance : IsProbabilityMeasure dU₀ := by unfold dU₀; infer_instance

instance : dU₀.IsMulLeftInvariant := by
  refine ⟨fun g => ?_⟩
  have h : (fun x : Unit => g * x) = id := by funext x; rfl
  rw [h, Measure.map_id]

lemma action_zero (β : ℝ) {n : Fin 4 → ℕ} (U : Links Unit n) : wilsonAction ρ₀ β U = 0 := by
  simp [wilsonAction, ρ₀]

lemma Z_one (β : ℝ) (n : Fin 4 → ℕ) : Z ρ₀ dU₀ β n = 1 := by
  simp [Z, action_zero]

/-- the only configuration -/
def pt {n : Fin 4 → ℕ} : Links Unit n := fun _ => ()

lemma expect_pt (β : ℝ) {n : Fin 4 → ℕ} (F : Links Unit n → ℂ) : expect ρ₀ dU₀ β F = F pt := by
  have h : (fun U : Links Unit n => F U * ((Real.exp (-wilsonAction ρ₀ β U) : ℝ) : ℂ))
      = fun _ => F pt := by
    funext U
    rw [action_zero, Subsingleton.elim U pt]; simp
  rw [expect, h, Z_one]
  simp

theorem trivial_slab : SlabFormula ρ₀ dU₀ := by
  intro β M _ _
  refine ⟨{ ι := Unit, l := fun _ => 1, nonneg := fun _ => zero_le_one, trace := ?_
            X := fun _ F _ _ => F pt, hs := ?_, state := ?_, pair := ?_ }⟩
  · intro T _
    rw [Z_one]
    simpa using hasSum_unique (fun _ : Unit => (1 : ℝ) ^ T)
  · intro k F _ _ _ _
    change Summable fun _ : Unit × Unit => ‖F pt‖ ^ 2
    exact (hasSum_fintype _).summable
  · intro k F _ _ _ _
    rw [Z_one, expect_pt]; simp
  · intro k s F H _ _ _ _ _ _
    funext j i
    simp only [refl, tsum_fintype, Finset.univ_unique, Finset.sum_singleton, one_pow,
      Complex.ofReal_one, mul_one, osPair]
    rw [Subsingleton.elim (flipLinks (moveLinks k (pt (n := cube M)))) pt,
      Subsingleton.elim (moveLinks s (moveLinks k (pt (n := cube M)))) pt]

/-- numbers, with nothing that depends on time -/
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

/-- a `Construction` for the trivial group -/
def trivialC : Construction ρ₀ dU₀ T₀ where
  n N := 2 ^ N
  n_pos N := by positivity
  n_dvd N := ⟨2, pow_succ 2 N⟩
  n_large := tendsto_pow_atTop_atTop_of_one_lt one_lt_two
  R j := j
  R_large := tendsto_id
  β _ _ := 1
  β_nonneg := Eventually.of_forall fun _ => Eventually.of_forall fun _ => zero_le_one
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
    simp only [expect_pt]; exact tendsto_const_nhds
  lim_period _ := tendsto_const_nhds
  cont_move _ := continuous_const
  cont_pair F _ H _ := by
    change ContinuousOn (fun _ : ℝ => T₀.prod F H) _
    exact continuousOn_const

theorem trivial_test (β : ℝ) (L : ℕ) : BoxTest ρ₀ dU₀ β L := by
  rw [BoxTest, Z_one, Z_one]; norm_num

/-- All hypotheses of `mass_gap_of_test` hold together in this example. -/
theorem hypotheses_consistent : T₀.Decay trivialC.S (0.0109 / (1 : ℕ)) :=
  trivialC.decay_of_test (continuous_of_const fun _ _ => rfl) trivial_slab le_rfl
    (Eventually.of_forall fun _ => (Eventually.of_forall fun _ => trivial_test _ _).frequently)

end

end QV.Continuum.Trivial

#print axioms QV.Continuum.Trivial.hypotheses_consistent
