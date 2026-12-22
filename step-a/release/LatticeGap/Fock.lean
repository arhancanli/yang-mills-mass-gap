import Mathlib

/-!
# Part 2a: feature maps

* `continuous_of_kernel`: a map into a real inner product space whose kernel is
  continuous is continuous.
* `exists_exp_feature`: the kernel `exp (∑ u j * w j)` has a continuous feature map
  (the coefficients of the exponential series, in `ℓ²`).
* `average`: averaging a feature map over a compact group acting by
  symmetries of the kernel.
-/

namespace QV.YangMills.Transfer

open MeasureTheory Filter Topology

noncomputable section

local notation "⟪" x ", " y "⟫" => inner ℝ x y

lemma continuous_of_kernel {X H : Type*} [TopologicalSpace X] [NormedAddCommGroup H]
    [InnerProductSpace ℝ H] {v : X → H} (h : Continuous fun p : X × X => ⟪v p.1, v p.2⟫) :
    Continuous v := by
  rw [continuous_iff_continuousAt]
  intro x0
  rw [ContinuousAt, tendsto_iff_norm_sub_tendsto_zero]
  have h1 : ∀ x, ‖v x - v x0‖ = √(⟪v x, v x⟫ - 2 * ⟪v x, v x0⟫ + ⟪v x0, v x0⟫) := by
    intro x
    rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq, ← norm_sub_sq_real,
      Real.sqrt_sq (norm_nonneg _)]
  have h2 : Continuous fun x => √(⟪v x, v x⟫ - 2 * ⟪v x, v x0⟫ + ⟪v x0, v x0⟫) := by
    have a1 : Continuous fun x => ⟪v x, v x⟫ :=
      h.comp (continuous_id.prodMk continuous_id)
    have a2 : Continuous fun x => ⟪v x, v x0⟫ :=
      h.comp (continuous_id.prodMk continuous_const)
    exact ((a1.sub (continuous_const.mul a2)).add continuous_const).sqrt
  simp only [h1]
  have h3 := h2.tendsto x0
  have h4 : √(⟪v x0, v x0⟫ - 2 * ⟪v x0, v x0⟫ + ⟪v x0, v x0⟫) = 0 := by
    rw [show ⟪v x0, v x0⟫ - 2 * ⟪v x0, v x0⟫ + ⟪v x0, v x0⟫ = 0 by ring, Real.sqrt_zero]
  rwa [h4] at h3

section Exp

variable {J : Type} [Fintype J]

/-- Coefficients of the exponential series. -/
def coeff (u : J → ℝ) (a : Σ k : ℕ, (Fin k → J)) : ℝ :=
  (√(a.1.factorial : ℝ))⁻¹ * ∏ i, u (a.2 i)

lemma coeff_mul (u w : J → ℝ) (k : ℕ) (f : Fin k → J) :
    coeff u ⟨k, f⟩ * coeff w ⟨k, f⟩ = ((k.factorial : ℝ))⁻¹ * ∏ i, (u (f i) * w (f i)) := by
  have h : (√(k.factorial : ℝ))⁻¹ * (√(k.factorial : ℝ))⁻¹ = ((k.factorial : ℝ))⁻¹ := by
    rw [← mul_inv, Real.mul_self_sqrt (by positivity)]
  simp only [coeff]
  rw [Finset.prod_mul_distrib, ← h]; ring

lemma sum_fiber (g : J → ℝ) (k : ℕ) :
    ∑ f : Fin k → J, ((k.factorial : ℝ))⁻¹ * ∏ i, g (f i) = (∑ j, g j) ^ k / k.factorial := by
  classical
  rw [← Finset.mul_sum, Finset.sum_pow', Fintype.piFinset_univ]
  rw [div_eq_inv_mul]

lemma summable_coeff (g : J → ℝ) :
    Summable fun a : Σ k : ℕ, (Fin k → J) => ((a.1.factorial : ℝ))⁻¹ * ∏ i, g (a.2 i) := by
  apply Summable.of_norm
  have h : ∀ a : Σ k : ℕ, (Fin k → J), ‖((a.1.factorial : ℝ))⁻¹ * ∏ i, g (a.2 i)‖ =
      ((a.1.factorial : ℝ))⁻¹ * ∏ i, |g (a.2 i)| := by
    intro a
    rw [norm_mul, Real.norm_of_nonneg (by positivity), Real.norm_eq_abs, Finset.abs_prod]
  simp only [h]
  rw [summable_sigma_of_nonneg (fun a => by positivity)]
  refine ⟨fun k => Summable.of_finite, ?_⟩
  simp only [tsum_fintype]
  simp only [sum_fiber (fun j => |g j|)]
  exact Real.summable_pow_div_factorial _

lemma hasSum_coeff (u w : J → ℝ) :
    HasSum (fun a => coeff u a * coeff w a) (Real.exp (∑ j, u j * w j)) := by
  have h : (fun a => coeff u a * coeff w a) = fun a : Σ k : ℕ, (Fin k → J) =>
      ((a.1.factorial : ℝ))⁻¹ * ∏ i, (u (a.2 i) * w (a.2 i)) := by
    funext ⟨k, f⟩; exact coeff_mul u w k f
  rw [h]
  have h1 : HasSum (fun k : ℕ => (∑ j, u j * w j) ^ k / k.factorial)
      (Real.exp (∑ j, u j * w j)) := by
    rw [Real.exp_eq_exp_ℝ]; exact NormedSpace.expSeries_div_hasSum_exp _
  refine h1.sigma_of_hasSum (fun k => ?_) (summable_coeff fun j => u j * w j)
  rw [← sum_fiber (fun j => u j * w j) k]
  exact hasSum_fintype _

lemma coeff_mem (u : J → ℝ) : Memℓp (coeff u) 2 := by
  refine memℓp_gen ?_
  have h := (hasSum_coeff u u).summable
  refine h.congr fun a => ?_
  simp [sq]

/-- The kernel `exp (∑ u j * w j)` has a continuous feature map. -/
theorem exists_exp_feature (J : Type) [Fintype J] :
    ∃ (H : Type) (_ : NormedAddCommGroup H) (_ : InnerProductSpace ℝ H) (_ : CompleteSpace H)
      (F : (J → ℝ) → H), Continuous F ∧ ∀ u w, ⟪F u, F w⟫ = Real.exp (∑ j, u j * w j) := by
  let F : (J → ℝ) → lp (fun _ : (Σ k : ℕ, (Fin k → J)) => ℝ) 2 := fun u => ⟨coeff u, coeff_mem u⟩
  have hF : ∀ u w, ⟪F u, F w⟫ = Real.exp (∑ j, u j * w j) := by
    intro u w
    have h1 := lp.hasSum_inner (𝕜 := ℝ) (F u) (F w)
    have h2 := hasSum_coeff u w
    refine h1.unique (h2.congr_fun ?_)
    intro a
    change coeff w a * coeff u a = _
    ring
  refine ⟨_, inferInstance, inferInstance, inferInstance, F, ?_, hF⟩
  apply continuous_of_kernel
  simp only [hF]
  fun_prop

end Exp

section Average

variable {X Y H : Type*} [TopologicalSpace X] [FirstCountableTopology X] [LocallyCompactSpace X]
  [Group Y] [TopologicalSpace Y] [IsTopologicalGroup Y] [CompactSpace Y]
  [SecondCountableTopology Y] [MeasurableSpace Y] [BorelSpace Y]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H]
  (ν : Measure Y) [IsProbabilityMeasure ν] [ν.IsMulLeftInvariant]

/-- Averaging a feature map over a compact group of symmetries of its kernel. -/
theorem average (act : Y → X → X) (hact : Continuous fun p : Y × X => act p.1 p.2)
    (hmul : ∀ g h x, act (g * h) x = act g (act h x))
    (F : X → H) (hF : Continuous F) (hinv : ∀ h x y, ⟪F (act h x), F (act h y)⟫ = ⟪F x, F y⟫) :
    ∃ V : X → H, Continuous V ∧ ∀ x y, ⟪V x, V y⟫ = ∫ g, ⟪F x, F (act g y)⟫ ∂ν := by
  have hi : ∀ x, Integrable (fun h => F (act h x)) ν := fun x =>
    (hF.comp (hact.comp (continuous_id.prodMk continuous_const))).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)
  refine ⟨fun x => ∫ h, F (act h x) ∂ν, ?_, ?_⟩
  · have hc : Continuous (Function.uncurry fun (x : X) (h : Y) => F (act h x)) :=
      hF.comp (hact.comp (continuous_snd.prodMk continuous_fst))
    have := continuous_parametric_integral_of_continuous (μ := ν) hc isCompact_univ
    simpa using this
  · intro x y
    have key : ∀ h, ⟪F (act h x), ∫ g, F (act g y) ∂ν⟫ = ∫ g, ⟪F x, F (act g y)⟫ ∂ν := by
      intro h
      have h1 := (innerSL ℝ (F (act h x))).integral_comp_comm (hi y)
      simp only [innerSL_apply_apply] at h1
      rw [← h1, ← integral_mul_left_eq_self (fun g => ⟪F x, F (act g y)⟫) h⁻¹]
      refine integral_congr_ae (Eventually.of_forall fun g => ?_)
      change ⟪F (act h x), F (act g y)⟫ = ⟪F x, F (act (h⁻¹ * g) y)⟫
      rw [← hinv h x, ← hmul, mul_inv_cancel_left]
    have h2 := (innerSL ℝ (∫ g, F (act g y) ∂ν)).integral_comp_comm (hi x)
    simp only [innerSL_apply_apply] at h2
    rw [real_inner_comm, ← h2]
    have h3 : ∀ h, ⟪∫ g, F (act g y) ∂ν, F (act h x)⟫ = ∫ g, ⟪F x, F (act g y)⟫ ∂ν := fun h => by
      rw [real_inner_comm]; exact key h
    simp only [h3, integral_const, probReal_univ, one_smul]

end Average

end

end QV.YangMills.Transfer

#print axioms QV.YangMills.Transfer.exists_exp_feature
#print axioms QV.YangMills.Transfer.average
