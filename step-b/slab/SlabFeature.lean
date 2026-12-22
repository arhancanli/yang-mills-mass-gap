import Lattice

/-!
# The transfer kernel of one time step

`exists_feature` is the proof of `option_rect` (step-a, `transfer/Lattice.lean`), with the kernel in
the statement: there is a continuous map `v` from the slices to a real Hilbert space such that
`⟪v x, v y⟫` is the weight of one time step from `x` to `y`, integrated over the time links, and
the partition function with side `T` is the `T`-fold cyclic integral of this kernel.
-/

namespace QV.YangMills.Transfer

set_option linter.unusedSectionVars false

open MeasureTheory Filter Topology

noncomputable section

local notation "⟪" x ", " y "⟫" => inner ℝ x y

variable {G : Type*} [Group G] [TopologicalSpace G] {κ : Type} [DecidableEq κ] [Fintype κ]
  [MeasurableSpace G] [IsTopologicalGroup G] [CompactSpace G] [SecondCountableTopology G]
  [BorelSpace G]

theorem exists_feature (w : ClassWeight G) (ν : Measure G) [IsProbabilityMeasure ν]
    [ν.IsMulLeftInvariant] (m : κ → ℕ) :
    ∃ (H : Type) (_ : NormedAddCommGroup H) (_ : InnerProductSpace ℝ H) (_ : CompleteSpace H)
      (v : C(Config G m, H)),
      (∀ x y, ⟪v x, v y⟫ = ∫ g : Site m → G, Real.exp (action w x / 2 + action w y / 2
        + ∑ l, 2 * w.φ (x l * (act g y l)⁻¹)) ∂(Measure.pi fun _ => ν)) ∧
      ∀ T : ℕ, 1 ≤ T → Zgen w ν (extSide T m) = ∫ x, ∏ t, ⟪v (x t), v (x (finRotate T t))⟫
        ∂(Measure.pi fun _ : Fin T => Measure.pi fun _ : Site m × κ => ν) := by
  obtain ⟨H, _, _, _, F, hF, hFi⟩ := exists_exp_feature ((Site m × κ) × w.J)
  let C : ℝ := ∑ _l : Site m × κ, 2 * w.c
  let F0 : Config G m → H := fun x =>
    Real.exp (C / 2) • F (fun p => √2 * w.u (x p.1) p.2)
  have hu := w.cont
  have hF0 : Continuous F0 := by
    refine continuous_const.smul (hF.comp ?_)
    fun_prop
  have hF0i : ∀ x y, ⟪F0 x, F0 y⟫ = Real.exp (∑ l, 2 * w.φ (x l * (y l)⁻¹)) := by
    intro x y
    simp only [F0, real_inner_smul_left, real_inner_smul_right, hFi]
    rw [← Real.exp_add, ← Real.exp_add]
    congr 1
    have h2 : √2 * √2 = (2 : ℝ) := Real.mul_self_sqrt (by norm_num)
    have h3 : ∀ (l : Site m × κ) (j : w.J), √2 * w.u (x l) j * (√2 * w.u (y l) j) =
        2 * (w.u (x l) j * w.u (y l) j) := by
      intro l j
      calc _ = (√2 * √2) * (w.u (x l) j * w.u (y l) j) := by ring
        _ = _ := by rw [h2]
    rw [Fintype.sum_prod_type (f := fun p : (Site m × κ) × w.J =>
      √2 * w.u (x p.1) p.2 * (√2 * w.u (y p.1) p.2))]
    simp only [h3, w.fact, mul_add, Finset.sum_add_distrib, ← Finset.mul_sum, C]
    ring
  have hinv : ∀ h x y, ⟪F0 (act h x), F0 (act h y)⟫ = ⟪F0 x, F0 y⟫ := by
    intro h x y
    rw [hF0i, hF0i]
    congr 1
    refine Finset.sum_congr rfl fun l _ => ?_
    have : act h x l * (act h y l)⁻¹ = h l.1 * (x l * (y l)⁻¹) * (h l.1)⁻¹ := by
      simp only [act]; group
    rw [this, w.conj]
  obtain ⟨V, hVc, hV⟩ := average (Measure.pi fun _ : Site m => ν) act act_cont act_mul F0 hF0 hinv
  let v : Config G m → H := fun x => Real.exp (action w x / 2) • V x
  have hac : Continuous (action w : Config G m → ℝ) := action_cont w
  have hv : Continuous v := by
    refine Continuous.smul ?_ hVc
    fun_prop
  refine ⟨H, inferInstance, inferInstance, inferInstance, ⟨v, hv⟩, fun x y => ?_, fun T hT => ?_⟩
  · change ⟪v x, v y⟫ = _
    simp only [v, real_inner_smul_left, real_inner_smul_right, hV]
    rw [← integral_const_mul, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun g => ?_)
    change _ * (_ * ⟪F0 x, F0 (act g y)⟫) = _
    rw [hF0i, ← Real.exp_add, ← Real.exp_add]
    congr 1; ring
  · change Zgen w ν (extSide T m) = ∫ x, ∏ t, ⟪v (x t), v (x (finRotate T t))⟫
      ∂(Measure.pi fun _ : Fin T => Measure.pi fun _ : Site m × κ => ν)
    have hexp : Continuous fun U : Config G (extSide T m) => Real.exp (action w U) :=
      Real.continuous_exp.comp (action_cont w)
    unfold Zgen
    have hi : Integrable (fun z : (Fin T → Config G m) × (Fin T → Site m → G) =>
        Real.exp (action w (glue z))) ((Measure.pi fun _ => Measure.pi fun _ => ν).prod
          (Measure.pi fun _ => Measure.pi fun _ => ν)) :=
      integrable_of_cont _ (hexp.comp glue_cont)
    rw [integral_mp (glue_measurePreserving ν) hexp.aestronglyMeasurable, integral_prod _ hi]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    have e1 : ∀ g : Fin T → Site m → G, Real.exp (action w (glue (x, g))) =
        ∏ t, (Real.exp (action w (x t)) * ⟪F0 (x t), F0 (act (g t) (x (finRotate T t)))⟫) := by
      intro g
      rw [action_glue, Real.exp_sum]
      refine Finset.prod_congr rfl fun t _ => ?_
      rw [hF0i, Real.exp_add]
    simp only [e1]
    rw [integral_fintype_prod_eq_prod (fun t (g : Site m → G) =>
      Real.exp (action w (x t)) * ⟪F0 (x t), F0 (act g (x (finRotate T t)))⟫)]
    simp only [integral_const_mul, ← hV, v, real_inner_smul_left, real_inner_smul_right]
    have e3 : ∏ t, Real.exp (action w (x t)) = (∏ t, Real.exp (action w (x t) / 2)) *
        ∏ t, Real.exp (action w (x (finRotate T t)) / 2) := by
      rw [Equiv.prod_comp (finRotate T) (fun t => Real.exp (action w (x t) / 2)),
        ← Finset.prod_mul_distrib]
      refine Finset.prod_congr rfl fun t _ => ?_
      rw [← Real.exp_add]; congr 1; ring
    rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib, Finset.prod_mul_distrib, e3]
    ring

end

end QV.YangMills.Transfer

#print axioms QV.YangMills.Transfer.exists_feature
