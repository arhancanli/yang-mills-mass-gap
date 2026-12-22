import Mathlib

/-!
# Part 1: cyclic integrals of a positive kernel are power sums

`X` is a compact space with a finite measure, `v : X → H` a continuous map to a
real Hilbert space, `K x y = ⟪v x, v y⟫`. The operator `A = ∫ v x ⊗ v x` is
compact, symmetric and nonnegative; its eigenvalues `l i` are summable and the
`n`-fold cyclic integral of `K` is `∑ l i ^ n` for every `n ≥ 1`.
Every continuous symmetric positive semidefinite kernel has this form.
-/

namespace QV.YangMills.Transfer

set_option linter.unusedSectionVars false

open MeasureTheory InnerProductSpace Filter Topology Module.End

noncomputable section

local notation "⟪" x ", " y "⟫" => inner ℝ x y

section Dini

variable {X : Type*} [TopologicalSpace X] [CompactSpace X] [MeasurableSpace X]
  [OpensMeasurableSpace X]

lemma integrable_of_cont {E : Type*} [NormedAddCommGroup E] (μ : Measure X)
    [IsFiniteMeasure μ] {f : X → E} (hf : Continuous f) : Integrable f μ :=
  hf.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace f)

/-- A pointwise convergent series of nonnegative continuous functions with a
continuous sum may be integrated term by term (any index type). -/
lemma hasSum_integral_dini {ι : Type*} (μ : Measure X) [IsFiniteMeasure μ]
    {f : ι → X → ℝ} {F : X → ℝ} (hf : ∀ i, Continuous (f i)) (hF : Continuous F)
    (h0 : ∀ i x, 0 ≤ f i x) (h : ∀ x, HasSum (fun i => f i x) (F x)) :
    HasSum (fun i => ∫ x, f i x ∂μ) (∫ x, F x ∂μ) := by
  classical
  let G : Finset ι → C(X, ℝ) := fun s => ⟨fun x => ∑ i ∈ s, f i x, by fun_prop⟩
  let F' : C(X, ℝ) := ⟨F, hF⟩
  have hmono : Monotone G := by
    intro s t hst x
    exact Finset.sum_le_sum_of_subset_of_nonneg hst fun i _ _ => h0 i x
  have hlim : Tendsto G atTop (𝓝 F') := by
    refine ContinuousMap.tendsto_of_monotone_of_pointwise hmono fun x => ?_
    have h1 : Tendsto (fun s : Finset ι => ∑ i ∈ s, f i x) atTop (𝓝 (F x)) := by
      simpa [HasSum] using h x
    exact h1
  have hnorm : Tendsto (fun s => ‖G s - F'‖ * μ.real Set.univ) atTop (𝓝 0) := by
    have := (tendsto_iff_norm_sub_tendsto_zero.mp hlim).mul_const (μ.real Set.univ)
    simpa using this
  have hint : Tendsto (fun s => ∫ x, G s x ∂μ) atTop (𝓝 (∫ x, F x ∂μ)) := by
    rw [tendsto_iff_norm_sub_tendsto_zero]
    refine squeeze_zero (fun _ => norm_nonneg _) (fun s => ?_) hnorm
    rw [← integral_sub (integrable_of_cont μ (G s).continuous) (integrable_of_cont μ hF)]
    refine norm_integral_le_of_norm_le_const (Eventually.of_forall fun x => ?_)
    exact (G s - F').norm_coe_le_norm x
  have hsum : ∀ s : Finset ι, ∫ x, G s x ∂μ = ∑ i ∈ s, ∫ x, f i x ∂μ := fun s =>
    integral_finsetSum s fun i _ => integrable_of_cont μ (hf i)
  simp only [hsum] at hint
  simpa [HasSum] using hint

/-- The integral of a continuous function with values in a closed subspace. -/
lemma integral_mem_sub {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    (μ : Measure X) [IsFiniteMeasure μ] (S : Submodule ℝ E) (hS : IsClosed (S : Set E))
    {f : X → E} (hf : Continuous f) (h : ∀ x, f x ∈ S) : ∫ x, f x ∂μ ∈ S := by
  have hc : CompleteSpace S := hS.completeSpace_coe
  have hg : Continuous fun x => (⟨f x, h x⟩ : S) := hf.subtype_mk h
  have h1 := ContinuousLinearMap.integral_comp_comm (𝕜 := ℝ) S.subtypeL (integrable_of_cont μ hg)
  have h2 : ∫ x, f x ∂μ = S.subtypeL (∫ x, (⟨f x, h x⟩ : S) ∂μ) := h1
  rw [h2]
  exact (∫ x, (⟨f x, h x⟩ : S) ∂μ).2

end Dini

section Eigen

universe uH

variable {H : Type uH} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H]

/-- Orthonormal set in a complete subspace that detects orthogonality to it. -/
lemma exists_basis_sub (W : Submodule ℝ H) [CompleteSpace W] :
    ∃ w : Set W, Orthonormal ℝ ((↑) : w → W) ∧
      ∀ x : H, (∀ i : w, ⟪x, ((i : W) : H)⟫ = 0) → ∀ y ∈ W, ⟪x, y⟫ = 0 := by
  obtain ⟨w, b, hb⟩ := exists_hilbertBasis ℝ W
  refine ⟨w, by rw [← hb]; exact b.orthonormal, fun x hx y hy => ?_⟩
  have h1 := (b.hasSum_repr ⟨y, hy⟩).mapL ((innerSL ℝ x) ∘L W.subtypeL)
  have h2 : ∀ i, ((innerSL ℝ x) ∘L W.subtypeL) (b.repr ⟨y, hy⟩ i • b i) = 0 := by
    intro i
    have h4 : ((innerSL ℝ x) ∘L W.subtypeL) (b i) = 0 := by rw [hb]; exact hx i
    rw [map_smul, h4, smul_zero]
  simp only [h2] at h1
  exact h1.unique hasSum_zero

/-- A compact symmetric operator has a Hilbert basis of eigenvectors. -/
lemma exists_eigenbasis (T : H →L[ℝ] H) (hT : IsCompactOperator T)
    (hs : (T : H →ₗ[ℝ] H).IsSymmetric) :
    ∃ (ι : Type uH) (b : HilbertBasis ι ℝ H) (l : ι → ℝ), ∀ i, T (b i) = l i • b i := by
  have hmem : ∀ μ x, x ∈ eigenspace (T : Module.End ℝ H) μ ↔ T x = μ • x :=
    fun μ x => mem_eigenspace_iff
  have hc : ∀ μ, CompleteSpace (eigenspace (T : Module.End ℝ H) μ) := fun μ => by
    have h1 : IsClosed (eigenspace (T : Module.End ℝ H) μ : Set H) := by
      have h2 : (eigenspace (T : Module.End ℝ H) μ : Set H) = {x | T x = μ • x} := by
        ext x; exact hmem μ x
      rw [h2]; exact isClosed_eq T.continuous (continuous_const_smul μ)
    exact h1.completeSpace_coe
  choose w how hw using fun μ => exists_basis_sub (eigenspace (T : Module.End ℝ H) μ)
  have he : Orthonormal ℝ (fun a : (Σ μ, w μ) =>
      ((a.2 : eigenspace (T : Module.End ℝ H) a.1) : H)) :=
    hs.orthogonalFamily_eigenspaces.orthonormal_sigma_orthonormal how
  have hsp : (Submodule.span ℝ (Set.range fun a : (Σ μ, w μ) =>
      ((a.2 : eigenspace (T : Module.End ℝ H) a.1) : H)))ᗮ = ⊥ := by
    rw [eq_bot_iff, ← ContinuousLinearMap.orthogonalComplement_iSup_eigenspaces_eq_bot hT hs,
      ← Submodule.iInf_orthogonal]
    intro x hx
    rw [Submodule.mem_iInf]
    intro μ
    rw [Submodule.mem_orthogonal']
    exact hw μ x fun i =>
      (Submodule.mem_orthogonal' _ _).mp hx _ (Submodule.subset_span ⟨⟨μ, i⟩, rfl⟩)
  refine ⟨(Σ μ, w μ), HilbertBasis.mkOfOrthogonalEqBot he hsp, fun a => a.1, fun a => ?_⟩
  rw [HilbertBasis.coe_mkOfOrthogonalEqBot]
  exact (hmem _ _).mp (a.2 : eigenspace (T : Module.End ℝ H) a.1).2

/-- Reindex a nonnegative summable family by `ℕ`, keeping all power sums. -/
lemma exists_nat_family {ι : Type*} {l : ι → ℝ} (h0 : ∀ i, 0 ≤ l i) (hs : Summable l) :
    ∃ q : ℕ → ℝ, (∀ i, 0 ≤ q i) ∧ Summable q ∧
      ∀ (m : ℕ) (s : ℝ), HasSum (fun i => l i ^ (m+1)) s → HasSum (fun i => q i ^ (m+1)) s := by
  classical
  have hc : Countable (Function.support l) := hs.countable_support
  obtain ⟨f, hf⟩ := hc.exists_injective_nat
  let q : ℕ → ℝ := Function.extend f (fun s => l s) 0
  have hq : ∀ s, q (f s) = l s := fun s => hf.extend_apply _ _ s
  have hq0 : ∀ k, k ∉ Set.range f → q k = 0 := fun k hk => by
    have : ¬ ∃ a, f a = k := hk
    simp [q, Function.extend_apply' _ _ _ this]
  have key : ∀ (m : ℕ) (s : ℝ), HasSum (fun i => l i ^ (m+1)) s →
      HasSum (fun i => q i ^ (m+1)) s := by
    intro m s h
    rw [← hf.hasSum_iff (fun k hk => by rw [hq0 k hk]; simp)]
    have h1 : ((fun i => q i ^ (m+1)) ∘ f) =
        (fun i => l i ^ (m+1)) ∘ ((↑) : Function.support l → ι) := by
      funext s; simp [hq]
    rw [h1, hasSum_subtype_iff_of_support_subset]
    · exact h
    · intro i hi
      simp only [Function.mem_support] at hi ⊢
      intro h2; rw [h2] at hi; simp at hi
  refine ⟨q, fun k => ?_, ?_, key⟩
  · by_cases hk : k ∈ Set.range f
    · obtain ⟨s, rfl⟩ := hk; rw [hq]; exact h0 _
    · rw [hq0 k hk]
  · have := key 0 _ (by simpa using hs.hasSum)
    simpa using this.summable

end Eigen

section Feature

variable {X : Type*} [TopologicalSpace X] [CompactSpace X] [MeasurableSpace X]
  [OpensMeasurableSpace X]
  {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- `v x ⊗ v x`. -/
def P (v : X → H) (x : X) : H →L[ℝ] H := rankOne ℝ (v x) (v x)

lemma P_apply (v : X → H) (x : X) (a : H) : P v x a = ⟪v x, a⟫ • v x := rfl

lemma P_cont {v : X → H} (hv : Continuous v) : Continuous (P v) := by
  unfold P
  exact ((rankOne ℝ (E := H) (F := H)).continuous.comp hv).clm_apply hv

/-- `∫ v x ⊗ v x`. -/
def A (μ : Measure X) (v : X → H) : H →L[ℝ] H := ∫ x, P v x ∂μ

variable [CompleteSpace H] (μ : Measure X) [IsFiniteMeasure μ] {v : X → H} (hv : Continuous v)
include hv

lemma inner_A (a b : H) : ⟪a, A μ v b⟫ = ∫ x, ⟪v x, a⟫ * ⟪v x, b⟫ ∂μ := by
  have hi := integrable_of_cont μ (P_cont hv)
  unfold A
  rw [ContinuousLinearMap.integral_apply hi]
  have hi2 : Integrable (fun x => P v x b) μ :=
    integrable_of_cont μ ((P_cont hv).clm_apply continuous_const)
  have := (innerSL ℝ a).integral_comp_comm hi2
  simp only [innerSL_apply_apply] at this
  rw [← this]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  simp only [P_apply, inner_smul_right, real_inner_comm a]
  ring

lemma A_symm : ((A μ v : H →L[ℝ] H) : H →ₗ[ℝ] H).IsSymmetric := by
  intro a b
  change ⟪A μ v a, b⟫ = ⟪a, A μ v b⟫
  rw [real_inner_comm, inner_A μ hv, inner_A μ hv]
  simp only [mul_comm]

lemma A_compact : IsCompactOperator (A μ v : H →L[ℝ] H) := by
  have hS : IsClosed (compactOperator (RingHom.id ℝ) H H : Set (H →L[ℝ] H)) :=
    isClosed_setOfPred_isCompactOperator
  refine integral_mem_sub μ _ hS (P_cont hv) fun x => ?_
  change IsCompactOperator (rankOne ℝ (v x) (v x))
  rw [rankOne_def']
  exact (isCompactOperator_of_locallyCompactSpace_dom (innerSL ℝ (v x))).clm_comp
    (ContinuousLinearMap.toSpanSingleton ℝ (v x))

/-- The trace formula in operator form. -/
theorem exists_eigen_family : ∃ q : ℕ → ℝ, (∀ i, 0 ≤ q i) ∧ Summable q ∧
    ∀ m : ℕ, HasSum (fun i => q i ^ (m+1)) (∫ x, ⟪v x, (A μ v ^ m) (v x)⟫ ∂μ) := by
  obtain ⟨ι, b, l, hl⟩ := exists_eigenbasis (A μ v) (A_compact μ hv) (A_symm μ hv)
  have hbb : ∀ i, ⟪b i, b i⟫ = 1 := fun i => by
    rw [real_inner_self_eq_norm_sq, b.orthonormal.1 i]; norm_num
  have hlv : ∀ i, l i = ∫ x, ⟪v x, b i⟫ * ⟪v x, b i⟫ ∂μ := fun i => by
    rw [← inner_A μ hv, hl i, inner_smul_right, hbb, mul_one]
  have h0 : ∀ i, 0 ≤ l i := fun i => by
    rw [hlv i]; exact integral_nonneg fun x => mul_self_nonneg _
  have hpow : ∀ (m : ℕ) i y, ⟪b i, (A μ v ^ m) y⟫ = l i ^ m * ⟪b i, y⟫ := by
    intro m
    induction m with
    | zero => intro i y; simp
    | succ m ih =>
      intro i y
      have h1 : (A μ v ^ (m+1)) y = A μ v ((A μ v ^ m) y) := by rw [pow_succ']; rfl
      have h2 : ⟪b i, A μ v ((A μ v ^ m) y)⟫ = ⟪A μ v (b i), (A μ v ^ m) y⟫ :=
        (A_symm μ hv (b i) _).symm
      rw [h1, h2, hl i, real_inner_smul_left, ih]
      ring
  have main : ∀ m : ℕ, HasSum (fun i => l i ^ (m+1)) (∫ x, ⟪v x, (A μ v ^ m) (v x)⟫ ∂μ) := by
    intro m
    have h1 := hasSum_integral_dini μ (f := fun i x => l i ^ m * (⟪v x, b i⟫ * ⟪v x, b i⟫))
      (F := fun x => ⟪v x, (A μ v ^ m) (v x)⟫) (fun i => by fun_prop) (by fun_prop)
      (fun i x => mul_nonneg (pow_nonneg (h0 i) m) (mul_self_nonneg _)) (fun x => by
        have := b.hasSum_inner_mul_inner (v x) ((A μ v ^ m) (v x))
        simp only [hpow] at this
        exact this.congr_fun fun i => by rw [real_inner_comm (v x) (b i)]; ring)
    simp only [integral_const_mul, ← hlv, ← pow_succ] at h1
    exact h1
  have hs : Summable l := by simpa using (main 0).summable
  obtain ⟨q, q0, qs, hq⟩ := exists_nat_family h0 hs
  exact ⟨q, q0, qs, fun m => hq m _ (main m)⟩

end Feature

section Chain

variable {X : Type*} {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- Ordered product of the rank-one operators along an open chain. -/
def chain (v : X → H) : (m : ℕ) → (Fin m → X) → (H →L[ℝ] H)
  | 0, _ => 1
  | m+1, y => P v (y 0) * chain v m (fun i => y i.succ)

lemma chain_open (v : X → H) : ∀ (m : ℕ) (x : Fin (m+1) → X) (b : H),
    (∏ t : Fin m, ⟪v (x t.castSucc), v (x t.succ)⟫) * ⟪v (x (Fin.last m)), b⟫ =
      ⟪v (x 0), chain v m (fun i => x i.succ) b⟫
  | 0, x, b => by simp [chain]
  | m+1, x, b => by
    have ih := chain_open v m (fun i => x i.succ) b
    rw [Fin.prod_univ_succ, mul_assoc]
    simp only [Fin.succ_castSucc, Fin.succ_last] at ih
    have h1 : chain v (m+1) (fun i => x i.succ) b =
        ⟪v (x (Fin.succ 0)), chain v m (fun i => x i.succ.succ) b⟫ • v (x (Fin.succ 0)) := rfl
    rw [h1, inner_smul_right, ← ih, Fin.castSucc_zero, mul_comm]

lemma cyclic_eq (v : X → H) (m : ℕ) (x : Fin (m+1) → X) :
    ∏ t, ⟪v (x t), v (x (finRotate (m+1) t))⟫ =
      ⟪v (x 0), chain v m (fun i => x i.succ) (v (x 0))⟫ := by
  rw [← chain_open, Fin.prod_univ_castSucc]
  simp only [finRotate_apply, Fin.coeSucc_eq_succ, Fin.last_add_one]

variable [TopologicalSpace X] [CompactSpace X] [SecondCountableTopology X] [MeasurableSpace X]
  [OpensMeasurableSpace X]

lemma chain_cont {v : X → H} (hv : Continuous v) : ∀ m, Continuous (chain v m)
  | 0 => continuous_const
  | m+1 => ((P_cont hv).comp (continuous_apply 0)).mul
      ((chain_cont hv m).comp (by fun_prop))

variable [CompleteSpace H] (μ : Measure X) [IsFiniteMeasure μ] {v : X → H} (hv : Continuous v)
include hv

lemma integral_chain : ∀ m, ∫ y, chain v m y ∂(Measure.pi fun _ : Fin m => μ) = A μ v ^ m
  | 0 => by
    simp only [chain, pow_zero, integral_const]
    simp [Measure.real]
  | m+1 => by
    let g : X × (Fin m → X) → (H →L[ℝ] H) := fun p => P v p.1 * chain v m p.2
    have hg : Continuous g := ((P_cont hv).comp continuous_fst).mul
      ((chain_cont hv m).comp continuous_snd)
    have h1 := (measurePreserving_piFinSuccAbove (fun _ : Fin (m+1) => μ) 0).integral_comp' g
    have h2 : ∀ y : Fin (m+1) → X,
        g (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (m+1) => X) 0 y) = chain v (m+1) y :=
      fun y => rfl
    simp only [h2] at h1
    rw [h1, integral_prod g (integrable_of_cont _ hg)]
    have hc : Integrable (chain v m) (Measure.pi fun _ : Fin m => μ) :=
      integrable_of_cont _ (chain_cont hv m)
    have h3 : ∀ a, ∫ z, g (a, z) ∂(Measure.pi fun _ : Fin m => μ) = P v a * A μ v ^ m := by
      intro a
      have h4 := (ContinuousLinearMap.compL ℝ H H H (P v a)).integral_comp_comm hc
      rw [integral_chain m] at h4
      exact h4
    simp only [h3]
    have h5 := ((ContinuousLinearMap.compL ℝ H H H).flip (A μ v ^ m)).integral_comp_comm
      (integrable_of_cont μ (P_cont hv))
    rw [pow_succ']
    exact h5

lemma integral_cyclic (m : ℕ) :
    ∫ x, ∏ t, ⟪v (x t), v (x (finRotate (m+1) t))⟫ ∂(Measure.pi fun _ : Fin (m+1) => μ) =
      ∫ x, ⟪v x, (A μ v ^ m) (v x)⟫ ∂μ := by
  let g : X × (Fin m → X) → ℝ := fun p => ⟪v p.1, chain v m p.2 (v p.1)⟫
  have hg : Continuous g := (hv.comp continuous_fst).inner
    (((chain_cont hv m).comp continuous_snd).clm_apply (hv.comp continuous_fst))
  have h1 := (measurePreserving_piFinSuccAbove (fun _ : Fin (m+1) => μ) 0).integral_comp' g
  have h2 : ∀ x : Fin (m+1) → X,
      g (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (m+1) => X) 0 x) =
        ∏ t, ⟪v (x t), v (x (finRotate (m+1) t))⟫ := fun x => (cyclic_eq v m x).symm
  simp only [h2] at h1
  rw [h1, integral_prod g (integrable_of_cont _ hg)]
  refine integral_congr_ae (Eventually.of_forall fun a => ?_)
  have hc : Integrable (chain v m) (Measure.pi fun _ : Fin m => μ) :=
    integrable_of_cont _ (chain_cont hv m)
  have hc2 : Integrable (fun z => chain v m z (v a)) (Measure.pi fun _ : Fin m => μ) :=
    integrable_of_cont _ ((chain_cont hv m).clm_apply continuous_const)
  have h3 := (innerSL ℝ (v a)).integral_comp_comm hc2
  simp only [innerSL_apply_apply] at h3
  change ∫ z, ⟪v a, chain v m z (v a)⟫ ∂_ = _
  rw [h3, ← ContinuousLinearMap.integral_apply hc, integral_chain μ hv]

/-- **Trace formula, feature-map form.** All cyclic integrals of the kernel
`⟪v x, v y⟫` are power sums of one nonnegative summable sequence. -/
theorem trace_feature : ∃ q : ℕ → ℝ, (∀ i, 0 ≤ q i) ∧ Summable q ∧
    ∀ n : ℕ, 1 ≤ n →
      HasSum (fun i => q i ^ n)
        (∫ x, ∏ t, ⟪v (x t), v (x (finRotate n t))⟫ ∂(Measure.pi fun _ : Fin n => μ)) := by
  obtain ⟨q, q0, qs, hq⟩ := exists_eigen_family μ hv
  refine ⟨q, q0, qs, fun n hn => ?_⟩
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  rw [integral_cyclic μ hv m]
  exact hq m

end Chain

end

end QV.YangMills.Transfer

#print axioms QV.YangMills.Transfer.trace_feature
