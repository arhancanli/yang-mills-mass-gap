import SlabOp

/-!
# The spectral decomposition of a kernel of positive type

`v : X → H` is a continuous map to a real Hilbert space, `K (x, y) = ⟪v x, v y⟫`.  Every continuous
kernel of positive type has this form.  `exists_spectral`: the operator with kernel `K` on `L² (μ)`
has an orthonormal basis of eigenvectors with eigenvalues `l i ≥ 0` (all of `L²`, so eigenvalue zero
included), such that

* `∑ l i ^ n` is the `n`-fold cyclic integral of `K` for every `n ≥ 1`;
* `∑ l i ⟪b i, Op k (b i)⟫ = ∫∫ k (x, y) K (y, x)` for every continuous kernel `k`.

The index type is a `Type` because `L²` is separable.
-/

namespace QV.Continuum.Slab

open MeasureTheory Filter Topology QV.YangMills.Transfer
open scoped ComplexConjugate InnerProductSpace

set_option linter.unusedSectionVars false

noncomputable section

variable {X : Type*} [TopologicalSpace X] [CompactSpace X] [RegularSpace X]
  [SecondCountableTopology X] [MeasurableSpace X] [BorelSpace X]
  (μ : Measure X) [IsProbabilityMeasure μ]
  {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H]
  (v : C(X, H))

/-- the kernel `⟪v x, v y⟫` -/
def Kv : C(X × X, ℂ) := ⟨fun p => ((⟪v p.1, v p.2⟫_ℝ : ℝ) : ℂ), by fun_prop⟩

lemma adj_Kv : adj (Kv v) = Kv v := by
  ext p
  change conj ((⟪v p.2, v p.1⟫_ℝ : ℝ) : ℂ) = ((⟪v p.1, v p.2⟫_ℝ : ℝ) : ℂ)
  rw [Complex.conj_ofReal, real_inner_comm]

/-- the function `x ↦ ⟪v x, h⟫` -/
def ev (h : H) : C(X, ℂ) := ⟨fun x => ((⟪v x, h⟫_ℝ : ℝ) : ℂ), by fun_prop⟩

/-- `h` goes to the class of the function `x ↦ ⟪v x, h⟫`. -/
def SS : H →L[ℝ] Lp ℂ 2 μ :=
  LinearMap.mkContinuous
    { toFun := fun h => cl μ (ev v h)
      map_add' := fun a b => by
        rw [← map_add]; congr 1; ext x
        change ((⟪v x, a + b⟫_ℝ : ℝ) : ℂ) = ((⟪v x, a⟫_ℝ : ℝ) : ℂ) + ((⟪v x, b⟫_ℝ : ℝ) : ℂ)
        rw [inner_add_right]; push_cast; rfl
      map_smul' := fun c a => by
        have h1 : ev v (c • a) = (c : ℂ) • ev v a := by
          ext x
          change ((⟪v x, c • a⟫_ℝ : ℝ) : ℂ) = (c : ℂ) * ((⟪v x, a⟫_ℝ : ℝ) : ℂ)
          rw [real_inner_smul_right]; push_cast; rfl
        refine (congrArg (cl μ) h1).trans ((map_smul
          (ContinuousMap.toLp 2 μ ℂ : C(X, ℂ) →L[ℂ] Lp ℂ 2 μ) (c : ℂ) (ev v a)).trans ?_)
        exact Complex.coe_smul c _ }
    (‖(ContinuousMap.toLp 2 μ ℂ : C(X, ℂ) →L[ℂ] Lp ℂ 2 μ)‖ * ‖v‖) fun h => by
      refine (ContinuousLinearMap.le_opNorm
        (ContinuousMap.toLp 2 μ ℂ : C(X, ℂ) →L[ℂ] Lp ℂ 2 μ) _).trans ?_
      rw [mul_assoc]
      refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
      refine (ContinuousMap.norm_le _ (by positivity)).mpr fun x => ?_
      change ‖((⟪v x, h⟫_ℝ : ℝ) : ℂ)‖ ≤ _
      rw [Complex.norm_real]
      exact (norm_inner_le_norm _ _).trans
        (mul_le_mul_of_nonneg_right (v.norm_coe_le_norm x) (norm_nonneg _))

lemma SS_apply (h : H) : SS μ v h = cl μ (ev v h) := rfl

lemma inner_SS (h h' : H) : ⟪SS μ v h, SS μ v h'⟫_ℂ = ((⟪h, A μ v h'⟫_ℝ : ℝ) : ℂ) := by
  rw [SS_apply, SS_apply, inner_cl, inner_A μ v.continuous, ← integral_complex_ofReal]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  change ((⟪v x, h'⟫_ℝ : ℝ) : ℂ) * conj ((⟪v x, h⟫_ℝ : ℝ) : ℂ) = ((_ : ℝ) : ℂ)
  rw [Complex.conj_ofReal]; push_cast; ring

lemma feat_Kv (x : X) : feat μ (Kv v) x = SS μ v (v x) := by
  rw [SS_apply]
  change cl μ _ = cl μ _
  congr 1; ext y
  change conj ((⟪v x, v y⟫_ℝ : ℝ) : ℂ) = ((⟪v y, v x⟫_ℝ : ℝ) : ℂ)
  rw [Complex.conj_ofReal, real_inner_comm]

/-- The operator with kernel `K` acts on the functions `⟪v x, h⟫` as `A = ∫ v x ⊗ v x`. -/
lemma Op_SS (h : H) : Op μ (Kv v) (SS μ v h) = SS μ v (A μ v h) := by
  change cl μ _ = cl μ _
  congr 1; ext x
  change ⟪feat μ (Kv v) x, SS μ v h⟫_ℂ = ((⟪v x, A μ v h⟫_ℝ : ℝ) : ℂ)
  rw [feat_Kv, inner_SS]

/-- For `f` orthogonal to all functions `⟪v x, a i⟫`, `a` an orthonormal basis, `Op K f = 0`. -/
lemma Op_eq_zero {α : Type*} (a : HilbertBasis α ℝ H) (f : Lp ℂ 2 μ)
    (hf : ∀ i, ⟪SS μ v (a i), f⟫_ℂ = 0) : Op μ (Kv v) f = 0 := by
  have h0 : ∀ h, ⟪f, SS μ v h⟫_ℂ = 0 := by
    intro h
    have h1 := (a.hasSum_repr h).mapL (((innerSL ℂ f).restrictScalars ℝ).comp (SS μ v))
    have h2 : ∀ i, (((innerSL ℂ f).restrictScalars ℝ).comp (SS μ v)) (a.repr h i • a i) = 0 := by
      intro i
      rw [map_smul]
      have h3 : (((innerSL ℂ f).restrictScalars ℝ).comp (SS μ v)) (a i) = 0 := by
        change ⟪f, SS μ v (a i)⟫_ℂ = 0
        rw [← inner_conj_symm, hf, map_zero]
      rw [h3, smul_zero]
    simp only [h2] at h1
    exact h1.unique hasSum_zero
  change cl μ _ = 0
  rw [← map_zero (ContinuousMap.toLp 2 μ ℂ : C(X, ℂ) →L[ℂ] Lp ℂ 2 μ)]
  congr 1; ext x
  change ⟪feat μ (Kv v) x, f⟫_ℂ = 0
  rw [feat_Kv, ← inner_conj_symm, h0, map_zero]

lemma inner_SS_Op (k : C(X × X, ℂ)) (h : H) :
    ⟪SS μ v h, Op μ k (SS μ v h)⟫_ℂ
      = ∫ p : X × X, k p * (((⟪v p.2, h⟫_ℝ * ⟪v p.1, h⟫_ℝ : ℝ)) : ℂ) ∂(μ.prod μ) := by
  rw [SS_apply, Op_cl, inner_cl, integral_prod _ (integrable_of_cont _ (by fun_prop))]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  change (∫ y, k (x, y) * ((⟪v y, h⟫_ℝ : ℝ) : ℂ) ∂μ) * conj ((⟪v x, h⟫_ℝ : ℝ) : ℂ) = _
  rw [Complex.conj_ofReal, ← integral_mul_const]
  refine integral_congr_ae (Eventually.of_forall fun y => ?_)
  push_cast; ring

lemma exists_reindex {E ι ι' : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    [CompleteSpace E] (b : HilbertBasis ι ℂ E) (s : ι' ≃ ι) :
    ∃ b' : HilbertBasis ι' ℂ E, ∀ i, b' i = b (s i) := by
  have h : ⊤ ≤ (Submodule.span ℂ (Set.range fun i => b (s i))).topologicalClosure := by
    rw [show (Set.range fun i => b (s i)) = Set.range b from s.surjective.range_comp b]
    exact b.dense_span.ge
  exact ⟨HilbertBasis.mk (b.orthonormal.comp s s.injective) h,
    fun i => congrFun (HilbertBasis.coe_mk _ h) i⟩

/-- **Spectral decomposition of a kernel of positive type.** -/
theorem exists_spectral [μ.IsOpenPosMeasure] :
    ∃ (ι : Type) (b : HilbertBasis ι ℂ (Lp ℂ 2 μ)) (l : ι → ℝ), (∀ i, 0 ≤ l i) ∧
      (∀ i, Op μ (Kv v) (b i) = (l i : ℂ) • b i) ∧
      (∀ n : ℕ, 1 ≤ n → HasSum (fun i => l i ^ n)
        (∫ x, ∏ t, ⟪v (x t), v (x (finRotate n t))⟫_ℝ ∂(Measure.pi fun _ : Fin n => μ))) ∧
      ∀ k : C(X × X, ℂ), HasSum (fun i => (l i : ℂ) * mat μ b k i i)
        (∫ p : X × X, k p * Kv v (p.2, p.1) ∂(μ.prod μ)) := by
  classical
  have hv := v.continuous
  obtain ⟨α, a, q, hq⟩ := exists_eigenbasis (A μ v) (A_compact μ hv) (A_symm μ hv)
  have haa : ∀ i, ⟪a i, a i⟫_ℝ = 1 := fun i => by
    rw [real_inner_self_eq_norm_sq, a.orthonormal.1 i]; norm_num
  have hqv : ∀ i, q i = ∫ x, ⟪v x, a i⟫_ℝ * ⟪v x, a i⟫_ℝ ∂μ := fun i => by
    rw [← inner_A μ hv, hq i, inner_smul_right, haa, mul_one]
  have q0 : ∀ i, 0 ≤ q i := fun i => by
    rw [hqv i]; exact integral_nonneg fun x => mul_self_nonneg _
  have hpow : ∀ (m : ℕ) i y, ⟪a i, (A μ v ^ m) y⟫_ℝ = q i ^ m * ⟪a i, y⟫_ℝ := by
    intro m
    induction m with
    | zero => intro i y; simp
    | succ m ih =>
      intro i y
      have h1 : (A μ v ^ (m+1)) y = A μ v ((A μ v ^ m) y) := by rw [pow_succ']; rfl
      have h2 : ⟪a i, A μ v ((A μ v ^ m) y)⟫_ℝ = ⟪A μ v (a i), (A μ v ^ m) y⟫_ℝ :=
        (A_symm μ hv (a i) _).symm
      rw [h1, h2, hq i, real_inner_smul_left, ih]
      ring
  have main : ∀ m : ℕ, HasSum (fun i => q i ^ (m+1)) (∫ x, ⟪v x, (A μ v ^ m) (v x)⟫_ℝ ∂μ) := by
    intro m
    have h1 := hasSum_integral_dini μ
      (f := fun i x => q i ^ m * (⟪v x, a i⟫_ℝ * ⟪v x, a i⟫_ℝ))
      (F := fun x => ⟪v x, (A μ v ^ m) (v x)⟫_ℝ) (fun i => by fun_prop) (by fun_prop)
      (fun i x => mul_nonneg (pow_nonneg (q0 i) m) (mul_self_nonneg _)) (fun x => by
        have := a.hasSum_inner_mul_inner (v x) ((A μ v ^ m) (v x))
        simp only [hpow] at this
        exact this.congr_fun fun i => by rw [real_inner_comm (v x) (a i)]; ring)
    simp only [integral_const_mul, ← hqv, ← pow_succ] at h1
    exact h1
  have qs : Summable q := by simpa using (main 0).summable
  -- the functions with nonzero eigenvalue
  let σ : Set α := Function.support q
  have hσc : Countable σ := qs.countable_support
  have qpos : ∀ i : σ, 0 < q i := fun i => lt_of_le_of_ne (q0 i) (Ne.symm i.2)
  have hinn : ∀ i j, ⟪SS μ v (a i), SS μ v (a j)⟫_ℂ = if i = j then (q j : ℂ) else 0 := by
    intro i j
    rw [inner_SS, hq j, real_inner_smul_right]
    split_ifs with h
    · subst h; rw [haa, mul_one]
    · rw [a.orthonormal.2 h, mul_zero]; rfl
  have hzero : ∀ i, i ∉ σ → SS μ v (a i) = 0 := by
    intro i hi
    have h1 := hinn i i
    rw [if_pos rfl, Function.notMem_support.mp hi] at h1
    exact inner_self_eq_zero.mp (h1.trans Complex.ofReal_zero)
  have hzero' : ∀ i, i ∉ σ → ∀ x, ⟪v x, a i⟫_ℝ = 0 := by
    intro i hi x
    have h1 : ev v (a i) = 0 := ContinuousMap.toLp_injective (p := 2) (𝕜 := ℂ) μ
      ((hzero i hi).trans (map_zero _).symm)
    have h2 := congrArg (fun f : C(X, ℂ) => f x) h1
    exact Complex.ofReal_eq_zero.mp h2
  let φ : σ → Lp ℂ 2 μ := fun i => (((√(q i))⁻¹ : ℝ) : ℂ) • SS μ v (a i)
  have hφ : Orthonormal ℂ φ := by
    rw [orthonormal_iff_ite]
    intro i j
    simp only [φ, inner_smul_left, inner_smul_right, hinn, Complex.conj_ofReal]
    by_cases h : i = j
    · subst h
      rw [if_pos rfl, if_pos rfl]
      have h1 : (√(q i))⁻¹ * ((√(q i))⁻¹ * q i) = 1 := by
        have h2 : √(q i) ≠ 0 := (Real.sqrt_pos.mpr (qpos i)).ne'
        have h3 : √(q i) * √(q i) = q i := Real.mul_self_sqrt (q0 i)
        field_simp
        rw [sq]; exact h3.symm
      exact_mod_cast h1
    · rw [if_neg h, if_neg (fun h' => h (Subtype.ext h')), mul_zero, mul_zero]
  have hφS : ∀ i : σ, SS μ v (a i) = ((√(q i) : ℝ) : ℂ) • φ i := by
    intro i
    simp only [φ, smul_smul]
    rw [← Complex.ofReal_mul, mul_inv_cancel₀ (Real.sqrt_pos.mpr (qpos i)).ne', Complex.ofReal_one,
      one_smul]
  have hOpφ : ∀ i : σ, Op μ (Kv v) (φ i) = (q i : ℂ) • φ i := by
    intro i
    simp only [φ]
    rw [map_smul, Op_SS, hq, smul_comm]
    congr 1
    rw [map_smul]
    exact (Complex.coe_smul (q i) _).symm
  -- extension to a basis of the whole space
  obtain ⟨w, b, hw, hb⟩ := hφ.toSubtypeRange.exists_hilbertBasis_extension
  have hwc : Countable w := by
    have h1 : ∀ x y : w, x ≠ y → 1 ≤ dist (x : Lp ℂ 2 μ) y := by
      intro x y hxy
      have ho := b.orthonormal
      rw [hb] at ho
      have h2 : ‖(x : Lp ℂ 2 μ) - y‖ ^ 2 = 2 := by
        rw [@norm_sub_sq ℂ, ho.2 hxy, ho.1 x, ho.1 y]; norm_num
      rw [dist_eq_norm]
      nlinarith [norm_nonneg ((x : Lp ℂ 2 μ) - y)]
    have h2 : DiscreteTopology w :=
      DiscreteTopology.of_forall_le_dist one_pos fun x y hxy => h1 x y hxy
    have h3 : Fact ((2 : ENNReal) ≠ ⊤) := ⟨by norm_num⟩
    have h4 : SecondCountableTopology w := inferInstance
    exact countable_of_Lindelof_of_discrete
  let e : σ → w := fun i => ⟨φ i, hw ⟨i, rfl⟩⟩
  have he : Function.Injective e := fun i j h =>
    hφ.linearIndependent.injective (congrArg Subtype.val h)
  have hbe : ∀ i, b (e i) = φ i := fun i => by rw [hb]
  let l₀ : w → ℝ := Function.extend e (fun i => q i) 0
  have hl : ∀ i, l₀ (e i) = q i := fun i => he.extend_apply _ _ i
  have hl' : ∀ y, y ∉ Set.range e → l₀ y = 0 := fun y hy => by
    have : ¬ ∃ i, e i = y := hy
    simp [l₀, Function.extend_apply' _ _ _ this]
  let s := (equivShrink.{0} w).symm
  obtain ⟨b', hb'⟩ := exists_reindex b s
  refine ⟨Shrink.{0} w, b', fun i => l₀ (s i), fun i => ?_, fun i => ?_,
    fun n hn => ?_, fun k => ?_⟩
  · change 0 ≤ l₀ (s i)
    by_cases h : s i ∈ Set.range e
    · obtain ⟨j, hj⟩ := h; rw [← hj, hl]; exact q0 _
    · rw [hl' _ h]
  · rw [hb']
    change Op μ (Kv v) (b (s i)) = (l₀ (s i) : ℂ) • b (s i)
    by_cases h : s i ∈ Set.range e
    · obtain ⟨j, hj⟩ := h; rw [← hj, hl, hbe]; exact hOpφ j
    · rw [hl' _ h, Complex.ofReal_zero, zero_smul]
      refine Op_eq_zero μ v a _ fun j => ?_
      by_cases hj : j ∈ σ
      · have h1 := hφS ⟨j, hj⟩
        simp only at h1
        rw [h1, inner_smul_left, ← hbe ⟨j, hj⟩, b.orthonormal.2 (fun h' => h ⟨_, h'⟩), mul_zero]
      · rw [hzero j hj, inner_zero_left]
  · obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
    rw [integral_cyclic μ hv m]
    refine (Equiv.hasSum_iff s (f := fun y => l₀ y ^ (m+1))).mpr ?_
    refine (he.hasSum_iff fun y hy => by rw [hl' y hy]; simp).mp ?_
    have h1 := (hasSum_subtype_iff_of_support_subset (s := σ) (f := fun i => q i ^ (m+1))
      (fun i hi h => hi (by simp only [h]; simp))).mpr (main m)
    exact h1.congr_fun fun i => by simp [hl]
  · refine (Equiv.hasSum_iff s (f := fun y => (l₀ y : ℂ) * ⟪b y, Op μ k (b y)⟫_ℂ)).mpr ?_
      |>.congr_fun fun i => ?_
    swap
    · unfold mat; rw [hb']; rfl
    refine (he.hasSum_iff fun y hy => by rw [hl' y hy]; simp).mp ?_
    let F : σ → X × X → ℂ := fun i p => k p * (((⟪v p.2, a i⟫_ℝ * ⟪v p.1, a i⟫_ℝ : ℝ)) : ℂ)
    have hFc : ∀ i, Continuous (F i) := fun i => by simp only [F]; fun_prop
    have hterm : ∀ i, (l₀ (e i) : ℂ) * ⟪b (e i), Op μ k (b (e i))⟫_ℂ = ∫ p, F i p ∂(μ.prod μ) := by
      intro i
      have h1 : ⟪SS μ v (a i), Op μ k (SS μ v (a i))⟫_ℂ = (q i : ℂ) * ⟪φ i, Op μ k (φ i)⟫_ℂ := by
        rw [hφS i]
        generalize φ i = f
        rw [map_smul, inner_smul_left, inner_smul_right, Complex.conj_ofReal, ← mul_assoc,
          ← Complex.ofReal_mul, Real.mul_self_sqrt (q0 i)]
      rw [← inner_SS_Op, h1, hl, hbe]
    have hbound : ∀ i, ∫ p, ‖F i p‖ ∂(μ.prod μ) ≤ ‖k‖ * q i := by
      intro i
      have h1 : ∀ p, ‖F i p‖ ≤ ‖k‖ * ((⟪v p.2, a i⟫_ℝ * ⟪v p.2, a i⟫_ℝ
          + ⟪v p.1, a i⟫_ℝ * ⟪v p.1, a i⟫_ℝ) / 2) := by
        intro p
        simp only [F, norm_mul, Complex.norm_real]
        refine mul_le_mul (k.norm_coe_le_norm p) ?_ (by positivity) (norm_nonneg _)
        rw [Real.norm_eq_abs, Real.norm_eq_abs]
        nlinarith [sq_nonneg (|⟪v p.2, a i⟫_ℝ| - |⟪v p.1, a i⟫_ℝ|),
          abs_mul_abs_self ⟪v p.2, a i⟫_ℝ, abs_mul_abs_self ⟪v p.1, a i⟫_ℝ]
      refine (integral_mono (integrable_of_cont _ (hFc i).norm)
        (integrable_of_cont _ (by fun_prop)) h1).trans (le_of_eq ?_)
      rw [integral_const_mul, integral_div, integral_add (integrable_of_cont _ (by fun_prop))
        (integrable_of_cont _ (by fun_prop)),
        integral_fun_snd (fun x => ⟪v x, a i⟫_ℝ * ⟪v x, a i⟫_ℝ),
        integral_fun_fst (fun x => ⟪v x, a i⟫_ℝ * ⟪v x, a i⟫_ℝ), ← hqv]
      simp
    have h2 := hasSum_integral_of_summable_integral_norm (μ := μ.prod μ) (F := F)
      (fun i => integrable_of_cont _ (hFc i))
      (Summable.of_nonneg_of_le (fun i => integral_nonneg fun p => norm_nonneg _) hbound
        ((qs.subtype σ).mul_left ‖k‖))
    have h3 : ∀ p : X × X, ∑' i, F i p = k p * Kv v (p.2, p.1) := by
      intro p
      have h4 := a.hasSum_inner_mul_inner (v p.2) (v p.1)
      have h5 := (hasSum_subtype_iff_of_support_subset (s := σ)
        (f := fun i => ⟪v p.2, a i⟫_ℝ * ⟪a i, v p.1⟫_ℝ) (fun i hi => by
          by_contra hn
          exact hi (by simp only [hzero' i hn, zero_mul]))).mpr h4
      have h6 := (Complex.ofRealCLM.hasSum h5).mul_left (k p)
      refine HasSum.tsum_eq (h6.congr_fun fun i => ?_)
      simp only [F, Function.comp, Complex.ofRealCLM_apply, real_inner_comm (v p.1) (a i)]
    simp only [h3] at h2
    exact h2.congr_fun fun i => hterm i

end

end QV.Continuum.Slab

#print axioms QV.Continuum.Slab.exists_spectral
