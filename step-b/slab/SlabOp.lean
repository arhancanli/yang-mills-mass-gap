import Trace

/-!
# Operators with a continuous kernel on `L²`

`X` is a compact space with a probability measure `μ`.  A continuous kernel `k : C(X × X, ℂ)` gives
a bounded operator `Op μ k` on `L² (μ)`.  Proved here:

* `Op_comp`, `Op_adj`: composition and adjoint of operators are composition and adjoint of kernels;
* `Op_hs`: the matrix elements in an orthonormal basis are square summable.

An identity between operators is checked on continuous functions, which are dense.
-/

namespace QV.Continuum.Slab

open MeasureTheory Filter Topology QV.YangMills.Transfer
open scoped ComplexConjugate InnerProductSpace

set_option linter.unusedSectionVars false

noncomputable section

variable {X : Type*} [TopologicalSpace X] [CompactSpace X] [RegularSpace X]
  [SecondCountableTopology X] [MeasurableSpace X] [BorelSpace X]
  (μ : Measure X) [IsProbabilityMeasure μ]

/-- the class in `L²` of a continuous function -/
abbrev cl (f : C(X, ℂ)) : Lp ℂ 2 μ := ContinuousMap.toLp 2 μ ℂ f

lemma cl_dense : DenseRange (cl μ : C(X, ℂ) → Lp ℂ 2 μ) :=
  ContinuousMap.toLp_denseRange (p := 2) (E := ℂ) (μ := μ) ℂ (by norm_num)

lemma inner_cl (f g : C(X, ℂ)) : ⟪cl μ f, cl μ g⟫_ℂ = ∫ x, g x * conj (f x) ∂μ :=
  ContinuousMap.inner_toLp μ f g

lemma norm_cl_sq (f : C(X, ℂ)) : ‖cl μ f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 ∂μ := by
  have h := inner_cl μ f f
  have h2 : ∀ x, f x * conj (f x) = ((‖f x‖ ^ 2 : ℝ) : ℂ) := fun x => by
    rw [Complex.mul_conj']; push_cast; rfl
  simp only [h2, integral_complex_ofReal] at h
  exact (inner_self_eq_norm_sq (𝕜 := ℂ) (cl μ f)).symm.trans
    ((congrArg Complex.re h).trans (Complex.ofReal_re _))

/-- For a continuous family `u x` of vectors: `h` goes to the function `x ↦ ⟪u x, h⟫`. -/
def pairing (u : C(X, Lp ℂ 2 μ)) : Lp ℂ 2 μ →L[ℂ] Lp ℂ 2 μ :=
  LinearMap.mkContinuous
    { toFun := fun h => cl μ ⟨fun x => ⟪u x, h⟫_ℂ, u.continuous.inner continuous_const⟩
      map_add' := fun a b => by
        rw [← map_add]; congr 1; ext x
        change ⟪u x, a + b⟫_ℂ = ⟪u x, a⟫_ℂ + ⟪u x, b⟫_ℂ
        exact inner_add_right _ _ _
      map_smul' := fun c a => by
        rw [RingHom.id_apply, ← map_smul]; congr 1; ext x
        change ⟪u x, c • a⟫_ℂ = c * ⟪u x, a⟫_ℂ
        exact inner_smul_right _ _ _ }
    (‖(ContinuousMap.toLp 2 μ ℂ : C(X, ℂ) →L[ℂ] Lp ℂ 2 μ)‖ * ‖u‖) fun h => by
      refine (ContinuousLinearMap.le_opNorm
        (ContinuousMap.toLp 2 μ ℂ : C(X, ℂ) →L[ℂ] Lp ℂ 2 μ) _).trans ?_
      rw [mul_assoc]
      refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
      refine (ContinuousMap.norm_le _ (by positivity)).mpr fun x => ?_
      exact (norm_inner_le_norm _ _).trans
        (mul_le_mul_of_nonneg_right (u.norm_coe_le_norm x) (norm_nonneg _))

/-- the vectors `x ↦ conj (k (x, ·))` -/
def feat (k : C(X × X, ℂ)) : C(X, Lp ℂ 2 μ) :=
  ⟨fun x => cl μ ((star k).curry x),
    (ContinuousMap.toLp 2 μ ℂ).continuous.comp (star k).curry.continuous⟩

/-- **The operator with kernel `k`**: `f ↦ ∫ k (x, y) f y dy`. -/
def Op (k : C(X × X, ℂ)) : Lp ℂ 2 μ →L[ℂ] Lp ℂ 2 μ := pairing μ (feat μ k)

lemma feat_inner (k : C(X × X, ℂ)) (f : C(X, ℂ)) (x : X) :
    ⟪feat μ k x, cl μ f⟫_ℂ = ∫ y, k (x, y) * f y ∂μ := by
  have h := inner_cl μ ((star k).curry x) f
  refine h.trans (integral_congr_ae (Eventually.of_forall fun y => ?_))
  change f y * conj (conj (k (x, y))) = _
  rw [Complex.conj_conj, mul_comm]

/-- the function `x ↦ ∫ k (x, y) f y dy` -/
def app (k : C(X × X, ℂ)) (f : C(X, ℂ)) : C(X, ℂ) :=
  ⟨fun x => ∫ y, k (x, y) * f y ∂μ, by
    simp only [← feat_inner]; exact (feat μ k).continuous.inner continuous_const⟩

lemma Op_cl (k : C(X × X, ℂ)) (f : C(X, ℂ)) : Op μ k (cl μ f) = cl μ (app μ k f) := by
  change cl μ _ = cl μ _
  congr 1; ext x; exact feat_inner μ k f x

/-- composition of kernels -/
def comp (k k' : C(X × X, ℂ)) : C(X × X, ℂ) :=
  ⟨fun p => ∫ z, k (p.1, z) * k' (z, p.2) ∂μ, by
    have hc : Continuous (Function.uncurry fun (p : X × X) (z : X) => k (p.1, z) * k' (z, p.2)) := by
      unfold Function.uncurry; fun_prop
    have := continuous_parametric_integral_of_continuous (μ := μ) hc isCompact_univ
    simpa using this⟩

/-- adjoint kernel -/
def adj (k : C(X × X, ℂ)) : C(X × X, ℂ) := ⟨fun p => conj (k (p.2, p.1)), by fun_prop⟩

lemma Op_comp (k k' : C(X × X, ℂ)) : Op μ (comp μ k k') = (Op μ k).comp (Op μ k') := by
  refine ContinuousLinearMap.coeFn_injective ((cl_dense μ).equalizer (Op μ _).continuous
    ((Op μ k).comp (Op μ k')).continuous (funext fun f => ?_))
  change Op μ (comp μ k k') (cl μ f) = Op μ k (Op μ k' (cl μ f))
  rw [Op_cl, Op_cl, Op_cl]
  congr 1; ext x
  change ∫ y, (∫ z, k (x, z) * k' (z, y) ∂μ) * f y ∂μ = ∫ z, k (x, z) * ∫ y, k' (z, y) * f y ∂μ ∂μ
  simp only [← integral_mul_const, ← integral_const_mul]
  rw [integral_integral_swap (f := fun y z => k (x, z) * k' (z, y) * f y)
    (integrable_of_cont _ (by unfold Function.uncurry; fun_prop))]
  simp only [mul_assoc]

lemma Op_adj (k : C(X × X, ℂ)) (f g : Lp ℂ 2 μ) : ⟪f, Op μ (adj k) g⟫_ℂ = ⟪Op μ k f, g⟫_ℂ := by
  refine (cl_dense μ).induction_on₂ (p := fun f g => ⟪f, Op μ (adj k) g⟫_ℂ = ⟪Op μ k f, g⟫_ℂ)
    (isClosed_eq (continuous_fst.inner ((Op μ (adj k)).continuous.comp continuous_snd))
      (((Op μ k).continuous.comp continuous_fst).inner continuous_snd)) (fun a b => ?_) f g
  rw [Op_cl, Op_cl, inner_cl, inner_cl]
  change ∫ x, (∫ y, conj (k (y, x)) * b y ∂μ) * conj (a x) ∂μ
    = ∫ y, b y * conj (∫ x, k (y, x) * a x ∂μ) ∂μ
  simp only [← integral_conj, ← integral_mul_const, ← integral_const_mul]
  rw [integral_integral_swap (f := fun x y => conj (k (y, x)) * b y * conj (a x))
    (integrable_of_cont _ (by unfold Function.uncurry; fun_prop))]
  refine integral_congr_ae (Eventually.of_forall fun y => integral_congr_ae
    (Eventually.of_forall fun x => ?_))
  simp only [map_mul]; ring

/-! ## Matrix elements -/

variable {ι : Type*} (b : HilbertBasis ι ℂ (Lp ℂ 2 μ))

omit [IsProbabilityMeasure μ] in
lemma parseval (h : Lp ℂ 2 μ) : HasSum (fun j => ‖⟪b j, h⟫_ℂ‖ ^ 2) (‖h‖ ^ 2) := by
  have h1 := b.hasSum_inner_mul_inner h h
  have h2 : ∀ j, ⟪h, b j⟫_ℂ * ⟪b j, h⟫_ℂ = ((‖⟪b j, h⟫_ℂ‖ ^ 2 : ℝ) : ℂ) := fun j => by
    rw [← inner_conj_symm h (b j), Complex.conj_mul']; push_cast; rfl
  have h3 := Complex.reCLM.hasSum h1
  simp only [h2, Complex.reCLM_apply, Complex.ofReal_re] at h3
  rwa [show (⟪h, h⟫_ℂ).re = ‖h‖ ^ 2 from inner_self_eq_norm_sq (𝕜 := ℂ) h] at h3

/-- The matrix element `⟪b j, Op k (b i)⟫`. -/
def mat (k : C(X × X, ℂ)) (j i : ι) : ℂ := ⟪b j, Op μ k (b i)⟫_ℂ

lemma mat_adj (k : C(X × X, ℂ)) (j i : ι) : mat μ b (adj k) j i = conj (mat μ b k i j) := by
  unfold mat; rw [Op_adj, inner_conj_symm]

lemma mat_comp (k k' : C(X × X, ℂ)) (j i : ι) :
    HasSum (fun q => mat μ b k j q * mat μ b k' q i) (mat μ b (comp μ k k') j i) := by
  have h := b.hasSum_inner_mul_inner (Op μ (adj k) (b j)) (Op μ k' (b i))
  have e : ∀ f, ⟪Op μ (adj k) (b j), f⟫_ℂ = ⟪b j, Op μ k f⟫_ℂ := fun f => by
    rw [← inner_conj_symm, Op_adj, inner_conj_symm]
  simp only [e] at h
  unfold mat
  rw [Op_comp]
  exact h

/-- **Operators with continuous kernel are Hilbert-Schmidt.** -/
lemma Op_hs (k : C(X × X, ℂ)) : Summable fun q : ι × ι => ‖mat μ b k q.1 q.2‖ ^ 2 := by
  have h1 : ∀ i, HasSum (fun j => ‖mat μ b k j i‖ ^ 2) (‖Op μ k (b i)‖ ^ 2) :=
    fun i => parseval μ b _
  have h2 : ∀ i, ‖Op μ k (b i)‖ ^ 2 = ∫ x, ‖⟪feat μ k x, b i⟫_ℂ‖ ^ 2 ∂μ := fun i =>
    norm_cl_sq μ _
  have hc := (feat μ k).continuous
  have h3 := hasSum_integral_dini μ (f := fun i x => ‖⟪feat μ k x, b i⟫_ℂ‖ ^ 2)
    (F := fun x => ‖feat μ k x‖ ^ 2) (fun i => ((hc.inner continuous_const).norm).pow 2)
    (hc.norm.pow 2) (fun i x => by positivity) (fun x => by
      simpa only [norm_inner_symm] using parseval μ b (feat μ k x))
  rw [← (Equiv.prodComm ι ι).summable_iff]
  refine (summable_prod_of_nonneg fun q => sq_nonneg _).mpr ⟨fun i => (h1 i).summable, ?_⟩
  refine h3.summable.congr fun i => ?_
  rw [← h2]
  exact (h1 i).tsum_eq.symm

end

end QV.Continuum.Slab

#print axioms QV.Continuum.Slab.Op_comp
#print axioms QV.Continuum.Slab.Op_hs
