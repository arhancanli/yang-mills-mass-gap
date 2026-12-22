import Mathlib
import Trace
import Fock

/-!
# Part 1, kernel form

`K` a continuous symmetric positive semidefinite kernel on a compact space with
a finite measure: all cyclic integrals of `K` are power sums of one nonnegative
summable sequence. The feature map of `K` is Mathlib's reproducing kernel space.
-/

namespace QV.YangMills.Transfer

open MeasureTheory

noncomputable section

universe uX

/-- A symmetric positive semidefinite real kernel is `⟪v x, v y⟫`. -/
lemma exists_feature {X : Type uX} (K : X → X → ℝ) (hsymm : ∀ x y, K x y = K y x)
    (hpsd : ∀ (s : Finset X) (c : X → ℝ), 0 ≤ ∑ x ∈ s, ∑ y ∈ s, c x * c y * K x y) :
    ∃ (H : Type uX) (_ : NormedAddCommGroup H) (_ : InnerProductSpace ℝ H) (_ : CompleteSpace H)
      (v : X → H), ∀ x y, inner ℝ (v x) (v y) = K x y := by
  let M : Matrix X X (ℝ →L[ℝ] ℝ) := fun x y => K x y • ContinuousLinearMap.id ℝ ℝ
  have hMa : ∀ x y a, M x y a = K x y * a := fun x y a => rfl
  have hM : M.PosSemidef := by
    have h := (RKHS.posSemidef_tfae (K := M)).out 0 2
    refine h.mpr ⟨?_, fun c => ?_⟩
    · refine Matrix.IsHermitian.ext fun x y => ?_
      rw [ContinuousLinearMap.star_eq_adjoint]
      refine ContinuousLinearMap.ext fun a => ext_inner_right ℝ fun b => ?_
      rw [ContinuousLinearMap.adjoint_inner_left, hMa, hMa, hsymm y x]
      simp only [RCLike.inner_apply, conj_trivial]
      ring
    · refine (hpsd c.support c).trans_eq ?_
      simp only [Finsupp.sum, RCLike.re_to_real]
      refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
      rw [hMa, hsymm x y]
      simp only [RCLike.inner_apply, conj_trivial]
      ring
  have : Fact M.PosSemidef := ⟨hM⟩
  refine ⟨RKHS.OfKernel M, inferInstance, inferInstance, inferInstance,
    fun x => RKHS.kerFun (RKHS.OfKernel M) x (1 : ℝ), fun x y => ?_⟩
  rw [← RKHS.kernel_inner, RKHS.OfKernel.kernel_ofKernel, hMa, hsymm y x]
  simp

/-- **Trace formula, kernel form.** -/
theorem trace_kernel {X : Type*} [TopologicalSpace X] [CompactSpace X]
    [SecondCountableTopology X] [MeasurableSpace X] [OpensMeasurableSpace X]
    (μ : Measure X) [IsFiniteMeasure μ] (K : X → X → ℝ)
    (hK : Continuous fun p : X × X => K p.1 p.2) (hsymm : ∀ x y, K x y = K y x)
    (hpsd : ∀ (s : Finset X) (c : X → ℝ), 0 ≤ ∑ x ∈ s, ∑ y ∈ s, c x * c y * K x y) :
    ∃ q : ℕ → ℝ, (∀ i, 0 ≤ q i) ∧ Summable q ∧
      ∀ n : ℕ, 1 ≤ n →
        HasSum (fun i => q i ^ n)
          (∫ x, ∏ t, K (x t) (x (finRotate n t)) ∂(Measure.pi fun _ : Fin n => μ)) := by
  obtain ⟨H, _, _, _, v, hv⟩ := exists_feature K hsymm hpsd
  have hvc : Continuous v := continuous_of_kernel (by simpa only [hv] using hK)
  have h := trace_feature μ hvc
  simpa only [hv] using h

end

end QV.YangMills.Transfer

#print axioms QV.YangMills.Transfer.trace_kernel
