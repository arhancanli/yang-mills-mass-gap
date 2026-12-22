import Limit
import Mathlib.Analysis.InnerProductSpace.Completion
import Mathlib.Analysis.InnerProductSpace.LinearMap
import Mathlib.Analysis.Normed.Algebra.Spectrum
import Mathlib.Topology.Algebra.LinearMapCompletion

/-!
# The Hilbert space, the semigroup and the gap

From a reflection positive state `S` (`OSState`) this file builds
* `Hil`: the completion of the functions at positive times for `(F, H) = S (F^θ H)`.  The
  completion of a space with a seminorm also divides out the null vectors;
* `E t`, `t ≥ 0`: the contraction semigroup `exp (-t H)`, given by translation in time;
* `Ω`: the vacuum, the vector of the constant function `1`.

If `S` satisfies `Decay S m` with `m > 0`, then on the whole space
* `gap`: `‖E t v‖ ≤ exp (-m t) ‖v‖` for every `v` orthogonal to `Ω`;
* `vacuum_unique`: a vector fixed by one `E t`, `t > 0`, is a multiple of `Ω`;
* `spectrum_E`: the spectrum of `E t` lies in `{1} ∪ {|z| ≤ exp (-m t)}`;
* `energy_ge`: `m ‖v‖² ≤ ⟨v, H v⟩` for `v ⟂ Ω` in the domain of the generator `H`.
-/

namespace QV.Continuum

open Filter Topology UniformSpace
open scoped ComplexConjugate InnerProductSpace NNReal

noncomputable section

/-- A bounded operator that fixes a unit vector `Ω` and has norm at most `q` after the component
along `Ω` is removed has its spectrum in `{1} ∪ {|z| ≤ q}`. -/
lemma spectrum_of_gap {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V] [CompleteSpace V]
    {A : V →L[ℂ] V} {w : V} (hw : ‖w‖ = 1) (hA : A w = w) {q : ℝ} (hq : 0 < q)
    (hgap : ∀ v, ‖A (v - ⟪w, v⟫_ℂ • w)‖ ≤ q * ‖v‖) :
    spectrum ℂ A ⊆ insert 1 (Metric.closedBall 0 q) := by
  intro z hz
  by_contra hcon
  rw [Set.mem_insert_iff, not_or, mem_closedBall_zero_iff, not_le] at hcon
  obtain ⟨hz1, hz2⟩ := hcon
  refine hz ?_
  have hz0 : z ≠ 0 := norm_pos_iff.mp (hq.trans hz2)
  -- the projection on `w` and the rest
  let P : V →L[ℂ] V := (innerSL ℂ w).smulRight w
  have hP : ∀ v, P v = ⟪w, v⟫_ℂ • w := fun v => rfl
  let B : V →L[ℂ] V := A - P
  have hB : ∀ v, B v = A (v - ⟪w, v⟫_ℂ • w) := fun v => by
    rw [map_sub, map_smul, hA]; rfl
  have hBn : ‖B‖ ≤ q := ContinuousLinearMap.opNorm_le_bound _ hq.le fun v => by
    rw [hB]; exact hgap v
  have hww : ⟪w, w⟫_ℂ = 1 := by rw [inner_self_eq_norm_sq_to_K, hw]; simp
  have hBP : B * P = 0 := by
    ext v
    change B (P v) = 0
    rw [hB, hP, inner_smul_right, hww, mul_one, sub_self, map_zero]
  have hPP : P * P = P := by
    ext v
    change P (P v) = P v
    rw [hP (P v), hP v, inner_smul_right, hww, mul_one]
  have hres : IsUnit (algebraMap ℂ (V →L[ℂ] V) z - B) := by
    have h1 : ‖(1 : V →L[ℂ] V)‖ ≤ 1 := ContinuousLinearMap.norm_id_le
    have h2 : ‖B‖ * ‖(1 : V →L[ℂ] V)‖ < ‖z‖ :=
      calc ‖B‖ * ‖(1 : V →L[ℂ] V)‖ ≤ ‖B‖ * 1 := mul_le_mul_of_nonneg_left h1 (norm_nonneg B)
        _ ≤ q := by rwa [mul_one]
        _ < ‖z‖ := hz2
    have h3 : z ∈ resolventSet ℂ B := spectrum.mem_resolventSet_of_norm_lt_mul h2
    exact h3
  have hz1' : z - 1 ≠ 0 := sub_ne_zero.mpr hz1
  have h0 : (z - 1)⁻¹ - z⁻¹ - z⁻¹ * (z - 1)⁻¹ = 0 := by field_simp; ring
  have hu2 : IsUnit ((1 : V →L[ℂ] V) - z⁻¹ • P) := by
    have h1 : ((1 : V →L[ℂ] V) - z⁻¹ • P) * (1 + (z - 1)⁻¹ • P) = 1 := by
      have : ((1 : V →L[ℂ] V) - z⁻¹ • P) * (1 + (z - 1)⁻¹ • P)
          = 1 + ((z - 1)⁻¹ - z⁻¹ - z⁻¹ * (z - 1)⁻¹) • P := by
        simp only [sub_mul, mul_add, one_mul, mul_one, smul_mul_smul_comm, hPP]
        rw [sub_smul, sub_smul]
        abel
      rw [this, h0, zero_smul, add_zero]
    have h2 : ((1 : V →L[ℂ] V) + (z - 1)⁻¹ • P) * (1 - z⁻¹ • P) = 1 := by
      have : ((1 : V →L[ℂ] V) + (z - 1)⁻¹ • P) * (1 - z⁻¹ • P)
          = 1 + ((z - 1)⁻¹ - z⁻¹ - z⁻¹ * (z - 1)⁻¹) • P := by
        simp only [add_mul, mul_sub, one_mul, mul_one, smul_mul_smul_comm, hPP]
        rw [sub_smul, sub_smul, mul_comm (z - 1)⁻¹ z⁻¹]
        abel
      rw [this, h0, zero_smul, add_zero]
    exact ⟨⟨_, _, h1, h2⟩, rfl⟩
  have hfac : algebraMap ℂ (V →L[ℂ] V) z - A
      = (algebraMap ℂ (V →L[ℂ] V) z - B) * (1 - z⁻¹ • P) := by
    have e1 : A = B + P := (sub_add_cancel _ _).symm
    rw [mul_sub, mul_one, sub_mul, mul_smul_comm, mul_smul_comm, hBP, smul_zero, sub_zero, e1,
      Algebra.algebraMap_eq_smul_one, smul_mul_assoc, one_mul, smul_smul, inv_mul_cancel₀ hz0,
      one_smul]
    abel
  change IsUnit (algebraMap ℂ (V →L[ℂ] V) z - A)
  rw [hfac]
  exact hres.mul hu2

namespace TimeOrdered

variable {W : Type*} [AddCommGroup W] [Module ℂ W] {T : TimeOrdered W} {S : W →ₗ[ℂ] ℂ}

/-- An `OSState` for which translation in time does not increase the norm of a vector.  It follows
from decay, see `Decay.contr`. -/
structure OSContr (T : TimeOrdered W) (S : W →ₗ[ℂ] ℂ) : Prop extends T.OSState S where
  contr : ∀ F ∈ T.pos, ∀ t : ℝ, 0 ≤ t → (S (T.prod F (T.τ t F))).re ≤ (S (T.prod F F)).re

lemma OSState.one_left (hS : T.OSState S) {F : W} (hF : F ∈ T.pos) : S (T.prod T.one F) = S F := by
  rw [T.one_prod F hF]

lemma OSState.one_right (hS : T.OSState S) {F : W} (hF : F ∈ T.pos) :
    S (T.prod F T.one) = conj (S F) := by
  rw [hS.herm F hF T.one T.one_mem, hS.one_left hF]

/-- The vector of `F - S(F) 1`, and its norm. -/
lemma OSState.sub_mem (_hS : T.OSState S) {F : W} (hF : F ∈ T.pos) : F - S F • T.one ∈ T.pos :=
  T.pos.sub_mem hF (T.pos.smul_mem _ T.one_mem)

lemma OSState.sub_zero' (hS : T.OSState S) (F : W) : S (F - S F • T.one) = 0 := by
  rw [map_sub, map_smul, hS.one, smul_eq_mul, mul_one, sub_self]

lemma OSState.var_eq (hS : T.OSState S) {F : W} (hF : F ∈ T.pos) :
    (S (T.prod (F - S F • T.one) (F - S F • T.one))).re = T.var S F := by
  have e : S (T.prod (F - S F • T.one) (F - S F • T.one))
      = S (T.prod F F) - conj (S F) * S F := by
    simp only [map_sub, LinearMap.sub_apply, map_smul, LinearMap.map_smulₛₗ,
      LinearMap.smul_apply, smul_eq_mul, hS.one_left hF, hS.one_right hF,
      hS.one_left T.one_mem, hS.one]
    ring
  rw [e, Complex.conj_mul', Complex.sub_re, ← Complex.ofReal_pow, Complex.ofReal_re, var]

lemma OSState.var_nonneg (hS : T.OSState S) {F : W} (hF : F ∈ T.pos) : 0 ≤ T.var S F := by
  rw [← hS.var_eq hF]; exact hS.nonneg _ (hS.sub_mem hF)

/-- Decay implies that translation in time is a contraction. -/
lemma Decay.contr (hS : T.OSState S) {m : ℝ} (hm : 0 ≤ m) (hd : T.Decay S m) : OSContr T S where
  toOSState := hS
  contr := by
    intro F hF t ht
    have h1 := (Complex.abs_re_le_norm _).trans (hd F hF F hF t ht)
    rw [Real.mul_self_sqrt (hS.var_nonneg hF), Complex.sub_re, Complex.conj_mul',
      ← Complex.ofReal_pow, Complex.ofReal_re] at h1
    have h2 : Real.exp (-(m * t)) * T.var S F ≤ T.var S F :=
      mul_le_of_le_one_left (hS.var_nonneg hF) (Real.exp_le_one_iff.mpr (by
        have := mul_nonneg hm ht; linarith))
    have h3 := (le_abs_self _).trans (h1.trans h2)
    rw [var] at h3; linarith

/-! ## The space -/

set_option linter.unusedVariables false in
/-- The functions at positive times, with the inner product `S (F^θ H)`. -/
@[nolint unusedArguments]
def Pre (hS : OSContr T S) : Type _ := T.pos

variable (hS : OSContr T S)

instance : AddCommGroup (Pre hS) := inferInstanceAs (AddCommGroup T.pos)
instance : Module ℂ (Pre hS) := inferInstanceAs (Module ℂ T.pos)

/-- A function at positive times as an element of `Pre`. -/
def toPre : T.pos ≃ₗ[ℂ] Pre hS := LinearEquiv.refl ℂ _

/-- The inner product `S (F^θ H)`. -/
abbrev preCore : PreInnerProductSpace.Core ℂ (Pre hS) where
  inner F H := S (T.prod ((toPre hS).symm F : W) ((toPre hS).symm H : W))
  conj_inner_symm F H := (hS.herm _ ((toPre hS).symm F).2 _ ((toPre hS).symm H).2).symm
  re_inner_nonneg F := hS.nonneg _ ((toPre hS).symm F).2
  add_left F G H := by simp
  smul_left F G r := by simp

instance : SeminormedAddCommGroup (Pre hS) :=
  InnerProductSpace.Core.toSeminormedAddCommGroup (c := preCore hS)
instance : InnerProductSpace ℂ (Pre hS) := InnerProductSpace.ofCore (preCore hS)

/-- **The Hilbert space** reconstructed from `S`. -/
abbrev Hil := Completion (Pre hS)

/-- The vector of a function at positive times. -/
def vec (F : T.pos) : Hil hS := (toPre hS F : Completion (Pre hS))

/-- The vacuum, the vector of the constant function `1`. -/
def Ω : Hil hS := vec hS ⟨T.one, T.one_mem⟩

lemma inner_vec (F H : T.pos) : ⟪vec hS F, vec hS H⟫_ℂ = S (T.prod (F : W) (H : W)) :=
  Completion.inner_coe _ _

lemma norm_vec_sq (F : T.pos) : ‖vec hS F‖ ^ 2 = (S (T.prod (F : W) (F : W))).re := by
  rw [← inner_vec hS, ← inner_self_eq_norm_sq (𝕜 := ℂ)]; rfl

lemma vec_sub_smul (F : T.pos) (c : ℂ) :
    vec hS F - c • Ω hS = vec hS (F - c • ⟨T.one, T.one_mem⟩) := by
  rw [vec, vec, Ω, vec, map_sub, map_smul, Completion.coe_sub, Completion.coe_smul]

/-- The vectors of functions are dense. -/
lemma vec_dense : DenseRange (vec hS) :=
  Completion.denseRange_coe.comp (toPre hS).surjective.denseRange
    (Completion.continuous_coe _)

/-- `S F = ⟨Ω, F⟩`. -/
lemma inner_Ω_vec (F : T.pos) : ⟪Ω hS, vec hS F⟫_ℂ = S (F : W) := by
  rw [Ω, inner_vec, T.one_prod _ F.2]

lemma norm_Ω : ‖Ω hS‖ = 1 := by
  have h : ‖Ω hS‖ ^ 2 = 1 := by
    rw [Ω, norm_vec_sq, T.one_prod _ T.one_mem, hS.one, Complex.one_re]
  nlinarith [norm_nonneg (Ω hS)]

/-! ## The semigroup -/

/-- Translation in time on functions at positive times. -/
def shift (T : TimeOrdered W) (t : ℝ≥0) : T.pos →ₗ[ℂ] T.pos :=
  (T.τ t).restrict fun _ hF => T.τ_mem t.2 hF

@[simp] lemma shift_coe (t : ℝ≥0) (F : T.pos) : (shift T t F : W) = T.τ t F := rfl

include hS in
/-- moving both functions by `s` and `t` is moving the second one by `s + t` -/
lemma S_shift (s t : ℝ≥0) (F H : T.pos) :
    S (T.prod (T.τ s (F : W)) (T.τ t (H : W))) = S (T.prod (F : W) (T.τ (s + t : ℝ) (H : W))) := by
  have h := T.prod_τ (t := (s : ℝ)) (F := (F : W)) (H := T.τ (t : ℝ) (H : W)) s.coe_nonneg F.2
    (T.τ_mem t.coe_nonneg H.2)
  rw [h, hS.transl, T.τ_add]

lemma shift_norm_le (t : ℝ≥0) (F : T.pos) :
    ‖toPre hS (shift T t F)‖ ≤ 1 * ‖toPre hS F‖ := by
  rw [one_mul]
  have h1 : ∀ G : T.pos, ‖toPre hS G‖ = ‖vec hS G‖ := fun G => (Completion.norm_coe _).symm
  rw [h1, h1]
  refine le_of_sq_le_sq ?_ (norm_nonneg _)
  rw [norm_vec_sq, norm_vec_sq, shift_coe, S_shift hS]
  exact hS.contr F F.2 _ (by positivity)

/-- translation in time as a contraction of `Pre` -/
def preE (t : ℝ≥0) : Pre hS →L[ℂ] Pre hS :=
  LinearMap.mkContinuous
    ((toPre hS).toLinearMap ∘ₗ shift T t ∘ₗ (toPre hS).symm.toLinearMap) 1
    fun F => shift_norm_le hS t ((toPre hS).symm F)

/-- **The semigroup** `E t = exp (-t H)`. -/
def E (t : ℝ≥0) : Hil hS →L[ℂ] Hil hS := (preE hS t).completion

lemma E_vec (t : ℝ≥0) (F : T.pos) : E hS t (vec hS F) = vec hS (shift T t F) := by
  rw [E, vec, ContinuousLinearMap.completion_apply_coe]; rfl

lemma E_Ω (t : ℝ≥0) : E hS t (Ω hS) = Ω hS := by
  rw [Ω, E_vec]; congr 1; exact Subtype.ext (T.τ_one t)

/-- `E t` is a contraction. -/
lemma E_norm_le (t : ℝ≥0) (v : Hil hS) : ‖E hS t v‖ ≤ ‖v‖ := by
  refine (vec_dense hS).induction_on v
    (isClosed_le ((E hS t).continuous.norm) continuous_norm) fun F => ?_
  rw [E_vec]
  have h := shift_norm_le hS t F
  rw [one_mul] at h
  rw [vec, vec, Completion.norm_coe, Completion.norm_coe]
  exact h

lemma E_zero (v : Hil hS) : E hS 0 v = v := by
  refine (vec_dense hS).induction_on v (isClosed_eq (E hS 0).continuous continuous_id) fun F => ?_
  rw [E_vec]; congr 1; exact Subtype.ext (T.τ_zero _)

/-- The semigroup law. -/
lemma E_add (s t : ℝ≥0) (v : Hil hS) : E hS (s + t) v = E hS s (E hS t v) := by
  refine (vec_dense hS).induction_on v
    (isClosed_eq (E hS _).continuous ((E hS s).continuous.comp (E hS t).continuous)) fun F => ?_
  rw [E_vec, E_vec, E_vec]; congr 1
  refine Subtype.ext ?_
  simp only [shift_coe, NNReal.coe_add]; exact T.τ_add _ _ _

/-- `E t` is self-adjoint. -/
lemma E_symm (t : ℝ≥0) (u v : Hil hS) : ⟪E hS t u, v⟫_ℂ = ⟪u, E hS t v⟫_ℂ := by
  refine (vec_dense hS).induction_on u
    (isClosed_eq (((E hS t).continuous).inner continuous_const)
      (continuous_id.inner continuous_const)) fun F => ?_
  refine (vec_dense hS).induction_on v
    (isClosed_eq (continuous_const.inner continuous_id)
      (continuous_const.inner (E hS t).continuous)) fun H => ?_
  rw [E_vec, E_vec, inner_vec, inner_vec, shift_coe, shift_coe]
  have := S_shift hS t 0 F H
  rwa [NNReal.coe_zero, add_zero, T.τ_zero] at this

/-- `E t` is a positive operator, and `⟨v, E (2t) v⟩ = ‖E t v‖²`. -/
lemma inner_E_double (t : ℝ≥0) (v : Hil hS) :
    ⟪v, E hS (t + t) v⟫_ℂ = ((‖E hS t v‖ ^ 2 : ℝ) : ℂ) := by
  rw [E_add, ← E_symm, inner_self_eq_norm_sq_to_K]; norm_cast

/-- The semigroup is strongly continuous. -/
lemma E_continuous (v : Hil hS) : Continuous fun t : ℝ≥0 => E hS t v := by
  -- first for vectors of functions
  have h1 : ∀ F : T.pos, Continuous fun t : ℝ≥0 => E hS t (vec hS F) := by
    intro F
    have hc : Continuous fun t : ℝ≥0 => (S (T.prod (F : W) (T.τ (t : ℝ) (F : W)))).re :=
      Complex.continuous_re.comp ((hS.cont F F.2 F F.2).comp_continuous NNReal.continuous_coe
        fun t => t.2)
    have hn : ∀ s t : ℝ≥0, ‖E hS t (vec hS F) - E hS s (vec hS F)‖ ^ 2
        = (S (T.prod (F : W) (T.τ ((t + t : ℝ≥0) : ℝ) (F : W)))).re
          - 2 * (S (T.prod (F : W) (T.τ ((t + s : ℝ≥0) : ℝ) (F : W)))).re
          + (S (T.prod (F : W) (T.τ ((s + s : ℝ≥0) : ℝ) (F : W)))).re := by
      intro s t
      have hi : ∀ a b : ℝ≥0, ⟪E hS a (vec hS F), E hS b (vec hS F)⟫_ℂ
          = S (T.prod (F : W) (T.τ ((a + b : ℝ≥0) : ℝ) (F : W))) := by
        intro a b
        rw [E_vec, E_vec, inner_vec, shift_coe, shift_coe, S_shift hS, NNReal.coe_add]
      rw [@norm_sub_sq ℂ, hi, ← inner_self_eq_norm_sq (𝕜 := ℂ), hi,
        ← inner_self_eq_norm_sq (𝕜 := ℂ), hi]
      rfl
    refine continuous_iff_continuousAt.mpr fun s => ?_
    refine tendsto_iff_norm_sub_tendsto_zero.mpr ?_
    have h0 : Tendsto (fun t : ℝ≥0 => ‖E hS t (vec hS F) - E hS s (vec hS F)‖ ^ 2) (𝓝 s) (𝓝 0) := by
      simp only [hn s]
      have hc2 : Continuous fun t : ℝ≥0 =>
          (S (T.prod (F : W) (T.τ ((t + t : ℝ≥0) : ℝ) (F : W)))).re
          - 2 * (S (T.prod (F : W) (T.τ ((t + s : ℝ≥0) : ℝ) (F : W)))).re
          + (S (T.prod (F : W) (T.τ ((s + s : ℝ≥0) : ℝ) (F : W)))).re :=
        ((hc.comp (continuous_id.add continuous_id)).sub
          ((hc.comp (continuous_id.add continuous_const)).const_mul 2)).add continuous_const
      have := hc2.tendsto s
      refine this.trans (le_of_eq ?_)
      congr 1; ring
    have := h0.sqrt
    simpa [Real.sqrt_sq (norm_nonneg _)] using this
  refine Metric.continuous_iff.mpr fun s ε hε => ?_
  obtain ⟨F, hF⟩ := (vec_dense hS).exists_dist_lt v (show 0 < ε / 3 by positivity)
  obtain ⟨δ, hδ, h2⟩ := Metric.continuous_iff.mp (h1 F) s (ε / 3) (by positivity)
  refine ⟨δ, hδ, fun t ht => ?_⟩
  have h3 : ∀ r : ℝ≥0, dist (E hS r v) (E hS r (vec hS F)) < ε / 3 := fun r => by
    rw [dist_eq_norm, ← map_sub]
    exact (E_norm_le hS r _).trans_lt (by rwa [← dist_eq_norm])
  have h4 := h3 s
  rw [dist_comm] at h4
  have h5 := dist_triangle4 (E hS t v) (E hS t (vec hS F)) (E hS s (vec hS F)) (E hS s v)
  linarith [h3 t, h2 t ht]

/-! ## The gap -/

/-- The part of `v` orthogonal to the vacuum. -/
def perp (v : Hil hS) : Hil hS := v - ⟪Ω hS, v⟫_ℂ • Ω hS

lemma perp_continuous : Continuous (perp hS) := by
  have h1 : Continuous fun v : Hil hS => ⟪Ω hS, v⟫_ℂ := continuous_const.inner continuous_id
  have h2 : Continuous fun v : Hil hS => ⟪Ω hS, v⟫_ℂ • Ω hS := h1.smul continuous_const
  exact continuous_id.sub h2

lemma perp_of_orth {v : Hil hS} (hv : ⟪Ω hS, v⟫_ℂ = 0) : perp hS v = v := by
  rw [perp, hv, zero_smul, sub_zero]

lemma perp_norm_le (v : Hil hS) : ‖perp hS v‖ ≤ ‖v‖ := by
  have h1 : ‖v‖ ^ 2 = ‖perp hS v‖ ^ 2 + ‖⟪Ω hS, v⟫_ℂ • Ω hS‖ ^ 2 := by
    have h0 : ⟪perp hS v, ⟪Ω hS, v⟫_ℂ • Ω hS⟫_ℂ = 0 := by
      rw [perp, inner_sub_left, inner_smul_right, inner_smul_right, inner_smul_left,
        inner_self_eq_norm_sq_to_K, norm_Ω, ← inner_conj_symm v (Ω hS)]
      simp
    have h2 := @norm_add_sq ℂ _ _ _ _ (perp hS v) (⟪Ω hS, v⟫_ℂ • Ω hS)
    rw [h0] at h2
    have h3 : perp hS v + ⟪Ω hS, v⟫_ℂ • Ω hS = v := by rw [perp, sub_add_cancel]
    rw [h3] at h2
    simpa using h2
  refine le_of_sq_le_sq ?_ (norm_nonneg _)
  nlinarith [sq_nonneg ‖⟪Ω hS, v⟫_ℂ • Ω hS‖]

lemma E_perp (t : ℝ≥0) (v : Hil hS) :
    E hS t (perp hS v) = E hS t v - ⟪Ω hS, v⟫_ℂ • Ω hS := by
  rw [perp, map_sub, map_smul, E_Ω]

variable {m : ℝ}

/-- The gap for all vectors, with the vacuum part removed. -/
lemma gap_perp (hd : T.Decay S m) (t : ℝ≥0) (v : Hil hS) :
    ‖E hS t (perp hS v)‖ ≤ Real.exp (-(m * t)) * ‖perp hS v‖ := by
  refine (vec_dense hS).induction_on v
    (isClosed_le (((E hS t).continuous.comp (perp_continuous hS)).norm)
      (continuous_const.mul (perp_continuous hS).norm)) fun F => ?_
  rw [perp, inner_Ω_vec, vec_sub_smul]
  set G : T.pos := F - S (F : W) • ⟨T.one, T.one_mem⟩ with hG
  have hGW : (G : W) = (F : W) - S (F : W) • T.one := rfl
  have hG0 : S (G : W) = 0 := by rw [hGW]; exact hS.toOSState.sub_zero' _
  have hvar : T.var S (G : W) = ‖vec hS G‖ ^ 2 := by
    rw [var, hG0, norm_zero, norm_vec_sq]; ring
  have h1 := hd G G.2 G G.2 ((t + t : ℝ≥0) : ℝ) (t + t : ℝ≥0).2
  rw [hG0, map_zero, zero_mul, sub_zero, hvar, Real.mul_self_sqrt (sq_nonneg _)] at h1
  have h2 : ‖E hS t (vec hS G)‖ ^ 2 ≤ (Real.exp (-(m * t)) * ‖vec hS G‖) ^ 2 := by
    have h3 : ‖E hS t (vec hS G)‖ ^ 2
        = (S (T.prod (G : W) (T.τ ((t + t : ℝ≥0) : ℝ) (G : W)))).re := by
      rw [E_vec, norm_vec_sq, shift_coe, S_shift hS, NNReal.coe_add]
    rw [h3, mul_pow, ← Real.exp_nat_mul]
    refine (Complex.re_le_norm _).trans (h1.trans (le_of_eq ?_))
    congr 2; push_cast; ring
  exact le_of_sq_le_sq h2 (by positivity)

/-- **The mass gap.**  On the orthogonal complement of the vacuum the semigroup `exp (-t H)` has
norm at most `exp (-m t)`. -/
theorem gap (hd : T.Decay S m) (t : ℝ≥0) {v : Hil hS} (hv : ⟪Ω hS, v⟫_ℂ = 0) :
    ‖E hS t v‖ ≤ Real.exp (-(m * t)) * ‖v‖ := by
  have := gap_perp hS hd t v
  rwa [perp_of_orth hS hv] at this

/-- **The vacuum is unique.**  A vector that is invariant under one `E t` with `t > 0` is a
multiple of `Ω`. -/
theorem vacuum_unique (hm : 0 < m) (hd : T.Decay S m) {t : ℝ≥0} (ht : 0 < t) {v : Hil hS}
    (hv : E hS t v = v) : v = ⟪Ω hS, v⟫_ℂ • Ω hS := by
  have h1 := gap_perp hS hd t v
  rw [E_perp, hv] at h1
  change ‖perp hS v‖ ≤ _ at h1
  have h2 : Real.exp (-(m * t)) < 1 := Real.exp_lt_one_iff.mpr (by
    have : 0 < m * (t : ℝ) := mul_pos hm (by exact_mod_cast ht)
    linarith)
  have h3 : ‖perp hS v‖ = 0 := by nlinarith [norm_nonneg (perp hS v)]
  exact sub_eq_zero.mp (norm_eq_zero.mp h3)

/-- **The spectrum** of the self-adjoint positive operator `E t = exp (-t H)` consists of `1` and
of points of absolute value at most `exp (-m t)`; for `H` this is `{0} ∪ [m, ∞)`. -/
theorem spectrum_E (hd : T.Decay S m) (t : ℝ≥0) :
    spectrum ℂ (E hS t) ⊆ insert 1 (Metric.closedBall 0 (Real.exp (-(m * t)))) :=
  spectrum_of_gap (norm_Ω hS) (E_Ω hS t) (Real.exp_pos _) fun v =>
    (gap_perp hS hd t v).trans
      (mul_le_mul_of_nonneg_left (perp_norm_le hS v) (Real.exp_pos _).le)

/-- **The energy is at least `m`** on the complement of the vacuum: if `v ⟂ Ω` is in the domain of
the generator, that is, `(v - E t v) / t → h` as `t ↓ 0` (so `h = H v`), then
`m ‖v‖² ≤ Re ⟨v, h⟩`. -/
theorem energy_ge (hm : 0 ≤ m) (hd : T.Decay S m) {v h : Hil hS} (hv : ⟪Ω hS, v⟫_ℂ = 0)
    (hh : Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - E hS t v)) (𝓝[>] 0) (𝓝 h)) :
    m * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re := by
  have h1 : Tendsto (fun t : ℝ≥0 => (⟪v, (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - E hS t v)⟫_ℂ).re)
      (𝓝[>] 0) (𝓝 (⟪v, h⟫_ℂ).re) :=
    (Complex.continuous_re.tendsto _).comp ((continuous_const.inner continuous_id).tendsto h |>.comp hh)
  have h2 : Tendsto (fun t : ℝ≥0 => m / (1 + m * (t : ℝ)) * ‖v‖ ^ 2) (𝓝[>] 0)
      (𝓝 (m * ‖v‖ ^ 2)) := by
    have hc : ContinuousAt (fun t : ℝ≥0 => m / (1 + m * (t : ℝ)) * ‖v‖ ^ 2) 0 := by
      refine ContinuousAt.mul (ContinuousAt.div continuousAt_const ?_ (by simp)) continuousAt_const
      exact Continuous.continuousAt (by fun_prop)
    have := hc.tendsto.mono_left (nhdsWithin_le_nhds (s := Set.Ioi 0))
    simpa using this
  refine le_of_tendsto_of_tendsto h2 h1 ?_
  filter_upwards [self_mem_nhdsWithin] with t ht
  have ht0 : 0 < (t : ℝ) := by exact_mod_cast ht
  have hmt : 0 ≤ m * (t : ℝ) := mul_nonneg hm ht0.le
  rw [inner_smul_right, Complex.re_ofReal_mul, inner_sub_right, Complex.sub_re]
  have e1 : (⟪v, v⟫_ℂ).re = ‖v‖ ^ 2 := inner_self_eq_norm_sq (𝕜 := ℂ) v
  have e2 : (⟪v, E hS t v⟫_ℂ).re ≤ Real.exp (-(m * t)) * ‖v‖ ^ 2 := by
    refine (Complex.re_le_norm _).trans ((norm_inner_le_norm _ _).trans ?_)
    have := mul_le_mul_of_nonneg_left (gap hS hd t hv) (norm_nonneg v)
    refine this.trans (le_of_eq (by ring))
  have e3 : Real.exp (-(m * t)) ≤ 1 / (1 + m * t) := by
    rw [Real.exp_neg, ← one_div]
    exact one_div_le_one_div_of_le (by linarith) (by
      have := Real.add_one_le_exp (m * (t : ℝ)); linarith)
  have e4 : m / (1 + m * (t : ℝ)) = (t : ℝ)⁻¹ * (1 - 1 / (1 + m * t)) := by field_simp; ring
  rw [e1, e4, mul_assoc]
  refine mul_le_mul_of_nonneg_left ?_ (inv_pos.mpr ht0).le
  nlinarith [mul_le_mul_of_nonneg_right e3 (sq_nonneg ‖v‖)]

end TimeOrdered

end

end QV.Continuum

#print axioms QV.Continuum.TimeOrdered.gap
#print axioms QV.Continuum.TimeOrdered.vacuum_unique
#print axioms QV.Continuum.TimeOrdered.spectrum_E
#print axioms QV.Continuum.TimeOrdered.energy_ge
#print axioms QV.Continuum.TimeOrdered.E_continuous
