import SlabSpec
import SlabFeature
import SlabKer

/-!
# The slab formula of the Wilson theory

`slabFormula_wilson`: for a compact second countable group `G` with its invariant probability
measure and a continuous unitary representation `ρ`, the statement `SlabFormula ρ dU` of
`../Box.lean` holds: at every coupling `β ≥ 0` and on every periodic cube.

* the eigenvalues `l` and eigenvectors are those of the operator on `L²` of the slices whose kernel
  is the weight of one time step (`exists_spectral`), zero eigenvalues included;
* the operator of a slab function `F` has the kernel `kF dU w k F`: the integral of `F` times the
  weight of the `k` time steps over all links except those of the slices `0` and `k`.
-/

namespace QV.Continuum.Slab

open MeasureTheory QV.LatticeGauge QV.YangMills Filter
open scoped ComplexConjugate InnerProductSpace

set_option linter.unusedSectionVars false

noncomputable section

/-! ## 1. Matrix elements between eigenvectors -/

section Mat

variable {X : Type*} [TopologicalSpace X] [CompactSpace X] [RegularSpace X]
  [SecondCountableTopology X] [MeasurableSpace X] [BorelSpace X]
  (μ : Measure X) [IsProbabilityMeasure μ] {ι : Type*} (b : HilbertBasis ι ℂ (Lp ℂ 2 μ))
  {K : C(X × X, ℂ)} {l : ι → ℝ} (hb : ∀ i, Op μ K (b i) = (l i : ℂ) • b i)

include hb

lemma mat_left (hK : adj K = K) (κ : C(X × X, ℂ)) (j i : ι) :
    mat μ b (comp μ K κ) j i = (l j : ℂ) * mat μ b κ j i := by
  unfold mat
  rw [Op_comp]
  change ⟪b j, Op μ K (Op μ κ (b i))⟫_ℂ = _
  have h := Op_adj μ K (b j) (Op μ κ (b i))
  rw [hK] at h
  rw [h, hb, inner_smul_left, Complex.conj_ofReal]

lemma mat_right (κ : C(X × X, ℂ)) (j i : ι) :
    mat μ b (comp μ κ K) j i = (l i : ℂ) * mat μ b κ j i := by
  unfold mat
  rw [Op_comp]
  change ⟪b j, Op μ κ (Op μ K (b i))⟫_ℂ = _
  rw [hb, map_smul, inner_smul_right]

end Mat

/-! ## 2. The kernels of slab functions with the weight -/

section Kernels

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {M : ℕ} [NeZero M] (dU : Measure G) [IsProbabilityMeasure dU] (w : Transfer.ClassWeight G)

/-- the weight of `k` time steps as a continuous function -/
def WC (k : ℕ) : C(Links G (cube M), ℂ) :=
  ⟨fun U => ((W w k U : ℝ) : ℂ), Complex.continuous_ofReal.comp (W_continuous w k)⟩

/-- **The kernel of the operator `X_F`** of a function `F` of the slab between `0` and `k`. -/
def kF (k : ℕ) (F : C(Links G (cube M), ℂ)) : C(Slice G M × Slice G M, ℂ) :=
  kr dU k (F * WC w k)

lemma inSlab_FW {k : ℕ} (hk : k < M) {F : C(Links G (cube M), ℂ)} (hF : InSlab k F) :
    InSlab k (F * WC w k : C(Links G (cube M), ℂ)) := by
  intro U V h
  change F U * ((W w k U : ℝ) : ℂ) = F V * ((W w k V : ℝ) : ℂ)
  have h2 : ((W w k U : ℝ) : ℂ) = ((W w k V : ℝ) : ℂ) := W_inSlab w hk U V h
  rw [hF U V h, h2]

lemma inSlab_one (k : ℕ) : InSlab k (1 : C(Links G (cube M), ℂ)) := fun _ _ _ => rfl

lemma inSlab_mv {k s : ℕ} (hM : s + k < M) {H : C(Links G (cube M), ℂ)} (hH : InSlab k H) :
    InSlab (s + k) (H.comp (mv s)) := by
  refine inSlab_of hM fun U V h1 h2 => ?_
  change H (moveLinks s U) = H (moveLinks s V)
  refine inSlab_eq hH (fun t ht _ => ?_) (fun t ht _ => ?_)
  · rw [sl_move, sl_move, h1 _ (by omega)]
  · rw [tl_move, tl_move, h2 _ (by omega)]

lemma inSlab_rf {k : ℕ} (hM : k < M) {F : C(Links G (cube M), ℂ)} (hF : InSlab k F) :
    InSlab k ((star F).comp (rf k)) := by
  refine inSlab_of hM fun U V h1 h2 => ?_
  change conj (F (flipLinks (moveLinks k U))) = conj (F (flipLinks (moveLinks k V)))
  congr 1
  refine inSlab_eq hF (fun t ht _ => ?_) (fun t ht _ => ?_)
  · rw [sl_flip ht hM, sl_flip ht hM, h1 _ (by omega)]
  · rw [tl_flip ht hM, tl_flip ht hM, h2 _ (by omega)]

lemma kF_comp {k k' : ℕ} (hk : 1 ≤ k) (hk' : 1 ≤ k') (hM : k + k' < M)
    {F H : C(Links G (cube M), ℂ)} (hF : InSlab k F) (hH : InSlab k' H) :
    kF dU w (k + k') (F * H.comp (mv k)) = comp (mS dU M) (kF dU w k F) (kF dU w k' H) := by
  unfold kF
  rw [← kr_comp dU hk hk' hM _ _ (inSlab_FW w (by omega) hF) (inSlab_FW w (by omega) hH)]
  congr 1
  ext U
  change F U * H (moveLinks k U) * ((W w (k + k') U : ℝ) : ℂ)
    = F U * ((W w k U : ℝ) : ℂ) * (H (moveLinks k U) * ((W w k' (moveLinks k U) : ℝ) : ℂ))
  rw [W_add]; push_cast; ring

variable {K : C(Slice G M × Slice G M, ℂ)}
  (hK : ∀ x y, K (x, y) = ((∫ g, E w x g y ∂(Measure.pi fun _ => dU) : ℝ) : ℂ))

include hK

lemma kF_one (hM : 1 < M) : kF dU w 1 1 = K := by
  ext p
  obtain ⟨a, b⟩ := p
  rw [K_eq dU w K hK]
  refine integral_congr_ae (Eventually.of_forall fun U => ?_)
  change (1 : ℂ) * ((W w 1 (put 1 a b U) : ℝ) : ℂ) = ((E w a (tl 0 U) b : ℝ) : ℂ)
  rw [one_mul, W_one, sl_put (by omega), sl_put hM, tl_put, if_pos rfl, if_neg one_ne_zero,
    if_pos rfl]

lemma kF_left {k : ℕ} (hk : 1 ≤ k) (hM : 1 + k < M) {H : C(Links G (cube M), ℂ)}
    (hH : InSlab k H) : kF dU w (1 + k) (H.comp (mv 1)) = comp (mS dU M) K (kF dU w k H) := by
  have h := kF_comp dU w le_rfl hk hM (inSlab_one 1) hH
  rwa [one_mul, kF_one dU w hK (by omega)] at h

lemma kF_right {k : ℕ} (hk : 1 ≤ k) (hM : k + 1 < M) {F : C(Links G (cube M), ℂ)}
    (hF : InSlab k F) : kF dU w (k + 1) F = comp (mS dU M) (kF dU w k F) K := by
  have h := kF_comp dU w hk le_rfl hM hF (inSlab_one 1)
  rw [kF_one dU w hK (by omega)] at h
  rw [← h]
  congr 1
  ext U
  exact (mul_one (F U)).symm

variable {ι : Type*} (b : HilbertBasis ι ℂ (Lp ℂ 2 (mS dU M))) {l : ι → ℝ}
  (hb : ∀ i, Op (mS dU M) K (b i) = (l i : ℂ) • b i)

include hb

/-- `s` time steps before the slab multiply the matrix element by `l j ^ s`. -/
lemma mat_steps_left (hKa : adj K = K) {k : ℕ} (hk : 1 ≤ k) {H : C(Links G (cube M), ℂ)}
    (hH : InSlab k H) (j i : ι) : ∀ s : ℕ, s + k < M →
      mat (mS dU M) b (kF dU w (s + k) (H.comp (mv s))) j i
        = (l j : ℂ) ^ s * mat (mS dU M) b (kF dU w k H) j i
  | 0, _ => by
    have e : H.comp (mv 0) = H := by ext U; rfl
    rw [e, Nat.zero_add, pow_zero, one_mul]
  | s + 1, hs => by
    have e : H.comp (mv (s + 1)) = (H.comp (mv s)).comp (mv 1) := by
      ext U
      change H (moveLinks (s + 1) U) = H (moveLinks s (moveLinks 1 U))
      rw [moveLinks_add]
    rw [e, show s + 1 + k = 1 + (s + k) by omega,
      kF_left dU w hK (by omega) (by omega) (inSlab_mv (by omega) hH), mat_left _ b hb hKa,
      mat_steps_left hKa hk hH j i s (by omega)]
    ring

/-- `r` time steps after the slab multiply the matrix element by `l i ^ r`. -/
lemma mat_steps_right {k : ℕ} (hk : 1 ≤ k) {F : C(Links G (cube M), ℂ)}
    (hF : InSlab k F) (j i : ι) : ∀ r : ℕ, k + r < M →
      mat (mS dU M) b (kF dU w (k + r) F) j i
        = (l i : ℂ) ^ r * mat (mS dU M) b (kF dU w k F) j i
  | 0, _ => by rw [Nat.add_zero, pow_zero, one_mul]
  | r + 1, hr => by
    rw [← Nat.add_assoc, kF_right dU w hK (by omega) (by omega) (inSlab_mono (by omega) hF),
      mat_right _ b hb, mat_steps_right hk hF j i r (by omega)]
    ring

omit hK hb
variable [dU.IsMulLeftInvariant]

lemma kF_adj {k : ℕ} (hk : 1 ≤ k) (hM : k < M) {F : C(Links G (cube M), ℂ)} (hF : InSlab k F) :
    kF dU w k ((star F).comp (rf k)) = adj (kF dU w k F) := by
  unfold kF
  rw [← kr_adj dU hk hM _ (inSlab_FW w hM hF)]
  congr 1
  ext U
  change conj (F (flipLinks (moveLinks k U))) * ((W w k U : ℝ) : ℂ)
    = conj (F (flipLinks (moveLinks k U)) * ((W w k (flipLinks (moveLinks k U)) : ℝ) : ℂ))
  rw [W_flip w hM, map_mul, Complex.conj_ofReal]

end Kernels

/-! ## 3. The Wilson theory -/

section Wilson

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {N : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin N) ℂ} {dU : Measure G} [IsProbabilityMeasure dU]
  {β : ℝ}

/-- The Wilson weight of the cube is the weight of its `M` time steps. -/
lemma wilson_full (hρ : Continuous ρ) (hβ : 0 ≤ β) {M : ℕ} [NeZero M] (U : Links G (cube M)) :
    Real.exp (-wilsonAction ρ β U) = W (Transfer.wilsonWeight ρ hρ β hβ) M U := by
  rw [W_full]
  congr 1
  have h1 : wilsonAction ρ β U = β * ∑ x : Site (cube M), ∑ i : Fin 4, ∑ j ∈ Finset.Ioi i,
      (1 - Transfer.chi ρ (Transfer.plaq U x i j) / N) := by
    simp only [wilsonAction, plaquette, Transfer.plaq, shift_eq, Transfer.chi]
  rw [h1, ← neg_mul]
  unfold Transfer.action
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [Transfer.half_sum (fun i j =>
    (Transfer.wilsonWeight ρ hρ β hβ).φ (Transfer.plaq U x i j))]
  · simp only [Transfer.wilsonWeight, ← Finset.mul_sum]
    ring
  · intro i j
    rw [← (Transfer.wilsonWeight ρ hρ β hβ).inv]
    congr 1
    simp only [Transfer.plaq, mul_inv_rev, inv_inv, mul_assoc]

/-- The partition function of the box with sides `T, M, M, M` in the coordinates of step-a. -/
lemma Z_ext (hρ : Continuous ρ) (hβ : 0 ≤ β) (T M : ℕ) :
    Z ρ dU β (Matrix.vecCons T fun _ : Fin 3 => M)
      = Transfer.Zgen (Transfer.wilsonWeight ρ hρ β hβ) dU
        (Transfer.extSide T fun _ : Fin 3 => M) := by
  have h1 := Transfer.Zgen_relabel (finSuccEquiv' 0).symm
    (Matrix.vecCons T fun _ : Fin 3 => M) (Transfer.wilsonWeight ρ hρ β hβ) dU
  have h2 : (fun o => (Matrix.vecCons T fun _ : Fin 3 => M : Fin 4 → ℕ)
      ((finSuccEquiv' 0).symm o)) = Transfer.extSide T (fun _ : Fin 3 => M) := by
    funext o
    rcases o with _ | k
    · simp
    · simp
  rw [Z_eq, Transfer.wilsonZ_eq ρ hρ dU β hβ, ← h1, h2]

variable [dU.IsMulLeftInvariant]

/-- The slab formula on one cube. -/
theorem slabPicture_wilson (hρ : Continuous ρ) (hβ : 0 ≤ β) (M : ℕ) [NeZero M] :
    Nonempty (SlabPicture ρ dU β M) := by
  classical
  let w := Transfer.wilsonWeight ρ hρ β hβ
  have hop : dU.IsOpenPosMeasure :=
    isOpenPosMeasure_of_mulLeftInvariant_of_compact Set.univ isCompact_univ (by simp)
  obtain ⟨V, _, _, _, v, hv, hZ⟩ := Transfer.exists_feature w dU (fun _ : Fin 3 => M)
  obtain ⟨ι, b, l, l0, hb, htr, hsum⟩ := exists_spectral (mS dU M) v
  have hK : ∀ x y, Kv v (x, y) = ((∫ g, E w x g y ∂(Measure.pi fun _ => dU) : ℝ) : ℂ) :=
    fun x y => congrArg Complex.ofReal (hv x y)
  let XX : ℕ → (Links G (cube M) → ℂ) → ι → ι → ℂ := fun k F j i =>
    if h : Continuous F then mat (mS dU M) b (kF dU w k ⟨F, h⟩) j i else 0
  have hX : ∀ (k : ℕ) (F : Links G (cube M) → ℂ) (h : Continuous F) (j i : ι),
      XX k F j i = mat (mS dU M) b (kF dU w k ⟨F, h⟩) j i := fun k F h j i => dif_pos h
  refine ⟨{ ι := ι, l := l, nonneg := l0, trace := fun T hT => ?_, X := XX,
            hs := fun k F _ _ hF _ => ?_, state := fun k F hk hkM hF hs => ?_,
            pair := fun k s F H hk hkM hF hH sF sH => ?_ }⟩
  · rw [Z_ext hρ hβ, hZ T hT]
    exact htr T hT
  · unfold HS
    simp only [hX k F hF]
    exact Op_hs (mS dU M) b _
  · have hZ0 : ((Z ρ dU β (cube M) : ℝ) : ℂ) ≠ 0 :=
      Complex.ofReal_ne_zero.mpr (Z_pos hρ hβ _).ne'
    obtain ⟨r, hr⟩ : ∃ r, M = k + r + 1 := ⟨M - k - 1, by omega⟩
    let Fc : C(Links G (cube M), ℂ) := ⟨F, hF⟩
    have sF' : InSlab (k + r) Fc := inSlab_mono (by omega) hs
    have h1 := kr_trace dU w (Kv v) hK (n := k + r) (by omega) hr.symm (Fc * WC w (k + r))
      (inSlab_FW w (by omega) sF')
    have h2 : ∀ Q : Links G (cube M), (Fc * WC w (k + r) : C(Links G (cube M), ℂ)) Q
        * ((E w (sl (k + r) Q) (tl (k + r) Q) (sl 0 Q) : ℝ) : ℂ)
        = F Q * ((Real.exp (-wilsonAction ρ β Q) : ℝ) : ℂ) := by
      intro Q
      change F Q * ((W w (k + r) Q : ℝ) : ℂ) * _ = _
      have h3 : W w M Q = W w (k + r) Q * E w (sl (k + r) Q) (tl (k + r) Q) (sl 0 Q) := by
        have h4 : W w M Q = W w (k + r + 1) Q := by rw [← hr]
        have h5 : sl (k + r + 1) Q = sl 0 Q := sl_congr (by rw [← hr]; simp) Q
        rw [h4, ← h5]
        exact Finset.prod_range_succ _ _
      rw [wilson_full hρ hβ, h3]; push_cast; ring
    simp only [h2] at h1
    have h6 := hsum (kF dU w (k + r) Fc)
    unfold expect
    rw [mul_div_cancel₀ _ hZ0, h1]
    refine h6.tsum_eq.symm.trans (tsum_congr fun i => ?_)
    rw [hX k F hF, mat_steps_right dU w hK b hb hk hs i i r (by omega),
      show M - k = r + 1 by omega]
    push_cast; ring
  · funext j i
    have hc : Continuous fun U : Links G (cube M) => osPair F s H (moveLinks k U) :=
      (osPair_continuous hF hH s).comp (moveLinks_continuous k)
    let Fc : C(Links G (cube M), ℂ) := ⟨F, hF⟩
    let Hc : C(Links G (cube M), ℂ) := ⟨H, hH⟩
    have e1 : (⟨fun U => osPair F s H (moveLinks k U), hc⟩ : C(Links G (cube M), ℂ))
        = (star Fc).comp (rf k) * (Hc.comp (mv s)).comp (mv k) := by
      ext U; rfl
    have e2 : kF dU w (2 * k + s) ⟨fun U => osPair F s H (moveLinks k U), hc⟩
        = comp (mS dU M) (adj (kF dU w k Fc)) (kF dU w (s + k) (Hc.comp (mv s))) := by
      rw [e1, show 2 * k + s = k + (s + k) by omega,
        kF_comp dU w hk (by omega) (by omega) (inSlab_rf (by omega) sF)
          (inSlab_mv (by omega) sH), kF_adj dU w hk (by omega) sF]
    rw [hX _ _ hc, e2, ← (mat_comp (mS dU M) b _ _ j i).tsum_eq]
    refine tsum_congr fun q => ?_
    rw [mat_adj, mat_steps_left dU w hK b hb (adj_Kv v) hk sH q i s (by omega), hX k F hF,
      hX k H hH]
    push_cast; ring

/-- **The slab formula holds for the Wilson theory**: formula (3.1) of the note, on every periodic
cube and at every coupling `β ≥ 0`. -/
theorem slabFormula_wilson (hρ : Continuous ρ) : SlabFormula ρ dU := by
  intro β M hβ hM
  have : NeZero M := ⟨by omega⟩
  exact slabPicture_wilson hρ hβ M

/-- The slab formula for `SU(N)` in the defining representation. -/
theorem slabFormula_SU (N : ℕ) : SlabFormula (SU.incl N) (SU.haar N) :=
  slabFormula_wilson (SU.incl_cont N)

/-- The slab formula for `SU(2)`. -/
theorem slabFormula_SU2 : SlabFormula (SU.incl 2) (SU.haar 2) := slabFormula_SU 2

end Wilson

end

end QV.Continuum.Slab

#print axioms QV.Continuum.Slab.slabPicture_wilson
#print axioms QV.Continuum.Slab.slabFormula_wilson
#print axioms QV.Continuum.Slab.slabFormula_SU2
