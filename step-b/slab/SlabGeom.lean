import Box
import SlabOp

/-!
# Slices, time links and slab weights of the periodic cube

A link configuration of the cube with side `M` consists of the slices `sl t U` (spatial links at
time `t`) and the time links `tl t U` (from time `t` to `t+1`); `t` is a natural number, read
modulo `M`.  `E w x g y` is the weight of one time step, `W w k U` the product over the steps
`0, …, k-1`.

* `W_full`: `W w M U = exp (action w U)`;
* `W_add`, `W_flip`: the weight under translation and time reflection;
* `integral_pick`: an integral over all links, with the links taken from independent copies.
-/

namespace QV.Continuum.Slab

open MeasureTheory QV.LatticeGauge QV.YangMills
open scoped ComplexConjugate

set_option linter.unusedSectionVars false

noncomputable section

/-! ## 1. Sites and links -/

section Sites

variable {G : Type*} [Group G] {M : ℕ} [NeZero M]

/-- sites of a slice -/
abbrev TSite (M : ℕ) : Type := Transfer.Site (fun _ : Fin 3 => M)
/-- the spatial links of one slice -/
abbrev Slice (G : Type*) (M : ℕ) := Transfer.Config G (fun _ : Fin 3 => M)
/-- the time links between two slices -/
abbrev Gauge (G : Type*) (M : ℕ) := TSite M → G
/-- the links of the cube -/
abbrev Lk (M : ℕ) : Type := Site (cube M) × Fin 4

/-- the site with time `t` (modulo `M`) and spatial part `s` -/
def mk (t : ℕ) (s : TSite M) : Site (cube M) :=
  Fin.cons (α := fun i => Fin (cube M i)) (Fin.ofNat M t) s

/-- the spatial part of a site -/
def tail (x : Site (cube M)) : TSite M := fun i => x i.succ

lemma mk_time (t : ℕ) (s : TSite M) : ((mk t s) 0 : ℕ) = t % M := rfl

lemma mk_time' {t : ℕ} (ht : t < M) (s : TSite M) : ((mk t s) 0 : ℕ) = t := Nat.mod_eq_of_lt ht

lemma tail_mk (t : ℕ) (s : TSite M) : tail (mk t s) = s := rfl

lemma mk_congr {t t' : ℕ} (h : t % M = t' % M) (s : TSite M) : mk t s = mk t' s := by
  unfold mk; congr 1; exact Fin.ext h

lemma mk_tail (x : Site (cube M)) : mk (x 0 : ℕ) (tail x) = x := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · exact Fin.ext (Nat.mod_eq_of_lt (x 0).2)
  · rfl

lemma time_lt (x : Site (cube M)) : (x 0 : ℕ) < M := (x 0).2

lemma exists_mk (x : Site (cube M)) : ∃ t < M, ∃ s, x = mk t s :=
  ⟨x 0, time_lt x, tail x, (mk_tail x).symm⟩

lemma next_mk (t : ℕ) (s : TSite M) : next 0 (mk t s) = mk (t + 1) s := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · apply Fin.ext
    change (if (0 : Fin 4) = 0 then (t % M + 1) % M else t % M) = (t + 1) % M
    rw [if_pos rfl, Nat.mod_add_mod]
  · apply Fin.ext
    change (if j.succ = (0 : Fin 4) then ((s j : ℕ) + 1) % M else (s j : ℕ)) = s j
    rw [if_neg (Fin.succ_ne_zero j)]

lemma next_mk_succ (k : Fin 3) (t : ℕ) (s : TSite M) :
    next k.succ (mk t s) = mk t (Transfer.shift k s) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · apply Fin.ext
    change (if (0 : Fin 4) = k.succ then (t % M + 1) % M else t % M) = t % M
    rw [if_neg (Fin.succ_ne_zero k).symm]
  · apply Fin.ext
    change (if j.succ = k.succ then ((s j : ℕ) + 1) % M else (s j : ℕ)) = (Transfer.shift k s j : ℕ)
    by_cases h : j = k
    · subst h
      rw [if_pos rfl, Transfer.shift, Function.update_self, finRotate_val]
    · rw [if_neg (fun h' => h (Fin.succ_injective _ h')), Transfer.shift, Function.update_of_ne h]

lemma later_mk (r t : ℕ) (s : TSite M) : later r (mk t s) = mk (t + r) s := by
  induction r with
  | zero => rfl
  | succ r ih => rw [later_succ, ih, next_mk]; rfl

lemma flip_mk (t : ℕ) (s : TSite M) : flip (mk t s) = mk (M - t % M) s := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · apply Fin.ext
    change (if (0 : Fin 4) = 0 then (M - t % M) % M else t % M) = (M - t % M) % M
    rw [if_pos rfl]
  · apply Fin.ext
    change (if j.succ = (0 : Fin 4) then (M - (s j : ℕ)) % M else (s j : ℕ)) = s j
    rw [if_neg (Fin.succ_ne_zero j)]

/-- the spatial links at time `t` -/
def sl (t : ℕ) (U : Links G (cube M)) : Slice G M := fun l => U (mk t l.1, l.2.succ)

/-- the time links from time `t` to time `t+1` -/
def tl (t : ℕ) (U : Links G (cube M)) : Gauge G M := fun s => U (mk t s, 0)

lemma sl_congr {t t' : ℕ} (h : t % M = t' % M) (U : Links G (cube M)) : sl t U = sl t' U := by
  funext l; simp only [sl, mk_congr h]

lemma moveLinks_add (a b : ℕ) (U : Links G (cube M)) :
    moveLinks a (moveLinks b U) = moveLinks (a + b) U := by
  funext e
  obtain ⟨t, -, s, h⟩ := exists_mk e.1
  simp only [moveLinks, h, later_mk, add_assoc]

lemma moveLinks_zero (U : Links G (cube M)) : moveLinks 0 U = U := rfl

lemma sl_move (r t : ℕ) (U : Links G (cube M)) : sl t (moveLinks r U) = sl (t + r) U := by
  funext l; simp only [sl, moveLinks, later_mk]

lemma tl_move (r t : ℕ) (U : Links G (cube M)) : tl t (moveLinks r U) = tl (t + r) U := by
  funext l; simp only [tl, moveLinks, later_mk]

lemma sl_flip {k t : ℕ} (ht : t ≤ k) (hk : k < M) (U : Links G (cube M)) :
    sl t (flipLinks (moveLinks k U)) = sl (k - t) U := by
  funext l
  have h : (M - t % M + k) % M = (k - t) % M := by
    rw [Nat.mod_eq_of_lt (show t < M by omega), show M - t + k = (k - t) + M by omega,
      Nat.add_mod_right]
  simp only [sl, flipLinks, if_neg (Fin.succ_ne_zero l.2), moveLinks, flip_mk, later_mk,
    mk_congr h]

lemma tl_flip {k t : ℕ} (ht : t < k) (hk : k < M) (U : Links G (cube M)) :
    tl t (flipLinks (moveLinks k U)) = (tl (k - 1 - t) U)⁻¹ := by
  funext l
  have h : (M - (t + 1) % M + k) % M = (k - 1 - t) % M := by
    rw [Nat.mod_eq_of_lt (show t + 1 < M by omega),
      show M - (t + 1) + k = (k - 1 - t) + M by omega, Nat.add_mod_right]
  simp only [tl, flipLinks, if_true, moveLinks, next_mk, flip_mk, later_mk, mk_congr h,
    Pi.inv_apply]

lemma inSlab_eq {k : ℕ} {F : Links G (cube M) → ℂ} (hF : InSlab k F) {U V : Links G (cube M)}
    (h1 : ∀ t ≤ k, t < M → sl t U = sl t V) (h2 : ∀ t < k, t < M → tl t U = tl t V) :
    F U = F V := by
  refine hF U V fun x μ hx hμ => ?_
  obtain ⟨t, ht, s, rfl⟩ := exists_mk x
  rw [mk_time' ht] at hx hμ
  revert hμ
  refine Fin.cases ?_ (fun j => ?_) μ
  · intro hμ; exact congrFun (h2 t (hμ rfl) ht) s
  · intro _; exact congrFun (h1 t hx ht) (s, j)

lemma inSlab_of {k : ℕ} (hk : k < M) {F : Links G (cube M) → ℂ}
    (h : ∀ U V : Links G (cube M), (∀ t ≤ k, sl t U = sl t V) → (∀ t < k, tl t U = tl t V) →
      F U = F V) : InSlab k F := by
  intro U V hUV
  refine h U V (fun t ht => funext fun l => hUV _ _ ?_ fun h0 => absurd h0 (Fin.succ_ne_zero _))
    fun t ht => funext fun s => hUV _ _ ?_ fun _ => ?_
  · rw [mk_time' (by omega)]; exact ht
  · rw [mk_time' (by omega)]; omega
  · rw [mk_time' (by omega)]; exact ht

/-- a sum over all sites, slice by slice -/
lemma sum_sites (f : Site (cube M) → ℝ) :
    ∑ x, f x = ∑ t ∈ Finset.range M, ∑ s : TSite M, f (mk t s) := by
  let e : Fin M × TSite M ≃ Site (cube M) :=
    { toFun := fun p => mk p.1 p.2
      invFun := fun x => (⟨x 0, time_lt x⟩, tail x)
      left_inv := fun p => Prod.ext (Fin.ext (Nat.mod_eq_of_lt p.1.2)) rfl
      right_inv := fun x => mk_tail x }
  rw [Finset.sum_range (fun t => ∑ s : TSite M, f (mk t s)), ← e.sum_comp, Fintype.sum_prod_type]
  rfl

end Sites

/-! ## 2. The weights -/

section Weights

variable {G : Type*} [Group G] [TopologicalSpace G] {M : ℕ} [NeZero M]
  (w : Transfer.ClassWeight G)

/-- the weight of one time step, half of the weight of each slice included -/
def E (x : Slice G M) (g : Gauge G M) (y : Slice G M) : ℝ :=
  Real.exp (Transfer.action w x / 2 + Transfer.action w y / 2
    + ∑ l, 2 * w.φ (x l * (Transfer.act g y l)⁻¹))

/-- reflection of one time step -/
lemma E_symm (x : Slice G M) (g : Gauge G M) (y : Slice G M) : E w y g⁻¹ x = E w x g y := by
  unfold E
  congr 1
  rw [add_comm (Transfer.action w y / 2)]
  congr 1
  refine Finset.sum_congr rfl fun l _ => ?_
  congr 1
  have h : (y l * (Transfer.act g⁻¹ x l)⁻¹)⁻¹
      = (g l.1)⁻¹ * (x l * (Transfer.act g y l)⁻¹) * ((g l.1)⁻¹)⁻¹ := by
    simp only [Transfer.act, Pi.inv_apply]; group
  rw [← w.inv, h, w.conj]

/-- the weight of the time steps `0, …, k-1` -/
def W (k : ℕ) (U : Links G (cube M)) : ℝ :=
  ∏ t ∈ Finset.range k, E w (sl t U) (tl t U) (sl (t + 1) U)

lemma W_add (k k' : ℕ) (U : Links G (cube M)) :
    W w (k + k') U = W w k U * W w k' (moveLinks k U) := by
  unfold W
  rw [Finset.prod_range_add]
  congr 1
  refine Finset.prod_congr rfl fun t _ => ?_
  rw [sl_move, sl_move, tl_move, add_comm k t, add_right_comm t 1 k]

lemma W_one (U : Links G (cube M)) : W w 1 U = E w (sl 0 U) (tl 0 U) (sl 1 U) := by
  simp [W]

lemma W_inSlab {k : ℕ} (hk : k < M) :
    InSlab k fun U : Links G (cube M) => ((W w k U : ℝ) : ℂ) := by
  refine inSlab_of hk fun U V h1 h2 => ?_
  congr 1
  refine Finset.prod_congr rfl fun t ht => ?_
  have ht := Finset.mem_range.mp ht
  rw [h1 t ht.le, h1 (t + 1) ht, h2 t ht]

lemma W_flip {k : ℕ} (hk : k < M) (U : Links G (cube M)) :
    W w k (flipLinks (moveLinks k U)) = W w k U := by
  unfold W
  rw [← Finset.prod_range_reflect (fun t => E w (sl t U) (tl t U) (sl (t + 1) U)) k]
  refine Finset.prod_congr rfl fun t ht => ?_
  have ht := Finset.mem_range.mp ht
  rw [sl_flip ht.le hk, sl_flip (Nat.succ_le_of_lt ht) hk, tl_flip ht hk, E_symm,
    show k - 1 - t + 1 = k - t by omega, show k - 1 - t = k - (t + 1) by omega]

lemma shift_eq {n : Fin 4 → ℕ} (μ : Fin 4) (x : Site n) : Transfer.shift μ x = next μ x := by
  funext i
  apply Fin.ext
  by_cases h : i = μ
  · subst h
    simp only [next, if_true, Transfer.shift, Function.update_self, finRotate_val]
  · simp only [next, if_neg h, Transfer.shift, Function.update_of_ne h]

/-- The action splits into the actions of the slices and the couplings of neighbouring slices. -/
lemma action_slices (U : Links G (cube M)) :
    Transfer.action w U = ∑ t ∈ Finset.range M, (Transfer.action w (sl t U)
      + ∑ l, 2 * w.φ (sl t U l * (Transfer.act (tl t U) (sl (t + 1) U) l)⁻¹)) := by
  have h1 : ∀ t (s : TSite M) (k : Fin 3), w.φ (Transfer.plaq U (mk t s) k.succ 0) =
      w.φ (sl t U (s, k) * (Transfer.act (tl t U) (sl (t + 1) U) (s, k))⁻¹) := by
    intro t s k
    congr 1
    simp only [Transfer.plaq, shift_eq, next_mk, next_mk_succ, sl, tl, Transfer.act, mul_inv_rev,
      inv_inv, mul_assoc]
  have h2 : ∀ t (s : TSite M) (k : Fin 3), w.φ (Transfer.plaq U (mk t s) 0 k.succ) =
      w.φ (sl t U (s, k) * (Transfer.act (tl t U) (sl (t + 1) U) (s, k))⁻¹) := by
    intro t s k
    rw [← h1, ← w.inv]
    congr 1
    simp only [Transfer.plaq, mul_inv_rev, inv_inv, mul_assoc]
  have h3 : ∀ t (s : TSite M) (j k : Fin 3), Transfer.plaq U (mk t s) j.succ k.succ
      = Transfer.plaq (sl t U) s j k := by
    intro t s j k
    simp only [Transfer.plaq, shift_eq, next_mk_succ, sl]
  have split : ∀ f : Fin 4 → ℝ, ∑ μ, f μ = f 0 + ∑ j : Fin 3, f j.succ := fun f =>
    Fin.sum_univ_succ f
  have hne : ∀ j : Fin 3, ¬ ((0 : Fin 4) = j.succ) := fun j => (Fin.succ_ne_zero j).symm
  unfold Transfer.action
  rw [sum_sites]
  refine Finset.sum_congr rfl fun t _ => ?_
  rw [Fintype.sum_prod_type, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun s _ => ?_
  simp only [split, h1, h2, h3, if_true, hne, Fin.succ_ne_zero, if_false, Fin.succ_inj, zero_add]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum]
  ring

/-- **The weight of all `M` time steps is the weight of the box.** -/
lemma W_full (U : Links G (cube M)) : W w M U = Real.exp (Transfer.action w U) := by
  unfold W E
  rw [← Real.exp_sum, action_slices]
  congr 1
  have h : ∑ t ∈ Finset.range M, Transfer.action w (sl (t + 1) U)
      = ∑ t ∈ Finset.range M, Transfer.action w (sl t U) := by
    have a := Finset.sum_range_succ (fun t => Transfer.action w (sl t U)) M
    have b := Finset.sum_range_succ' (fun t => Transfer.action w (sl t U)) M
    have c : sl M U = sl 0 U := sl_congr (by simp) U
    simp only [c] at a
    linarith
  simp only [Finset.sum_add_distrib, ← Finset.sum_div, h]
  ring

variable [IsTopologicalGroup G]

lemma sl_continuous (t : ℕ) : Continuous (sl (G := G) (M := M) t) :=
  continuous_pi fun _ => continuous_apply _

lemma tl_continuous (t : ℕ) : Continuous (tl (G := G) (M := M) t) :=
  continuous_pi fun _ => continuous_apply _

lemma E_continuous :
    Continuous fun p : Slice G M × Gauge G M × Slice G M => E w p.1 p.2.1 p.2.2 := by
  have h1 : Continuous (Transfer.action w : Slice G M → ℝ) := Transfer.action_cont w
  have h2 := w.cont_φ
  unfold E Transfer.act
  refine Real.continuous_exp.comp (((h1.comp continuous_fst).div_const _ |>.add
    ((h1.comp (continuous_snd.comp continuous_snd)).div_const _)).add
    (continuous_finsetSum _ fun l _ => continuous_const.mul (h2.comp ?_)))
  fun_prop

lemma W_continuous (k : ℕ) : Continuous (W (M := M) w k) := by
  induction k with
  | zero =>
    have h : W (M := M) w 0 = fun _ => 1 := by funext U; simp [W]
    rw [h]; exact continuous_const
  | succ k ih =>
    have h : W (M := M) w (k + 1) = fun U => W w k U * E w (sl k U) (tl k U) (sl (k + 1) U) := by
      funext U; exact Finset.prod_range_succ _ _
    have h2 : Continuous fun U : Links G (cube M) =>
        ((sl k U, tl k U, sl (k + 1) U) : Slice G M × Gauge G M × Slice G M) :=
      (sl_continuous k).prodMk ((tl_continuous k).prodMk (sl_continuous (k + 1)))
    have h3 := Continuous.comp (g := fun p : Slice G M × Gauge G M × Slice G M =>
      E w p.1 p.2.1 p.2.2) (E_continuous w) h2
    rw [h]
    exact Continuous.mul ih h3

end Weights

/-! ## 3. Integrals over the links -/

section Integrals

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  (dU : Measure G) [IsProbabilityMeasure dU]
  {I J J₁ J₂ : Type*} [Fintype I] [Fintype J] [Fintype J₁] [Fintype J₂]

lemma pick_mp (σ : I → J) (hσ : Function.Injective σ) :
    MeasurePreserving (fun (V : J → G) (i : I) => V (σ i))
      (Measure.pi fun _ => dU) (Measure.pi fun _ => dU) := by
  classical
  have hmeas : Measurable (fun (V : J → G) (i : I) => V (σ i)) :=
    measurable_pi_iff.mpr fun i => measurable_pi_apply (σ i)
  refine ⟨hmeas, (Measure.pi_eq fun s hs => ?_).symm⟩
  rw [Measure.map_apply hmeas (MeasurableSet.univ_pi hs)]
  have pre : (fun (V : J → G) (i : I) => V (σ i)) ⁻¹' (Set.univ.pi s) =
      Set.univ.pi (Function.extend σ s fun _ => Set.univ) := by
    ext V
    simp only [Set.mem_preimage, Set.mem_pi, Set.mem_univ, true_imp_iff]
    constructor
    · intro h j
      by_cases hj : ∃ i, σ i = j
      · obtain ⟨i, rfl⟩ := hj; rw [hσ.extend_apply]; exact h i
      · rw [Function.extend_apply' _ _ _ hj]; trivial
    · intro h i
      have := h (σ i)
      rwa [hσ.extend_apply] at this
  rw [pre, Measure.pi_pi]
  refine (Fintype.prod_of_injective σ hσ _ _ (fun j hj => ?_) (fun i => ?_)).symm
  · rw [Function.extend_apply' _ _ _ hj]; exact measure_univ
  · rw [hσ.extend_apply]

/-- an integral over links that are taken from a larger family of independent links -/
lemma integral_inj (σ : I → J) (hσ : Function.Injective σ) {f : (I → G) → ℂ} (hf : Continuous f) :
    ∫ Q, f Q ∂(Measure.pi fun _ => dU) = ∫ V : J → G, f (fun i => V (σ i))
      ∂(Measure.pi fun _ => dU) := by
  have h := pick_mp dU σ hσ
  conv_lhs => rw [← h.map_eq]
  exact integral_map h.measurable.aemeasurable hf.aestronglyMeasurable

lemma integral_sum {f : (J₁ ⊕ J₂ → G) → ℂ} (hf : Continuous f) :
    ∫ V, f V ∂(Measure.pi fun _ => dU) = ∫ U : J₁ → G, ∫ V : J₂ → G, f (Sum.elim U V)
      ∂(Measure.pi fun _ => dU) ∂(Measure.pi fun _ => dU) := by
  have h1 := (measurePreserving_sumPiEquivProdPi_symm
    (X := fun _ : J₁ ⊕ J₂ => G) (fun _ => dU)).integral_comp' f
  have e : ∀ p : (J₁ → G) × (J₂ → G),
      (MeasurableEquiv.sumPiEquivProdPi (fun _ : J₁ ⊕ J₂ => G)).symm p = Sum.elim p.1 p.2 := by
    intro p; funext i; cases i <;> rfl
  have hc : Continuous fun p : (J₁ → G) × (J₂ → G) => Sum.elim p.1 p.2 := by
    refine continuous_pi ?_
    rintro (i | i)
    · exact (continuous_apply i).comp continuous_fst
    · exact (continuous_apply i).comp continuous_snd
  simp only [e] at h1
  rw [← h1]
  exact integral_prod _ (Transfer.integrable_of_cont _ (hf.comp hc))

lemma elim_cont (U : J₁ → G) : Continuous fun V : J₂ → G => (Sum.elim U V : J₁ ⊕ J₂ → G) := by
  refine continuous_pi ?_
  rintro (i | i)
  · exact continuous_const
  · exact continuous_apply i

/-- links taken from three independent copies -/
lemma integral_pick3 {J₃ : Type*} [Fintype J₃] (σ : I → J₁ ⊕ (J₂ ⊕ J₃))
    (hσ : Function.Injective σ) {f : (I → G) → ℂ} (hf : Continuous f) :
    ∫ Q, f Q ∂(Measure.pi fun _ => dU) = ∫ Z, ∫ U, ∫ V,
      f (fun i => Sum.elim Z (Sum.elim U V) (σ i))
      ∂(Measure.pi fun _ => dU) ∂(Measure.pi fun _ => dU) ∂(Measure.pi fun _ => dU) := by
  have hc : Continuous fun V : J₁ ⊕ (J₂ ⊕ J₃) → G => f (fun i => V (σ i)) :=
    hf.comp (continuous_pi fun i => continuous_apply _)
  rw [integral_inj dU σ hσ hf, integral_sum dU hc]
  refine integral_congr_ae (Filter.Eventually.of_forall fun Z => ?_)
  exact integral_sum dU (hc.comp (elim_cont Z))

/-- links taken from four independent copies -/
lemma integral_pick4 {J₃ J₄ : Type*} [Fintype J₃] [Fintype J₄] (σ : I → J₁ ⊕ (J₂ ⊕ (J₃ ⊕ J₄)))
    (hσ : Function.Injective σ) {f : (I → G) → ℂ} (hf : Continuous f) :
    ∫ Q, f Q ∂(Measure.pi fun _ => dU) = ∫ Z, ∫ Z', ∫ U, ∫ V,
      f (fun i => Sum.elim Z (Sum.elim Z' (Sum.elim U V)) (σ i))
      ∂(Measure.pi fun _ => dU) ∂(Measure.pi fun _ => dU) ∂(Measure.pi fun _ => dU)
      ∂(Measure.pi fun _ => dU) := by
  have hc : Continuous fun V : J₁ ⊕ (J₂ ⊕ (J₃ ⊕ J₄)) → G => f (fun i => V (σ i)) :=
    hf.comp (continuous_pi fun i => continuous_apply _)
  rw [integral_pick3 dU σ hσ hf]
  refine integral_congr_ae (Filter.Eventually.of_forall fun Z => ?_)
  refine integral_congr_ae (Filter.Eventually.of_forall fun Z' => ?_)
  exact integral_sum dU ((hc.comp (elim_cont Z)).comp (elim_cont Z'))

/-- A left invariant probability measure on a compact group is invariant under inversion. -/
lemma inv_mp [dU.IsMulLeftInvariant] : MeasurePreserving (Inv.inv : G → G) dU dU := by
  refine ⟨measurable_inv, Measure.ext fun A hA => ?_⟩
  have key : ∀ f : G → ENNReal, Measurable f → ∫⁻ g, f g⁻¹ ∂dU = ∫⁻ g, f g ∂dU := by
    intro f hf
    have h1 : ∫⁻ h, ∫⁻ g, f (g⁻¹ * h) ∂dU ∂dU = ∫⁻ g, f g⁻¹ ∂dU := by
      have : ∀ h, ∫⁻ g, f (g⁻¹ * h) ∂dU = ∫⁻ g, f g⁻¹ ∂dU := by
        intro h
        rw [← lintegral_mul_left_eq_self (fun g => f (g⁻¹ * h)) h]
        refine lintegral_congr fun g => ?_
        congr 1; group
      simp [this]
    have h2 : ∫⁻ g, ∫⁻ h, f (g⁻¹ * h) ∂dU ∂dU = ∫⁻ g, f g ∂dU := by
      simp [lintegral_mul_left_eq_self]
    rw [← h1, ← h2]
    refine lintegral_lintegral_swap (Measurable.aemeasurable ?_)
    exact hf.comp ((measurable_inv.comp measurable_snd).mul measurable_fst)
  rw [Measure.map_apply measurable_inv hA, ← lintegral_indicator_one hA,
    ← lintegral_indicator_one (measurable_inv hA), ← key _ (measurable_one.indicator hA)]
  rfl

end Integrals

end

end QV.Continuum.Slab

#print axioms QV.Continuum.Slab.W_full
#print axioms QV.Continuum.Slab.integral_pick4
#print axioms QV.Continuum.Slab.inv_mp
