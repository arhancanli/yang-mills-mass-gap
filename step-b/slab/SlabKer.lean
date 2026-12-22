import SlabGeom

/-!
# The kernel of a slab function

`kr dU k Φ (a, b)` is the integral of `Φ` over all links, with the slice at time `0` equal to `a`
and the slice at time `k` equal to `b`.  For functions of the slab between the times `0` and `k`:

* `kr_comp`: the kernel of `Φ · (Ψ moved by k)` is the composition of the kernels;
* `kr_adj`: the time-reflected complex conjugate has the adjoint kernel;
* `kr_trace`: closing the slab with one more time step gives the integral over the periodic box.
-/

namespace QV.Continuum.Slab

open MeasureTheory QV.LatticeGauge QV.YangMills Filter
open scoped ComplexConjugate

set_option linter.unusedSectionVars false

noncomputable section

section Put

variable {G : Type*} [Group G] {M : ℕ} [NeZero M]

/-- the links `U` with the slice at time `0` replaced by `a` and the slice at time `k` by `b` -/
def put (k : ℕ) (a b : Slice G M) (U : Links G (cube M)) : Links G (cube M) := fun e =>
  Fin.cases (motive := fun _ => G) (U (e.1, 0)) (fun j => if (e.1 0 : ℕ) = 0 then a (tail e.1, j)
    else if (e.1 0 : ℕ) = k then b (tail e.1, j) else U (e.1, j.succ)) e.2

lemma sl_put {t : ℕ} (ht : t < M) (k : ℕ) (a b : Slice G M) (U : Links G (cube M)) :
    sl t (put k a b U) = if t = 0 then a else if t = k then b else sl t U := by
  funext l
  change (if ((mk t l.1) 0 : ℕ) = 0 then a (l.1, l.2) else if ((mk t l.1) 0 : ℕ) = k
    then b (l.1, l.2) else U (mk t l.1, l.2.succ)) = _
  rw [mk_time' ht]
  split_ifs <;> rfl

lemma tl_put (t k : ℕ) (a b : Slice G M) (U : Links G (cube M)) :
    tl t (put k a b U) = tl t U := rfl

/-- the link seen from time `k` -/
def bk (k : ℕ) (e : Lk M) : Lk M := (mk ((e.1 0 : ℕ) - k) (tail e.1), e.2)

lemma bk_inj {k : ℕ} {e e' : Lk M} (h1 : k ≤ (e.1 0 : ℕ)) (h2 : k ≤ (e'.1 0 : ℕ))
    (h : bk k e = bk k e') : e = e' := by
  have a1 := congrArg (fun z : Lk M => z.2) h
  have a2 := congrArg (fun z : Lk M => tail z.1) h
  change e.2 = e'.2 at a1
  change tail e.1 = tail e'.1 at a2
  have a3 : ((e.1 0 : ℕ) - k) % M = ((e'.1 0 : ℕ) - k) % M :=
    congrArg (fun z : Lk M => (z.1 0 : ℕ)) h
  have b1 := time_lt e.1
  have b2 := time_lt e'.1
  rw [Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)] at a3
  have a4 : (e.1 0 : ℕ) = e'.1 0 := by omega
  refine Prod.ext ?_ a1
  rw [← mk_tail e.1, ← mk_tail e'.1, a2, a4]

/-- the choice of links for `kr_comp` -/
def pickc (k : ℕ) (e : Lk M) : Lk M ⊕ (Lk M ⊕ Lk M) :=
  if (e.1 0 : ℕ) < k then .inr (.inl e)
  else if (e.1 0 : ℕ) = k ∧ e.2 ≠ 0 then .inl (bk k e) else .inr (.inr (bk k e))

lemma pickc_inj (k : ℕ) : Function.Injective (pickc (M := M) k) := by
  intro e e' h
  unfold pickc at h
  split_ifs at h <;> simp only [Sum.inr.injEq, Sum.inl.injEq, reduceCtorEq] at h
  all_goals first | exact h | exact bk_inj (by omega) (by omega) h

/-- `U` before time `k`, `Z` on the slice at time `k`, `V` after it -/
def mixc (k : ℕ) (Z U V : Links G (cube M)) : Links G (cube M) := fun e =>
  Sum.elim Z (Sum.elim U V) (pickc k e)

lemma sl_mixc_lt {k t : ℕ} (h : t < k) (ht : t < M) (Z U V : Links G (cube M)) :
    sl t (mixc k Z U V) = sl t U := by
  funext l
  simp only [sl, mixc, pickc, mk_time' ht, if_pos h, Sum.elim_inr, Sum.elim_inl]

lemma sl_mixc_eq {k : ℕ} (hk : k < M) (Z U V : Links G (cube M)) :
    sl k (mixc k Z U V) = sl 0 Z := by
  funext l
  have h : l.2.succ ≠ 0 := Fin.succ_ne_zero _
  simp only [sl, mixc, pickc, mk_time' hk, lt_irrefl, if_false, true_and, if_pos h, Sum.elim_inl,
    bk, tail_mk, Nat.sub_self]

lemma sl_mixc_gt {k t : ℕ} (h : 0 < t) (ht : t + k < M) (Z U V : Links G (cube M)) :
    sl (t + k) (mixc k Z U V) = sl t V := by
  funext l
  have h1 : ¬ (t + k < k) := by omega
  have h2 : ¬ (t + k = k ∧ l.2.succ ≠ 0) := by omega
  simp only [sl, mixc, pickc, mk_time' ht, if_neg h1, if_neg h2, Sum.elim_inr, bk, tail_mk,
    Nat.add_sub_cancel]

lemma tl_mixc_lt {k t : ℕ} (h : t < k) (ht : t < M) (Z U V : Links G (cube M)) :
    tl t (mixc k Z U V) = tl t U := by
  funext l
  simp only [tl, mixc, pickc, mk_time' ht, if_pos h, Sum.elim_inr, Sum.elim_inl]

lemma tl_mixc_ge {k t : ℕ} (ht : t + k < M) (Z U V : Links G (cube M)) :
    tl (t + k) (mixc k Z U V) = tl t V := by
  funext l
  have h1 : ¬ (t + k < k) := by omega
  have h2 : ¬ (t + k = k ∧ (0 : Fin 4) ≠ 0) := fun h => h.2 rfl
  simp only [tl, mixc, pickc, mk_time' ht, if_neg h1, if_neg h2, Sum.elim_inr, bk, tail_mk,
    Nat.add_sub_cancel]

/-- the choice of links for `kr_trace` -/
def pickt (n : ℕ) (e : Lk M) : Lk M ⊕ (Lk M ⊕ (Lk M ⊕ Lk M)) :=
  if e.2 ≠ 0 ∧ (e.1 0 : ℕ) = 0 then .inl e
  else if e.2 ≠ 0 ∧ (e.1 0 : ℕ) = n then .inr (.inl (bk n e))
  else if e.2 = 0 ∧ (e.1 0 : ℕ) = n then .inr (.inr (.inr (bk n e)))
  else .inr (.inr (.inl e))

lemma pickt_inj (n : ℕ) : Function.Injective (pickt (M := M) n) := by
  intro e e' h
  unfold pickt at h
  split_ifs at h <;> simp only [Sum.inr.injEq, Sum.inl.injEq, reduceCtorEq] at h
  all_goals first | exact h | exact bk_inj (by omega) (by omega) h

/-- the slices `0` and `n` from `A` and `B`, the time links at `n` from `V`, the others from `U` -/
def mixt (n : ℕ) (A B U V : Links G (cube M)) : Links G (cube M) := fun e =>
  Sum.elim A (Sum.elim B (Sum.elim U V)) (pickt n e)

lemma sl_mixt {n t : ℕ} (ht : t < M) (A B U V : Links G (cube M)) :
    sl t (mixt n A B U V) = if t = 0 then sl 0 A else if t = n then sl 0 B else sl t U := by
  funext l
  have h0 : l.2.succ ≠ 0 := Fin.succ_ne_zero _
  simp only [sl, mixt, pickt, mk_time' ht, bk, tail_mk, h0, ne_eq, not_false_eq_true, true_and,
    false_and, if_false]
  split_ifs with h1 h2
  · subst h1; rfl
  · subst h2; simp only [Sum.elim_inr, Sum.elim_inl, Nat.sub_self, sl]
  · rfl

lemma tl_mixt {n t : ℕ} (ht : t < M) (A B U V : Links G (cube M)) :
    tl t (mixt n A B U V) = if t = n then tl 0 V else tl t U := by
  funext l
  simp only [tl, mixt, pickt, mk_time' ht, bk, tail_mk, ne_eq, not_true_eq_false, false_and,
    if_false, true_and]
  split_ifs with h1
  · subst h1; simp only [Sum.elim_inr, Nat.sub_self, tl]
  · rfl

lemma inSlab_mono {k k' : ℕ} (h : k ≤ k') {F : Links G (cube M) → ℂ} (hF : InSlab k F) :
    InSlab k' F := fun U V hUV => hF U V fun x μ hx hμ =>
  hUV x μ (hx.trans h) fun h0 => (hμ h0).trans_le h

lemma flip_injective : Function.Injective (flip (n := cube M)) := by
  refine Function.LeftInverse.injective (g := flip) fun x => ?_
  obtain ⟨t, ht, s, rfl⟩ := exists_mk x
  rw [flip_mk, flip_mk]
  refine mk_congr ?_ s
  rw [Nat.mod_eq_of_lt ht]
  rcases Nat.eq_zero_or_pos t with h | h
  · subst h; simp
  · rw [Nat.mod_eq_of_lt (show M - t < M by omega), show M - (M - t) = t by omega,
      Nat.mod_eq_of_lt ht]

end Put

section Ker

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {M : ℕ} [NeZero M] (dU : Measure G) [IsProbabilityMeasure dU]

/-- the measure on the links of a slice -/
abbrev mS (dU : Measure G) (M : ℕ) : Measure (Slice G M) := Measure.pi fun _ => dU

lemma put_continuous (k : ℕ) : Continuous fun p : (Slice G M × Slice G M) × Links G (cube M) =>
    put k p.1.1 p.1.2 p.2 := by
  refine continuous_pi fun e => ?_
  obtain ⟨x, μ⟩ := e
  refine Fin.cases ?_ (fun j => ?_) μ
  · exact (continuous_apply (x, (0 : Fin 4))).comp continuous_snd
  · change Continuous fun p : (Slice G M × Slice G M) × Links G (cube M) =>
      if (x 0 : ℕ) = 0 then p.1.1 (tail x, j) else if (x 0 : ℕ) = k then p.1.2 (tail x, j)
        else p.2 (x, j.succ)
    split_ifs
    · exact (continuous_apply (tail x, j)).comp (continuous_fst.comp continuous_fst)
    · exact (continuous_apply (tail x, j)).comp (continuous_snd.comp continuous_fst)
    · exact (continuous_apply (x, j.succ)).comp continuous_snd

/-- **The kernel** of a function of the links. -/
def kr (k : ℕ) (Φ : C(Links G (cube M), ℂ)) : C(Slice G M × Slice G M, ℂ) :=
  ⟨fun p => ∫ U, Φ (put k p.1 p.2 U) ∂(Measure.pi fun _ => dU), by
    have hc : Continuous (Function.uncurry fun (p : Slice G M × Slice G M)
        (U : Links G (cube M)) => Φ (put k p.1 p.2 U)) := Φ.continuous.comp (put_continuous k)
    have := continuous_parametric_integral_of_continuous
      (μ := (Measure.pi fun _ => dU : Measure (Links G (cube M)))) hc isCompact_univ
    simpa using this⟩

/-- translation in time as a continuous map -/
def mv (k : ℕ) : C(Links G (cube M), Links G (cube M)) := ⟨moveLinks k, moveLinks_continuous k⟩

/-- translation by `k` followed by time reflection -/
def rf (k : ℕ) : C(Links G (cube M), Links G (cube M)) :=
  ⟨fun U => flipLinks (moveLinks k U), flipLinks_continuous.comp (moveLinks_continuous k)⟩

lemma integral_sl0 {f : Slice G M → ℂ} (hf : Continuous f) :
    ∫ x, f x ∂(mS dU M) = ∫ U : Links G (cube M), f (sl 0 U) ∂(Measure.pi fun _ => dU) := by
  refine integral_inj dU (fun l : TSite M × Fin 3 => ((mk 0 l.1, l.2.succ) : Lk M)) ?_ hf
  intro l l' h
  have h1 : l.1 = l'.1 := congrArg (fun z : Lk M => tail z.1) h
  have h2 : l.2.succ = l'.2.succ := congrArg (fun z : Lk M => z.2) h
  exact Prod.ext h1 (Fin.succ_injective _ h2)

lemma integral_tl0 {f : Gauge G M → ℂ} (hf : Continuous f) :
    ∫ g, f g ∂(Measure.pi fun _ => dU) = ∫ U : Links G (cube M), f (tl 0 U)
      ∂(Measure.pi fun _ => dU) := by
  refine integral_inj dU (fun s : TSite M => ((mk 0 s, 0) : Lk M)) ?_ hf
  intro l l' h
  exact congrArg (fun z : Lk M => tail z.1) h

/-- **Composition.** -/
theorem kr_comp {k k' : ℕ} (hk : 1 ≤ k) (hk' : 1 ≤ k') (hM : k + k' < M)
    (Φ Ψ : C(Links G (cube M), ℂ)) (hΦ : InSlab k Φ) (hΨ : InSlab k' Ψ) :
    kr dU (k + k') (Φ * Ψ.comp (mv k)) = comp (mS dU M) (kr dU k Φ) (kr dU k' Ψ) := by
  ext p
  obtain ⟨a, b⟩ := p
  change ∫ Q, (Φ * Ψ.comp (mv k)) (put (k + k') a b Q) ∂_
    = ∫ z, kr dU k Φ (a, z) * kr dU k' Ψ (z, b) ∂_
  have hc : Continuous fun Q : Links G (cube M) => (Φ * Ψ.comp (mv k)) (put (k + k') a b Q) :=
    (Φ * Ψ.comp (mv k)).continuous.comp ((put_continuous (k + k')).comp
      (continuous_const (y := (a, b)) |>.prodMk continuous_id))
  have hg : Continuous fun z => kr dU k Φ (a, z) * kr dU k' Ψ (z, b) := by fun_prop
  rw [integral_pick3 dU (pickc k) (pickc_inj k) hc, integral_sl0 dU hg]
  refine integral_congr_ae (Eventually.of_forall fun Z => ?_)
  have key : ∀ U V : Links G (cube M),
      (Φ * Ψ.comp (mv k)) (put (k + k') a b (mixc k Z U V))
        = Φ (put k a (sl 0 Z) U) * Ψ (put k' (sl 0 Z) b V) := by
    intro U V
    change Φ (put (k + k') a b (mixc k Z U V)) * Ψ (moveLinks k (put (k + k') a b (mixc k Z U V)))
      = _
    congr 1
    · refine inSlab_eq hΦ (fun t ht htM => ?_) (fun t ht htM => ?_)
      · rw [sl_put htM, sl_put htM]
        rcases Nat.eq_zero_or_pos t with h | h
        · rw [if_pos h, if_pos h]
        · rw [if_neg (by omega), if_neg (by omega), if_neg (by omega)]
          rcases ht.eq_or_lt with h' | h'
          · subst h'; rw [if_pos rfl, sl_mixc_eq htM]
          · rw [if_neg (by omega), sl_mixc_lt h' htM]
      · rw [tl_put, tl_put, tl_mixc_lt ht htM]
    · refine inSlab_eq hΨ (fun t ht htM => ?_) (fun t ht htM => ?_)
      · rw [sl_move, sl_put (by omega), sl_put htM, if_neg (by omega)]
        rcases ht.eq_or_lt with h' | h'
        · subst h'; rw [if_pos (by omega), if_neg (by omega), if_pos rfl]
        · rw [if_neg (by omega)]
          rcases Nat.eq_zero_or_pos t with h | h
          · subst h; rw [if_pos rfl, Nat.zero_add, sl_mixc_eq (by omega)]
          · rw [if_neg (by omega), if_neg (by omega), sl_mixc_gt h (by omega)]
      · rw [tl_move, tl_put, tl_put, tl_mixc_ge (by omega)]
  change ∫ U, ∫ V, (Φ * Ψ.comp (mv k)) (put (k + k') a b (mixc k Z U V)) ∂_ ∂_ = _
  simp only [key, integral_const_mul, integral_mul_const]
  rfl

variable [dU.IsMulLeftInvariant]

lemma integral_rf (k : ℕ) {f : Links G (cube M) → ℂ} (hf : Continuous f) :
    ∫ U, f (rf k U) ∂(Measure.pi fun _ => dU) = ∫ U, f U ∂(Measure.pi fun _ => dU) := by
  let i₀ : Links G (cube M) → Links G (cube M) := fun V e => if e.2 = 0 then (V e)⁻¹ else V e
  have hi : MeasurePreserving i₀ (Measure.pi fun _ => dU) (Measure.pi fun _ => dU) := by
    refine measurePreserving_pi (fun _ : Lk M => dU) (fun _ => dU)
      (f := fun e g => if e.2 = 0 then g⁻¹ else g) fun e => ?_
    by_cases h : e.2 = 0
    · simpa only [h, if_true] using inv_mp dU
    · simp only [h, if_false]
      exact MeasurePreserving.id dU
  have hic : Continuous i₀ := by
    refine continuous_pi fun e => ?_
    change Continuous fun V : Links G (cube M) => if e.2 = 0 then (V e)⁻¹ else V e
    split_ifs
    · exact (continuous_apply e).inv
    · exact continuous_apply e
  have h1 : ∫ U, f U ∂(Measure.pi fun _ => dU) = ∫ U, f (i₀ U) ∂(Measure.pi fun _ => dU) := by
    conv_lhs => rw [← hi.map_eq]
    exact integral_map hi.measurable.aemeasurable hf.aestronglyMeasurable
  let σ : Lk M → Lk M := fun e => (if e.2 = 0 then flip (next 0 e.1) else flip e.1, e.2)
  have hσ : Function.Injective σ := by
    intro e e' h
    have h2 := congrArg (fun z : Lk M => z.2) h
    have h3 := congrArg (fun z : Lk M => z.1) h
    change e.2 = e'.2 at h2
    change (if e.2 = 0 then flip (next 0 e.1) else flip e.1)
        = if e'.2 = 0 then flip (next 0 e'.1) else flip e'.1 at h3
    rw [← h2] at h3
    refine Prod.ext ?_ h2
    split_ifs at h3
    · exact next_zero_injective (flip_injective h3)
    · exact flip_injective h3
  have h2 := integral_inj dU σ hσ (hf.comp hic)
  have h3 : ∀ V : Links G (cube M), (f ∘ i₀) (fun e => V (σ e)) = f (flipLinks V) := by
    intro V
    change f _ = f _
    congr 1; funext e
    simp only [i₀, σ, flipLinks]
    split_ifs with h
    · rw [h]
    · rfl
  simp only [h3] at h2
  let σ' : Lk M → Lk M := fun e => (later k e.1, e.2)
  have hσ' : Function.Injective σ' := by
    intro e e' h
    have h2 := congrArg (fun z : Lk M => z.2) h
    have h3 := congrArg (fun z : Lk M => z.1) h
    exact Prod.ext ((laterEquiv (n := cube M) k).injective h3) h2
  have h4 := integral_inj dU σ' hσ' (hf.comp flipLinks_continuous)
  rw [h1]
  exact (h2.trans h4).symm

/-- **Reflection.** -/
theorem kr_adj {k : ℕ} (hk : 1 ≤ k) (hM : k < M) (Φ : C(Links G (cube M), ℂ))
    (hΦ : InSlab k Φ) : kr dU k ((star Φ).comp (rf k)) = adj (kr dU k Φ) := by
  ext p
  obtain ⟨a, b⟩ := p
  change ∫ U, conj (Φ (flipLinks (moveLinks k (put k a b U)))) ∂_
    = conj (∫ U, Φ (put k b a U) ∂_)
  have key : ∀ U, Φ (flipLinks (moveLinks k (put k a b U))) = Φ (put k b a (rf k U)) := by
    intro U
    change _ = Φ (put k b a (flipLinks (moveLinks k U)))
    refine inSlab_eq hΦ (fun t ht htM => ?_) (fun t ht htM => ?_)
    · rw [sl_flip ht hM, sl_put (by omega), sl_put htM, sl_flip ht hM]
      rcases Nat.eq_zero_or_pos t with h | h
      · subst h; rw [if_neg (by omega), if_pos (by omega), if_pos rfl]
      · rcases ht.eq_or_lt with h' | h'
        · subst h'; rw [if_pos (by omega), if_neg (by omega), if_pos rfl]
        · rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_neg (by omega)]
    · rw [tl_flip ht hM, tl_put, tl_put, tl_flip ht hM]
  simp only [key]
  rw [integral_conj]
  congr 1
  exact integral_rf dU k (f := fun U => Φ (put k b a U)) (Φ.continuous.comp
    ((put_continuous k).comp (continuous_const (y := (b, a)) |>.prodMk continuous_id)))

omit [dU.IsMulLeftInvariant]

variable (w : Transfer.ClassWeight G) (K : C(Slice G M × Slice G M, ℂ))
  (hK : ∀ x y, K (x, y) = ((∫ g, E w x g y ∂(Measure.pi fun _ => dU) : ℝ) : ℂ))

include hK in
lemma K_eq (x y : Slice G M) : K (x, y) = ∫ U : Links G (cube M), ((E w x (tl 0 U) y : ℝ) : ℂ)
    ∂(Measure.pi fun _ => dU) := by
  have hc : Continuous fun g : Gauge G M => ((E w x g y : ℝ) : ℂ) := by
    have h2 : Continuous fun g : Gauge G M => ((x, g, y) : Slice G M × Gauge G M × Slice G M) :=
      continuous_const.prodMk (continuous_id.prodMk continuous_const)
    have h3 := Continuous.comp (g := fun p : Slice G M × Gauge G M × Slice G M =>
      E w p.1 p.2.1 p.2.2) (E_continuous w) h2
    exact Complex.continuous_ofReal.comp h3
  rw [hK, ← integral_complex_ofReal]
  exact integral_tl0 dU hc

include hK in
/-- **The trace.** -/
theorem kr_trace {n : ℕ} (hn : 1 ≤ n) (hM : n + 1 = M) (Φ : C(Links G (cube M), ℂ))
    (hΦ : InSlab n Φ) :
    ∫ Q, Φ Q * ((E w (sl n Q) (tl n Q) (sl 0 Q) : ℝ) : ℂ) ∂(Measure.pi fun _ => dU)
      = ∫ p, kr dU n Φ p * K (p.2, p.1) ∂((mS dU M).prod (mS dU M)) := by
  have h2 : Continuous fun U : Links G (cube M) =>
      ((sl n U, tl n U, sl 0 U) : Slice G M × Gauge G M × Slice G M) :=
    (sl_continuous n).prodMk ((tl_continuous n).prodMk (sl_continuous 0))
  have h3 := Continuous.comp (g := fun p : Slice G M × Gauge G M × Slice G M =>
      E w p.1 p.2.1 p.2.2) (E_continuous w) h2
  have hf : Continuous fun Q : Links G (cube M) =>
      Φ Q * ((E w (sl n Q) (tl n Q) (sl 0 Q) : ℝ) : ℂ) :=
    Φ.continuous.mul (Complex.continuous_ofReal.comp h3)
  rw [integral_pick4 dU (pickt n) (pickt_inj n) hf,
    integral_prod _ (Transfer.integrable_of_cont _ (by fun_prop))]
  have hc1 : Continuous fun a => ∫ b, kr dU n Φ (a, b) * K (b, a) ∂(mS dU M) :=
    (comp (mS dU M) (kr dU n Φ) K).continuous.comp (continuous_id.prodMk continuous_id)
  refine Eq.trans ?_ (integral_sl0 dU hc1).symm
  refine integral_congr_ae (Eventually.of_forall fun A => ?_)
  have hc2 : Continuous fun b => kr dU n Φ (sl 0 A, b) * K (b, sl 0 A) := by fun_prop
  refine Eq.trans ?_ (integral_sl0 dU hc2).symm
  refine integral_congr_ae (Eventually.of_forall fun B => ?_)
  have key : ∀ U V : Links G (cube M),
      Φ (mixt n A B U V) * ((E w (sl n (mixt n A B U V)) (tl n (mixt n A B U V))
        (sl 0 (mixt n A B U V)) : ℝ) : ℂ)
      = Φ (put n (sl 0 A) (sl 0 B) U) * ((E w (sl 0 B) (tl 0 V) (sl 0 A) : ℝ) : ℂ) := by
    intro U V
    congr 1
    · refine inSlab_eq hΦ (fun t ht htM => ?_) (fun t ht htM => ?_)
      · rw [sl_mixt htM, sl_put htM]
      · rw [tl_mixt htM, tl_put, if_neg (by omega)]
    · rw [sl_mixt (by omega), sl_mixt (by omega), tl_mixt (by omega), if_neg (by omega),
        if_pos rfl, if_pos rfl, if_pos rfl]
  change ∫ U, ∫ V, Φ (mixt n A B U V) * ((E w (sl n (mixt n A B U V)) (tl n (mixt n A B U V))
        (sl 0 (mixt n A B U V)) : ℝ) : ℂ) ∂_ ∂_ = _
  simp only [key, integral_const_mul, integral_mul_const]
  rw [← K_eq dU w K hK]
  rfl

end Ker

end

end QV.Continuum.Slab

#print axioms QV.Continuum.Slab.kr_comp
#print axioms QV.Continuum.Slab.kr_adj
#print axioms QV.Continuum.Slab.kr_trace
