import Mathlib
import LatticeGap.Trace
import LatticeGap.Fock

/-!
# Part 2b: cutting the lattice along one axis

Axes are a finite type `ι`, sides `n : ι → ℕ`, sites `(i : ι) → Fin (n i)` with
periodic shifts, link variables `U (x, μ) : G`. The plaquette weight is a class
function with a finite positive-definite expansion (`ClassWeight`).
For axes `Option κ` the axis `none` is cut: the partition function with side
`T` in that direction is the `T`-fold cyclic integral of a kernel `⟪v x, v y⟫`
on slice configurations, with `v` independent of `T`.
-/

namespace QV.YangMills.Transfer

set_option linter.unusedSectionVars false

open MeasureTheory Filter Topology

noncomputable section

local notation "⟪" x ", " y "⟫" => inner ℝ x y

section Defs

variable {ι : Type} [DecidableEq ι]

/-- Sites of the periodic box with sides `n`. -/
abbrev Site (n : ι → ℕ) : Type := (i : ι) → Fin (n i)

/-- Periodic unit shift in direction `μ`. -/
def shift {n : ι → ℕ} (μ : ι) (x : Site n) : Site n :=
  Function.update x μ (finRotate (n μ) (x μ))

/-- Link variables: one group element per site and direction. -/
abbrev Config (G : Type*) (n : ι → ℕ) := Site n × ι → G

/-- Ordered product around the plaquette at `x` in the plane `μ, ν`. -/
def plaq {G : Type*} [Group G] {n : ι → ℕ} (U : Config G n) (x : Site n) (μ ν : ι) : G :=
  U (x, μ) * U (shift μ x, ν) * (U (shift ν x, μ))⁻¹ * (U (x, ν))⁻¹

end Defs

/-- A class function on `G` with a finite expansion showing that
`φ (x * y⁻¹)` is a constant plus a positive semidefinite kernel. -/
structure ClassWeight (G : Type*) [Group G] [TopologicalSpace G] where
  φ : G → ℝ
  J : Type
  fJ : Fintype J
  u : G → J → ℝ
  c : ℝ
  cont : Continuous u
  fact : ∀ x y, φ (x * y⁻¹) = c + ∑ j, u x j * u y j
  conj : ∀ h g, φ (h * g * h⁻¹) = φ g

attribute [instance] ClassWeight.fJ

variable {G : Type*} [Group G] [TopologicalSpace G]

lemma ClassWeight.inv (w : ClassWeight G) (g : G) : w.φ g⁻¹ = w.φ g := by
  have h1 := w.fact 1 g
  have h2 := w.fact g 1
  rw [one_mul] at h1
  rw [inv_one, mul_one] at h2
  rw [h1, h2]
  simp only [mul_comm]

lemma ClassWeight.cont_φ (w : ClassWeight G) : Continuous w.φ := by
  have h : w.φ = fun g => w.c + ∑ j, w.u g j * w.u 1 j := by
    funext g
    have h2 := w.fact g 1
    rwa [inv_one, mul_one] at h2
  have := w.cont
  rw [h]; fun_prop

section Action

variable {ι : Type} [DecidableEq ι] [Fintype ι]

/-- Sum of the weight over all sites and ordered pairs of distinct directions. -/
def action (w : ClassWeight G) {n : ι → ℕ} (U : Config G n) : ℝ :=
  ∑ x, ∑ μ, ∑ ν, if μ = ν then 0 else w.φ (plaq U x μ ν)

variable [IsTopologicalGroup G]

lemma action_cont (w : ClassWeight G) {n : ι → ℕ} :
    Continuous (action w : Config G n → ℝ) := by
  unfold action
  refine continuous_finsetSum _ fun x _ => continuous_finsetSum _ fun μ _ =>
    continuous_finsetSum _ fun ν _ => ?_
  split_ifs
  · exact continuous_const
  · refine w.cont_φ.comp ?_
    unfold plaq
    fun_prop

variable [MeasurableSpace G]

/-- Partition function of the box with sides `n`. -/
def Zgen (w : ClassWeight G) (ν : Measure G) (n : ι → ℕ) : ℝ :=
  ∫ U : Config G n, Real.exp (action w U) ∂(Measure.pi fun _ => ν)

end Action

section Cut

variable {κ : Type}

/-- Sides of a box with axes `Option κ`: side `T` along `none`. -/
abbrev extSide (T : ℕ) (m : κ → ℕ) : Option κ → ℕ := fun o => o.elim T m

variable {T : ℕ} {m : κ → ℕ}

def mk (t : Fin T) (s : Site m) : Site (extSide T m) := fun o =>
  match o with
  | none => t
  | some k => s k

lemma mk_eta (σ : Site (extSide T m)) : mk (σ none) (fun k => σ (some k)) = σ := by
  funext o; cases o <;> rfl

def siteEquiv : Fin T × Site m ≃ Site (extSide T m) where
  toFun p := mk p.1 p.2
  invFun σ := (σ none, fun k => σ (some k))
  left_inv _ := rfl
  right_inv σ := mk_eta σ

lemma siteEquiv_apply (t : Fin T) (s : Site m) : siteEquiv (t, s) = mk t s := rfl

variable [DecidableEq κ]

lemma shift_none (t : Fin T) (s : Site m) :
    shift none (mk t s) = mk (finRotate T t) s := by
  funext o
  rcases o with _ | k
  · exact Function.update_self _ _ _
  · exact Function.update_of_ne (Option.some_ne_none k) _ _

lemma shift_some (t : Fin T) (s : Site m) (k : κ) :
    shift (some k) (mk t s) = mk t (shift k s) := by
  funext o
  rcases o with _ | j
  · exact Function.update_of_ne (Option.some_ne_none k).symm _ _
  · by_cases h : j = k
    · subst h
      exact (Function.update_self (some j) _ _).trans (Function.update_self j _ s).symm
    · exact (Function.update_of_ne (by simpa using h) _ _).trans
        (Function.update_of_ne h _ s).symm

/-- Assemble a configuration from slice links and links along the cut axis. -/
def glue (p : (Fin T → Config G m) × (Fin T → Site m → G)) : Config G (extSide T m) := fun l =>
  match l.2 with
  | none => p.2 (l.1 none) (fun j => l.1 (some j))
  | some k => p.1 (l.1 none) (fun j => l.1 (some j), k)

lemma glue_none (p : (Fin T → Config G m) × (Fin T → Site m → G)) (t : Fin T) (s : Site m) :
    glue p (mk t s, none) = p.2 t s := rfl

lemma glue_some (p : (Fin T → Config G m) × (Fin T → Site m → G)) (t : Fin T) (s : Site m)
    (k : κ) : glue p (mk t s, some k) = p.1 t (s, k) := rfl

lemma glue_cont : Continuous (glue : (Fin T → Config G m) × (Fin T → Site m → G) → _) := by
  refine continuous_pi ?_
  rintro ⟨σ, o⟩
  rcases o with _ | k
  · exact (continuous_apply _).comp ((continuous_apply _).comp continuous_snd)
  · exact (continuous_apply _).comp ((continuous_apply _).comp continuous_fst)

/-- Gauge transformation of a slice configuration. -/
def act (g : Site m → G) (y : Config G m) : Config G m := fun l =>
  g l.1 * y l * (g (shift l.2 l.1))⁻¹

lemma act_mul (g h : Site m → G) (y : Config G m) : act (g * h) y = act g (act h y) := by
  funext l; simp only [act, Pi.mul_apply, mul_inv_rev, mul_assoc]

lemma act_cont [IsTopologicalGroup G] :
    Continuous fun p : (Site m → G) × Config G m => act p.1 p.2 := by
  unfold act; fun_prop

variable [Fintype κ]

/-- The action splits into slice terms and couplings of neighbouring slices. -/
lemma action_glue (w : ClassWeight G) (p : (Fin T → Config G m) × (Fin T → Site m → G)) :
    action w (glue p) = ∑ t, (action w (p.1 t) +
      ∑ l, 2 * w.φ (p.1 t l * (act (p.2 t) (p.1 (finRotate T t)) l)⁻¹)) := by
  have h1 : ∀ t s k, w.φ (plaq (glue p) (mk t s) (some k) none) =
      w.φ (p.1 t (s, k) * (act (p.2 t) (p.1 (finRotate T t)) (s, k))⁻¹) := by
    intro t s k
    congr 1
    simp only [plaq, shift_none, shift_some, glue_none, glue_some, act, mul_inv_rev, inv_inv,
      mul_assoc]
  have h2 : ∀ t s k, w.φ (plaq (glue p) (mk t s) none (some k)) =
      w.φ (p.1 t (s, k) * (act (p.2 t) (p.1 (finRotate T t)) (s, k))⁻¹) := by
    intro t s k
    rw [← h1, ← w.inv]
    congr 1
    simp only [plaq, mul_inv_rev, inv_inv, mul_assoc]
  have h3 : ∀ t s j k, plaq (glue p) (mk t s) (some j) (some k) = plaq (p.1 t) s j k := by
    intro t s j k
    simp only [plaq, shift_some, glue_some]
  unfold action
  rw [← Equiv.sum_comp siteEquiv, Fintype.sum_prod_type]
  refine Finset.sum_congr rfl fun t _ => ?_
  simp only [siteEquiv_apply, Fintype.sum_option, h1, h2, h3, if_true, reduceCtorEq, if_false,
    Option.some.injEq, zero_add, Fintype.sum_prod_type]
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun s _ => ?_
  rw [Finset.sum_add_distrib, ← Finset.mul_sum]
  ring

variable [MeasurableSpace G]

lemma glue_measurePreserving (ν : Measure G) [IsProbabilityMeasure ν] :
    MeasurePreserving (glue : (Fin T → Config G m) × (Fin T → Site m → G) → _)
      ((Measure.pi fun _ => Measure.pi fun _ => ν).prod
        (Measure.pi fun _ => Measure.pi fun _ => ν)) (Measure.pi fun _ => ν) := by
  have hmeas : Measurable (glue : (Fin T → Config G m) × (Fin T → Site m → G) → _) := by
    refine measurable_pi_iff.mpr ?_
    rintro ⟨σ, o⟩
    rcases o with _ | k
    · exact (measurable_pi_apply _).comp ((measurable_pi_apply _).comp measurable_snd)
    · exact (measurable_pi_apply _).comp ((measurable_pi_apply _).comp measurable_fst)
  refine ⟨hmeas, (Measure.pi_eq fun s hs => ?_).symm⟩
  rw [Measure.map_apply hmeas (MeasurableSet.univ_pi hs)]
  have pre : (glue : (Fin T → Config G m) × (Fin T → Site m → G) → _) ⁻¹' (Set.univ.pi s) =
      (Set.univ.pi fun t => Set.univ.pi fun l : Site m × κ => s (mk t l.1, some l.2)) ×ˢ
        (Set.univ.pi fun t => Set.univ.pi fun a => s (mk t a, none)) := by
    ext p
    simp only [Set.mem_preimage, Set.mem_prod, Set.mem_pi, Set.mem_univ, true_imp_iff]
    constructor
    · intro h
      exact ⟨fun t l => h (mk t l.1, some l.2), fun t a => h (mk t a, none)⟩
    · rintro ⟨h1, h2⟩ ⟨σ, o⟩
      obtain ⟨⟨t, a⟩, rfl⟩ := siteEquiv.surjective σ
      rcases o with _ | k
      · exact h2 t a
      · exact h1 t (a, k)
  rw [pre, Measure.prod_prod]
  simp only [Measure.pi_pi]
  rw [Fintype.prod_prod_type, ← Equiv.prod_comp siteEquiv, Fintype.prod_prod_type]
  simp only [siteEquiv_apply, Fintype.prod_option, Finset.prod_mul_distrib,
    Fintype.prod_prod_type]
  rw [mul_comm]

lemma integral_mp {α β : Type*} [MeasurableSpace α] [MeasurableSpace β] {μ : Measure α}
    {ν : Measure β} {f : α → β} (hf : MeasurePreserving f μ ν) {g : β → ℝ}
    (hg : AEStronglyMeasurable g ν) : ∫ y, g y ∂ν = ∫ x, g (f x) ∂μ := by
  have h := hf.map_eq
  subst h
  exact integral_map hf.measurable.aemeasurable hg

variable [IsTopologicalGroup G] [CompactSpace G] [SecondCountableTopology G] [BorelSpace G]

/-- **The cut.** For fixed remaining sides `m`, all partition functions with side
`T ≥ 1` along the cut axis are power sums of one nonnegative summable sequence. -/
theorem option_rect (w : ClassWeight G) (ν : Measure G) [IsProbabilityMeasure ν]
    [ν.IsMulLeftInvariant] (m : κ → ℕ) :
    ∃ q : ℕ → ℝ, (∀ i, 0 ≤ q i) ∧ Summable q ∧
      ∀ T : ℕ, 1 ≤ T → HasSum (fun i => q i ^ T) (Zgen w ν (extSide T m)) := by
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
  obtain ⟨q, q0, qs, hq⟩ := trace_feature (Measure.pi fun _ : Site m × κ => ν) hv
  refine ⟨q, q0, qs, fun T hT => ?_⟩
  have hZ : Zgen w ν (extSide T m) = ∫ x, ∏ t, ⟪v (x t), v (x (finRotate T t))⟫
      ∂(Measure.pi fun _ : Fin T => Measure.pi fun _ : Site m × κ => ν) := by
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
  rw [hZ]
  exact hq T hT

end Cut

section Relabel

variable {ι ι' : Type} [Fintype ι] [DecidableEq ι] [Fintype ι'] [DecidableEq ι']

lemma pullback_mp [MeasurableSpace G] (ν : Measure G) [IsProbabilityMeasure ν]
    {S S' : Type*} [Fintype S] [Fintype S'] (E : S ≃ S') :
    MeasurePreserving (fun (V : S' → G) (a : S) => V (E a))
      (Measure.pi fun _ => ν) (Measure.pi fun _ => ν) := by
  have hmeas : Measurable (fun (V : S' → G) (a : S) => V (E a)) :=
    measurable_pi_iff.mpr fun a => measurable_pi_apply (E a)
  refine ⟨hmeas, (Measure.pi_eq fun s hs => ?_).symm⟩
  rw [Measure.map_apply hmeas (MeasurableSet.univ_pi hs)]
  have pre : (fun (V : S' → G) (a : S) => V (E a)) ⁻¹' (Set.univ.pi s) =
      Set.univ.pi fun b => s (E.symm b) := by
    ext V
    simp only [Set.mem_preimage, Set.mem_pi, Set.mem_univ, true_imp_iff]
    constructor
    · intro h b; simpa using h (E.symm b)
    · intro h a; simpa using h (E a)
  rw [pre, Measure.pi_pi, Equiv.prod_comp E.symm fun a => ν (s a)]

variable (e : ι ≃ ι') (n : ι' → ℕ)

/-- Relabelling of sites. -/
def siteE : Site n ≃ Site (fun i => n (e i)) := (Equiv.piCongrLeft (fun j => Fin (n j)) e).symm

lemma siteE_apply (x : Site n) : siteE e n x = fun i => x (e i) := rfl

lemma siteE_shift (x : Site n) (μ : ι) :
    siteE e n (shift (e μ) x) = shift μ (siteE e n x) := by
  rw [siteE_apply, siteE_apply]
  funext i
  by_cases h : i = μ
  · subst h
    exact (Function.update_self (e i) _ x).trans
      (Function.update_self i _ (fun i => x (e i))).symm
  · exact (Function.update_of_ne (e.injective.ne h) _ x).trans
      (Function.update_of_ne h _ (fun i => x (e i))).symm

/-- Relabelling of links. -/
def linkE : Site n × ι' ≃ Site (fun i => n (e i)) × ι := (siteE e n).prodCongr e.symm

lemma linkE_apply (x : Site n) (μ : ι) : linkE e n (x, e μ) = (siteE e n x, μ) := by
  simp [linkE]

lemma action_relabel (w : ClassWeight G) (V : Config G (fun i => n (e i))) :
    action w (fun l => V (linkE e n l)) = action w V := by
  have h1 : ∀ x μ ν, plaq (fun l => V (linkE e n l)) x (e μ) (e ν) =
      plaq V (siteE e n x) μ ν := by
    intro x μ ν
    simp only [plaq, linkE_apply, siteE_shift]
  unfold action
  rw [← Equiv.sum_comp (siteE e n)]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [← Equiv.sum_comp e]
  refine Finset.sum_congr rfl fun μ _ => ?_
  rw [← Equiv.sum_comp e]
  refine Finset.sum_congr rfl fun ν _ => ?_
  simp only [h1, e.apply_eq_iff_eq]

/-- The partition function does not depend on the names of the axes. -/
theorem Zgen_relabel [MeasurableSpace G] [IsTopologicalGroup G] [CompactSpace G]
    [SecondCountableTopology G] [BorelSpace G]
    (w : ClassWeight G) (ν : Measure G) [IsProbabilityMeasure ν] :
    Zgen w ν (fun i => n (e i)) = Zgen w ν n := by
  have hexp : Continuous fun U : Config G n => Real.exp (action w U) :=
    Real.continuous_exp.comp (action_cont w)
  unfold Zgen
  rw [integral_mp (pullback_mp ν (linkE e n)) hexp.aestronglyMeasurable]
  simp only [action_relabel]

end Relabel

end

end QV.YangMills.Transfer

#print axioms QV.YangMills.Transfer.option_rect
#print axioms QV.YangMills.Transfer.Zgen_relabel
