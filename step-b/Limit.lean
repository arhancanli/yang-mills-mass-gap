import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Order.Filter.Curry
import Mathlib.Topology.Order.OrderClosed
import Mathlib.Tactic

/-!
# Exponential decay passes to the iterated limit

`W` is a complex vector space of functions of fields at distinct points of space and time.  The
structure `TimeOrdered` lists the operations that are used: the subspace of functions at positive
times, time translation, and the product `F^θ H` of a reflected function and a function.

`decay_of_torus_bounds`: suppose that states `ω j N` converge to `S`, first `N → ∞`, then `j → ∞`,
and that each of them satisfies the output of Lemmas A and B (`TorusBound`) with errors `κ j → 0`
and with the same rate `m`.  Then `S` satisfies `Decay S m`.
-/

namespace QV.Continuum

open Filter Topology
open scoped ComplexConjugate

/-- Functions of fields at distinct points, with the operations that the argument uses.
In the construction `W` consists of the finite combinations of field monomials smeared with test
functions that are supported in configurations of distinct points, and of constants. -/
structure TimeOrdered (W : Type*) [AddCommGroup W] [Module ℂ W] where
  /-- functions at positive times (and constants): the "positive combinations" -/
  pos : Submodule ℂ W
  /-- the constant function `1` -/
  one : W
  /-- translation in time by `t` -/
  τ : ℝ → W →ₗ[ℂ] W
  /-- `prod F H` is `F^θ H`: the conjugate of the time reflection of `F`, times `H`.  Its values
  are used only for `F` and `H` in `pos`; then the two factors live at different times. -/
  prod : W →ₗ⋆[ℂ] W →ₗ[ℂ] W
  one_mem : one ∈ pos
  τ_zero : ∀ A, τ 0 A = A
  τ_add : ∀ s t A, τ (s + t) A = τ s (τ t A)
  τ_one : ∀ t, τ t one = one
  τ_mem : ∀ {t : ℝ} {F : W}, 0 ≤ t → F ∈ pos → τ t F ∈ pos
  one_prod : ∀ H ∈ pos, prod one H = H
  /-- moving `F` up by `t` before the reflection is the same as moving `F^θ` down by `t` -/
  prod_τ : ∀ {t : ℝ} {F H : W}, 0 ≤ t → F ∈ pos → H ∈ pos →
    prod (τ t F) H = τ (-t) (prod F (τ t H))
  /-- `F` lives at bounded times: moved up far enough, `F^θ H` is a function at positive times -/
  dur : ∀ F ∈ pos, ∃ d₀ : ℝ, ∀ d, d₀ ≤ d → ∀ H ∈ pos, τ d (prod F H) ∈ pos

namespace TimeOrdered

variable {W : Type*} [AddCommGroup W] [Module ℂ W] (T : TimeOrdered W)

/-- A Euclidean invariant (here: invariant in time) reflection positive state with continuous
correlations. -/
structure OSState (S : W →ₗ[ℂ] ℂ) : Prop where
  one : S T.one = 1
  /-- `(F, H) = S (F^θ H)` is hermitian -/
  herm : ∀ F ∈ T.pos, ∀ H ∈ T.pos, S (T.prod F H) = conj (S (T.prod H F))
  /-- reflection positivity -/
  nonneg : ∀ F ∈ T.pos, 0 ≤ (S (T.prod F F)).re
  /-- invariance under translation in time -/
  transl : ∀ t A, S (T.τ t A) = S A
  /-- continuity of the correlations in the time separation -/
  cont : ∀ F ∈ T.pos, ∀ H ∈ T.pos,
    ContinuousOn (fun t : ℝ => S (T.prod F (T.τ t H))) (Set.Ici 0)

/-- `S (F^θ F) - |S F|²`, the squared distance of the vector of `F` from the vacuum line. -/
noncomputable def var (S : W →ₗ[ℂ] ℂ) (F : W) : ℝ := (S (T.prod F F)).re - ‖S F‖ ^ 2

/-- Exponential decay in time with rate `m` and with the best constants, inequality (5.2):
`|S (F^θ τ_t H) - conj (S F) S H| ≤ exp (-m t) √(var F) √(var H)`. -/
def Decay (S : W →ₗ[ℂ] ℂ) (m : ℝ) : Prop :=
  ∀ F ∈ T.pos, ∀ H ∈ T.pos, ∀ t : ℝ, 0 ≤ t →
    ‖S (T.prod F (T.τ t H)) - conj (S F) * S H‖ ≤
      Real.exp (-(m * t)) * (√(T.var S F) * √(T.var S H))

/-- The conclusion of Lemma A for one function `G`: the number `g` (its vacuum value) is within
`√(κ ω(G^θ G))` of `ω G`. -/
def Near (ω : W → ℂ) (κ : ℝ) (G : W) (g : ℂ) : Prop :=
  ‖ω G - g‖ ^ 2 ≤ κ * (ω (T.prod G G)).re

/-- The conclusion of Lemmas A and B on one box, for the five functions that enter:
`F`, `H`, and `P`, `A`, `B`, which are `F^θ τ_t H`, `F^θ F`, `H^θ H` moved to positive times.
There are vacuum values `f, h, p, a, b`, each close to the value in the state of the box, and the
vacuum values satisfy the decay inequality with factor `ε`. -/
def TorusBound (ω : W → ℂ) (κ ε : ℝ) (F H P A B : W) : Prop :=
  ∃ f h p a b : ℂ, (T.Near ω κ F f ∧ T.Near ω κ H h ∧ T.Near ω κ P p ∧ T.Near ω κ A a ∧
    T.Near ω κ B b) ∧
    ‖p - conj f * h‖ ≤ ε * (√(a.re - ‖f‖ ^ 2) * √(b.re - ‖h‖ ^ 2))

/-- If the errors tend to zero, vacuum values and values in the boxes have the same limit. -/
lemma near_tendsto {α : Type*} {l : Filter α} {w v c : α → ℂ} {k : α → ℝ} {z z' : ℂ}
    (hw : Tendsto w l (𝓝 z)) (hc : Tendsto c l (𝓝 z')) (hk : Tendsto k l (𝓝 0))
    (h : ∀ᶠ x in l, ‖w x - v x‖ ^ 2 ≤ k x * (c x).re) : Tendsto v l (𝓝 z) := by
  have h1 : Tendsto (fun x => k x * (c x).re) l (𝓝 0) := by
    simpa using hk.mul ((Complex.continuous_re.tendsto _).comp hc)
  have h2 : Tendsto (fun x => ‖w x - v x‖ ^ 2) l (𝓝 0) :=
    squeeze_zero' (Eventually.of_forall fun _ => sq_nonneg _) h h1
  have h3 : Tendsto (fun x => ‖w x - v x‖) l (𝓝 0) := by
    simpa [Real.sqrt_sq (norm_nonneg _)] using h2.sqrt
  have h4 := tendsto_zero_iff_norm_tendsto_zero.mpr h3
  simpa using hw.sub h4

/-- **The limit theorem.**
* `c1`, `c2`: the iterated limit, for every function at distinct points, first `N → ∞` at fixed
  `j`, then `j → ∞`;
* `hκ`: the excited weights `κ j`, which do not depend on `N`, tend to zero;
* `good j`: the cutoffs where the test holds, infinitely many for each large `j`;
* `hD`: a dense set of time separations (those that are lattice times for large `N`);
* `bound`: Lemmas A and B on each good box, with rate `m` in physical units. -/
theorem decay_of_torus_bounds {S : W →ₗ[ℂ] ℂ} (hS : T.OSState S)
    {ω : ℕ → ℕ → W → ℂ} {SR : ℕ → W → ℂ}
    (c1 : ∀ A, ∀ᶠ j in atTop, Tendsto (fun N => ω j N A) atTop (𝓝 (SR j A)))
    (c2 : ∀ A, Tendsto (fun j => SR j A) atTop (𝓝 (S A)))
    {κ : ℕ → ℝ} (hκ : Tendsto κ atTop (𝓝 0))
    {good : ℕ → Set ℕ} (hgood : ∀ᶠ j in atTop, ∃ᶠ N in atTop, N ∈ good j)
    {D : Set ℝ} (hD : ∀ t : ℝ, 0 ≤ t → t ∈ closure (D ∩ Set.Ici 0)) {m : ℝ}
    (bound : ∀ F ∈ T.pos, ∀ H ∈ T.pos, ∀ t ∈ D, 0 ≤ t → ∃ d : ℝ,
      ∀ᶠ j in atTop, ∀ᶠ N in atTop, N ∈ good j →
        T.TorusBound (ω j N) (κ j) (Real.exp (-(m * t))) F H
          (T.τ d (T.prod F (T.τ t H))) (T.τ d (T.prod F F)) (T.τ d (T.prod H H))) :
    T.Decay S m := by
  intro F hF H hH
  have key : ∀ t ∈ D ∩ Set.Ici (0 : ℝ), ‖S (T.prod F (T.τ t H)) - conj (S F) * S H‖ ≤
      Real.exp (-(m * t)) * (√(T.var S F) * √(T.var S H)) := by
    rintro t ⟨htD, ht0⟩
    obtain ⟨d, hd⟩ := bound F hF H hH t htD ht0
    -- the filter of the iterated limit along good cutoffs
    let l : Filter (ℕ × ℕ) := (atTop.curry atTop) ⊓ 𝓟 {x | x.2 ∈ good x.1}
    haveI hl : l.NeBot := by
      refine Filter.inf_principal_neBot_iff.mpr fun U hU => ?_
      have h1 : ∀ᶠ j in atTop, ∀ᶠ N in atTop, (j, N) ∈ U := eventually_curry_iff.mp hU
      obtain ⟨j, hj, hg⟩ := (h1.and hgood).exists
      obtain ⟨N, hN, hU'⟩ := (hg.and_eventually hj).exists
      exact ⟨(j, N), hU', hN⟩
    have lim : ∀ A, Tendsto (fun x : ℕ × ℕ => ω x.1 x.2 A) l (𝓝 (S A)) := by
      intro A
      refine Tendsto.mono_left ?_ inf_le_left
      refine tendsto_nhds.mpr fun U hU hA => ?_
      refine eventually_curry_iff.mpr ?_
      filter_upwards [c1 A, (c2 A).eventually (hU.mem_nhds hA)] with j h1 h2
      exact h1.eventually (hU.mem_nhds h2)
    have limκ : Tendsto (fun x : ℕ × ℕ => κ x.1) l (𝓝 0) := by
      refine Tendsto.mono_left ?_ inf_le_left
      refine tendsto_nhds.mpr fun U hU h0 => ?_
      refine eventually_curry_iff.mpr ?_
      filter_upwards [hκ.eventually (hU.mem_nhds h0)] with j h1
      exact Eventually.of_forall fun _ => h1
    have hb : ∀ᶠ x in l, T.TorusBound (ω x.1 x.2) (κ x.1) (Real.exp (-(m * t))) F H
        (T.τ d (T.prod F (T.τ t H))) (T.τ d (T.prod F F)) (T.τ d (T.prod H H)) := by
      refine eventually_inf_principal.mpr ?_
      exact eventually_curry_iff.mpr hd
    -- choose the vacuum values
    have ch : ∀ x : ℕ × ℕ, ∃ f h p a b : ℂ,
        T.TorusBound (ω x.1 x.2) (κ x.1) (Real.exp (-(m * t))) F H
          (T.τ d (T.prod F (T.τ t H))) (T.τ d (T.prod F F)) (T.τ d (T.prod H H)) →
        (T.Near (ω x.1 x.2) (κ x.1) F f ∧ T.Near (ω x.1 x.2) (κ x.1) H h ∧
          T.Near (ω x.1 x.2) (κ x.1) (T.τ d (T.prod F (T.τ t H))) p ∧
          T.Near (ω x.1 x.2) (κ x.1) (T.τ d (T.prod F F)) a ∧
          T.Near (ω x.1 x.2) (κ x.1) (T.τ d (T.prod H H)) b) ∧
          ‖p - conj f * h‖ ≤
            Real.exp (-(m * t)) * (√(a.re - ‖f‖ ^ 2) * √(b.re - ‖h‖ ^ 2)) := by
      intro x
      by_cases hx : T.TorusBound (ω x.1 x.2) (κ x.1) (Real.exp (-(m * t))) F H
          (T.τ d (T.prod F (T.τ t H))) (T.τ d (T.prod F F)) (T.τ d (T.prod H H))
      · obtain ⟨f, h, p, a, b, hv⟩ := hx
        exact ⟨f, h, p, a, b, fun _ => hv⟩
      · exact ⟨0, 0, 0, 0, 0, fun h => absurd h hx⟩
    choose f h p a b hv using ch
    have hv' := hb.mono fun x hx => hv x hx
    have lf : Tendsto f l (𝓝 (S F)) := near_tendsto (lim F) (lim _) limκ (hv'.mono fun _ h => h.1.1)
    have lh : Tendsto h l (𝓝 (S H)) :=
      near_tendsto (lim H) (lim _) limκ (hv'.mono fun _ h => h.1.2.1)
    have lp := near_tendsto (lim _) (lim _) limκ (hv'.mono fun _ h => h.1.2.2.1)
    have la := near_tendsto (lim _) (lim _) limκ (hv'.mono fun _ h => h.1.2.2.2.1)
    have lb := near_tendsto (lim _) (lim _) limκ (hv'.mono fun _ h => h.1.2.2.2.2)
    have L1 := (lp.sub (((Complex.continuous_conj.tendsto _).comp lf).mul lh)).norm
    have L2 := ((((Complex.continuous_re.tendsto _).comp la).sub (lf.norm.pow 2)).sqrt.mul
      (((Complex.continuous_re.tendsto _).comp lb).sub (lh.norm.pow 2)).sqrt).const_mul
      (Real.exp (-(m * t)))
    have hfin := le_of_tendsto_of_tendsto L1 L2 (hv'.mono fun _ h => h.2)
    simpa only [hS.transl, var] using hfin
  intro t ht
  refine ContinuousWithinAt.closure_le (hD t ht) ?_ ?_ key
  · exact (((hS.cont F hF H hH t ht).mono Set.inter_subset_right).sub
      continuousWithinAt_const).norm
  · exact Continuous.continuousWithinAt (by fun_prop)

end TimeOrdered

end QV.Continuum

#print axioms QV.Continuum.TimeOrdered.decay_of_torus_bounds
