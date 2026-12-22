import ContinuumGap.Limit

/-!
# Planted false variants: this file must NOT compile

`control` repeats the limit theorem and must pass.  Each of the two planted theorems changes one
thing.  Both changed statements are false: `Model.two_phases` and `Model.model_sharp` in
`Model.lean` are counterexamples (for the second one put `κ 0 = 1`; `bound` speaks only about large
`j`).  `check.sh` requires an error in each planted theorem and none
before them.
-/

namespace QV.Continuum.TimeOrdered

open Filter Topology

variable {W : Type*} [AddCommGroup W] [Module ℂ W] (T : TimeOrdered W) {S : W →ₗ[ℂ] ℂ}
  {ω : ℕ → ℕ → W → ℂ} {SR : ℕ → W → ℂ} {κ : ℕ → ℝ} {good : ℕ → Set ℕ} {D : Set ℝ} {m : ℝ}

/-- Unchanged statement: must pass. -/
theorem control (hS : T.OSState S)
    (c1 : ∀ A, ∀ᶠ j in atTop, Tendsto (fun N => ω j N A) atTop (𝓝 (SR j A)))
    (c2 : ∀ A, Tendsto (fun j => SR j A) atTop (𝓝 (S A)))
    (h0 : ∀ j, 0 ≤ κ j) (hκ : ∀ j : ℕ, κ j ≤ 1 / ((j : ℝ) + 1))
    (hgood : ∀ᶠ j in atTop, ∃ᶠ N in atTop, N ∈ good j)
    (hD : ∀ t : ℝ, 0 ≤ t → t ∈ closure (D ∩ Set.Ici 0))
    (bound : ∀ F ∈ T.pos, ∀ H ∈ T.pos, ∀ t ∈ D, 0 ≤ t → ∃ d : ℝ,
      ∀ᶠ j in atTop, ∀ᶠ N in atTop, N ∈ good j →
        T.TorusBound (ω j N) (κ j) (Real.exp (-(m * t))) F H
          (T.τ d (T.prod F (T.τ t H))) (T.τ d (T.prod F F)) (T.τ d (T.prod H H))) :
    T.Decay S m :=
  T.decay_of_torus_bounds hS c1 c2 (squeeze_zero h0 hκ tendsto_one_div_add_atTop_nhds_zero_nat)
    hgood hD bound

/-- FALSE: the excited weights are only bounded, they do not tend to zero. -/
theorem planted_kappa (hS : T.OSState S)
    (c1 : ∀ A, ∀ᶠ j in atTop, Tendsto (fun N => ω j N A) atTop (𝓝 (SR j A)))
    (c2 : ∀ A, Tendsto (fun j => SR j A) atTop (𝓝 (S A)))
    (h0 : ∀ j, 0 ≤ κ j) (hκ : ∀ j : ℕ, κ j ≤ 1)
    (hgood : ∀ᶠ j in atTop, ∃ᶠ N in atTop, N ∈ good j)
    (hD : ∀ t : ℝ, 0 ≤ t → t ∈ closure (D ∩ Set.Ici 0))
    (bound : ∀ F ∈ T.pos, ∀ H ∈ T.pos, ∀ t ∈ D, 0 ≤ t → ∃ d : ℝ,
      ∀ᶠ j in atTop, ∀ᶠ N in atTop, N ∈ good j →
        T.TorusBound (ω j N) (κ j) (Real.exp (-(m * t))) F H
          (T.τ d (T.prod F (T.τ t H))) (T.τ d (T.prod F F)) (T.τ d (T.prod H H))) :
    T.Decay S m :=
  T.decay_of_torus_bounds hS c1 c2 (squeeze_zero h0 hκ tendsto_const_nhds)
    hgood hD bound

/-- FALSE: the rate `2m` in place of `m`. -/
theorem planted_rate (hS : T.OSState S)
    (c1 : ∀ A, ∀ᶠ j in atTop, Tendsto (fun N => ω j N A) atTop (𝓝 (SR j A)))
    (c2 : ∀ A, Tendsto (fun j => SR j A) atTop (𝓝 (S A)))
    (h0 : ∀ j, 0 ≤ κ j) (hκ : ∀ j : ℕ, κ j ≤ 1 / ((j : ℝ) + 1))
    (hgood : ∀ᶠ j in atTop, ∃ᶠ N in atTop, N ∈ good j)
    (hD : ∀ t : ℝ, 0 ≤ t → t ∈ closure (D ∩ Set.Ici 0))
    (bound : ∀ F ∈ T.pos, ∀ H ∈ T.pos, ∀ t ∈ D, 0 ≤ t → ∃ d : ℝ,
      ∀ᶠ j in atTop, ∀ᶠ N in atTop, N ∈ good j →
        T.TorusBound (ω j N) (κ j) (Real.exp (-(m * t))) F H
          (T.τ d (T.prod F (T.τ t H))) (T.τ d (T.prod F F)) (T.τ d (T.prod H H))) :
    T.Decay S (2 * m) :=
  T.decay_of_torus_bounds hS c1 c2 (squeeze_zero h0 hκ tendsto_one_div_add_atTop_nhds_zero_nat)
    hgood hD bound

end QV.Continuum.TimeOrdered
