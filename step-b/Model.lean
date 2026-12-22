import Hilbert

/-!
# Checks: a model, and why two hypotheses cannot be dropped or improved

* `model_decay`: a system with states `ω j` different from their limit `S` and with errors
  `κ j > 0` satisfies every hypothesis of `decay_of_torus_bounds`.  Its Hilbert space is not only
  the vacuum line (`model_excited`).
* `model_sharp`: in this model the conclusion with rate `2m` is false.
* `two_phases`: a mixture of two phases satisfies every hypothesis except `κ j → 0` (here
  `κ j = 1`), for every rate `m`, and the conclusion is false for `m > 0`.  So the vanishing of
  the excited weight is the hypothesis that excludes several vacua.
-/

namespace QV.Continuum

open Filter Topology
open scoped ComplexConjugate

noncomputable section

namespace Model

/-! ## One excited level -/

/-- Pairs `(c, u)`: `c` is the vacuum component, `u` the component along one excited level of
energy `m`, which translation by `t` multiplies by `exp (-m t)`. -/
def one (m : ℝ) : TimeOrdered (ℂ × ℂ) where
  pos := ⊤
  one := (1, 0)
  τ t :=
    { toFun := fun A => (A.1, ((Real.exp (-(m * t)) : ℝ) : ℂ) * A.2)
      map_add' := fun A B => by ext <;> simp [mul_add]
      map_smul' := fun c A => by ext <;> simp [mul_left_comm] }
  prod := LinearMap.mk₂'ₛₗ (starRingEnd ℂ) (RingHom.id ℂ)
    (fun F H => (conj F.1 * H.1 + conj F.2 * H.2, conj F.1 * H.2))
    (fun F G H => by ext <;> simp <;> ring) (fun c F H => by ext <;> simp <;> ring)
    (fun F G H => by ext <;> simp <;> ring) (fun c F H => by ext <;> simp <;> ring)
  one_mem := trivial
  τ_zero A := by ext <;> simp
  τ_add s t A := by
    ext
    · rfl
    · change ((Real.exp (-(m * (s + t))) : ℝ) : ℂ) * A.2
        = ((Real.exp (-(m * s)) : ℝ) : ℂ) * (((Real.exp (-(m * t)) : ℝ) : ℂ) * A.2)
      rw [← mul_assoc, ← Complex.ofReal_mul, ← Real.exp_add]; congr 3; ring
  τ_one t := by ext <;> simp
  τ_mem _ _ := trivial
  one_prod H _ := by ext <;> simp
  prod_τ := by
    intro t F H _ _ _
    ext
    · simp only [LinearMap.mk₂'ₛₗ_apply, LinearMap.coe_mk, AddHom.coe_mk, map_mul,
        Complex.conj_ofReal]
      ring
    · change conj F.1 * H.2 = ((Real.exp (-(m * -t)) : ℝ) : ℂ) *
        (conj F.1 * (((Real.exp (-(m * t)) : ℝ) : ℂ) * H.2))
      have h : ((Real.exp (-(m * -t)) : ℝ) : ℂ) * ((Real.exp (-(m * t)) : ℝ) : ℂ) = 1 := by
        rw [← Complex.ofReal_mul, ← Real.exp_add]; simp
      linear_combination (-(conj F.1 * H.2)) * h
  dur _ _ := ⟨0, fun _ _ _ _ => trivial⟩

lemma one_prod_apply (m : ℝ) (F H : ℂ × ℂ) :
    (one m).prod F H = (conj F.1 * H.1 + conj F.2 * H.2, conj F.1 * H.2) := rfl

lemma one_τ_apply (m t : ℝ) (A : ℂ × ℂ) :
    (one m).τ t A = (A.1, ((Real.exp (-(m * t)) : ℝ) : ℂ) * A.2) := rfl

/-- The limit state: the vacuum component. -/
def S : ℂ × ℂ →ₗ[ℂ] ℂ := LinearMap.fst ℂ ℂ ℂ

lemma S_apply (A : ℂ × ℂ) : S A = A.1 := rfl

lemma sq_re (z : ℂ) : (conj z * z).re = ‖z‖ ^ 2 := by
  rw [Complex.conj_mul', ← Complex.ofReal_pow, Complex.ofReal_re]

lemma one_state (m : ℝ) : (one m).OSState S where
  one := rfl
  herm F _ H _ := by simp [S_apply, one_prod_apply, mul_comm]
  nonneg F _ := by
    rw [S_apply, one_prod_apply, Complex.add_re, sq_re, sq_re]; positivity
  transl _ _ := rfl
  cont F _ H _ := by
    refine Continuous.continuousOn ?_
    simp only [S_apply, one_prod_apply, one_τ_apply]
    fun_prop

lemma one_var (m : ℝ) (F : ℂ × ℂ) : (one m).var S F = ‖F.2‖ ^ 2 := by
  rw [TimeOrdered.var, S_apply, S_apply, one_prod_apply, Complex.add_re, sq_re, sq_re]; ring

/-- The approximating states: a small admixture `1/(j+1)` of the excited component. -/
def ω (j : ℕ) (A : ℂ × ℂ) : ℂ := A.1 + ((1 / ((j : ℝ) + 1) : ℝ) : ℂ) * A.2

lemma ω_near (m : ℝ) (j : ℕ) (G : ℂ × ℂ) :
    (one m).Near (ω j) (2 * (1 / ((j : ℝ) + 1)) ^ 2) G (S G) := by
  set η : ℝ := 1 / ((j : ℝ) + 1) with hη
  have h0 : 0 < η := by positivity
  have h1 : η ≤ 1 := by
    rw [hη, div_le_one (by positivity)]
    have : (0 : ℝ) ≤ j := Nat.cast_nonneg j
    linarith
  have e1 : ω j G - S G = (η : ℂ) * G.2 := by rw [ω, S_apply]; ring
  have e2 : (ω j ((one m).prod G G)).re = ‖G.1‖ ^ 2 + ‖G.2‖ ^ 2 + η * (conj G.1 * G.2).re := by
    rw [ω, one_prod_apply, Complex.add_re, Complex.add_re, sq_re, sq_re, Complex.re_ofReal_mul]
  have e3 : -(‖G.1‖ * ‖G.2‖) ≤ (conj G.1 * G.2).re := by
    have := (abs_le.mp (Complex.abs_re_le_norm (conj G.1 * G.2))).1
    rwa [norm_mul, Complex.norm_conj] at this
  rw [TimeOrdered.Near, e1, e2, norm_mul, Complex.norm_real, Real.norm_of_nonneg h0.le, mul_pow]
  have e4 : 0 ≤ ‖G.1‖ * ‖G.2‖ := by positivity
  have e5 : ‖G.2‖ ^ 2 ≤ 2 * (‖G.1‖ ^ 2 + ‖G.2‖ ^ 2 + η * (conj G.1 * G.2).re) := by
    have : -(‖G.1‖ * ‖G.2‖) ≤ η * (conj G.1 * G.2).re := by
      nlinarith [mul_le_mul_of_nonneg_left e3 h0.le]
    nlinarith [sq_nonneg (‖G.1‖ - ‖G.2‖), sq_nonneg ‖G.1‖, sq_nonneg ‖G.2‖]
  calc η ^ 2 * ‖G.2‖ ^ 2 ≤ η ^ 2 * (2 * _) := mul_le_mul_of_nonneg_left e5 (sq_nonneg _)
    _ = _ := by ring

/-- **The hypotheses of `decay_of_torus_bounds` can hold**, with states that differ from the limit
and errors that are not zero. -/
theorem model_decay (m : ℝ) : (one m).Decay S m := by
  have hκ : Tendsto (fun j : ℕ => 2 * (1 / ((j : ℝ) + 1)) ^ 2) atTop (𝓝 0) := by
    have h := ((tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).pow 2).const_mul (2 : ℝ)
    simpa using h
  refine (one m).decay_of_torus_bounds (one_state m) (ω := fun j _ => ω j) (SR := ω)
    (fun A => Eventually.of_forall fun j => tendsto_const_nhds) (fun A => ?_) hκ
    (good := fun _ => Set.univ)
    (Eventually.of_forall fun j => (Eventually.of_forall fun N => trivial).frequently)
    (D := Set.univ) (fun t ht => subset_closure ⟨trivial, ht⟩) ?_
  · have h1 : Tendsto (fun j : ℕ => ((1 / ((j : ℝ) + 1) : ℝ) : ℂ)) atTop (𝓝 ((0 : ℝ) : ℂ)) :=
      (Complex.continuous_ofReal.tendsto 0).comp (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ))
    have h2 := (tendsto_const_nhds (x := A.1)).add (h1.mul_const A.2)
    have h3 : A.1 + ((0 : ℝ) : ℂ) * A.2 = S A := by simp [S_apply]
    rw [h3] at h2
    exact h2
  · intro F _ H _ t _ _
    refine ⟨0, Eventually.of_forall fun j => Eventually.of_forall fun N _ => ?_⟩
    unfold TimeOrdered.TorusBound
    refine ⟨S F, S H, _, _, _, ⟨ω_near m j F, ω_near m j H, ω_near m j _, ω_near m j _,
      ω_near m j _⟩, le_of_eq ?_⟩
    have e1 := one_var m F
    have e2 := one_var m H
    rw [TimeOrdered.var] at e1 e2
    rw [(one_state m).transl, (one_state m).transl, (one_state m).transl, e1, e2,
      Real.sqrt_sq (norm_nonneg _), Real.sqrt_sq (norm_nonneg _)]
    have e3 : S ((one m).prod F ((one m).τ t H)) - conj (S F) * S H
        = ((Real.exp (-(m * t)) : ℝ) : ℂ) * (conj F.2 * H.2) := by
      rw [S_apply, S_apply, S_apply, one_prod_apply, one_τ_apply]; ring
    rw [e3, norm_mul, norm_mul, Complex.norm_conj, Complex.norm_real,
      Real.norm_of_nonneg (Real.exp_pos _).le]

/-- **The rate is the best one**: with rate `2m` the conclusion is false in this model. -/
theorem model_sharp {m : ℝ} (hm : 0 < m) : ¬ (one m).Decay S (2 * m) := by
  intro h
  have h1 := h (0, 1) trivial (0, 1) trivial 1 zero_le_one
  simp only [one_var, S_apply, one_prod_apply, one_τ_apply] at h1
  simp only [map_zero, zero_mul, zero_add, map_one, one_mul, mul_one, sub_zero, norm_one, one_pow,
    Real.sqrt_one, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le] at h1
  have h2 := Real.exp_le_exp.mp h1
  linarith

/-- In the Hilbert space of the model there is a nonzero vector orthogonal to the vacuum. -/
theorem model_excited {m : ℝ} (hm : 0 ≤ m) :
    ∃ v : TimeOrdered.Hil ((model_decay m).contr (one_state m) hm),
      v ≠ 0 ∧ inner ℂ (TimeOrdered.Ω _) v = 0 := by
  refine ⟨TimeOrdered.vec _ ⟨(0, 1), trivial⟩, ?_, ?_⟩
  · intro h0
    have h1 := TimeOrdered.norm_vec_sq ((model_decay m).contr (one_state m) hm) ⟨(0, 1), trivial⟩
    rw [h0, norm_zero, S_apply, one_prod_apply] at h1
    simp at h1
  · rw [TimeOrdered.inner_Ω_vec]; rfl

/-! ## Two phases -/

/-- Functions on two points, the two phases; nothing depends on time. -/
def two : TimeOrdered (ℂ × ℂ) where
  pos := ⊤
  one := (1, 1)
  τ _ := LinearMap.id
  prod := LinearMap.mk₂'ₛₗ (starRingEnd ℂ) (RingHom.id ℂ)
    (fun F H => (conj F.1 * H.1, conj F.2 * H.2))
    (fun F G H => by ext <;> simp <;> ring) (fun c F H => by ext <;> simp <;> ring)
    (fun F G H => by ext <;> simp <;> ring) (fun c F H => by ext <;> simp <;> ring)
  one_mem := trivial
  τ_zero _ := rfl
  τ_add _ _ _ := rfl
  τ_one _ := rfl
  τ_mem _ _ := trivial
  one_prod H _ := by ext <;> simp
  prod_τ _ _ _ := rfl
  dur _ _ := ⟨0, fun _ _ _ _ => trivial⟩

lemma two_prod_apply (F H : ℂ × ℂ) : two.prod F H = (conj F.1 * H.1, conj F.2 * H.2) := rfl

/-- The average of the two phases. -/
def S₂ : ℂ × ℂ →ₗ[ℂ] ℂ := (1 / 2 : ℂ) • (LinearMap.fst ℂ ℂ ℂ + LinearMap.snd ℂ ℂ ℂ)

lemma S₂_apply (A : ℂ × ℂ) : S₂ A = (1 / 2 : ℂ) * (A.1 + A.2) := rfl

lemma S₂_re (F : ℂ × ℂ) : (S₂ (two.prod F F)).re = (‖F.1‖ ^ 2 + ‖F.2‖ ^ 2) / 2 := by
  have h : S₂ (two.prod F F) = (((‖F.1‖ ^ 2 + ‖F.2‖ ^ 2) / 2 : ℝ) : ℂ) := by
    rw [S₂_apply, two_prod_apply, Complex.conj_mul', Complex.conj_mul']; push_cast; ring
  rw [h, Complex.ofReal_re]

lemma two_state : two.OSState S₂ where
  one := by rw [S₂_apply]; change (1 / 2 : ℂ) * (1 + 1) = 1; norm_num
  herm F _ H _ := by
    have h2 : conj (1 / 2 : ℂ) = 1 / 2 := by
      rw [show (1 / 2 : ℂ) = ((1 / 2 : ℝ) : ℂ) by norm_num, Complex.conj_ofReal]
    rw [S₂_apply, S₂_apply, two_prod_apply, two_prod_apply]
    simp only [map_mul, map_add, Complex.conj_conj, h2]
    ring
  nonneg F _ := by rw [S₂_re]; positivity
  transl _ _ := rfl
  cont F _ H _ := by
    change ContinuousOn (fun _ : ℝ => S₂ (two.prod F H)) _
    exact continuousOn_const

/-- **Without `κ j → 0` the conclusion is false.**  For the constant sequence of states `S₂` and
`κ j = 1` every other hypothesis of `decay_of_torus_bounds` holds, for every rate `m`: the vacuum
values are the values in the first phase.  But `S₂` does not decay. -/
theorem two_phases {m : ℝ} (hm : 0 < m) :
    two.OSState S₂ ∧
    (∀ F ∈ two.pos, ∀ H ∈ two.pos, ∀ t ∈ (Set.univ : Set ℝ), 0 ≤ t → ∃ d : ℝ,
      two.TorusBound S₂ 1 (Real.exp (-(m * t))) F H
        (two.τ d (two.prod F (two.τ t H))) (two.τ d (two.prod F F)) (two.τ d (two.prod H H))) ∧
    ¬ two.Decay S₂ m := by
  have near : ∀ G : ℂ × ℂ, two.Near S₂ 1 G G.1 := by
    intro G
    rw [TimeOrdered.Near, S₂_re, one_mul]
    have e : S₂ G - G.1 = (1 / 2 : ℂ) * (G.2 - G.1) := by rw [S₂_apply]; ring
    have h1 : ‖G.2 - G.1‖ ≤ ‖G.2‖ + ‖G.1‖ := norm_sub_le _ _
    have h2 : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by norm_num
    rw [e, norm_mul, h2, mul_pow]
    nlinarith [sq_nonneg (‖G.1‖ - ‖G.2‖), norm_nonneg (G.2 - G.1), norm_nonneg G.1,
      norm_nonneg G.2]
  refine ⟨two_state, ?_, ?_⟩
  · intro F _ H _ t _ _
    refine ⟨0, ?_⟩
    unfold TimeOrdered.TorusBound
    refine ⟨F.1, H.1, _, _, _, ⟨near F, near H, near _, near _, near _⟩, ?_⟩
    change ‖conj F.1 * H.1 - conj F.1 * H.1‖ ≤ _
    rw [sub_self, norm_zero]; positivity
  · intro h
    have h1 := h (1, -1) trivial (1, -1) trivial (1 / m) (by positivity)
    have e1 : S₂ ((1, -1) : ℂ × ℂ) = 0 := by rw [S₂_apply]; simp
    have e2 : S₂ (two.prod (1, -1) (two.τ (1 / m) (1, -1))) = 1 := by
      change S₂ (two.prod (1, -1) (1, -1)) = 1
      rw [S₂_apply, two_prod_apply]; norm_num
    have e3 : two.var S₂ (1, -1) = 1 := by rw [TimeOrdered.var, S₂_re, e1]; norm_num
    rw [e1, e2, e3] at h1
    have h3 : m * (1 / m) = 1 := by field_simp
    have h2 : Real.exp (-1 : ℝ) < 1 := Real.exp_lt_one_iff.mpr (by norm_num)
    rw [h3, map_zero, zero_mul, sub_zero, norm_one, Real.sqrt_one, mul_one, mul_one] at h1
    linarith

end Model

end

end QV.Continuum

#print axioms QV.Continuum.Model.model_decay
#print axioms QV.Continuum.Model.model_sharp
#print axioms QV.Continuum.Model.model_excited
#print axioms QV.Continuum.Model.two_phases
