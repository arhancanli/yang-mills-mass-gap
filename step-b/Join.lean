import Box
import Hilbert

/-!
# From the one-box test to a mass gap of the continuum theory

* `Construction`: the facts C0, C1, C2 about the construction of continuum Yang-Mills theory that
  the argument uses, as fields of a structure, with the page of the source.  **They are
  assumed.**  Source: OpenAI, "Continuum Yang-Mills theory", 15 November 2026, cited as [p.N].
* `SlabFormula` (`Box.lean`): the slab formula of the Wilson theory on finite boxes.  Assumed.
* `osState`: the continuum state is reflection positive, hermitian and invariant.  Proved.
* `decay_of_test`: the test on one box of fixed physical size `R₀`, at the couplings of the later
  periods, gives exponential decay with rate `0.0109 / R₀`.
* `mass_gap_of_test`: the gap, the unique vacuum, the spectrum of `exp (-t H)` and the lower bound
  for the energy on the reconstructed Hilbert space.

**The test itself is an open hypothesis.**  Nothing here says that it holds.
-/

namespace QV.Continuum

open Filter Topology MeasureTheory QV.LatticeGauge
open scoped ComplexConjugate NNReal InnerProductSpace

noncomputable section

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {K : ℕ} (ρ : G →* Matrix.unitaryGroup (Fin K) ℂ) (dU : Measure G)
  {W : Type*} [AddCommGroup W] [Module ℂ W] (T : TimeOrdered W)

/-- **What is assumed about the construction.**  `W` is the space of finite combinations of field
monomials with labels `v_1, …, v_n`, smeared with smooth test functions of compact support in
configurations of distinct points, and of constants; `T.pos` are those at positive times.  The
lattice theory with cutoff `N` and period `R j` lives on the box with `R j * n N` sites in each
direction. -/
structure Construction where
  /-- C0 [p.14]: `n N = 1 / a_N`, the number of lattice steps in one unit of length; the lattice
  spacings are `a_0 = 1`, `a_m = a_(m-1) / L_m` with integers `L_m`. -/
  n : ℕ → ℕ
  n_pos : ∀ N, 0 < n N
  n_dvd : ∀ N, n N ∣ n (N + 1)
  n_large : Tendsto n atTop atTop
  /-- C0 [p.14; p.22, Theorem 4.2(2)]: the integer periods along which the limit exists -/
  R : ℕ → ℕ
  R_large : Tendsto R atTop atTop
  /-- C0 [p.14, (3.1)]: `β N R` is the bare coupling at cutoff `N` and period `R` -/
  β : ℕ → ℕ → ℝ
  /-- C0 [p.22, (4.1)]: the bare coupling is positive for large `N` -/
  β_nonneg : ∀ᶠ j in atTop, ∀ᶠ N in atTop, 0 ≤ β N (R j)
  /-- [p.16, p.18]: the lattice function of an element of `W`, a finite Riemann sum
  `a_N^(4n) ∑_x φ(x) ∏_i O_N(v_i; x_i)` of products of lattice fields -/
  fn : (N j : ℕ) → W → Links G (cube (R j * n N)) → ℂ
  /-- C2 [p.16, p.18]: lattice fields are continuous functions of the links -/
  fn_cont : ∀ N j A, Continuous (fn N j A)
  /-- the constant function -/
  fn_one : ∀ N j U, fn N j T.one U = 1
  /-- C2 [p.16, p.18]: a lattice field at `x` depends on the links in a fixed finite stencil at
  `x`.  So a function at times in `(0, d)` depends, for large `N`, only on the links in the slab
  between the times `0` and `d`. -/
  fn_slab : ∀ F ∈ T.pos, ∃ d₀ : ℕ, ∀ d, d₀ ≤ d → ∀ᶠ j in atTop, ∀ᶠ N in atTop,
    InSlab (d * n N) (fn N j F)
  /-- C2 [p.247-248, Lemma 22.2]: lattice fields at different points are translates of one
  function of the links.  So translation by the time `i / n m` is, for large `N`, translation by
  `i (n N / n m)` lattice steps. -/
  fn_move : ∀ A, ∀ m i : ℕ, ∀ᶠ j in atTop, ∀ᶠ N in atTop, ∀ U,
    fn N j (T.τ ((i : ℝ) / n m) A) U = fn N j A (moveLinks (i * (n N / n m)) U)
  /-- C2 [p.18; p.247-248, Lemma 22.2; p.260; p.270]: the lattice function of `F^θ` is the
  complex conjugate of the time reflection of the lattice function of `F` -/
  fn_pair : ∀ F ∈ T.pos, ∀ H ∈ T.pos, ∀ m i : ℕ, ∀ᶠ j in atTop, ∀ᶠ N in atTop, ∀ U,
    fn N j (T.prod F (T.τ ((i : ℝ) / n m) H)) U
      = osPair (fn N j F) (i * (n N / n m)) (fn N j H) U
  /-- the correlations at finite period -/
  Sper : ℕ → W → ℂ
  /-- the continuum correlations -/
  S : W →ₗ[ℂ] ℂ
  /-- C1 [p.18, (3.6); p.22, Theorem 4.2(2)]: at each large period of the sequence the limit
  `N → ∞` exists, for each function at distinct points -/
  lim_cutoff : ∀ A, ∀ᶠ j in atTop,
    Tendsto (fun N => expect ρ dU (β N (R j)) (fn N j A)) atTop (𝓝 (Sper j A))
  /-- C1: then the limit along the periods `R j` exists -/
  lim_period : ∀ A, Tendsto (fun j => Sper j A) atTop (𝓝 (S A))
  /-- C1 [p.18-19]: `S` is given by a smooth kernel at distinct points.  Used only through
  continuity in time. -/
  cont_move : ∀ A, Continuous fun t : ℝ => S (T.τ t A)
  /-- C1 [p.18-19], as `cont_move` -/
  cont_pair : ∀ F ∈ T.pos, ∀ H ∈ T.pos,
    ContinuousOn (fun t : ℝ => S (T.prod F (T.τ t H))) (Set.Ici 0)

namespace Construction

variable {ρ dU T} (C : Construction ρ dU T)

/-- The state of the lattice theory with cutoff `N` and period `R j`. -/
def ω (j N : ℕ) (A : W) : ℂ := expect ρ dU (C.β N (C.R j)) (C.fn N j A)

/-- the lattice times -/
def times : Set ℝ := {t | ∃ m i : ℕ, t = (i : ℝ) / C.n m}

lemma dvd {m N : ℕ} (h : m ≤ N) : C.n m ∣ C.n N := by
  induction N, h using Nat.le_induction with
  | base => exact dvd_rfl
  | succ N _ ih => exact ih.trans (C.n_dvd N)

lemma times_dense {t : ℝ} (ht : 0 ≤ t) : t ∈ closure (C.times ∩ Set.Ici 0) := by
  refine Metric.mem_closure_iff.mpr fun ε hε => ?_
  obtain ⟨m, hm⟩ := (C.n_large.eventually_ge_atTop (⌈1 / ε⌉₊ + 1)).exists
  have hn : (0 : ℝ) < C.n m := by exact_mod_cast C.n_pos m
  have h1 : 1 / ε < C.n m := by
    have h2 : ((⌈1 / ε⌉₊ + 1 : ℕ) : ℝ) ≤ C.n m := by exact_mod_cast hm
    push_cast at h2
    linarith [Nat.le_ceil (1 / ε)]
  have h3 : 1 / (C.n m : ℝ) < ε := by
    rw [div_lt_iff₀ hn]; rw [div_lt_iff₀ hε] at h1; linarith
  refine ⟨(⌊t * C.n m⌋₊ : ℝ) / C.n m, ⟨⟨m, _, rfl⟩, by
    change (0 : ℝ) ≤ _; positivity⟩, ?_⟩
  have h4 := Nat.floor_le (mul_nonneg ht hn.le)
  have h5 := Nat.lt_floor_add_one (t * C.n m)
  have h6 : (⌊t * C.n m⌋₊ : ℝ) / C.n m ≤ t := by rwa [div_le_iff₀ hn]
  have h7 : t < (⌊t * C.n m⌋₊ : ℝ) / C.n m + 1 / C.n m := by
    rw [← add_div, lt_div_iff₀ hn]; exact h5
  rw [Real.dist_eq, abs_of_nonneg (by linarith)]
  linarith

/-- The iterated limit as one limit. -/
lemma lim (A : W) :
    Tendsto (fun x : ℕ × ℕ => C.ω x.1 x.2 A) (atTop.curry atTop) (𝓝 (C.S A)) := by
  refine tendsto_nhds.mpr fun U hU hA => ?_
  refine eventually_curry_iff.mpr ?_
  filter_upwards [C.lim_cutoff A, (C.lim_period A).eventually (hU.mem_nhds hA)] with j h1 h2
  exact h1.eventually (hU.mem_nhds h2)

lemma curry_neBot : ((atTop : Filter ℕ).curry (atTop : Filter ℕ)).NeBot := by
  refine ⟨fun h => ?_⟩
  have h1 : ∀ᶠ x in (atTop : Filter ℕ).curry (atTop : Filter ℕ), False := by rw [h]; trivial
  obtain ⟨j, hj⟩ := (eventually_curry_iff.mp h1).exists
  exact hj.exists.choose_spec

variable [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant]

/-- eventually the box is longer than any given physical time and the coupling is admissible -/
lemma box_large (d : ℕ) : ∀ᶠ j in atTop, ∀ᶠ N in atTop,
    0 ≤ C.β N (C.R j) ∧ d * C.n N + 1 ≤ C.R j * C.n N := by
  filter_upwards [C.β_nonneg, C.R_large.eventually_ge_atTop (d + 1)] with j h1 h2
  filter_upwards [h1] with N h3
  refine ⟨h3, ?_⟩
  have := Nat.mul_le_mul_right (C.n N) h2
  have := C.n_pos N
  nlinarith

/-- **The continuum state** is normalised, hermitian, reflection positive and invariant under
translation in time.  Proved from the slab formula and C0 to C2. -/
theorem osState (hρ : Continuous ρ) (hslab : SlabFormula ρ dU) : T.OSState C.S := by
  haveI := curry_neBot
  -- `S (F^θ H)` as a limit of trace states
  have pairs : ∀ F ∈ T.pos, ∀ H ∈ T.pos, ∀ᶠ x in (atTop : Filter ℕ).curry (atTop : Filter ℕ),
      ∃ (ι : Type) (L : Levels ι) (X Y : ι → ι → ℂ) (M w : ℕ),
        C.ω x.1 x.2 (T.prod F H) = L.torus M w (refl L.r X 0 Y) ∧
        C.ω x.1 x.2 (T.prod H F) = L.torus M w (refl L.r Y 0 X) ∧
        C.ω x.1 x.2 (T.prod F F) = L.torus M w (refl L.r X 0 X) := by
    intro F hF H hH
    refine eventually_curry_iff.mpr ?_
    obtain ⟨d₁, h₁⟩ := C.fn_slab F hF
    obtain ⟨d₂, h₂⟩ := C.fn_slab H hH
    set d := max (max d₁ d₂) 1 with hd
    have e0 : ∀ A, T.τ (((0 : ℕ) : ℝ) / C.n 0) A = A := fun A => by simp [T.τ_zero]
    filter_upwards [h₁ d (by omega), h₂ d (by omega), C.box_large (2 * d),
      C.fn_pair F hF H hH 0 0, C.fn_pair H hH F hF 0 0, C.fn_pair F hF F hF 0 0]
      with j a1 a2 a3 a4 a5 a6
    filter_upwards [a1, a2, a3, a4, a5, a6] with N b1 b2 b3 b4 b5 b6
    simp only [e0, zero_mul] at b4 b5 b6
    have hn := C.n_pos N
    have hk : 1 ≤ d * C.n N := Nat.mul_pos (by omega) hn
    have hkM : 2 * (d * C.n N) + 0 + 1 ≤ C.R j * C.n N := by
      have := b3.2; rw [mul_assoc] at this; omega
    obtain ⟨P⟩ := hslab (C.β N (C.R j)) (C.R j * C.n N) b3.1 (by omega)
    have cF := C.fn_cont N j F
    have cH := C.fn_cont N j H
    refine ⟨P.ι, P.levels hρ b3.1, P.Y hρ b3.1 (d * C.n N) (C.fn N j F),
      P.Y hρ b3.1 (d * C.n N) (C.fn N j H), C.R j * C.n N, 2 * (d * C.n N) + 0, ?_, ?_, ?_⟩
    · change expect ρ dU (C.β N (C.R j)) (C.fn N j (T.prod F H)) = _
      rw [funext b4]; exact P.pair_eq hρ b3.1 hk hkM cF cH b1 b2
    · change expect ρ dU (C.β N (C.R j)) (C.fn N j (T.prod H F)) = _
      rw [funext b5]; exact P.pair_eq hρ b3.1 hk hkM cH cF b2 b1
    · change expect ρ dU (C.β N (C.R j)) (C.fn N j (T.prod F F)) = _
      rw [funext b6]; exact P.pair_eq hρ b3.1 hk hkM cF cF b1 b1
  -- translation by lattice times, then by all times
  have tr1 : ∀ A, ∀ t ∈ C.times ∩ Set.Ici 0, C.S (T.τ t A) = C.S A := by
    rintro A t ⟨⟨m, i, rfl⟩, -⟩
    refine tendsto_nhds_unique_of_eventuallyEq (C.lim _) (C.lim A) ?_
    refine eventually_curry_iff.mpr ?_
    filter_upwards [C.fn_move A m i] with j a1
    filter_upwards [a1] with N b1
    change expect ρ dU (C.β N (C.R j)) (C.fn N j (T.τ _ A)) = expect ρ dU _ (C.fn N j A)
    rw [funext b1]
    exact expect_move hρ (C.fn_cont N j A) _
  have tr2 : ∀ A (t : ℝ), 0 ≤ t → C.S (T.τ t A) = C.S A := by
    intro A t ht
    have hcl : IsClosed {t : ℝ | C.S (T.τ t A) = C.S A} := isClosed_eq (C.cont_move A) continuous_const
    exact hcl.closure_subset_iff.mpr (fun s hs => tr1 A s hs) (C.times_dense ht)
  refine ⟨?_, ?_, ?_, ?_, C.cont_pair⟩
  · refine tendsto_nhds_unique (C.lim T.one) (tendsto_const_nhds.congr' ?_)
    refine eventually_curry_iff.mpr ?_
    filter_upwards [C.β_nonneg] with j h1
    filter_upwards [h1] with N h2
    have hZ : ((Z ρ dU (C.β N (C.R j)) (cube (C.R j * C.n N)) : ℝ) : ℂ) ≠ 0 :=
      Complex.ofReal_ne_zero.mpr (Z_pos hρ h2 _).ne'
    change (1 : ℂ) = expect ρ dU (C.β N (C.R j)) (C.fn N j T.one)
    rw [expect]
    simp only [C.fn_one, one_mul]
    rw [integral_complex_ofReal]
    exact (div_self hZ).symm
  · intro F hF H hH
    refine tendsto_nhds_unique_of_eventuallyEq (C.lim _)
      ((Complex.continuous_conj.tendsto _).comp (C.lim (T.prod H F))) ?_
    filter_upwards [pairs F hF H hH] with x hx
    obtain ⟨ι, L, X, Y, M, w, h1, h2, -⟩ := hx
    change C.ω x.1 x.2 (T.prod F H) = conj (C.ω x.1 x.2 (T.prod H F))
    rw [h1, h2]; exact L.torus_refl_symm X Y M w 0
  · intro F hF
    refine le_of_tendsto_of_tendsto tendsto_const_nhds
      ((Complex.continuous_re.tendsto _).comp (C.lim (T.prod F F))) ?_
    filter_upwards [pairs F hF F hF] with x hx
    obtain ⟨ι, L, X, Y, M, w, -, -, h3⟩ := hx
    change 0 ≤ (C.ω x.1 x.2 (T.prod F F)).re
    rw [h3]; exact L.torus_refl_nonneg M w 0
  · intro t A
    rcases le_total 0 t with ht | ht
    · exact tr2 A t ht
    · have h := tr2 (T.τ t A) (-t) (by linarith)
      rw [← T.τ_add, neg_add_cancel, T.τ_zero] at h
      exact h.symm

/-- The bound for the excited weight on the box with period `R`: `0.9891 ^ (2 ^ ⌊log₂ (R / R₀)⌋)`.
It does not depend on the cutoff `N`. -/
def κ (R₀ R : ℕ) : ℝ := 0.9891 ^ 2 ^ Nat.log 2 (R / R₀)

lemma κ_tendsto {R₀ : ℕ} (hR₀ : 1 ≤ R₀) : Tendsto (fun j => κ R₀ (C.R j)) atTop (𝓝 0) := by
  have h : Tendsto (fun j => 2 ^ Nat.log 2 (C.R j / R₀)) atTop atTop := by
    refine tendsto_atTop.mpr fun b => ?_
    filter_upwards [C.R_large.eventually_ge_atTop (2 * b * R₀)] with j hj
    have h1 : 2 * b ≤ C.R j / R₀ := (Nat.le_div_iff_mul_le (by omega)).mpr hj
    have h2 : C.R j / R₀ < 2 ^ (Nat.log 2 (C.R j / R₀) + 1) :=
      Nat.lt_pow_succ_log_self one_lt_two _
    rw [pow_succ] at h2
    omega
  exact (tendsto_pow_atTop_nhds_zero_of_lt_one (r := (0.9891 : ℝ)) (by norm_num)
    (by norm_num)).comp h

/-- **Lemmas A and B on one box where the test holds.** -/
lemma bound_of_test (hρ : Continuous ρ) (hslab : SlabFormula ρ dU) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    {F H : W} (hF : F ∈ T.pos) (hH : H ∈ T.pos) (m i : ℕ) : ∃ d : ℝ,
    ∀ᶠ j in atTop, ∀ᶠ N in atTop, BoxTest ρ dU (C.β N (C.R j)) (R₀ * C.n N) →
      T.TorusBound (C.ω j N) (κ R₀ (C.R j)) (Real.exp (-(0.0109 / R₀ * ((i : ℝ) / C.n m)))) F H
        (T.τ d (T.prod F (T.τ ((i : ℝ) / C.n m) H))) (T.τ d (T.prod F F))
        (T.τ d (T.prod H H)) := by
  obtain ⟨d₁, h₁⟩ := C.fn_slab F hF
  obtain ⟨d₂, h₂⟩ := C.fn_slab H hH
  obtain ⟨d₃, h₃⟩ := T.dur F hF
  obtain ⟨d₄, h₄⟩ := T.dur H hH
  set d : ℕ := max (max (max d₁ d₂) (max ⌈d₃⌉₊ ⌈d₄⌉₊)) 1 with hd
  have hd3 : d₃ ≤ (d : ℝ) := (Nat.le_ceil d₃).trans (by exact_mod_cast (by omega : ⌈d₃⌉₊ ≤ d))
  have hd4 : d₄ ≤ (d : ℝ) := (Nat.le_ceil d₄).trans (by exact_mod_cast (by omega : ⌈d₄⌉₊ ≤ d))
  have hnm : (0 : ℝ) < C.n m := by exact_mod_cast C.n_pos m
  have ht : (0 : ℝ) ≤ (i : ℝ) / C.n m := by positivity
  -- the shift by `d` as a lattice time
  have hdt : ((d * C.n m : ℕ) : ℝ) / C.n m = d := by push_cast; field_simp
  have hd0 : ((d * C.n 0 : ℕ) : ℝ) / C.n 0 = d := by
    have : (0 : ℝ) < C.n 0 := by exact_mod_cast C.n_pos 0
    push_cast; field_simp
  have e0 : ∀ A, T.τ (((0 : ℕ) : ℝ) / C.n 0) A = A := fun A => by simp [T.τ_zero]
  have hP := h₃ d hd3 _ (T.τ_mem ht hH)
  have hA := h₃ d hd3 F hF
  have hB := h₄ d hd4 H hH
  refine ⟨(d : ℝ), ?_⟩
  filter_upwards [h₁ d (by omega), h₂ d (by omega), C.box_large (4 * d + 2 * i),
    C.fn_pair F hF H hH m i, C.fn_pair F hF F hF 0 0, C.fn_pair H hH H hH 0 0,
    C.fn_move (T.prod F (T.τ ((i : ℝ) / C.n m) H)) m (d * C.n m),
    C.fn_move (T.prod F F) 0 (d * C.n 0), C.fn_move (T.prod H H) 0 (d * C.n 0),
    C.fn_pair _ hP _ hP 0 0, C.fn_pair _ hA _ hA 0 0, C.fn_pair _ hB _ hB 0 0,
    C.R_large.eventually_ge_atTop (2 * R₀)]
    with j a1 a2 a3 a4 a5 a6 a7 a8 a9 a10 a11 a12 a13
  filter_upwards [a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, eventually_ge_atTop m]
    with N b1 b2 b3 b4 b5 b6 b7 b8 b9 b10 b11 b12 b13 test
  simp only [e0, zero_mul] at b5 b6 b10 b11 b12
  rw [hdt] at b7
  rw [hd0] at b8 b9
  have hβ := b3.1
  have hn := C.n_pos N
  obtain ⟨q, hq⟩ := C.dvd b13
  have hq0 : C.n N / C.n m = q := by rw [hq]; exact Nat.mul_div_cancel_left q (C.n_pos m)
  have hq1 : q ≤ C.n N := by rw [hq]; exact Nat.le_mul_of_pos_left q (C.n_pos m)
  have hs7 : d * C.n m * (C.n N / C.n m) = d * C.n N := by rw [hq0, hq, mul_assoc]
  have hs8 : d * C.n 0 * (C.n N / C.n 0) = d * C.n N := by
    rw [mul_assoc, Nat.mul_div_cancel' (C.dvd (Nat.zero_le N))]
  rw [hs7] at b7
  rw [hs8] at b8 b9
  set k := d * C.n N with hk
  set s := i * (C.n N / C.n m) with hs
  have hk1 : 1 ≤ k := Nat.mul_pos (by omega) hn
  have hsn : s ≤ i * C.n N := by rw [hs, hq0]; exact Nat.mul_le_mul_left i hq1
  have hlen : 2 * (2 * k + s) + 1 ≤ (C.R j * C.n N) := by
    have h1 := b3.2
    have h2 : (4 * d + 2 * i) * C.n N = 4 * k + 2 * (i * C.n N) := by rw [hk]; ring
    omega
  obtain ⟨P⟩ := hslab (C.β N (C.R j)) (C.R j * C.n N) hβ (by omega)
  set L := P.levels hρ hβ with hL
  have cF := C.fn_cont N j F
  have cH := C.fn_cont N j H
  -- the lattice functions of the three shifted products
  have fP : C.fn N j (T.τ d (T.prod F (T.τ ((i : ℝ) / C.n m) H)))
      = fun U => osPair (C.fn N j F) s (C.fn N j H) (moveLinks k U) := by
    funext U; rw [b7, b4]
  have fA : C.fn N j (T.τ d (T.prod F F))
      = fun U => osPair (C.fn N j F) 0 (C.fn N j F) (moveLinks k U) := by
    funext U; rw [b8, b5]
  have fB : C.fn N j (T.τ d (T.prod H H))
      = fun U => osPair (C.fn N j H) 0 (C.fn N j H) (moveLinks k U) := by
    funext U; rw [b9, b6]
  have sP : InSlab (2 * k + s) (C.fn N j (T.τ d (T.prod F (T.τ ((i : ℝ) / C.n m) H)))) := by
    rw [fP]; exact osPair_inSlab b1 b2 (show 2 * k + s < (C.R j * C.n N) by omega)
  have sA : InSlab (2 * k + 0) (C.fn N j (T.τ d (T.prod F F))) := by
    rw [fA]; exact osPair_inSlab b1 b1 (show 2 * k + 0 < (C.R j * C.n N) by omega)
  have sB : InSlab (2 * k + 0) (C.fn N j (T.τ d (T.prod H H))) := by
    rw [fB]; exact osPair_inSlab b2 b2 (show 2 * k + 0 < (C.R j * C.n N) by omega)
  -- the weights of step-a and the test
  obtain ⟨x, hx⟩ := weights_exist hρ hβ (dU := dU) (fun _ : Fin 3 => (C.R j * C.n N))
  have hL1 : 1 ≤ R₀ * C.n N := Nat.mul_pos hR₀ hn
  have h2L : 2 * (R₀ * C.n N) ≤ (C.R j * C.n N) := by
    rw [← mul_assoc]; exact Nat.mul_le_mul_right _ a13
  have hratio := P.ratio_of_weights hρ hβ hx (Real.exp_pos (-0.0109 / ((R₀ * C.n N : ℕ) : ℝ)))
    fun i hi => gap_all_shapes hρ hβ hL1 test (fun _ => h2L)
      (fun _ _ => Nat.le_mul_of_pos_left _ two_pos) hx hi
  have hκ : L.part (C.R j * C.n N) ≤ 1 + κ R₀ (C.R j) := by
    have hdiv : 2 ≤ C.R j / R₀ := (Nat.le_div_iff_mul_le (by omega)).mpr a13
    have hlog : 1 ≤ Nat.log 2 (C.R j / R₀) := Nat.log_pos one_lt_two hdiv
    have hlow : 2 ^ Nat.log 2 (C.R j / R₀) * R₀ ≤ C.R j :=
      (Nat.mul_le_mul_right _ (Nat.pow_log_le_self 2 (by omega))).trans (Nat.div_mul_le_self _ _)
    have hup : C.R j ≤ 2 ^ (Nat.log 2 (C.R j / R₀) + 2) * R₀ := by
      have h1 := Nat.lt_pow_succ_log_self one_lt_two (C.R j / R₀)
      have h2 : C.R j < (C.R j / R₀ + 1) * R₀ := by
        have := Nat.div_add_mod (C.R j) R₀
        have := Nat.mod_lt (C.R j) (show 0 < R₀ by omega)
        nlinarith
      refine h2.le.trans (Nat.mul_le_mul_right _ ?_)
      rw [pow_succ]; rw [Nat.succ_eq_add_one] at h1; omega
    have w1 : 2 ^ (Nat.log 2 (C.R j / R₀) - 1 + 1) * (R₀ * C.n N) ≤ C.R j * C.n N := by
      rw [Nat.sub_add_cancel hlog, ← mul_assoc]; exact Nat.mul_le_mul_right _ hlow
    have w2 : C.R j * C.n N ≤ 2 ^ (Nat.log 2 (C.R j / R₀) - 1 + 3) * (R₀ * C.n N) := by
      rw [show Nat.log 2 (C.R j / R₀) - 1 + 3 = Nat.log 2 (C.R j / R₀) + 2 by omega, ← mul_assoc]
      exact Nat.mul_le_mul_right _ hup
    have h := (tail_all_shapes hρ hβ hL1 test (Nat.log 2 (C.R j / R₀) - 1)
      (w := fun _ => C.R j * C.n N) (fun _ => ⟨w1, w2⟩) hx (T := C.R j * C.n N) w1).2
    rw [Nat.sub_add_cancel hlog] at h
    exact P.part_of_weights hρ hβ hx (by omega) h
  -- Lemma A for a slab function
  have near : ∀ (A : W) (w : ℕ), 1 ≤ w → 2 * w + 1 ≤ (C.R j * C.n N) → InSlab w (C.fn N j A) →
      (∀ U, C.fn N j (T.prod A A) U = osPair (C.fn N j A) 0 (C.fn N j A) U) →
      T.Near (C.ω j N) (κ R₀ (C.R j)) A (P.Y hρ hβ w (C.fn N j A) L.o L.o) := by
    intro A w hw hwM hsA hpA
    have cA := C.fn_cont N j A
    have h1 := L.lemmaA' hwM (P.levels_summable hρ hβ (by omega)) hκ
      (P.Y_hs hρ hβ hw (by omega) cA hsA)
    have h2 := P.expect_eq hρ hβ hw (by omega) cA hsA
    have h3 := P.pair_eq hρ hβ (s := 0) hw (by omega) cA cA hsA hsA
    change ‖expect ρ dU (C.β N (C.R j)) (C.fn N j A) - _‖ ^ 2 ≤
      _ * (expect ρ dU (C.β N (C.R j)) (C.fn N j (T.prod A A))).re
    rw [funext hpA, h2, h3]
    exact h1
  unfold TimeOrdered.TorusBound
  refine ⟨_, _, _, _, _, ⟨near F k hk1 (by omega) b1 b5, near H k hk1 (by omega) b2 b6,
    near _ (2 * k + s) (by omega) hlen sP b10, near _ (2 * k + 0) (by omega) (by omega) sA b11,
    near _ (2 * k + 0) (by omega) (by omega) sB b12⟩, ?_⟩
  have hYP := P.Y_pair hρ hβ (s := s) hk1 (by omega) cF cH b1 b2
  have hYA := P.Y_pair hρ hβ (s := 0) hk1 (by omega) cF cF b1 b1
  have hYB := P.Y_pair hρ hβ (s := 0) hk1 (by omega) cH cH b2 b2
  rw [fP, fA, fB, hYP, hYA, hYB]
  have h := L.lemmaB (P.Y_hs hρ hβ hk1 (by omega) cF b1) (P.Y_hs hρ hβ hk1 (by omega) cH b2)
    hratio (Nat.zero_le s)
  refine h.trans (le_of_eq ?_)
  congr 1
  rw [Nat.sub_zero, ← Real.exp_nat_mul]
  congr 1
  have hnN : (0 : ℝ) < C.n N := by exact_mod_cast hn
  have hR : (0 : ℝ) < R₀ := by exact_mod_cast hR₀
  have hqR : (C.n N : ℝ) = C.n m * q := by exact_mod_cast hq
  have hq2 : (0 : ℝ) < q := by
    rcases Nat.eq_zero_or_pos q with h0 | h0
    · rw [h0, mul_zero] at hq; omega
    · exact_mod_cast h0
  rw [hs, hq0]
  push_cast
  rw [hqR]
  field_simp
  try ring

/-- **From the test to exponential decay in the continuum.**  Suppose that for all large periods
`R j` of the sequence there are infinitely many cutoffs `N` where the box of the fixed physical
size `R₀`, at the coupling of the period `R j`, passes the one-box test.  Then all connected
correlations of the continuum theory decay in time with rate `0.0109 / R₀`. -/
theorem decay_of_test (hρ : Continuous ρ) (hslab : SlabFormula ρ dU) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    T.Decay C.S (0.0109 / R₀) := by
  refine T.decay_of_torus_bounds (C.osState hρ hslab) (ω := C.ω) (SR := C.Sper) C.lim_cutoff
    C.lim_period (C.κ_tendsto hR₀)
    (good := fun j => {N | BoxTest ρ dU (C.β N (C.R j)) (R₀ * C.n N)}) test
    (D := C.times) (fun t ht => C.times_dense ht) ?_
  rintro F hF H hH t ⟨m, i, rfl⟩ -
  exact C.bound_of_test hρ hslab hR₀ hF hH m i

/-- **The mass gap of the continuum theory, from the test.**  On the Hilbert space `Hil` that is
reconstructed from the continuum correlations, with vacuum `Ω` and semigroup `E t = exp (-t H)`:
1. `‖E t v‖ ≤ exp (-(0.0109/R₀) t) ‖v‖` for `v` orthogonal to `Ω`;
2. a vector fixed by some `E t`, `t > 0`, is a multiple of `Ω`;
3. the spectrum of `E t` lies in `{1} ∪ {|z| ≤ exp (-(0.0109/R₀) t)}`;
4. `(0.0109/R₀) ‖v‖² ≤ ⟨v, H v⟩` for `v ⟂ Ω` in the domain of `H`. -/
theorem mass_gap_of_test (hρ : Continuous ρ) (hslab : SlabFormula ρ dU) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.0109 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.0109 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.0109 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) := by
  have hR : (0 : ℝ) < R₀ := by exact_mod_cast hR₀
  have hm : (0 : ℝ) < 0.0109 / R₀ := by positivity
  have hd := C.decay_of_test hρ hslab hR₀ test
  have hS := hd.contr (C.osState hρ hslab) hm.le
  exact ⟨hS, fun t v hv => TimeOrdered.gap hS hd t hv,
    fun t v ht hv => TimeOrdered.vacuum_unique hS hm hd ht hv,
    fun t => TimeOrdered.spectrum_E hS hd t,
    fun v h hv hh => TimeOrdered.energy_ge hS hm.le hd hv hh⟩

end Construction

end

end QV.Continuum

#print axioms QV.Continuum.Construction.osState
#print axioms QV.Continuum.Construction.decay_of_test
#print axioms QV.Continuum.Construction.mass_gap_of_test
