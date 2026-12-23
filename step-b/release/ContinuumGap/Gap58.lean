import LatticeGap.LargeBox
import ContinuumGap.SlabGap

/-!
# From the one-box test with the threshold `0.058` to a mass gap of the continuum theory

* `GapAt`: on the box with cutoff `N` and period `R j`, all weights after the first are at most
  `exp (-μ/n N)` times the first (a gap `μ` in physical units), and the sum over the higher weights
  at time `R j` is at most `wt j`.
* `decay_of_gapAt`, `mass_gap_of_gapAt`: if this holds for infinitely many cutoffs at each large
  period, with one `μ > 0` and `wt j → 0`, the continuum theory has a mass gap `μ` and one vacuum.
  The proof is that of `Join.lean`; the numbers of the test do not enter.
* `gapAt_of_test_058`: the test `P ≤ 0.058` at `L = R₀ n N` gives `GapAt` with `μ = 0.07/R₀` and
  `wt j = exp (-0.07 R j/R₀)`, for all large `j` and `N`.
* **`Wilson.mass_gap_of_test_058`**, `Wilson.mass_gap_SU_058`, `Wilson.mass_gap_SU2_058`: the final
  theorems.  They need the structure `Construction` (facts about the construction of the continuum
  theory, **assumed**) and the test, which is an **open hypothesis** at the couplings that matter.

`Frequent.lean` has the same theorems with the test at infinitely many periods only.  The version
with the threshold `1/46` and the rate `0.0109/R₀` is in `SlabGap.lean`.
-/

namespace QV.Continuum

open Filter Topology MeasureTheory QV.LatticeGauge
open scoped ComplexConjugate NNReal InnerProductSpace

noncomputable section

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {K : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin K) ℂ} {dU : Measure G}
  {W : Type*} [AddCommGroup W] [Module ℂ W] {T : TimeOrdered W}

/-- **The one-box test with the threshold `0.058`** at the integer `L`:
`2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) ≤ 0.058`. -/
def BoxTest058 (ρ : G →* Matrix.unitaryGroup (Fin K) ℂ) (dU : Measure G) (β : ℝ) (L : ℕ) : Prop :=
  2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
    - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058

/-- The test with the threshold `1/46` implies the one with `0.058`. -/
lemma BoxTest.to_058 {β : ℝ} {L : ℕ} (h : BoxTest ρ dU β L) : BoxTest058 ρ dU β L :=
  le_trans (show _ ≤ (1 / 46 : ℝ) from h) (by norm_num)

namespace Construction

variable (C : Construction ρ dU T)

/-- On the box with cutoff `N` and period `R j`: a gap `μ` in physical units, and a bound `b` for
the sum over the higher weights at time `R j`. -/
def GapAt (μ b : ℝ) (j N : ℕ) : Prop :=
  ∀ x : ℕ → ℝ, IsTransferWeights ρ dU (C.β N (C.R j)) (fun _ : Fin 3 => C.R j * C.n N) x →
    (∀ i, 1 ≤ i → x i ≤ Real.exp (-(μ / C.n N)) * x 0) ∧
      ∑' i, (x (i + 1) / x 0) ^ (C.R j * C.n N) ≤ b

variable [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant]

/-- **Lemmas A and B on one box with a gap.** -/
lemma bound_of_gapAt (hρ : Continuous ρ) (hslab : SlabFormula ρ dU) {μ : ℝ} {wt : ℕ → ℝ}
    {F H : W} (hF : F ∈ T.pos) (hH : H ∈ T.pos) (m i : ℕ) : ∃ d : ℝ,
    ∀ᶠ j in atTop, ∀ᶠ N in atTop, C.GapAt μ (wt j) j N →
      T.TorusBound (C.ω j N) (wt j) (Real.exp (-(μ * ((i : ℝ) / C.n m)))) F H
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
    C.fn_pair _ hP _ hP 0 0, C.fn_pair _ hA _ hA 0 0, C.fn_pair _ hB _ hB 0 0]
    with j a1 a2 a3 a4 a5 a6 a7 a8 a9 a10 a11 a12
  filter_upwards [a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, eventually_ge_atTop m]
    with N b1 b2 b3 b4 b5 b6 b7 b8 b9 b10 b11 b12 b13 lat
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
  -- the lattice gap, for the eigenvalues of the slab formula
  obtain ⟨x, hx⟩ := weights_exist hρ hβ (dU := dU) (fun _ : Fin 3 => (C.R j * C.n N))
  have hratio := P.ratio_of_weights hρ hβ hx (Real.exp_pos (-(μ / C.n N))) (lat x hx).1
  have hκ : L.part (C.R j * C.n N) ≤ 1 + wt j := P.part_of_weights hρ hβ hx (by omega) (lat x hx).2
  -- Lemma A for a slab function
  have near : ∀ (A : W) (w : ℕ), 1 ≤ w → 2 * w + 1 ≤ (C.R j * C.n N) → InSlab w (C.fn N j A) →
      (∀ U, C.fn N j (T.prod A A) U = osPair (C.fn N j A) 0 (C.fn N j A) U) →
      T.Near (C.ω j N) (wt j) A (P.Y hρ hβ w (C.fn N j A) L.o L.o) := by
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

/-- **From a uniform gap on the lattice to exponential decay in the continuum.** -/
theorem decay_of_gapAt (hρ : Continuous ρ) (hslab : SlabFormula ρ dU) {μ : ℝ} {wt : ℕ → ℝ}
    (hwt : Tendsto wt atTop (𝓝 0))
    (gap : ∀ᶠ j in atTop, ∃ᶠ N in atTop, C.GapAt μ (wt j) j N) : T.Decay C.S μ := by
  refine T.decay_of_torus_bounds (C.osState hρ hslab) (ω := C.ω) (SR := C.Sper) C.lim_cutoff
    C.lim_period hwt (good := fun j => {N | C.GapAt μ (wt j) j N}) gap
    (D := C.times) (fun t ht => C.times_dense ht) ?_
  rintro F hF H hH t ⟨m, i, rfl⟩ -
  exact C.bound_of_gapAt hρ hslab hF hH m i

/-- **From a uniform gap on the lattice to a mass gap of the continuum theory.**  The four
statements are those of `mass_gap_of_test` in `Join.lean`, with the mass `μ`. -/
theorem mass_gap_of_gapAt (hρ : Continuous ρ) (hslab : SlabFormula ρ dU) {μ : ℝ} (hμ : 0 < μ)
    {wt : ℕ → ℝ} (hwt : Tendsto wt atTop (𝓝 0))
    (gap : ∀ᶠ j in atTop, ∃ᶠ N in atTop, C.GapAt μ (wt j) j N) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(μ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(μ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → μ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) := by
  have hd := C.decay_of_gapAt hρ hslab hwt gap
  have hS := hd.contr (C.osState hρ hslab) hμ.le
  exact ⟨hS, fun t v hv => TimeOrdered.gap hS hd t hv,
    fun t v ht hv => TimeOrdered.vacuum_unique hS hμ hd ht hv,
    fun t => TimeOrdered.spectrum_E hS hd t,
    fun v h hv hh => TimeOrdered.energy_ge hS hμ.le hd hv hh⟩

/-- **The test with the threshold `0.058` gives the gap `0.07/R₀` in physical units**, once the
period is at least `25 R₀` and the cutoff is so large that `n N ≥ 10^6`. -/
theorem gapAt_of_test_058 (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀) :
    ∀ᶠ j in atTop, ∀ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N) →
      C.GapAt (0.07 / R₀) (Real.exp (-(0.07 * ((C.R j : ℝ) / R₀)))) j N := by
  filter_upwards [C.β_nonneg, C.R_large.eventually_ge_atTop (25 * R₀)] with j h1 h2
  filter_upwards [h1, C.n_large.eventually_ge_atTop 1000000] with N hβ hN test x hx
  have hL : 1000000 ≤ R₀ * C.n N := hN.trans (Nat.le_mul_of_pos_left _ hR₀)
  have h3 := Nat.mul_le_mul_right (C.n N) h2
  rw [mul_assoc] at h3
  have hw : ∀ _ : Fin 3, 2 * (R₀ * C.n N) ≤ C.R j * C.n N := fun _ => by omega
  have hn : (0 : ℝ) < C.n N := by exact_mod_cast C.n_pos N
  have hR : (0 : ℝ) < R₀ := by exact_mod_cast hR₀
  refine ⟨fun i hi => ?_, ?_⟩
  · have h := gap_of_large_box_058 hρ hβ hL test hw hx hi
    have e : (0.07 : ℝ) / ((R₀ * C.n N : ℕ) : ℝ) = 0.07 / R₀ / C.n N := by
      push_cast; rw [div_div]
    rwa [e] at h
  · have h := (tail_of_large_box_058 hρ hβ hL test hw hx (T := C.R j * C.n N) h3
      (fun _ => Nat.le_mul_of_pos_left _ two_pos)).2
    have e : (0.07 : ℝ) / ((R₀ * C.n N : ℕ) : ℝ) * ((C.R j * C.n N : ℕ) : ℝ)
        = 0.07 * ((C.R j : ℝ) / R₀) := by
      push_cast; field_simp
    rwa [e] at h

omit [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant] in
/-- The bound for the higher weights tends to zero along the periods. -/
lemma weight_tendsto {R₀ : ℕ} (hR₀ : 1 ≤ R₀) :
    Tendsto (fun j => Real.exp (-(0.07 * ((C.R j : ℝ) / R₀)))) atTop (𝓝 0) := by
  have hR : (0 : ℝ) < R₀ := by exact_mod_cast hR₀
  exact Real.tendsto_exp_neg_atTop_nhds_zero.comp
    (((tendsto_natCast_atTop_atTop.comp C.R_large).atTop_div_const hR).const_mul_atTop
      (by norm_num))

end Construction

namespace Wilson

section General

variable [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant]

/-- From the test with the threshold `0.058` to exponential decay in the continuum, with the rate
`0.07/R₀`. -/
theorem decay_of_test_058 (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    T.Decay C.S (0.07 / R₀) := by
  refine C.decay_of_gapAt hρ (Slab.slabFormula_wilson hρ) (C.weight_tendsto hR₀) ?_
  filter_upwards [test, C.gapAt_of_test_058 hρ hR₀] with j h1 h2
  exact (h1.and_eventually h2).mono fun N h => h.2 h.1

/-- **The mass gap of the continuum theory, from the test with the threshold `0.058`.**  `R₀` is a
fixed physical size, `C.n N = 1/a_N` the number of lattice steps in one unit of length.  Suppose
that for each large period `C.R j` of the sequence there are infinitely many cutoffs `N` where the
box `L = R₀/a_N`, at the coupling of that period, passes the test
`2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) ≤ 0.058`.  Then, on the Hilbert space `Hil` that is
reconstructed from the continuum correlations, with vacuum `Ω` and semigroup `E t = exp (-t H)`:
1. `‖E t v‖ ≤ exp (-(0.07/R₀) t) ‖v‖` for `v` orthogonal to `Ω`;
2. a vector fixed by some `E t`, `t > 0`, is a multiple of `Ω`;
3. the spectrum of `E t` lies in `{1} ∪ {|z| ≤ exp (-(0.07/R₀) t)}`;
4. `(0.07/R₀) ‖v‖² ≤ ⟨v, H v⟩` for `v ⟂ Ω` in the domain of `H`. -/
theorem mass_gap_of_test_058 (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.07 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.07 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.07 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) := by
  have hR : (0 : ℝ) < R₀ := by exact_mod_cast hR₀
  refine C.mass_gap_of_gapAt hρ (Slab.slabFormula_wilson hρ) (by positivity)
    (C.weight_tendsto hR₀) ?_
  filter_upwards [test, C.gapAt_of_test_058 hρ hR₀] with j h1 h2
  exact (h1.and_eventually h2).mono fun N h => h.2 h.1

end General

/-- **The case of `SU(N)`** in the defining representation, with Haar measure. -/
theorem mass_gap_SU_058 (N : ℕ) (C : Construction (SU.incl N) (SU.haar N) T) {R₀ : ℕ}
    (hR₀ : 1 ≤ R₀) (test : ∀ᶠ j in atTop, ∃ᶠ n in atTop,
      BoxTest058 (SU.incl N) (SU.haar N) (C.β n (C.R j)) (R₀ * C.n n)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.07 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.07 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.07 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) :=
  mass_gap_of_test_058 C (SU.incl_cont N) hR₀ test

/-- **The case of `SU(2)`.** -/
theorem mass_gap_SU2_058 (C : Construction (SU.incl 2) (SU.haar 2) T) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ n in atTop,
      BoxTest058 (SU.incl 2) (SU.haar 2) (C.β n (C.R j)) (R₀ * C.n n)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.07 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.07 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.07 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re) :=
  mass_gap_SU_058 2 C hR₀ test

end Wilson

end

end QV.Continuum
