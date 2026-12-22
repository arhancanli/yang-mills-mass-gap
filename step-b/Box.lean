import YMFinal
import Torus

/-!
# The Wilson box: time slabs, the slab formula and what the test gives

Links, plaquettes, the action and `Z` are those of `YMFinal.lean` (step-a).  Direction `0` is time.

* `InSlab k F`: the function `F` of the links depends only on the links between time `0` and
  time `k`.
* `moveLinks`, `flipLinks`: translation in time and time reflection of the links; `osPair F s H`
  is `F^θ τ_s H` on the lattice.
* `expect`: the expectation in the Wilson measure.
* `SlabPicture`, `SlabFormula`: formula (3.1) of the paper proof in diagonal form.  **This is a
  hypothesis here.**  It is a statement about finite integrals, proved on paper (section 3.1), and
  not a statement about the construction of the continuum theory.
* `expect_eq`, `pair_eq`: the slab formula in the notation of `Torus.lean`; translation invariance
  of `expect` is proved, not assumed.
* `ratio_of_test`, `part_of_test`: the one-box test of step-a bounds the excited eigenvalues and
  the excited weight in the slab formula.
-/

namespace QV.Continuum

open MeasureTheory QV.LatticeGauge
open scoped ComplexConjugate

noncomputable section

/-! ## 1. Geometry of the time direction -/

section Geometry

variable {G : Type*} [Group G] {n : Fin 4 → ℕ}

/-- The site `s` time steps later (periodically). -/
def later (s : ℕ) (x : Site n) : Site n := (next 0)^[s] x

/-- The link variables seen from time `s`: `F ∘ moveLinks s` is `F` moved to later times by `s`. -/
def moveLinks (s : ℕ) (U : Links G n) : Links G n := fun e => U (later s e.1, e.2)

/-- Time reflection of a site: time `t` goes to `-t` modulo the period. -/
def flip (x : Site n) : Site n := fun i =>
  ⟨if i = 0 then (n i - x i) % n i else x i, by
    split_ifs
    · exact Nat.mod_lt _ (x i).pos
    · exact (x i).2⟩

/-- Time reflection of the link variables.  The link from time `t` to `t+1` goes to the link from
`-(t+1)` to `-t`, with the inverse group element. -/
def flipLinks (U : Links G n) : Links G n := fun e =>
  if e.2 = 0 then (U (flip (next 0 e.1), 0))⁻¹ else U (flip e.1, e.2)

/-- `F` depends only on the links in the slab between time `0` and time `k`: the spatial links at
the times `0, …, k` and the time links that start at the times `0, …, k-1`. -/
def InSlab (k : ℕ) (F : Links G n → ℂ) : Prop :=
  ∀ U V : Links G n, (∀ (x : Site n) (μ : Fin 4), (x 0 : ℕ) ≤ k → (μ = 0 → (x 0 : ℕ) < k) →
    U (x, μ) = V (x, μ)) → F U = F V

/-- `F^θ τ_s H`: the conjugate of the reflected `F`, times `H` moved by `s` time steps. -/
def osPair (F : Links G n → ℂ) (s : ℕ) (H : Links G n → ℂ) : Links G n → ℂ := fun U =>
  conj (F (flipLinks U)) * H (moveLinks s U)

lemma next_zero_time (x : Site n) : ((next 0 x) 0 : ℕ) = (x 0 + 1) % n 0 := by simp [next]

lemma later_succ (s : ℕ) (x : Site n) : later (s + 1) x = next 0 (later s x) :=
  Function.iterate_succ_apply' _ _ _

lemma later_time (s : ℕ) (x : Site n) : ((later s x) 0 : ℕ) = (x 0 + s) % n 0 := by
  induction s with
  | zero => simp [later, Nat.mod_eq_of_lt (x 0).2]
  | succ s ih => rw [later_succ, next_zero_time, ih, Nat.mod_add_mod, add_assoc]

lemma flip_time (x : Site n) : ((flip x) 0 : ℕ) = (n 0 - x 0) % n 0 := by simp [flip]

lemma next_comm (μ : Fin 4) (x : Site n) : next μ (next 0 x) = next 0 (next μ x) := by
  funext i
  apply Fin.ext
  by_cases h1 : i = μ
  · subst h1
    by_cases h0 : i = 0 <;> simp [next, h0]
  · by_cases h0 : i = 0
    · subst h0; simp [next, h1]
    · simp [next, h0, h1]

lemma next_later (μ : Fin 4) (s : ℕ) (x : Site n) : next μ (later s x) = later s (next μ x) := by
  induction s with
  | zero => rfl
  | succ s ih => rw [later_succ, later_succ, next_comm, ih]

lemma next_zero_injective : Function.Injective (next (n := n) 0) := by
  intro x y h
  funext i
  apply Fin.ext
  have h1 : ((next 0 x) i : ℕ) = (next 0 y) i := by rw [h]
  by_cases h0 : i = 0
  · subst h0
    rw [next_zero_time, next_zero_time] at h1
    have h2 : (x 0 : ℕ) % n 0 = (y 0 : ℕ) % n 0 := Nat.ModEq.add_right_cancel' 1 h1
    rwa [Nat.mod_eq_of_lt (x 0).2, Nat.mod_eq_of_lt (y 0).2] at h2
  · simpa [next, h0] using h1

/-- Translation in time as a permutation of the sites. -/
def laterEquiv (s : ℕ) : Site n ≃ Site n :=
  Equiv.ofBijective (later s) (Finite.injective_iff_bijective.mp (next_zero_injective.iterate s))

lemma laterEquiv_apply (s : ℕ) (x : Site n) : laterEquiv s x = later s x := rfl

/-- The product `F^θ τ_s H`, moved up by `k`, is a function of the slab between `0` and `2k+s`. -/
lemma osPair_inSlab {k s : ℕ} {F H : Links G n → ℂ} (hF : InSlab k F) (hH : InSlab k H)
    (hn : 2 * k + s < n 0) : InSlab (2 * k + s) fun U => osPair F s H (moveLinks k U) := by
  intro U V hUV
  have e1 : F (flipLinks (moveLinks k U)) = F (flipLinks (moveLinks k V)) := by
    refine hF _ _ fun x μ hx hμ => ?_
    by_cases h0 : μ = 0
    · have hx2 := hμ h0
      simp only [flipLinks, moveLinks, h0, if_true]
      have ht : ((later k (flip (next 0 x))) 0 : ℕ) = k - x 0 - 1 := by
        rw [later_time, flip_time, next_zero_time, Nat.mod_eq_of_lt (show (x 0 : ℕ) + 1 < n 0 by omega),
          Nat.mod_add_mod, show n 0 - ((x 0 : ℕ) + 1) + k = (k - x 0 - 1) + n 0 by omega,
          Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
      rw [hUV _ 0 (by omega) (fun _ => by omega)]
    · simp only [flipLinks, moveLinks, h0, if_false]
      have ht : ((later k (flip x)) 0 : ℕ) = k - x 0 := by
        rw [later_time, flip_time, Nat.mod_add_mod,
          show n 0 - (x 0 : ℕ) + k = (k - x 0) + n 0 by omega,
          Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
      exact hUV _ μ (by omega) (fun h => absurd h h0)
  have e2 : H (moveLinks s (moveLinks k U)) = H (moveLinks s (moveLinks k V)) := by
    refine hH _ _ fun x μ hx hμ => ?_
    simp only [moveLinks]
    have ht : ((later k (later s x)) 0 : ℕ) = x 0 + s + k := by
      rw [later_time, later_time, Nat.mod_add_mod, Nat.mod_eq_of_lt (by omega)]
    exact hUV _ μ (by omega) (fun h => by have := hμ h; omega)
  simp only [osPair, e1, e2]

variable [TopologicalSpace G] [IsTopologicalGroup G]

lemma moveLinks_continuous (s : ℕ) : Continuous (moveLinks (G := G) (n := n) s) :=
  continuous_pi fun _ => continuous_apply _

lemma flipLinks_continuous : Continuous (flipLinks (G := G) (n := n)) := by
  refine continuous_pi fun e => ?_
  unfold flipLinks
  split_ifs
  · exact (continuous_apply _).inv
  · exact continuous_apply _

lemma osPair_continuous {F H : Links G n → ℂ} (hF : Continuous F) (hH : Continuous H) (s : ℕ) :
    Continuous (osPair F s H) :=
  (Complex.continuous_conj.comp (hF.comp flipLinks_continuous)).mul
    (hH.comp (moveLinks_continuous s))

end Geometry

/-! ## 2. The Wilson expectation and the slab formula -/

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {N : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin N) ℂ} {dU : Measure G} {β : ℝ}

/-- The expectation of a function of the links in the Wilson measure of the periodic box. -/
def expect (ρ : G →* Matrix.unitaryGroup (Fin N) ℂ) (dU : Measure G) (β : ℝ) {n : Fin 4 → ℕ}
    (F : Links G n → ℂ) : ℂ :=
  (∫ U : Links G n, F U * ((Real.exp (-wilsonAction ρ β U) : ℝ) : ℂ) ∂(Measure.pi fun _ => dU)) /
    ((Z ρ dU β n : ℝ) : ℂ)

/-- The box with all four sides equal to `M`. -/
abbrev cube (M : ℕ) : Fin 4 → ℕ := Matrix.vecCons M fun _ => M

/-- **The slab formula (3.1) on the box with sides `M, M, M, M`**, in a basis of eigenvectors.
`l i` are the eigenvalues of the transfer operator `T` (with multiplicity, including zero), and
`X k F j i = ⟨φ j, X_F φ i⟩` are the matrix elements of the operator `X_F` that belongs to a
function `F` of the slab between the times `0` and `k ≥ 1`.
Paper proof: section 3.1 of TRANSFER.md (Lemma 3.1 and "Slab operators"). -/
structure SlabPicture (ρ : G →* Matrix.unitaryGroup (Fin N) ℂ) (dU : Measure G) (β : ℝ)
    (M : ℕ) where
  /-- an index set for an orthonormal basis of eigenvectors of `T` -/
  ι : Type
  /-- the eigenvalues -/
  l : ι → ℝ
  nonneg : ∀ i, 0 ≤ l i
  /-- `Z (T, M, M, M) = Tr T^T` -/
  trace : ∀ T : ℕ, 1 ≤ T →
    HasSum (fun i => l i ^ T) (Z ρ dU β (Matrix.vecCons T fun _ : Fin 3 => M))
  /-- the matrix elements of the slab operators -/
  X : ℕ → (Links G (cube M) → ℂ) → ι → ι → ℂ
  /-- slab operators are Hilbert-Schmidt -/
  hs : ∀ k F, 1 ≤ k → k + 1 ≤ M → Continuous F → InSlab k F → HS (X k F)
  /-- `Z ω(F) = Tr (X_F T^(M-k))` -/
  state : ∀ k F, 1 ≤ k → k + 1 ≤ M → Continuous F → InSlab k F →
    ((Z ρ dU β (cube M) : ℝ) : ℂ) * expect ρ dU β F = ∑' i, ((l i ^ (M - k) : ℝ) : ℂ) * X k F i i
  /-- the operator of `F^θ τ_s H`, moved up by `k`, is `X_F* T^s X_H` -/
  pair : ∀ k s F H, 1 ≤ k → 2 * k + s + 1 ≤ M → Continuous F → Continuous H →
    InSlab k F → InSlab k H →
    X (2 * k + s) (fun U => osPair F s H (moveLinks k U)) = refl l (X k F) s (X k H)

/-- The slab formula holds on every cube, at every coupling `β ≥ 0`.  A hypothesis about the
Wilson theory on finite boxes; proved on paper, not in this library. -/
def SlabFormula (ρ : G →* Matrix.unitaryGroup (Fin N) ℂ) (dU : Measure G) : Prop :=
  ∀ (β : ℝ) (M : ℕ), 0 ≤ β → 1 ≤ M → Nonempty (SlabPicture ρ dU β M)

/-- **The one-box test** at the integer `L`: `2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) ≤ 1/46`. -/
def BoxTest (ρ : G →* Matrix.unitaryGroup (Fin N) ℂ) (dU : Measure G) (β : ℝ) (L : ℕ) : Prop :=
  2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
    - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 1 / 46

variable [IsProbabilityMeasure dU]

/-- The Wilson expectation is invariant under translation in time. -/
lemma expect_move (hρ : Continuous ρ) {n : Fin 4 → ℕ} {F : Links G n → ℂ} (hF : Continuous F)
    (s : ℕ) : expect ρ dU β (fun U => F (moveLinks s U)) = expect ρ dU β F := by
  have hact : ∀ U : Links G n, wilsonAction ρ β (moveLinks s U) = wilsonAction ρ β U := by
    intro U
    unfold wilsonAction
    congr 1
    rw [← (laterEquiv s).sum_comp (fun x : Site n => ∑ μ : Fin 4, ∑ ν ∈ Finset.Ioi μ,
      (1 - (Matrix.trace (ρ (plaquette U x μ ν) : Matrix (Fin N) (Fin N) ℂ)).re / N))]
    refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun μ _ =>
      Finset.sum_congr rfl fun ν _ => ?_
    have h : plaquette (moveLinks s U) x μ ν = plaquette U (laterEquiv s x) μ ν := by
      simp only [plaquette, moveLinks, laterEquiv_apply, next_later]
    rw [h]
  have hmp := YangMills.Transfer.pullback_mp dU
    ((laterEquiv (n := n) s).prodCongr (Equiv.refl (Fin 4)))
  have hg : Continuous fun U : Links G n => F U * ((Real.exp (-wilsonAction ρ β U) : ℝ) : ℂ) :=
    hF.mul (Complex.continuous_ofReal.comp (action_cont hρ n))
  unfold expect
  congr 1
  have h := hmp.map_eq
  have hm := hmp.measurable
  conv_rhs => rw [← h]
  rw [integral_map hm.aemeasurable hg.aestronglyMeasurable]
  refine integral_congr_ae (Filter.Eventually.of_forall fun U => ?_)
  change F (moveLinks s U) * ((Real.exp (-wilsonAction ρ β U) : ℝ) : ℂ)
    = F (moveLinks s U) * ((Real.exp (-wilsonAction ρ β (moveLinks s U)) : ℝ) : ℂ)
  rw [hact]

variable [dU.IsMulLeftInvariant]

/-! ## 3. The slab formula in the notation of `Torus.lean` -/

namespace SlabPicture

variable {M : ℕ} (P : SlabPicture ρ dU β M) (hρ : Continuous ρ) (hβ : 0 ≤ β)

include hρ hβ in
lemma exists_top : ∃ o, 0 < P.l o ∧ ∀ i, P.l i ≤ P.l o := by
  have h1 := P.trace 1 le_rfl
  simp only [pow_one] at h1
  exact YangMills.exists_max P.nonneg h1.summable (by rw [h1.tsum_eq]; exact Z_pos hρ hβ _)

/-- the index of the largest eigenvalue -/
def o : P.ι := (P.exists_top hρ hβ).choose

lemma top_pos : 0 < P.l (P.o hρ hβ) := (P.exists_top hρ hβ).choose_spec.1

lemma le_top (i : P.ι) : P.l i ≤ P.l (P.o hρ hβ) := (P.exists_top hρ hβ).choose_spec.2 i

/-- The eigenvalues divided by the largest one. -/
def levels : Levels P.ι where
  r i := P.l i / P.l (P.o hρ hβ)
  o := P.o hρ hβ
  nonneg i := div_nonneg (P.nonneg i) (P.top_pos hρ hβ).le
  le_one i := div_le_one_of_le₀ (P.le_top hρ hβ i) (P.top_pos hρ hβ).le
  top := div_self (P.top_pos hρ hβ).ne'

/-- The matrix elements divided by the `k`-th power of the largest eigenvalue. -/
def Y (k : ℕ) (F : Links G (cube M) → ℂ) : P.ι → P.ι → ℂ := fun j i =>
  P.X k F j i / ((P.l (P.o hρ hβ) ^ k : ℝ) : ℂ)

lemma levels_summable (hM : 1 ≤ M) : Summable fun i => (P.levels hρ hβ).r i ^ M := by
  simp only [levels, div_pow]; exact (P.trace M hM).summable.div_const _

lemma levels_part (hM : 1 ≤ M) :
    (P.levels hρ hβ).part M = Z ρ dU β (cube M) / P.l (P.o hρ hβ) ^ M := by
  simp only [Levels.part, levels, div_pow]
  rw [tsum_div_const, (P.trace M hM).tsum_eq]

lemma Y_hs {k : ℕ} {F : Links G (cube M) → ℂ} (hk : 1 ≤ k) (hkM : k + 1 ≤ M) (hF : Continuous F)
    (hs : InSlab k F) : HS (P.Y hρ hβ k F) := by
  have h := (P.hs k F hk hkM hF hs).div_const (‖((P.l (P.o hρ hβ) ^ k : ℝ) : ℂ)‖ ^ 2)
  unfold HS Y
  simpa only [norm_div, div_pow] using h

lemma Y_pair {k s : ℕ} {F H : Links G (cube M) → ℂ} (hk : 1 ≤ k) (hkM : 2 * k + s + 1 ≤ M)
    (hF : Continuous F) (hH : Continuous H) (sF : InSlab k F) (sH : InSlab k H) :
    P.Y hρ hβ (2 * k + s) (fun U => osPair F s H (moveLinks k U))
      = refl (P.levels hρ hβ).r (P.Y hρ hβ k F) s (P.Y hρ hβ k H) := by
  funext j i
  rw [Y, P.pair k s F H hk hkM hF hH sF sH, refl, refl, ← tsum_div_const]
  refine tsum_congr fun q => ?_
  have h0 : ((P.l (P.o hρ hβ) : ℝ) : ℂ) ≠ 0 :=
    Complex.ofReal_ne_zero.mpr (P.top_pos hρ hβ).ne'
  simp only [Y, levels, map_div₀, Complex.conj_ofReal, div_pow]
  push_cast
  field_simp
  ring

/-- **The state of the box is the trace state** of `Torus.lean`. -/
lemma expect_eq {k : ℕ} {F : Links G (cube M) → ℂ} (hk : 1 ≤ k) (hkM : k + 1 ≤ M)
    (hF : Continuous F) (sF : InSlab k F) :
    expect ρ dU β F = (P.levels hρ hβ).torus M k (P.Y hρ hβ k F) := by
  have h0 : ((P.l (P.o hρ hβ) : ℝ) : ℂ) ≠ 0 :=
    Complex.ofReal_ne_zero.mpr (P.top_pos hρ hβ).ne'
  have hZ : ((Z ρ dU β (cube M) : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (Z_pos hρ hβ _).ne'
  have h1 := P.state k F hk hkM hF sF
  have h2 : ∑' i, (((P.levels hρ hβ).r i ^ (M - k) : ℝ) : ℂ) * P.Y hρ hβ k F i i
      = (∑' i, ((P.l i ^ (M - k) : ℝ) : ℂ) * P.X k F i i) / ((P.l (P.o hρ hβ) ^ M : ℝ) : ℂ) := by
    rw [← tsum_div_const]
    refine tsum_congr fun i => ?_
    have h3 : P.l (P.o hρ hβ) ^ M = P.l (P.o hρ hβ) ^ (M - k) * P.l (P.o hρ hβ) ^ k := by
      rw [← pow_add]; congr 1; omega
    rw [h3]
    simp only [Y, levels, div_pow]
    push_cast
    rw [div_mul_div_comm]
  rw [Levels.torus, h2, ← h1, P.levels_part hρ hβ (by omega)]
  have h4 : ((P.l (P.o hρ hβ) ^ M : ℝ) : ℂ) ≠ 0 :=
    Complex.ofReal_ne_zero.mpr (pow_pos (P.top_pos hρ hβ) M).ne'
  rw [Complex.ofReal_div]
  field_simp

/-- The state on `F^θ τ_s H`. -/
lemma pair_eq {k s : ℕ} {F H : Links G (cube M) → ℂ} (hk : 1 ≤ k) (hkM : 2 * k + s + 1 ≤ M)
    (hF : Continuous F) (hH : Continuous H) (sF : InSlab k F) (sH : InSlab k H) :
    expect ρ dU β (osPair F s H) = (P.levels hρ hβ).torus M (2 * k + s)
      (refl (P.levels hρ hβ).r (P.Y hρ hβ k F) s (P.Y hρ hβ k H)) := by
  have hc := osPair_continuous hF hH s
  rw [← P.Y_pair hρ hβ hk hkM hF hH sF sH, ← expect_move hρ hc k]
  exact P.expect_eq hρ hβ (by omega) hkM (hc.comp (moveLinks_continuous k))
    (osPair_inSlab sF sH (show 2 * k + s < M by omega))

/-! ## 4. What the test gives -/

omit [IsProbabilityMeasure dU] [dU.IsMulLeftInvariant] hρ hβ [TopologicalSpace G]
  [IsTopologicalGroup G] [CompactSpace G] [SecondCountableTopology G] [BorelSpace G] in
/-- Two families of nonnegative numbers with the same power sums: a bound for one holds for the
other. -/
lemma le_of_sums {ι ι' : Type*} {a : ι → ℝ} {b : ι' → ℝ} {z : ℕ → ℝ} {B : ℝ} (hB : 0 < B)
    (a0 : ∀ i, 0 ≤ a i) (ha : ∀ T : ℕ, 1 ≤ T → HasSum (fun i => a i ^ T) (z T))
    (b0 : ∀ i, 0 ≤ b i) (hb : ∀ T : ℕ, 1 ≤ T → HasSum (fun i => b i ^ T) (z T))
    (h : ∀ i, b i ≤ B) (i : ι) : a i ≤ B := by
  refine le_of_pow_le (C := z 1 / B) hB.le fun T hT => ?_
  have h1 : a i ^ T ≤ z T := by
    have := (ha T hT).summable.le_tsum i fun j _ => pow_nonneg (a0 j) T
    rwa [(ha T hT).tsum_eq] at this
  have h2 : z T ≤ B ^ (T - 1) * z 1 := by
    have h3 := (hb 1 le_rfl).mul_left (B ^ (T - 1))
    refine hasSum_le (fun j => ?_) (hb T hT) h3
    calc b j ^ T = b j ^ (T - 1) * b j ^ 1 := by rw [← pow_add]; congr 1; omega
      _ ≤ B ^ (T - 1) * b j ^ 1 :=
        mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (b0 j) (h j) _) (by simpa using b0 j)
  refine (h1.trans h2).trans (le_of_eq ?_)
  have h4 : B ^ T = B ^ (T - 1) * B := by rw [← pow_succ]; congr 1; omega
  rw [h4]; field_simp

variable {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β (fun _ => M) x)

include hx in
/-- The largest eigenvalue in the slab formula is the first weight of step-a. -/
lemma top_eq : P.l (P.o hρ hβ) = x 0 := by
  have hx0 := first_weight_pos hρ hβ hx
  refine le_antisymm ?_ ?_
  · exact le_of_sums hx0 P.nonneg P.trace hx.nonneg hx.trace
      (fun i => hx.decreasing (Nat.zero_le i)) _
  · exact le_of_sums (P.top_pos hρ hβ) hx.nonneg hx.trace P.nonneg P.trace (P.le_top hρ hβ) 0

include hx in
/-- A bound for all weights after the first is a bound for all eigenvalues except the top one. -/
lemma ratio_of_weights {q : ℝ} (hq : 0 < q) (h : ∀ i, 1 ≤ i → x i ≤ q * x 0) :
    ∀ i, i ≠ (P.levels hρ hβ).o → (P.levels hρ hβ).r i ≤ q := by
  classical
  intro i hi
  have hx0 := first_weight_pos hρ hβ hx
  have htop := P.top_eq hρ hβ hx
  change P.l i / P.l (P.o hρ hβ) ≤ q
  rw [htop, div_le_iff₀ hx0]
  have hB : 0 < q * x 0 := mul_pos hq hx0
  -- compare the sums without the top term
  have hxs : Summable fun j => x (j + 1) := (summable_nat_add_iff 1).mpr hx.summable
  refine le_of_pow_le (C := (∑' j, x (j + 1)) / (q * x 0)) hB.le fun T hT => ?_
  have h1 : P.l i ^ T + x 0 ^ T ≤ ∑' j, P.l j ^ T := by
    have h2 := (P.trace T hT).summable.sum_le_tsum ({i, P.o hρ hβ} : Finset P.ι)
      fun j _ => pow_nonneg (P.nonneg j) T
    rwa [Finset.sum_pair (show i ≠ P.o hρ hβ from hi), htop] at h2
  have h3 : ∑' j, P.l j ^ T = x 0 ^ T + ∑' j, x (j + 1) ^ T := by
    rw [(P.trace T hT).tsum_eq, ← (hx.trace T hT).tsum_eq,
      (hx.trace T hT).summable.tsum_eq_zero_add]
  have h4 : ∑' j, x (j + 1) ^ T ≤ (q * x 0) ^ (T - 1) * ∑' j, x (j + 1) := by
    rw [← tsum_mul_left]
    refine Summable.tsum_le_tsum (fun j => ?_)
      ((summable_nat_add_iff 1).mpr (hx.trace T hT).summable) (hxs.mul_left _)
    calc x (j + 1) ^ T = x (j + 1) ^ (T - 1) * x (j + 1) := by
          rw [← pow_succ]; congr 1; omega
      _ ≤ _ := mul_le_mul_of_nonneg_right
          (pow_le_pow_left₀ (hx.nonneg _) (h _ (by omega)) _) (hx.nonneg _)
  have h5 : (q * x 0) ^ T = (q * x 0) ^ (T - 1) * (q * x 0) := by
    rw [← pow_succ]; congr 1; omega
  have h6 : (∑' j, x (j + 1)) / (q * x 0) * (q * x 0) ^ T
      = (q * x 0) ^ (T - 1) * ∑' j, x (j + 1) := by
    rw [h5]; field_simp
  rw [h6]; linarith

include hx in
/-- The trace of the box in terms of the weights of step-a. -/
lemma part_of_weights (hM : 1 ≤ M) {κ : ℝ} (h : ∑' i, (x (i + 1) / x 0) ^ M ≤ κ) :
    (P.levels hρ hβ).part M ≤ 1 + κ := by
  have hx0 := first_weight_pos hρ hβ hx
  rw [P.levels_part hρ hβ hM, P.top_eq hρ hβ hx, ← (hx.trace M hM).tsum_eq,
    (hx.trace M hM).summable.tsum_eq_zero_add, add_div, div_self (pow_pos hx0 M).ne']
  simp only [div_pow] at h
  rw [tsum_div_const] at h
  linarith

end SlabPicture

end

end QV.Continuum

#print axioms QV.Continuum.osPair_inSlab
#print axioms QV.Continuum.expect_move
#print axioms QV.Continuum.SlabPicture.pair_eq
#print axioms QV.Continuum.SlabPicture.ratio_of_weights
