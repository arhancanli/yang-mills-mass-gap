import Mathlib
import LatticeGap.Trace
import LatticeGap.Fock
import LatticeGap.Lattice
import LatticeGap.YMBox

/-!
# Part 3: the Wilson theory

`G` a compact second countable group with an invariant probability measure `ν`,
`ρ : G → U(N)` a continuous unitary representation, `β ≥ 0`.
`wilsonZ` is the partition function of the four-dimensional periodic box with
arbitrary sides. `wilson_rect` is lemma RECT; `wilsonBox` is the resulting
`BoxFamily`; `wilson_gap` is the box criterion with the numerical test as its
only hypothesis.
-/

namespace QV.YangMills.Transfer

set_option linter.unusedSectionVars false

open MeasureTheory Filter Topology

noncomputable section

variable {G : Type*} [Group G] {N : ℕ} (ρ : G →* Matrix.unitaryGroup (Fin N) ℂ)

/-- Real part of the character of `ρ`. -/
def chi (g : G) : ℝ := (Matrix.trace (ρ g : Matrix (Fin N) (Fin N) ℂ)).re

lemma chi_mul_inv (x y : G) : chi ρ (x * y⁻¹) =
    ∑ i, ∑ j, (((ρ x).1 i j).re * ((ρ y).1 i j).re + ((ρ x).1 i j).im * ((ρ y).1 i j).im) := by
  have h : ((ρ (x * y⁻¹)) : Matrix (Fin N) (Fin N) ℂ) = (ρ x).1 * star (ρ y).1 := by
    rw [map_mul, map_inv]; rfl
  unfold chi
  rw [h]
  simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Matrix.star_apply, Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  simp [Complex.mul_re]

lemma chi_conj (h g : G) : chi ρ (h * g * h⁻¹) = chi ρ g := by
  have h1 : ((ρ (h * g * h⁻¹)) : Matrix (Fin N) (Fin N) ℂ) =
      (ρ h).1 * (ρ g).1 * star (ρ h).1 := by
    rw [map_mul, map_mul, map_inv]; rfl
  have h2 : star (ρ h).1 * (ρ h).1 = 1 := Matrix.mem_unitaryGroup_iff'.mp (ρ h).2
  unfold chi
  rw [h1, Matrix.trace_mul_cycle, h2, one_mul]

section Weight

variable [TopologicalSpace G] (hρ : Continuous ρ) (β : ℝ) (hβ : 0 ≤ β)

/-- The Wilson plaquette weight, half of it for each orientation. -/
def wilsonWeight : ClassWeight G where
  φ g := -(β / 2) * (1 - chi ρ g / N)
  J := (Fin N × Fin N) × Bool
  fJ := inferInstance
  u g p := √(β / (2 * N)) *
    (if p.2 then ((ρ g).1 p.1.1 p.1.2).re else ((ρ g).1 p.1.1 p.1.2).im)
  c := -(β / 2)
  cont := by
    have h1 : ∀ i j, Continuous fun g => (ρ g).1 i j := fun i j =>
      (continuous_subtype_val.comp hρ).matrix_elem i j
    refine continuous_pi fun p => continuous_const.mul ?_
    split_ifs
    · exact Complex.continuous_re.comp (h1 _ _)
    · exact Complex.continuous_im.comp (h1 _ _)
  fact x y := by
    have h2 : √(β / (2 * N)) * √(β / (2 * N)) = β / (2 * N) :=
      Real.mul_self_sqrt (by positivity)
    have h3 : ∀ a b : ℝ, √(β / (2 * N)) * a * (√(β / (2 * N)) * b) = β / (2 * N) * (a * b) := by
      intro a b
      calc _ = (√(β / (2 * N)) * √(β / (2 * N))) * (a * b) := by ring
        _ = _ := by rw [h2]
    rw [chi_mul_inv, Fintype.sum_prod_type]
    simp only [Fintype.sum_bool, if_true, Bool.false_eq_true, if_false, h3, ← mul_add]
    rw [← Finset.mul_sum, Fintype.sum_prod_type]
    ring
  conj h g := by rw [chi_conj]

end Weight

lemma half_sum (f : Fin 4 → Fin 4 → ℝ) (hs : ∀ i j, f i j = f j i) :
    ∑ i, ∑ j, (if i = j then 0 else f i j) = 2 * ∑ i, ∑ j ∈ Finset.Ioi i, f i j := by
  have h : ∀ i, ∑ j ∈ Finset.Ioi i, f i j = ∑ j, if i < j then f i j else 0 := by
    intro i
    rw [← Finset.sum_filter]
    congr 1
    ext j; simp
  simp only [h, Fin.sum_univ_four]
  have h10 := hs 1 0
  have h20 := hs 2 0
  have h30 := hs 3 0
  have h21 := hs 2 1
  have h31 := hs 3 1
  have h32 := hs 3 2
  simp (decide := true) only [if_true, if_false]
  linarith

variable [TopologicalSpace G] [MeasurableSpace G]

/-- **Wilson partition function** of the periodic box with sides `n 0, …, n 3`:
the integral over all link variables of
`exp (-β * ∑ over plaquettes of (1 - Re tr ρ(U_p) / N))`. -/
def wilsonZ (ν : Measure G) (β : ℝ) (n : Fin 4 → ℕ) : ℝ :=
  ∫ U : Config G n, Real.exp (-β * ∑ x : Site n, ∑ i : Fin 4, ∑ j ∈ Finset.Ioi i,
    (1 - chi ρ (plaq U x i j) / N)) ∂(Measure.pi fun _ => ν)

variable [IsTopologicalGroup G]

lemma wilsonZ_eq (hρ : Continuous ρ) (ν : Measure G) (β : ℝ) (hβ : 0 ≤ β) (n : Fin 4 → ℕ) :
    wilsonZ ρ ν β n = Zgen (wilsonWeight ρ hρ β hβ) ν n := by
  unfold wilsonZ Zgen
  congr 1
  funext U
  congr 1
  unfold action
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  rw [half_sum (fun i j => (wilsonWeight ρ hρ β hβ).φ (plaq U x i j))]
  · simp only [wilsonWeight, ← Finset.mul_sum]
    ring
  · intro i j
    rw [← (wilsonWeight ρ hρ β hβ).inv]
    congr 1
    simp only [plaq, mul_inv_rev, inv_inv, mul_assoc]

variable [CompactSpace G] [SecondCountableTopology G] [BorelSpace G]
  (hρ : Continuous ρ) (ν : Measure G) [IsProbabilityMeasure ν] (β : ℝ) (hβ : 0 ≤ β)
include hρ hβ

lemma wilsonZ_pos (n : Fin 4 → ℕ) : 0 < wilsonZ ρ ν β n := by
  rw [wilsonZ_eq ρ hρ ν β hβ]
  exact integral_exp_pos
    (integrable_of_cont _ (Real.continuous_exp.comp (action_cont (wilsonWeight ρ hρ β hβ))))

/-- Permuting the axes does not change the partition function. -/
theorem wilsonZ_symm (σ : Equiv.Perm (Fin 4)) (n : Fin 4 → ℕ) :
    wilsonZ ρ ν β (fun i => n (σ i)) = wilsonZ ρ ν β n := by
  rw [wilsonZ_eq ρ hρ ν β hβ, wilsonZ_eq ρ hρ ν β hβ]
  exact Zgen_relabel σ n (wilsonWeight ρ hρ β hβ) ν

variable [ν.IsMulLeftInvariant]

/-- **RECT.** For every axis `μ` and all other sides there is one nonnegative
summable sequence `q` with `Z(side T along μ) = ∑ q i ^ T` for every `T ≥ 1`. -/
theorem wilson_rect (μ : Fin 4) (n : Fin 4 → ℕ) :
    ∃ q : ℕ → ℝ, (∀ i, 0 ≤ q i) ∧ Summable q ∧
      ∀ T : ℕ, 1 ≤ T → HasSum (fun i => q i ^ T) (wilsonZ ρ ν β (Function.update n μ T)) := by
  obtain ⟨q, q0, qs, hq⟩ :=
    option_rect (wilsonWeight ρ hρ β hβ) ν (fun k : Fin 3 => n (μ.succAbove k))
  refine ⟨q, q0, qs, fun T hT => ?_⟩
  have h1 := Zgen_relabel (finSuccEquiv' μ).symm (Function.update n μ T) (wilsonWeight ρ hρ β hβ) ν
  have h2 : (fun o => Function.update n μ T ((finSuccEquiv' μ).symm o)) =
      extSide T (fun k : Fin 3 => n (μ.succAbove k)) := by
    funext o
    rcases o with _ | k
    · simp
    · simp
  rw [wilsonZ_eq ρ hρ ν β hβ, ← h1, h2]
  exact hq T hT

omit [Group G] [TopologicalSpace G] [MeasurableSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [BorelSpace G] [IsProbabilityMeasure ν] [ν.IsMulLeftInvariant]
  hρ hβ in
lemma side_add (m : ℕ) (a : Fin 4 → ℕ) (μ : Fin 4) (r : ℕ) :
    (fun i => 2 ^ ((a + Pi.single μ r : Fin 4 → ℕ) i) * m) =
      Function.update (fun i => 2 ^ (a i) * m) μ ((2 ^ (a μ) * m) * 2 ^ r) := by
  funext i
  by_cases h : i = μ
  · subst h; simp only [Pi.add_apply, Pi.single_eq_same, Function.update_self, pow_add]; ring
  · simp [h]

/-- The Wilson boxes with sides `2 ^ a μ * m` form a `BoxFamily`. -/
def wilsonBox (m : ℕ) (hm : 1 ≤ m) : BoxFamily where
  L a := Real.log (wilsonZ ρ ν β fun i => 2 ^ (a i) * m)
  symm σ a := congrArg Real.log (wilsonZ_symm ρ hρ ν β hβ σ fun i => 2 ^ (a i) * m)
  ι := ℕ
  T μ a i := (wilson_rect ρ hρ ν β hβ μ fun i => 2 ^ (a i) * m).choose i ^ (2 ^ (a μ) * m)
  nonneg μ a i :=
    pow_nonneg ((wilson_rect ρ hρ ν β hβ μ fun i => 2 ^ (a i) * m).choose_spec.1 i) _
  summable μ a := ((wilson_rect ρ hρ ν β hβ μ fun i => 2 ^ (a i) * m).choose_spec.2.2
    (2 ^ (a μ) * m) (Nat.mul_pos (by positivity) hm)).summable
  z0 μ a := by
    have h := (wilson_rect ρ hρ ν β hβ μ fun i => 2 ^ (a i) * m).choose_spec.2.2
      (2 ^ (a μ) * m) (Nat.mul_pos (by positivity) hm)
    rw [Real.exp_log (wilsonZ_pos ρ hρ ν β hβ _), h.tsum_eq]
    congr 1
    exact (Function.update_eq_self μ fun i => 2 ^ (a i) * m).symm
  z1 μ a := by
    have h := (wilson_rect ρ hρ ν β hβ μ fun i => 2 ^ (a i) * m).choose_spec.2.2
      ((2 ^ (a μ) * m) * 2 ^ 1) (Nat.mul_pos (Nat.mul_pos (by positivity) hm) (by norm_num))
    rw [Real.exp_log (wilsonZ_pos ρ hρ ν β hβ _), side_add, ← h.tsum_eq]
    refine tsum_congr fun i => ?_
    rw [pow_mul]; norm_num
  z2 μ a := by
    have h := (wilson_rect ρ hρ ν β hβ μ fun i => 2 ^ (a i) * m).choose_spec.2.2
      ((2 ^ (a μ) * m) * 2 ^ 2) (Nat.mul_pos (Nat.mul_pos (by positivity) hm) (by norm_num))
    rw [Real.exp_log (wilsonZ_pos ρ hρ ν β hβ _), side_add, ← h.tsum_eq]
    refine tsum_congr fun i => ?_
    rw [pow_mul]; norm_num

/-- **Box criterion for the Wilson theory.** The only hypothesis on the theory is
the numerical test `16 log Z(L⁴) - log Z((2L)⁴) ≤ 1/4096` at one side
`L = 2 ^ k0 * m`. Then on every dyadic enlargement the powers of the transfer
eigenvalues `q` (axis `0`, spatial sides `2 ^ (k0+k) * m`) have a simple top value `q i0`
and all others satisfy `(q i / q i0) ^ L ≤ 1/2`, with the same `L` for all `k`. -/
theorem wilson_gap (m : ℕ) (hm : 1 ≤ m) (k0 : ℕ)
    (test : 16 * Real.log (wilsonZ ρ ν β fun _ => 2 ^ k0 * m)
      - Real.log (wilsonZ ρ ν β fun _ => 2 ^ (k0+1) * m) ≤ 1 / 4096) (k : ℕ) :
    ∃ q : ℕ → ℝ, (∀ i, 0 ≤ q i) ∧ Summable q ∧
      (∀ T : ℕ, 1 ≤ T → HasSum (fun i => q i ^ T)
        (wilsonZ ρ ν β (Function.update (fun _ => 2 ^ (k0+k) * m) 0 T))) ∧
      ∃ i0, 0 < q i0 ∧ ∀ i, i ≠ i0 →
        q i ^ (2 ^ k0 * m) ≤ 1 / 2 * q i0 ^ (2 ^ k0 * m) := by
  let B := wilsonBox ρ hρ ν β hβ m hm
  have hL : ∀ j, B.V j j j j = Real.log (wilsonZ ρ ν β fun _ => 2 ^ j * m) := by
    intro j
    have h : (![j, j, j, j] : Fin 4 → ℕ) = fun _ => j := by
      funext i; fin_cases i <;> rfl
    change B.L ![j, j, j, j] = _
    rw [h]; rfl
  have ht : B.D k0 ≤ 1 / 4096 := by
    unfold BoxFamily.D
    rw [hL, hL]; exact test
  obtain ⟨-, i0, hpos, hle⟩ := B.criterion k0 ht k
  have hs := (wilson_rect ρ hρ ν β hβ 0 fun _ => 2 ^ (k0+k) * m).choose_spec
  let q := (wilson_rect ρ hρ ν β hβ 0 fun _ => 2 ^ (k0+k) * m).choose
  have hpos' : 0 < q i0 ^ (2 ^ (k0+k) * m) := hpos
  have hq0 : ∀ i, 0 ≤ q i := hs.1
  have hS : 0 < 2 ^ (k0+k) * m := Nat.mul_pos (by positivity) hm
  refine ⟨q, hq0, hs.2.1, hs.2.2, i0, ?_, fun i hi => ?_⟩
  · rcases (hq0 i0).eq_or_lt with h | h
    · rw [← h, zero_pow hS.ne'] at hpos'; exact absurd hpos' (lt_irrefl _)
    · exact h
  · have h : q i ^ (2 ^ (k0+k) * m) ≤ (1 / 2) ^ (2 ^ k) * q i0 ^ (2 ^ (k0+k) * m) := hle i hi
    have e : 2 ^ (k0+k) * m = (2 ^ k0 * m) * 2 ^ k := by rw [pow_add]; ring
    rw [e, pow_mul _ (2 ^ k0 * m) (2 ^ k), pow_mul _ (2 ^ k0 * m) (2 ^ k), ← mul_pow] at h
    have h2 := le_of_pow_le_pow_left₀ (by positivity)
      (mul_nonneg (by norm_num) (pow_nonneg (hq0 i0) _)) h
    exact h2

end

end QV.YangMills.Transfer

#print axioms QV.YangMills.Transfer.wilson_rect
#print axioms QV.YangMills.Transfer.wilsonBox
#print axioms QV.YangMills.Transfer.wilson_gap
