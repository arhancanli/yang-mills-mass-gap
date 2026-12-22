import Mathlib
import YMThreshold
import SUN
import YMFinal
import Growth
import OneBox

/-!
# The one-box test for the Wilson theory with the threshold `0.058`

Setting and definitions: `YMFinal.lean`.  `G` is a compact second countable topological group with
its Haar probability measure `dU`, `ρ : G → U(N)` a continuous unitary representation, `β ≥ 0`, and
`Z ρ dU β n` is the Wilson partition function of the periodic box with sides `n`.

If `2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L)` is at most `0.058` at one `L ≥ 20`, then on **every** box
with transverse sides at least `2L`, of any shape, all weights of the transfer matrix after the
first are at most `exp(-0.01/L)` times the first (`gap_of_one_box_058`).  For `L ≥ 17` the same holds
with `exp(-0.001/L)`, and `0.030` is enough at every `L ≥ 1`, with `exp(-0.03/L)`.

Nothing here says that the test holds at a given `β`, and nothing concerns the continuum limit.
-/

namespace QV.LatticeGauge

open MeasureTheory Finset QV.Growth

noncomputable section

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {N : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin N) ℂ} (hρ : Continuous ρ)
  {dU : Measure G} [IsProbabilityMeasure dU] {β : ℝ} (hβ : 0 ≤ β) [dU.IsMulLeftInvariant]

include hρ hβ

/-- The abstract conclusion, first part, for the weights of the Wilson theory. -/
lemma gap_of_concl {L s0 : ℕ} {m : ℝ} (h : Concl (boxT hρ hβ (dU := dU) 1 le_rfl) L s0 m)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {i : ℕ} (hi : 1 ≤ i) : x i ≤ Real.exp (-m) * x 0 := by
  have h1 := h.1 w hw
  simp only [boxT, mul_one, pow_one] at h1
  rw [weights_unique (weights_spec hρ hβ _) hx] at h1
  exact (hx.decreasing hi).trans h1

/-- The abstract conclusion, second part. -/
lemma tail_of_concl {L s0 : ℕ} {m : ℝ} (h : Concl (boxT hρ hβ (dU := dU) 1 le_rfl) L s0 m)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {T : ℕ} (hT1 : 1 ≤ T) (hT : s0 ≤ T) (hwT : ∀ j, w j ≤ 2 * T) :
    Summable (fun i => (x (i + 1) / x 0) ^ T) ∧
      ∑' i, (x (i + 1) / x 0) ^ T ≤ Real.exp (-(m * T)) / 30 :=
  tail_ratio hρ hβ hT1 hx (h.2 w T hw hT hwT)

/-- **Test on one pair of boxes, threshold `0.058`.**  Suppose that at one integer `L ≥ 20`

  `2 log Z(L, 2L, 2L, 2L) - log Z(2L, 2L, 2L, 2L) ≤ 0.058`.

Then on every box with transverse sides `w 0, w 1, w 2 ≥ 2L`, every weight after the first is at
most `exp(-0.01/L)` times the first.  The sides need not be comparable or multiples of `L`. -/
theorem gap_of_one_box_058 {L : ℕ} (hL : 20 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {i : ℕ} (hi : 1 ≤ i) : x i ≤ Real.exp (-(0.01 / L)) * x 0 :=
  gap_of_concl hρ hβ (one_box_058 hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)) hw hx hi

/-- The same test for `L ≥ 17`, with the smaller rate `0.001/L`. -/
theorem gap_of_one_box_058_17 {L : ℕ} (hL : 17 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {i : ℕ} (hi : 1 ≤ i) : x i ≤ Real.exp (-(0.001 / L)) * x 0 :=
  gap_of_concl hρ hβ (one_box_058_17 hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)) hw hx hi

/-- **Sum over all higher weights**, `L ≥ 256`: for `T ≥ L` and transverse sides in `[2L, 2T]` it is
at most `exp(-0.01 T/L)/30`. -/
theorem tail_of_one_box_058 {L : ℕ} (hL : 256 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {T : ℕ} (hT : L ≤ T) (hwT : ∀ j, w j ≤ 2 * T) :
    Summable (fun i => (x (i + 1) / x 0) ^ T) ∧
      ∑' i, (x (i + 1) / x 0) ^ T ≤ Real.exp (-(0.01 / L * T)) / 30 :=
  tail_of_concl hρ hβ (one_box_058_large hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)) hw hx (by omega) hT hwT

/-- **Threshold `0.055` for `L ≥ 64`**, rate `0.03/L`. -/
theorem gap_of_one_box_055 {L : ℕ} (hL : 64 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.055)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {i : ℕ} (hi : 1 ≤ i) : x i ≤ Real.exp (-(0.03 / L)) * x 0 :=
  gap_of_concl hρ hβ (one_box_055 hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)) hw hx hi

/-- **Threshold `0.052` for `L ≥ 4`**, rate `0.01/L`. -/
theorem gap_of_one_box_052 {L : ℕ} (hL : 4 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.052)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {i : ℕ} (hi : 1 ≤ i) : x i ≤ Real.exp (-(0.01 / L)) * x 0 :=
  gap_of_concl hρ hβ (one_box_052 hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)) hw hx hi

/-- **Threshold `0.049` for `L ≥ 3`**, rate `0.0075/L`. -/
theorem gap_of_one_box_049 {L : ℕ} (hL : 3 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.049)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {i : ℕ} (hi : 1 ≤ i) : x i ≤ Real.exp (-(0.0075 / L)) * x 0 :=
  gap_of_concl hρ hβ (one_box_049 hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)) hw hx hi

/-- **The box `2 × 4 × 4 × 4`, threshold `0.04445`**: a gap `0.005` in lattice units on every box with
transverse sides at least `4`. -/
theorem gap_of_box_two
    (test : 2 * Real.log (Z ρ dU β ![2, 4, 4, 4]) - Real.log (Z ρ dU β ![4, 4, 4, 4]) ≤ 0.04445)
    {w : Fin 3 → ℕ} (hw : ∀ j, 4 ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {i : ℕ} (hi : 1 ≤ i) : x i ≤ Real.exp (-0.005) * x 0 :=
  gap_of_concl hρ hβ (one_box_two
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)) hw hx hi

/-- **Threshold `0.030` for every `L ≥ 1`**, rate `0.03/L`. -/
theorem gap_of_one_box_030 {L : ℕ} (hL : 1 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.030)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU β w x)
    {i : ℕ} (hi : 1 ≤ i) : x i ≤ Real.exp (-(0.03 / L)) * x 0 :=
  gap_of_concl hρ hβ (one_box_030 hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)) hw hx hi

/-- **Doubling keeps the test**, `L ≥ 256`. -/
theorem test_double_058 {L : ℕ} (hL : 256 ≤ L)
    (test : 2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058) :
    2 * Real.log (Z ρ dU β ![2 * L, 2 * (2 * L), 2 * (2 * L), 2 * (2 * L)])
      - Real.log (Z ρ dU β ![2 * (2 * L), 2 * (2 * L), 2 * (2 * L), 2 * (2 * L)]) ≤ 0.058 := by
  have := double_058 (F := boxT hρ hβ (dU := dU) 1 le_rfl) hL
    (by simpa only [Threshold.BoxFamily.P, boxT, mul_one] using test)
  simpa only [Threshold.BoxFamily.P, boxT, mul_one] using this

end

/-! ## `SU(N)` and `SU(2)` -/

/-- **`SU(N)`**, defining representation, Haar measure, usual Wilson action, `L ≥ 20`. -/
theorem gap_SU_058 (N : ℕ) {β : ℝ} (hβ : 0 ≤ β) {L : ℕ} (hL : 20 ≤ L)
    (test : 2 * Real.log (Z (SU.incl N) (SU.haar N) β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z (SU.incl N) (SU.haar N) β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) :
    ∃ x, IsTransferWeights (SU.incl N) (SU.haar N) β w x ∧
      ∀ i, 1 ≤ i → x i ≤ Real.exp (-(0.01 / L)) * x 0 := by
  obtain ⟨x, hx⟩ := weights_exist (dU := SU.haar N) (SU.incl_cont N) hβ w
  exact ⟨x, hx, fun i hi => gap_of_one_box_058 (SU.incl_cont N) hβ hL test hw hx hi⟩

/-- **`SU(2)`**, the same. -/
theorem gap_SU2_058 {β : ℝ} (hβ : 0 ≤ β) {L : ℕ} (hL : 20 ≤ L)
    (test : 2 * Real.log (Z (SU.incl 2) (SU.haar 2) β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z (SU.incl 2) (SU.haar 2) β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) :
    ∃ x, IsTransferWeights (SU.incl 2) (SU.haar 2) β w x ∧
      ∀ i, 1 ≤ i → x i ≤ Real.exp (-(0.01 / L)) * x 0 :=
  gap_SU_058 2 hβ hL test hw

/-- **`SU(2)`, the box `2 × 4 × 4 × 4`**, threshold `0.04445`. -/
theorem gap_SU2_box_two {β : ℝ} (hβ : 0 ≤ β)
    (test : 2 * Real.log (Z (SU.incl 2) (SU.haar 2) β ![2, 4, 4, 4])
      - Real.log (Z (SU.incl 2) (SU.haar 2) β ![4, 4, 4, 4]) ≤ 0.04445)
    {w : Fin 3 → ℕ} (hw : ∀ j, 4 ≤ w j) :
    ∃ x, IsTransferWeights (SU.incl 2) (SU.haar 2) β w x ∧
      ∀ i, 1 ≤ i → x i ≤ Real.exp (-0.005) * x 0 := by
  obtain ⟨x, hx⟩ := weights_exist (dU := SU.haar 2) (SU.incl_cont 2) hβ w
  exact ⟨x, hx, fun i hi => gap_of_box_two (SU.incl_cont 2) hβ test hw hx hi⟩

/-- **`SU(2)`, every `L ≥ 1`**, threshold `0.030`. -/
theorem gap_SU2_030 {β : ℝ} (hβ : 0 ≤ β) {L : ℕ} (hL : 1 ≤ L)
    (test : 2 * Real.log (Z (SU.incl 2) (SU.haar 2) β ![L, 2 * L, 2 * L, 2 * L])
      - Real.log (Z (SU.incl 2) (SU.haar 2) β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.030)
    {w : Fin 3 → ℕ} (hw : ∀ j, 2 * L ≤ w j) :
    ∃ x, IsTransferWeights (SU.incl 2) (SU.haar 2) β w x ∧
      ∀ i, 1 ≤ i → x i ≤ Real.exp (-(0.03 / L)) * x 0 := by
  obtain ⟨x, hx⟩ := weights_exist (dU := SU.haar 2) (SU.incl_cont 2) hβ w
  exact ⟨x, hx, fun i hi => gap_of_one_box_030 (SU.incl_cont 2) hβ hL test hw hx hi⟩

end QV.LatticeGauge

#print axioms QV.LatticeGauge.gap_of_one_box_058
#print axioms QV.LatticeGauge.gap_of_one_box_058_17
#print axioms QV.LatticeGauge.tail_of_one_box_058
#print axioms QV.LatticeGauge.gap_of_one_box_055
#print axioms QV.LatticeGauge.gap_of_one_box_052
#print axioms QV.LatticeGauge.gap_of_one_box_049
#print axioms QV.LatticeGauge.gap_of_box_two
#print axioms QV.LatticeGauge.gap_of_one_box_030
#print axioms QV.LatticeGauge.test_double_058
#print axioms QV.LatticeGauge.gap_SU_058
#print axioms QV.LatticeGauge.gap_SU2_058
#print axioms QV.LatticeGauge.gap_SU2_box_two
#print axioms QV.LatticeGauge.gap_SU2_030
#print axioms QV.Growth.start_070_false
#print axioms QV.Growth.start_one_false
