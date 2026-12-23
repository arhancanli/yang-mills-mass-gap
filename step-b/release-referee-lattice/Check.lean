import LatticeGap.LargeBox
import LatticeGap.YMLadder

/-! Referee's small tests of the statements.  Nothing here belongs to the package. -/
open QV.LatticeGauge QV.Growth QV.Threshold MeasureTheory

/-- the test of `gap_of_large_box_058` can be satisfied by `SU(2)` with a positive coupling -/
theorem R1 : 2 * Real.log (Z (SU.incl 2) (SU.haar 2) (1 / 10 ^ 28)
      ![1000000, 2 * 1000000, 2 * 1000000, 2 * 1000000])
    - Real.log (Z (SU.incl 2) (SU.haar 2) (1 / 10 ^ 28)
      ![2 * 1000000, 2 * 1000000, 2 * 1000000, 2 * 1000000]) ≤ 0.058 :=
  (boxNumber_le (dU := SU.haar 2) (SU.incl_cont 2) (b := 1 / 10 ^ 28) (by norm_num) 1000000).trans
    (by norm_num)

/-- the weights exist, and the conclusion holds on a box whose sides are not multiples of `L` -/
theorem R2 : ∃ x, IsTransferWeights (SU.incl 2) (SU.haar 2) (1 / 10 ^ 28) ![2000001, 3000017, 99999989] x ∧
    0 < x 0 ∧ x 1 ≤ Real.exp (-(0.07 / ((1000000 : ℕ) : ℝ))) * x 0 := by
  obtain ⟨x, hx⟩ := weights_exist (dU := SU.haar 2) (SU.incl_cont 2)
    (show (0 : ℝ) ≤ 1 / 10 ^ 28 by norm_num) ![2000001, 3000017, 99999989]
  exact ⟨x, hx, first_weight_pos (SU.incl_cont 2) (by norm_num) hx,
    gap_of_large_box_058 (SU.incl_cont 2) (by norm_num) le_rfl R1
      (by intro j; fin_cases j <;> simp) hx le_rfl⟩

/-- six plaquettes for each site -/
theorem R3 : ∑ μ : Fin 4, ∑ _ν ∈ Finset.Ioi μ, (1 : ℕ) = 6 := by decide

/-- the time side is the coordinate `0`, and `P` of the abstract family is the number of the test -/
theorem R4 (L : ℕ) (w : Fin 3 → ℕ) : (Matrix.vecCons L w : Fin 4 → ℕ) 0 = L ∧
    (![L, 2 * L, 2 * L, 2 * L] : Fin 4 → ℕ) = Matrix.vecCons L ![2 * L, 2 * L, 2 * L] := ⟨rfl, rfl⟩

/-- in the two-level family of `YMThreshold.lean` the second weight on `w` is `ε^(w0 w1 w2)`, so the
condition on the transverse sides cannot be dropped: on `w = (1,1,1)` it is `ε` itself -/
theorem R5 (ε : ℝ) (h0 : 0 < ε) (h1 : ε < 1) (w : Fin 3 → ℕ) :
    (exF 1 le_rfl ε h0 h1).x w 0 = 1 ∧ (exF 1 le_rfl ε h0 h1).x w 1 = ε ^ ∏ j, w j := by
  constructor <;> simp [exF, exX]
#print axioms R2
