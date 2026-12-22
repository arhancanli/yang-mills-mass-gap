import Mathlib
import YMThreshold
import Growth
import Rows
import RowsData
import OneBox

/-!
# Planted variants: this file must NOT compile

Each planted theorem repeats a proof of `OneBox.lean` with one number changed.  `check.sh` requires
that Lean rejects all three, with an error at the numerical condition, and accepts the control.
What this shows: the proof does not reach these numbers.  It does not show that the statements are
false for every box family.
-/

namespace QV.Growth

open Real Finset QV.Threshold QV.Threshold.BoxFamily

variable {F : BoxFamily} {L : ℕ}

/-- Unchanged statement and proof: must pass. -/
theorem control (hL : 256 ≤ L) (h : F.P L ≤ 0.058) : Concl F L L (0.01 / L) := by
  refine concl_closed (x := 3.50912) (r := 0.0299) D58 (by norm_num) (by norm_num) (L0 := 256)
    (by norm_num) hL (by norm_num) (by norm_num) (by norm_num) ?_
    (P_le_phi (by norm_num) h (by norm_num))
  apply le_exp_neg <;> norm_num [sum_range_succ, Nat.factorial]

/-- PLANTED: threshold `0.07` in place of `0.058`. -/
theorem planted_070 (hL : 256 ≤ L) (h : F.P L ≤ 0.07) : Concl F L L (0.01 / L) := by
  refine concl_closed (x := 3.50912) (r := 0.0299) D58 (by norm_num) (by norm_num) (L0 := 256)
    (by norm_num) hL (by norm_num) (by norm_num) (by norm_num) ?_
    (P_le_phi (by norm_num) h (by norm_num))
  apply le_exp_neg <;> norm_num [sum_range_succ, Nat.factorial]

/-- PLANTED: threshold `0.058` at every `L ≥ 1`. -/
theorem planted_one (hL : 1 ≤ L) (h : F.P L ≤ 0.058) : Concl F L L (0.01 / L) := by
  refine concl_closed (x := 3.50912) (r := 0.0299) D58 (by norm_num) (by norm_num) (L0 := 1)
    (by norm_num) hL (by norm_num) (by norm_num) (by norm_num) ?_
    (P_le_phi (by norm_num) h (by norm_num))
  apply le_exp_neg <;> norm_num [sum_range_succ, Nat.factorial]

/-- PLANTED: the table for `L = 17` read from `L = 16`. -/
theorem planted_table : chk 16 2990000 tabC17 2987466 = true := by decide +kernel

end QV.Growth
