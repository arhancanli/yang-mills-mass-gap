import Mathlib
import LatticeGap.Ladder

/-!
# Planted false variants: this file must NOT compile

Each theorem repeats a proof of `Ladder.lean` for a statement with one false change.  `check.sh`
requires that Lean rejects it, with an error in each of the two theorems and none before them.
-/

namespace QV.Ladder

open Real Set

variable {P : ℕ → ℝ → ℝ} {κ b0 b : ℝ} {T0 : ℕ}

/-- Unchanged statement and proof: must pass. -/
theorem control (hT0 : 1 ≤ T0) (hκ : 0 < κ) (h0 : 0 ≤ b0) (free : FreeDoubling P)
    (base : ∀ b ∈ Icc 0 b0, P T0 b ≤ 1 / 46) (H : RangeTransport P κ b0 T0) (hb : 0 ≤ b) :
    P (boxSize κ T0 b) b ≤ 1 / 46 := by
  have hl : 0 < κ * log 2 := mul_pos hκ (log_pos one_lt_two)
  refine passes_range hT0 hκ.le free base H _ b ⟨hb, ?_⟩
  have h := (div_le_iff₀ hl).mp (Nat.le_ceil (b / (κ * log 2)))
  linarith

/-- FALSE: the same box claimed to pass one step further, at `b + κ log 2`. -/
theorem planted_rate (hT0 : 1 ≤ T0) (hκ : 0 < κ) (h0 : 0 ≤ b0) (free : FreeDoubling P)
    (base : ∀ b ∈ Icc 0 b0, P T0 b ≤ 1 / 46) (H : RangeTransport P κ b0 T0) (hb : 0 ≤ b) :
    P (boxSize κ T0 b) (b + κ * log 2) ≤ 1 / 46 := by
  have hl : 0 < κ * log 2 := mul_pos hκ (log_pos one_lt_two)
  refine passes_range hT0 hκ.le free base H _ _ ⟨by linarith, ?_⟩
  have h := (div_le_iff₀ hl).mp (Nat.le_ceil (b / (κ * log 2)))
  linarith

/-- FALSE: the factor 2 in the size bound dropped (small `b > 0` needs one doubling). -/
theorem planted_size (hκ : 0 < κ) (hb : 0 ≤ b) : (boxSize κ T0 b : ℝ) ≤ T0 * exp (b / κ) := by
  have hl : 0 < κ * log 2 := mul_pos hκ (log_pos one_lt_two)
  have h := two_pow_le (b := b) (c := 0) hκ
    (by simpa using (Nat.ceil_lt_add_one (div_nonneg hb hl.le)).le)
  unfold boxSize
  push_cast
  calc _ ≤ 2 ^ 0 * exp (b / κ) * (T0 : ℝ) := mul_le_mul_of_nonneg_right h (Nat.cast_nonneg _)
    _ = _ := by ring

end QV.Ladder
