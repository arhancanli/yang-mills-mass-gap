import Mathlib
import LatticeGap.YMThreshold
import LatticeGap.Purity
import LatticeGap.Growth

/-!
# Small boxes: the recursion with exact rational numbers

For small `s` the step `1 + 1/s` is not small and the closed form does not start.  There the
recursion of `inv_succ` is run with rational upper bounds, one row for each `s` (`Row`).  `chk` tests a
table of rows with exact rational arithmetic; `run_from` turns a table that passes into a statement
about every `L` in a range of starting sizes.
-/

namespace QV.Growth

open Real Finset QV.Threshold QV.Threshold.BoxFamily

/-! ## 1. Sharper bounds for `phi` -/

lemma log_one_add_le' {r : ℝ} (h0 : 0 ≤ r) (h1 : r ≤ 1) :
    log (1 + r) ≤ r - r ^ 2 / 2 + r ^ 3 / 3 := by
  rw [log_le_iff_le_exp (by linarith)]
  have hy : 0 ≤ r - r ^ 2 / 2 + r ^ 3 / 3 := by
    nlinarith [pow_nonneg h0 3, mul_nonneg h0 (sub_nonneg.mpr h1)]
  have h := sum_le_exp_of_nonneg hy 4
  have e : ∀ y : ℝ, ∑ i ∈ range 4, y ^ i / (i.factorial : ℝ) =
      1 + y + y ^ 2 / 2 + y ^ 3 / 6 := fun y => by
    rw [sum_range_succ, sum_range_succ, sum_range_succ, sum_range_succ, sum_range_zero]
    norm_num [Nat.factorial]
  rw [e] at h
  refine le_trans ?_ h
  have a : r ^ 2 ≤ 1 := by nlinarith
  have h2 : 0 ≤ r ^ 4 * (5 / 24 + r / 8 - 19 / 144 * r ^ 2) :=
    mul_nonneg (by positivity) (by linarith)
  have h3 : 0 ≤ r ^ 7 * (7 / 72 - r / 36 + r ^ 2 / 162) :=
    mul_nonneg (by positivity) (by nlinarith [sq_nonneg r])
  have e2 : 1 + (r - r ^ 2 / 2 + r ^ 3 / 3) + (r - r ^ 2 / 2 + r ^ 3 / 3) ^ 2 / 2 +
      (r - r ^ 2 / 2 + r ^ 3 / 3) ^ 3 / 6 = 1 + r + r ^ 4 * (5 / 24 + r / 8 - 19 / 144 * r ^ 2)
        + r ^ 7 * (7 / 72 - r / 36 + r ^ 2 / 162) := by ring
  rw [e2]; linarith

lemma phi_le' {r : ℝ} (h0 : 0 ≤ r) (h1 : r ≤ 1) :
    phi r ≤ 2 * r - 2 * r ^ 2 + 2 / 3 * r ^ 3 + r ^ 4 / 2 := by
  have a := log_one_add_le' h0 h1
  have b := le_log_one_add_of_nonneg (sq_nonneg r)
  have c : r ^ 2 - r ^ 4 / 2 ≤ 2 * r ^ 2 / (r ^ 2 + 2) := by
    rw [le_div_iff₀ (by positivity)]
    nlinarith [pow_nonneg h0 6]
  unfold phi; linarith

lemma phi_gain' {r r' : ℝ} (h0 : 0 ≤ r) (h : r ≤ r') :
    (r' - r) * (4 / (2 + r + r') - (r + r')) ≤ phi r' - phi r := by
  have hr' := h0.trans h
  have p1 : 0 < 1 + r := by linarith
  have h1 : 2 * (r' - r) / (2 + r + r') ≤ log (1 + r') - log (1 + r) := by
    have a := le_log_one_add_of_nonneg (div_nonneg (sub_nonneg.mpr h) p1.le)
    have e1 : 1 + (r' - r) / (1 + r) = (1 + r') / (1 + r) := by field_simp; ring
    have e2 : 2 * ((r' - r) / (1 + r)) / ((r' - r) / (1 + r) + 2) =
        2 * (r' - r) / (2 + r + r') := by
      have q1 : (r' - r) / (1 + r) + 2 = (2 + r + r') / (1 + r) := by field_simp; ring
      have p2 : 2 + r + r' ≠ 0 := by positivity
      rw [q1]; field_simp
    rwa [e1, e2, log_div (by positivity) (by positivity)] at a
  have h2 : log (1 + r' ^ 2) - log (1 + r ^ 2) ≤ (r' - r) * (r + r') := by
    rw [← log_div (by positivity) (by positivity)]
    refine (log_le_sub_one_of_pos (by positivity)).trans ?_
    rw [div_sub_one (by positivity), div_le_iff₀ (by positivity)]
    have h4 : 0 ≤ (r' - r) * (r + r') * r ^ 2 :=
      mul_nonneg (mul_nonneg (by linarith) (by linarith)) (sq_nonneg r)
    nlinarith
  have e : (r' - r) * (4 / (2 + r + r') - (r + r')) =
      2 * (2 * (r' - r) / (2 + r + r')) - (r' - r) * (r + r') := by ring
  rw [e]; unfold phi; linarith

/-- The step with a lower bound `ρ` for `r^(2/s)`. -/
lemma stepOK_real {s : ℕ} (hs : 1 ≤ s) {r ρ r' : ℝ} (h1 : 0 < r) (h2 : r ≤ r') (h3 : r' < 1)
    (h4 : 0 ≤ ρ) (h5 : ρ ^ s ≤ r ^ 2) (h6 : r ^ 2 * ((s : ℝ) + 2) ^ s ≤ (s : ℝ) ^ s)
    (h7 : (2 * r - 2 * r ^ 2 + 2 / 3 * r ^ 3 + r ^ 4 / 2) / s + r ^ 2 * (1 / s + (1 - ρ)) ≤
      (r' - r) * (4 / (2 + r + r') - (r + r'))) : StepOK s r r' := by
  have s0 : (0 : ℝ) < s := by exact_mod_cast hs
  have r1 : r < 1 := h2.trans_lt h3
  obtain ⟨t, ht⟩ : ∃ t, t = exp (log r / s) := ⟨_, rfl⟩
  have t0 : 0 < t := by rw [ht]; exact exp_pos _
  have ts : t ^ s = r := by
    rw [ht, ← exp_nat_mul, show (s : ℝ) * (log r / s) = log r by field_simp, exp_log h1]
  have t2s : (t ^ 2) ^ s = r ^ 2 := by rw [← pow_mul, mul_comm, pow_mul, ts]
  have t1 : t ≤ 1 := by
    rw [ht]; exact exp_le_one_iff.mpr (div_nonpos_of_nonpos_of_nonneg
      (log_nonpos h1.le r1.le) s0.le)
  have a5 : ρ ≤ t ^ 2 := le_of_pow_le_pow_left₀ (n := s) (by omega) (sq_nonneg t) (by rwa [t2s])
  have a6 : t ^ 2 * ((s : ℝ) + 2) ≤ s :=
    le_of_pow_le_pow_left₀ (n := s) (by omega) s0.le (by rwa [mul_pow, t2s])
  refine ⟨h1, h2, h3, t, t0, t1, ts, by linarith, ?_⟩
  have b1 := phi_le' h1.le r1.le
  have b2 := phi_gain' h1.le h2
  have b3 := div_le_div_of_nonneg_right b1 s0.le
  have b4 : r ^ 2 * (1 / (s : ℝ) + (1 - t ^ 2)) ≤ r ^ 2 * (1 / s + (1 - ρ)) :=
    mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg r)
  have e : (1 + 1 / (s : ℝ)) * phi r = phi r + phi r / s := by ring
  rw [e]; linarith

/-! ## 2. Tables -/

/-- A row `(r0, p0, r1, p1, r2, p2, r3, R)` for one `s`, in units of `10^-8`.  Three longer sides take
`r0` to `r1`, `r2`, `r3`.  `p_i` is a lower bound for `r_i^(2/s)`, `R` an upper bound for
`r3^((s+1)/s)`. -/
abbrev Row := ℕ × ℕ × ℕ × ℕ × ℕ × ℕ × ℕ × ℕ

/-- The rational number behind an entry. -/
def q (n : ℕ) : ℚ := n / 100000000

/-- One longer side. -/
def subOK (s : ℕ) (r ρ r' : ℚ) : Prop := 0 < r ∧ r ≤ r' ∧ r' < 1 ∧ 0 ≤ ρ ∧ ρ ^ s ≤ r ^ 2 ∧
  r ^ 2 * ((s : ℚ) + 2) ^ s ≤ (s : ℚ) ^ s ∧
  (2 * r - 2 * r ^ 2 + 2 / 3 * r ^ 3 + r ^ 4 / 2) / s + r ^ 2 * (1 / s + (1 - ρ)) ≤
    (r' - r) * (4 / (2 + r + r') - (r + r'))

instance (s : ℕ) (r ρ r' : ℚ) : Decidable (subOK s r ρ r') := by unfold subOK; infer_instance

/-- Three longer sides, then one more unit of time. -/
def rowOK (s : ℕ) (a : Row) : Prop :=
  subOK s (q a.1) (q a.2.1) (q a.2.2.1) ∧ subOK s (q a.2.2.1) (q a.2.2.2.1) (q a.2.2.2.2.1) ∧
  subOK s (q a.2.2.2.2.1) (q a.2.2.2.2.2.1) (q a.2.2.2.2.2.2.1) ∧
  q a.2.2.2.2.2.2.1 ^ (s + 1) ≤ q a.2.2.2.2.2.2.2 ^ s ∧ q a.2.2.2.2.2.2.2 ≤ 1

instance (s : ℕ) (a : Row) : Decidable (rowOK s a) := by unfold rowOK; infer_instance

/-- `chk s r l e`: the rows `l` are valid for the times `s, s+1, …`, start at or above `r`, each next
row starts at or above the end of the one before, and the last one ends with `e`. -/
def chk : ℕ → ℕ → List Row → ℕ → Bool
  | _, r, [], e => decide (r = e)
  | s, r, a :: l, e => decide (r ≤ a.1) && decide (rowOK s a) && chk (s + 1) a.2.2.2.2.2.2.2 l e

/-- The first `n` rows start at or above `f`. -/
def flo (f n : ℕ) (l : List Row) : Bool := (l.take n).all fun a => decide (f ≤ a.1)

variable {F : BoxFamily} {L : ℕ}

lemma q_nonneg (n : ℕ) : (0 : ℝ) ≤ ((q n : ℚ) : ℝ) := by unfold q; positivity

lemma q_mono {m n : ℕ} (h : m ≤ n) : ((q m : ℚ) : ℝ) ≤ ((q n : ℚ) : ℝ) := by
  have : (m : ℚ) ≤ n := by exact_mod_cast h
  exact Rat.cast_le.mpr (by unfold q; exact div_le_div_of_nonneg_right this (by norm_num))

lemma stepOK_of_subOK {s : ℕ} (hs : 1 ≤ s) {r ρ r' : ℚ} (h : subOK s r ρ r') :
    StepOK s (r : ℝ) (r' : ℝ) := by
  obtain ⟨h1, h2, h3, h4, h5, h6, h7⟩ := h
  have g5 : ((ρ ^ s : ℚ) : ℝ) ≤ ((r ^ 2 : ℚ) : ℝ) := Rat.cast_le.mpr h5
  have g6 : ((r ^ 2 * ((s : ℚ) + 2) ^ s : ℚ) : ℝ) ≤ (((s : ℚ) ^ s : ℚ) : ℝ) := Rat.cast_le.mpr h6
  have g7 := (Rat.cast_le (K := ℝ)).mpr h7
  push_cast at g5 g6 g7
  exact stepOK_real hs (by exact_mod_cast h1) (by exact_mod_cast h2) (by exact_mod_cast h3)
    (by exact_mod_cast h4) g5 g6 g7

lemma inv_row {s : ℕ} (hL : 1 ≤ L) (hs : L ≤ s) {a : Row} (h : rowOK s a)
    (i : Inv F L s ((q a.1 : ℚ) : ℝ)) : Inv F L (s + 1) ((q a.2.2.2.2.2.2.2 : ℚ) : ℝ) := by
  obtain ⟨h1, h2, h3, h4, h5⟩ := h
  have hs1 := hL.trans hs
  have g4 : ((q a.2.2.2.2.2.2.1 ^ (s + 1) : ℚ) : ℝ) ≤ ((q a.2.2.2.2.2.2.2 ^ s : ℚ) : ℝ) :=
    Rat.cast_le.mpr h4
  push_cast at g4
  exact inv_succ hL hs i (stepOK_of_subOK hs1 h1) (stepOK_of_subOK hs1 h2) (stepOK_of_subOK hs1 h3)
    (q_nonneg _) (by exact_mod_cast h5) g4

lemma row_le_one {s : ℕ} {a : Row} (h : rowOK s a) : ((q a.1 : ℚ) : ℝ) ≤ 1 := by
  exact_mod_cast h.1.2.1.trans h.1.2.2.1.le

theorem run {e : ℕ} (hL : 1 ≤ L) : ∀ (l : List Row) (s r : ℕ), L ≤ s → chk s r l e = true →
    Inv F L s ((q r : ℚ) : ℝ) → Inv F L (s + l.length) ((q e : ℚ) : ℝ)
  | [], s, r, _, h, i => by
    have : r = e := by simpa [chk] using h
    subst this; simpa using i
  | a :: l, s, r, hs, h, i => by
    simp only [chk, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨h1, h2⟩, h3⟩ := h
    have j := run hL l (s + 1) _ (by omega) h3
      (inv_row hL hs h2 (i.mono (q_nonneg _) (q_mono h1) (row_le_one h2)))
    rwa [show s + (a :: l).length = s + 1 + l.length by simp; omega]

/-- **A table serves every starting size `L` with `s ≤ L < s + n`** if its first `n` rows start at
or above `f`. -/
theorem run_from {e f : ℕ} (hL : 1 ≤ L) : ∀ (l : List Row) (n s r : ℕ), n ≤ l.length → s ≤ L →
    L < s + n → flo f n l = true → chk s r l e = true → Inv F L L ((q f : ℚ) : ℝ) →
    Inv F L (s + l.length) ((q e : ℚ) : ℝ)
  | [], n, s, r, hn, h1, h2, _, _, _ => by simp at hn; omega
  | a :: l, 0, s, r, _, h1, h2, _, _, _ => by omega
  | a :: l, n + 1, s, r, hn, h1, h2, hf, h, i => by
    simp only [flo, List.take_succ_cons, List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at hf
    have h' := h
    simp only [chk, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨_, k2⟩, k3⟩ := h
    rw [show s + (a :: l).length = s + 1 + l.length by simp; omega]
    rcases h1.eq_or_lt with g | g
    · subst g
      exact run hL l (s + 1) _ (by omega) k3
        (inv_row hL le_rfl k2 (i.mono (q_nonneg _) (q_mono hf.1) (row_le_one k2)))
    · exact run_from hL l n (s + 1) _ (by simpa using hn) (by omega) (by omega)
        (by unfold flo; exact hf.2) k3 i

end QV.Growth
