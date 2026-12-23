import Mathlib
import LatticeGap.YMThreshold
import LatticeGap.Purity
import LatticeGap.Growth
import LatticeGap.Rows
import LatticeGap.RowsData

/-!
# The thresholds `0.058`, `0.055`, `0.052`, `0.049`, `0.04445`, `0.030` for one box

`F` is an abstract family of partition functions of four-dimensional periodic boxes and
`F.P L = 2 log Z(L;2L,2L,2L) - log Z(2L;2L,2L,2L)`.  `Concl F L s0 m` says: on every transverse box
with sides at least `2L` the second weight is at most `exp(-m)` times the first, and at every time
`n ≥ s0` with `2n` at least the largest side the sum over all higher weights of `(x i / x 0) ^ n` is
at most `exp(-m n)/30`.

| theorem | sizes | `P(L)` at most | `m` | `s0` |
|---|---|---|---|---|
| `one_box_058_large` | `L ≥ 256` | `0.058` | `0.01/L` | `L` |
| `one_box_058` | `L ≥ 20` | `0.058` | `0.01/L` | `L + 300` |
| `one_box_058_17` | `L ≥ 17` | `0.058` | `0.001/L` | `L + 300` |
| `one_box_055` | `L ≥ 64` | `0.055` | `0.03/L` | `L` |
| `one_box_052` | `L ≥ 4` | `0.052` | `0.01/L` | `L + 300` |
| `one_box_049` | `L ≥ 3` | `0.049` | `0.0075/L` | `L + 300` |
| `one_box_two` | `L = 2` | `0.04445` | `0.01/L` | `64` |
| `one_box_030` | `L ≥ 1` | `0.030` | `0.03/L` | `L + 300` |

`double_058`: for `L ≥ 256` the bound `P(L) ≤ 0.058` gives `P(2L) ≤ 0.058`.
-/

namespace QV.Growth

open Real Finset QV.Threshold QV.Threshold.BoxFamily

variable {F : BoxFamily} {L : ℕ}

/-! ## 1. Numbers -/

lemma exp_neg_le {ζ b : ℝ} (h0 : 0 ≤ ζ) (hb : 0 ≤ b)
    (h : 1 ≤ b * ∑ i ∈ range 20, ζ ^ i / (i.factorial : ℝ)) : exp (-ζ) ≤ b := by
  have h2 : 1 ≤ b * exp ζ :=
    h.trans (mul_le_mul_of_nonneg_left (sum_le_exp_of_nonneg h0 20) hb)
  rw [exp_neg, ← one_div, div_le_iff₀ (exp_pos _)]
  exact h2

lemma le_exp_neg {x r : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 8) (hr : 0 ≤ r)
    (h : r * (∑ m ∈ range 10, (x / 8) ^ m / (m.factorial : ℝ) +
      (x / 8) ^ 10 * (((10 : ℕ) : ℝ) + 1) / (((10 : ℕ).factorial : ℝ) * ((10 : ℕ) : ℝ))) ^ 8 ≤ 1) :
    r ≤ exp (-x) := by
  have a := exp_bound' (x := x / 8) (by positivity) (by linarith) (n := 10) (by norm_num)
  have b : exp x = exp (x / 8) ^ 8 := by rw [← exp_nat_mul]; congr 1; push_cast; ring
  have c := pow_le_pow_left₀ (exp_pos (x / 8)).le a 8
  rw [← b] at c
  rw [exp_neg, ← one_div, le_div_iff₀ (exp_pos _)]
  exact (mul_le_mul_of_nonneg_left c hr).trans h

lemma thirty_le {c : ℝ} (h : 3.4015 ≤ c) : 30 ≤ exp c := by
  refine le_trans ?_ (exp_le_exp.mpr h)
  refine le_trans ?_ (sum_le_exp_of_nonneg (by norm_num) 20)
  norm_num [sum_range_succ, Nat.factorial]

lemma P_le_phi {p r : ℝ} (h0 : 0 ≤ r) (h : F.P L ≤ p) (h1 : p ≤ 4 * r / (r + 2) - r ^ 2) :
    F.P L ≤ phi r := (h.trans h1).trans (le_phi h0)

/-! ## 2. From the closed form, and from a table -/

/-- The closed form starts at `s = L`. -/
theorem concl_closed {ζ b C δ x r : ℝ} (D : Data ζ b C) (hC : 3.4015 ≤ 3 * C) (hδ : 0 ≤ δ)
    {L0 : ℕ} (hL0 : 1 ≤ L0) (hL : L0 ≤ L) (h0 : ζ ≤ δ + 3 * C)
    (hx : δ + 3 * C * (1 + 1 / L0) ≤ x) (hr : 0 ≤ r) (hr1 : r ≤ exp (-x)) (h : F.P L ≤ phi r) :
    Concl F L L (δ / L) := by
  have p0 : (0 : ℝ) < L0 := by exact_mod_cast hL0
  have p1 : (L0 : ℝ) ≤ L := by exact_mod_cast hL
  have e : δ / L * L = δ := div_mul_cancel₀ _ (p0.trans_le p1).ne'
  have hL1 := hL0.trans hL
  refine concl_of_start D (thirty_le hC) (div_nonneg hδ (p0.trans_le p1).le) hL1 le_rfl
    (by rw [e]; exact h0) hr (hr1.trans ?_) (inv_base hL1 h)
  rw [e]
  refine exp_le_exp.mpr (neg_le_neg (le_trans ?_ hx))
  have h2 : 1 / (L : ℝ) ≤ 1 / L0 := one_div_le_one_div_of_le p0 p1
  have h3 := mul_le_mul_of_nonneg_left h2 (show 0 ≤ 3 * C by linarith)
  linarith

/-- The closed form starts at the end of a table. -/
theorem concl_table {l : List Row} {n s r e f s1 : ℕ} {ζ b C x m : ℝ} (hs : 1 ≤ s)
    (hf : flo f n l = true) (hc : chk s r l e = true) (hn : n ≤ l.length) (hs1 : s + l.length = s1)
    (D : Data ζ b C) (hC : 3.4015 ≤ 3 * C) (hm : 0 ≤ m) (h0 : ζ ≤ m * s1 + 3 * C)
    (hx : m * s1 + 3 * C * (1 + 1 / s1) ≤ x) (he : ((q e : ℚ) : ℝ) ≤ exp (-x))
    (h1 : s ≤ L) (h2 : L < s + n) (hP : F.P L ≤ phi ((q f : ℚ) : ℝ)) : Concl F L s1 m := by
  have hL := hs.trans h1
  have i := run_from hL l n s r hn h1 h2 hf hc (inv_base hL hP)
  rw [hs1] at i
  exact concl_of_start D (thirty_le hC) hm hL (by omega) h0 (q_nonneg _)
    (he.trans (exp_le_exp.mpr (neg_le_neg hx))) i

/-! ## 3. The tables and the constants -/

lemma chkA : chk 1 1524000 tabA 1634324 = true := by decide +kernel
lemma chkT2 : chk 2 2274000 tabT2 2292418 = true := by decide +kernel
lemma chkB3 : chk 3 2514000 tabB 2592088 = true := by decide +kernel
lemma chkB4 : chk 4 2671000 tabB.tail 2592088 = true := by decide +kernel
lemma chkC17 : chk 17 2990000 tabC17 2987466 = true := by decide +kernel
lemma chkC20 : chk 20 2990000 tabC20 2820215 = true := by decide +kernel
lemma chkC60 : chk 60 2990000 tabC60 2938002 = true := by decide +kernel
lemma chkC120 : chk 120 2990000 tabC120 2973633 = true := by decide +kernel
lemma chkC204 : chk 204 2990000 tabC204 2989642 = true := by decide +kernel

/-- Proves `Data ζ b C` for explicit numbers. -/
lemma data_of {ζ b C : ℝ} (h1 : 3 / 2 ≤ ζ) (h2 : 0 ≤ b) (h3 : b ≤ 1 / 3) (h4 : 0 ≤ C)
    (h5 : 1 ≤ b * ∑ i ∈ range 20, ζ ^ i / (i.factorial : ℝ))
    (h6 : 2 - b + 3 / 2 * b ^ 2 + 2 * b * ζ ≤ C * (2 / (1 + b) - 2 * b)) : Data ζ b C :=
  ⟨h1, exp_neg_le (by linarith) h2 h5, h3, h4, h6⟩

lemma D58 : Data 3.4901 0.0305 (3.4855 / 3) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma D55 : Data 3.5066 0.03 (3.479 / 3) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma DA : Data (391149 / 100000) (5003 / 250000) (566917 / 500000) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma DT2 : Data (372149 / 100000) (24199 / 1000000) (566917 / 500000) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma DB : Data (354291 / 100000) (28931 / 1000000) (1154527 / 1000000) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma DC17 : Data (349799 / 100000) (1513 / 50000) (232123 / 200000) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma DC20 : Data (88697 / 25000) (28787 / 1000000) (144233 / 125000) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma DC60 : Data (350849 / 100000) (3743 / 125000) (115917 / 100000) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma DC120 : Data (70011 / 20000) (15091 / 500000) (580129 / 500000) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]
lemma DC204 : Data (349501 / 100000) (607 / 20000) (580513 / 500000) := by
  apply data_of <;> norm_num [sum_range_succ, Nat.factorial]

/-! ## 4. The theorems -/

/-- **`P(L) ≤ 0.058` at one `L ≥ 256`.** -/
theorem one_box_058_large (hL : 256 ≤ L) (h : F.P L ≤ 0.058) : Concl F L L (0.01 / L) := by
  refine concl_closed (x := 3.50912) (r := 0.0299) D58 (by norm_num) (by norm_num) (L0 := 256)
    (by norm_num) hL (by norm_num) (by norm_num) (by norm_num) ?_
    (P_le_phi (by norm_num) h (by norm_num))
  apply le_exp_neg <;> norm_num [sum_range_succ, Nat.factorial]

/-- **`P(L) ≤ 0.055` at one `L ≥ 64`.** -/
theorem one_box_055 (hL : 64 ≤ L) (h : F.P L ≤ 0.055) : Concl F L L (0.03 / L) := by
  refine concl_closed (x := 3.56336) (r := 0.0283) D55 (by norm_num) (by norm_num) (L0 := 64)
    (by norm_num) hL (by norm_num) (by norm_num) (by norm_num) ?_
    (P_le_phi (by norm_num) h (by norm_num))
  apply le_exp_neg <;> norm_num [sum_range_succ, Nat.factorial]

lemma large_052 (hL : 28 ≤ L) (h : F.P L ≤ 0.052) : Concl F L L (0.01 / L) := by
  refine concl_closed (x := 3.61999) (r := 0.02671) D58 (by norm_num) (by norm_num) (L0 := 28)
    (by norm_num) hL (by norm_num) (by norm_num) (by norm_num) ?_
    (P_le_phi (by norm_num) h (by norm_num))
  apply le_exp_neg <;> norm_num [sum_range_succ, Nat.factorial]

lemma large_030 (hL : 6 ≤ L) (h : F.P L ≤ 0.030) : Concl F L L (0.03 / L) := by
  refine concl_closed (x := 4.09642) (r := 0.01524) D58 (by norm_num) (by norm_num) (L0 := 6)
    (by norm_num) hL (by norm_num) (by norm_num) (by norm_num) ?_
    (P_le_phi (by norm_num) h (by norm_num))
  apply le_exp_neg <;> norm_num [sum_range_succ, Nat.factorial]

/-- `δ/L ≤ m` for `L ≥ L0` with `δ ≤ m L0`. -/
lemma rate_le {δ m : ℝ} {L0 : ℕ} (hL0 : 1 ≤ L0) (hL : L0 ≤ L) (hm : 0 ≤ m) (h : δ ≤ m * L0) :
    δ / L ≤ m := by
  have p0 : (0 : ℝ) < L0 := by exact_mod_cast hL0
  have p1 : (L0 : ℝ) ≤ L := by exact_mod_cast hL
  rw [div_le_iff₀ (p0.trans_le p1)]
  exact h.trans (mul_le_mul_of_nonneg_left p1 hm)

/-- **`P(L) ≤ 0.030` at one `L ≥ 1`.** -/
theorem one_box_030 (hL : 1 ≤ L) (h : F.P L ≤ 0.030) : Concl F L (L + 300) (0.03 / L) := by
  rcases le_or_gt 6 L with g | g
  · exact (large_030 g h).mono hL (by omega) le_rfl
  · have := concl_table (F := F) (L := L) (n := 5) (f := 1524000) (s1 := 17) (x := 4.11160)
      (m := 0.03) le_rfl (by decide +kernel) chkA (by decide +kernel) (by decide +kernel) DA
      (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by apply le_exp_neg <;> norm_num [q, sum_range_succ, Nat.factorial]) hL (by omega)
      (P_le_phi (q_nonneg _) h (by norm_num [q]))
    exact this.mono hL (by omega) (rate_le le_rfl hL (by norm_num) (by norm_num))

/-- **`P(2) ≤ 0.04445` at `L = 2`**, transverse sides at least `4`. -/
theorem one_box_two (h : F.P 2 ≤ 0.04445) : Concl F 2 64 0.005 :=
  concl_table (F := F) (L := 2) (n := 1) (f := 2274000) (s1 := 64) (x := 3.77466)
    (m := 0.005) (by norm_num) (by decide +kernel) chkT2 (by decide +kernel) (by decide +kernel) DT2
    (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by apply le_exp_neg <;> norm_num [q, sum_range_succ, Nat.factorial]) le_rfl (by omega)
    (P_le_phi (q_nonneg _) h (by norm_num [q]))

/-- **`P(L) ≤ 0.052` at one `L ≥ 4`.** -/
theorem one_box_052 (hL : 4 ≤ L) (h : F.P L ≤ 0.052) : Concl F L (L + 300) (0.01 / L) := by
  have hL1 : 1 ≤ L := by omega
  rcases le_or_gt 28 L with g | g
  · exact (large_052 g h).mono hL1 (by omega) le_rfl
  · have := concl_table (F := F) (L := L) (n := 24) (f := 2671000) (s1 := 32) (x := 3.65183)
      (m := 0.0025) (by norm_num) (by decide +kernel) chkB4 (by decide +kernel) (by decide +kernel)
      DB (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by apply le_exp_neg <;> norm_num [q, sum_range_succ, Nat.factorial]) hL (by omega)
      (P_le_phi (q_nonneg _) h (by norm_num [q]))
    exact this.mono hL1 (by omega) (rate_le (by norm_num) hL (by norm_num) (by norm_num))

/-- **`P(L) ≤ 0.049` at one `L ≥ 3`.** -/
theorem one_box_049 (hL : 3 ≤ L) (h : F.P L ≤ 0.049) : Concl F L (L + 300) (0.0075 / L) := by
  have hL1 : 1 ≤ L := by omega
  rcases le_or_gt 28 L with g | g
  · exact (large_052 g (h.trans (by norm_num))).mono hL1 (by omega)
      (div_le_div_of_nonneg_right (by norm_num) (Nat.cast_nonneg _))
  · have := concl_table (F := F) (L := L) (n := 25) (f := 2514000) (s1 := 32) (x := 3.65183)
      (m := 0.0025) (by norm_num) (by decide +kernel) chkB3 (by decide +kernel) (by decide +kernel)
      DB (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by apply le_exp_neg <;> norm_num [q, sum_range_succ, Nat.factorial]) hL (by omega)
      (P_le_phi (q_nonneg _) h (by norm_num [q]))
    exact this.mono hL1 (by omega) (rate_le (by norm_num) hL (by norm_num) (by norm_num))

/-- **`P(L) ≤ 0.058` at one `L ≥ 20`.** -/
theorem one_box_058 (hL : 20 ≤ L) (h : F.P L ≤ 0.058) : Concl F L (L + 300) (0.01 / L) := by
  have hL1 : 1 ≤ L := by omega
  have hP : F.P L ≤ phi ((q 2990000 : ℚ) : ℝ) := P_le_phi (q_nonneg _) h (by norm_num [q])
  rcases le_or_gt 256 L with g | g
  · exact (one_box_058_large g h).mono hL1 (by omega) le_rfl
  rcases le_or_gt 204 L with g1 | g1
  · have := concl_table (F := F) (L := L) (n := 52) (f := 2990000) (s1 := 256) (x := 3.50924)
      (m := 1 / 20400) (by norm_num) (by decide +kernel) chkC204 (by decide +kernel)
      (by decide +kernel) DC204 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by apply le_exp_neg <;> norm_num [q, sum_range_succ, Nat.factorial]) g1 (by omega) hP
    exact this.mono hL1 (by omega) (rate_le (by norm_num) g1 (by norm_num) (by norm_num))
  rcases le_or_gt 120 L with g2 | g2
  · have := concl_table (F := F) (L := L) (n := 84) (f := 2990000) (s1 := 239) (x := 3.51526)
      (m := 1 / 12000) (by norm_num) (by decide +kernel) chkC120 (by decide +kernel)
      (by decide +kernel) DC120 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by apply le_exp_neg <;> norm_num [q, sum_range_succ, Nat.factorial]) g2 (by omega) hP
    exact this.mono hL1 (by omega) (rate_le (by norm_num) g2 (by norm_num) (by norm_num))
  rcases le_or_gt 60 L with g3 | g3
  · have := concl_table (F := F) (L := L) (n := 60) (f := 2990000) (s1 := 187) (x := 3.52728)
      (m := 1 / 6000) (by norm_num) (by decide +kernel) chkC60 (by decide +kernel)
      (by decide +kernel) DC60 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by apply le_exp_neg <;> norm_num [q, sum_range_succ, Nat.factorial]) g3 (by omega) hP
    exact this.mono hL1 (by omega) (rate_le (by norm_num) g3 (by norm_num) (by norm_num))
  · have := concl_table (F := F) (L := L) (n := 40) (f := 2990000) (s1 := 173) (x := 3.56811)
      (m := 1 / 2000) (by norm_num) (by decide +kernel) chkC20 (by decide +kernel)
      (by decide +kernel) DC20 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by apply le_exp_neg <;> norm_num [q, sum_range_succ, Nat.factorial]) hL (by omega) hP
    exact this.mono hL1 (by omega) (rate_le (by norm_num) hL (by norm_num) (by norm_num))

/-- **`P(L) ≤ 0.058` at one `L ≥ 17`**, with a smaller rate. -/
theorem one_box_058_17 (hL : 17 ≤ L) (h : F.P L ≤ 0.058) :
    Concl F L (L + 300) (0.001 / L) := by
  have hL1 : 1 ≤ L := by omega
  rcases le_or_gt 20 L with g | g
  · exact (one_box_058 g h).mono hL1 le_rfl
      (div_le_div_of_nonneg_right (by norm_num) (Nat.cast_nonneg _))
  · have := concl_table (F := F) (L := L) (n := 3) (f := 2990000) (s1 := 276) (x := 3.510697)
      (m := 1 / 17000) (by norm_num) (by decide +kernel) chkC17 (by decide +kernel)
      (by decide +kernel) DC17 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by apply le_exp_neg <;> norm_num [q, sum_range_succ, Nat.factorial]) hL (by omega)
      (P_le_phi (q_nonneg _) h (by norm_num [q]))
    exact this.mono hL1 (by omega) (rate_le (by norm_num) hL (by norm_num) (by norm_num))

/-- **Doubling keeps the test**: for `L ≥ 256`, `P(L) ≤ 0.058` gives `P(2L) ≤ 0.058`. -/
theorem double_058 (hL : 256 ≤ L) (h : F.P L ≤ 0.058) : F.P (2 * L) ≤ 0.058 := by
  have hL1 : 1 ≤ L := by omega
  have p1 : (256 : ℝ) ≤ L := by exact_mod_cast hL
  have p0 : (0 : ℝ) < L := by linarith
  obtain ⟨y, hy⟩ : ∃ y, y = 1 / (L : ℝ) := ⟨_, rfl⟩
  have y1 : y ≤ 1 / 256 := by rw [hy]; exact one_div_le_one_div_of_le (by norm_num) p1
  obtain ⟨d, hd⟩ : ∃ d, d = 3.5098 - 3.4855 * (1 + y) := ⟨_, rfl⟩
  have d0 : 0 ≤ d := by rw [hd]; linarith
  have e : d / L * L = d := div_mul_cancel₀ _ p0.ne'
  have r1 : (0.0299 : ℝ) ≤ exp (-3.5098) := by
    apply le_exp_neg <;> norm_num [sum_range_succ, Nat.factorial]
  have e3 : (3 : ℝ) * (3.4855 / 3) = 3.4855 := by norm_num
  have i := closed (F := F) (m := d / L) D58 (div_nonneg d0 p0.le) hL1 le_rfl
    (by rw [e, e3, hd]; linarith)
    ((inv_base hL1 (P_le_phi (r := 0.0299) (by norm_num) h (by norm_num))).mono (by norm_num)
      (r1.trans (exp_le_exp.mpr (by rw [e, e3, ← hy, hd]; linarith)))
      (exp_le_one_iff.mpr (by
        rw [e, e3]
        have : 0 ≤ 3.4855 * (1 + 1 / (L : ℝ)) := by positivity
        linarith)))
    (2 * L) (by omega)
  have e4 : -(d / L * ((2 * L : ℕ) : ℝ) + 3 * (3.4855 / 3) * (1 + 1 / ((2 * L : ℕ) : ℝ))) =
      -(2 * d + 3.4855 * (1 + y / 2)) := by
    rw [hy, e3]; push_cast; field_simp
  rw [e4] at i
  have r2 : exp (-(2 * d + 3.4855 * (1 + y / 2))) ≤ 0.0298 := by
    refine le_trans (exp_le_exp.mpr ?_) (exp_neg_le (ζ := 3.5136) (by norm_num) (by norm_num)
      (by norm_num [sum_range_succ, Nat.factorial]))
    rw [hd]; linarith
  have j := i (fun _ => 2 * (2 * L)) (fun _ => by omega) (fun _ => le_rfl)
  have e5 : (![2 * (2 * L), 2 * (2 * L), 2 * (2 * L)] : Fin 3 → ℕ) = fun _ => 2 * (2 * L) := by
    funext j; fin_cases j <;> rfl
  rw [pur_eq (by omega) fun _ => show 1 ≤ 2 * (2 * L) by omega, ← e5] at j
  refine le_trans j (((phi_mono (exp_pos _).le r2 (by norm_num)).trans
    (phi_le (by norm_num) (by norm_num))).trans (by norm_num))

/-! ## 5. Where the method stops: the starting inequality is false for the two planted variants -/

/-- With the constants of `one_box_058_large` the value `0.07` is not reached. -/
theorem start_070_false : ¬ (0.07 : ℝ) ≤ phi (exp (-(0.01 + 3.4855 * (1 + 1 / 256)))) := by
  have h : exp (-(0.01 + 3.4855 * (1 + 1 / 256) : ℝ)) ≤ 0.03 :=
    exp_neg_le (by norm_num) (by norm_num) (by norm_num [sum_range_succ, Nat.factorial])
  have := (phi_mono (exp_pos _).le h (by norm_num)).trans (phi_le (by norm_num) (by norm_num))
  intro g
  have := g.trans this
  norm_num at this

/-- At `L = 1` the closed form does not start from `0.058`. -/
theorem start_one_false : ¬ (0.058 : ℝ) ≤ phi (exp (-(0.01 + 3.4855 * (1 + 1 / 1)))) := by
  have h : exp (-(0.01 + 3.4855 * (1 + 1 / 1) : ℝ)) ≤ 0.01 :=
    exp_neg_le (by norm_num) (by norm_num) (by norm_num [sum_range_succ, Nat.factorial])
  have := (phi_mono (exp_pos _).le h (by norm_num)).trans (phi_le (by norm_num) (by norm_num))
  intro g
  have := g.trans this
  norm_num at this

end QV.Growth
