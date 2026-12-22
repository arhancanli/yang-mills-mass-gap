import Mathlib

/-!
# From one transport statement to a box of size `C exp (b/κ)` at every coupling

`P T b` is a number attached to a box of size `T` at coupling `b`; the box *passes* at `b` if
`P T b ≤ 1/46`.  This file is pure bookkeeping for an arbitrary function `P : ℕ → ℝ → ℝ`.
The Wilson theory is put in in `YMLadder.lean`, where `P` is computed from the partition function
and `FreeDoubling` and the base range `[0, 1/(8832 T0⁴)]` are proved.  The transport statements, the
chains and the base windows of length `κ log 2` in section 3 remain hypotheses.

* `Transport P κ b0 T0`: if the box `T = 2^j T0` passes at `b ≥ b0`, then the box `2T` passes
  at `b + κ log 2`.
* `RangeTransport P κ b0 T0`: if `T = 2^j T0` passes at all couplings in `[0, b]`, `b ≥ b0`, then
  `2T` passes at all couplings in `(b, b + κ log 2]`.  In words: doubling the box extends the range
  of couplings on which it passes by at least `κ log 2`.

* `OrbitTransport P κ B M T0`: the pointwise form at the size `2^j T0` for
  `B - κ log 2 < b ≤ B + j κ log 2`, and only up to the coupling `M`.  This contains the orbits that
  start in the last window `(B - κ log 2, B]` of a base range `[0, B]`.

**Which couplings are reached.**  A step of the pointwise form moves the coupling by exactly
`κ log 2`.  From a base box that passes on a set `A` it reaches only `A + n κ log 2`:

* from one base coupling `c`, the couplings `c + n κ log 2` (`passes_on_orbit`);
* all couplings `b ≥ b0` if the base box passes on a window `[b0, b0 + κ log 2]`
  (`passes_of_transport`, `passes_of_orbitTransport`), which is then a second hypothesis.  A shorter
  window is not enough in general (`LadderBox.point_base_insufficient`).

The range form reaches all `b ≥ 0` from a base range `[0, b0]` of any length (`passes_boxSize`).
It follows from the pointwise form one step above `b0` (`rangeTransport_of_transport`).
-/

namespace QV.Ladder

open Real Set

noncomputable section

/-! ## 1. The statements -/

/-- **Transport, pointwise form.**  Doubling the box pays for a rise `κ log 2` of the coupling. -/
def Transport (P : ℕ → ℝ → ℝ) (κ b0 : ℝ) (T0 : ℕ) : Prop :=
  ∀ (j : ℕ) (b : ℝ), b0 ≤ b →
    P (2 ^ j * T0) b ≤ 1 / 46 → P (2 ^ (j + 1) * T0) (b + κ * log 2) ≤ 1 / 46

/-- **Transport, range form.**  If the box `2^j T0` passes on all of `[0, b]`, then the box of
twice the size passes on `(b, b + κ log 2]`. -/
def RangeTransport (P : ℕ → ℝ → ℝ) (κ b0 : ℝ) (T0 : ℕ) : Prop :=
  ∀ (j : ℕ) (b : ℝ), b0 ≤ b → (∀ b' ∈ Icc 0 b, P (2 ^ j * T0) b' ≤ 1 / 46) →
    ∀ b' ∈ Ioc b (b + κ * log 2), P (2 ^ (j + 1) * T0) b' ≤ 1 / 46

/-- **Transport on the orbits of a base range `[0, B]`, up to the coupling `M`.**  The pointwise form
for the couplings `B - κ log 2 < b ≤ B + j κ log 2` at the size `2^j T0`, as long as
`b + κ log 2 ≤ M`.  The range of `b` starts one step below `B`, otherwise the first step from the
base box would be missing. -/
def OrbitTransport (P : ℕ → ℝ → ℝ) (κ B M : ℝ) (T0 : ℕ) : Prop :=
  ∀ (j : ℕ) (b : ℝ), B - κ * log 2 < b → b ≤ B + j * (κ * log 2) → b + κ * log 2 ≤ M →
    P (2 ^ j * T0) b ≤ 1 / 46 → P (2 ^ (j + 1) * T0) (b + κ * log 2) ≤ 1 / 46

/-- Doubling the box at a fixed coupling.  For the Wilson theory this is a theorem. -/
def FreeDoubling (P : ℕ → ℝ → ℝ) : Prop :=
  ∀ (T : ℕ) (b : ℝ), 1 ≤ T → 0 ≤ b → P T b ≤ 1 / 46 → P (2 * T) b ≤ 1 / 46

variable {P : ℕ → ℝ → ℝ} {κ b0 b : ℝ} {T0 : ℕ}

/-- The pointwise form implies the range form, from one step above `b0` on. -/
theorem rangeTransport_of_transport (h0 : 0 ≤ b0) (H : Transport P κ b0 T0) :
    RangeTransport P κ (b0 + κ * log 2) T0 := by
  intro j b hb h b' hb'
  have h1 := H j (b' - κ * log 2) (by linarith [hb'.1])
    (h _ ⟨by linarith [hb'.1], by linarith [hb'.2]⟩)
  rwa [sub_add_cancel] at h1

/-! ## 2. The range form -/

/-- After `n` doublings the box passes on `[0, b0 + n κ log 2]`. -/
theorem passes_range (hT0 : 1 ≤ T0) (hκ : 0 ≤ κ) (free : FreeDoubling P)
    (base : ∀ b ∈ Icc 0 b0, P T0 b ≤ 1 / 46) (H : RangeTransport P κ b0 T0) (n : ℕ) :
    ∀ b ∈ Icc 0 (b0 + n * (κ * log 2)), P (2 ^ n * T0) b ≤ 1 / 46 := by
  have hl : 0 ≤ κ * log 2 := mul_nonneg hκ (log_nonneg one_le_two)
  induction n with
  | zero => intro b hb; simpa using base b (by simpa using hb)
  | succ n ih =>
    intro b hb
    by_cases h : b ≤ b0 + n * (κ * log 2)
    · rw [show 2 ^ (n + 1) * T0 = 2 * (2 ^ n * T0) by ring]
      exact free _ b (Nat.mul_pos (by positivity) hT0) hb.1 (ih b ⟨hb.1, h⟩)
    · refine H n _ ?_ ih b ⟨not_le.mp h, ?_⟩
      · have := mul_nonneg (Nat.cast_nonneg (α := ℝ) n) hl
        linarith
      · have := hb.2
        push_cast at this
        linarith

/-- The size of the box used at the coupling `b`: `T0` doubled `⌈b / (κ log 2)⌉` times. -/
def boxSize (κ : ℝ) (T0 : ℕ) (b : ℝ) : ℕ := 2 ^ ⌈b / (κ * log 2)⌉₊ * T0

lemma one_le_boxSize (hT0 : 1 ≤ T0) : 1 ≤ boxSize κ T0 b := Nat.mul_pos (by positivity) hT0

/-- `n ≤ b/(κ log 2) + c` doublings multiply the size by at most `2^c exp (b/κ)`. -/
lemma two_pow_le (hκ : 0 < κ) {n c : ℕ} (h : (n : ℝ) ≤ b / (κ * log 2) + c) :
    (2 : ℝ) ^ n ≤ 2 ^ c * exp (b / κ) := by
  have hl : 0 < log 2 := log_pos one_lt_two
  have e : ∀ m : ℕ, exp (m * log 2) = 2 ^ m := fun m => by
    rw [exp_nat_mul, exp_log two_pos]
  have h1 : (n : ℝ) * log 2 ≤ c * log 2 + b / κ := by
    calc (n : ℝ) * log 2 ≤ (b / (κ * log 2) + c) * log 2 := mul_le_mul_of_nonneg_right h hl.le
      _ = c * log 2 + b / κ := by field_simp; ring
  calc (2 : ℝ) ^ n = exp (n * log 2) := (e n).symm
    _ ≤ exp (c * log 2 + b / κ) := exp_le_exp.mpr h1
    _ = 2 ^ c * exp (b / κ) := by rw [exp_add, e]

/-- The size grows at most like `exp (b/κ)`. -/
theorem boxSize_le (hκ : 0 < κ) (hb : 0 ≤ b) : (boxSize κ T0 b : ℝ) ≤ 2 * T0 * exp (b / κ) := by
  have hl : 0 < κ * log 2 := mul_pos hκ (log_pos one_lt_two)
  have h := two_pow_le (b := b) (c := 1) hκ
    (by simpa using (Nat.ceil_lt_add_one (div_nonneg hb hl.le)).le)
  unfold boxSize
  push_cast
  calc _ ≤ 2 ^ 1 * exp (b / κ) * (T0 : ℝ) := mul_le_mul_of_nonneg_right h (Nat.cast_nonneg _)
    _ = _ := by ring

/-- **The ladder.**  Range transport and a base box that passes on `[0, b0]` (any `b0 ≥ 0`, however
small) give a passing box of size at most `2 T0 exp (b/κ)` at every coupling `b ≥ 0`. -/
theorem passes_boxSize (hT0 : 1 ≤ T0) (hκ : 0 < κ) (h0 : 0 ≤ b0) (free : FreeDoubling P)
    (base : ∀ b ∈ Icc 0 b0, P T0 b ≤ 1 / 46) (H : RangeTransport P κ b0 T0) (hb : 0 ≤ b) :
    P (boxSize κ T0 b) b ≤ 1 / 46 := by
  have hl : 0 < κ * log 2 := mul_pos hκ (log_pos one_lt_two)
  refine passes_range hT0 hκ.le free base H _ b ⟨hb, ?_⟩
  have h := (div_le_iff₀ hl).mp (Nat.le_ceil (b / (κ * log 2)))
  linarith

/-! ## 3. The pointwise form

Here the base box has to pass on a whole window of length `κ log 2`.
`LadderBox.point_base_insufficient` shows that this cannot be dropped. -/

/-- **One orbit.**  If the base box passes at the coupling `c ≥ b0`, pointwise transport gives a
passing box at the couplings `c + n κ log 2`, `n = 0, 1, 2, …`, and at no others. -/
theorem passes_on_orbit (hκ : 0 ≤ κ) {c : ℝ} (hc : b0 ≤ c) (base : P T0 c ≤ 1 / 46)
    (H : Transport P κ b0 T0) (n : ℕ) : P (2 ^ n * T0) (c + n * (κ * log 2)) ≤ 1 / 46 := by
  have hl : 0 ≤ κ * log 2 := mul_nonneg hκ (log_nonneg one_le_two)
  induction n with
  | zero => simpa using base
  | succ n ih =>
    have h := H n _ (by have := mul_nonneg (Nat.cast_nonneg (α := ℝ) n) hl; linarith) ih
    convert h using 2
    push_cast; ring

/-- **All couplings `b ≥ b0`**, if the base box passes on the window `[b0, b0 + κ log 2]`. -/
theorem passes_of_transport (hκ : 0 < κ)
    (base : ∀ b ∈ Icc b0 (b0 + κ * log 2), P T0 b ≤ 1 / 46) (H : Transport P κ b0 T0)
    (hb : b0 ≤ b) :
    ∃ n : ℕ, P (2 ^ n * T0) b ≤ 1 / 46 ∧
      ((2 ^ n * T0 : ℕ) : ℝ) ≤ T0 * exp ((b - b0) / κ) := by
  have hl : 0 < κ * log 2 := mul_pos hκ (log_pos one_lt_two)
  have h2 : 0 ≤ (b - b0) / (κ * log 2) := div_nonneg (sub_nonneg.mpr hb) hl.le
  have h3 := (le_div_iff₀ hl).mp (Nat.floor_le h2)
  have h4 := (div_lt_iff₀ hl).mp (Nat.lt_floor_add_one ((b - b0) / (κ * log 2)))
  refine ⟨⌊(b - b0) / (κ * log 2)⌋₊, ?_, ?_⟩
  · have h := passes_on_orbit (c := b - ⌊(b - b0) / (κ * log 2)⌋₊ * (κ * log 2)) hκ.le
      (by linarith) (base _ ⟨by linarith, by linarith⟩) H ⌊(b - b0) / (κ * log 2)⌋₊
    rwa [sub_add_cancel] at h
  · have h := two_pow_le (b := b - b0) (c := 0) hκ (by simpa using Nat.floor_le h2)
    push_cast
    calc _ ≤ 2 ^ 0 * exp ((b - b0) / κ) * (T0 : ℝ) :=
          mul_le_mul_of_nonneg_right h (Nat.cast_nonneg _)
      _ = _ := by ring

/-- **What transport on the orbits is.**  Let the base box pass on `[0, B]` with `B ≥ κ log 2`.  Then
transport on the orbits up to `M` holds if and only if, for every `j`, the box `2^j T0` passes on
the whole range `[0, min (B + j κ log 2) M]`.  So it is a bound on the length at every coupling up
to `M`, with one prefactor, and not only at the end point `M`. -/
theorem orbitTransport_iff {B M : ℝ} (hT0 : 1 ≤ T0) (hκ : 0 ≤ κ) (hB : κ * log 2 ≤ B)
    (free : FreeDoubling P) (base : ∀ b ∈ Icc 0 B, P T0 b ≤ 1 / 46) :
    OrbitTransport P κ B M T0 ↔
      ∀ j : ℕ, ∀ b ∈ Icc 0 (min (B + j * (κ * log 2)) M), P (2 ^ j * T0) b ≤ 1 / 46 := by
  have hl : 0 ≤ κ * log 2 := mul_nonneg hκ (log_nonneg one_le_two)
  constructor
  · intro H j
    induction j with
    | zero =>
      intro b hb
      simpa using base b ⟨hb.1, by simpa using hb.2.trans (min_le_left _ _)⟩
    | succ j ih =>
      intro b hb
      have h1 := hb.2.trans (min_le_left _ _)
      have h2 := hb.2.trans (min_le_right _ _)
      have h3 := mul_nonneg (Nat.cast_nonneg (α := ℝ) j) hl
      push_cast at h1
      by_cases h : b ≤ B + j * (κ * log 2)
      · rw [show 2 ^ (j + 1) * T0 = 2 * (2 ^ j * T0) by ring]
        exact free _ b (Nat.mul_pos (by positivity) hT0) hb.1 (ih b ⟨hb.1, le_min h h2⟩)
      · have h4 := H j (b - κ * log 2) (by linarith) (by linarith) (by linarith)
          (ih _ ⟨by linarith, le_min (by linarith) (by linarith)⟩)
        rwa [sub_add_cancel] at h4
  · intro H j b h1 h2 h3 _
    refine H (j + 1) _ ⟨by linarith, le_min ?_ h3⟩
    push_cast; linarith

/-- **All couplings `0 ≤ b ≤ M`** from transport on the orbits of a base range `[0, B]`,
`B ≥ κ log 2`. -/
theorem passes_of_orbitTransport {B M : ℝ} (hT0 : 1 ≤ T0) (hκ : 0 < κ) (hB : κ * log 2 ≤ B)
    (free : FreeDoubling P) (base : ∀ b ∈ Icc 0 B, P T0 b ≤ 1 / 46)
    (H : OrbitTransport P κ B M T0) (hb : 0 ≤ b) (hM : b ≤ M) :
    P (boxSize κ T0 b) b ≤ 1 / 46 := by
  have hl : 0 < κ * log 2 := mul_pos hκ (log_pos one_lt_two)
  refine (orbitTransport_iff hT0 hκ.le hB free base).mp H _ b ⟨hb, le_min ?_ hM⟩
  have h := (div_le_iff₀ hl).mp (Nat.le_ceil (b / (κ * log 2)))
  linarith

/-! ## 4. Chains: only the average rise of the coupling matters -/

/-- A chain of `n` steps ending at the coupling `b`: couplings `c 0, …, c n = b`, the first one in
the base range `[0, b0]`, such that smallness is carried from `(2^j T0, c j)` to
`(2^(j+1) T0, c (j+1))`.  Nothing is asked of the single rises `c (j+1) - c j`. -/
def Chain (P : ℕ → ℝ → ℝ) (b0 : ℝ) (T0 n : ℕ) (b : ℝ) : Prop :=
  ∃ c : ℕ → ℝ, c 0 ∈ Icc 0 b0 ∧ c n = b ∧ ∀ j < n,
    P (2 ^ j * T0) (c j) ≤ 1 / 46 → P (2 ^ (j + 1) * T0) (c (j + 1)) ≤ 1 / 46

theorem Chain.passes (base : ∀ b ∈ Icc 0 b0, P T0 b ≤ 1 / 46) {n : ℕ} (h : Chain P b0 T0 n b) :
    P (2 ^ n * T0) b ≤ 1 / 46 := by
  obtain ⟨c, h0, hn, h⟩ := h
  have h1 : ∀ j ≤ n, P (2 ^ j * T0) (c j) ≤ 1 / 46 := by
    intro j
    induction j with
    | zero => intro _; simpa using base _ h0
    | succ j ih => intro hj; exact h j (by omega) (ih (by omega))
  rw [← hn]; exact h1 n le_rfl

/-- **Averaged transport.**  If every coupling `b ≥ 0` ends a chain of at most
`b/(κ log 2) + c` steps, there is a passing box of size at most `2^c T0 exp (b/κ)`. -/
theorem passes_of_chains (hκ : 0 < κ) (c : ℕ) (base : ∀ b ∈ Icc 0 b0, P T0 b ≤ 1 / 46)
    (H : ∀ b, 0 ≤ b → ∃ n : ℕ, (n : ℝ) ≤ b / (κ * log 2) + c ∧ Chain P b0 T0 n b) (hb : 0 ≤ b) :
    ∃ n : ℕ, P (2 ^ n * T0) b ≤ 1 / 46 ∧
      ((2 ^ n * T0 : ℕ) : ℝ) ≤ 2 ^ c * T0 * exp (b / κ) := by
  obtain ⟨n, hn, h⟩ := H b hb
  refine ⟨n, h.passes base, ?_⟩
  push_cast
  calc _ ≤ 2 ^ c * exp (b / κ) * (T0 : ℝ) :=
        mul_le_mul_of_nonneg_right (two_pow_le hκ hn) (Nat.cast_nonneg _)
    _ = _ := by ring

/-- **What the chain form is worth.**  For `n ≥ 1` a chain of `n` steps ending at `b` exists
exactly when the box `2^n T0` passes at `b`.  So the averaged form is a reformulation of the
length bound itself, not a weaker hypothesis that implies it. -/
theorem chain_iff (h0 : 0 ≤ b0) (base : ∀ b ∈ Icc 0 b0, P T0 b ≤ 1 / 46)
    (free0 : ∀ j : ℕ, P (2 ^ j * T0) 0 ≤ 1 / 46) {n : ℕ} (hn : 1 ≤ n) :
    Chain P b0 T0 n b ↔ P (2 ^ n * T0) b ≤ 1 / 46 := by
  refine ⟨fun h => h.passes base, fun h => ⟨fun j => if j = n then b else 0, ?_, by simp, ?_⟩⟩
  · change (if 0 = n then b else 0) ∈ Icc 0 b0
    rw [if_neg (by omega)]; exact ⟨le_rfl, h0⟩
  · intro j hj _
    by_cases e : j + 1 = n
    · subst e; simpa using h
    · simpa [e] using free0 (j + 1)

end

end QV.Ladder

#print axioms QV.Ladder.rangeTransport_of_transport
#print axioms QV.Ladder.passes_boxSize
#print axioms QV.Ladder.boxSize_le
#print axioms QV.Ladder.passes_on_orbit
#print axioms QV.Ladder.passes_of_transport
#print axioms QV.Ladder.orbitTransport_iff
#print axioms QV.Ladder.passes_of_orbitTransport
#print axioms QV.Ladder.passes_of_chains
#print axioms QV.Ladder.chain_iff
