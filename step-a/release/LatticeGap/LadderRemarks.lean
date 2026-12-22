import Mathlib
import LatticeGap.YMLadder

/-!
# Remarks on the transport statement

Ten small theorems, written by the AI referee of the ladder files: what the range form says, what
follows from it, when it is false, and what its conclusion does not give back.
`P : ℕ → ℝ → ℝ` is arbitrary in part 1 (`QV.Ladder.Referee`); part 2 (`QV.LatticeGauge.Referee`) is
about the Wilson theory.
-/

namespace QV.Ladder.Referee

open Real Set QV.Ladder

variable {P : ℕ → ℝ → ℝ} {κ κ' b0 b1 B M : ℝ} {T0 : ℕ}

lemma log2 : (0 : ℝ) ≤ log 2 := log_nonneg one_le_two

/-- For `κ ≤ 0` the range form says nothing: the interval `(b, b + κ log 2]` is empty. -/
theorem range_vacuous (h : κ ≤ 0) : RangeTransport P κ b0 T0 := by
  intro j b _ _ b' hb'
  have := mul_nonpos_of_nonpos_of_nonneg h log2
  exact absurd hb'.1 (by have := hb'.2; linarith)

/-- The range form for a rate `κ` implies it for every smaller rate. -/
theorem range_anti (h : κ' ≤ κ) (H : RangeTransport P κ b0 T0) : RangeTransport P κ' b0 T0 := by
  intro j b hb hp b' hb'
  have := mul_le_mul_of_nonneg_right h log2
  exact H j b hb hp b' ⟨hb'.1, by linarith [hb'.2]⟩

/-- The range form, restated: if `2^j T0` passes on `[0,b]`, `b ≥ b0`, then `2^(j+1) T0` passes on
`[0, b + κ log 2]`.  So the range on which the box passes grows by `κ log 2` at **every** doubling. -/
theorem range_iff (hT0 : 1 ≤ T0) (h0 : 0 ≤ b0) (free : FreeDoubling P) :
    RangeTransport P κ b0 T0 ↔ ∀ (j : ℕ) (b : ℝ), b0 ≤ b →
      (∀ b' ∈ Icc 0 b, P (2 ^ j * T0) b' ≤ 1 / 46) →
        ∀ b' ∈ Icc 0 (b + κ * log 2), P (2 ^ (j + 1) * T0) b' ≤ 1 / 46 := by
  constructor
  · intro H j b hb hp b' hb'
    by_cases h : b' ≤ b
    · rw [show 2 ^ (j + 1) * T0 = 2 * (2 ^ j * T0) by ring]
      exact free _ _ (Nat.mul_pos (by positivity) hT0) hb'.1 (hp b' ⟨hb'.1, h⟩)
    · exact H j b hb hp b' ⟨not_le.mp h, hb'.2⟩
  · intro H j b hb hp b' hb'
    exact H j b hb hp b' ⟨by linarith [hb'.1], hb'.2⟩

/-- If some box `2^n T0` fails at a coupling `b1 ≥ 0`, then `b0 + n κ log 2 < b1`. -/
theorem rate_lt_of_fail (hT0 : 1 ≤ T0) (hκ : 0 ≤ κ) (free : FreeDoubling P)
    (base : ∀ b ∈ Icc 0 b0, P T0 b ≤ 1 / 46) (H : RangeTransport P κ b0 T0) {n : ℕ} (hb1 : 0 ≤ b1)
    (hf : 1 / 46 < P (2 ^ n * T0) b1) : b0 + n * (κ * log 2) < b1 := by
  by_contra h
  exact absurd (passes_range hT0 hκ free base H n b1 ⟨hb1, not_lt.mp h⟩) (not_le.mpr hf)

/-- If at one coupling `b1 ≥ 0` no box passes, the range form is false for every `κ > 0`. -/
theorem not_range_of_no_box (hT0 : 1 ≤ T0) (hκ : 0 < κ) (h0 : 0 ≤ b0) (free : FreeDoubling P)
    (base : ∀ b ∈ Icc 0 b0, P T0 b ≤ 1 / 46) (hb1 : 0 ≤ b1)
    (hf : ∀ n : ℕ, 1 / 46 < P (2 ^ n * T0) b1) : ¬ RangeTransport P κ b0 T0 := fun H =>
  absurd (passes_boxSize hT0 hκ h0 free base H hb1) (not_le.mpr (hf _))

/-- **The orbit form follows from the range form with the same `κ`, `T0`** once `T0` passes on
`[0, B]`, `B ≥ κ log 2`: for every end point `M`. -/
theorem orbit_of_range (hT0 : 1 ≤ T0) (hκ : 0 ≤ κ) (hb : b0 ≤ B) (hB : κ * log 2 ≤ B)
    (free : FreeDoubling P) (base : ∀ b ∈ Icc 0 B, P T0 b ≤ 1 / 46)
    (H : RangeTransport P κ b0 T0) (M : ℝ) : OrbitTransport P κ B M T0 :=
  (orbitTransport_iff hT0 hκ hB free base).mpr fun j b hb' =>
    passes_range hT0 hκ free base (fun j b h => H j b (hb.trans h)) j b
      ⟨hb'.1, hb'.2.trans (min_le_left _ _)⟩

/-- The strict orbits are enough: at the size `2^j T0` only
`B + (j-1) κ log 2 < b ≤ B + j κ log 2`. -/
theorem orbit_of_strict (hT0 : 1 ≤ T0) (hκ : 0 ≤ κ) (hB : κ * log 2 ≤ B) (free : FreeDoubling P)
    (base : ∀ b ∈ Icc 0 B, P T0 b ≤ 1 / 46)
    (H : ∀ (j : ℕ) (b : ℝ), B + (j - 1) * (κ * log 2) < b → b ≤ B + j * (κ * log 2) →
      b + κ * log 2 ≤ M → P (2 ^ j * T0) b ≤ 1 / 46 →
        P (2 ^ (j + 1) * T0) (b + κ * log 2) ≤ 1 / 46) : OrbitTransport P κ B M T0 := by
  have hl : 0 ≤ κ * log 2 := mul_nonneg hκ log2
  refine (orbitTransport_iff hT0 hκ hB free base).mpr fun j => ?_
  induction j with
  | zero => intro b hb; simpa using base b ⟨hb.1, by simpa using hb.2.trans (min_le_left _ _)⟩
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

/-- **The conclusion does not give the hypothesis back.**  A function with free doubling, whose boxes
`2^n` pass on `[0, n]` (so a box of size at most `2 exp (b log 2)` passes at every `b ≥ 0`), for which
the range form fails for every `κ > 0`, every start `b0 ≥ 0` and every `T0 ≥ 1`. -/
theorem conclusion_without_range : ∃ P : ℕ → ℝ → ℝ, FreeDoubling P ∧
    (∀ n : ℕ, ∀ b ∈ Icc (0 : ℝ) n, P (2 ^ n) b ≤ 1 / 46) ∧
    ∀ κ b0 : ℝ, 0 < κ → 0 ≤ b0 → ∀ T0 : ℕ, 1 ≤ T0 → ¬ RangeTransport P κ b0 T0 := by
  classical
  refine ⟨fun T b => if b ≤ 1 + 2 * ((Nat.log 2 T / 2 : ℕ) : ℝ) then 0 else 1, ?_, ?_, ?_⟩
  · intro T b hT _ h
    dsimp only at h ⊢
    have h1 : b ≤ 1 + 2 * ((Nat.log 2 T / 2 : ℕ) : ℝ) := by
      by_contra h2; rw [if_neg h2] at h; norm_num at h
    have h2 : Nat.log 2 T / 2 ≤ Nat.log 2 (2 * T) / 2 :=
      Nat.div_le_div_right (Nat.log_mono_right (by omega))
    have h3 : ((Nat.log 2 T / 2 : ℕ) : ℝ) ≤ ((Nat.log 2 (2 * T) / 2 : ℕ) : ℝ) := by
      exact_mod_cast h2
    rw [if_pos (by linarith)]; norm_num
  · intro n b hb
    dsimp only
    have h1 : n ≤ 1 + 2 * (Nat.log 2 (2 ^ n) / 2) := by
      rw [Nat.log_pow (by norm_num)]; omega
    have h2 : (n : ℝ) ≤ 1 + 2 * ((Nat.log 2 (2 ^ n) / 2 : ℕ) : ℝ) := by exact_mod_cast h1
    rw [if_pos (hb.2.trans h2)]; norm_num
  · intro κ b0 hκ h0 T0 hT0 H
    have hlog : ∀ j : ℕ, Nat.log 2 (2 ^ j * T0) = j + Nat.log 2 T0 := by
      intro j
      induction j with
      | zero => simp
      | succ j ih =>
        rw [show 2 ^ (j + 1) * T0 = 2 ^ j * T0 * 2 by ring,
          Nat.log_mul_base (by norm_num) (Nat.mul_pos (by positivity) hT0).ne', ih]
        omega
    set m : ℕ := Nat.log 2 T0 + ⌈b0⌉₊ with hm
    have e1 : Nat.log 2 (2 ^ (Nat.log 2 T0 + 2 * ⌈b0⌉₊) * T0) / 2 = m := by rw [hlog]; omega
    have e2 : Nat.log 2 (2 ^ (Nat.log 2 T0 + 2 * ⌈b0⌉₊ + 1) * T0) / 2 = m := by rw [hlog]; omega
    have hbig : b0 ≤ 1 + 2 * (m : ℝ) := by
      have h1 := Nat.le_ceil b0
      have h2 : (⌈b0⌉₊ : ℝ) ≤ m := by exact_mod_cast Nat.le_add_left _ _
      have h3 : (0 : ℝ) ≤ m := Nat.cast_nonneg _
      linarith
    have hl : 0 < κ * log 2 := mul_pos hκ (log_pos one_lt_two)
    have h := H (Nat.log 2 T0 + 2 * ⌈b0⌉₊) (1 + 2 * (m : ℝ)) hbig
      (fun b' hb' => by dsimp only; rw [e1, if_pos hb'.2]; norm_num)
      (1 + 2 * (m : ℝ) + κ * log 2) ⟨by linarith, le_rfl⟩
    dsimp only at h
    rw [e2, if_neg (by linarith)] at h
    norm_num at h

end QV.Ladder.Referee

namespace QV.LatticeGauge.Referee

open MeasureTheory Set QV.Ladder QV.LatticeGauge

variable {G : Type*} [Group G] [MeasurableSpace G] {N : ℕ} {dU : Measure G}
  [IsProbabilityMeasure dU]

/-- For the trivial representation every box number is `0` ... -/
theorem boxNumber_trivial (T : ℕ) (b : ℝ) :
    boxNumber (1 : G →* Matrix.unitaryGroup (Fin (N + 1)) ℂ) dU T b = 0 := by
  have hN : ((N : ℝ) + 1) / ((N : ℝ) + 1) = 1 := div_self (by positivity)
  have h : ∀ n : Fin 4 → ℕ,
      Z (1 : G →* Matrix.unitaryGroup (Fin (N + 1)) ℂ) dU b n = 1 := by
    intro n
    have h1 : ∀ U : Links G n,
        wilsonAction (1 : G →* Matrix.unitaryGroup (Fin (N + 1)) ℂ) b U = 0 := by
      intro U
      unfold wilsonAction
      simp [hN]
    unfold Z
    simp [h1]
  unfold boxNumber
  rw [h, h]; simp

/-- ... so there range transport holds for every rate: the hypothesis of `gap_of_transport` is not
contradictory in the class of Wilson theories. -/
theorem range_trivial (κ b0 : ℝ) (T0 : ℕ) :
    RangeTransport (boxNumber (1 : G →* Matrix.unitaryGroup (Fin (N + 1)) ℂ) dU) κ b0 T0 := by
  intro j b _ _ b' _
  rw [boxNumber_trivial]; norm_num

/-- **For `SU(2)` the range form implies a finite pointwise variant** (sizes `2^j * 1012`, rise
`0.172`), given a base box: `1012` passes on `[0, 1/3]`.  The base is a hypothesis here, it is not
proved in this library.  Any end point `bK`. -/
theorem variant_of_form3 {κ : ℝ} (hκ : κ * Real.log 2 = 0.172) (H : SU2Transport κ 1012)
    (base : ∀ b ∈ Icc (0 : ℝ) (1 / 3), boxNumber (SU.incl 2) (SU.haar 2) 1012 b ≤ 1 / 46) (bK : ℝ) :
    ∀ (j : ℕ) (b' : ℝ), 1 / 3 - 0.172 < b' →
      b' ≤ min ((1 : ℝ) / 3 + 0.172 * (j : ℝ)) (bK - 0.172) →
      boxNumber (SU.incl 2) (SU.haar 2) (2 ^ j * 1012) b' ≤ 1 / 46 →
        boxNumber (SU.incl 2) (SU.haar 2) (2 ^ (j + 1) * 1012) (b' + 0.172) ≤ 1 / 46 := by
  intro j b' h1 h2 h3
  have hκ0 : 0 ≤ κ := by
    by_contra h
    have := mul_neg_of_neg_of_pos (not_le.mp h) (Real.log_pos one_lt_two)
    rw [hκ] at this; norm_num at this
  have hO := QV.Ladder.Referee.orbit_of_range (P := boxNumber (SU.incl 2) (SU.haar 2)) (T0 := 1012)
    (B := 1 / 3) (by norm_num) hκ0 (by norm_num) (by rw [hκ]; norm_num)
    (boxNumber_double (dU := SU.haar 2) (SU.incl_cont 2)) base H bK
  have h4 := h2.trans (min_le_left _ _)
  have h5 := h2.trans (min_le_right _ _)
  have h := hO j b' (by rw [hκ]; exact h1) (by rw [hκ]; linarith) (by rw [hκ]; linarith) h3
  rwa [hκ] at h

end QV.LatticeGauge.Referee

#print axioms QV.Ladder.Referee.range_vacuous
#print axioms QV.Ladder.Referee.range_anti
#print axioms QV.Ladder.Referee.range_iff
#print axioms QV.Ladder.Referee.rate_lt_of_fail
#print axioms QV.Ladder.Referee.not_range_of_no_box
#print axioms QV.Ladder.Referee.orbit_of_range
#print axioms QV.Ladder.Referee.orbit_of_strict
#print axioms QV.Ladder.Referee.conclusion_without_range
#print axioms QV.LatticeGauge.Referee.range_trivial
#print axioms QV.LatticeGauge.Referee.variant_of_form3
