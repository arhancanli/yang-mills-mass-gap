import Mathlib
import LatticeGap.Ladder
import LatticeGap.YMThreshold

/-!
# Transport for abstract box families: free doubling, a family where it holds or fails according to the rate, and families where pointwise transport holds but some coupling has no passing box

`BoxFamily` is the structure of `YMThreshold.lean`: a symmetric function of four sides
with a trace formula.  A family for every coupling, `F : ℝ → BoxFamily`, has the box number
`P T b = (F b).P T`.

1. `pass_double`: at a fixed coupling, if the box `L` passes, so does `2L`.
2. `run κ'` is a family with one excited level whose mass is `exp (-(4b/κ'))` per unit volume, so
   the length needed is proportional to `exp (b/κ')`.  Transport holds for it when `κ ≤ κ'`
   (`run_transport`) and fails when `κ > κ'` (`run_not_transport`, `run_not_rangeTransport`).
   So transport is neither contradictory nor automatic, and `κ` measures the length exponent.
3. `point_base_insufficient`: with the pointwise form, a base box that passes on a range shorter
   than `κ log 2` is not enough: some couplings may have no passing box at all.
-/

namespace QV.Ladder

open Real Set Threshold Threshold.BoxFamily

noncomputable section

/-! ## 1. Free doubling -/

/-- At a fixed coupling: if the box `L` passes the test, so does the box `2L`. -/
theorem pass_double {F : BoxFamily} {L : ℕ} (hL : 1 ≤ L) (h : F.P L ≤ 1 / 46) :
    F.P (2 * L) ≤ 1 / 46 := by
  obtain ⟨h1, h2⟩ := threshold_P hL h
  have h3 := (h2 1).1
  rw [show 2 ^ 1 * L = 2 * L by ring, show 2 ^ (1 + 1) * L = 2 * (2 * L) by ring] at h3
  have hM : 1 ≤ 2 * L := by omega
  have hw : ∀ j : Fin 3, 1 ≤ (fun _ : Fin 3 => 2 * (2 * L)) j := fun _ => by
    change 1 ≤ 2 * (2 * L); omega
  have hs : 0 ≤ F.t L (fun _ => 2 * L) := t_nonneg fun _ => hM
  have ht0 := t_nonneg (F := F) (a := 2 * L) hw
  have hu0 := t_nonneg (F := F) (a := 2 * (2 * L)) hw
  have ht : F.t (2 * L) (fun _ => 2 * (2 * L)) ≤ 1087022 / 100000000 := by
    refine h3.trans ?_
    have : (90 * F.t L (fun _ => 2 * L)) ^ 2 ^ 1 ≤ (90 * (1099 / 100000)) ^ 2 ^ 1 :=
      pow_le_pow_left₀ (by positivity) (by linarith) _
    norm_num at this ⊢; linarith
  have e : (![2 * (2 * L), 2 * (2 * L), 2 * (2 * L)] : Fin 3 → ℕ) = fun _ => 2 * (2 * L) := by
    funext j; fin_cases j <;> rfl
  have z1 := Z_eq (F := F) hM hw
  have z2 := Z_eq (F := F) (show 1 ≤ 2 * (2 * L) by omega) hw
  have hX := lead_pos (F := F) hw
  unfold P
  rw [e, z1, z2, log_mul (pow_pos hX _).ne' (by positivity),
    log_mul (pow_pos hX _).ne' (by positivity), log_pow, log_pow]
  have h4 : log (1 + F.t (2 * L) fun _ => 2 * (2 * L)) ≤ 1 / 92 := by
    rw [log_le_iff_le_exp (by positivity)]
    have := quadratic_le_exp_of_nonneg (show (0 : ℝ) ≤ 1 / 92 by norm_num)
    norm_num at this ht ⊢; linarith
  have h5 : 0 ≤ log (1 + F.t (2 * (2 * L)) fun _ => 2 * (2 * L)) := log_nonneg (by linarith)
  push_cast
  linarith

/-! ## 2. The box number of the example family -/

/-- `f u = 2 log (1 + u) - log (1 + u²)`: the box number of one excited level, `u = t(T;(2T)³)`. -/
def f (u : ℝ) : ℝ := 2 * log (1 + u) - log (1 + u ^ 2)

lemma f_lt {u v : ℝ} (h0 : 0 ≤ u) (h : u < v) (h1 : v ≤ 1) : f u < f v := by
  have hv : 0 < v := h0.trans_lt h
  have e : ∀ x : ℝ, 0 ≤ x → 2 * log (1 + x) = log ((1 + x) ^ 2) := fun x _ => by
    rw [log_pow]; norm_num
  unfold f
  rw [e u h0, e v hv.le, ← log_div (by positivity) (by positivity),
    ← log_div (by positivity) (by positivity)]
  refine log_lt_log (by positivity) ?_
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  have h2 : 0 < (v - u) * (1 - u * v) := by
    refine mul_pos (sub_pos.mpr h) (sub_pos.mpr ?_)
    calc u * v ≤ u * 1 := mul_le_mul_of_nonneg_left h1 h0
      _ < 1 := by linarith
  nlinarith [h2]

lemma f_le {u v : ℝ} (h0 : 0 ≤ u) (h : u ≤ v) (h1 : v ≤ 1) : f u ≤ f v := by
  rcases h.eq_or_lt with h | h
  · rw [h]
  · exact (f_lt h0 h h1).le

/-- The threshold `1/46` is attained at some `u = exp (-s)`, `s > 0`. -/
lemma exists_threshold : ∃ s : ℝ, 0 < s ∧ f (exp (-s)) = 1 / 46 := by
  have hc : ContinuousOn f (Icc 0 1) := by
    unfold f
    refine ((continuousOn_const.add continuousOn_id).log ?_).const_smul (2 : ℝ) |>.sub
      ((continuousOn_const.add (continuousOn_id.pow 2)).log ?_)
    · intro x hx; have := hx.1; change (1 : ℝ) + x ≠ 0; positivity
    · intro x _; change (1 : ℝ) + x ^ 2 ≠ 0; positivity
  have f0 : f 0 = 0 := by unfold f; norm_num
  have f1 : f 1 = log 2 := by unfold f; norm_num; ring
  have hl : (1 : ℝ) / 2 ≤ log 2 := by
    have := one_sub_inv_le_log_of_pos (show (0 : ℝ) < 2 by norm_num); norm_num at this ⊢; linarith
  obtain ⟨u, hu, he⟩ := intermediate_value_Icc zero_le_one hc
    (show (1 : ℝ) / 46 ∈ Icc (f 0) (f 1) by rw [f0, f1]; constructor <;> linarith)
  have hu0 : 0 < u := by
    rcases hu.1.eq_or_lt with h | h
    · rw [← h, f0] at he; norm_num at he
    · exact h
  have hu1 : u < 1 := by
    rcases hu.2.eq_or_lt with h | h
    · rw [h, f1] at he; linarith
    · exact h
  exact ⟨-log u, neg_pos.mpr (log_neg hu0 hu1), by rw [neg_neg, exp_log hu0, he]⟩

lemma prod_sides (a T : ℕ) : ∏ j, (![a, 2 * T, 2 * T, 2 * T] : Fin 4 → ℕ) j = a * (8 * T ^ 3) := by
  simp [Fin.prod_univ_four]; ring

/-- The box number of the example family of `YMThreshold.lean`. -/
lemma exF_P {q : ℕ} (hq : 1 ≤ q) {ε : ℝ} (h0 : 0 < ε) (h1 : ε < 1) (T : ℕ) :
    (exF q hq ε h0 h1).P T =
      2 * log (q + ε ^ (8 * T ^ 4)) - log (q + (ε ^ (8 * T ^ 4)) ^ 2) := by
  have e1 : T * (8 * T ^ 3) = 8 * T ^ 4 := by ring
  have e2 : 2 * T * (8 * T ^ 3) = 8 * T ^ 4 * 2 := by ring
  change 2 * log ((q : ℝ) + ε ^ ∏ j, (![T, 2 * T, 2 * T, 2 * T] : Fin 4 → ℕ) j)
    - log ((q : ℝ) + ε ^ ∏ j, (![2 * T, 2 * T, 2 * T, 2 * T] : Fin 4 → ℕ) j) = _
  rw [prod_sides, prod_sides, e1, e2, pow_mul ε (8 * T ^ 4) 2]

/-! ## 3. A family where transport holds exactly up to a given `κ'` -/

/-- One excited level with weight `exp (-m w₁w₂w₃)`, `m = exp (-(4b/κ'))`. -/
def run (κ' b : ℝ) : BoxFamily :=
  exF 1 le_rfl (exp (-exp (-(4 * b / κ')))) (exp_pos _)
    (exp_lt_one_iff.mpr (neg_lt_zero.mpr (exp_pos _)))

/-- The exponent `s = 8 T⁴ m` of the example. -/
def expo (κ' : ℝ) (T : ℕ) (b : ℝ) : ℝ := 8 * (T : ℝ) ^ 4 * exp (-(4 * b / κ'))

lemma run_P (κ' b : ℝ) (T : ℕ) : (run κ' b).P T = f (exp (-expo κ' T b)) := by
  unfold run
  rw [exF_P]
  have e : exp (-exp (-(4 * b / κ'))) ^ (8 * T ^ 4) = exp (-expo κ' T b) := by
    rw [← exp_nat_mul]; congr 1; unfold expo; push_cast; ring
  rw [e]; unfold f; norm_num

lemma expo_nonneg (κ' : ℝ) (T : ℕ) (b : ℝ) : 0 ≤ expo κ' T b := by unfold expo; positivity

lemma run_pass_of_le {κ' b b' : ℝ} {T T' : ℕ} (h : expo κ' T b ≤ expo κ' T' b')
    (hp : (run κ' b).P T ≤ 1 / 46) : (run κ' b').P T' ≤ 1 / 46 := by
  rw [run_P] at hp ⊢
  exact (f_le (exp_pos _).le (exp_le_exp.mpr (neg_le_neg h))
    (exp_le_one_iff.mpr (neg_nonpos.mpr (expo_nonneg _ _ _)))).trans hp

/-- Doubling the size and raising the coupling by `δ` multiplies the exponent by
`16 exp (-(4δ/κ'))`. -/
lemma expo_step (κ' b δ : ℝ) (T : ℕ) :
    expo κ' (2 * T) (b + δ) = 16 * exp (-(4 * δ / κ')) * expo κ' T b := by
  unfold expo
  rw [show -(4 * (b + δ) / κ') = -(4 * δ / κ') + -(4 * b / κ') by ring, exp_add]
  push_cast; ring

lemma sixteen : (16 : ℝ) = exp (4 * log 2) := by
  rw [show (4 : ℝ) * log 2 = ((4 : ℕ) : ℝ) * log 2 by norm_num, exp_nat_mul, exp_log two_pos]
  norm_num

/-- **Transport holds** for the family with length exponent `1/κ'` whenever `κ ≤ κ'`. -/
theorem run_transport {κ κ' : ℝ} (h' : 0 < κ') (h : κ ≤ κ') (b0 : ℝ) (T0 : ℕ) :
    Transport (fun T b => (run κ' b).P T) κ b0 T0 := by
  intro j b _ hp
  refine run_pass_of_le (T := 2 ^ j * T0) (b := b) ?_ hp
  rw [show 2 ^ (j + 1) * T0 = 2 * (2 ^ j * T0) by ring, expo_step]
  refine le_mul_of_one_le_left (expo_nonneg _ _ _) ?_
  rw [sixteen, ← exp_add]
  refine one_le_exp ?_
  have hl : 0 < log 2 := log_pos one_lt_two
  have : 4 * (κ * log 2) / κ' ≤ 4 * log 2 := by
    rw [div_le_iff₀ h']; nlinarith
  linarith

/-- The range form holds as well. -/
theorem run_rangeTransport {κ κ' : ℝ} (h' : 0 < κ') (h : κ ≤ κ') {b0 : ℝ} (h0 : 0 ≤ b0) (T0 : ℕ) :
    RangeTransport (fun T b => (run κ' b).P T) κ b0 T0 := by
  intro j b hb hp b' hb'
  have hl : 0 < log 2 := log_pos one_lt_two
  have h1 : (b' - b) / log 2 ≤ κ' := by
    refine le_trans ?_ h
    rw [div_le_iff₀ hl]; linarith [hb'.2]
  have h2 := run_transport h' h1 b0 T0 j b hb (hp b ⟨h0.trans hb, le_rfl⟩)
  rwa [div_mul_cancel₀ _ hl.ne', add_sub_cancel] at h2

/-- If `κ > κ'`, there is a box that passes at `b` and at all smaller couplings, while the box of
twice the size does not pass at `b + κ log 2`. -/
lemma run_break {κ κ' : ℝ} (h' : 0 < κ') (h : κ' < κ) (b0 : ℝ) {T0 : ℕ} (hT0 : 1 ≤ T0) :
    ∃ (j : ℕ) (b : ℝ), b0 ≤ b ∧ (∀ b' ≤ b, (run κ' b').P (2 ^ j * T0) ≤ 1 / 46) ∧
      1 / 46 < (run κ' (b + κ * log 2)).P (2 ^ (j + 1) * T0) := by
  obtain ⟨s, hs, hf⟩ := exists_threshold
  obtain ⟨j, hj⟩ := pow_unbounded_of_one_lt (s * exp (4 * b0 / κ')) (one_lt_two : (1 : ℝ) < 2)
  set T := 2 ^ j * T0 with hT
  have hT1 : (1 : ℝ) ≤ T := by
    exact_mod_cast (Nat.mul_pos (by positivity) hT0 : 0 < 2 ^ j * T0)
  have hT2 : (2 : ℝ) ^ j ≤ T := by
    rw [hT]; push_cast
    exact le_mul_of_one_le_right (by positivity) (by exact_mod_cast hT0)
  have hq : 0 < 8 * (T : ℝ) ^ 4 / s := by positivity
  set b := κ' / 4 * log (8 * (T : ℝ) ^ 4 / s) with hb
  have he : expo κ' T b = s := by
    unfold expo
    rw [show 4 * b / κ' = log (8 * (T : ℝ) ^ 4 / s) by rw [hb]; field_simp, exp_neg, exp_log hq]
    field_simp
  have hpass : (run κ' b).P T ≤ 1 / 46 := by rw [run_P, he, hf]
  refine ⟨j, b, ?_, fun b' hb' => ?_, ?_⟩
  · have h1 : exp (4 * b0 / κ') ≤ 8 * (T : ℝ) ^ 4 / s := by
      rw [le_div_iff₀ hs]
      have h2 : (T : ℝ) ≤ (T : ℝ) ^ 4 := le_self_pow₀ hT1 (by norm_num)
      nlinarith
    have h2 : 4 * b0 / κ' ≤ log (8 * (T : ℝ) ^ 4 / s) := (le_log_iff_exp_le hq).mpr h1
    rw [div_le_iff₀ h'] at h2
    rw [hb]; linarith
  · refine run_pass_of_le (T := T) (b := b) ?_ hpass
    unfold expo
    refine mul_le_mul_of_nonneg_left (exp_le_exp.mpr (neg_le_neg ?_)) (by positivity)
    exact div_le_div_of_nonneg_right (by linarith) h'.le
  · rw [show 2 ^ (j + 1) * T0 = 2 * T by rw [hT]; ring, run_P, expo_step, he, ← hf]
    refine f_lt (exp_pos _).le (exp_lt_exp.mpr (neg_lt_neg ?_))
      (exp_le_one_iff.mpr (neg_nonpos.mpr (by positivity)))
    refine mul_lt_of_lt_one_left hs ?_
    rw [sixteen, ← exp_add, exp_lt_one_iff]
    have hl : 0 < log 2 := log_pos one_lt_two
    have : 4 * log 2 < 4 * (κ * log 2) / κ' := by
      rw [lt_div_iff₀ h']; nlinarith
    linarith

/-- **Transport fails** for the same family whenever `κ > κ'`, from every starting point. -/
theorem run_not_transport {κ κ' : ℝ} (h' : 0 < κ') (h : κ' < κ) (b0 : ℝ) {T0 : ℕ}
    (hT0 : 1 ≤ T0) : ¬ Transport (fun T b => (run κ' b).P T) κ b0 T0 := by
  intro H
  obtain ⟨j, b, h1, h2, h3⟩ := run_break h' h b0 hT0
  exact absurd (H j b h1 (h2 b le_rfl)) (not_le.mpr h3)

theorem run_not_rangeTransport {κ κ' : ℝ} (h' : 0 < κ') (h : κ' < κ) (b0 : ℝ) {T0 : ℕ}
    (hT0 : 1 ≤ T0) : ¬ RangeTransport (fun T b => (run κ' b).P T) κ b0 T0 := by
  intro H
  obtain ⟨j, b, h1, h2, h3⟩ := run_break h' h b0 hT0
  have hl : 0 < κ * log 2 := mul_pos (h'.trans h) (log_pos one_lt_two)
  exact absurd (H j b h1 (fun b' hb' => h2 b' hb'.2) _ ⟨by linarith, le_rfl⟩) (not_le.mpr h3)

/-! ## 4. The pointwise form needs a base window of length `κ log 2` -/

lemma exF_one_pass (T : ℕ) (hT : 1 ≤ T) :
    (exF 1 le_rfl (1 / 1000) (by norm_num) (by norm_num)).P T ≤ 1 / 46 := by
  rw [exF_P]
  set u : ℝ := (1 / 1000) ^ (8 * T ^ 4) with hu
  have h0 : 0 < u := by positivity
  have h1 : u ≤ 1 / 1000 := pow_le_of_le_one (by norm_num) (by norm_num) (by positivity)
  have h2 := log_le_sub_one_of_pos (show 0 < 1 + u by positivity)
  have h3 : 0 ≤ log (1 + u ^ 2) := log_nonneg (by nlinarith)
  push_cast
  linarith

lemma exF_two_fail (T : ℕ) :
    1 / 46 < (exF 2 one_le_two (1 / 1000) (by norm_num) (by norm_num)).P T := by
  rw [exF_P]
  set u : ℝ := (1 / 1000) ^ (8 * T ^ 4) with hu
  have h0 : 0 < u := by positivity
  have h1 : u ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
  have h2 : 2 * log 2 - log 3 ≤ 2 * log ((2 : ℕ) + u) - log ((2 : ℕ) + u ^ 2) := by
    have a1 : log 2 ≤ log ((2 : ℕ) + u) := log_le_log two_pos (by push_cast; linarith)
    have a2 : log ((2 : ℕ) + u ^ 2) ≤ log 3 :=
      log_le_log (by positivity) (by push_cast; nlinarith)
    linarith
  have h3 : 1 / 4 ≤ 2 * log 2 - log 3 := by
    have a := one_sub_inv_le_log_of_pos (show (0 : ℝ) < 4 / 3 by norm_num)
    rw [log_div (by norm_num) (by norm_num), show (4 : ℝ) = 2 ^ 2 by norm_num, log_pow] at a
    norm_num at a ⊢; linarith
  exact (by norm_num : (1 : ℝ) / 46 < 1 / 4).trans_le (h3.trans h2)

open Classical in
/-- **A short base range is not enough for the pointwise form.**  For `ε < κ log 2` there are box
families that satisfy pointwise transport from `b0 = 0` for every `T0`, whose boxes all pass on
`[0, ε]`, and that have a coupling at which no box passes. -/
theorem point_base_insufficient {κ ε : ℝ} (hε : 0 ≤ ε) (h : ε < κ * log 2) :
    ∃ F : ℝ → BoxFamily,
      (∀ T0, 1 ≤ T0 → Transport (fun T b => (F b).P T) κ 0 T0) ∧
      (∀ T b, 1 ≤ T → b ∈ Icc 0 ε → (F b).P T ≤ 1 / 46) ∧
      ∃ b, 0 ≤ b ∧ ∀ T, 1 / 46 < (F b).P T := by
  let S : Set ℝ := {b | ∃ n : ℕ, b - n * (κ * log 2) ∈ Icc 0 ε}
  let F : ℝ → BoxFamily := fun b => if b ∈ S then
    exF 1 le_rfl (1 / 1000) (by norm_num) (by norm_num) else
    exF 2 one_le_two (1 / 1000) (by norm_num) (by norm_num)
  have hin : ∀ b ∈ S, ∀ T, 1 ≤ T → (F b).P T ≤ 1 / 46 := fun b hb T hT => by
    simp only [F, if_pos hb]; exact exF_one_pass T hT
  have hout : ∀ b ∉ S, ∀ T, 1 / 46 < (F b).P T := fun b hb T => by
    simp only [F, if_neg hb]; exact exF_two_fail T
  refine ⟨F, fun T0 hT0 j b _ hp => ?_, fun T b hT hb => hin b ⟨0, by simpa using hb⟩ T hT,
    (ε + κ * log 2) / 2, by linarith, hout _ ?_⟩
  · have hb : b ∈ S := by
      by_contra hb; exact absurd hp (not_le.mpr (hout b hb _))
    obtain ⟨n, hn⟩ := hb
    refine hin _ ⟨n + 1, ?_⟩ _ (Nat.mul_pos (by positivity) hT0)
    convert hn using 1
    push_cast; ring
  · rintro ⟨n, h1, h2⟩
    rcases Nat.eq_zero_or_pos n with h3 | h3
    · subst h3; norm_num at h2; linarith
    · have : (1 : ℝ) ≤ n := by exact_mod_cast h3
      nlinarith

end

end QV.Ladder

#print axioms QV.Ladder.pass_double
#print axioms QV.Ladder.run_transport
#print axioms QV.Ladder.run_rangeTransport
#print axioms QV.Ladder.run_not_transport
#print axioms QV.Ladder.run_not_rangeTransport
#print axioms QV.Ladder.point_base_insufficient
