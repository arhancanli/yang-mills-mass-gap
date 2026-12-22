import WB4

namespace QV.WeakBox

open Finset

/-! ### Checks: the polynomial, a non-trivial example, false variants -/

/-- `q = 1`: `e_2 = (p₁² - p₂)/2`. -/
lemma newt_two (p : ℕ → ℝ) : newt p 2 = (p 1 ^ 2 - p 2) / 2 := by
  simp only [newt_succ, sum_range_succ, sum_range_zero]; norm_num [newt_zero]; ring

/-- `q = 2`: `e_3 = (p₁³ - 3 p₁ p₂ + 2 p₃)/6`. -/
lemma newt_three (p : ℕ → ℝ) : newt p 3 = (p 1 ^ 3 - 3 * p 1 * p 2 + 2 * p 3) / 6 := by
  simp only [newt_succ, sum_range_succ, sum_range_zero]; norm_num [newt_zero]; ring

/-- Weights of the example: `q` levels equal to `1`, then `ε^{w₁w₂w₃}`, then `0`. -/
noncomputable def exX (q : ℕ) (ε : ℝ) (w : Fin 3 → ℕ) (i : ℕ) : ℝ :=
  if i < q then 1 else if i = q then ε ^ ∏ j, w j else 0

lemma exX_zero {q : ℕ} {ε : ℝ} {w : Fin 3 → ℕ} {i : ℕ} (h : q < i) : exX q ε w i = 0 := by
  unfold exX; rw [if_neg (by omega), if_neg (by omega)]

/-- `q` exactly degenerate leading levels and one more level: `Z(a) = q + ε^{a₀a₁a₂a₃}`. -/
noncomputable def exF (q : ℕ) (hq : 1 ≤ q) (ε : ℝ) (h0 : 0 < ε) (h1 : ε < 1) : BoxFamily where
  Z a := q + ε ^ ∏ j, a j
  symm σ a := by
    simp only [Function.comp]; rw [Equiv.prod_comp σ a]
  pos a _ := by positivity
  x := exX q ε
  nonneg w _ i := by unfold exX; split_ifs <;> positivity
  summable w _ := summable_of_ne_finset_zero (s := range (q + 1)) fun i hi =>
    exX_zero (by have := mem_range.not.mp hi; omega)
  anti w _ i j hij := by
    have hp : ε ^ ∏ j, w j ≤ 1 := pow_le_one₀ h0.le h1.le
    have hp0 : 0 ≤ ε ^ ∏ j, w j := by positivity
    unfold exX
    split_ifs <;> first | exact le_rfl | assumption | (exact zero_le_one) | (exfalso; omega)
  trace a w ha _ := by
    rw [tsum_eq_sum (s := range (q + 1)) fun i hi => by
      rw [exX_zero (by have := mem_range.not.mp hi; omega)]; exact zero_pow (by omega)]
    rw [sum_range_succ]
    have e1 : ∑ i ∈ range q, exX q ε w i ^ a = q := by
      rw [sum_congr rfl fun i hi => by
        rw [show exX q ε w i = 1 from if_pos (mem_range.mp hi), one_pow]]
      simp
    have e2 : exX q ε w q = ε ^ ∏ j, w j := by unfold exX; simp
    rw [e1, e2, ← pow_mul, Fin.prod_univ_succ, mul_comm]
    simp

lemma exF_esym (q : ℕ) (ε : ℝ) (w : Fin 3 → ℕ) :
    esym (q + 1) (exX q ε w) = ε ^ ∏ j, w j := by
  unfold esym
  rw [tsum_eq_single (range (q + 1))]
  · rw [if_pos (card_range _), prod_range_succ, prod_congr rfl fun i hi =>
      show exX q ε w i = 1 from if_pos (mem_range.mp hi)]
    simp [exX]
  · intro s hs
    split_ifs with hc
    · obtain ⟨i, his, hi⟩ : ∃ i ∈ s, i ∉ range (q + 1) := by
        by_contra hcon
        push Not at hcon
        exact hs (eq_of_subset_of_card_le hcon (by rw [hc, card_range]))
      exact prod_eq_zero his (exX_zero (by have := mem_range.not.mp hi; omega))
    · rfl

lemma exF_test (q : ℕ) (hq : 1 ≤ q) (ε : ℝ) (h0 : 0 < ε) (h1 : ε < 1) (B : ℕ) :
    (exF q hq ε h0 h1).Test q B ε := by
  intro w hw
  rw [BoxFamily.R_le_iff _ _ _ fun j => (hw j).1]
  change esym (q + 1) (exX q ε w) ≤ ε * exX q ε w 0 ^ (q + 1)
  rw [exF_esym, show exX q ε w 0 = 1 from if_pos (by omega), one_pow, mul_one]
  have : (∏ j, w j) ≠ 0 := prod_ne_zero_iff.mpr fun j _ => by have := (hw j).1; omega
  calc ε ^ ∏ j, w j ≤ ε ^ 1 := pow_le_pow_of_le_one h0.le h1.le (by omega)
    _ = ε := pow_one ε

/-- **The hypotheses are satisfiable**, for every `q ≥ 1` and every admissible `B`, by a
family whose leading level is `q`-fold degenerate and whose `R_q` is not zero. -/
theorem satisfiable (q : ℕ) (hq : 1 ≤ q) (B : ℕ) :
    ∃ (F : BoxFamily) (η : ℝ), 0 < η ∧ cA q B ^ 6 * η < 1 ∧ F.Test q B η ∧
      0 < F.R q 1 (fun _ => 1) ∧ ∀ w, F.x w (q - 1) = F.x w 0 := by
  have hA : 1 ≤ cA q B ^ 6 := one_le_pow₀ (cA_one_le hq B)
  have hA0 : 0 < cA q B ^ 6 := by linarith
  have e0 : 0 < (cA q B ^ 6)⁻¹ / 2 := by positivity
  have e1 : (cA q B ^ 6)⁻¹ / 2 < 1 := by
    have := inv_le_one_of_one_le₀ hA; linarith
  refine ⟨exF q hq _ e0 e1, _, e0, ?_, exF_test q hq _ e0 e1 B, ?_, fun w => ?_⟩
  · rw [mul_div_assoc', mul_inv_cancel₀ hA0.ne']; norm_num
  · have h := (exF q hq _ e0 e1).lead_pos (fun _ => 1) fun _ => le_rfl
    refine div_pos ?_ (by positivity)
    simp only [pow_one]
    change 0 < esym (q + 1) (exX q _ _)
    rw [exF_esym]; positivity
  · change exX q _ w (q - 1) = exX q _ w 0
    unfold exX; rw [if_pos (by omega), if_pos (by omega)]

/-- **Planted false variant 1.**  The conclusion for the `q`-th weight instead of the
`(q+1)`-st is false: `q` degenerate levels are allowed by the test. -/
theorem variant_index_false : ¬ ∀ (F : BoxFamily) (q B : ℕ) (η : ℝ), 1 ≤ q →
    q + (q + 1) ^ (q + 1) ≤ B + 1 → cA q B ^ 6 * η < 1 → F.Test q B η →
    ∀ (k : ℕ) (w : Fin 3 → ℕ), (∀ j, 1 ≤ w j ∧ w j ≤ B) →
      F.x (fun j => 2 ^ k * w j) (q - 1) ^ q ≤
        cA q B ^ 6 * η * F.x (fun j => 2 ^ k * w j) 0 ^ q := by
  intro hall
  obtain ⟨F, η, -, h2, h3, -, h5⟩ := satisfiable 2 (by norm_num) 28
  have h := hall F 2 28 η (by norm_num) (by norm_num) h2 h3 0 (fun _ => 1)
    fun _ => ⟨le_rfl, by norm_num⟩
  rw [h5] at h
  have hp := pow_pos (F.lead_pos (fun j => 2 ^ 0 * (fun _ => 1) j) fun _ => by norm_num) 2
  nlinarith

/-- **Planted false variant 2.**  (L4) with one sample fewer is false. -/
theorem variant_L4_false : ¬ ∀ (n : ℕ) (C z : Fin n → ℝ) (M : ℝ) (b0 : ℕ), 0 ≤ M →
    (∀ j, 0 ≤ z j ∧ z j ≤ 1) → (∀ m < n - 1, |∑ j, C j * z j ^ (b0 + m)| ≤ M) →
    ∀ m, |∑ j, C j * z j ^ (b0 + m)| ≤ 3 ^ m * M := by
  intro hall
  have h := hall 2 ![1, -1] ![1, 0] 0 0 le_rfl
    (by intro j; fin_cases j <;> norm_num) (by
      intro m hm
      obtain rfl : m = 0 := by omega
      simp [Fin.sum_univ_two]) 1
  simp [Fin.sum_univ_two] at h
  norm_num at h

end QV.WeakBox

#print axioms QV.WeakBox.BoxFamily.weak_test
#print axioms QV.WeakBox.BoxFamily.weak_test_gap
#print axioms QV.WeakBox.BoxFamily.test_of_partition_functions
#print axioms QV.WeakBox.BoxFamily.weak_test_of_partition_functions
#print axioms QV.WeakBox.satisfiable
#print axioms QV.WeakBox.variant_index_false
#print axioms QV.WeakBox.variant_L4_false
