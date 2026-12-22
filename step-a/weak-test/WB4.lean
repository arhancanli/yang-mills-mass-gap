import WB3

namespace QV.WeakBox

open Finset

/-- Partition functions of four-dimensional periodic boxes, sides in units of a fixed
length.  `Z` is symmetric in the four sides.  For transverse sides `w`, `x w` lists the
weights (powers of the transfer eigenvalues) in decreasing order, and
`Z (a; w) = ∑ i, (x w i)^a`.  Everything is assumed for positive sides only. -/
structure BoxFamily where
  Z : (Fin 4 → ℕ) → ℝ
  symm : ∀ (σ : Equiv.Perm (Fin 4)) a, Z (a ∘ σ) = Z a
  pos : ∀ a, (∀ j, 1 ≤ a j) → 0 < Z a
  x : (Fin 3 → ℕ) → ℕ → ℝ
  nonneg : ∀ w, (∀ j, 1 ≤ w j) → ∀ i, 0 ≤ x w i
  summable : ∀ w, (∀ j, 1 ≤ w j) → Summable (x w)
  anti : ∀ w, (∀ j, 1 ≤ w j) → Antitone (x w)
  trace : ∀ a w, 1 ≤ a → (∀ j, 1 ≤ w j) → Z (Matrix.vecCons a w) = ∑' i, x w i ^ a

namespace BoxFamily

variable (F : BoxFamily)

/-- `R_q(a;w) = e_{q+1}(x(w)^a) / x_1(w)^{a(q+1)}`. -/
noncomputable def R (q a : ℕ) (w : Fin 3 → ℕ) : ℝ :=
  esym (q + 1) (fun i => F.x w i ^ a) / F.x w 0 ^ (a * (q + 1))

/-- `r_q(1;w)`, written with partition functions only: a fixed polynomial in
`Z(1;w), ..., Z(q+1;w)` divided by `Z(1;w)^{q+1}`. -/
noncomputable def r (q : ℕ) (w : Fin 3 → ℕ) : ℝ :=
  newt (fun c => F.Z (Matrix.vecCons c w)) (q + 1) / F.Z (Matrix.vecCons 1 w) ^ (q + 1)

/-- The box test `(T_q)`: `R_q(1;w) ≤ η` for all `w ∈ {1,...,B}³`. -/
def Test (q B : ℕ) (η : ℝ) : Prop := ∀ w, (∀ j, 1 ≤ w j ∧ w j ≤ B) → F.R q 1 w ≤ η

lemma lead_pos (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j) : 0 < F.x w 0 := by
  by_contra hcon
  have hz : ∀ i, F.x w i = 0 := fun i =>
    le_antisymm ((F.anti w hw (Nat.zero_le i)).trans (not_lt.mp hcon)) (F.nonneg w hw i)
  have h1 := F.pos (Matrix.vecCons 1 w) (by
    intro j; refine Fin.cases ?_ (fun i => ?_) j
    · simp
    · simpa using hw i)
  rw [F.trace 1 w le_rfl hw] at h1
  simp [hz] at h1

lemma R_le_iff (q : ℕ) (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j) (η : ℝ) :
    F.R q 1 w ≤ η ↔ esym (q + 1) (F.x w) ≤ η * F.x w 0 ^ (q + 1) := by
  have h := F.lead_pos w hw
  unfold R
  rw [div_le_iff₀ (by positivity)]
  simp only [pow_one, one_mul]

/-- One box read with two different time directions. -/
lemma dual (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j) (μ : Fin 3) (b c : ℕ) (hb : 1 ≤ b) (hc : 1 ≤ c) :
    ∑' i, F.x (Function.update w μ b) i ^ c = ∑' i, F.x (Function.update w μ c) i ^ b := by
  have hup : ∀ b, 1 ≤ b → ∀ j, 1 ≤ Function.update w μ b j := by
    intro b hb j
    by_cases h : j = μ
    · subst h; simpa using hb
    · simpa [Function.update_of_ne h] using hw j
  rw [← F.trace c _ hc (hup b hb), ← F.trace b _ hb (hup c hc),
    ← F.symm (Equiv.swap 0 μ.succ) (Matrix.vecCons b (Function.update w μ c))]
  congr 1
  funext j
  refine Fin.cases ?_ (fun i => ?_) j
  · simp
  · by_cases h : i = μ
    · subst h; simp
    · have h1 : i.succ ≠ μ.succ := fun h' => h (Fin.succ_injective _ h')
      simp [Equiv.swap_apply_of_ne_of_ne (Fin.succ_ne_zero i) h1, Function.update_of_ne h]

/-- Enlarging the transverse side in direction `μ`. -/
lemma enlarge {q B : ℕ} (hq : 1 ≤ q) (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hA : cA q B * ρ * (2 ^ q * Nat.factorial (q + 1)) ≤ 1) (μ : Fin 3) (n : Fin 3 → ℕ)
    (hn : n μ = B)
    (h : ∀ w, (∀ j, 1 ≤ w j ∧ w j ≤ n j) → esym (q + 1) (F.x w) ≤ ρ * F.x w 0 ^ (q + 1))
    (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j ∧ w j ≤ Function.update n μ (2 * B) j) :
    esym (q + 1) (F.x w) ≤ cA q B * ρ * F.x w 0 ^ (q + 1) := by
  have hw1 : ∀ j, 1 ≤ w j := fun j => (hw j).1
  have hup : ∀ b, 1 ≤ b → ∀ j, 1 ≤ Function.update w μ b j := by
    intro b hb j
    by_cases h : j = μ
    · subst h; simpa using hb
    · simpa [Function.update_of_ne h] using hw1 j
  have key := step_lemma (fun b => F.x (Function.update w μ b))
    (fun b hb => F.nonneg _ (hup b hb)) (fun b hb => F.summable _ (hup b hb))
    (fun b hb => F.anti _ (hup b hb)) (fun b hb => F.lead_pos _ (hup b hb))
    (fun b c hb hc => F.dual w hw1 μ b c hb hc) hq hB hρ0 hA
    (fun b hb hbB => h _ fun j => by
      refine ⟨hup b hb j, ?_⟩
      by_cases h : j = μ
      · subst h; simpa [hn] using hbB
      · have := (hw j).2
        simpa [Function.update_of_ne h] using this)
    (w μ) (hw1 μ) (by simpa using (hw μ).2)
  simpa only [Function.update_eq_self] using key

/-- All lengths doubled: `Z'(a) = Z(2a)`, `x'(w) = x(2w)²`. -/
def double : BoxFamily where
  Z a := F.Z fun j => 2 * a j
  symm σ a := F.symm σ fun j => 2 * a j
  pos a ha := F.pos _ fun j => by have := ha j; omega
  x w i := F.x (fun j => 2 * w j) i ^ 2
  nonneg w _ i := sq_nonneg _
  summable w hw := summable_pow (F.nonneg _ fun j => by have := hw j; omega)
    (F.summable _ fun j => by have := hw j; omega) (by norm_num)
  anti w hw i j hij := pow_le_pow_left₀ (F.nonneg _ (fun j => by have := hw j; omega) j)
    (F.anti _ (fun j => by have := hw j; omega) hij) 2
  trace a w ha hw := by
    have e : (fun j => 2 * Matrix.vecCons a w j) =
        Matrix.vecCons (2 * a) fun j => 2 * w j := by
      funext j; refine Fin.cases ?_ (fun i => ?_) j <;> simp
    simp only [e]
    rw [F.trace (2 * a) _ (by omega) fun j => by have := hw j; omega]
    exact tsum_congr fun i => by rw [pow_mul]

lemma test_nonneg {q B : ℕ} (hB : 1 ≤ B) {η : ℝ} (h : F.Test q B η) : 0 ≤ η := by
  have h1 := h (fun _ => 1) fun _ => ⟨le_rfl, hB⟩
  have h0 := F.nonneg (fun _ => 1) fun _ => le_rfl
  exact le_trans (div_nonneg (esym_nonneg (fun i => pow_nonneg (h0 i) _) _)
    (pow_nonneg (h0 0) _)) h1

/-- **One doubling**: `(T_q)` with `η` gives `(T_q)` at twice the length with `A⁶ η²`. -/
theorem doubling {q B : ℕ} (hq : 1 ≤ q) (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {η : ℝ}
    (hη : cA q B ^ 6 * η < 1) (h : F.Test q B η) :
    F.double.Test q B (cA q B ^ 6 * η ^ 2) := by
  have hK : 1 ≤ (q + 1) ^ (q + 1) := Nat.one_le_pow _ _ (by omega)
  have hη0 : 0 ≤ η := F.test_nonneg (by omega) h
  set A := cA q B with hAdef
  have hA1 : 1 ≤ A := cA_one_le hq B
  have hf : (2 : ℝ) ^ q * Nat.factorial (q + 1) ≤ A := fact_le_cA hq B
  have hf0 : (0 : ℝ) ≤ 2 ^ q * Nat.factorial (q + 1) := by positivity
  have small : ∀ i, i ≤ 2 → A * (A ^ i * η) * (2 ^ q * Nat.factorial (q + 1)) ≤ 1 := by
    intro i hi
    calc A * (A ^ i * η) * (2 ^ q * Nat.factorial (q + 1)) ≤ A * (A ^ i * η) * A :=
          mul_le_mul_of_nonneg_left hf (by positivity)
      _ = A ^ (i + 2) * η := by ring
      _ ≤ A ^ 6 * η := mul_le_mul_of_nonneg_right (pow_le_pow_right₀ hA1 (by omega)) hη0
      _ ≤ 1 := hη.le
  have s0 : ∀ w, (∀ j, 1 ≤ w j ∧ w j ≤ (fun _ : Fin 3 => B) j) →
      esym (q + 1) (F.x w) ≤ (A ^ 0 * η) * F.x w 0 ^ (q + 1) := fun w hw => by
    rw [pow_zero, one_mul]; exact (F.R_le_iff q w (fun j => (hw j).1) η).mp (h w hw)
  have s1 := F.enlarge hq hB (by positivity) (small 0 (by norm_num)) 0 _ rfl s0
  have s2 := F.enlarge (ρ := A ^ 1 * η) hq hB (by positivity) (small 1 (by norm_num)) 1
    (Function.update (fun _ => B) 0 (2 * B)) (by simp)
    (fun w hw => (s1 w hw).trans (le_of_eq (by rw [← hAdef]; ring)))
  have s3 := F.enlarge (ρ := A ^ 2 * η) hq hB (by positivity) (small 2 (by norm_num)) 2
    (Function.update (Function.update (fun _ => B) 0 (2 * B)) 1 (2 * B)) (by simp)
    (fun w hw => (s2 w hw).trans (le_of_eq (by rw [← hAdef]; ring)))
  intro w hw
  have hw1 : ∀ j, 1 ≤ w j := fun j => (hw j).1
  have hw2 : ∀ j, 1 ≤ 2 * w j := fun j => by have := hw1 j; omega
  rw [F.double.R_le_iff q w hw1]
  have h1 := s3 (fun j => 2 * w j) (fun j => by
    refine ⟨hw2 j, ?_⟩
    have := (hw j).2
    fin_cases j <;> simp [Function.update] <;> exact this)
  have h2 := L1 (F.nonneg _ hw2) (F.summable _ hw2) (q + 1)
  have h3 := esym_nonneg (F.nonneg _ hw2) (q + 1)
  calc esym (q + 1) (F.double.x w) ≤ esym (q + 1) (F.x fun j => 2 * w j) ^ 2 := h2
    _ ≤ (cA q B * (A ^ 2 * η) * F.x (fun j => 2 * w j) 0 ^ (q + 1)) ^ 2 :=
        pow_le_pow_left₀ h3 h1 2
    _ = A ^ 6 * η ^ 2 * (F.x (fun j => 2 * w j) 0 ^ 2) ^ (q + 1) := by rw [← hAdef]; ring

lemma iterate_x (k : ℕ) (w : Fin 3 → ℕ) (i : ℕ) :
    (double^[k] F).x w i = F.x (fun j => 2 ^ k * w j) i ^ 2 ^ k := by
  induction k generalizing w with
  | zero => simp
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    change (double^[k] F).x (fun j => 2 * w j) i ^ 2 = _
    rw [ih, ← pow_mul, ← pow_succ]
    congr 2
    funext j; rw [pow_succ, mul_assoc]

lemma iterate_test {q B : ℕ} (hq : 1 ≤ q) (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {η : ℝ}
    (hη : cA q B ^ 6 * η < 1) (h : F.Test q B η) (k : ℕ) :
    (double^[k] F).Test q B ((cA q B ^ 6)⁻¹ * (cA q B ^ 6 * η) ^ 2 ^ k) := by
  have hK : 1 ≤ (q + 1) ^ (q + 1) := Nat.one_le_pow _ _ (by omega)
  have hη0 : 0 ≤ η := F.test_nonneg (by omega) h
  have hA1 : 1 ≤ cA q B := cA_one_le hq B
  have hA6 : 0 < cA q B ^ 6 := by positivity
  induction k with
  | zero => simpa [inv_mul_cancel_left₀ hA6.ne'] using h
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    have h1 := (double^[k] F).doubling hq hB (by
      rw [mul_inv_cancel_left₀ hA6.ne']
      exact pow_lt_one₀ (by positivity) hη (by positivity)) ih
    have e : cA q B ^ 6 * ((cA q B ^ 6)⁻¹ * (cA q B ^ 6 * η) ^ 2 ^ k) ^ 2 =
        (cA q B ^ 6)⁻¹ * (cA q B ^ 6 * η) ^ 2 ^ (k + 1) := by
      rw [mul_pow, pow_succ 2 k, pow_mul, inv_pow, ← mul_assoc]
      congr 1
      field_simp
    rwa [e] at h1

/-- **Theorem 3 (doubling theorem for the weak box test).**
Let `q ≥ 1`, `B ≥ q + (q+1)^{q+1} - 1` and `A = 3·9^B (q+1)^{q+2} (2q)^{q+1}`.  If
`R_q(1;w) ≤ η` for all `w ∈ {1,...,B}³` and `A⁶ η < 1`, then for every `k` and every
`w ∈ {1,...,B}³`, at time `2^k` and transverse sides `2^k w`:
* `R_q ≤ A⁻⁶ (A⁶ η)^{2^k}`;
* the `(q+1)`-st weight satisfies `x_{q+1}^q ≤ R_q x_1^q`;
* hence, in the original units, `x_{q+1}(2^k w)^q ≤ A⁶ η · x_1(2^k w)^q` for all `k`.
Indices start at `0`, so `x _ q` is the `(q+1)`-st weight and `x _ 0` the largest. -/
theorem weak_test {q B : ℕ} (hq : 1 ≤ q) (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {η : ℝ}
    (hη : cA q B ^ 6 * η < 1)
    (h : ∀ w, (∀ j, 1 ≤ w j ∧ w j ≤ B) → F.R q 1 w ≤ η)
    (k : ℕ) (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j ∧ w j ≤ B) :
    F.R q (2 ^ k) (fun j => 2 ^ k * w j) ≤ (cA q B ^ 6)⁻¹ * (cA q B ^ 6 * η) ^ 2 ^ k ∧
    (F.x (fun j => 2 ^ k * w j) q ^ 2 ^ k) ^ q ≤
      F.R q (2 ^ k) (fun j => 2 ^ k * w j) * (F.x (fun j => 2 ^ k * w j) 0 ^ 2 ^ k) ^ q ∧
    F.x (fun j => 2 ^ k * w j) q ^ q ≤
      cA q B ^ 6 * η * F.x (fun j => 2 ^ k * w j) 0 ^ q := by
  have hK : 1 ≤ (q + 1) ^ (q + 1) := Nat.one_le_pow _ _ (by omega)
  have hη0 : 0 ≤ η := F.test_nonneg (by omega) h
  have hA1 : 1 ≤ cA q B := cA_one_le hq B
  have hA6 : 1 ≤ cA q B ^ 6 := one_le_pow₀ hA1
  set v : Fin 3 → ℕ := fun j => 2 ^ k * w j with hv
  have hv1 : ∀ j, 1 ≤ v j := fun j =>
    Nat.one_le_iff_ne_zero.mpr (Nat.mul_ne_zero (by positivity) (by have := (hw j).1; omega))
  have hN : 1 ≤ 2 ^ k := Nat.one_le_two_pow
  have hx0 := F.lead_pos v hv1
  have h1 : F.R q (2 ^ k) v ≤ (cA q B ^ 6)⁻¹ * (cA q B ^ 6 * η) ^ 2 ^ k := by
    have := F.iterate_test hq hB hη h k w hw
    have e : (double^[k] F).R q 1 w = F.R q (2 ^ k) v := by
      unfold R; simp only [iterate_x, pow_one, one_mul, ← hv]; rw [pow_mul]
    rwa [e] at this
  have h2 : (F.x v q ^ 2 ^ k) ^ q ≤ F.R q (2 ^ k) v * (F.x v 0 ^ 2 ^ k) ^ q := by
    refine L2_weight (x := fun i => F.x v i ^ 2 ^ k)
      (fun i => pow_nonneg (F.nonneg v hv1 i) _)
      (summable_pow (F.nonneg v hv1) (F.summable v hv1) hN)
      (fun i j hij => pow_le_pow_left₀ (F.nonneg v hv1 j) (F.anti v hv1 hij) _)
      (pow_pos hx0 _) hq (le_of_eq ?_)
    unfold R
    rw [pow_mul, div_mul_cancel₀ _ (by positivity)]
  refine ⟨h1, h2, ?_⟩
  have h3 : (F.x v q ^ q) ^ 2 ^ k ≤ (cA q B ^ 6 * η * F.x v 0 ^ q) ^ 2 ^ k := by
    calc (F.x v q ^ q) ^ 2 ^ k = (F.x v q ^ 2 ^ k) ^ q := by rw [← pow_mul, ← pow_mul, mul_comm]
      _ ≤ _ := h2
      _ ≤ (cA q B ^ 6 * η) ^ 2 ^ k * (F.x v 0 ^ 2 ^ k) ^ q := by
          refine mul_le_mul_of_nonneg_right (h1.trans ?_) (by positivity)
          exact mul_le_of_le_one_left (by positivity) (inv_le_one_of_one_le₀ hA6)
      _ = _ := by
          rw [mul_pow (cA q B ^ 6 * η), ← pow_mul (F.x v 0), ← pow_mul (F.x v 0), mul_comm (2 ^ k) q]
  exact le_of_pow_le_pow_left₀ (by positivity) (by positivity) h3

/-- The same conclusion for transfer eigenvalues: if the weights are `λ_i^L`, then
`λ_{q+1} ≤ (A⁶ η)^{1/(qL)} λ_1` on every torus with transverse sides `2^k w`. -/
theorem weak_test_gap {q B : ℕ} (hq : 1 ≤ q) (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {η : ℝ}
    (hη : cA q B ^ 6 * η < 1) (h : F.Test q B η) (L : ℕ) (hL : 1 ≤ L)
    (lam : (Fin 3 → ℕ) → ℕ → ℝ) (hlam : ∀ w i, 0 ≤ lam w i)
    (hx : ∀ w, (∀ j, 1 ≤ w j) → ∀ i, F.x w i = lam w i ^ L)
    (k : ℕ) (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j ∧ w j ≤ B) :
    lam (fun j => 2 ^ k * w j) q ≤
      (cA q B ^ 6 * η) ^ (1 / ((q : ℝ) * L)) * lam (fun j => 2 ^ k * w j) 0 := by
  have hK : 1 ≤ (q + 1) ^ (q + 1) := Nat.one_le_pow _ _ (by omega)
  have hη0 : 0 ≤ η := F.test_nonneg (by omega) h
  have hA1 : 1 ≤ cA q B := cA_one_le hq B
  have hθ : 0 ≤ cA q B ^ 6 * η := by positivity
  have h3 := (F.weak_test hq hB hη h k w hw).2.2
  set v : Fin 3 → ℕ := fun j => 2 ^ k * w j with hv
  have hv1 : ∀ j, 1 ≤ v j := fun j =>
    Nat.one_le_iff_ne_zero.mpr (Nat.mul_ne_zero (by positivity) (by have := (hw j).1; omega))
  rw [hx v hv1, hx v hv1, ← pow_mul, ← pow_mul] at h3
  have hn : L * q ≠ 0 := Nat.mul_ne_zero (by omega) (by omega)
  refine le_of_pow_le_pow_left₀ hn (mul_nonneg (Real.rpow_nonneg hθ _) (hlam _ _)) ?_
  rw [mul_pow, ← Real.rpow_natCast ((cA q B ^ 6 * η) ^ (1 / ((q : ℝ) * L))), ← Real.rpow_mul hθ]
  have : 1 / ((q : ℝ) * L) * ((L * q : ℕ) : ℝ) = 1 := by
    have h1 : (q : ℝ) ≠ 0 := by exact_mod_cast (by omega : q ≠ 0)
    have h2 : (L : ℝ) ≠ 0 := by exact_mod_cast (by omega : L ≠ 0)
    push_cast; field_simp
  rw [this, Real.rpow_one]
  exact h3

/-- `r_q` is `e_{q+1}(x)/(∑ x)^{q+1}`. -/
lemma r_eq (q : ℕ) (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j) :
    F.r q w = esym (q + 1) (F.x w) / (∑' i, F.x w i) ^ (q + 1) := by
  unfold r
  rw [F.trace 1 w le_rfl hw, esym_eq_newt (F.nonneg w hw) (F.summable w hw)]
  simp only [pow_one]
  rw [newt_congr (p' := fun c => ∑' i, F.x w i ^ c) (q + 1) fun c hc _ => F.trace c w hc hw]

/-- **The test in terms of partition functions only.**  If `r_q(1;w) ≤ (2q)^{-(q+1)} η` on
`{1,...,B}³` (a finite list of inequalities between partition functions of boxes) and
`A⁶ η < 1`, then `(T_q)` holds with `η`. -/
theorem test_of_partition_functions {q B : ℕ} (hq : 1 ≤ q) {η : ℝ}
    (hη : cA q B ^ 6 * η < 1)
    (h : ∀ w, (∀ j, 1 ≤ w j ∧ w j ≤ B) → F.r q w ≤ ((2 * (q : ℝ)) ^ (q + 1))⁻¹ * η) :
    F.Test q B η := by
  intro w hw
  have hw1 : ∀ j, 1 ≤ w j := fun j => (hw j).1
  have h1 := h w hw
  have hA1 : 1 ≤ cA q B := cA_one_le hq B
  have hS : 0 < ∑' i, F.x w i := lt_of_lt_of_le (F.lead_pos w hw1)
    ((F.summable w hw1).le_tsum 0 fun j _ => F.nonneg w hw1 j)
  have hP := two_le_pref hq
  have hP0 : 0 < (2 * (q : ℝ)) ^ (q + 1) := by linarith
  have hη0 : 0 ≤ η := by
    have h2 : 0 ≤ F.r q w := by
      rw [F.r_eq q w hw1]
      exact div_nonneg (esym_nonneg (F.nonneg w hw1) _) (by positivity)
    have := h2.trans h1
    exact nonneg_of_mul_nonneg_right this (by positivity)
  rw [F.r_eq q w hw1, div_le_iff₀ (by positivity)] at h1
  rw [F.R_le_iff q w hw1]
  have h2 : ((2 * (q : ℝ)) ^ (q + 1))⁻¹ * η * (2 ^ q * Nat.factorial (q + 1)) < 1 := by
    have h3 : ((2 * (q : ℝ)) ^ (q + 1))⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (by linarith)
    calc _ ≤ 1 * η * cA q B :=
          mul_le_mul (mul_le_mul_of_nonneg_right h3 hη0) (fact_le_cA hq B)
            (by positivity) (by positivity)
      _ = cA q B ^ 1 * η := by ring
      _ ≤ cA q B ^ 6 * η :=
          mul_le_mul_of_nonneg_right (pow_le_pow_right₀ hA1 (by norm_num)) hη0
      _ < 1 := hη
  have h3 := L3 (F.nonneg w hw1) (F.summable w hw1) (F.anti w hw1) (F.lead_pos w hw1) h2 h1
  rwa [mul_inv_cancel_left₀ hP0.ne'] at h3

/-- Theorem 3 with a hypothesis on partition functions only. -/
theorem weak_test_of_partition_functions {q B : ℕ} (hq : 1 ≤ q)
    (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {η : ℝ} (hη : cA q B ^ 6 * η < 1)
    (h : ∀ w, (∀ j, 1 ≤ w j ∧ w j ≤ B) → F.r q w ≤ ((2 * (q : ℝ)) ^ (q + 1))⁻¹ * η)
    (k : ℕ) (w : Fin 3 → ℕ) (hw : ∀ j, 1 ≤ w j ∧ w j ≤ B) :
    F.x (fun j => 2 ^ k * w j) q ^ q ≤
      cA q B ^ 6 * η * F.x (fun j => 2 ^ k * w j) 0 ^ q :=
  (F.weak_test hq hB hη (F.test_of_partition_functions hq hη h) k w hw).2.2

end BoxFamily
end QV.WeakBox
