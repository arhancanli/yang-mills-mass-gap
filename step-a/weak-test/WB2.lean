import WB1

namespace QV.WeakBox

open Finset

/-- **(L4)** A sum of `n` exponentials with bases in `[0,1]` that is at most `M` at `n`
consecutive points is at most `3^m M` at distance `m` from the first of them. -/
theorem L4 (n : ℕ) : ∀ (C z : Fin n → ℝ) (M : ℝ) (b0 : ℕ), 0 ≤ M →
    (∀ j, 0 ≤ z j ∧ z j ≤ 1) → (∀ m < n, |∑ j, C j * z j ^ (b0 + m)| ≤ M) →
    ∀ m, |∑ j, C j * z j ^ (b0 + m)| ≤ 3 ^ m * M := by
  induction n with
  | zero => intro C z M b0 hM _ _ m; simp; positivity
  | succ n ih =>
    intro C z M b0 hM hz h
    set zl := z (Fin.last n) with hzl
    have hz0 := (hz (Fin.last n)).1
    have hz1 := (hz (Fin.last n)).2
    set Ψ : ℕ → ℝ := fun b => ∑ j : Fin n,
      (C j.castSucc * (z j.castSucc - zl)) * z j.castSucc ^ b with hΨ
    have rel : ∀ b, ∑ j, C j * z j ^ (b + 1) = zl * ∑ j, C j * z j ^ b + Ψ b := by
      intro b
      rw [Fin.sum_univ_castSucc, Fin.sum_univ_castSucc, hΨ, mul_add, mul_sum, ← hzl]
      have : ∑ j : Fin n, C j.castSucc * z j.castSucc ^ (b + 1) =
          ∑ j : Fin n, zl * (C j.castSucc * z j.castSucc ^ b) +
          ∑ j : Fin n, (C j.castSucc * (z j.castSucc - zl)) * z j.castSucc ^ b := by
        rw [← sum_add_distrib]; exact sum_congr rfl fun j _ => by ring
      rw [this]; ring
    have hb : ∀ m < n, |Ψ (b0 + m)| ≤ 2 * M := by
      intro m hm
      have e : Ψ (b0 + m) = ∑ j, C j * z j ^ (b0 + (m + 1)) - zl * ∑ j, C j * z j ^ (b0 + m) := by
        have := rel (b0 + m); rw [← add_assoc]; linarith
      rw [e]
      have h1 := h (m + 1) (by omega)
      have h2 := h m (by omega)
      have h3 : |zl * ∑ j, C j * z j ^ (b0 + m)| ≤ M := by
        rw [abs_mul, abs_of_nonneg hz0]
        calc zl * _ ≤ 1 * M := mul_le_mul hz1 h2 (abs_nonneg _) zero_le_one
          _ = M := one_mul M
      calc _ ≤ _ := abs_sub _ _
        _ ≤ 2 * M := by linarith
    have hΨb := ih (fun j => C j.castSucc * (z j.castSucc - zl)) (fun j => z j.castSucc)
      (2 * M) b0 (by linarith) (fun j => hz _) hb
    intro m
    induction m with
    | zero => simpa using h 0 (by omega)
    | succ m ihm =>
      have e := rel (b0 + m)
      rw [add_assoc] at e
      rw [e]
      have h3 : |zl * ∑ j, C j * z j ^ (b0 + m)| ≤ 3 ^ m * M := by
        rw [abs_mul, abs_of_nonneg hz0]
        calc zl * _ ≤ 1 * (3 ^ m * M) := mul_le_mul hz1 ihm (abs_nonneg _) zero_le_one
          _ = _ := one_mul _
      calc _ ≤ _ := abs_add_le _ _
        _ ≤ 3 ^ m * M + 3 ^ m * (2 * M) := add_le_add h3 (hΨb m)
        _ = 3 ^ (m + 1) * M := by ring

/-- `Φ` is a linear combination of at most `K` exponentials `b ↦ z^b`, `z ∈ [0,1]`. -/
def ExpSum (K : ℕ) (Φ : ℕ → ℝ) : Prop :=
  ∃ (n : ℕ) (C z : Fin n → ℝ), n ≤ K ∧ (∀ j, 0 ≤ z j ∧ z j ≤ 1) ∧
    ∀ b, Φ b = ∑ j, C j * z j ^ b

lemma ExpSum.of_fintype {κ : Type} [Fintype κ] {K : ℕ} {Φ : ℕ → ℝ} (C z : κ → ℝ)
    (hz : ∀ j, 0 ≤ z j ∧ z j ≤ 1) (hΦ : ∀ b, Φ b = ∑ j, C j * z j ^ b)
    (hK : Fintype.card κ ≤ K) : ExpSum K Φ :=
  ⟨Fintype.card κ, C ∘ (Fintype.equivFin κ).symm, z ∘ (Fintype.equivFin κ).symm, hK,
    fun j => hz _, fun b => by
      rw [hΦ]; exact (Equiv.sum_comp (Fintype.equivFin κ).symm fun j => C j * z j ^ b).symm⟩

lemma ExpSum.mono {K K' : ℕ} {Φ : ℕ → ℝ} (h : ExpSum K Φ) (hK : K ≤ K') : ExpSum K' Φ := by
  obtain ⟨n, C, z, hn, hz, e⟩ := h; exact ⟨n, C, z, hn.trans hK, hz, e⟩

lemma ExpSum.const (a : ℝ) : ExpSum 1 fun _ => a :=
  ⟨1, fun _ => a, fun _ => 1, le_rfl, fun _ => by norm_num, fun b => by simp⟩

lemma ExpSum.smul {K : ℕ} {Φ : ℕ → ℝ} (h : ExpSum K Φ) (a : ℝ) : ExpSum K fun b => a * Φ b := by
  obtain ⟨n, C, z, hn, hz, e⟩ := h
  exact ⟨n, fun j => a * C j, z, hn, hz, fun b => by
    simp only [e, mul_sum]; exact sum_congr rfl fun j _ => by ring⟩

lemma ExpSum.add {K L : ℕ} {Φ Ψ : ℕ → ℝ} (h : ExpSum K Φ) (h' : ExpSum L Ψ) :
    ExpSum (K + L) fun b => Φ b + Ψ b := by
  obtain ⟨n, C, z, hn, hz, e⟩ := h
  obtain ⟨n', C', z', hn', hz', e'⟩ := h'
  refine ExpSum.of_fintype (κ := Fin n ⊕ Fin n') (Sum.elim C C') (Sum.elim z z') ?_ ?_ ?_
  · rintro (j | j)
    · exact hz j
    · exact hz' j
  · intro b; simp [e, e', Fintype.sum_sum_type]
  · simp; omega

lemma ExpSum.mul {K L : ℕ} {Φ Ψ : ℕ → ℝ} (h : ExpSum K Φ) (h' : ExpSum L Ψ) :
    ExpSum (K * L) fun b => Φ b * Ψ b := by
  obtain ⟨n, C, z, hn, hz, e⟩ := h
  obtain ⟨n', C', z', hn', hz', e'⟩ := h'
  refine ExpSum.of_fintype (κ := Fin n × Fin n') (fun j => C j.1 * C' j.2)
    (fun j => z j.1 * z' j.2) ?_ ?_ ?_
  · intro j
    exact ⟨mul_nonneg (hz _).1 (hz' _).1, mul_le_one₀ (hz _).2 (hz' _).1 (hz' _).2⟩
  · intro b
    simp only [e, e', Fintype.sum_prod_type, sum_mul_sum]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by rw [mul_pow]; ring
  · simpa using Nat.mul_le_mul hn hn'

lemma ExpSum.sum (s : Finset ℕ) (K : ℕ → ℕ) (f : ℕ → ℕ → ℝ)
    (h : ∀ i ∈ s, ExpSum (K i) (f i)) : ExpSum (∑ i ∈ s, K i) fun b => ∑ i ∈ s, f i b := by
  classical
  induction s using Finset.induction_on with
  | empty => exact ⟨0, fun _ => 0, fun _ => 0, by simp, fun j => j.elim0, fun b => by simp⟩
  | insert a s ha ih =>
    simp only [sum_insert ha]
    exact (h a (mem_insert_self a s)).add (ih fun i hi => h i (mem_insert_of_mem hi))

/-- (L4) for `ExpSum`. -/
lemma ExpSum.extrap {K : ℕ} {Φ : ℕ → ℝ} (h : ExpSum K Φ) {M : ℝ} (hM : 0 ≤ M) (b0 : ℕ)
    (hb : ∀ m < K, |Φ (b0 + m)| ≤ M) (m : ℕ) : |Φ (b0 + m)| ≤ 3 ^ m * M := by
  obtain ⟨n, C, z, hn, hz, e⟩ := h
  rw [e]
  exact L4 n C z M b0 hM hz (fun m hm => by rw [← e]; exact hb m (by omega)) m

lemma geom_count (q n : ℕ) : ∑ i ∈ range n, (q + 1) ^ i * q + 1 = (q + 1) ^ n := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, pow_succ]; linarith

/-- The Newton polynomial of sums of `q` exponentials is a sum of at most `(q+1)^k`. -/
lemma newt_expSum (q : ℕ) (g : ℕ → ℕ → ℝ) (k : ℕ)
    (h : ∀ c, 1 ≤ c → c ≤ k → ExpSum q (g c)) :
    ExpSum ((q + 1) ^ k) fun b => newt (fun c => g c b) k := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    cases k with
    | zero => simpa only [newt_zero, pow_zero] using ExpSum.const 1
    | succ k =>
      have h1 : ExpSum (∑ i ∈ range (k + 1), (q + 1) ^ (k - i) * q) fun b =>
          ∑ i ∈ range (k + 1), ((-1) ^ i * newt (fun c => g c b) (k - i)) * g (i + 1) b := by
        refine ExpSum.sum (range (k + 1)) (fun i => (q + 1) ^ (k - i) * q) _ fun i hi => ?_
        have hi' := mem_range.mp hi
        exact ((ih (k - i) (by omega) fun c h1 h2 => h c h1 (by omega)).smul ((-1) ^ i)).mul
          (h (i + 1) (by omega) (by omega))
      have h2 : ∑ i ∈ range (k + 1), (q + 1) ^ (k - i) * q ≤ (q + 1) ^ (k + 1) := by
        have := sum_range_reflect (fun i => (q + 1) ^ i * q) (k + 1)
        simp only [Nat.add_sub_cancel] at this
        rw [this, ← geom_count q (k + 1)]; omega
      have h3 := (h1.mono h2).smul (1 / ((k : ℝ) + 1))
      refine (funext fun b => ?_ : (fun b => newt (fun c => g c b) (k + 1)) = _) ▸ h3
      rw [newt_succ]; ring

lemma newt_congr {p p' : ℕ → ℝ} (k : ℕ) (h : ∀ c, 1 ≤ c → c ≤ k → p c = p' c) :
    newt p k = newt p' k := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    cases k with
    | zero => rw [newt_zero, newt_zero]
    | succ k =>
      rw [newt_succ, newt_succ]
      congr 1
      refine sum_congr rfl fun i hi => ?_
      have hi' := mem_range.mp hi
      rw [ih (k - i) (by omega) fun c h1 h2 => h c h1 (by omega), h (i + 1) (by omega) (by omega)]

lemma newt_bound {p : ℕ → ℝ} {P : ℝ} (hP : 1 ≤ P) (k : ℕ)
    (h : ∀ c, 1 ≤ c → c ≤ k → |p c| ≤ P) : |newt p k| ≤ P ^ k := by
  have hP0 : 0 ≤ P := by linarith
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    cases k with
    | zero => rw [newt_zero]; simp
    | succ k =>
      have hk : (0 : ℝ) < (k : ℝ) + 1 := by positivity
      rw [newt_succ, abs_div, abs_of_pos hk, div_le_iff₀ hk]
      refine (abs_sum_le_sum_abs _ _).trans ?_
      have : ∀ i ∈ range (k + 1), |(-1) ^ i * newt p (k - i) * p (i + 1)| ≤ P ^ (k + 1) := by
        intro i hi
        have hi' := mem_range.mp hi
        rw [abs_mul, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul, pow_succ]
        refine mul_le_mul ((ih (k - i) (by omega) fun c h1 h2 => h c h1 (by omega)).trans ?_)
          (h _ (by omega) (by omega)) (abs_nonneg _) (by positivity)
        exact pow_le_pow_right₀ hP (by omega)
      refine (sum_le_sum this).trans ?_
      rw [sum_const, card_range, nsmul_eq_mul]; push_cast; rw [mul_comm]

lemma newt_lip {p p' : ℕ → ℝ} {P ρ : ℝ} (hP : 1 ≤ P) (hρ : 0 ≤ ρ) (k : ℕ)
    (h : ∀ c, 1 ≤ c → c ≤ k → |p c| ≤ P) (h' : ∀ c, 1 ≤ c → c ≤ k → |p' c| ≤ P)
    (hd : ∀ c, 1 ≤ c → c ≤ k → |p c - p' c| ≤ ρ) :
    |newt p k - newt p' k| ≤ k * P ^ k * ρ := by
  have hP0 : 0 ≤ P := by linarith
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    cases k with
    | zero => rw [newt_zero, newt_zero]; simp
    | succ k =>
      have hk : (0 : ℝ) < (k : ℝ) + 1 := by positivity
      rw [newt_succ, newt_succ, ← sub_div, ← sum_sub_distrib, abs_div, abs_of_pos hk,
        div_le_iff₀ hk]
      refine (abs_sum_le_sum_abs _ _).trans ?_
      have : ∀ i ∈ range (k + 1), |(-1) ^ i * newt p (k - i) * p (i + 1) -
          (-1) ^ i * newt p' (k - i) * p' (i + 1)| ≤ ((k : ℝ) + 1) * P ^ (k + 1) * ρ := by
        intro i hi
        have hi' := mem_range.mp hi
        have e : (-1) ^ i * newt p (k - i) * p (i + 1) - (-1) ^ i * newt p' (k - i) * p' (i + 1)
            = (-1) ^ i * ((newt p (k - i) - newt p' (k - i)) * p (i + 1)
              + newt p' (k - i) * (p (i + 1) - p' (i + 1))) := by ring
        rw [e, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul]
        have a1 := ih (k - i) (by omega) (fun c h1 h2 => h c h1 (by omega))
          (fun c h1 h2 => h' c h1 (by omega)) (fun c h1 h2 => hd c h1 (by omega))
        have a2 := newt_bound hP (k - i) (fun c h1 h2 => h' c h1 (by omega))
        have a3 := h (i + 1) (by omega) (by omega)
        have a4 := hd (i + 1) (by omega) (by omega)
        have c1 : P ^ (k - i) ≤ P ^ k := pow_le_pow_right₀ hP (by omega)
        have c2 : P ^ (k - i) ≤ P ^ (k + 1) := pow_le_pow_right₀ hP (by omega)
        have c3 : (((k - i : ℕ) : ℝ)) ≤ k := by exact_mod_cast Nat.sub_le k i
        have b1 : |(newt p (k - i) - newt p' (k - i)) * p (i + 1)| ≤ k * P ^ k * ρ * P := by
          rw [abs_mul]
          refine mul_le_mul (a1.trans ?_) a3 (abs_nonneg _) (by positivity)
          gcongr
        have b2 : |newt p' (k - i) * (p (i + 1) - p' (i + 1))| ≤ P ^ (k + 1) * ρ := by
          rw [abs_mul]
          exact mul_le_mul (a2.trans c2) a4 (abs_nonneg _) (by positivity)
        refine (abs_add_le _ _).trans ((add_le_add b1 b2).trans (le_of_eq ?_))
        ring
      refine (sum_le_sum this).trans ?_
      rw [sum_const, card_range, nsmul_eq_mul]; push_cast
      exact le_of_eq (by ring)

end QV.WeakBox
