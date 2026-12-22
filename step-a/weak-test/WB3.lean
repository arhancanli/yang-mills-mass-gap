import WB2

namespace QV.WeakBox

open Finset Topology
open Filter (Tendsto atTop)

/-- The constant of the Step Lemma for the ratio `r`. -/
noncomputable def cC (q B : ℕ) : ℝ := 3 * 9 ^ B * ((q : ℝ) + 1) ^ (q + 2)

/-- The constant `A` of the doubling theorem. -/
noncomputable def cA (q B : ℕ) : ℝ := (2 * (q : ℝ)) ^ (q + 1) * cC q B

/-- If `a^b ≤ C m^b` for all large `b`, then `a ≤ m`. -/
lemma base_le {a m C : ℝ} (hm : 0 < m) (q : ℕ) (h : ∀ b, q ≤ b → a ^ b ≤ C * m ^ b) :
    a ≤ m := by
  by_contra hcon
  have hlt : 1 < a / m := by rw [lt_div_iff₀ hm]; linarith
  have h1 := (tendsto_pow_atTop_atTop_of_one_lt hlt).eventually_gt_atTop C
  obtain ⟨b, hb1, hb2⟩ := (h1.and (Filter.eventually_ge_atTop q)).exists
  have h2 := h b hb2
  rw [div_pow, lt_div_iff₀ (by positivity)] at hb1
  linarith

/-- **Step Lemma**, form (iv): `X b` is the list of weights when one transverse side is
`b`; by symmetry of the box the same family describes the transfer in that direction
(`dual`).  If `R ≤ ρ ≤ 1` for `b = 1..B`, then `r ≤ C ρ` for `q ≤ b ≤ 2B`. -/
theorem step_core (X : ℕ → ℕ → ℝ) (h0 : ∀ b, 1 ≤ b → ∀ i, 0 ≤ X b i)
    (hs : ∀ b, 1 ≤ b → Summable (X b)) (ha : ∀ b, 1 ≤ b → Antitone (X b))
    (hx : ∀ b, 1 ≤ b → 0 < X b 0)
    (dual : ∀ b c, 1 ≤ b → 1 ≤ c → ∑' i, X b i ^ c = ∑' i, X c i ^ b)
    {q B : ℕ} (hq : 1 ≤ q) (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {ρ : ℝ} (hρ1 : ρ ≤ 1)
    (h : ∀ b, 1 ≤ b → b ≤ B → esym (q + 1) (X b) ≤ ρ * X b 0 ^ (q + 1))
    (b : ℕ) (hqb : q ≤ b) (hb2 : b ≤ 2 * B) :
    esym (q + 1) (X b) ≤ cC q B * ρ * (∑' i, X b i) ^ (q + 1) := by
  have hK2 : 2 ≤ (q + 1) ^ (q + 1) := by
    calc 2 ≤ q + 1 := by omega
      _ = (q + 1) ^ 1 := (pow_one _).symm
      _ ≤ (q + 1) ^ (q + 1) := Nat.pow_le_pow_right (by omega) (by omega)
  have hqB : q + 1 ≤ B := by omega
  have hq1 : (0 : ℝ) < (q : ℝ) + 1 := by positivity
  have hq2 : (1 : ℝ) ≤ (q : ℝ) + 1 := by have : (0 : ℝ) ≤ q := Nat.cast_nonneg q; linarith
  have hρ0 : 0 ≤ ρ := by
    by_contra hneg
    have h1 := h 1 le_rfl (by omega)
    have h2 := esym_nonneg (h0 1 le_rfl) (q + 1)
    have h3 : 0 < X 1 0 ^ (q + 1) := pow_pos (hx 1 le_rfl) _
    have := mul_neg_of_neg_of_pos (not_le.mp hneg) h3
    linarith
  set M := X 1 0 with hM
  have hM0 : 0 < M := hx 1 le_rfl
  -- head and tail of the power sums, c ≤ q + 1, b ≥ q
  have split : ∀ c b, 1 ≤ c → 1 ≤ b → ∑' i, X c i ^ b =
      ∑ i ∈ range q, X c i ^ b + ∑' i, X c (i + q) ^ b := fun c b hc hb =>
    ((summable_pow (h0 c hc) (hs c hc) hb).sum_add_tsum_nat_add q).symm
  have tail0 : ∀ c b, 1 ≤ c → 0 ≤ ∑' i, X c (i + q) ^ b := fun c b hc =>
    tsum_nonneg fun i => pow_nonneg (h0 c hc _) _
  have tail : ∀ c b, 1 ≤ c → c ≤ B → q ≤ b → ∑' i, X c (i + q) ^ b ≤ ρ * X c 0 ^ b :=
    fun c b hc hcB hb => L2_tail (h0 c hc) (hs c hc) (ha c hc) (hx c hc) hq (h c hc hcB) hb
  -- the sum of the weights at `b` compared with `M ^ b`
  have hS1 : ∀ b, 1 ≤ b → ∑' i, X b i = ∑' i, X 1 i ^ b := by
    intro b hb; simpa using dual b 1 hb le_rfl
  have hSlow : ∀ b, 1 ≤ b → M ^ b ≤ ∑' i, X b i := by
    intro b hb; rw [hS1 b hb]
    exact (summable_pow (h0 1 le_rfl) (hs 1 le_rfl) hb).le_tsum 0
      fun j _ => pow_nonneg (h0 1 le_rfl _) _
  have hSup : ∀ b, q ≤ b → ∑' i, X b i ≤ ((q : ℝ) + 1) * M ^ b := by
    intro b hb
    rw [hS1 b (by omega), split 1 b le_rfl (by omega)]
    have h1 : ∑ i ∈ range q, X 1 i ^ b ≤ q * M ^ b := by
      calc _ ≤ ∑ _i ∈ range q, M ^ b := sum_le_sum fun i _ =>
            pow_le_pow_left₀ (h0 1 le_rfl _) (ha 1 le_rfl (Nat.zero_le i)) _
        _ = _ := by simp
    have h2 := tail 1 b le_rfl (by omega) hb
    have h3 : ρ * M ^ b ≤ 1 * M ^ b := mul_le_mul_of_nonneg_right hρ1 (by positivity)
    linarith
  -- the leading weight at `c` is at most `M ^ c`
  have hbase : ∀ c, 1 ≤ c → X c 0 ≤ M ^ c := by
    intro c hc
    refine base_le (C := ((q : ℝ) + 1) ^ c) (by positivity) q fun b hb => ?_
    have hb1 : 1 ≤ b := by omega
    calc X c 0 ^ b ≤ ∑' i, X c i ^ b :=
          (summable_pow (h0 c hc) (hs c hc) hb1).le_tsum 0 fun j _ => pow_nonneg (h0 c hc _) _
      _ = ∑' i, X b i ^ c := dual c b hc hb1
      _ ≤ (∑' i, X b i) ^ c := tsum_pow_le (h0 b hb1) (hs b hb1) hc
      _ ≤ (((q : ℝ) + 1) * M ^ b) ^ c :=
          pow_le_pow_left₀ (tsum_nonneg (h0 b hb1)) (hSup b hb) _
      _ = ((q : ℝ) + 1) ^ c * (M ^ c) ^ b := by
          rw [mul_pow, ← pow_mul, ← pow_mul, mul_comm b c]
  -- normalised exponentials
  set g : ℕ → ℕ → ℝ := fun c b => ∑ i ∈ range q, (X c i / M ^ c) ^ b with hg
  have hu : ∀ c, 1 ≤ c → ∀ i, 0 ≤ X c i / M ^ c ∧ X c i / M ^ c ≤ 1 := by
    intro c hc i
    refine ⟨div_nonneg (h0 c hc i) (by positivity), ?_⟩
    rw [div_le_one (by positivity)]
    exact (ha c hc (Nat.zero_le i)).trans (hbase c hc)
  set F : ℕ → ℝ := fun b => newt (fun c => g c b) (q + 1) with hF
  have hFexp : ExpSum ((q + 1) ^ (q + 1)) F := by
    refine newt_expSum q g (q + 1) fun c hc _ => ?_
    refine ⟨q, fun _ => 1, fun j => X c j / M ^ c, le_rfl, fun j => hu c hc _, fun b => ?_⟩
    simp only [hg, one_mul, Finset.sum_range]
  set E : ℕ → ℝ := fun b => esym (q + 1) (fun i => (M ^ b)⁻¹ * X b i) with hE
  have hEval : ∀ b, E b = ((M ^ b)⁻¹) ^ (q + 1) * esym (q + 1) (X b) := fun b => esym_smul _ _ _
  -- comparison of `E` and `F`
  have hEF : ∀ b, q ≤ b → |E b - F b| ≤ ((q : ℝ) + 1) ^ (q + 2) * ρ := by
    intro b hb
    have hb1 : 1 ≤ b := by omega
    have hMb : 0 < (M ^ b)⁻¹ := by positivity
    have e1 : E b = newt (fun c => ∑' i, ((M ^ b)⁻¹ * X b i) ^ c) (q + 1) :=
      esym_eq_newt (fun i => mul_nonneg hMb.le (h0 b hb1 i)) ((hs b hb1).mul_left _) _
    have e2 : ∀ c, 1 ≤ c → c ≤ q + 1 → ∑' i, ((M ^ b)⁻¹ * X b i) ^ c =
        g c b + ((M ^ c) ^ b)⁻¹ * ∑' i, X c (i + q) ^ b := by
      intro c hc _
      have : ((M ^ b)⁻¹) ^ c = ((M ^ c) ^ b)⁻¹ := by
        rw [inv_pow, ← pow_mul, ← pow_mul, mul_comm]
      simp only [mul_pow]
      rw [tsum_mul_left, dual b c hb1 hc, split c b hc hb1, this, mul_add, mul_sum, hg]
      congr 1
      refine sum_congr rfl fun i _ => ?_
      rw [div_pow]; ring
    have e3 : ∀ c, 1 ≤ c → c ≤ q + 1 → 0 ≤ ((M ^ c) ^ b)⁻¹ * ∑' i, X c (i + q) ^ b ∧
        ((M ^ c) ^ b)⁻¹ * ∑' i, X c (i + q) ^ b ≤ ρ := by
      intro c hc hcq
      have hpos : 0 < (M ^ c) ^ b := by positivity
      refine ⟨mul_nonneg (by positivity) (tail0 c b hc), ?_⟩
      rw [inv_mul_le_iff₀ hpos, mul_comm]
      refine (tail c b hc (by omega) hb).trans (mul_le_mul_of_nonneg_left ?_ hρ0)
      exact pow_le_pow_left₀ (h0 c hc 0) (hbase c hc) b
    have e4 : ∀ c, 1 ≤ c → 0 ≤ g c b ∧ g c b ≤ q := by
      intro c hc
      refine ⟨sum_nonneg fun i _ => pow_nonneg (hu c hc i).1 _, ?_⟩
      calc g c b ≤ ∑ _i ∈ range q, (1 : ℝ) :=
            sum_le_sum fun i _ => pow_le_one₀ (hu c hc i).1 (hu c hc i).2
        _ = q := by simp
    have h1 := newt_lip (p := fun c => ∑' i, ((M ^ b)⁻¹ * X b i) ^ c) (p' := fun c => g c b)
      (P := (q : ℝ) + 1) (ρ := ρ) hq2 hρ0 (q + 1)
      (fun c h1 h2 => by
        simp only [e2 c h1 h2]
        rw [abs_of_nonneg (add_nonneg (e4 c h1).1 (e3 c h1 h2).1)]
        linarith [(e4 c h1).2, (e3 c h1 h2).2])
      (fun c h1 h2 => by
        rw [abs_of_nonneg (e4 c h1).1]; linarith [(e4 c h1).2])
      (fun c h1 h2 => by
        simp only [e2 c h1 h2, add_sub_cancel_left]
        rw [abs_of_nonneg (e3 c h1 h2).1]; exact (e3 c h1 h2).2)
    rw [e1]
    refine h1.trans (le_of_eq ?_)
    push_cast; ring
  -- `F` is small on the sampled range
  have hFs : ∀ b, q ≤ b → b ≤ B → |F b| ≤ 2 * ((q : ℝ) + 1) ^ (q + 2) * ρ := by
    intro b hb hbB
    have hb1 : 1 ≤ b := by omega
    have hMb : 0 < M ^ b := by positivity
    have h1 : E b ≤ ((q : ℝ) + 1) ^ (q + 2) * ρ := by
      have hX : (M ^ b)⁻¹ * X b 0 ≤ (q : ℝ) + 1 := by
        rw [inv_mul_le_iff₀ hMb, mul_comm]
        exact ((hs b hb1).le_tsum 0 fun j _ => h0 b hb1 j).trans (hSup b hb)
      calc E b ≤ ((M ^ b)⁻¹) ^ (q + 1) * (ρ * X b 0 ^ (q + 1)) := by
            rw [hEval]; exact mul_le_mul_of_nonneg_left (h b hb1 hbB) (by positivity)
        _ = ρ * ((M ^ b)⁻¹ * X b 0) ^ (q + 1) := by rw [mul_pow]; ring
        _ ≤ ρ * ((q : ℝ) + 1) ^ (q + 1) := mul_le_mul_of_nonneg_left
            (pow_le_pow_left₀ (mul_nonneg (by positivity) (h0 b hb1 0)) hX _) hρ0
        _ ≤ ρ * ((q : ℝ) + 1) ^ (q + 2) := mul_le_mul_of_nonneg_left
            (pow_le_pow_right₀ hq2 (by omega)) hρ0
        _ = _ := mul_comm _ _
    have h2 : 0 ≤ E b := by
      rw [hEval]; exact mul_nonneg (by positivity) (esym_nonneg (h0 b hb1) _)
    have h3 := abs_le.mp (hEF b hb)
    rw [abs_le]; constructor <;> linarith [h3.1, h3.2]
  -- extrapolation
  have hb1 : 1 ≤ b := by omega
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le hqb
  have hF2 := hFexp.extrap (M := 2 * ((q : ℝ) + 1) ^ (q + 2) * ρ) (by positivity) q
    (fun m hm => hFs (q + m) (by omega) (by omega)) m
  have h9 : (3 : ℝ) ^ m ≤ 9 ^ B := by
    calc (3 : ℝ) ^ m ≤ 3 ^ (2 * B) := pow_le_pow_right₀ (by norm_num) (by omega)
      _ = 9 ^ B := by rw [pow_mul]; norm_num
  have h91 : (1 : ℝ) ≤ 9 ^ B := one_le_pow₀ (by norm_num)
  have hD0 : 0 ≤ ((q : ℝ) + 1) ^ (q + 2) * ρ := by positivity
  have hEfin : E (q + m) ≤ cC q B * ρ := by
    have h3 := (abs_le.mp (hEF (q + m) hqb)).2
    have h4 := (le_abs_self _).trans hF2
    have h5 : 3 ^ m * (2 * ((q : ℝ) + 1) ^ (q + 2) * ρ) ≤
        9 ^ B * (2 * (((q : ℝ) + 1) ^ (q + 2) * ρ)) := by
      rw [mul_assoc 2]; exact mul_le_mul_of_nonneg_right h9 (by positivity)
    have h6 : 1 * (((q : ℝ) + 1) ^ (q + 2) * ρ) ≤ 9 ^ B * (((q : ℝ) + 1) ^ (q + 2) * ρ) :=
      mul_le_mul_of_nonneg_right h91 hD0
    have e : cC q B * ρ = 9 ^ B * (2 * (((q : ℝ) + 1) ^ (q + 2) * ρ))
        + 9 ^ B * (((q : ℝ) + 1) ^ (q + 2) * ρ) := by unfold cC; ring
    rw [e]; linarith
  have hMb : 0 < M ^ (q + m) := by positivity
  have hCρ : 0 ≤ cC q B * ρ := by unfold cC; positivity
  calc esym (q + 1) (X (q + m)) = (M ^ (q + m)) ^ (q + 1) * E (q + m) := by
        rw [hEval, ← mul_assoc, ← mul_pow, mul_inv_cancel₀ hMb.ne', one_pow, one_mul]
    _ ≤ (M ^ (q + m)) ^ (q + 1) * (cC q B * ρ) := mul_le_mul_of_nonneg_left hEfin (by positivity)
    _ ≤ (∑' i, X (q + m) i) ^ (q + 1) * (cC q B * ρ) :=
        mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hMb.le (hSlow _ hb1) _) hCρ
    _ = _ := mul_comm _ _

lemma cC_one_le (q B : ℕ) : 1 ≤ cC q B := by
  have h1 : (1 : ℝ) ≤ 9 ^ B := one_le_pow₀ (by norm_num)
  have h2 : (1 : ℝ) ≤ ((q : ℝ) + 1) ^ (q + 2) :=
    one_le_pow₀ (by have : (0 : ℝ) ≤ q := Nat.cast_nonneg q; linarith)
  unfold cC; nlinarith

lemma two_le_pref {q : ℕ} (hq : 1 ≤ q) : 2 ≤ (2 * (q : ℝ)) ^ (q + 1) := by
  have h1 : (1 : ℝ) ≤ q := by exact_mod_cast hq
  calc (2 : ℝ) ≤ 2 * q := by linarith
    _ = (2 * (q : ℝ)) ^ 1 := (pow_one _).symm
    _ ≤ _ := pow_le_pow_right₀ (by linarith) (by omega)

lemma cA_one_le {q : ℕ} (hq : 1 ≤ q) (B : ℕ) : 1 ≤ cA q B := by
  have h1 := cC_one_le q B
  have h2 := two_le_pref hq
  unfold cA; nlinarith

/-- `2^q (q+1)! ≤ A`. -/
lemma fact_le_cA {q : ℕ} (hq : 1 ≤ q) (B : ℕ) :
    (2 : ℝ) ^ q * Nat.factorial (q + 1) ≤ cA q B := by
  have h1 : (1 : ℝ) ≤ q := by exact_mod_cast hq
  have h2 : (2 : ℝ) ^ q ≤ (2 * (q : ℝ)) ^ (q + 1) :=
    (pow_le_pow_right₀ (by norm_num) (by omega : q ≤ q + 1)).trans
      (pow_le_pow_left₀ (by norm_num) (by linarith) _)
  have h3 : ((Nat.factorial (q + 1) : ℕ) : ℝ) ≤ ((q : ℝ) + 1) ^ (q + 2) := by
    have : ((Nat.factorial (q + 1) : ℕ) : ℝ) ≤ ((q : ℝ) + 1) ^ (q + 1) := by
      exact_mod_cast Nat.factorial_le_pow (q + 1)
    exact this.trans (pow_le_pow_right₀ (by linarith) (by omega))
  have h4 : (1 : ℝ) ≤ 9 ^ B := one_le_pow₀ (by norm_num)
  have h5 : ((q : ℝ) + 1) ^ (q + 2) ≤ cC q B := by
    have : 0 ≤ ((q : ℝ) + 1) ^ (q + 2) := by positivity
    unfold cC; nlinarith
  unfold cA
  exact mul_le_mul h2 (h3.trans h5) (by positivity) (by positivity)

/-- **Step Lemma.** Enlarging one transverse side from the range `1..B` to `1..2B`
multiplies the bound on `R` by at most `A`. -/
theorem step_lemma (X : ℕ → ℕ → ℝ) (h0 : ∀ b, 1 ≤ b → ∀ i, 0 ≤ X b i)
    (hs : ∀ b, 1 ≤ b → Summable (X b)) (ha : ∀ b, 1 ≤ b → Antitone (X b))
    (hx : ∀ b, 1 ≤ b → 0 < X b 0)
    (dual : ∀ b c, 1 ≤ b → 1 ≤ c → ∑' i, X b i ^ c = ∑' i, X c i ^ b)
    {q B : ℕ} (hq : 1 ≤ q) (hB : q + (q + 1) ^ (q + 1) ≤ B + 1) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hA : cA q B * ρ * (2 ^ q * Nat.factorial (q + 1)) ≤ 1)
    (h : ∀ b, 1 ≤ b → b ≤ B → esym (q + 1) (X b) ≤ ρ * X b 0 ^ (q + 1))
    (b : ℕ) (hb : 1 ≤ b) (hb2 : b ≤ 2 * B) :
    esym (q + 1) (X b) ≤ cA q B * ρ * X b 0 ^ (q + 1) := by
  have hA1 := cA_one_le hq B
  have hf : (1 : ℝ) ≤ 2 ^ q * Nat.factorial (q + 1) := by
    have h1 : (1 : ℝ) ≤ 2 ^ q := one_le_pow₀ (by norm_num)
    have h2 : (1 : ℝ) ≤ Nat.factorial (q + 1) := by exact_mod_cast Nat.factorial_pos (q + 1)
    nlinarith
  have hρA : ρ ≤ cA q B * ρ := by nlinarith
  have hAρ : 0 ≤ cA q B * ρ := by positivity
  have hρ1 : ρ ≤ 1 := by nlinarith
  by_cases hbB : b ≤ B
  · exact (h b hb hbB).trans (mul_le_mul_of_nonneg_right hρA (pow_nonneg (h0 b hb 0) _))
  · have hpos : 1 ≤ (q + 1) ^ (q + 1) := Nat.one_le_pow _ _ (by omega)
    have h1 := step_core X h0 hs ha hx dual hq hB hρ1 h b (by omega) hb2
    have h2 : cC q B * ρ * (2 ^ q * Nat.factorial (q + 1)) < 1 := by
      have h3 := two_le_pref hq
      have h4 : 0 ≤ cC q B * ρ * (2 ^ q * Nat.factorial (q + 1)) := by
        have := cC_one_le q B; positivity
      have h5 : cA q B * ρ * (2 ^ q * Nat.factorial (q + 1)) =
          (2 * (q : ℝ)) ^ (q + 1) * (cC q B * ρ * (2 ^ q * Nat.factorial (q + 1))) := by
        unfold cA; ring
      rw [h5] at hA
      nlinarith
    have h3 := L3 (h0 b hb) (hs b hb) (ha b hb) (hx b hb) h2 h1
    refine h3.trans (le_of_eq ?_)
    unfold cA; ring

end QV.WeakBox
