import Mathlib

namespace QV.WeakBox

open Finset Topology
open Filter (Tendsto atTop)

/-- `k`-th elementary symmetric function of an infinite family: the sum over all
`k`-element subsets `s` of `ℕ` of the product of the `x i`, `i ∈ s`. -/
noncomputable def esym (k : ℕ) (x : ℕ → ℝ) : ℝ :=
  ∑' s : Finset ℕ, if s.card = k then ∏ i ∈ s, x i else 0

/-- Newton's recursion: the universal polynomial that gives `e_k` from the power
sums `p 1, ..., p k`. -/
noncomputable def newt (p : ℕ → ℝ) : ℕ → ℝ
  | 0 => 1
  | k + 1 => (∑ i : Fin (k + 1), (-1) ^ (i : ℕ) * newt p (k - i) * p (i + 1)) / (k + 1)
termination_by k => k
decreasing_by omega

lemma newt_zero (p : ℕ → ℝ) : newt p 0 = 1 := by rw [newt]

lemma newt_succ (p : ℕ → ℝ) (k : ℕ) : newt p (k + 1) =
    (∑ i ∈ range (k + 1), (-1) ^ i * newt p (k - i) * p (i + 1)) / (k + 1) := by
  rw [newt, Finset.sum_range]

section
variable {x : ℕ → ℝ}

lemma term_nonneg (h0 : ∀ i, 0 ≤ x i) (k : ℕ) (s : Finset ℕ) :
    0 ≤ if s.card = k then ∏ i ∈ s, x i else 0 := by
  split_ifs
  · exact prod_nonneg fun i _ => h0 i
  · exact le_rfl

lemma esym_summable (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (k : ℕ) :
    Summable fun s : Finset ℕ => if s.card = k then ∏ i ∈ s, x i else 0 := by
  refine Summable.of_nonneg_of_le (term_nonneg h0 k) (fun s => ?_)
    (summable_finsetProd_of_summable_nonneg h0 hs)
  split_ifs
  · exact le_rfl
  · exact prod_nonneg fun i _ => h0 i

lemma esym_nonneg (h0 : ∀ i, 0 ≤ x i) (k : ℕ) : 0 ≤ esym k x :=
  tsum_nonneg (term_nonneg h0 k)

lemma esym_tendsto (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (k : ℕ) :
    Tendsto (fun n => ∑ s ∈ powersetCard k (range n), ∏ i ∈ s, x i) atTop (𝓝 (esym k x)) := by
  have hT : Tendsto (fun n : ℕ => (range n).powerset) atTop atTop := by
    refine Filter.tendsto_atTop_finset_of_monotone (fun a b hab => ?_) (fun s => ?_)
    · exact powerset_mono.mpr (range_mono hab)
    · refine ⟨s.sup id + 1, ?_⟩
      rw [mem_powerset]
      intro i hi
      have : i ≤ s.sup id := le_sup (f := id) hi
      exact mem_range.mpr (by omega)
  have h := (esym_summable h0 hs k).hasSum.comp hT
  refine h.congr fun n => ?_
  simp only [Function.comp]
  rw [← sum_filter]
  refine sum_congr ?_ fun _ _ => rfl
  ext s; simp [mem_powersetCard]

lemma summable_pow (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) {k : ℕ} (hk : 1 ≤ k) :
    Summable fun i => x i ^ k := by
  have hle : ∀ i, x i ≤ ∑' j, x j := fun i => hs.le_tsum i fun j _ => h0 j
  refine Summable.of_nonneg_of_le (fun i => pow_nonneg (h0 i) k) (fun i => ?_)
    (hs.mul_left ((∑' j, x j) ^ (k - 1)))
  calc x i ^ k = x i ^ (k - 1) * x i := by rw [← pow_succ]; congr 1; omega
    _ ≤ _ := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (h0 i) (hle i) _) (h0 i)

/-- A power sum is at most the power of the sum. -/
lemma tsum_pow_le (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) {k : ℕ} (hk : 1 ≤ k) :
    ∑' i, x i ^ k ≤ (∑' i, x i) ^ k := by
  have hle : ∀ i, x i ≤ ∑' j, x j := fun i => hs.le_tsum i fun j _ => h0 j
  calc ∑' i, x i ^ k ≤ ∑' i, (∑' j, x j) ^ (k - 1) * x i := by
        refine (summable_pow h0 hs hk).tsum_le_tsum (fun i => ?_) (hs.mul_left _)
        calc x i ^ k = x i ^ (k - 1) * x i := by rw [← pow_succ]; congr 1; omega
          _ ≤ _ := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (h0 i) (hle i) _) (h0 i)
    _ = (∑' i, x i) ^ k := by
        rw [tsum_mul_left, ← pow_succ]; congr 1; omega

/-- Newton's identity for the first `n` members. -/
lemma newton_finite (x : ℕ → ℝ) (n k : ℕ) :
    ((k : ℝ) + 1) * ∑ s ∈ powersetCard (k + 1) (range n), ∏ i ∈ s, x i =
      ∑ i ∈ range (k + 1), (-1) ^ i *
        (∑ s ∈ powersetCard (k - i) (range n), ∏ i ∈ s, x i) * ∑ j ∈ range n, x j ^ (i + 1) := by
  have hrange : range n = (univ : Finset (Fin n)).map Fin.valEmbedding := by
    ext i; simp only [mem_range, mem_map, mem_univ, true_and, Fin.valEmbedding_apply]
    exact ⟨fun h => ⟨⟨i, h⟩, rfl⟩, fun ⟨j, hj⟩ => hj ▸ j.2⟩
  have hes : ∀ m, MvPolynomial.aeval (fun i : Fin n => x i) (MvPolynomial.esymm (Fin n) ℝ m) =
      ∑ s ∈ powersetCard m (range n), ∏ i ∈ s, x i := by
    intro m
    rw [hrange, powersetCard_map, sum_map, MvPolynomial.esymm, map_sum]
    refine sum_congr rfl fun s _ => ?_
    simp [map_prod, mapEmbedding_apply, prod_map]
  have hps : ∀ m, MvPolynomial.aeval (fun i : Fin n => x i) (MvPolynomial.psum (Fin n) ℝ m) =
      ∑ j ∈ range n, x j ^ m := by
    intro m
    rw [MvPolynomial.psum, map_sum, Finset.sum_range]
    simp
  have h := congrArg (MvPolynomial.aeval (fun i : Fin n => x i))
    (MvPolynomial.mul_esymm_eq_sum (Fin n) ℝ (k + 1))
  simp only [map_mul, map_sum, map_pow, map_neg, map_one, map_natCast, hes, hps] at h
  push_cast at h
  rw [h, mul_sum]
  symm
  refine sum_bij' (fun i _ => (k - i, i + 1)) (fun a _ => a.2 - 1) ?_ ?_ ?_ ?_ ?_
  · intro i hi
    have := mem_range.mp hi
    simp only [mem_filter, HasAntidiagonal.mem_antidiagonal]; omega
  · rintro ⟨a, b⟩ hab
    simp only [mem_filter, HasAntidiagonal.mem_antidiagonal] at hab
    simp only [mem_range]; omega
  · intro i _; simp
  · rintro ⟨a, b⟩ hab
    simp only [mem_filter, HasAntidiagonal.mem_antidiagonal] at hab
    simp only [Prod.mk.injEq]; omega
  · intro i hi
    have hi' := mem_range.mp hi
    have hsgn : ((-1 : ℝ)) ^ (k + 1 + 1) * (-1) ^ (k - i) = (-1) ^ i := by
      rw [← pow_add]
      have : k + 1 + 1 + (k - i) = i + 2 * (k - i + 1) := by omega
      rw [this, pow_add, pow_mul]; norm_num
    simp only
    rw [← hsgn]; ring

/-- `e_k` is the Newton polynomial in the power sums (so, for a box family, a
polynomial in partition functions). -/
theorem esym_eq_newt (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (k : ℕ) :
    esym k x = newt (fun c => ∑' i, x i ^ c) k := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    cases k with
    | zero =>
      rw [newt_zero]
      refine tendsto_nhds_unique (esym_tendsto h0 hs 0) ?_
      simp
    | succ k =>
      rw [newt_succ, eq_div_iff (by positivity), mul_comm]
      have h1 := (esym_tendsto h0 hs (k + 1)).const_mul ((k : ℝ) + 1)
      have h2 : Tendsto (fun n => ∑ i ∈ range (k + 1), (-1) ^ i *
          (∑ s ∈ powersetCard (k - i) (range n), ∏ i ∈ s, x i) * ∑ j ∈ range n, x j ^ (i + 1))
          atTop (𝓝 (∑ i ∈ range (k + 1), (-1) ^ i * esym (k - i) x * ∑' j, x j ^ (i + 1))) := by
        refine tendsto_finsetSum _ fun i _ => ?_
        exact ((esym_tendsto h0 hs (k - i)).const_mul _).mul
          (summable_pow h0 hs (by omega : 1 ≤ i + 1)).hasSum.tendsto_sum_nat
      have h3 := tendsto_nhds_unique h1 (h2.congr fun n => (newton_finite x n k).symm)
      rw [h3]
      refine sum_congr rfl fun i hi => ?_
      rw [ih (k - i) (by have := mem_range.mp hi; omega)]

/-- Homogeneity. -/
lemma esym_smul (a : ℝ) (k : ℕ) (x : ℕ → ℝ) : esym k (fun i => a * x i) = a ^ k * esym k x := by
  unfold esym
  rw [← tsum_mul_left]
  refine tsum_congr fun s => ?_
  split_ifs with h
  · rw [prod_mul_distrib, prod_const, h]
  · simp

/-- **(L1)** `e_k(x²) ≤ e_k(x)²`. -/
theorem L1 (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (k : ℕ) :
    esym k (fun i => x i ^ 2) ≤ esym k x ^ 2 := by
  have e : ∀ s : Finset ℕ, (if s.card = k then ∏ i ∈ s, x i ^ 2 else 0) =
      (if s.card = k then ∏ i ∈ s, x i else 0) ^ 2 := by
    intro s; split_ifs
    · rw [prod_pow]
    · simp
  have hle : ∀ s : Finset ℕ, (if s.card = k then ∏ i ∈ s, x i else 0) ≤ esym k x :=
    fun s => (esym_summable h0 hs k).le_tsum s fun t _ => term_nonneg h0 k t
  have hb : ∀ s : Finset ℕ, (if s.card = k then ∏ i ∈ s, x i else 0) ^ 2 ≤
      esym k x * (if s.card = k then ∏ i ∈ s, x i else 0) := fun s => by
    rw [sq]; exact mul_le_mul_of_nonneg_right (hle s) (term_nonneg h0 k s)
  have hm := (esym_summable h0 hs k).mul_left (esym k x)
  calc esym k (fun i => x i ^ 2)
      = ∑' s : Finset ℕ, (if s.card = k then ∏ i ∈ s, x i else 0) ^ 2 := tsum_congr e
    _ ≤ ∑' s : Finset ℕ, esym k x * (if s.card = k then ∏ i ∈ s, x i else 0) :=
        (Summable.of_nonneg_of_le (fun s => sq_nonneg _) hb hm).tsum_le_tsum hb hm
    _ = esym k x ^ 2 := by rw [tsum_mul_left, sq]; rfl

/-- `e_{q+1}(x) ≥ x_0 x_q^{q-1} ∑_{i ≥ q} x_i` for a decreasing family. -/
lemma esym_ge_tail (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (ha : Antitone x) {q : ℕ} (hq : 1 ≤ q) :
    x 0 * x q ^ (q - 1) * ∑' i, x (i + q) ≤ esym (q + 1) x := by
  have hinj : Function.Injective fun i : ℕ => insert (i + q) (range q) := by
    intro i j hij
    have h1 : i + q ∈ insert (j + q) (range q) := by
      have : i + q ∈ insert (i + q) (range q) := mem_insert_self _ _
      simpa only [hij] using this
    rcases mem_insert.mp h1 with h | h
    · omega
    · have := mem_range.mp h; omega
  have h1 := tsum_comp_le_tsum_of_inj (esym_summable h0 hs (q + 1)) (term_nonneg h0 (q + 1)) hinj
  refine le_trans ?_ h1
  rw [← tsum_mul_left]
  have hs' : Summable fun i => x (i + q) := (summable_nat_add_iff q).mpr hs
  refine (hs'.mul_left _).tsum_le_tsum (fun i => ?_)
    ((esym_summable h0 hs (q + 1)).comp_injective hinj)
  have hni : i + q ∉ range q := by simp
  simp only [Function.comp, card_insert_of_notMem hni, card_range, if_true, prod_insert hni]
  rw [mul_comm]
  refine mul_le_mul_of_nonneg_left ?_ (h0 _)
  obtain ⟨r, rfl⟩ : ∃ r, q = r + 1 := ⟨q - 1, by omega⟩
  rw [prod_range_succ', mul_comm, Nat.add_sub_cancel]
  refine mul_le_mul_of_nonneg_right ?_ (h0 0)
  calc x (r + 1) ^ r = ∏ _i ∈ range r, x (r + 1) := by simp
    _ ≤ _ := prod_le_prod (fun _ _ => h0 _) fun j hj => ha (by have := mem_range.mp hj; omega)

/-- **(L2)**, first part: the tail power sums are bounded by `ρ`. -/
theorem L2_tail (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (ha : Antitone x) (hx : 0 < x 0)
    {q : ℕ} (hq : 1 ≤ q) {ρ : ℝ} (h : esym (q + 1) x ≤ ρ * x 0 ^ (q + 1)) {b : ℕ} (hb : q ≤ b) :
    ∑' i, x (i + q) ^ b ≤ ρ * x 0 ^ b := by
  have hs' : Summable fun i => x (i + q) := (summable_nat_add_iff q).mpr hs
  have h1 := (esym_ge_tail h0 hs ha hq).trans h
  have hT0 : 0 ≤ ∑' i, x (i + q) := tsum_nonneg fun i => h0 _
  have h2 : x q ^ (q - 1) * ∑' i, x (i + q) ≤ ρ * x 0 ^ q := by
    have : x 0 * (x q ^ (q - 1) * ∑' i, x (i + q)) ≤ x 0 * (ρ * x 0 ^ q) := by
      calc _ = x 0 * x q ^ (q - 1) * ∑' i, x (i + q) := by ring
        _ ≤ ρ * x 0 ^ (q + 1) := h1
        _ = _ := by ring
    exact le_of_mul_le_mul_left this hx
  have hbd : ∀ i, x (i + q) ^ b ≤ x 0 ^ (b - q) * x q ^ (q - 1) * x (i + q) := by
    intro i
    have e : x (i + q) ^ b = x (i + q) ^ (b - q) * x (i + q) ^ (q - 1) * x (i + q) := by
      rw [← pow_add, ← pow_succ]; congr 1; omega
    rw [e]
    refine mul_le_mul_of_nonneg_right ?_ (h0 _)
    exact mul_le_mul (pow_le_pow_left₀ (h0 _) (ha (Nat.zero_le _)) _)
      (pow_le_pow_left₀ (h0 _) (ha (Nat.le_add_left _ _)) _) (pow_nonneg (h0 _) _)
      (pow_nonneg (h0 _) _)
  calc ∑' i, x (i + q) ^ b ≤ ∑' i, x 0 ^ (b - q) * x q ^ (q - 1) * x (i + q) :=
        (summable_pow (fun i => h0 _) hs' (by omega)).tsum_le_tsum hbd (hs'.mul_left _)
    _ = x 0 ^ (b - q) * (x q ^ (q - 1) * ∑' i, x (i + q)) := by rw [tsum_mul_left]; ring
    _ ≤ x 0 ^ (b - q) * (ρ * x 0 ^ q) := mul_le_mul_of_nonneg_left h2 (pow_nonneg (h0 0) _)
    _ = ρ * x 0 ^ b := by
        rw [mul_left_comm, ← pow_add]; congr 2; omega

/-- **(L2)**, second part: `x_{q+1}^q ≤ R x_1^q` (indices start at `0` here). -/
theorem L2_weight (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (ha : Antitone x) (hx : 0 < x 0)
    {q : ℕ} (hq : 1 ≤ q) {ρ : ℝ} (h : esym (q + 1) x ≤ ρ * x 0 ^ (q + 1)) :
    x q ^ q ≤ ρ * x 0 ^ q := by
  have h1 := L2_tail h0 hs ha hx hq h (le_refl q)
  have hs' : Summable fun i => x (i + q) := (summable_nat_add_iff q).mpr hs
  have h2 := (summable_pow (fun i => h0 _) hs' hq).le_tsum 0 fun j _ => pow_nonneg (h0 _) _
  simp only [Nat.zero_add] at h2
  exact h2.trans h1

/-- Double counting of pairs (set, element). -/
lemma pair_count (x : ℕ → ℝ) (T : Finset ℕ) (k : ℕ) :
    ∑ s ∈ powersetCard k T, (∏ i ∈ s, x i) * ∑ i ∈ T \ s, x i =
      ((k : ℝ) + 1) * ∑ s ∈ powersetCard (k + 1) T, ∏ i ∈ s, x i := by
  have h2 : ((k : ℝ) + 1) * ∑ s ∈ powersetCard (k + 1) T, ∏ i ∈ s, x i =
      ∑ s ∈ powersetCard (k + 1) T, ∑ _i ∈ s, ∏ i ∈ s, x i := by
    rw [mul_sum]
    refine sum_congr rfl fun s hs => ?_
    rw [sum_const, (mem_powersetCard.mp hs).2, nsmul_eq_mul]; push_cast; ring
  rw [h2]
  simp only [mul_sum]
  rw [sum_sigma', sum_sigma']
  refine sum_bij' (fun a _ => ⟨insert a.2 a.1, a.2⟩) (fun a _ => ⟨a.1.erase a.2, a.2⟩) ?_ ?_ ?_ ?_ ?_
  · rintro ⟨s, i⟩ h
    simp only [mem_sigma, mem_powersetCard, mem_sdiff] at h ⊢
    exact ⟨⟨insert_subset h.2.1 h.1.1, by rw [card_insert_of_notMem h.2.2, h.1.2]⟩,
      mem_insert_self _ _⟩
  · rintro ⟨s, i⟩ h
    simp only [mem_sigma, mem_powersetCard, mem_sdiff] at h ⊢
    exact ⟨⟨(erase_subset _ _).trans h.1.1, by rw [card_erase_of_mem h.2, h.1.2]; rfl⟩,
      h.1.1 h.2, notMem_erase _ _⟩
  · rintro ⟨s, i⟩ h
    simp only [mem_sigma, mem_powersetCard, mem_sdiff] at h
    simp only [erase_insert h.2.2]
  · rintro ⟨s, i⟩ h
    simp only [mem_sigma, mem_powersetCard] at h
    simp only [insert_erase h.2]
  · rintro ⟨s, i⟩ h
    simp only [mem_sigma, mem_powersetCard, mem_sdiff] at h
    simp only [prod_insert h.2.2]; ring

/-- Choosing one more index: `(S - k m) e_k ≤ (k+1) e_{k+1}` if all `x i ≤ m`. -/
lemma esym_grow (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) {m : ℝ} (hm : ∀ i, x i ≤ m) (k : ℕ) :
    (∑' i, x i - k * m) * esym k x ≤ ((k : ℝ) + 1) * esym (k + 1) x := by
  have h1 := (hs.hasSum.tendsto_sum_nat.sub_const ((k : ℝ) * m)).mul (esym_tendsto h0 hs k)
  have h2 := (esym_tendsto h0 hs (k + 1)).const_mul ((k : ℝ) + 1)
  refine le_of_tendsto_of_tendsto' h1 h2 fun n => ?_
  rw [← pair_count, mul_sum]
  refine sum_le_sum fun s hs => ?_
  obtain ⟨hsT, hsc⟩ := mem_powersetCard.mp hs
  rw [mul_comm]
  refine mul_le_mul_of_nonneg_left ?_ (prod_nonneg fun i _ => h0 i)
  have e := sum_sdiff (f := x) hsT
  have : ∑ i ∈ s, x i ≤ k * m := by
    calc _ ≤ ∑ _i ∈ s, m := sum_le_sum fun i _ => hm i
      _ = k * m := by rw [sum_const, hsc, nsmul_eq_mul]
  linarith

lemma esym_zero (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) : esym 0 x = 1 := by
  rw [esym_eq_newt h0 hs, newt_zero]

/-- If the largest weight is at most `S/(2q)` then `(q+1)! e_{q+1} ≥ 2^{-q} S^{q+1}`. -/
lemma esym_lower (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) {q : ℕ} {m : ℝ}
    (hm : ∀ i, x i ≤ m) (hmS : 2 * q * m ≤ ∑' i, x i) (j : ℕ) (hj : j ≤ q) :
    (∑' i, x i) ^ (j + 1) ≤ 2 ^ j * (Nat.factorial (j + 1)) * esym (j + 1) x := by
  have hS0 : 0 ≤ ∑' i, x i := tsum_nonneg h0
  have hm0 : 0 ≤ m := (h0 0).trans (hm 0)
  induction j with
  | zero =>
    have := esym_grow h0 hs hm 0
    rw [esym_zero h0 hs] at this
    simpa using this
  | succ j ih =>
    have h1 := ih (by omega)
    have h2 := esym_grow h0 hs hm (j + 1)
    have h3 : (∑' i, x i) / 2 ≤ ∑' i, x i - ((j + 1 : ℕ) : ℝ) * m := by
      have : ((j + 1 : ℕ) : ℝ) * m ≤ q * m :=
        mul_le_mul_of_nonneg_right (by exact_mod_cast hj) hm0
      linarith
    have h4 := (mul_le_mul_of_nonneg_right h3 (esym_nonneg h0 (j + 1))).trans h2
    have hf : ((Nat.factorial (j + 1 + 1) : ℕ) : ℝ) = ((j + 1 : ℕ) + 1 : ℝ) * Nat.factorial (j + 1) := by
      rw [Nat.factorial_succ (j + 1)]; push_cast; ring
    calc (∑' i, x i) ^ (j + 1 + 1) = (∑' i, x i) ^ (j + 1) * ∑' i, x i := pow_succ _ _
      _ ≤ 2 ^ j * (Nat.factorial (j + 1)) * esym (j + 1) x * ∑' i, x i :=
          mul_le_mul_of_nonneg_right h1 hS0
      _ = 2 ^ (j + 1) * (Nat.factorial (j + 1)) * ((∑' i, x i) / 2 * esym (j + 1) x) := by ring
      _ ≤ 2 ^ (j + 1) * (Nat.factorial (j + 1)) *
          ((((j + 1 : ℕ) : ℝ) + 1) * esym (j + 1 + 1) x) :=
          mul_le_mul_of_nonneg_left h4 (by positivity)
      _ = _ := by rw [hf]; ring

/-- **(L3)** If `r = e_{q+1}/S^{q+1}` is small, then `R ≤ (2q)^{q+1} r`. -/
theorem L3 (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (ha : Antitone x) (hx : 0 < x 0)
    {q : ℕ} {ε : ℝ} (hε : ε * (2 ^ q * Nat.factorial (q + 1)) < 1)
    (h : esym (q + 1) x ≤ ε * (∑' i, x i) ^ (q + 1)) :
    esym (q + 1) x ≤ (2 * q) ^ (q + 1) * ε * x 0 ^ (q + 1) := by
  have hS : 0 < ∑' i, x i := lt_of_lt_of_le hx (hs.le_tsum 0 fun j _ => h0 j)
  have hSp : 0 < (∑' i, x i) ^ (q + 1) := by positivity
  have hε0 : 0 ≤ ε := by
    by_contra hneg
    have := mul_neg_of_neg_of_pos (not_le.mp hneg) hSp
    linarith [esym_nonneg h0 (q + 1)]
  have hlt : ∑' i, x i < 2 * q * x 0 := by
    by_contra hcon
    have h1 := esym_lower h0 hs (fun i => ha (Nat.zero_le i)) (not_lt.mp hcon) q le_rfl
    have h2 : (∑' i, x i) ^ (q + 1) ≤
        ε * (2 ^ q * Nat.factorial (q + 1)) * (∑' i, x i) ^ (q + 1) := by
      calc _ ≤ _ := h1
        _ ≤ 2 ^ q * (Nat.factorial (q + 1)) * (ε * (∑' i, x i) ^ (q + 1)) :=
            mul_le_mul_of_nonneg_left h (by positivity)
        _ = _ := by ring
    nlinarith
  calc _ ≤ _ := h
    _ ≤ ε * (2 * q * x 0) ^ (q + 1) :=
        mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hS.le hlt.le _) hε0
    _ = _ := by rw [mul_pow]; ring

/-- `r ≤ R`: the trivial half of (L3). -/
theorem L3_easy (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) {q : ℕ} {ε : ℝ} (hε : 0 ≤ ε)
    (h : esym (q + 1) x ≤ ε * x 0 ^ (q + 1)) :
    esym (q + 1) x ≤ ε * (∑' i, x i) ^ (q + 1) :=
  h.trans (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (h0 0) (hs.le_tsum 0 fun j _ => h0 j) _) hε)

end
end QV.WeakBox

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
