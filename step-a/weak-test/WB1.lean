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
