import Mathlib

/-!
# Decreasing rearrangement of a summable sequence, and uniqueness

* `exists_reorder`: a nonnegative summable sequence `q` can be listed in decreasing order,
  without changing any of the power sums `∑ q i ^ a`, `a ≥ 1`.
* `unique_of_power_sums`: a decreasing nonnegative summable sequence is determined by its
  power sums.
-/

namespace QV.LatticeGauge

open Finset Filter Topology

/-- Outside a finite set `s` a nonnegative summable sequence has a largest member. -/
lemma exists_max_off {q : ℕ → ℝ} (h0 : ∀ i, 0 ≤ q i) (hs : Summable q) (s : Finset ℕ) :
    ∃ i, i ∉ s ∧ ∀ j, j ∉ s → q j ≤ q i := by
  by_cases h : ∃ j, j ∉ s ∧ 0 < q j
  · obtain ⟨j0, hj0, hpos⟩ := h
    have hfin : {j | q j0 ≤ q j}.Finite := by
      have h1 := hs.tendsto_cofinite_zero.eventually (gt_mem_nhds hpos)
      rw [Filter.eventually_cofinite] at h1
      simpa only [not_lt] using h1
    obtain ⟨i, ⟨hi1, hi2⟩, hi⟩ := Set.exists_max_image ({j | q j0 ≤ q j} ∩ {j | j ∉ s}) q
      (hfin.inter_of_left _) ⟨j0, le_refl (q j0), hj0⟩
    refine ⟨i, hi2, fun j hj => ?_⟩
    rcases le_total (q j0) (q j) with h2 | h2
    · exact hi j ⟨h2, hj⟩
    · exact h2.trans hi1
  · obtain ⟨i, hi⟩ := Infinite.exists_notMem_finset s
    refine ⟨i, hi, fun j hj => ?_⟩
    have h2 : ¬ 0 < q j := fun h3 => h ⟨j, hj, h3⟩
    exact (not_lt.mp h2).trans (h0 i)

/-- **Decreasing rearrangement.** -/
theorem exists_reorder {q : ℕ → ℝ} (h0 : ∀ i, 0 ≤ q i) (hs : Summable q) :
    ∃ x : ℕ → ℝ, (∀ i, 0 ≤ x i) ∧ Antitone x ∧ Summable x ∧
      ∀ (a : ℕ) (S : ℝ), 1 ≤ a → HasSum (fun i => q i ^ a) S → HasSum (fun i => x i ^ a) S := by
  classical
  choose g hg1 hg2 using exists_max_off h0 hs
  -- `S n` is the set of the first `n` chosen indices, `g (S n)` the next one
  let S : ℕ → Finset ℕ := fun n => Nat.rec ∅ (fun _ s => insert (g s) s) n
  have hS : ∀ n, S (n + 1) = insert (g (S n)) (S n) := fun n => rfl
  have hmono : Monotone S := monotone_nat_of_le_succ fun n => by
    rw [hS]; exact subset_insert _ _
  let e : ℕ → ℕ := fun n => g (S n)
  have hlt : ∀ m n, m < n → e m ∈ S n := fun m n hmn =>
    hmono (Nat.succ_le_of_lt hmn) (by rw [Nat.succ_eq_add_one, hS]; exact mem_insert_self _ _)
  have hinj : Function.Injective e := by
    intro m n hmn
    rcases lt_trichotomy m n with h | h | h
    · exact absurd (hmn ▸ hlt m n h : e n ∈ S n) (hg1 (S n))
    · exact h
    · exact absurd (hmn ▸ hlt n m h : e m ∈ S m) (hg1 (S m))
  have hrange : ∀ n, ∀ j ∈ S n, j ∈ Set.range e := by
    intro n
    induction n with
    | zero => intro j hj; exact absurd hj (notMem_empty j)
    | succ n ih =>
      intro j hj
      rw [hS, mem_insert] at hj
      rcases hj with h | h
      · exact ⟨n, h.symm⟩
      · exact ih j h
  have hsum : Summable (q ∘ e) := hs.comp_injective hinj
  have hoff : ∀ j, j ∉ Set.range e → q j = 0 := by
    intro j hj
    refine le_antisymm ?_ (h0 j)
    exact ge_of_tendsto' hsum.tendsto_atTop_zero fun n => hg2 (S n) j fun h => hj (hrange n j h)
  refine ⟨q ∘ e, fun i => h0 _, antitone_nat_of_succ_le fun n => ?_, hsum, fun a T ha hT => ?_⟩
  · exact hg2 (S n) _ fun h => hg1 (S (n + 1)) (hmono n.le_succ h)
  · refine (hinj.hasSum_iff (f := fun i => q i ^ a) fun j hj => ?_).mpr hT
    simp only [hoff j hj]
    exact zero_pow (by omega)

/-- If `a ^ T ≤ C * b ^ T` for all `T ≥ 1` then `a ≤ b`. -/
lemma le_of_pow_le {a b C : ℝ} (hb : 0 ≤ b) (h : ∀ T : ℕ, 1 ≤ T → a ^ T ≤ C * b ^ T) :
    a ≤ b := by
  by_contra hcon
  have hab := not_le.mp hcon
  have ha : 0 < a := hb.trans_lt hab
  have h1 : Tendsto (fun T : ℕ => C * (b / a) ^ T) atTop (𝓝 (C * 0)) :=
    (tendsto_pow_atTop_nhds_zero_of_lt_one (by positivity) ((div_lt_one ha).mpr hab)).const_mul C
  rw [mul_zero] at h1
  obtain ⟨T, hT1, hT⟩ := ((eventually_ge_atTop 1).and (h1.eventually (gt_mem_nhds one_pos))).exists
  have h2 := h T hT1
  rw [div_pow, ← mul_div_assoc, div_lt_one (pow_pos ha T)] at hT
  linarith

/-- One half of uniqueness: compare the first members where two sequences could differ. -/
lemma le_of_power_sums {x y : ℕ → ℝ} (x0 : ∀ i, 0 ≤ x i) (xs : Summable x)
    (y0 : ∀ i, 0 ≤ y i) (ya : Antitone y) (ys : Summable y)
    (h : ∀ a : ℕ, 1 ≤ a → ∑' i, x i ^ a = ∑' i, y i ^ a) (n : ℕ)
    (hn : ∀ i < n, x i = y i) : x n ≤ y n := by
  have pw : ∀ {z : ℕ → ℝ}, (∀ i, 0 ≤ z i) → Summable z → ∀ a : ℕ, 1 ≤ a →
      Summable fun i => z i ^ a := by
    intro z z0 zs a ha
    refine Summable.of_nonneg_of_le (fun i => pow_nonneg (z0 i) a) (fun i => ?_)
      (zs.mul_left ((∑' j, z j) ^ (a - 1)))
    calc z i ^ a = z i ^ (a - 1) * z i := by rw [← pow_succ]; congr 1; omega
      _ ≤ _ := mul_le_mul_of_nonneg_right
        (pow_le_pow_left₀ (z0 i) (zs.le_tsum i fun j _ => z0 j) _) (z0 i)
  have tail : ∀ a : ℕ, 1 ≤ a → ∑' i, x (i + n) ^ a = ∑' i, y (i + n) ^ a := by
    intro a ha
    have h1 := (pw x0 xs a ha).sum_add_tsum_nat_add n
    have h2 := (pw y0 ys a ha).sum_add_tsum_nat_add n
    have h3 : ∑ i ∈ range n, x i ^ a = ∑ i ∈ range n, y i ^ a :=
      sum_congr rfl fun i hi => by rw [hn i (mem_range.mp hi)]
    have := h a ha
    linarith
  -- `x n ^ (T+1) ≤ ∑_{i ≥ n} y i ^ (T+1) ≤ y n ^ T * ∑_{i ≥ n} y i`
  have key : ∀ T : ℕ, x n ^ (T + 1) ≤ y n ^ T * ∑' i, y (i + n) := by
    intro T
    have s1 := (summable_nat_add_iff n).mpr (pw x0 xs (T + 1) (by omega))
    have s2 := (summable_nat_add_iff n).mpr (pw y0 ys (T + 1) (by omega))
    have s3 := (summable_nat_add_iff n).mpr ys
    calc x n ^ (T + 1) = x (0 + n) ^ (T + 1) := by rw [zero_add]
      _ ≤ ∑' i, x (i + n) ^ (T + 1) := s1.le_tsum 0 fun j _ => pow_nonneg (x0 _) _
      _ = ∑' i, y (i + n) ^ (T + 1) := tail _ (by omega)
      _ ≤ ∑' i, y n ^ T * y (i + n) := by
          refine s2.tsum_le_tsum (fun i => ?_) (s3.mul_left _)
          rw [pow_succ]
          exact mul_le_mul_of_nonneg_right
            (pow_le_pow_left₀ (y0 _) (ya (Nat.le_add_left n i)) T) (y0 _)
      _ = _ := tsum_mul_left
  rcases (x0 n).eq_or_lt with hx | hx
  · rw [← hx]; exact y0 n
  refine le_of_pow_le (C := (∑' i, y (i + n)) / x n) (y0 n) fun T _ => ?_
  have h1 := key T
  rw [pow_succ] at h1
  rw [div_mul_eq_mul_div, le_div_iff₀ hx]
  linarith

/-- **Uniqueness.**  Two decreasing nonnegative summable sequences with the same power sums
`∑ x i ^ a`, `a ≥ 1`, are equal. -/
theorem unique_of_power_sums {x y : ℕ → ℝ} (x0 : ∀ i, 0 ≤ x i) (xa : Antitone x)
    (xs : Summable x) (y0 : ∀ i, 0 ≤ y i) (ya : Antitone y) (ys : Summable y)
    (h : ∀ a : ℕ, 1 ≤ a → ∑' i, x i ^ a = ∑' i, y i ^ a) : x = y := by
  funext n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    exact le_antisymm (le_of_power_sums x0 xs y0 ya ys h n ih)
      (le_of_power_sums y0 ys x0 xa xs (fun a ha => (h a ha).symm) n fun i hi => (ih i hi).symm)

end QV.LatticeGauge
