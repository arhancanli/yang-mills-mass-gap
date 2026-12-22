import Mathlib

/-!
# Step A: a finite box controls the full gap on the four-dimensional lattice

`L a` is the logarithm of the partition function of the periodic box with side
`2^(a μ) * n` in direction `μ`. Transfer positivity in direction `μ` says that
the three values obtained by doubling that side are power sums of one
nonnegative summable family (the powers of the transfer eigenvalues).
-/

namespace QV.YangMills

open Real

section Weights

variable {ι : Type*} {x : ι → ℝ}

/-- A nonnegative summable family with positive sum attains its maximum. -/
lemma exists_max (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (hpos : 0 < ∑' i, x i) :
    ∃ m, 0 < x m ∧ ∀ i, x i ≤ x m := by
  classical
  obtain ⟨j, hj⟩ : ∃ j, 0 < x j := by
    by_contra hcon
    push Not at hcon
    have : ∀ i, x i = 0 := fun i => le_antisymm (hcon i) (h0 i)
    simp [this] at hpos
  have hfin : {i | x j ≤ x i}.Finite := by
    have h := hs.tendsto_cofinite_zero.eventually (gt_mem_nhds hj)
    rw [Filter.eventually_cofinite] at h
    refine h.subset ?_
    intro i hi
    simpa using hi
  obtain ⟨m, hm, hmax⟩ :=
    hfin.toFinset.exists_max_image x ⟨j, by simp⟩
  have hjm : x j ≤ x m := by simpa using hm
  refine ⟨m, lt_of_lt_of_le hj hjm, fun i => ?_⟩
  by_cases hi : x j ≤ x i
  · exact hmax i (by simpa using hi)
  · exact le_trans (le_of_lt (not_le.mp hi)) hjm

lemma summable_pow (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (k : ℕ) (hk : 1 ≤ k) :
    Summable fun i => x i ^ k := by
  classical
  by_cases hpos : 0 < ∑' i, x i
  · obtain ⟨m, hm, hmax⟩ := exists_max h0 hs hpos
    refine Summable.of_nonneg_of_le (fun i => pow_nonneg (h0 i) k) (fun i => ?_)
      (hs.mul_left (x m ^ (k - 1)))
    calc x i ^ k = x i ^ (k - 1) * x i := by
          rw [← pow_succ]; congr 1; omega
      _ ≤ x m ^ (k - 1) * x i :=
          mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (h0 i) (hmax i) _) (h0 i)
  · have hz : ∀ i, x i = 0 := by
      have h1 : ∑' i, x i = 0 := le_antisymm (not_lt.mp hpos) (tsum_nonneg h0)
      have h2 := (hasSum_zero_iff_of_nonneg h0).mp (h1 ▸ hs.hasSum)
      intro i; exact congrFun h2 i
    have : (fun i => x i ^ k) = fun _ => 0 := by
      funext i; rw [hz i]; exact zero_pow (by omega)
    rw [this]; exact summable_zero

/-- Purity defect after one doubling is quadratically small, and it bounds
every non-maximal weight. -/
theorem purity (h0 : ∀ i, 0 ≤ x i) (hs : Summable x) (hpos : 0 < ∑' i, x i)
    {l0 l1 l2 : ℝ} (e0 : exp l0 = ∑' i, x i) (e1 : exp l1 = ∑' i, x i ^ 2)
    (e2 : exp l2 = ∑' i, x i ^ 4) :
    0 ≤ 2 * l0 - l1 ∧
    (2 * l0 - l1 ≤ 1 / 4 →
      2 * l1 - l2 ≤ 4 * (2 * l0 - l1) ^ 2 ∧
      ∃ m, 0 < x m ∧ ∀ i, i ≠ m → x i ≤ 2 * (2 * l0 - l1) * x m) := by
  classical
  obtain ⟨m, hm, hmax⟩ := exists_max h0 hs hpos
  have hs2 := summable_pow h0 hs 2 (by norm_num)
  have hs4 := summable_pow h0 hs 4 (by norm_num)
  set M := x m with hM
  set S1 := ∑' i, x i with hS1
  set S2 := ∑' i, x i ^ 2 with hS2
  set S4 := ∑' i, x i ^ 4 with hS4
  -- the part of the sum away from the maximum
  have hsplit : S1 = M + ∑' i, (if i = m then 0 else x i) := by
    simpa [hS1, hM] using hs.tsum_eq_add_tsum_ite m
  have hsplit2 : S2 = M ^ 2 + ∑' i, (if i = m then 0 else x i ^ 2) := by
    simpa [hS2, hM] using hs2.tsum_eq_add_tsum_ite m
  set r := ∑' i, (if i = m then 0 else x i) with hr
  set r2 := ∑' i, (if i = m then 0 else x i ^ 2) with hr2
  have hg0 : ∀ i, 0 ≤ (if i = m then 0 else x i) := by
    intro i; split_ifs <;> simp [h0]
  have hgs : Summable fun i => (if i = m then 0 else x i) :=
    Summable.of_nonneg_of_le hg0 (fun i => by split_ifs <;> simp [h0]) hs
  have hr0 : 0 ≤ r := tsum_nonneg hg0
  have hle : ∀ i, i ≠ m → x i ≤ r := by
    intro i hi
    have := hgs.le_tsum i (fun j _ => hg0 j)
    simpa [hi] using this
  have hg2s : Summable fun i => (if i = m then 0 else x i ^ 2) :=
    Summable.of_nonneg_of_le (fun i => by split_ifs <;> positivity)
      (fun i => by split_ifs <;> simp [sq_nonneg]) hs2
  have hr20 : 0 ≤ r2 := tsum_nonneg fun i => by split_ifs <;> positivity
  have hr2r : r2 ≤ r ^ 2 := by
    have h1 : r2 ≤ ∑' i, r * (if i = m then 0 else x i) := by
      refine hg2s.tsum_le_tsum (fun i => ?_) (hgs.mul_left r)
      split_ifs with hi
      · simp
      · rw [sq]; exact mul_le_mul_of_nonneg_right (hle i hi) (h0 i)
    rw [tsum_mul_left] at h1
    simpa [sq] using h1
  have hS2le : S2 ≤ M * S1 := by
    have h1 : S2 ≤ ∑' i, M * x i := by
      refine hs2.tsum_le_tsum (fun i => ?_) (hs.mul_left M)
      rw [sq]; exact mul_le_mul_of_nonneg_right (hmax i) (h0 i)
    rwa [tsum_mul_left] at h1
  have hS4ge : M ^ 4 ≤ S4 := by
    have := hs4.le_tsum m (fun j _ => pow_nonneg (h0 j) 4)
    simpa [hS4, hM] using this
  have hMS1 : M ≤ S1 := by rw [hsplit]; linarith
  have hS2pos : 0 < S2 := by rw [← e1]; exact exp_pos _
  set p := 2 * l0 - l1 with hp
  have hexpp : exp p = S1 ^ 2 / S2 := by
    rw [hp, exp_sub, e1, two_mul, exp_add, e0, sq]
  have hp0 : 0 ≤ p := by
    have : (1 : ℝ) ≤ exp p := by
      rw [hexpp, le_div_iff₀ hS2pos, one_mul]
      calc S2 ≤ M * S1 := hS2le
        _ ≤ S1 * S1 := mul_le_mul_of_nonneg_right hMS1 hpos.le
        _ = S1 ^ 2 := (sq _).symm
    simpa using (one_le_exp_iff.mp this)
  refine ⟨hp0, fun hp4 => ?_⟩
  -- S1 ≤ e^p * M
  have hkey : S1 ≤ exp p * M := by
    rw [hexpp, div_mul_eq_mul_div, le_div_iff₀ hS2pos]
    nlinarith [mul_le_mul_of_nonneg_left hS2le hpos.le]
  -- numerical bound e^p - 1 ≤ (4/3) p on [0, 1/4]
  have hexp : exp p ≤ 1 + 4 / 3 * p := by
    have h1 : 1 - p ≤ exp (-p) := by
      have := add_one_le_exp (-p); linarith
    have h2 : exp p * exp (-p) = 1 := by rw [← exp_add]; simp
    have h3 : exp p * (1 - p) ≤ 1 := by
      calc exp p * (1 - p) ≤ exp p * exp (-p) :=
            mul_le_mul_of_nonneg_left h1 (exp_pos p).le
        _ = 1 := h2
    have h4 : 0 < 1 - p := by linarith
    have h5 : exp p ≤ 1 / (1 - p) := by rwa [le_div_iff₀ h4]
    refine h5.trans ?_
    rw [div_le_iff₀ h4]
    nlinarith
  have hrM : r ≤ 4 / 3 * p * M := by
    have : M + r ≤ (1 + 4 / 3 * p) * M := by
      rw [← hsplit]; exact hkey.trans (mul_le_mul_of_nonneg_right hexp hm.le)
    nlinarith
  refine ⟨?_, m, hm, fun i hi => ?_⟩
  · -- 2 l1 - l2 = log (S2^2 / S4) ≤ log ((1 + u)^2), u = r2 / M^2
    have hS4pos : 0 < S4 := by rw [← e2]; exact exp_pos _
    set u := (4 / 3 * p) ^ 2 with hu
    have hu0 : 0 ≤ u := sq_nonneg _
    have hr2M : r2 ≤ u * M ^ 2 := by
      calc r2 ≤ r ^ 2 := hr2r
        _ ≤ (4 / 3 * p * M) ^ 2 := pow_le_pow_left₀ hr0 hrM 2
        _ = u * M ^ 2 := by rw [hu]; ring
    have hS2u : S2 ≤ (1 + u) * M ^ 2 := by rw [hsplit2]; linarith
    have hq : exp (2 * l1 - l2) ≤ exp (2 * u) := by
      have h1 : exp (2 * l1 - l2) = S2 ^ 2 / S4 := by
        rw [exp_sub, e2, two_mul, exp_add, e1, sq]
      rw [h1, div_le_iff₀ hS4pos]
      have h2 : S2 ^ 2 ≤ (1 + u) ^ 2 * S4 := by
        calc S2 ^ 2 ≤ ((1 + u) * M ^ 2) ^ 2 := pow_le_pow_left₀ hS2pos.le hS2u 2
          _ = (1 + u) ^ 2 * M ^ 4 := by ring
          _ ≤ (1 + u) ^ 2 * S4 := mul_le_mul_of_nonneg_left hS4ge (sq_nonneg _)
      refine h2.trans (mul_le_mul_of_nonneg_right ?_ hS4pos.le)
      have h3 : 1 + u ≤ exp u := by have := add_one_le_exp u; linarith
      calc (1 + u) ^ 2 ≤ exp u ^ 2 := pow_le_pow_left₀ (by linarith) h3 2
        _ = exp (2 * u) := by rw [← exp_nat_mul]; norm_num
    have := exp_le_exp.mp hq
    rw [hu] at this
    nlinarith [sq_nonneg p]
  · calc x i ≤ r := hle i hi
      _ ≤ 4 / 3 * p * M := hrM
      _ ≤ 2 * p * M := by nlinarith [mul_nonneg hp0 hm.le]

end Weights

/-- Transfer positivity for the family of dyadic periodic boxes in four
dimensions, together with invariance under permuting the axes. `T μ a` lists
the numbers `λ_i ^ (side in direction μ)`, where `λ_i` are the eigenvalues of
the transfer operator in direction `μ`. -/
structure BoxFamily where
  L : (Fin 4 → ℕ) → ℝ
  symm : ∀ (σ : Equiv.Perm (Fin 4)) a, L (a ∘ σ) = L a
  ι : Type
  T : Fin 4 → (Fin 4 → ℕ) → ι → ℝ
  nonneg : ∀ μ a i, 0 ≤ T μ a i
  summable : ∀ μ a, Summable (T μ a)
  z0 : ∀ μ a, exp (L a) = ∑' i, T μ a i
  z1 : ∀ μ a, exp (L (a + Pi.single μ 1)) = ∑' i, T μ a i ^ 2
  z2 : ∀ μ a, exp (L (a + Pi.single μ 2)) = ∑' i, T μ a i ^ 4

namespace BoxFamily

variable (B : BoxFamily)

/-- Value of `L` on a box given by four exponents. -/
def V (a b c d : ℕ) : ℝ := B.L ![a, b, c, d]

/-- The test: sixteen boxes against the doubled box. -/
def D (k : ℕ) : ℝ := 16 * B.V k k k k - B.V (k+1) (k+1) (k+1) (k+1)

lemma step (a b c d : ℕ) :
    0 ≤ 2 * B.V a b c d - B.V (a+1) b c d ∧
    (2 * B.V a b c d - B.V (a+1) b c d ≤ 1/4 →
      2 * B.V (a+1) b c d - B.V (a+2) b c d
        ≤ 4 * (2 * B.V a b c d - B.V (a+1) b c d)^2 ∧
      ∃ m, 0 < B.T 0 ![a,b,c,d] m ∧ ∀ i, i ≠ m →
        B.T 0 ![a,b,c,d] i ≤
          2 * (2 * B.V a b c d - B.V (a+1) b c d) * B.T 0 ![a,b,c,d] m) := by
  have h1 : (![a,b,c,d] + Pi.single 0 1 : Fin 4 → ℕ) = ![a+1,b,c,d] := by
    funext i; fin_cases i <;> simp
  have h2 : (![a,b,c,d] + Pi.single 0 2 : Fin 4 → ℕ) = ![a+2,b,c,d] := by
    funext i; fin_cases i <;> simp
  have e0 := B.z0 0 ![a,b,c,d]
  have e1 := B.z1 0 ![a,b,c,d]
  have e2 := B.z2 0 ![a,b,c,d]
  rw [h1] at e1; rw [h2] at e2
  exact purity (B.nonneg 0 _) (B.summable 0 _) (by rw [← e0]; exact exp_pos _) e0 e1 e2

lemma sw01 (a b c d : ℕ) : B.V a b c d = B.V b a c d := by
  have := B.symm (Equiv.swap 0 1) ![b,a,c,d]
  unfold V; rw [← this]; congr 1; funext i; fin_cases i <;> rfl

lemma sw02 (a b c d : ℕ) : B.V a b c d = B.V c b a d := by
  have := B.symm (Equiv.swap 0 2) ![c,b,a,d]
  unfold V; rw [← this]; congr 1; funext i; fin_cases i <;> rfl

lemma sw03 (a b c d : ℕ) : B.V a b c d = B.V d b c a := by
  have := B.symm (Equiv.swap 0 3) ![d,b,c,a]
  unfold V; rw [← this]; congr 1; funext i; fin_cases i <;> rfl

lemma sw23 (a b c d : ℕ) : B.V a b c d = B.V a b d c := by
  have := B.symm (Equiv.swap 2 3) ![a,b,d,c]
  unfold V; rw [← this]; congr 1; funext i; fin_cases i <;> rfl

/-- The arithmetic of one doubling, with all box values abstracted. -/
lemma arith {e x0 x1 x2 x3 y0 y1 y2 y3 : ℝ} (he : e ≤ 1/4096)
    (n0 : 0 ≤ x0) (n1 : 0 ≤ x1) (n2 : 0 ≤ x2) (n3 : 0 ≤ x3) (h0 : x0 ≤ e)
    (r1 : x1 ≤ 2 * x0 + y0) (r2 : x2 ≤ 2 * x1 + y1) (r3 : x3 ≤ 2 * x2 + y2)
    (s0 : x0 ≤ 1/4 → y0 ≤ 4 * x0^2) (s1 : x1 ≤ 1/4 → y1 ≤ 4 * x1^2)
    (s2 : x2 ≤ 1/4 → y2 ≤ 4 * x2^2) (s3 : x3 ≤ 1/4 → y3 ≤ 4 * x3^2) :
    8 * y0 + 4 * y1 + 2 * y2 + y3 ≤ 512 * e^2 := by
  have he0 : 0 ≤ e := n0.trans h0
  have ee : e^2 ≤ e / 4096 := by nlinarith
  have b0 := s0 (by linarith)
  have c0 : x0^2 ≤ e^2 := pow_le_pow_left₀ n0 h0 2
  have h1 : x1 ≤ 2.001 * e := by linarith
  have b1 := s1 (by linarith)
  have c1 : x1^2 ≤ 4.005 * e^2 := by
    have := pow_le_pow_left₀ n1 h1 2
    rw [mul_pow] at this
    linarith [sq_nonneg e]
  have h2 : x2 ≤ 4.007 * e := by linarith
  have b2 := s2 (by linarith)
  have c2 : x2^2 ≤ 16.057 * e^2 := by
    have := pow_le_pow_left₀ n2 h2 2
    rw [mul_pow] at this
    linarith [sq_nonneg e]
  have h3 : x3 ≤ 8.031 * e := by linarith
  have b3 := s3 (by linarith)
  have c3 : x3^2 ≤ 64.5 * e^2 := by
    have := pow_le_pow_left₀ n3 h3 2
    rw [mul_pow] at this
    linarith [sq_nonneg e]
  linarith [sq_nonneg e]

/-- One doubling of the whole four-dimensional box squares the test. -/
theorem doubling (k : ℕ) (h : B.D k ≤ 1/4096) :
    0 ≤ B.D k ∧ B.D (k+1) ≤ 512 * (B.D k)^2 := by
  -- first box: levels k; doubled levels k+1; four-fold levels k+2
  have p0 := (B.step k k k k).1
  have p1 := (B.step k (k+1) k k).1
  have p2 := (B.step k (k+1) (k+1) k).1
  have s0 := B.step k (k+1) (k+1) (k+1)
  have s1 := B.step k (k+2) (k+1) (k+1)
  have s2 := B.step k (k+2) (k+2) (k+1)
  have s3 := B.step k (k+2) (k+2) (k+2)
  have hD : B.D k = 8 * (2 * B.V k k k k - B.V (k+1) k k k)
      + 4 * (2 * B.V k (k+1) k k - B.V (k+1) (k+1) k k)
      + 2 * (2 * B.V k (k+1) (k+1) k - B.V (k+1) (k+1) (k+1) k)
      + (2 * B.V k (k+1) (k+1) (k+1) - B.V (k+1) (k+1) (k+1) (k+1)) := by
    unfold D
    rw [B.sw01 k (k+1) k k, B.sw02 k (k+1) (k+1) k, B.sw03 k (k+1) (k+1) (k+1)]
    ring
  have hD' : B.D (k+1) =
      8 * (2 * B.V (k+1) (k+1) (k+1) (k+1) - B.V (k+2) (k+1) (k+1) (k+1))
      + 4 * (2 * B.V (k+1) (k+2) (k+1) (k+1) - B.V (k+2) (k+2) (k+1) (k+1))
      + 2 * (2 * B.V (k+1) (k+2) (k+2) (k+1) - B.V (k+2) (k+2) (k+2) (k+1))
      + (2 * B.V (k+1) (k+2) (k+2) (k+2) - B.V (k+2) (k+2) (k+2) (k+2)) := by
    unfold D
    rw [B.sw01 (k+1) (k+2) (k+1) (k+1), B.sw02 (k+1) (k+2) (k+2) (k+1),
      B.sw03 (k+1) (k+2) (k+2) (k+2)]
    ring
  set e := B.D k with he
  set x0 := 2 * B.V k (k+1) (k+1) (k+1) - B.V (k+1) (k+1) (k+1) (k+1) with hx0
  set x1 := 2 * B.V k (k+2) (k+1) (k+1) - B.V (k+1) (k+2) (k+1) (k+1) with hx1
  set x2 := 2 * B.V k (k+2) (k+2) (k+1) - B.V (k+1) (k+2) (k+2) (k+1) with hx2
  set x3 := 2 * B.V k (k+2) (k+2) (k+2) - B.V (k+1) (k+2) (k+2) (k+2) with hx3
  set y0 := 2 * B.V (k+1) (k+1) (k+1) (k+1) - B.V (k+2) (k+1) (k+1) (k+1) with hy0
  set y1 := 2 * B.V (k+1) (k+2) (k+1) (k+1) - B.V (k+2) (k+2) (k+1) (k+1) with hy1
  set y2 := 2 * B.V (k+1) (k+2) (k+2) (k+1) - B.V (k+2) (k+2) (k+2) (k+1) with hy2
  set y3 := 2 * B.V (k+1) (k+2) (k+2) (k+2) - B.V (k+2) (k+2) (k+2) (k+2) with hy3
  have hx0e : x0 ≤ e := by rw [hD]; linarith
  have he0 : 0 ≤ e := le_trans s0.1 hx0e
  -- rectangle identities, with the discarded nonnegative terms
  have q1 := (B.step (k+1) k (k+1) (k+1)).1
  have q2 := (B.step (k+1) k (k+1) (k+2)).1
  have q3 := (B.step (k+1) k (k+2) (k+2)).1
  have r1 : x1 ≤ 2 * x0 + y0 := by
    have a1 : B.V k (k+2) (k+1) (k+1) = B.V (k+2) k (k+1) (k+1) := B.sw01 _ _ _ _
    have a2 : B.V k (k+1) (k+1) (k+1) = B.V (k+1) k (k+1) (k+1) := B.sw01 _ _ _ _
    have a3 : B.V (k+1) (k+2) (k+1) (k+1) = B.V (k+2) (k+1) (k+1) (k+1) := B.sw01 _ _ _ _
    rw [hx1, hx0, hy0, a1, a2, a3]; linarith
  have r2 : x2 ≤ 2 * x1 + y1 := by
    have a1 : B.V k (k+2) (k+2) (k+1) = B.V (k+2) k (k+1) (k+2) := by
      rw [B.sw01, B.sw23]
    have a2 : B.V k (k+2) (k+1) (k+1) = B.V (k+1) k (k+1) (k+2) := by
      rw [B.sw01, B.sw03]
    have a3 : B.V (k+1) (k+2) (k+2) (k+1) = B.V (k+2) (k+2) (k+1) (k+1) := by
      rw [B.sw02]
    rw [hx2, hx1, hy1, a1, a2, a3]; linarith
  have r3 : x3 ≤ 2 * x2 + y2 := by
    have a1 : B.V k (k+2) (k+2) (k+2) = B.V (k+2) k (k+2) (k+2) := B.sw01 _ _ _ _
    have a2 : B.V k (k+2) (k+2) (k+1) = B.V (k+1) k (k+2) (k+2) := by
      rw [B.sw01, B.sw03]
    have a3 : B.V (k+1) (k+2) (k+2) (k+2) = B.V (k+2) (k+2) (k+2) (k+1) := by
      rw [B.sw03]
    rw [hx3, hx2, hy2, a1, a2, a3]; linarith
  refine ⟨he0, ?_⟩
  rw [hD']
  exact arith h s0.1 s1.1 s2.1 s3.1 hx0e r1 r2 r3 (fun t => (s0.2 t).1) (fun t => (s1.2 t).1)
    (fun t => (s2.2 t).1) (fun t => (s3.2 t).1)

/-- **Step A.** If one box passes the test, every dyadic enlargement passes it
with doubly exponential margin, and in each of them every non-leading transfer
weight is at most `2^(-2^k)` times the leading one. If the side is
`2^(k0+k) * n` this is `λ₂/λ₁ ≤ 2^(-1/(2^k0 * n))`, uniformly in `k`. -/
theorem criterion (k0 : ℕ) (h : B.D k0 ≤ 1/4096) (k : ℕ) :
    512 * B.D (k0 + k) ≤ (1/8 : ℝ)^(2^k) ∧
    ∃ m, 0 < B.T 0 (fun _ => k0 + k) m ∧ ∀ i, i ≠ m →
      B.T 0 (fun _ => k0 + k) i ≤ (1/2 : ℝ)^(2^k) * B.T 0 (fun _ => k0 + k) m := by
  have main : ∀ k, 512 * B.D (k0 + k) ≤ (1/8 : ℝ)^(2^k) := by
    intro k
    induction k with
    | zero => simp only [Nat.add_zero, pow_zero, pow_one]; linarith
    | succ k ih =>
      have hle : (1/8 : ℝ)^(2^k) ≤ 1/8 := by
        calc (1/8 : ℝ)^(2^k) ≤ (1/8 : ℝ)^1 :=
              pow_le_pow_of_le_one (by norm_num) (by norm_num) Nat.one_le_two_pow
          _ = 1/8 := pow_one _
      have hd := B.doubling (k0 + k) (by linarith)
      have h1 : (512 * B.D (k0+k))^2 ≤ ((1/8 : ℝ)^(2^k))^2 :=
        pow_le_pow_left₀ (by linarith [hd.1]) ih 2
      have h2 : ((1/8 : ℝ)^(2^k))^2 = (1/8 : ℝ)^(2^(k+1)) := by
        rw [← pow_mul, pow_succ]
      have h3 : B.D (k0 + (k+1)) ≤ 512 * (B.D (k0+k))^2 := hd.2
      rw [← h2]
      nlinarith
  refine ⟨main k, ?_⟩
  have hk := main k
  have hle : (1/8 : ℝ)^(2^k) ≤ 1/8 := by
    calc (1/8 : ℝ)^(2^k) ≤ (1/8 : ℝ)^1 :=
          pow_le_pow_of_le_one (by norm_num) (by norm_num) Nat.one_le_two_pow
      _ = 1/8 := pow_one _
  set j := k0 + k with hj
  have p0 := (B.step j j j j)
  have p1 := (B.step j (j+1) j j).1
  have p2 := (B.step j (j+1) (j+1) j).1
  have p3 := (B.step j (j+1) (j+1) (j+1)).1
  have hD : B.D j = 8 * (2 * B.V j j j j - B.V (j+1) j j j)
      + 4 * (2 * B.V j (j+1) j j - B.V (j+1) (j+1) j j)
      + 2 * (2 * B.V j (j+1) (j+1) j - B.V (j+1) (j+1) (j+1) j)
      + (2 * B.V j (j+1) (j+1) (j+1) - B.V (j+1) (j+1) (j+1) (j+1)) := by
    unfold D
    rw [B.sw01 j (j+1) j j, B.sw02 j (j+1) (j+1) j, B.sw03 j (j+1) (j+1) (j+1)]
    ring
  have hv : (![j,j,j,j] : Fin 4 → ℕ) = fun _ => j := by
    funext i; fin_cases i <;> rfl
  obtain ⟨-, m, hm, hmi⟩ := p0.2 (by linarith)
  rw [hv] at hm hmi
  refine ⟨m, hm, fun i hi => (hmi i hi).trans ?_⟩
  refine mul_le_mul_of_nonneg_right ?_ hm.le
  have h18 : (1/8 : ℝ)^(2^k) ≤ (1/2 : ℝ)^(2^k) :=
    pow_le_pow_left₀ (by norm_num) (by norm_num) _
  have hpn : 0 ≤ (1/8 : ℝ)^(2^k) := by positivity
  linarith

end BoxFamily

end QV.YangMills

#print axioms QV.YangMills.BoxFamily.criterion
