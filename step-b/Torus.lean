import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Topology.Algebra.InfiniteSum.Real
import Mathlib.Tactic

/-!
# Two bounds for a trace state (Lemmas A and B of the paper proof), in diagonal form

One periodic box with `M` time steps.  The transfer operator, divided by its largest eigenvalue,
is given by its eigenvalues `r i` in an orthonormal basis of eigenvectors `φ i`; the index `o` is
the top one, `r o = 1`.  An operator `X` (the operator of a function of the links in a time slab)
is given by its matrix `X j i = ⟨φ j, X φ i⟩` with square summable entries (Hilbert-Schmidt).

* `torus`: the state of the box, `Tr (X T^(M-w)) / Tr T^M`, for a slab of `w` steps.
* `refl X s Y`: the matrix of `X* T^s Y`.
* `lemmaA`: the state of the box is close to the vacuum value `X o o`.
* `lemmaB`: decay in the vacuum state, with the rate of the second eigenvalue.

Both lemmas are Lemmas 14 and 12 of Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford and
Singha Roy (preprints.org 202611.1282 v4).
-/

namespace QV.Continuum

open scoped ComplexConjugate

noncomputable section

variable {ι : Type*}

/-- Cauchy-Schwarz for families of nonnegative numbers. -/
lemma cs_tsum {f g : ι → ℝ} (f0 : ∀ i, 0 ≤ f i) (g0 : ∀ i, 0 ≤ g i)
    (hf : Summable fun i => f i ^ 2) (hg : Summable fun i => g i ^ 2) :
    Summable (fun i => f i * g i) ∧
      ∑' i, f i * g i ≤ √(∑' i, f i ^ 2) * √(∑' i, g i ^ 2) := by
  have hb : ∀ s : Finset ι, ∑ i ∈ s, f i * g i ≤ √(∑' i, f i ^ 2) * √(∑' i, g i ^ 2) := fun s =>
    (Real.sum_mul_le_sqrt_mul_sqrt s f g).trans
      (mul_le_mul (Real.sqrt_le_sqrt (hf.sum_le_tsum s fun i _ => sq_nonneg _))
        (Real.sqrt_le_sqrt (hg.sum_le_tsum s fun i _ => sq_nonneg _))
        (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))
  have hs := summable_of_sum_le (fun i => mul_nonneg (f0 i) (g0 i)) hb
  exact ⟨hs, hs.tsum_le_of_sum_le hb⟩

open Classical in
/-- The distance between the mean of `a` and its value at `o`, bounded by the variance.
The weights are `P i` with `P o = 1` and total mass `1 + κ`. -/
lemma variance_split {P : ι → ℝ} {a : ι → ℂ} {o : ι} (P0 : ∀ i, 0 ≤ P i) (Po : P o = 1)
    (hP : Summable P) (ha : Summable fun i => P i * ‖a i‖ ^ 2) {κ : ℝ} (hκ0 : 0 ≤ κ)
    (hκ : ∑' i, P i = 1 + κ) {μ : ℂ} (hμ : ∑' i, (P i : ℂ) * a i = ((1 + κ : ℝ) : ℂ) * μ) :
    ‖μ - a o‖ ^ 2 ≤ κ * ((∑' i, P i * ‖a i‖ ^ 2) / (1 + κ) - ‖μ‖ ^ 2) := by
  -- summability of `P a`
  have sq1 : ∀ i, √(P i) ^ 2 = P i := fun i => Real.sq_sqrt (P0 i)
  have hs1 : Summable fun i => (P i : ℂ) * a i := by
    have h := (cs_tsum (f := fun i => √(P i)) (g := fun i => √(P i) * ‖a i‖)
      (fun i => Real.sqrt_nonneg _) (fun i => by positivity) (by simpa only [sq1] using hP)
      (by simpa only [mul_pow, sq1] using ha)).1
    refine Summable.of_norm (h.congr fun i => ?_)
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (P0 i), ← mul_assoc,
      Real.mul_self_sqrt (P0 i)]
  have hPc : HasSum (fun i => (P i : ℂ)) ((1 + κ : ℝ) : ℂ) := by
    rw [← hκ]; exact Complex.hasSum_ofReal.mpr hP.hasSum
  -- the centred family
  have hb0 : HasSum (fun i => (P i : ℂ) * (a i - μ)) 0 := by
    have h := hs1.hasSum.sub (hPc.mul_right μ)
    rw [hμ, sub_self] at h
    exact h.congr_fun fun i => by ring
  have hB : HasSum (fun i => P i * ‖a i - μ‖ ^ 2)
      ((∑' i, P i * ‖a i‖ ^ 2) - (1 + κ) * ‖μ‖ ^ 2) := by
    have h1 : HasSum (fun i => (conj μ * ((P i : ℂ) * a i)).re) ((1 + κ) * ‖μ‖ ^ 2) := by
      have h := Complex.hasSum_re (hs1.hasSum.mul_left (conj μ))
      rw [hμ] at h
      convert h using 1
      rw [mul_left_comm, Complex.conj_mul', ← Complex.ofReal_pow, ← Complex.ofReal_mul,
        Complex.ofReal_re]
    have h2 : HasSum (fun i => P i * ‖μ‖ ^ 2) ((1 + κ) * ‖μ‖ ^ 2) := by
      have h := hP.hasSum.mul_right (‖μ‖ ^ 2); rwa [hκ] at h
    have h3 := (ha.hasSum.sub (h1.mul_left 2)).add h2
    have hv : (∑' i, P i * ‖a i‖ ^ 2) - (1 + κ) * ‖μ‖ ^ 2
        = (∑' i, P i * ‖a i‖ ^ 2) - 2 * ((1 + κ) * ‖μ‖ ^ 2) + (1 + κ) * ‖μ‖ ^ 2 := by ring
    rw [hv]
    refine h3.congr_fun fun i => ?_
    · have e1 : ‖a i - μ‖ ^ 2 = ‖a i‖ ^ 2 - 2 * (conj μ * a i).re + ‖μ‖ ^ 2 := by
        rw [Complex.sq_norm, Complex.sq_norm, Complex.sq_norm, Complex.normSq_sub]
        rw [mul_comm (a i) (conj μ)]; ring
      have e2 : (conj μ * ((P i : ℂ) * a i)).re = P i * (conj μ * a i).re := by
        rw [mul_left_comm, Complex.re_ofReal_mul]
      rw [e1, e2]; ring
  -- split off the index `o`
  have hoff : ‖a o - μ‖ ^ 2 ≤ κ * ((∑' i, P i * ‖a i - μ‖ ^ 2) - ‖a o - μ‖ ^ 2) := by
    set b : ι → ℂ := fun i => a i - μ with hb
    have k1 : ∑' i, (if i = o then 0 else P i) = κ := by
      have := hP.tsum_eq_add_tsum_ite o; rw [hκ, Po] at this; linarith
    have k2 : ∑' i, (if i = o then 0 else P i * ‖b i‖ ^ 2)
        = (∑' i, P i * ‖b i‖ ^ 2) - ‖b o‖ ^ 2 := by
      have := hB.summable.tsum_eq_add_tsum_ite o; rw [Po, one_mul] at this; linarith
    have k3 : b o = -∑' i, (if i = o then 0 else (P i : ℂ) * b i) := by
      have := hb0.summable.tsum_eq_add_tsum_ite o
      rw [hb0.tsum_eq, Po, Complex.ofReal_one, one_mul] at this
      exact eq_neg_of_add_eq_zero_left this.symm
    have s1 : Summable fun i => (if i = o then 0 else P i) :=
      Summable.of_nonneg_of_le (fun i => by split_ifs <;> simp [P0]) (fun i => by
        split_ifs <;> simp [P0]) hP
    have s2 : Summable fun i => (if i = o then 0 else P i * ‖b i‖ ^ 2) :=
      Summable.of_nonneg_of_le (fun i => by
        split_ifs
        · exact le_rfl
        · exact mul_nonneg (P0 i) (sq_nonneg _)) (fun i => by
        split_ifs
        · exact mul_nonneg (P0 i) (sq_nonneg _)
        · exact le_rfl) hB.summable
    have q1 : ∀ i, (if i = o then 0 else √(P i)) ^ 2 = if i = o then 0 else P i := by
      intro i; split_ifs
      · simp
      · exact sq1 i
    have q2 : ∀ i, (if i = o then 0 else √(P i) * ‖b i‖) ^ 2
        = if i = o then 0 else P i * ‖b i‖ ^ 2 := by
      intro i; split_ifs
      · simp
      · rw [mul_pow, sq1]
    have h := cs_tsum (f := fun i => if i = o then 0 else √(P i))
      (g := fun i => if i = o then 0 else √(P i) * ‖b i‖)
      (fun i => by split_ifs <;> positivity) (fun i => by split_ifs <;> positivity)
      (by simpa only [q1] using s1) (by simpa only [q2] using s2)
    simp only [q1, q2, k1, k2] at h
    have hn : ∀ i, ‖(if i = o then 0 else (P i : ℂ) * b i)‖
        = (if i = o then 0 else √(P i)) * (if i = o then 0 else √(P i) * ‖b i‖) := by
      intro i; split_ifs
      · simp
      · rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (P0 i), ← mul_assoc,
          Real.mul_self_sqrt (P0 i)]
    have h2 : ‖b o‖ ≤ √κ * √((∑' i, P i * ‖b i‖ ^ 2) - ‖b o‖ ^ 2) := by
      have k4 : ‖b o‖ = ‖∑' i, (if i = o then 0 else (P i : ℂ) * b i)‖ := by rw [k3, norm_neg]
      refine (le_of_eq k4).trans ((norm_tsum_le_tsum_norm ?_).trans ?_)
      · simpa only [hn] using h.1
      · simpa only [hn] using h.2
    have h3 : 0 ≤ (∑' i, P i * ‖b i‖ ^ 2) - ‖b o‖ ^ 2 := by
      rw [← k2]
      exact tsum_nonneg fun i => by
        split_ifs
        · exact le_rfl
        · exact mul_nonneg (P0 i) (sq_nonneg _)
    calc ‖b o‖ ^ 2 ≤ (√κ * √((∑' i, P i * ‖b i‖ ^ 2) - ‖b o‖ ^ 2)) ^ 2 :=
          pow_le_pow_left₀ (norm_nonneg _) h2 2
      _ = _ := by rw [mul_pow, Real.sq_sqrt hκ0, Real.sq_sqrt h3]
  rw [hB.tsum_eq] at hoff
  rw [norm_sub_rev]
  have hZ : 0 < 1 + κ := by linarith
  have e : κ * ((∑' i, P i * ‖a i‖ ^ 2) / (1 + κ) - ‖μ‖ ^ 2)
      = κ * ((∑' i, P i * ‖a i‖ ^ 2) - (1 + κ) * ‖μ‖ ^ 2) / (1 + κ) := by
    field_simp
  rw [e, le_div_iff₀ hZ]
  nlinarith [hoff]

/-- Eigenvalues of a transfer operator divided by the largest one. -/
structure Levels (ι : Type*) where
  /-- the eigenvalues -/
  r : ι → ℝ
  /-- the index of the top eigenvector (the vacuum of the box) -/
  o : ι
  nonneg : ∀ i, 0 ≤ r i
  le_one : ∀ i, r i ≤ 1
  top : r o = 1

/-- The matrix of `X* T^s Y`, where `T` is diagonal with entries `r`. -/
def refl (r : ι → ℝ) (X : ι → ι → ℂ) (s : ℕ) (Y : ι → ι → ℂ) : ι → ι → ℂ := fun j i =>
  ∑' k, conj (X k j) * ((r k ^ s : ℝ) : ℂ) * Y k i

/-- Square summable entries: the operator is Hilbert-Schmidt. -/
def HS (X : ι → ι → ℂ) : Prop := Summable fun q : ι × ι => ‖X q.1 q.2‖ ^ 2

namespace Levels

variable (L : Levels ι)

/-- `Tr T^M`, the partition function divided by the `M`-th power of the top eigenvalue. -/
def part (M : ℕ) : ℝ := ∑' i, L.r i ^ M

/-- The state of the periodic box: `Tr (X T^(M-w)) / Tr T^M`. -/
def torus (M w : ℕ) (X : ι → ι → ℂ) : ℂ :=
  (∑' i, ((L.r i ^ (M - w) : ℝ) : ℂ) * X i i) / (L.part M : ℂ)

lemma one_le_part {M : ℕ} (h : Summable fun i => L.r i ^ M) : 1 ≤ L.part M := by
  have := h.le_tsum L.o fun i _ => pow_nonneg (L.nonneg i) M
  simpa [part, L.top] using this

lemma pow_le_one' (i : ι) (s : ℕ) : L.r i ^ s ≤ 1 := pow_le_one₀ (L.nonneg i) (L.le_one i)

lemma col {X : ι → ι → ℂ} (hX : HS X) (i : ι) : Summable fun k => ‖X k i‖ ^ 2 :=
  (Summable.prod_symm hX).prod_factor i

lemma col_sum {X : ι → ι → ℂ} (hX : HS X) : Summable fun i => ∑' k, ‖X k i‖ ^ 2 :=
  (Summable.prod_symm hX).prod

/-- The diagonal entries of `X* T^s X` are nonnegative numbers. -/
lemma refl_diag {X : ι → ι → ℂ} (s : ℕ) (i : ι) :
    refl L.r X s X i i = ((∑' k, L.r k ^ s * ‖X k i‖ ^ 2 : ℝ) : ℂ) := by
  rw [refl, Complex.ofReal_tsum]
  refine tsum_congr fun k => ?_
  rw [mul_right_comm, Complex.conj_mul', mul_comm]
  push_cast; ring

/-- The reflected pair in the state of the box is a nonnegative number (reflection positivity). -/
lemma torus_refl {X : ι → ι → ℂ} (M w s : ℕ) :
    L.torus M w (refl L.r X s X)
      = ((∑' i, L.r i ^ (M - w) * ∑' k, L.r k ^ s * ‖X k i‖ ^ 2) / L.part M : ℝ) := by
  rw [torus, Complex.ofReal_div, Complex.ofReal_tsum]
  congr 1
  refine tsum_congr fun i => ?_
  rw [refl_diag]; push_cast; ring

lemma torus_refl_nonneg {X : ι → ι → ℂ} (M w s : ℕ) :
    0 ≤ (L.torus M w (refl L.r X s X)).re := by
  rw [torus_refl, Complex.ofReal_re]
  have h0 : ∀ i (n : ℕ), 0 ≤ L.r i ^ n := fun i n => pow_nonneg (L.nonneg i) n
  exact div_nonneg (tsum_nonneg fun i => mul_nonneg (h0 _ _)
    (tsum_nonneg fun k => mul_nonneg (h0 _ _) (sq_nonneg _))) (tsum_nonneg fun i => h0 _ _)

/-- The pairing is hermitian. -/
lemma torus_refl_symm (X Y : ι → ι → ℂ) (M w s : ℕ) :
    L.torus M w (refl L.r X s Y) = conj (L.torus M w (refl L.r Y s X)) := by
  have h1 : ∀ i, refl L.r X s Y i i = conj (refl L.r Y s X i i) := by
    intro i
    rw [refl, refl, Complex.conj_tsum]
    refine tsum_congr fun k => ?_
    simp only [map_mul, Complex.conj_conj, Complex.conj_ofReal]; ring
  rw [torus, torus, map_div₀, Complex.conj_tsum, Complex.conj_ofReal]
  congr 1
  refine tsum_congr fun i => ?_
  rw [map_mul, Complex.conj_ofReal, h1]

/-- **Lemma A.**  If the box has at least `2w+1` time steps, the state of the box differs from the
vacuum value `X o o` by at most the square root of `κ` times the variance, where
`1 + κ = Tr T^M`. -/
theorem lemmaA {M w : ℕ} (hM : 2 * w + 1 ≤ M) (hr : Summable fun i => L.r i ^ M)
    {X : ι → ι → ℂ} (hX : HS X) :
    ‖L.torus M w X - X L.o L.o‖ ^ 2 ≤
      (L.part M - 1) * ((L.torus M (2 * w) (refl L.r X 0 X)).re - ‖L.torus M w X‖ ^ 2) := by
  have hZ := L.one_le_part hr
  have hκ0 : 0 ≤ L.part M - 1 := by linarith
  set a : ι → ℂ := fun i => if L.r i = 0 then 0 else X i i / ((L.r i ^ w : ℝ) : ℂ) with ha
  have e1 : ∀ i, ((L.r i ^ M : ℝ) : ℂ) * a i = ((L.r i ^ (M - w) : ℝ) : ℂ) * X i i := by
    intro i
    by_cases h : L.r i = 0
    · simp only [ha, h, if_true, mul_zero]
      rw [zero_pow (by omega), Complex.ofReal_zero, zero_mul]
    · have h2 : L.r i ^ M = L.r i ^ (M - w) * L.r i ^ w := by rw [← pow_add]; congr 1; omega
      have h3 : ((L.r i ^ w : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (pow_ne_zero _ h)
      simp only [ha, h, if_false]
      rw [h2, Complex.ofReal_mul, mul_assoc, mul_div_cancel₀ _ h3]
  have e2 : ∀ i, L.r i ^ M * ‖a i‖ ^ 2 ≤ L.r i ^ (M - 2 * w) * ‖X i i‖ ^ 2 := by
    intro i
    by_cases h : L.r i = 0
    · simp only [ha, h, if_true, norm_zero]
      have : (0 : ℝ) ≤ 0 ^ (M - 2 * w) * ‖X i i‖ ^ 2 := by positivity
      simpa using this
    · have hpos : 0 < L.r i := lt_of_le_of_ne (L.nonneg i) (Ne.symm h)
      have h2 : L.r i ^ M = L.r i ^ (M - 2 * w) * (L.r i ^ w) ^ 2 := by
        rw [← pow_mul, ← pow_add]; congr 1; omega
      simp only [ha, h, if_false]
      rw [norm_div, Complex.norm_real, Real.norm_of_nonneg (by positivity), div_pow, h2, mul_assoc,
        mul_div_cancel₀ _ (by positivity)]
  have hc : ∀ i, ‖X i i‖ ^ 2 ≤ ∑' k, ‖X k i‖ ^ 2 := fun i =>
    (col hX i).le_tsum i fun k _ => sq_nonneg _
  have e3 : ∀ i, L.r i ^ M * ‖a i‖ ^ 2 ≤ L.r i ^ (M - 2 * w) * ∑' k, ‖X k i‖ ^ 2 := fun i =>
    (e2 i).trans (mul_le_mul_of_nonneg_left (hc i) (pow_nonneg (L.nonneg i) _))
  have s3 : Summable fun i => L.r i ^ (M - 2 * w) * ∑' k, ‖X k i‖ ^ 2 :=
    Summable.of_nonneg_of_le
      (fun i => mul_nonneg (pow_nonneg (L.nonneg i) _) (tsum_nonneg fun k => sq_nonneg _))
      (fun i => mul_le_of_le_one_left (tsum_nonneg fun k => sq_nonneg _) (L.pow_le_one' i _))
      (col_sum hX)
  have s2 : Summable fun i => L.r i ^ M * ‖a i‖ ^ 2 :=
    Summable.of_nonneg_of_le (fun i => mul_nonneg (pow_nonneg (L.nonneg i) _) (sq_nonneg _)) e3 s3
  have hZ0 : ((L.part M : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (by linarith)
  have h := variance_split (P := fun i => L.r i ^ M) (a := a) (o := L.o) (κ := L.part M - 1)
    (μ := L.torus M w X) (fun i => pow_nonneg (L.nonneg i) _) (by simp [L.top]) hr s2 hκ0
    (by simp [part]) (by
      rw [tsum_congr e1, torus, add_sub_cancel, mul_div_cancel₀ _ hZ0])
  have hao : a L.o = X L.o L.o := by simp [ha, L.top]
  rw [hao, add_sub_cancel] at h
  refine h.trans (mul_le_mul_of_nonneg_left (sub_le_sub_right ?_ _) hκ0)
  rw [torus_refl, Complex.ofReal_re]
  simp only [pow_zero, one_mul]
  exact div_le_div_of_nonneg_right (s2.tsum_le_tsum e3 s3) (by linarith)

/-- Lemma A in the form used for the limit: any upper bound `κ` of the excited weight. -/
theorem lemmaA' {M w : ℕ} (hM : 2 * w + 1 ≤ M) (hr : Summable fun i => L.r i ^ M)
    {κ : ℝ} (hκ : L.part M ≤ 1 + κ) {X : ι → ι → ℂ} (hX : HS X) :
    ‖L.torus M w X - X L.o L.o‖ ^ 2 ≤ κ * (L.torus M (2 * w) (refl L.r X 0 X)).re := by
  have hZ := L.one_le_part hr
  refine (L.lemmaA hM hr hX).trans ?_
  have h0 := L.torus_refl_nonneg (X := X) M (2 * w) 0
  refine (mul_le_mul_of_nonneg_left (sub_le_self _ (sq_nonneg _)) (by linarith)).trans ?_
  exact mul_le_mul_of_nonneg_right (by linarith) h0

open Classical in
/-- **Lemma B.**  If every eigenvalue except the top one is at most `ρ`, connected correlations in
the vacuum state decay like `ρ ^ s`. -/
theorem lemmaB {X Y : ι → ι → ℂ} (hX : HS X) (hY : HS Y) {ρ : ℝ}
    (hρ : ∀ i, i ≠ L.o → L.r i ≤ ρ) {s s₁ : ℕ} (hs : s₁ ≤ s) :
    ‖refl L.r X s Y L.o L.o - conj (X L.o L.o) * Y L.o L.o‖ ≤
      ρ ^ (s - s₁) * (√((refl L.r X s₁ X L.o L.o).re - ‖X L.o L.o‖ ^ 2) *
        √((refl L.r Y s₁ Y L.o L.o).re - ‖Y L.o L.o‖ ^ 2)) := by
  set o := L.o with ho
  have hr0 : ∀ k (n : ℕ), 0 ≤ L.r k ^ n := fun k n => pow_nonneg (L.nonneg k) n
  -- the family of excited matrix elements
  let g : (ι → ι → ℂ) → ι → ℝ := fun X k => if k = o then 0 else √(L.r k ^ s₁) * ‖X k o‖
  have g0 : ∀ X k, 0 ≤ g X k := by
    intro X k; simp only [g]; split_ifs <;> positivity
  have g2 : ∀ X k, g X k ^ 2 = if k = o then 0 else L.r k ^ s₁ * ‖X k o‖ ^ 2 := by
    intro X k; simp only [g]; split_ifs
    · simp
    · rw [mul_pow, Real.sq_sqrt (hr0 _ _)]
  have full : ∀ {X : ι → ι → ℂ}, HS X → Summable fun k => L.r k ^ s₁ * ‖X k o‖ ^ 2 := fun hX =>
    Summable.of_nonneg_of_le (fun k => mul_nonneg (hr0 _ _) (sq_nonneg _))
      (fun k => mul_le_of_le_one_left (sq_nonneg _) (L.pow_le_one' k _)) (col hX o)
  have gs : ∀ {X : ι → ι → ℂ}, HS X → Summable fun k => g X k ^ 2 := by
    intro X hX
    refine Summable.of_nonneg_of_le (fun k => sq_nonneg _) (fun k => ?_) (full hX)
    rw [g2]; split_ifs
    · exact mul_nonneg (hr0 _ _) (sq_nonneg _)
    · exact le_rfl
  have gv : ∀ {X : ι → ι → ℂ}, HS X →
      ∑' k, g X k ^ 2 = (refl L.r X s₁ X o o).re - ‖X o o‖ ^ 2 := by
    intro X hX
    rw [refl_diag, Complex.ofReal_re, (full hX).tsum_eq_add_tsum_ite o, L.top, one_pow, one_mul,
      add_sub_cancel_left]
    exact tsum_congr fun k => g2 X k
  have hcs := cs_tsum (g0 X) (g0 Y) (gs hX) (gs hY)
  rw [gv hX, gv hY] at hcs
  -- termwise bound
  have hterm : ∀ k, ‖(if k = o then 0 else conj (X k o) * ((L.r k ^ s : ℝ) : ℂ) * Y k o)‖
      ≤ ρ ^ (s - s₁) * (g X k * g Y k) := by
    intro k
    by_cases hk : k = o
    · simp [hk, g]
    · simp only [g, hk, if_false]
      rw [norm_mul, norm_mul, Complex.norm_conj, Complex.norm_real, Real.norm_of_nonneg (hr0 _ _)]
      have h1 : L.r k ^ s = L.r k ^ (s - s₁) * L.r k ^ s₁ := by
        rw [← pow_add]; congr 1; omega
      have h2 : L.r k ^ (s - s₁) ≤ ρ ^ (s - s₁) := pow_le_pow_left₀ (L.nonneg k) (hρ k hk) _
      have h3 : √(L.r k ^ s₁) * √(L.r k ^ s₁) = L.r k ^ s₁ := Real.mul_self_sqrt (hr0 _ _)
      calc ‖X k o‖ * L.r k ^ s * ‖Y k o‖
          = L.r k ^ (s - s₁) * (L.r k ^ s₁ * (‖X k o‖ * ‖Y k o‖)) := by rw [h1]; ring
        _ ≤ ρ ^ (s - s₁) * (L.r k ^ s₁ * (‖X k o‖ * ‖Y k o‖)) :=
            mul_le_mul_of_nonneg_right h2 (mul_nonneg (hr0 _ _) (by positivity))
        _ = _ := by linear_combination (-(ρ ^ (s - s₁) * (‖X k o‖ * ‖Y k o‖))) * h3
  have hsum := hcs.1.mul_left (ρ ^ (s - s₁))
  -- the full sum converges
  have hfull : Summable fun k => conj (X k o) * ((L.r k ^ s : ℝ) : ℂ) * Y k o := by
    have h := (cs_tsum (f := fun k => ‖X k o‖) (g := fun k => ‖Y k o‖) (fun k => norm_nonneg _)
      (fun k => norm_nonneg _) (col hX o) (col hY o)).1
    refine Summable.of_norm_bounded h fun k => ?_
    rw [norm_mul, norm_mul, Complex.norm_conj, Complex.norm_real, Real.norm_of_nonneg (hr0 _ _)]
    refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
    exact mul_le_of_le_one_right (norm_nonneg _) (L.pow_le_one' k s)
  have hsplit : refl L.r X s Y o o - conj (X o o) * Y o o
      = ∑' k, (if k = o then 0 else conj (X k o) * ((L.r k ^ s : ℝ) : ℂ) * Y k o) := by
    rw [refl, hfull.tsum_eq_add_tsum_ite o, L.top, one_pow, Complex.ofReal_one, mul_one,
      add_sub_cancel_left]
  have hn := Summable.of_nonneg_of_le (fun k => norm_nonneg _) hterm hsum
  rw [hsplit]
  refine (norm_tsum_le_tsum_norm hn).trans ((hn.tsum_le_tsum hterm hsum).trans ?_)
  rw [tsum_mul_left]
  by_cases hρ0 : 0 ≤ ρ
  · exact mul_le_mul_of_nonneg_left hcs.2 (pow_nonneg hρ0 _)
  · -- then there is no index besides `o`
    have hno : ∀ k, k = o := fun k => by
      by_contra hk; exact hρ0 ((L.nonneg k).trans (hρ k hk))
    have hz : ∀ X, (fun k => g X k ^ 2) = fun _ => 0 := fun X => by
      funext k; rw [g2, if_pos (hno k)]
    have hz' : ∀ k, g X k * g Y k = 0 := fun k => by simp [g, hno k]
    have hl : ∑' k, g X k * g Y k = 0 := by simp only [hz', tsum_zero]
    rw [← gv hX, ← gv hY, hz X, hz Y, hl]
    simp only [tsum_zero, Real.sqrt_zero, mul_zero, le_refl]

end Levels

end

end QV.Continuum

#print axioms QV.Continuum.Levels.lemmaA
#print axioms QV.Continuum.Levels.lemmaA'
#print axioms QV.Continuum.Levels.lemmaB
