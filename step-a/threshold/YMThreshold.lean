import Mathlib

/-!
# The one-box threshold `1/46` in four dimensions

Theorem 2 of `weak-target/TARGET.md`, section 2.1, for a family of partition functions of
four-dimensional periodic boxes.  Main results, all in the namespace `QV.Threshold.BoxFamily`:

* `one_side`    step (1): `(1+t(L;4L,w'))^2 / (1+t(2L;4L,w')) <= (1+t(L;2L,w'))^4`;
* `threshold`   if `t(L;(2L)^3) <= 1/90` then `t(2^k L;(2^(k+1) L)^3) <= (90 s)^(2^k)/90` for all `k`;
* `threshold_P` the same from `P(L) <= 1/46`, with `s <= 0.01099`;
* `P_le_D`      `P(L) <= D(L)`, so `D(L) <= 1/46` is enough (`threshold_D`);
* `gap_P`       the second weight is at most `exp(-0.0109/L)` times the first on all these cubes.

Assumed: only the fields of `BoxFamily` (positive partition functions, symmetric in the four sides,
`Z(a;w) = ∑ x_i(w)^a` with nonnegative summable weights listed in decreasing order, for all positive
integer sides).  That lattice gauge theories give such a family is not proved here.  For a transfer
operator that is hermitian but not positive, take two lattice steps as the unit of length.

Checks at the end: `satisfiable`, `variant_threshold_false`, `variant_constant_three_false`,
`constant_four_sharp`.
-/

namespace QV.Threshold

open Finset

section Families
variable {x : ℕ → ℝ}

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

end Families

/-- Partition functions of four-dimensional periodic boxes, sides in units of a fixed
length.  `Z` is symmetric in the four sides.  For transverse sides `w`, `x w` lists the
weights (eigenvalues of the transfer operator over one unit of time) in decreasing order, and
`Z (a; w) = ∑ i, (x w i)^a`.  Everything is assumed for positive sides only.
Same structure as `QV.WeakBox.BoxFamily` in `step-a/weak-test/YMWeakBox.lean`. -/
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

/-- `t(a;w)`: the tail `∑_{i ≥ 2} x_i(w)^a` divided by the leading weight `x_1(w)^a`
(indices start at `0` here). -/
noncomputable def t (a : ℕ) (w : Fin 3 → ℕ) : ℝ := (∑' i, F.x w (i + 1) ^ a) / F.x w 0 ^ a

/-- `P(L) = 2 log Z(L;2L,2L,2L) - log Z(2L;2L,2L,2L)`. -/
noncomputable def P (L : ℕ) : ℝ :=
  2 * Real.log (F.Z ![L, 2 * L, 2 * L, 2 * L]) - Real.log (F.Z ![2 * L, 2 * L, 2 * L, 2 * L])

/-- `D(L) = 16 log Z(L,L,L,L) - log Z(2L,2L,2L,2L)`. -/
noncomputable def D (L : ℕ) : ℝ :=
  16 * Real.log (F.Z ![L, L, L, L]) - Real.log (F.Z ![2 * L, 2 * L, 2 * L, 2 * L])

variable {F} {a b L : ℕ} {w : Fin 3 → ℕ}

lemma cons_pos (ha : 1 ≤ a) (hw : ∀ j, 1 ≤ w j) :
    ∀ j, 1 ≤ (Matrix.vecCons a w : Fin 4 → ℕ) j := by
  intro j; refine Fin.cases ?_ (fun i => ?_) j
  · simpa using ha
  · simpa using hw i

lemma up_pos (hw : ∀ j, 1 ≤ w j) (μ : Fin 3) (hb : 1 ≤ b) :
    ∀ j, 1 ≤ Function.update w μ b j := by
  intro j
  by_cases h : j = μ
  · subst h; simpa using hb
  · simpa [Function.update_of_ne h] using hw j

lemma lead_pos (hw : ∀ j, 1 ≤ w j) : 0 < F.x w 0 := by
  by_contra hcon
  have hz : ∀ i, F.x w i = 0 := fun i =>
    le_antisymm ((F.anti w hw (Nat.zero_le i)).trans (not_lt.mp hcon)) (F.nonneg w hw i)
  have h1 := F.pos _ (cons_pos le_rfl hw)
  rw [F.trace 1 w le_rfl hw] at h1
  simp [hz] at h1

lemma tail_summable (ha : 1 ≤ a) (hw : ∀ j, 1 ≤ w j) : Summable fun i => F.x w (i + 1) ^ a :=
  (summable_nat_add_iff 1).mpr (summable_pow (F.nonneg w hw) (F.summable w hw) ha)

/-- `Z(a;w) = x_1^a (1 + t(a;w))`. -/
lemma Z_eq (ha : 1 ≤ a) (hw : ∀ j, 1 ≤ w j) :
    F.Z (Matrix.vecCons a w) = F.x w 0 ^ a * (1 + F.t a w) := by
  have h0 : F.x w 0 ^ a ≠ 0 := (pow_pos (lead_pos hw) a).ne'
  rw [F.trace a w ha hw, (summable_pow (F.nonneg w hw) (F.summable w hw) ha).tsum_eq_zero_add, t]
  field_simp

lemma t_nonneg (hw : ∀ j, 1 ≤ w j) : 0 ≤ F.t a w :=
  div_nonneg (tsum_nonneg fun _ => pow_nonneg (F.nonneg w hw _) _)
    (pow_nonneg (F.nonneg w hw _) _)

/-- The tail ratio decreases in time. -/
lemma t_anti (ha : 1 ≤ a) (hab : a ≤ b) (hw : ∀ j, 1 ≤ w j) : F.t b w ≤ F.t a w := by
  have h0 := lead_pos (F := F) hw
  unfold t
  rw [div_le_div_iff₀ (pow_pos h0 _) (pow_pos h0 _), ← tsum_mul_right, ← tsum_mul_right]
  refine ((tail_summable (ha.trans hab) hw).mul_right _).tsum_le_tsum (fun i => ?_)
    ((tail_summable ha hw).mul_right _)
  obtain ⟨c, rfl⟩ := Nat.exists_eq_add_of_le hab
  have h1 : F.x w (i + 1) ^ c ≤ F.x w 0 ^ c :=
    pow_le_pow_left₀ (F.nonneg w hw _) (F.anti w hw (Nat.zero_le _)) _
  calc F.x w (i + 1) ^ (a + c) * F.x w 0 ^ a
      = F.x w (i + 1) ^ a * F.x w 0 ^ a * F.x w (i + 1) ^ c := by ring
    _ ≤ F.x w (i + 1) ^ a * F.x w 0 ^ a * F.x w 0 ^ c :=
        mul_le_mul_of_nonneg_left h1
          (mul_nonneg (pow_nonneg (F.nonneg w hw _) _) (pow_nonneg h0.le _))
    _ = _ := by ring

/-- Doubling the time squares the tail ratio. -/
lemma t_double (ha : 1 ≤ a) (hw : ∀ j, 1 ≤ w j) : F.t (2 * a) w ≤ F.t a w ^ 2 := by
  unfold t
  rw [div_pow, pow_mul' (F.x w 0) 2 a]
  refine div_le_div_of_nonneg_right ?_ (sq_nonneg _)
  have h := tsum_pow_le (x := fun i => F.x w (i + 1) ^ a)
    (fun i => pow_nonneg (F.nonneg w hw _) _) (tail_summable ha hw) (k := 2) (by norm_num)
  simpa only [pow_mul'] using h

/-- One partition function read with two different time directions. -/
lemma dual (w : Fin 3 → ℕ) (μ : Fin 3) (b c : ℕ) :
    F.Z (Matrix.vecCons c (Function.update w μ b)) =
      F.Z (Matrix.vecCons b (Function.update w μ c)) := by
  rw [← F.symm (Equiv.swap 0 μ.succ) (Matrix.vecCons b (Function.update w μ c))]
  congr 1
  funext j
  refine Fin.cases ?_ (fun i => ?_) j
  · simp
  · by_cases h : i = μ
    · subst h; simp
    · have h1 : i.succ ≠ μ.succ := fun h' => h (Fin.succ_injective _ h')
      simp [Equiv.swap_apply_of_ne_of_ne (Fin.succ_ne_zero i) h1, Function.update_of_ne h]

/-- The bookkeeping of step (1): `X₁, X₂, X₄` are the leading weights at sides `1, 2, 4`. -/
lemma arith_one {X₁ X₂ X₄ u t t₂ a b c : ℝ} (h1 : 0 < X₁) (h4 : 0 < X₄)
    (hb : 0 ≤ b) (hba : b ≤ a) (hc : 0 ≤ c)
    (e12 : X₂ * (1 + u) = X₁ ^ 2 * (1 + a)) (e14 : X₄ * (1 + t) = X₁ ^ 4 * (1 + b))
    (e24 : X₄ ^ 2 * (1 + t₂) = X₂ ^ 4 * (1 + c)) :
    (1 + t) ^ 2 ≤ (1 + u) ^ 4 * (1 + t₂) := by
  have ha : 0 ≤ a := hb.trans hba
  have h5 : (1 + b) ^ 2 ≤ (1 + a) ^ 4 * (1 + c) := by
    calc (1 + b) ^ 2 ≤ (1 + a) ^ 2 := by gcongr
      _ ≤ (1 + a) ^ 2 * ((1 + a) ^ 2 * (1 + c)) :=
          le_mul_of_one_le_right (by positivity)
            (one_le_mul_of_one_le_of_one_le (one_le_pow₀ (by linarith)) (by linarith))
      _ = _ := by ring
  refine le_of_mul_le_mul_left ?_ (pow_pos h4 2)
  calc X₄ ^ 2 * (1 + t) ^ 2 = (X₄ * (1 + t)) ^ 2 := by ring
    _ = X₁ ^ 8 * (1 + b) ^ 2 := by rw [e14]; ring
    _ ≤ X₁ ^ 8 * ((1 + a) ^ 4 * (1 + c)) := by gcongr
    _ = (X₁ ^ 2 * (1 + a)) ^ 4 * (1 + c) := by ring
    _ = X₂ ^ 4 * (1 + c) * (1 + u) ^ 4 := by rw [← e12]; ring
    _ = _ := by rw [← e24]; ring

/-- **Step (1).**  `p(L;4L,w') ≤ 4 h(L;2L,w')`, written without logarithms. -/
theorem one_side (hL : 1 ≤ L) (hw : ∀ j, 1 ≤ w j) (μ : Fin 3) :
    (1 + F.t L (Function.update w μ (4 * L))) ^ 2 ≤
      (1 + F.t L (Function.update w μ (2 * L))) ^ 4 *
        (1 + F.t (2 * L) (Function.update w μ (4 * L))) := by
  have p1 := up_pos hw μ hL
  have p2 := up_pos hw μ (show 1 ≤ 2 * L by omega)
  have p4 := up_pos hw μ (show 1 ≤ 4 * L by omega)
  have e12 := dual (F := F) w μ (2 * L) L
  have e14 := dual (F := F) w μ (4 * L) L
  have e24 := dual (F := F) w μ (4 * L) (2 * L)
  rw [Z_eq hL p2, Z_eq (by omega) p1, pow_mul'] at e12
  rw [Z_eq hL p4, Z_eq (by omega) p1, pow_mul'] at e14
  rw [Z_eq (by omega) p4, Z_eq (by omega) p2, pow_mul', pow_mul' _ 4 L] at e24
  exact arith_one (pow_pos (lead_pos p1) L) (pow_pos (lead_pos p4) L) (t_nonneg p1)
    (t_anti (by omega) (by omega) p1) (t_nonneg p2) e12 e14 e24

/-- Solving `(1+t)²/(1+t²) ≤ K` for the small root. -/
lemma arith_two {t t₂ K v : ℝ} (ht : 0 ≤ t) (h1 : t₂ ≤ t) (h2 : t₂ ≤ t ^ 2) (hK : 0 ≤ K)
    (hK2 : K < 2) (h : (1 + t) ^ 2 ≤ K * (1 + t₂)) (hv1 : v ≤ 1)
    (hv : (K - 1) * (1 + v ^ 2) ≤ 2 * v) : t ≤ v := by
  have h3 : 1 + t ≤ K := by
    have : (1 + t) * (1 + t) ≤ K * (1 + t) := by
      calc (1 + t) * (1 + t) = (1 + t) ^ 2 := by ring
        _ ≤ K * (1 + t₂) := h
        _ ≤ _ := mul_le_mul_of_nonneg_left (by linarith) hK
    exact le_of_mul_le_mul_right this (by linarith)
  have ht1 : t < 1 := by linarith
  have h4 : 2 * t ≤ (K - 1) * (1 + t ^ 2) := by
    have := h.trans (mul_le_mul_of_nonneg_left (by linarith : 1 + t₂ ≤ 1 + t ^ 2) hK)
    nlinarith
  by_contra hcon
  have hcon := not_le.mp hcon
  have h5 : 0 < (t - v) * (1 - t * v) := by
    refine mul_pos (by linarith) ?_
    have : t * v ≤ t * 1 := mul_le_mul_of_nonneg_left hv1 ht
    linarith
  have h6 := mul_le_mul_of_nonneg_right h4 (by positivity : 0 ≤ 1 + v ^ 2)
  have h7 := mul_le_mul_of_nonneg_right hv (by positivity : 0 ≤ 1 + t ^ 2)
  nlinarith

/-- The polynomial inequality of step (2). -/
lemma arith_poly {u : ℝ} (h0 : 0 ≤ u) (h1 : u ≤ 3 / 50) :
    ((1 + u) ^ 4 - 1) * (1 + (2 * u + 4 * u ^ 2) ^ 2) ≤ 2 * (2 * u + 4 * u ^ 2) := by
  have p2 : u ^ 2 ≤ (3 / 50) ^ 2 := pow_le_pow_left₀ h0 h1 2
  have p3 : u ^ 3 ≤ (3 / 50) ^ 3 := pow_le_pow_left₀ h0 h1 3
  have p4 : u ^ 4 ≤ (3 / 50) ^ 4 := pow_le_pow_left₀ h0 h1 4
  have a1 : (2 + 4 * u) ^ 2 ≤ 51 / 10 := by nlinarith
  have a2 : 4 * u + 6 * u ^ 2 + 4 * u ^ 3 + u ^ 4 ≤ 27 / 100 := by norm_num at p2 p3 p4; linarith
  have a3 : (2 + 4 * u) ^ 2 * (4 * u + 6 * u ^ 2 + 4 * u ^ 3 + u ^ 4) ≤ 51 / 10 * (27 / 100) :=
    mul_le_mul a1 a2 (by positivity) (by norm_num)
  have a4 : 0 ≤ u ^ 2 * (2 - 4 * u - u ^ 2 -
      (2 + 4 * u) ^ 2 * (4 * u + 6 * u ^ 2 + 4 * u ^ 3 + u ^ 4)) := by
    refine mul_nonneg (sq_nonneg u) ?_
    norm_num at p2 a3 ⊢; linarith
  nlinarith

/-- **Step (2).**  Enlarging one side from `2L` to `4L`: `t ≤ 2u + 4u²`. -/
theorem enlarge (hL : 1 ≤ L) (hw : ∀ j, 1 ≤ w j) (μ : Fin 3) (hμ : w μ = 2 * L) {u : ℝ}
    (h : F.t L w ≤ u) (hu : u ≤ 3 / 50) :
    F.t L (Function.update w μ (4 * L)) ≤ 2 * u + 4 * u ^ 2 := by
  have p4 := up_pos hw μ (show 1 ≤ 4 * L by omega)
  have hu0 : 0 ≤ u := (t_nonneg hw).trans h
  have key := one_side (F := F) hL hw μ
  rw [← hμ, Function.update_eq_self, hμ] at key
  have hle : (1 + F.t L w) ^ 4 ≤ (1 + u) ^ 4 :=
    pow_le_pow_left₀ (by linarith [t_nonneg (F := F) (a := L) hw]) (by linarith) 4
  have hup : (1 + u) ^ 4 ≤ (1 + 3 / 50) ^ 4 := pow_le_pow_left₀ (by linarith) (by linarith) 4
  refine arith_two (K := (1 + u) ^ 4) (t_nonneg p4) (t_anti hL (by omega) p4) (t_double hL p4)
    (by positivity) (hup.trans_lt (by norm_num)) (key.trans ?_) ?_
    (arith_poly hu0 hu)
  · exact mul_le_mul_of_nonneg_right hle (by linarith [t_nonneg (F := F) (a := 2 * L) p4])
  · nlinarith

/-- **Step (3).**  `t(2L;(4L)³) ≤ 90 t(L;(2L)³)²`. -/
theorem step (hL : 1 ≤ L) (h : F.t L (fun _ => 2 * L) ≤ 1 / 90) :
    F.t (2 * L) (fun _ => 4 * L) ≤ 90 * F.t L (fun _ => 2 * L) ^ 2 := by
  have p0 : ∀ j : Fin 3, 1 ≤ (fun _ : Fin 3 => 2 * L) j := fun _ => show 1 ≤ 2 * L by omega
  have h4 : 1 ≤ 4 * L := by omega
  set s := F.t L (fun _ => 2 * L) with hs
  have hs0 : 0 ≤ s := t_nonneg p0
  have b1 := enlarge (F := F) hL p0 0 rfl le_rfl (by rw [← hs]; linarith)
  rw [← hs] at b1
  have c1 : F.t L (Function.update (fun _ => 2 * L) 0 (4 * L)) ≤ 4089 / 2000 * s := by nlinarith
  have b2 := enlarge (F := F) hL (up_pos p0 0 h4) 1 (by simp) c1 (by linarith)
  have c2 : F.t L (Function.update (Function.update (fun _ => 2 * L) 0 (4 * L)) 1 (4 * L)) ≤
      171 / 40 * s := by nlinarith
  have b3 := enlarge (F := F) hL (up_pos (up_pos p0 0 h4) 1 h4) 2 (by simp) c2 (by linarith)
  have e : Function.update (Function.update (Function.update (fun _ : Fin 3 => 2 * L) 0 (4 * L))
      1 (4 * L)) 2 (4 * L) = fun _ => 4 * L := by
    funext j; fin_cases j <;> simp [Function.update]
  rw [e] at b3
  have p4 : ∀ j : Fin 3, 1 ≤ (fun _ : Fin 3 => 4 * L) j := fun _ => h4
  have c3 : F.t L (fun _ => 4 * L) ≤ 47 / 5 * s := by nlinarith
  calc F.t (2 * L) (fun _ => 4 * L) ≤ F.t L (fun _ => 4 * L) ^ 2 := t_double hL p4
    _ ≤ (47 / 5 * s) ^ 2 := pow_le_pow_left₀ (t_nonneg p4) c3 2
    _ ≤ 90 * s ^ 2 := by nlinarith [sq_nonneg s]

/-- **Theorem 2, first form.**  If `s = t(L;(2L)³) ≤ 1/90` at one size `L`, then
`t(2^k L;(2^(k+1) L)³) ≤ (90 s)^(2^k)/90` for all `k`. -/
theorem threshold (hL : 1 ≤ L) (h : F.t L (fun _ => 2 * L) ≤ 1 / 90) (k : ℕ) :
    F.t (2 ^ k * L) (fun _ => 2 ^ (k + 1) * L) ≤ (90 * F.t L (fun _ => 2 * L)) ^ 2 ^ k / 90 := by
  have hs0 : 0 ≤ F.t L (fun _ => 2 * L) := t_nonneg fun _ => show 1 ≤ 2 * L by omega
  set s := F.t L (fun _ => 2 * L) with hs
  induction k with
  | zero => simp [← hs]
  | succ k ih =>
    have hk : 1 ≤ 2 ^ k * L := Nat.mul_pos (by positivity) hL
    have e1 : 2 ^ (k + 1) * L = 2 * (2 ^ k * L) := by ring
    have e2 : 2 ^ (k + 1 + 1) * L = 4 * (2 ^ k * L) := by ring
    rw [e1] at ih
    have h1 : (90 * s) ^ 2 ^ k ≤ 1 := pow_le_one₀ (by positivity) (by linarith)
    have h2 := step (F := F) hk (ih.trans (by linarith))
    have h3 : 0 ≤ F.t (2 ^ k * L) (fun _ => 2 * (2 ^ k * L)) :=
      t_nonneg fun _ => show 1 ≤ 2 * (2 ^ k * L) by omega
    rw [e2, e1]
    calc _ ≤ 90 * F.t (2 ^ k * L) (fun _ => 2 * (2 ^ k * L)) ^ 2 := h2
      _ ≤ 90 * ((90 * s) ^ 2 ^ k / 90) ^ 2 := by gcongr
      _ = _ := by rw [pow_succ 2 k, pow_mul]; ring

/-- The second weight on all cubes: `x_2 ≤ (90 s)^(1/L) x_1` at transverse sides `2^(k+1) L`. -/
theorem gap (hL : 1 ≤ L) (h : F.t L (fun _ => 2 * L) ≤ 1 / 90) (k : ℕ) :
    F.x (fun _ => 2 ^ (k + 1) * L) 1 ≤
      (90 * F.t L (fun _ => 2 * L)) ^ (1 / (L : ℝ)) * F.x (fun _ => 2 ^ (k + 1) * L) 0 := by
  have hs0 : 0 ≤ 90 * F.t L (fun _ => 2 * L) :=
    mul_nonneg (by norm_num) (t_nonneg fun _ => show 1 ≤ 2 * L by omega)
  have h1 := threshold hL h k
  set s := 90 * F.t L (fun _ => 2 * L)
  have hw : ∀ j : Fin 3, 1 ≤ (fun _ : Fin 3 => 2 ^ (k + 1) * L) j :=
    fun _ => Nat.mul_pos (by positivity) hL
  set w : Fin 3 → ℕ := fun _ => 2 ^ (k + 1) * L
  have hN : 1 ≤ 2 ^ k * L := Nat.mul_pos (by positivity) hL
  have hx := lead_pos (F := F) hw
  have h2 : F.x w 1 ^ (2 ^ k * L) ≤ F.t (2 ^ k * L) w * F.x w 0 ^ (2 ^ k * L) := by
    unfold t
    rw [div_mul_cancel₀ _ (pow_pos hx _).ne']
    exact (tail_summable hN hw).le_tsum 0 fun j _ => pow_nonneg (F.nonneg w hw _) _
  have h3 : (s ^ (1 / (L : ℝ))) ^ (2 ^ k * L) = s ^ 2 ^ k := by
    rw [pow_mul', one_div, Real.rpow_inv_natCast_pow hs0 (by omega)]
  refine le_of_pow_le_pow_left₀ (n := 2 ^ k * L) (by omega)
    (mul_nonneg (Real.rpow_nonneg hs0 _) hx.le) ?_
  rw [mul_pow, h3]
  refine h2.trans (mul_le_mul_of_nonneg_right ?_ (pow_nonneg hx.le _))
  have : 0 ≤ s ^ 2 ^ k := pow_nonneg hs0 _
  linarith

/-- **Step (4).**  `P(L) ≤ 1/46` gives `t(L;(2L)³) ≤ 0.01099 < 1/90`. -/
theorem t_of_P (hL : 1 ≤ L) (h : F.P L ≤ 1 / 46) : F.t L (fun _ => 2 * L) ≤ 1099 / 100000 := by
  have hw : ∀ j : Fin 3, 1 ≤ (fun _ : Fin 3 => 2 * L) j := fun _ => show 1 ≤ 2 * L by omega
  have e : (![2 * L, 2 * L, 2 * L] : Fin 3 → ℕ) = fun _ => 2 * L := by
    funext j; fin_cases j <;> rfl
  have z1 := Z_eq (F := F) hL hw
  have z2 := Z_eq (F := F) (show 1 ≤ 2 * L by omega) hw
  have q1 := F.pos _ (cons_pos hL hw)
  have q2 := F.pos _ (cons_pos (show 1 ≤ 2 * L by omega) hw)
  unfold P at h
  rw [e] at h
  have h1 : F.Z (Matrix.vecCons L fun _ => 2 * L) ^ 2 ≤
      Real.exp (1 / 46) * F.Z (Matrix.vecCons (2 * L) fun _ => 2 * L) := by
    calc _ = Real.exp (2 * Real.log (F.Z (Matrix.vecCons L fun _ => 2 * L))) := by
          rw [two_mul (Real.log _), Real.exp_add, Real.exp_log q1, sq]
      _ ≤ Real.exp (1 / 46 + Real.log (F.Z (Matrix.vecCons (2 * L) fun _ => 2 * L))) :=
          Real.exp_le_exp.mpr (by linarith)
      _ = _ := by rw [Real.exp_add, Real.exp_log q2]
  have hX := pow_pos (lead_pos (F := F) hw) L
  have h2 : (1 + F.t L fun _ => 2 * L) ^ 2 ≤
      Real.exp (1 / 46) * (1 + F.t (2 * L) fun _ => 2 * L) := by
    refine le_of_mul_le_mul_left ?_ (pow_pos hX 2)
    rw [z1, z2, pow_mul'] at h1
    calc _ = _ := (mul_pow _ _ 2).symm
      _ ≤ _ := h1
      _ = _ := by ring
  have hK : Real.exp (1 / 46) ≤ 102197715 / 100000000 := by
    refine (Real.exp_bound' (x := 1 / 46) (by norm_num) (by norm_num) (n := 4)
      (by norm_num)).trans ?_
    norm_num [sum_range_succ, Nat.factorial]
  refine arith_two (t_nonneg hw) (t_anti hL (by omega) hw) (t_double hL hw) (Real.exp_pos _).le
    (hK.trans_lt (by norm_num)) h2 (by norm_num) ?_
  norm_num at hK ⊢
  linarith

/-- **Theorem 2.**  If `P(L) ≤ 1/46` at one size `L`, then, with `s = t(L;(2L)³)`:
`s ≤ 0.01099`, `t(2^k L;(2^(k+1) L)³) ≤ (90 s)^(2^k)/90` for all `k`, and the second weight is
at most `(90 s)^(1/L)` times the first on all cubes of side `2^(k+1) L`. -/
theorem threshold_P (hL : 1 ≤ L) (h : F.P L ≤ 1 / 46) :
    F.t L (fun _ => 2 * L) ≤ 1099 / 100000 ∧ ∀ k : ℕ,
      F.t (2 ^ k * L) (fun _ => 2 ^ (k + 1) * L) ≤
        (90 * F.t L (fun _ => 2 * L)) ^ 2 ^ k / 90 ∧
      F.x (fun _ => 2 ^ (k + 1) * L) 1 ≤
        (90 * F.t L (fun _ => 2 * L)) ^ (1 / (L : ℝ)) * F.x (fun _ => 2 ^ (k + 1) * L) 0 := by
  have h1 := t_of_P hL h
  have h2 : F.t L (fun _ => 2 * L) ≤ 1 / 90 := h1.trans (by norm_num)
  exact ⟨h1, fun k => ⟨threshold hL h2 k, gap hL h2 k⟩⟩

/-- An explicit gap, uniform in the size: `x_2 ≤ exp(-0.0109/L) x_1` on all cubes. -/
theorem gap_P (hL : 1 ≤ L) (h : F.P L ≤ 1 / 46) (k : ℕ) :
    F.x (fun _ => 2 ^ (k + 1) * L) 1 ≤
      Real.exp (-(109 / 10000) / L) * F.x (fun _ => 2 ^ (k + 1) * L) 0 := by
  obtain ⟨h1, h2⟩ := threshold_P hL h
  have hw : ∀ j : Fin 3, 1 ≤ (fun _ : Fin 3 => 2 ^ (k + 1) * L) j :=
    fun _ => Nat.mul_pos (by positivity) hL
  have hs0 : 0 ≤ F.t L (fun _ => 2 * L) := t_nonneg fun _ => show 1 ≤ 2 * L by omega
  refine (h2 k).2.trans (mul_le_mul_of_nonneg_right ?_ (lead_pos hw).le)
  have h3 : 90 * F.t L (fun _ => 2 * L) ≤ Real.exp (-(109 / 10000)) := by
    have := Real.add_one_le_exp (-(109 / 10000) : ℝ)
    norm_num at this h1 ⊢; linarith
  calc _ ≤ Real.exp (-(109 / 10000)) ^ (1 / (L : ℝ)) :=
        Real.rpow_le_rpow (by positivity) h3 (by positivity)
    _ = _ := by rw [← Real.exp_mul]; congr 1; ring

/-- Doubling the time: `log Z(2a;w) ≤ 2 log Z(a;w)`. -/
lemma log_double (ha : 1 ≤ a) (hw : ∀ j, 1 ≤ w j) :
    Real.log (F.Z (Matrix.vecCons (2 * a) w)) ≤ 2 * Real.log (F.Z (Matrix.vecCons a w)) := by
  have q1 := F.pos _ (cons_pos ha hw)
  have q2 := F.pos _ (cons_pos (show 1 ≤ 2 * a by omega) hw)
  have h : F.Z (Matrix.vecCons (2 * a) w) ≤ F.Z (Matrix.vecCons a w) ^ 2 := by
    rw [Z_eq ha hw, Z_eq (by omega) hw, pow_mul', mul_pow]
    refine mul_le_mul_of_nonneg_left ?_ (sq_nonneg _)
    nlinarith [t_double (F := F) ha hw, t_nonneg (F := F) (a := a) hw]
  calc _ ≤ Real.log (F.Z (Matrix.vecCons a w) ^ 2) := Real.log_le_log q2 h
    _ = _ := by rw [Real.log_pow]; norm_num

/-- **Corollary.**  `P(L) ≤ D(L)`: the test on cubes implies the test on one box. -/
theorem P_le_D (hL : 1 ≤ L) : F.P L ≤ F.D L := by
  have h2 : 1 ≤ 2 * L := by omega
  have g1 := log_double (F := F) (w := ![L, L, L]) hL (by intro j; fin_cases j <;> simpa)
  have g2 := log_double (F := F) (w := ![2 * L, L, L]) hL (by intro j; fin_cases j <;> simpa)
  have g3 := log_double (F := F) (w := ![2 * L, 2 * L, L]) hL
    (by intro j; fin_cases j <;> simpa)
  have s1 : F.Z ![2 * L, L, L, L] = F.Z ![L, 2 * L, L, L] := by
    rw [← F.symm (Equiv.swap 0 1) ![L, 2 * L, L, L]]
    congr 1; funext i; fin_cases i <;> rfl
  have s2 : F.Z ![2 * L, 2 * L, L, L] = F.Z ![L, 2 * L, 2 * L, L] := by
    rw [← F.symm (Equiv.swap 0 2) ![L, 2 * L, 2 * L, L]]
    congr 1; funext i; fin_cases i <;> rfl
  have s3 : F.Z ![2 * L, 2 * L, 2 * L, L] = F.Z ![L, 2 * L, 2 * L, 2 * L] := by
    rw [← F.symm (Equiv.swap 0 3) ![L, 2 * L, 2 * L, 2 * L]]
    congr 1; funext i; fin_cases i <;> rfl
  rw [s1] at g1; rw [s2] at g2; rw [s3] at g3
  unfold P D
  linarith

/-- **Corollary.**  The conclusions of `threshold_P` and `gap_P` from `D(L) ≤ 1/46`. -/
theorem threshold_D (hL : 1 ≤ L) (h : F.D L ≤ 1 / 46) :
    F.t L (fun _ => 2 * L) ≤ 1099 / 100000 ∧ ∀ k : ℕ,
      F.t (2 ^ k * L) (fun _ => 2 ^ (k + 1) * L) ≤
        (90 * F.t L (fun _ => 2 * L)) ^ 2 ^ k / 90 ∧
      F.x (fun _ => 2 ^ (k + 1) * L) 1 ≤
        Real.exp (-(109 / 10000) / L) * F.x (fun _ => 2 ^ (k + 1) * L) 0 :=
  have hP := (P_le_D hL).trans h
  ⟨(threshold_P hL hP).1, fun k => ⟨((threshold_P hL hP).2 k).1, gap_P hL hP k⟩⟩

end BoxFamily

end QV.Threshold

/-! ### Checks: a non-trivial example, a false threshold, and the constant 4 in step (1) -/

namespace QV.Threshold

open Finset BoxFamily

/-- Weights of the example: `q` levels equal to `1`, then `ε^{w₁w₂w₃}`, then `0`. -/
noncomputable def exX (q : ℕ) (ε : ℝ) (w : Fin 3 → ℕ) (i : ℕ) : ℝ :=
  if i < q then 1 else if i = q then ε ^ ∏ j, w j else 0

lemma exX_zero {q : ℕ} {ε : ℝ} {w : Fin 3 → ℕ} {i : ℕ} (h : q < i) : exX q ε w i = 0 := by
  unfold exX; rw [if_neg (by omega), if_neg (by omega)]

/-- `q` degenerate leading levels and one more level: `Z(a) = q + ε^{a₀a₁a₂a₃}`. -/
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

/-- **The hypotheses are satisfiable** at every size `L`, by a family with a second level:
`D(L) ≤ 1/46`, `P(L) ≤ 1/46` and `t(L;(2L)³) > 0`. -/
theorem satisfiable : ∃ F : BoxFamily, ∀ L, 1 ≤ L →
    F.D L ≤ 1 / 46 ∧ F.P L ≤ 1 / 46 ∧ 0 < F.t L (fun _ => 2 * L) := by
  refine ⟨exF 1 le_rfl (1 / 1000) (by norm_num) (by norm_num), fun L hL => ?_⟩
  set F := exF 1 le_rfl (1 / 1000) (by norm_num) (by norm_num) with hF
  have hD : F.D L ≤ 1 / 46 := by
    have a1 : F.Z ![L, L, L, L] ≤ 1 + 1 / 1000 := by
      change ((1 : ℕ) : ℝ) + (1 / 1000 : ℝ) ^ (∏ j, (![L, L, L, L] : Fin 4 → ℕ) j) ≤ _
      have hne : (∏ j, (![L, L, L, L] : Fin 4 → ℕ) j) ≠ 0 :=
        prod_ne_zero_iff.mpr fun j _ => by fin_cases j <;> simp <;> omega
      have := pow_le_of_le_one (by norm_num : (0 : ℝ) ≤ 1 / 1000) (by norm_num) hne
      push_cast; linarith
    have a0 : 0 < F.Z ![L, L, L, L] := F.pos _ fun j => by fin_cases j <;> simpa
    have a2 : 1 ≤ F.Z ![2 * L, 2 * L, 2 * L, 2 * L] := by
      change _ ≤ ((1 : ℕ) : ℝ) + (1 / 1000 : ℝ) ^ (∏ j, (![2 * L, 2 * L, 2 * L, 2 * L] : Fin 4 → ℕ) j)
      have : (0 : ℝ) ≤ (1 / 1000 : ℝ) ^ (∏ j, (![2 * L, 2 * L, 2 * L, 2 * L] : Fin 4 → ℕ) j) := by
        positivity
      push_cast; linarith
    have b1 := Real.log_le_sub_one_of_pos a0
    have b2 := Real.log_nonneg a2
    unfold D
    norm_num at a1 ⊢; linarith
  refine ⟨hD, (P_le_D hL).trans hD, ?_⟩
  have hw : ∀ j : Fin 3, 1 ≤ (fun _ : Fin 3 => 2 * L) j := fun _ => show 1 ≤ 2 * L by omega
  refine div_pos ?_ (pow_pos (lead_pos hw) _)
  refine (tail_summable hL hw).tsum_pos (fun i => pow_nonneg (F.nonneg _ hw _) _) 0 ?_
  refine pow_pos ?_ _
  change 0 < exX 1 (1 / 1000) _ (0 + 1)
  unfold exX; simp

/-- **Planted false variant 1.**  The threshold cannot be `3`, nor any number `≥ 0.7`:
two exactly degenerate leading levels have `P` below `0.7` and no gap at all. -/
theorem variant_threshold_false {c : ℝ} (hc : 7 / 10 ≤ c) :
    ¬ ∀ (F : BoxFamily) (L : ℕ), 1 ≤ L → F.P L ≤ c →
      F.x (fun _ => 2 * L) 1 < F.x (fun _ => 2 * L) 0 := by
  intro hall
  set F := exF 2 (by norm_num) (1 / 1000) (by norm_num) (by norm_num) with hF
  have h := hall F 1 le_rfl ?_
  · change exX 2 (1 / 1000) (fun _ => 2 * 1) 1 < exX 2 (1 / 1000) (fun _ => 2 * 1) 0 at h
    unfold exX at h
    norm_num at h
  · refine le_trans ?_ hc
    have a1 : F.Z ![1, 2 * 1, 2 * 1, 2 * 1] ≤ 2 * (1 + 1 / 1000) := by
      change ((2 : ℕ) : ℝ) + (1 / 1000 : ℝ) ^ (∏ j, (![1, 2 * 1, 2 * 1, 2 * 1] : Fin 4 → ℕ) j) ≤ _
      have hne : (∏ j, (![1, 2 * 1, 2 * 1, 2 * 1] : Fin 4 → ℕ) j) ≠ 0 :=
        prod_ne_zero_iff.mpr fun j _ => by fin_cases j <;> simp
      have := pow_le_of_le_one (by norm_num : (0 : ℝ) ≤ 1 / 1000) (by norm_num) hne
      push_cast; linarith
    have a0 : 0 < F.Z ![1, 2 * 1, 2 * 1, 2 * 1] := F.pos _ fun j => by fin_cases j <;> simp
    have a2 : 2 ≤ F.Z ![2 * 1, 2 * 1, 2 * 1, 2 * 1] := by
      change _ ≤ ((2 : ℕ) : ℝ) +
        (1 / 1000 : ℝ) ^ (∏ j, (![2 * 1, 2 * 1, 2 * 1, 2 * 1] : Fin 4 → ℕ) j)
      have : (0 : ℝ) ≤ (1 / 1000 : ℝ) ^ (∏ j, (![2 * 1, 2 * 1, 2 * 1, 2 * 1] : Fin 4 → ℕ) j) := by
        positivity
      push_cast; linarith
    have b1 := Real.log_le_log a0 a1
    rw [Real.log_mul (by norm_num) (by norm_num)] at b1
    have b2 := Real.log_le_log (by norm_num) a2
    have b3 := Real.log_le_sub_one_of_pos (show (0 : ℝ) < 1 + 1 / 1000 by norm_num)
    have b4 := Real.log_two_lt_d9
    unfold P
    norm_num at b1 b2 b3 b4 ⊢; linarith

/-- A finite family listed in decreasing order and continued by zeros. -/
lemma exists_list {ι : Type} [Fintype ι] (f : ι → ℝ) (hf : ∀ i, 0 ≤ f i) :
    ∃ x : ℕ → ℝ, (∀ i, 0 ≤ x i) ∧ Antitone x ∧ Summable x ∧
      (∀ a, 1 ≤ a → ∑' i, x i ^ a = ∑ i, f i ^ a) ∧
      ∀ m, (∀ i, f i ≤ f m) → x 0 = f m := by
  classical
  set N := Fintype.card ι
  let e : Fin N ≃ ι := (Fintype.equivFin ι).symm
  let σ := Tuple.sort fun i => - f (e i)
  have hσ : Monotone ((fun i => - f (e i)) ∘ σ) := Tuple.monotone_sort _
  let τ : Fin N ≃ ι := σ.trans e
  let x : ℕ → ℝ := fun i => if h : i < N then f (τ ⟨i, h⟩) else 0
  have hx : ∀ i (h : i < N), x i = f (τ ⟨i, h⟩) := fun i h => dif_pos h
  have hx0 : ∀ i, ¬ i < N → x i = 0 := fun i h => dif_neg h
  have hn : ∀ i, 0 ≤ x i := fun i => by
    by_cases h : i < N
    · rw [hx i h]; exact hf _
    · rw [hx0 i h]
  have ha : Antitone x := by
    intro i j hij
    by_cases h : j < N
    · rw [hx j h, hx i (by omega)]
      have := hσ (show (⟨i, by omega⟩ : Fin N) ≤ ⟨j, h⟩ from hij)
      exact neg_le_neg_iff.mp this
    · rw [hx0 j h]; exact hn i
  refine ⟨x, hn, ha, summable_of_ne_finset_zero (s := range N) fun i hi =>
    hx0 i (by simpa using hi), fun a ha' => ?_, fun m hm => ?_⟩
  · rw [tsum_eq_sum (s := range N) fun i hi => by
      rw [hx0 i (by simpa using hi)]; exact zero_pow (by omega)]
    rw [Finset.sum_range, ← Equiv.sum_comp τ]
    exact sum_congr rfl fun i _ => by rw [hx i i.2]
  · have hj : f m = x (τ.symm m) := by rw [hx _ (τ.symm m).2]; simp
    have h0 : 0 < N := (Nat.zero_le _).trans_lt (τ.symm m).2
    refine le_antisymm ?_ (hj ▸ ha (Nat.zero_le _))
    rw [hx 0 h0]; exact hm _

/-- The gas of straight loops: `Z(a) = ∏_μ (1 + ε^{a_μ})^{∏_{ν ≠ μ} a_ν}`. -/
noncomputable def gasZ (ε : ℝ) (a : Fin 4 → ℕ) : ℝ :=
  ∏ μ, (1 + ε ^ a μ) ^ ∏ ν, if ν = μ then 1 else a ν

/-- The weight of the loops in the three transverse directions, per unit of time. -/
noncomputable def gasC (ε : ℝ) (w : Fin 3 → ℕ) : ℝ :=
  (1 + ε ^ w 0) ^ (w 1 * w 2) * (1 + ε ^ w 1) ^ (w 0 * w 2) * (1 + ε ^ w 2) ^ (w 0 * w 1)

lemma gasZ_cons (ε : ℝ) (a : ℕ) (w : Fin 3 → ℕ) :
    gasZ ε (Matrix.vecCons a w) = gasC ε w ^ a * (1 + ε ^ a) ^ ∏ j, w j := by
  have i0 : (∏ ν : Fin 4, if ν = 0 then 1 else (Matrix.vecCons a w : Fin 4 → ℕ) ν) =
      w 0 * w 1 * w 2 := by
    rw [Fin.prod_univ_four]; change 1 * w 0 * w 1 * w 2 = _; ring
  have i1 : (∏ ν : Fin 4, if ν = 1 then 1 else (Matrix.vecCons a w : Fin 4 → ℕ) ν) =
      a * (w 1 * w 2) := by
    rw [Fin.prod_univ_four]; change a * 1 * w 1 * w 2 = _; ring
  have i2 : (∏ ν : Fin 4, if ν = 2 then 1 else (Matrix.vecCons a w : Fin 4 → ℕ) ν) =
      a * (w 0 * w 2) := by
    rw [Fin.prod_univ_four]; change a * w 0 * 1 * w 2 = _; ring
  have i3 : (∏ ν : Fin 4, if ν = 3 then 1 else (Matrix.vecCons a w : Fin 4 → ℕ) ν) =
      a * (w 0 * w 1) := by
    rw [Fin.prod_univ_four]; change a * w 0 * w 1 * 1 = _; ring
  unfold gasZ gasC
  rw [Fin.prod_univ_four, i0, i1, i2, i3, Fin.prod_univ_three]
  change (1 + ε ^ a) ^ (w 0 * w 1 * w 2) * (1 + ε ^ w 0) ^ (a * (w 1 * w 2)) *
    (1 + ε ^ w 1) ^ (a * (w 0 * w 2)) * (1 + ε ^ w 2) ^ (a * (w 0 * w 1)) = _
  rw [mul_pow, mul_pow, pow_mul' _ a, pow_mul' _ a, pow_mul' _ a]
  ac_rfl

lemma gas_list {ε : ℝ} (h0 : 0 < ε) (h1 : ε < 1) (w : Fin 3 → ℕ) :
    ∃ x : ℕ → ℝ, (∀ i, 0 ≤ x i) ∧ Antitone x ∧ Summable x ∧
      (∀ a, 1 ≤ a → ∑' i, x i ^ a = gasZ ε (Matrix.vecCons a w)) ∧ x 0 = gasC ε w := by
  have hC : 0 < gasC ε w := by unfold gasC; positivity
  obtain ⟨x, x1, x2, x3, x4, x5⟩ := exists_list
    (fun s : Finset (Fin (∏ j, w j)) => gasC ε w * ε ^ s.card) fun s => by positivity
  refine ⟨x, x1, x2, x3, fun a ha => ?_, ?_⟩
  · rw [x4 a ha, gasZ_cons]
    simp only [mul_pow]
    rw [← mul_sum]
    congr 1
    have := Finset.sum_pow_mul_eq_add_pow (ε ^ a) 1 (univ : Finset (Fin (∏ j, w j)))
    simp only [one_pow, mul_one, powerset_univ, card_univ, Fintype.card_fin] at this
    rw [add_comm 1, ← this]
    exact sum_congr rfl fun s _ => by rw [← pow_mul, ← pow_mul, mul_comm]
  · rw [x5 ∅ fun s => ?_]
    · simp
    · simp only [card_empty, pow_zero, mul_one]
      exact mul_le_of_le_one_right hC.le (pow_le_one₀ h0.le h1.le)

/-- The gas of straight loops as a box family. -/
noncomputable def gasF (ε : ℝ) (h0 : 0 < ε) (h1 : ε < 1) : BoxFamily where
  Z := gasZ ε
  symm σ a := by
    unfold gasZ
    rw [← Equiv.prod_comp σ (fun μ => (1 + ε ^ a μ) ^ ∏ ν, if ν = μ then 1 else a ν)]
    refine prod_congr rfl fun μ _ => ?_
    congr 1
    rw [← Equiv.prod_comp σ (fun ν => if ν = σ μ then 1 else a ν)]
    simp [σ.injective.eq_iff]
  pos a _ := by unfold gasZ; positivity
  x w := (gas_list h0 h1 w).choose
  nonneg w _ := (gas_list h0 h1 w).choose_spec.1
  summable w _ := (gas_list h0 h1 w).choose_spec.2.2.1
  anti w _ := (gas_list h0 h1 w).choose_spec.2.1
  trace a w ha _ := ((gas_list h0 h1 w).choose_spec.2.2.2.1 a ha).symm

lemma gas_t {ε : ℝ} (h0 : 0 < ε) (h1 : ε < 1) {a : ℕ} {w : Fin 3 → ℕ} (ha : 1 ≤ a)
    (hw : ∀ j, 1 ≤ w j) : 1 + (gasF ε h0 h1).t a w = (1 + ε ^ a) ^ ∏ j, w j := by
  have hC : 0 < gasC ε w ^ a := by unfold gasC; positivity
  have h := Z_eq (F := gasF ε h0 h1) ha hw
  have e : (gasF ε h0 h1).x w 0 = gasC ε w := (gas_list h0 h1 w).choose_spec.2.2.2.2
  rw [e] at h
  change gasZ ε _ = _ at h
  rw [gasZ_cons] at h
  exact (mul_left_cancel₀ hC.ne' h).symm

/-- **The constant 4 in step (1) is sharp**: for every real `c < 4` the inequality with
exponent `c` in place of `4` is false for some box family (size `1`, other sides `1`). -/
theorem constant_four_sharp {c : ℝ} (hc : c < 4) :
    ¬ ∀ F : BoxFamily,
      (1 + F.t 1 (Function.update (fun _ => 1) 0 4)) ^ 2 ≤
        (1 + F.t 1 (Function.update (fun _ => 1) 0 2)) ^ c *
          (1 + F.t 2 (Function.update (fun _ => 1) 0 4)) := by
  intro hall
  obtain ⟨ε, h0, h1, h2⟩ : ∃ ε : ℝ, 0 < ε ∧ ε < 1 ∧ 4 * ε < 4 - c := by
    refine ⟨min ((4 - c) / 8) (1 / 2), lt_min (by linarith) (by norm_num),
      (min_le_right _ _).trans_lt (by norm_num), ?_⟩
    have := min_le_left ((4 - c) / 8) (1 / 2); linarith
  have h := hall (gasF ε h0 h1)
  have p : ∀ b, 1 ≤ b → ∀ j, 1 ≤ Function.update (fun _ : Fin 3 => 1) 0 b j :=
    fun b hb => up_pos (fun _ => le_rfl) 0 hb
  have q : ∀ b, ∏ j, Function.update (fun _ : Fin 3 => 1) 0 b j = b := fun b => by
    simp [Function.update]
  rw [gas_t h0 h1 le_rfl (p 4 (by norm_num)), gas_t h0 h1 le_rfl (p 2 (by norm_num)),
    gas_t h0 h1 (by norm_num) (p 4 (by norm_num)), q, q, pow_one] at h
  have h3 : 0 < 1 + ε := by linarith
  have h4 := Real.log_le_log (by positivity) h
  rw [Real.log_mul (by positivity) (by positivity), Real.log_rpow (by positivity),
    Real.log_pow, Real.log_pow, Real.log_pow, Real.log_pow] at h4
  have h5 := Real.log_le_sub_one_of_pos (show 0 < 1 + ε ^ 2 by positivity)
  have h6 := Real.one_sub_inv_le_log_of_pos h3
  have h7 : ε / 2 ≤ Real.log (1 + ε) := by
    refine le_trans ?_ h6
    rw [le_sub_iff_add_le, ← le_sub_iff_add_le', inv_le_iff_one_le_mul₀ h3]
    nlinarith
  push_cast at h4
  have h8 : (4 - c) * Real.log (1 + ε) ≤ 2 * ε ^ 2 := by linarith
  have h9 : (4 - c) * (ε / 2) ≤ (4 - c) * Real.log (1 + ε) :=
    mul_le_mul_of_nonneg_left h7 (by linarith)
  nlinarith

/-- **Planted false variant 2.**  Step (1) with the constant `3` in place of `4`. -/
theorem variant_constant_three_false : ¬ ∀ (F : BoxFamily) (L : ℕ) (w : Fin 3 → ℕ) (μ : Fin 3),
    1 ≤ L → (∀ j, 1 ≤ w j) →
      (1 + F.t L (Function.update w μ (4 * L))) ^ 2 ≤
        (1 + F.t L (Function.update w μ (2 * L))) ^ 3 *
          (1 + F.t (2 * L) (Function.update w μ (4 * L))) := by
  intro hall
  refine constant_four_sharp (c := 3) (by norm_num) fun F => ?_
  have h := hall F 1 (fun _ => 1) 0 le_rfl fun _ => le_rfl
  have e : ((3 : ℕ) : ℝ) = 3 := by norm_num
  rw [← e, Real.rpow_natCast]
  exact h

end QV.Threshold

#print axioms QV.Threshold.BoxFamily.one_side
#print axioms QV.Threshold.BoxFamily.threshold
#print axioms QV.Threshold.BoxFamily.threshold_P
#print axioms QV.Threshold.BoxFamily.gap_P
#print axioms QV.Threshold.BoxFamily.P_le_D
#print axioms QV.Threshold.BoxFamily.threshold_D
#print axioms QV.Threshold.satisfiable
#print axioms QV.Threshold.variant_threshold_false
#print axioms QV.Threshold.constant_four_sharp
#print axioms QV.Threshold.variant_constant_three_false
