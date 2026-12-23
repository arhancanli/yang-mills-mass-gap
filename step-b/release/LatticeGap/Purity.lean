import Mathlib
import LatticeGap.YMThreshold

/-!
# One parameter for the purity, and the two steps of the growth argument

Setting: an abstract family of partition functions of four-dimensional periodic boxes
(`QV.Threshold.BoxFamily` of `YMThreshold.lean`).  For transverse sides `w` and time `s` the number

  `pur F s w = 2 log Z(s;w) - log Z(2s;w)`

is `-log` of the purity of the normalised weights.  It is measured by the ratio `r` of a two-level
system with the same purity: `phi r = 2 log(1+r) - log(1+r^2)`.

* `tail_le`    `pur F s w ≤ phi r` with `r < 1` gives `t(s;w) ≤ r` for the sum `t` of the ratios
               of all higher weights to the first;
* `time_step`  one more unit of time: `r` becomes `r^((s+1)/s)`;
* `grow`       a side `2s` becomes `2s+1` or `2s+2` at time `s`: `r` becomes any `R` with
               `(1+1/s) phi r + r^2 (1/s + 1 - r^(2/s)) ≤ phi R`, if `r < 1` and
               `2 r^(2/s) ≤ s (1 - r^(2/s))`.

The method is that of SYLforge, "An information test on one Wilson torus" (13 December 2026).  The
proof of `time_step` is different: no derivative in the time and no convexity, only `cross_le`.
-/

namespace QV.Growth

open Real Finset QV.Threshold QV.Threshold.BoxFamily

noncomputable section

/-! ## 1. The function `phi` -/

/-- `-log` of the purity of two levels with ratio `r`. -/
def phi (r : ℝ) : ℝ := 2 * log (1 + r) - log (1 + r ^ 2)

lemma phi_eq {r : ℝ} (h : 0 ≤ r) : phi r = log ((1 + r) ^ 2 / (1 + r ^ 2)) := by
  rw [phi, log_div (by positivity) (by positivity), log_pow]; norm_num

lemma log_form {A B r : ℝ} (hA : 0 ≤ A) (hB : 0 ≤ B) (hr : 0 ≤ r) :
    2 * log (1 + A) - log (1 + B) ≤ phi r ↔
      (1 + r ^ 2) * (1 + A) ^ 2 ≤ (1 + r) ^ 2 * (1 + B) := by
  have e : 2 * log (1 + A) - log (1 + B) = log ((1 + A) ^ 2 / (1 + B)) := by
    rw [log_div (by positivity) (by positivity), log_pow]; norm_num
  rw [e, phi_eq hr, log_le_log_iff (by positivity) (by positivity),
    div_le_div_iff₀ (by positivity) (by positivity)]
  constructor <;> intro h <;> linarith

lemma phi_mono {r r' : ℝ} (h0 : 0 ≤ r) (h : r ≤ r') (h1 : r' ≤ 1) : phi r ≤ phi r' := by
  have h3 : r * r' ≤ 1 * 1 := mul_le_mul (h.trans h1) h1 (h0.trans h) zero_le_one
  have h2 : 0 ≤ (r' - r) * (1 - r * r') := mul_nonneg (by linarith) (by linarith)
  exact (log_form h0 (sq_nonneg r) (h0.trans h)).mpr (by nlinarith [h2])

lemma phi_nonneg {r : ℝ} (h0 : 0 ≤ r) (h1 : r ≤ 1) : 0 ≤ phi r := by
  have := phi_mono le_rfl h0 h1
  simpa [phi] using this

lemma log_one_add_le {r : ℝ} (h0 : 0 ≤ r) (h1 : r ≤ 1) :
    log (1 + r) ≤ r - r ^ 2 / 2 + r ^ 3 / 2 := by
  rw [log_le_iff_le_exp (by linarith)]
  have hy : 0 ≤ r - r ^ 2 / 2 + r ^ 3 / 2 := by
    nlinarith [pow_nonneg h0 3, mul_nonneg h0 (sub_nonneg.mpr h1)]
  refine le_trans ?_ (quadratic_le_exp_of_nonneg hy)
  have h2 : 0 ≤ r ^ 4 * (5 / 8 - r / 4 + r ^ 2 / 8) :=
    mul_nonneg (by positivity) (by nlinarith [sq_nonneg r])
  have e : 1 + (r - r ^ 2 / 2 + r ^ 3 / 2) + (r - r ^ 2 / 2 + r ^ 3 / 2) ^ 2 / 2 =
      1 + r + r ^ 4 * (5 / 8 - r / 4 + r ^ 2 / 8) := by ring
  rw [e]; linarith

lemma phi_le {r : ℝ} (h0 : 0 ≤ r) (h1 : r ≤ 1) :
    phi r ≤ 2 * r - 2 * r ^ 2 + 3 / 2 * r ^ 3 := by
  have a := log_one_add_le h0 h1
  have b := le_log_one_add_of_nonneg (sq_nonneg r)
  have c : r ^ 2 - r ^ 4 / 2 ≤ 2 * r ^ 2 / (r ^ 2 + 2) := by
    rw [le_div_iff₀ (by positivity)]
    nlinarith [pow_nonneg h0 6]
  have d : r ^ 4 ≤ r ^ 3 := pow_le_pow_of_le_one h0 h1 (by norm_num)
  unfold phi; linarith

lemma le_phi {r : ℝ} (h0 : 0 ≤ r) : 4 * r / (r + 2) - r ^ 2 ≤ phi r := by
  have a := le_log_one_add_of_nonneg h0
  have b := log_le_sub_one_of_pos (show 0 < 1 + r ^ 2 by positivity)
  have e : 4 * r / (r + 2) = 2 * (2 * r / (r + 2)) := by ring
  unfold phi; rw [e]; linarith

lemma phi_gain {r r' b : ℝ} (h0 : 0 ≤ r) (h : r ≤ r') (hb : r' ≤ b) :
    (r' - r) * (2 / (1 + b) - 2 * b) ≤ phi r' - phi r := by
  have hr' := h0.trans h
  have h1 : (r' - r) / (1 + b) ≤ log (1 + r') - log (1 + r) := by
    rw [← log_div (by positivity) (by positivity)]
    refine le_trans ?_ (one_sub_inv_le_log_of_pos (by positivity))
    rw [inv_div, one_sub_div (by positivity), show 1 + r' - (1 + r) = r' - r by ring]
    exact div_le_div_of_nonneg_left (by linarith) (by linarith) (by linarith)
  have h2 : log (1 + r' ^ 2) - log (1 + r ^ 2) ≤ (r' - r) * (2 * b) := by
    rw [← log_div (by positivity) (by positivity)]
    refine (log_le_sub_one_of_pos (by positivity)).trans ?_
    rw [div_sub_one (by positivity), div_le_iff₀ (by positivity)]
    have h3 : (r' - r) * (r' + r) ≤ (r' - r) * (2 * b) :=
      mul_le_mul_of_nonneg_left (by linarith) (by linarith)
    have h4 : 0 ≤ (r' - r) * (2 * b) * r ^ 2 :=
      mul_nonneg (mul_nonneg (by linarith) (by linarith)) (sq_nonneg r)
    nlinarith
  have e : (r' - r) * (2 / (1 + b) - 2 * b) =
      2 * ((r' - r) / (1 + b)) - (r' - r) * (2 * b) := by ring
  rw [e]; unfold phi; linarith

/-! ## 2. Elementary inequalities for sums of powers -/

lemma tangent {q t : ℝ} (h0 : 0 ≤ q) (h : q ≤ t) (n : ℕ) :
    q ^ (n + 1) + (n + 1) * q ^ n * (t - q) ≤ t ^ (n + 1) := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    have h1 := mul_le_mul_of_nonneg_right ih (h0.trans h)
    have h2 : 0 ≤ ((n : ℝ) + 1) * q ^ n * (t - q) ^ 2 := by positivity
    push_cast
    calc _ = (q ^ (n + 1) + (n + 1) * q ^ n * (t - q)) * t
          - (n + 1) * q ^ n * (t - q) ^ 2 := by ring
      _ ≤ t ^ (n + 1) * t := by linarith
      _ = _ := by ring

/-- `q^s - q^(s+2)` increases in `q` as long as `q^2 ≤ s/(s+2)`. -/
lemma pow_loss {q t : ℝ} (h0 : 0 ≤ q) (h : q ≤ t) (ht : t ≤ 1) {s : ℕ} (hs : 1 ≤ s)
    (hts : 2 * t ^ 2 ≤ s * (1 - t ^ 2)) : q ^ s - q ^ (s + 2) ≤ t ^ s - t ^ (s + 2) := by
  obtain ⟨n, rfl⟩ := Nat.exists_eq_add_of_le' hs
  have h1 := tangent h0 h n
  have t0 := h0.trans h
  have t1 : 0 ≤ 1 - t ^ 2 := by nlinarith
  have g : 0 ≤ q ^ n * (t - q) := mul_nonneg (pow_nonneg h0 n) (sub_nonneg.mpr h)
  push_cast at hts
  have h2 : (1 - t ^ 2) * ((n + 1) * q ^ n * (t - q)) ≤
      (1 - t ^ 2) * (t ^ (n + 1) - q ^ (n + 1)) := mul_le_mul_of_nonneg_left (by linarith) t1
  have h3 := mul_le_mul_of_nonneg_right hts g
  have h4 : q * (t + q) ≤ 2 * t ^ 2 := by nlinarith
  have h5 := mul_le_mul_of_nonneg_right h4 g
  have e : t ^ (n + 1) - t ^ (n + 1 + 2) - (q ^ (n + 1) - q ^ (n + 1 + 2)) =
      (1 - t ^ 2) * (t ^ (n + 1) - q ^ (n + 1)) - q * (t + q) * (q ^ n * (t - q)) := by ring
  have e2 : (1 - t ^ 2) * ((n + 1) * q ^ n * (t - q)) =
      (n + 1) * (1 - t ^ 2) * (q ^ n * (t - q)) := by ring
  linarith

/-- If `b_i ≤ τ a_i` then `∑_{i ≠ j} b_i b_j ≤ τ^2 ∑_{i ≠ j} a_i a_j`. -/
lemma cross_le {a b : ℕ → ℝ} {τ : ℝ} (ha0 : ∀ i, 0 ≤ a i) (hb0 : ∀ i, 0 ≤ b i)
    (has : Summable a) (hτ : 0 ≤ τ) (hab : ∀ i, b i ≤ τ * a i) :
    (∑' i, b i) ^ 2 - ∑' i, b i ^ 2 ≤ τ ^ 2 * ((∑' i, a i) ^ 2 - ∑' i, a i ^ 2) := by
  have hbs : Summable b := Summable.of_nonneg_of_le hb0 hab (has.mul_left τ)
  have key : ∀ c : ℕ → ℝ, (∀ i, 0 ≤ c i) → Summable c →
      Summable (fun i => c i * ((∑' j, c j) - c i)) ∧
      (∑' i, c i) ^ 2 - ∑' i, c i ^ 2 = ∑' i, c i * ((∑' j, c j) - c i) := by
    intro c c0 cs
    have h2 := summable_pow c0 cs (k := 2) (by norm_num)
    have e : (fun i => c i * ((∑' j, c j) - c i)) = fun i => c i * (∑' j, c j) - c i ^ 2 := by
      funext i; ring
    rw [e]
    refine ⟨(cs.mul_right _).sub h2, ?_⟩
    rw [(cs.mul_right _).tsum_sub h2, tsum_mul_right, sq]
  rw [(key b hb0 hbs).2, (key a ha0 has).2, ← tsum_mul_left]
  refine (key b hb0 hbs).1.tsum_le_tsum (fun i => ?_) ((key a ha0 has).1.mul_left _)
  have h1 : τ * a i - b i ≤ τ * (∑' j, a j) - ∑' j, b j := by
    rw [← tsum_mul_left, ← (has.mul_left τ).tsum_sub hbs]
    exact ((has.mul_left τ).sub hbs).le_tsum i fun j _ => sub_nonneg.mpr (hab j)
  have h2 : b i ≤ ∑' j, b j := hbs.le_tsum i fun j _ => hb0 j
  have h3 : b i * ((∑' j, b j) - b i) ≤ (τ * a i) * (τ * ((∑' j, a j) - a i)) :=
    mul_le_mul (hab i) (by linarith) (by linarith) (mul_nonneg hτ (ha0 i))
  calc _ ≤ _ := h3
    _ = _ := by ring

/-- `A ≤ r` from the purity inequality in polynomial form. -/
lemma tail_le_alg {A B r : ℝ} (hA : 0 ≤ A) (hr0 : 0 ≤ r) (hr : r < 1) (h1 : B ≤ A)
    (h2 : B ≤ A ^ 2) (h : (1 + r ^ 2) * (1 + A) ^ 2 ≤ (1 + r) ^ 2 * (1 + B)) : A ≤ r := by
  by_contra hc
  rw [not_le] at hc
  have k1 : (1 + r ^ 2) * (1 + A) ≤ (1 + r) ^ 2 := by
    refine le_of_mul_le_mul_right ?_ (show 0 < 1 + A by linarith)
    calc _ = (1 + r ^ 2) * (1 + A) ^ 2 := by ring
      _ ≤ _ := h
      _ ≤ _ := mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _)
  have k0 : r ^ 2 < 1 := by nlinarith
  have k2 : A * r < 1 := by
    by_contra h'
    rw [not_lt] at h'
    have e1 := mul_le_mul_of_nonneg_left k1 hr0
    have e2 := mul_le_mul_of_nonneg_right h' (show 0 ≤ 1 + r ^ 2 by positivity)
    nlinarith
  have k3 : 0 < (A - r) * (1 - A * r) := mul_pos (by linarith) (by linarith)
  have k4 := mul_le_mul_of_nonneg_left h2 (sq_nonneg (1 + r))
  nlinarith

/-- The algebra of the time step. -/
lemma time_alg {A B A' B' r τ : ℝ} (hA : 0 ≤ A) (hAr : A ≤ r) (hr : r < 1)
    (hτ0 : 0 ≤ τ) (hτ1 : τ ≤ 1) (hD : 0 ≤ A ^ 2 - B) (h1 : A' ≤ τ * A)
    (h2 : A' ^ 2 - B' ≤ τ ^ 2 * (A ^ 2 - B))
    (h : (1 + r ^ 2) * (1 + A) ^ 2 ≤ (1 + r) ^ 2 * (1 + B)) :
    (1 + (τ * r) ^ 2) * (1 + A') ^ 2 ≤ (1 + τ * r) ^ 2 * (1 + B') := by
  have r0 := hA.trans hAr
  have a1 : 0 ≤ 1 - A * r := by nlinarith
  have a2 : (A ^ 2 - B) * (1 + r) ^ 2 ≤ 2 * ((r - A) * (1 - A * r)) := by linarith
  have a3 : 0 ≤ (r - A) * (1 - A * r) := mul_nonneg (by linarith) a1
  have a4 : τ ^ 2 ≤ τ := by nlinarith
  have a5 : (1 + τ * r) ^ 2 ≤ (1 + r) ^ 2 := pow_le_pow_left₀ (by positivity) (by nlinarith) 2
  have a6 : (A' ^ 2 - B') * (1 + τ * r) ^ 2 ≤ τ ^ 2 * ((A ^ 2 - B) * (1 + r) ^ 2) := by
    calc _ ≤ τ ^ 2 * (A ^ 2 - B) * (1 + τ * r) ^ 2 :=
          mul_le_mul_of_nonneg_right h2 (sq_nonneg _)
      _ ≤ τ ^ 2 * (A ^ 2 - B) * (1 + r) ^ 2 :=
          mul_le_mul_of_nonneg_left a5 (mul_nonneg (sq_nonneg _) hD)
      _ = _ := by ring
  have a7 : τ ^ 2 * ((A ^ 2 - B) * (1 + r) ^ 2) ≤ τ * (2 * ((r - A) * (1 - A * r))) := by
    calc _ ≤ τ ^ 2 * (2 * ((r - A) * (1 - A * r))) := mul_le_mul_of_nonneg_left a2 (sq_nonneg _)
      _ ≤ _ := mul_le_mul_of_nonneg_right a4 (by linarith)
  have b1 : A' * (τ * r) ≤ A * r := by
    calc _ ≤ (τ * A) * (τ * r) := mul_le_mul_of_nonneg_right h1 (mul_nonneg hτ0 r0)
      _ = τ ^ 2 * (A * r) := by ring
      _ ≤ 1 * (A * r) := mul_le_mul_of_nonneg_right (by linarith) (mul_nonneg hA r0)
      _ = _ := one_mul _
  have a8 : τ * (r - A) * (1 - A * r) ≤ (τ * r - A') * (1 - A' * (τ * r)) :=
    mul_le_mul (by linarith) (by linarith) a1
      (by linarith [mul_nonneg hτ0 (sub_nonneg.mpr hAr)])
  linarith

/-! ## 3. The purity of a box family -/

section Family

variable {F : BoxFamily} {w : Fin 3 → ℕ} {s : ℕ}

/-- `pur F s w = 2 log(1 + t(s;w)) - log(1 + t(2s;w))`, equal to `2 log Z(s;w) - log Z(2s;w)`. -/
def pur (F : BoxFamily) (s : ℕ) (w : Fin 3 → ℕ) : ℝ :=
  2 * log (1 + F.t s w) - log (1 + F.t (2 * s) w)

lemma log_Z {a : ℕ} (ha : 1 ≤ a) (hw : ∀ j, 1 ≤ w j) :
    log (F.Z (Matrix.vecCons a w)) = a * log (F.x w 0) + log (1 + F.t a w) := by
  have h := t_nonneg (F := F) (a := a) hw
  rw [BoxFamily.Z_eq ha hw, log_mul (pow_pos (lead_pos hw) a).ne' (by linarith : 0 < 1 + F.t a w).ne',
    log_pow]

lemma pur_eq (hs : 1 ≤ s) (hw : ∀ j, 1 ≤ w j) : pur F s w =
    2 * log (F.Z (Matrix.vecCons s w)) - log (F.Z (Matrix.vecCons (2 * s) w)) := by
  rw [log_Z hs hw, log_Z (by omega) hw, pur]; push_cast; ring

/-- The ratios of the higher weights to the first. -/
def rat (F : BoxFamily) (w : Fin 3 → ℕ) (i : ℕ) : ℝ := F.x w (i + 1) / F.x w 0

lemma t_eq (F : BoxFamily) (a : ℕ) (w : Fin 3 → ℕ) : F.t a w = ∑' i, rat F w i ^ a := by
  simp only [rat, div_pow]
  rw [tsum_div_const]; rfl

lemma rat_nonneg (hw : ∀ j, 1 ≤ w j) (i : ℕ) : 0 ≤ rat F w i :=
  div_nonneg (F.nonneg w hw _) (F.nonneg w hw _)

lemma rat_le_one (hw : ∀ j, 1 ≤ w j) (i : ℕ) : rat F w i ≤ 1 :=
  div_le_one_of_le₀ (F.anti w hw (Nat.zero_le _)) (F.nonneg w hw _)

lemma rat_summable {a : ℕ} (ha : 1 ≤ a) (hw : ∀ j, 1 ≤ w j) :
    Summable fun i => rat F w i ^ a := by
  simp only [rat, div_pow]
  exact (tail_summable ha hw).div_const _

lemma rat_pow_le {a : ℕ} (ha : 1 ≤ a) (hw : ∀ j, 1 ≤ w j) (i : ℕ) : rat F w i ^ a ≤ F.t a w := by
  rw [t_eq]
  exact (rat_summable ha hw).le_tsum i fun j _ => pow_nonneg (rat_nonneg hw j) a

/-- The purity controls the sum over all higher weights. -/
theorem tail_le (hs : 1 ≤ s) (hw : ∀ j, 1 ≤ w j) {r : ℝ} (hr0 : 0 ≤ r) (hr : r < 1)
    (h : pur F s w ≤ phi r) : F.t s w ≤ r :=
  tail_le_alg (t_nonneg hw) hr0 hr (t_anti hs (by omega) hw) (t_double hs hw)
    ((log_form (t_nonneg hw) (t_nonneg hw) hr0).mp h)

/-- **One more unit of time.** -/
theorem time_step (hs : 1 ≤ s) (hw : ∀ j, 1 ≤ w j) {r R : ℝ} (hr0 : 0 < r) (hr : r < 1)
    (h : pur F s w ≤ phi r) (hR0 : 0 ≤ R) (hR1 : R ≤ 1) (hR : r ^ (s + 1) ≤ R ^ s) :
    pur F (s + 1) w ≤ phi R := by
  have hA := tail_le hs hw hr0.le hr h
  obtain ⟨τ, hτ⟩ : ∃ τ, τ = min (R / r) 1 := ⟨_, rfl⟩
  have hτ0 : 0 ≤ τ := by rw [hτ]; exact le_min (by positivity) zero_le_one
  have hτ1 : τ ≤ 1 := by rw [hτ]; exact min_le_right _ _
  have hq : ∀ i, rat F w i ≤ τ := fun i => by
    rw [hτ]
    refine le_min ?_ (rat_le_one hw i)
    refine le_of_pow_le_pow_left₀ (n := s) (by omega) (by positivity)
      ((rat_pow_le hs hw i).trans (hA.trans ?_))
    rw [div_pow, le_div_iff₀ (pow_pos hr0 s), ← pow_succ']
    exact hR
  have hb : ∀ i, rat F w i ^ (s + 1) ≤ τ * rat F w i ^ s := fun i => by
    rw [pow_succ']
    exact mul_le_mul_of_nonneg_right (hq i) (pow_nonneg (rat_nonneg hw i) s)
  have h1 : F.t (s + 1) w ≤ τ * F.t s w := by
    rw [t_eq, t_eq, ← tsum_mul_left]
    exact (rat_summable (by omega) hw).tsum_le_tsum hb ((rat_summable hs hw).mul_left τ)
  have e : ∀ a, F.t (2 * a) w = ∑' i, (rat F w i ^ a) ^ 2 := fun a => by
    rw [t_eq]; exact tsum_congr fun i => by rw [← pow_mul, mul_comm]
  have h2 : F.t (s + 1) w ^ 2 - F.t (2 * (s + 1)) w ≤ τ ^ 2 * (F.t s w ^ 2 - F.t (2 * s) w) := by
    rw [e, e, t_eq, t_eq]
    exact cross_le (fun i => pow_nonneg (rat_nonneg hw i) s)
      (fun i => pow_nonneg (rat_nonneg hw i) (s + 1)) (rat_summable hs hw) hτ0 hb
  have key := time_alg (t_nonneg hw) hA hr hτ0 hτ1 (sub_nonneg.mpr (t_double hs hw)) h1 h2
    ((log_form (t_nonneg hw) (t_nonneg hw) hr0.le).mp h)
  have h3 : pur F (s + 1) w ≤ phi (τ * r) :=
    (log_form (t_nonneg hw) (t_nonneg hw) (mul_nonneg hτ0 hr0.le)).mpr key
  refine h3.trans (phi_mono (mul_nonneg hτ0 hr0.le) ?_ hR1)
  calc τ * r ≤ R / r * r := mul_le_mul_of_nonneg_right (by rw [hτ]; exact min_le_left _ _) hr0.le
    _ = R := div_mul_cancel₀ _ hr0.ne'

/-- `Z(n;u)^(1/n)` decreases in `n`. -/
lemma norm_mono {n m : ℕ} (hn : 1 ≤ n) (hnm : n ≤ m) {u : Fin 3 → ℕ} (hu : ∀ j, 1 ≤ u j) :
    n * log (F.Z (Matrix.vecCons m u)) ≤ m * log (F.Z (Matrix.vecCons n u)) := by
  have hm := hn.trans hnm
  have n0 : (0 : ℝ) < n := by exact_mod_cast hn
  have N0 := F.pos _ (cons_pos hn hu)
  have M0 := F.pos _ (cons_pos hm hu)
  obtain ⟨Y, hY⟩ : ∃ Y, Y = exp (log (F.Z (Matrix.vecCons n u)) / n) := ⟨_, rfl⟩
  have Y0 : 0 < Y := by rw [hY]; exact exp_pos _
  have Yn : Y ^ n = F.Z (Matrix.vecCons n u) := by
    rw [hY, ← exp_nat_mul, show (n : ℝ) * (log (F.Z (Matrix.vecCons n u)) / n) =
      log (F.Z (Matrix.vecCons n u)) by field_simp, exp_log N0]
  have hx0 := F.nonneg u hu
  have hsn := summable_pow hx0 (F.summable u hu) hn
  have hxY : ∀ i, F.x u i ≤ Y := fun i => le_of_pow_le_pow_left₀ (n := n) (by omega) Y0.le (by
    rw [Yn, F.trace n u hn hu]; exact hsn.le_tsum i fun j _ => pow_nonneg (hx0 j) n)
  have h0 : ∀ i, F.x u i ^ m ≤ Y ^ (m - n) * F.x u i ^ n := fun i => by
    calc F.x u i ^ m = F.x u i ^ (m - n) * F.x u i ^ n := by rw [← pow_add]; congr 1; omega
      _ ≤ _ := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hx0 i) (hxY i) _)
        (pow_nonneg (hx0 i) n)
  have h1 : F.Z (Matrix.vecCons m u) ≤ Y ^ m := by
    rw [F.trace m u hm hu]
    calc _ ≤ ∑' i, Y ^ (m - n) * F.x u i ^ n :=
          (summable_pow hx0 (F.summable u hu) hm).tsum_le_tsum h0 (hsn.mul_left _)
      _ = Y ^ (m - n) * Y ^ n := by rw [tsum_mul_left, ← F.trace n u hn hu, Yn]
      _ = Y ^ m := by rw [← pow_add]; congr 1; omega
  have h2 := log_le_log M0 h1
  rw [log_pow, hY, log_exp] at h2
  calc _ ≤ n * (m * (log (F.Z (Matrix.vecCons n u)) / n)) := mul_le_mul_of_nonneg_left h2 n0.le
    _ = _ := by field_simp

/-- What a longer time costs: the bound used for the second factor of `grow`. -/
lemma loss (hs : 1 ≤ s) (hw : ∀ j, 1 ≤ w j) {r t : ℝ} (hA : F.t s w ≤ r) (ht0 : 0 < t)
    (ht1 : t ≤ 1) (hts : t ^ s = r) (hst : 2 * t ^ 2 ≤ s * (1 - t ^ 2)) {m : ℕ}
    (hm1 : 2 * s ≤ m) (hm2 : m ≤ 2 * s + 2) :
    F.t (2 * s) w - F.t m w ≤ r ^ 2 * (1 - t ^ 2) := by
  have hr0 : 0 < r := hts ▸ pow_pos ht0 s
  have t2 : 0 ≤ 1 - t ^ 2 := by nlinarith
  have hq : ∀ i, rat F w i ≤ t := fun i => le_of_pow_le_pow_left₀ (n := s) (by omega) ht0.le
    ((rat_pow_le hs hw i).trans (hA.trans hts.ge))
  have h1 : ∀ i, rat F w i ^ (2 * s) - rat F w i ^ m ≤ r * (1 - t ^ 2) * rat F w i ^ s := by
    intro i
    have q0 := rat_nonneg (F := F) hw i
    have a := pow_le_pow_of_le_one q0 (rat_le_one hw i) hm2
    have b := mul_le_mul_of_nonneg_left (pow_loss q0 (hq i) ht1 hs hst) (pow_nonneg q0 s)
    calc _ ≤ rat F w i ^ (2 * s) - rat F w i ^ (2 * s + 2) := by linarith
      _ = rat F w i ^ s * (rat F w i ^ s - rat F w i ^ (s + 2)) := by ring
      _ ≤ _ := b
      _ = _ := by rw [pow_add t s 2, hts]; ring
  have s1 := rat_summable (F := F) (a := 2 * s) (by omega) hw
  have s2 := rat_summable (F := F) (a := m) (by omega) hw
  calc F.t (2 * s) w - F.t m w = ∑' i, (rat F w i ^ (2 * s) - rat F w i ^ m) := by
        rw [s1.tsum_sub s2, t_eq, t_eq]
    _ ≤ ∑' i, r * (1 - t ^ 2) * rat F w i ^ s :=
        (s1.sub s2).tsum_le_tsum h1 ((rat_summable hs hw).mul_left _)
    _ = r * (1 - t ^ 2) * F.t s w := by rw [tsum_mul_left, ← t_eq]
    _ ≤ r * (1 - t ^ 2) * r := mul_le_mul_of_nonneg_left hA (mul_nonneg hr0.le t2)
    _ = _ := by ring

/-- **One longer side.**  At time `s` a transverse side `2s` is replaced by `m = 2s, 2s+1, 2s+2`. -/
theorem grow (hs : 1 ≤ s) (hw : ∀ j, 1 ≤ w j) (μ : Fin 3) (hμ : w μ = 2 * s) {r t R : ℝ}
    (hr : r < 1) (h : pur F s w ≤ phi r) (ht0 : 0 < t) (ht1 : t ≤ 1) (hts : t ^ s = r)
    (hst : 2 * t ^ 2 ≤ s * (1 - t ^ 2)) {m : ℕ} (hm1 : 2 * s ≤ m) (hm2 : m ≤ 2 * s + 2)
    (hR : (1 + 1 / (s : ℝ)) * phi r + r ^ 2 * (1 / s + (1 - t ^ 2)) ≤ phi R) :
    pur F s (Function.update w μ m) ≤ phi R := by
  have s0 : (0 : ℝ) < s := by exact_mod_cast hs
  have hr0 : 0 < r := hts ▸ pow_pos ht0 s
  have hA := tail_le hs hw hr0.le hr h
  have hm : 1 ≤ m := by omega
  have self : Function.update w μ (2 * s) = w := by rw [← hμ]; exact Function.update_eq_self μ w
  have d1 := dual (F := F) w μ m s
  have d2 := dual (F := F) w μ m (2 * s)
  have d3 := dual (F := F) w μ (2 * s) s
  rw [self] at d2 d3
  have n1 := norm_mono (F := F) (n := 2 * s) (m := m) (by omega) hm1 (up_pos hw μ hs)
  rw [← d1, ← d3] at n1
  have p0 := pur_eq (F := F) hs hw
  have z1 := log_Z (F := F) (a := 2 * s) (by omega) hw
  have z2 := log_Z (F := F) hm hw
  have T2 := t_nonneg (F := F) (a := 2 * s) hw
  have Tm := t_nonneg (F := F) (a := m) hw
  have Tle : F.t m w ≤ F.t (2 * s) w := t_anti (by omega) hm1 hw
  have T2r : F.t (2 * s) w ≤ r ^ 2 :=
    (t_double hs hw).trans (pow_le_pow_left₀ (t_nonneg hw) hA 2)
  have l1 : log (1 + F.t (2 * s) w) ≤ r ^ 2 := by
    have := log_le_sub_one_of_pos (show 0 < 1 + F.t (2 * s) w by linarith)
    linarith
  have l2 : log (1 + F.t (2 * s) w) - log (1 + F.t m w) ≤ F.t (2 * s) w - F.t m w := by
    rw [← log_div (by linarith) (by linarith)]
    refine (log_le_sub_one_of_pos (div_pos (by linarith) (by linarith))).trans ?_
    rw [div_sub_one (by linarith), div_le_iff₀ (by linarith)]
    nlinarith [mul_nonneg (sub_nonneg.mpr Tle) Tm]
  have l3 := loss hs hw hA ht0 ht1 hts hst hm1 hm2
  obtain ⟨v, hv⟩ : ∃ v : ℝ, v = m / (2 * s) := ⟨_, rfl⟩
  have v1 : 0 ≤ v - 1 := by
    rw [hv, sub_nonneg, le_div_iff₀ (by positivity)]; exact_mod_cast (by omega : 1 * (2 * s) ≤ m)
  have v2 : v - 1 ≤ 1 / s := by
    have : (m : ℝ) ≤ 2 * s + 2 := by exact_mod_cast hm2
    rw [hv, sub_le_iff_le_add, div_le_iff₀ (by positivity)]
    calc (m : ℝ) ≤ 2 * s + 2 := this
      _ = _ := by field_simp; ring
  have v3 : v * (2 * s) = m := by rw [hv]; field_simp
  push_cast at n1 z1
  have n2 : 2 * log (F.Z (Matrix.vecCons s (Function.update w μ m))) ≤
      v * (2 * log (F.Z (Matrix.vecCons s w))) := by
    refine le_of_mul_le_mul_left ?_ s0
    calc _ = 2 * s * log (F.Z (Matrix.vecCons s (Function.update w μ m))) := by ring
      _ ≤ _ := n1
      _ = v * (2 * s) * log (F.Z (Matrix.vecCons s w)) := by rw [v3]
      _ = _ := by ring
  have e1 : v * (2 * log (F.Z (Matrix.vecCons s w))) =
      v * pur F s w + m * log (F.x w 0) + v * log (1 + F.t (2 * s) w) := by
    rw [p0, z1, ← v3]; ring
  rw [pur_eq hs (up_pos hw μ hm), d2, z2]
  have ph := phi_nonneg hr0.le hr.le
  have f1 : v * pur F s w ≤ (1 + 1 / s) * phi r :=
    (mul_le_mul_of_nonneg_left h (by linarith)).trans
      (mul_le_mul_of_nonneg_right (by linarith) ph)
  have f2 : (v - 1) * log (1 + F.t (2 * s) w) ≤ 1 / s * r ^ 2 :=
    (mul_le_mul_of_nonneg_left l1 v1).trans (mul_le_mul_of_nonneg_right v2 (sq_nonneg r))
  have f3 : r ^ 2 * (1 / (s : ℝ) + (1 - t ^ 2)) = 1 / s * r ^ 2 + r ^ 2 * (1 - t ^ 2) := by ring
  rw [f3] at hR
  linarith

end Family

end

end QV.Growth
