import Mathlib
import LatticeGap.YMThreshold
import LatticeGap.Purity

/-!
# Growing the box by the factor `1 + 1/s`, and the closed form

`Inv F L s r` says: at time `s` every transverse box with sides in `[2L, 2s]` has `pur ≤ phi r`.

* `inv_succ`   from `s` to `s+1`: three sides are lengthened one after another (`StepOK`), then one
               more unit of time;
* `closed`     if `r ≤ exp(-(m s + 3C(1+1/s)))` holds at one `s = s0`, it holds at every later `s`;
               the constants have to satisfy the conditions in `Data` and `ζ ≤ m s0 + 3C`;
* `concl_of_inv`  a gap `exp(-m)` on **every** transverse box with sides at least `2L`.
-/

namespace QV.Growth

open Real Finset QV.Threshold QV.Threshold.BoxFamily

noncomputable section

variable {F : BoxFamily} {L s : ℕ}

/-- One side is lengthened at time `s`: numbers `r → r'` allowed by `grow`.  Here `t = r^(1/s)`. -/
def StepOK (s : ℕ) (r r' : ℝ) : Prop := 0 < r ∧ r ≤ r' ∧ r' < 1 ∧ ∃ t : ℝ, 0 < t ∧ t ≤ 1 ∧
  t ^ s = r ∧ 2 * t ^ 2 ≤ s * (1 - t ^ 2) ∧
  (1 + 1 / (s : ℝ)) * phi r + r ^ 2 * (1 / s + (1 - t ^ 2)) ≤ phi r'

/-- All transverse boxes with sides in `[2L, 2s]` pass at time `s` with the number `r`. -/
def Inv (F : BoxFamily) (L s : ℕ) (r : ℝ) : Prop :=
  ∀ w : Fin 3 → ℕ, (∀ j, 2 * L ≤ w j) → (∀ j, w j ≤ 2 * s) → pur F s w ≤ phi r

lemma Inv.mono {r r' : ℝ} (h : Inv F L s r) (h0 : 0 ≤ r) (h1 : r ≤ r') (h2 : r' ≤ 1) :
    Inv F L s r' := fun w a b => (h w a b).trans (phi_mono h0 h1 h2)

/-- At `s = L` the only box is the cube `(2L)^3`. -/
lemma inv_base (hL : 1 ≤ L) {r : ℝ} (h : F.P L ≤ phi r) : Inv F L L r := by
  intro w h1 h2
  have e : w = fun _ => 2 * L := funext fun j => le_antisymm (h2 j) (h1 j)
  have e' : (![2 * L, 2 * L, 2 * L] : Fin 3 → ℕ) = fun _ => 2 * L := by
    funext j; fin_cases j <;> rfl
  rw [e, pur_eq hL fun _ => show 1 ≤ 2 * L by omega]
  unfold BoxFamily.P at h
  rwa [e'] at h

lemma stage (hs : 1 ≤ s) {u : Fin 3 → ℕ} (hu : ∀ j, 1 ≤ u j) (μ : Fin 3) (m : ℕ)
    (h1 : u μ = min m (2 * s)) (hm : m ≤ 2 * s + 2) {r r' : ℝ} (ok : StepOK s r r')
    (h : pur F s u ≤ phi r) : pur F s (Function.update u μ m) ≤ phi r' := by
  obtain ⟨r0, rr, r1, t, t0, t1, ts, st, num⟩ := ok
  rcases le_total m (2 * s) with c | c
  · have e : m = u μ := by omega
    have : Function.update u μ m = u := by rw [e]; exact Function.update_eq_self μ u
    rw [this]; exact h.trans (phi_mono r0.le rr r1.le)
  · exact grow hs hu μ (by omega) (rr.trans_lt r1) h t0 t1 ts st c hm num

/-- **From `s` to `s+1`.** -/
theorem inv_succ (hL : 1 ≤ L) (hs : L ≤ s) {r0 r1 r2 r3 R : ℝ} (h : Inv F L s r0)
    (o1 : StepOK s r0 r1) (o2 : StepOK s r1 r2) (o3 : StepOK s r2 r3) (hR0 : 0 ≤ R) (hR1 : R ≤ 1)
    (hR : r3 ^ (s + 1) ≤ R ^ s) : Inv F L (s + 1) R := by
  intro w w1 w2
  have hs1 : 1 ≤ s := hL.trans hs
  have w3 : ∀ j, w j ≤ 2 * s + 2 := fun j => by have := w2 j; omega
  have wp : ∀ j, 1 ≤ w j := fun j => by have := w1 j; omega
  obtain ⟨u, hu⟩ : ∃ u : Fin 3 → ℕ, u = fun j => min (w j) (2 * s) := ⟨_, rfl⟩
  have huj : ∀ j, u j = min (w j) (2 * s) := fun j => by rw [hu]
  have a0 : pur F s u ≤ phi r0 := h u (fun j => by have := w1 j; rw [huj]; omega)
    (fun j => by rw [huj]; omega)
  have p0 : ∀ j, 1 ≤ u j := fun j => by have := wp j; rw [huj]; omega
  have a1 := stage hs1 p0 0 (w 0) (huj 0) (w3 0) o1 a0
  have p1 := up_pos p0 0 (wp 0)
  have a2 := stage hs1 p1 1 (w 1) (by rw [Function.update_of_ne (by decide)]; exact huj 1)
    (w3 1) o2 a1
  have p2 := up_pos p1 1 (wp 1)
  have a3 := stage hs1 p2 2 (w 2)
    (by rw [Function.update_of_ne (by decide), Function.update_of_ne (by decide)]; exact huj 2)
    (w3 2) o3 a2
  have e : Function.update (Function.update (Function.update u 0 (w 0)) 1 (w 1)) 2 (w 2) = w := by
    funext j; fin_cases j <;> simp [Function.update]
  rw [e] at a3
  exact time_step hs1 wp (o3.1.trans_le o3.2.1) o3.2.2.1 a3 hR0 hR1 hR

/-! ## The closed form -/

/-- The conditions on the constants: `b` bounds `exp(-ζ)`, and `C` is at least
`(2 - b + 3b^2/2 + 2bζ) / (2/(1+b) - 2b)`. -/
structure Data (ζ b C : ℝ) : Prop where
  hζ : 3 / 2 ≤ ζ
  hb : exp (-ζ) ≤ b
  hb1 : b ≤ 1 / 3
  hC : 0 ≤ C
  key : 2 - b + 3 / 2 * b ^ 2 + 2 * b * ζ ≤ C * (2 / (1 + b) - 2 * b)

lemma exp_neg_mul_le {y : ℝ} : exp (-y) * (1 + y) ≤ 1 := by
  calc _ ≤ exp (-y) * exp y :=
        mul_le_mul_of_nonneg_left (by linarith [add_one_le_exp y]) (exp_pos _).le
    _ = 1 := by rw [← exp_add]; simp

/-- In the closed form each longer side costs `C/s` in `z = -log r`. -/
lemma step_closed {ζ b C : ℝ} (D : Data ζ b C) (hs : 1 ≤ s) {z : ℝ} (hz : ζ ≤ z - C / s) :
    StepOK s (exp (-z)) (exp (-(z - C / s))) := by
  obtain ⟨hζ, hb, hb1, hC, key⟩ := D
  have s0 : (0 : ℝ) < s := by exact_mod_cast hs
  have hCs : 0 ≤ C / s := div_nonneg hC s0.le
  have b0 : 0 < b := (exp_pos _).trans_le hb
  have hz' : ζ ≤ z := by linarith
  have r0 := exp_pos (-z)
  have rr : exp (-z) ≤ exp (-(z - C / s)) := exp_le_exp.mpr (by linarith)
  have rb : exp (-(z - C / s)) ≤ b := (exp_le_exp.mpr (by linarith)).trans hb
  have t2 : exp (-(z / s)) ^ 2 = exp (-(2 * z / s)) := by
    rw [← exp_nat_mul]; congr 1; push_cast; ring
  have y0 : 0 ≤ 2 * z / s := div_nonneg (by linarith) s0.le
  refine ⟨r0, rr, by linarith, exp (-(z / s)), exp_pos _, ?_, ?_, ?_, ?_⟩
  · exact exp_le_one_iff.mpr (neg_nonpos.mpr (div_nonneg (by linarith) s0.le))
  · rw [← exp_nat_mul]; congr 1; field_simp
  · rw [t2]
    have h1 := exp_neg_mul_le (y := 2 * z / s)
    have h2 : exp (-(2 * z / s)) * (1 + 2 / s) ≤ 1 := by
      refine le_trans (mul_le_mul_of_nonneg_left ?_ (exp_pos _).le) h1
      have : 2 / (s : ℝ) ≤ 2 * z / s := div_le_div_of_nonneg_right (by linarith) s0.le
      linarith
    have h3 : exp (-(2 * z / s)) * (1 + 2 / s) * s ≤ 1 * s := mul_le_mul_of_nonneg_right h2 s0.le
    have h4 : exp (-(2 * z / s)) * (1 + 2 / s) * s = exp (-(2 * z / s)) * s
        + 2 * exp (-(2 * z / s)) := by field_simp
    linarith
  · rw [t2]
    obtain ⟨r, hr⟩ : ∃ r, r = exp (-z) := ⟨_, rfl⟩
    obtain ⟨r', hr'⟩ : ∃ r', r' = exp (-(z - C / s)) := ⟨_, rfl⟩
    rw [← hr, ← hr']
    rw [← hr] at r0 rr
    rw [← hr'] at rr rb
    have h1 : 1 - exp (-(2 * z / s)) ≤ 2 * z / s := by
      linarith [add_one_le_exp (-(2 * z / s))]
    have h2 : r * (C / s) ≤ r' - r := by
      have : r' = r * exp (C / s) := by rw [hr, hr', ← exp_add]; congr 1; ring
      rw [this]
      nlinarith [mul_le_mul_of_nonneg_left (add_one_le_exp (C / s)) r0.le]
    have K0 : 0 ≤ 2 / (1 + b) - 2 * b := by
      rw [sub_nonneg, le_div_iff₀ (by linarith)]; nlinarith
    have h3 := phi_gain r0.le rr rb
    have h4 := mul_le_mul_of_nonneg_right h2 K0
    have h5 : r / s * (2 - b + 3 / 2 * b ^ 2 + 2 * b * ζ) ≤
        r * (C / s) * (2 / (1 + b) - 2 * b) := by
      calc _ ≤ r / s * (C * (2 / (1 + b) - 2 * b)) :=
            mul_le_mul_of_nonneg_left key (div_nonneg r0.le s0.le)
        _ = _ := by ring
    have h6 := phi_le r0.le ((rr.trans rb).trans (by linarith))
    have h7 : r * (1 + (z - ζ)) ≤ b := by
      calc _ = exp (-ζ) * (exp (-(z - ζ)) * (1 + (z - ζ))) := by
            rw [← mul_assoc, ← exp_add, hr]; congr 2; ring
        _ ≤ exp (-ζ) * 1 := mul_le_mul_of_nonneg_left exp_neg_mul_le (exp_pos _).le
        _ ≤ b := by rw [mul_one]; exact hb
    have h8 : 0 ≤ 2 * ζ - 1 + 3 / 2 * b := by linarith
    have h9 := mul_le_mul_of_nonneg_right h7 h8
    have h10 : 0 ≤ r * (z - ζ) * (2 * ζ - 1 + 3 / 2 * b - 2) :=
      mul_nonneg (mul_nonneg r0.le (by linarith)) (by linarith)
    have h11 : r * (3 / 2 * r) ≤ r * (3 / 2 * b) :=
      mul_le_mul_of_nonneg_left (by linarith [rr.trans rb]) r0.le
    have h12 : r * (2 * z - 1 + 3 / 2 * r) ≤ b * (2 * ζ - 1 + 3 / 2 * b) := by linarith
    have h13 : phi r + r ^ 2 * (1 + 2 * z) ≤ r * (2 - b + 3 / 2 * b ^ 2 + 2 * b * ζ) := by
      have := mul_le_mul_of_nonneg_left h12 r0.le
      linarith
    have h14 := mul_le_mul_of_nonneg_left h13 (div_nonneg zero_le_one s0.le)
    have h15 := mul_le_mul_of_nonneg_left h1 (sq_nonneg r)
    have e1 : 1 / (s : ℝ) * (phi r + r ^ 2 * (1 + 2 * z)) =
        1 / s * phi r + r ^ 2 * (1 / s) + r ^ 2 * (2 * z / s) := by ring
    have e2 : 1 / (s : ℝ) * (r * (2 - b + 3 / 2 * b ^ 2 + 2 * b * ζ)) =
        r / s * (2 - b + 3 / 2 * b ^ 2 + 2 * b * ζ) := by ring
    rw [e1, e2] at h14
    have e3 : (1 + 1 / (s : ℝ)) * phi r + r ^ 2 * (1 / s + (1 - exp (-(2 * z / s)))) =
        phi r + 1 / s * phi r + r ^ 2 * (1 / s) + r ^ 2 * (1 - exp (-(2 * z / s))) := by ring
    rw [e3]
    linarith

/-- **The closed form is kept for ever.** -/
theorem closed {ζ b C m : ℝ} (D : Data ζ b C) (hm : 0 ≤ m) (hL : 1 ≤ L) {s0 : ℕ} (hs0 : L ≤ s0)
    (h0 : ζ ≤ m * s0 + 3 * C) (h : Inv F L s0 (exp (-(m * s0 + 3 * C * (1 + 1 / s0))))) :
    ∀ s : ℕ, s0 ≤ s → Inv F L s (exp (-(m * s + 3 * C * (1 + 1 / s)))) := by
  intro s hs
  induction s, hs using Nat.le_induction with
  | base => exact h
  | succ s hs ih =>
    have hs1 : 1 ≤ s := (hL.trans hs0).trans hs
    have p0 : (0 : ℝ) < s := by exact_mod_cast hs1
    have hC := D.hC
    have hCs : 0 ≤ C / s := div_nonneg hC p0.le
    have h1 : ζ ≤ m * s + 3 * C := by
      have : (s0 : ℝ) ≤ s := by exact_mod_cast hs
      linarith [mul_le_mul_of_nonneg_left this hm]
    obtain ⟨z, hz⟩ : ∃ z, z = m * s + 3 * C * (1 + 1 / (s : ℝ)) := ⟨_, rfl⟩
    have hz3 : z - C / s - C / s - C / s = m * s + 3 * C := by rw [hz]; ring
    rw [← hz] at ih
    have o1 := step_closed (s := s) D hs1 (z := z) (by linarith)
    have o2 := step_closed (s := s) D hs1 (z := z - C / s) (by linarith)
    have o3 := step_closed (s := s) D hs1 (z := z - C / s - C / s) (by linarith)
    refine inv_succ hL (hs0.trans hs) ih o1 o2 o3 (exp_pos _).le (exp_le_one_iff.mpr ?_) ?_
    · have : 0 ≤ m * ((s + 1 : ℕ) : ℝ) + 3 * C * (1 + 1 / ((s + 1 : ℕ) : ℝ)) := by positivity
      linarith
    · rw [hz3, ← exp_nat_mul, ← exp_nat_mul]
      refine exp_le_exp.mpr ?_
      have e : ((s + 1 : ℕ) : ℝ) * -(m * s + 3 * C) - (s : ℝ) * -(m * ((s + 1 : ℕ) : ℝ)
          + 3 * C * (1 + 1 / ((s + 1 : ℕ) : ℝ))) = -(3 * C / (s + 1)) := by
        push_cast; field_simp; ring
      have : 0 ≤ 3 * C / ((s : ℝ) + 1) := by positivity
      linarith

/-- The conclusion: a gap `exp(-m)` on every transverse box with sides at least `2L`, and a bound on
the sum over all higher weights of `(x i / x 0) ^ n` at the times `n ≥ s0` with `2n` at least the
largest side. -/
def Concl (F : BoxFamily) (L s0 : ℕ) (m : ℝ) : Prop :=
  (∀ w : Fin 3 → ℕ, (∀ j, 2 * L ≤ w j) → F.x w 1 ≤ exp (-m) * F.x w 0) ∧
  ∀ (w : Fin 3 → ℕ) (n : ℕ), (∀ j, 2 * L ≤ w j) → s0 ≤ n → (∀ j, w j ≤ 2 * n) →
    F.t n w ≤ exp (-(m * n)) / 30

theorem concl_of_inv {c m : ℝ} (hL : 1 ≤ L) {s0 : ℕ} (hs0 : L ≤ s0) (hm : 0 ≤ m) (hc0 : 0 < c)
    (hc : 30 ≤ exp c) (h : ∀ s : ℕ, s0 ≤ s → Inv F L s (exp (-(m * s + c * (1 + 1 / s))))) :
    Concl F L s0 m := by
  have key : ∀ (w : Fin 3 → ℕ) (n : ℕ), (∀ j, 2 * L ≤ w j) → s0 ≤ n → (∀ j, w j ≤ 2 * n) →
      F.t n w ≤ exp (-(m * n)) / 30 := by
    intro w n w1 hn w2
    have hn1 : 1 ≤ n := (hL.trans hs0).trans hn
    have p0 : (0 : ℝ) < n := by exact_mod_cast hn1
    have e1 : 0 ≤ c * (1 / (n : ℝ)) := by positivity
    have e2 : 0 ≤ m * (n : ℝ) := by positivity
    have h1 := tail_le hn1 (fun j => by have := w1 j; omega) (exp_pos _).le
      (lt_of_lt_of_eq (exp_lt_exp.mpr (show _ < (0 : ℝ) by linarith)) exp_zero) (h n hn w w1 w2)
    refine h1.trans ?_
    rw [le_div_iff₀ (by norm_num)]
    calc _ ≤ exp (-(m * n + c * (1 + 1 / n))) * exp c :=
          mul_le_mul_of_nonneg_left hc (exp_pos _).le
      _ = exp (-(m * n) - c * (1 / n)) := by rw [← exp_add]; congr 1; ring
      _ ≤ _ := exp_le_exp.mpr (by linarith)
  refine ⟨fun w w1 => ?_, key⟩
  have wp : ∀ j, 1 ≤ w j := fun j => by have := w1 j; omega
  have w3 : ∀ j, w j ≤ w 0 + w 1 + w 2 := by
    intro j; fin_cases j <;> simp <;> omega
  have h1 := key w (s0 + (w 0 + w 1 + w 2)) w1 (by omega) (fun j => by have := w3 j; omega)
  obtain ⟨n, hn⟩ : ∃ n, n = s0 + (w 0 + w 1 + w 2) := ⟨_, rfl⟩
  rw [← hn] at h1
  have hn1 : 1 ≤ n := by omega
  have h2 : rat F w 0 ≤ exp (-m) := by
    refine le_of_pow_le_pow_left₀ (n := n) (by omega) (exp_pos _).le
      ((rat_pow_le hn1 wp 0).trans (h1.trans ?_))
    rw [← exp_nat_mul, show (n : ℝ) * -m = -(m * n) by ring]
    linarith [exp_pos (-(m * n))]
  rw [rat, div_le_iff₀ (lead_pos wp)] at h2
  exact h2

lemma Concl.mono (hL : 1 ≤ L) {s0 s1 : ℕ} {m m' : ℝ} (h : Concl F L s0 m) (hs : s0 ≤ s1)
    (hm : m' ≤ m) : Concl F L s1 m' := by
  refine ⟨fun w w1 => (h.1 w w1).trans (mul_le_mul_of_nonneg_right (exp_le_exp.mpr (by linarith))
    (F.nonneg w (fun j => by have := w1 j; omega) 0)), fun w n w1 hn w2 =>
    (h.2 w n w1 (hs.trans hn) w2).trans ?_⟩
  refine div_le_div_of_nonneg_right (exp_le_exp.mpr ?_) (by norm_num)
  linarith [mul_le_mul_of_nonneg_right hm (Nat.cast_nonneg (α := ℝ) n)]

/-- From the closing size `s0` to the conclusion. -/
theorem concl_of_start {ζ b C m : ℝ} (D : Data ζ b C) (hc : 30 ≤ exp (3 * C)) (hm : 0 ≤ m)
    (hL : 1 ≤ L) {s0 : ℕ} (hs0 : L ≤ s0) (h0 : ζ ≤ m * s0 + 3 * C) {r : ℝ} (hr : 0 ≤ r)
    (hr1 : r ≤ exp (-(m * s0 + 3 * C * (1 + 1 / s0)))) (h : Inv F L s0 r) : Concl F L s0 m := by
  have hC := D.hC
  have h1 : exp (-(m * s0 + 3 * C * (1 + 1 / (s0 : ℝ)))) ≤ 1 := by
    refine exp_le_one_iff.mpr ?_
    have : 0 ≤ m * (s0 : ℝ) + 3 * C * (1 + 1 / (s0 : ℝ)) := by positivity
    linarith
  have hC0 : 0 < 3 * C := by
    by_contra g
    have := exp_le_one_iff.mpr (not_lt.mp g)
    linarith
  exact concl_of_inv hL hs0 hm hC0 hc (closed D hm hL hs0 h0 (h.mono hr hr1 h1))

end

end QV.Growth
