import Mathlib
import LatticeGap.YMThreshold

/-!
# From cubes to all transverse shapes

`YMThreshold.lean` treats cubic transverse boxes.  Here, still for an abstract
`BoxFamily`, one transverse side at a time is moved to any value between `n` and `4n`
(`free`), and the same test is shown to control all transverse sides `w` with
`2^(k+1) L ≤ w j ≤ 2^(k+3) L` (`shapes`), hence all `w` with `w j ≥ 2L` whose sides differ by a
factor of at most two (`gap_shapes`).
-/

namespace QV.Threshold.BoxFamily

variable {F : BoxFamily} {n v L M : ℕ} {w : Fin 3 → ℕ}

/-- Enlarging one side from `2n` to `4n`, on a slightly larger range than `enlarge`. -/
lemma enlarge' (hn : 1 ≤ n) (hw : ∀ j, 1 ≤ w j) (μ : Fin 3) {b : ℝ}
    (h : F.t n (Function.update w μ (2 * n)) ≤ b) (hb : b ≤ 7 / 100) :
    F.t n (Function.update w μ (4 * n)) ≤ 2 * b + 5 * b ^ 2 := by
  have p2 := up_pos hw μ (show 1 ≤ 2 * n by omega)
  have p4 := up_pos hw μ (show 1 ≤ 4 * n by omega)
  have ht0 := t_nonneg (F := F) (a := n) p2
  have hb0 : 0 ≤ b := ht0.trans h
  have hle : (1 + F.t n (Function.update w μ (2 * n))) ^ 4 ≤ (1 + b) ^ 4 :=
    pow_le_pow_left₀ (by linarith) (by linarith) 4
  have q2 : b ^ 2 ≤ 7 / 100 * b := by nlinarith
  have q3 : b ^ 3 ≤ 7 / 100 * b ^ 2 := by nlinarith [sq_nonneg b]
  have q4 : b ^ 4 ≤ 49 / 10000 * b ^ 2 := by nlinarith [sq_nonneg b]
  have hK : (1 + b) ^ 4 - 1 ≤ 4 * b + 63 / 10 * b ^ 2 := by nlinarith [sq_nonneg b]
  refine arith_two (K := (1 + b) ^ 4) (t_nonneg p4) (t_anti hn (by omega) p4) (t_double hn p4)
    (by positivity) (by nlinarith) ((one_side (F := F) hn hw μ).trans ?_) (by nlinarith) ?_
  · exact mul_le_mul_of_nonneg_right hle (by linarith [t_nonneg (F := F) (a := 2 * n) p4])
  · have hB : (2 * b + 5 * b ^ 2) ^ 2 ≤ 6 * b ^ 2 := by
      have : 2 * b + 5 * b ^ 2 ≤ 47 / 20 * b := by nlinarith
      calc _ ≤ (47 / 20 * b) ^ 2 := pow_le_pow_left₀ (by positivity) this 2
        _ ≤ _ := by nlinarith [sq_nonneg b]
    calc ((1 + b) ^ 4 - 1) * (1 + (2 * b + 5 * b ^ 2) ^ 2)
        ≤ (4 * b + 63 / 10 * b ^ 2) * (1 + 6 * b ^ 2) := by
          refine mul_le_mul hK (by linarith) (by positivity) (by positivity)
      _ = 4 * b + 63 / 10 * b ^ 2 + 24 * b ^ 3 + 189 / 5 * b ^ 4 := by ring
      _ ≤ _ := by nlinarith [sq_nonneg b]

/-- The numerical inequality behind `free`. -/
lemma arith_free {a b : ℝ} (ha0 : 0 ≤ a) (hb0 : 0 ≤ b) (ha : a ≤ 3 / 200) (hb : b ≤ 7 / 100) :
    (1 + (2 * b + 5 * b ^ 2)) ^ 2 * (1 + b ^ 4) * (1 + a) ^ 2 ≤
      1 + (4 * b + 78 / 5 * b ^ 2 + 137 / 50 * a) := by
  have q2 : b ^ 2 ≤ 49 / 10000 := by nlinarith
  have q3 : b ^ 3 ≤ 7 / 100 * b ^ 2 := by nlinarith [sq_nonneg b]
  have q4 : b ^ 4 ≤ 49 / 10000 * b ^ 2 := by nlinarith [sq_nonneg b]
  have h1 : (1 + (2 * b + 5 * b ^ 2)) ^ 2 ≤ 1 + 4 * b + 1553 / 100 * b ^ 2 := by
    nlinarith [sq_nonneg b]
  have h2 : (1 + (2 * b + 5 * b ^ 2)) ^ 2 * (1 + b ^ 4) ≤ 1 + 4 * b + 78 / 5 * b ^ 2 := by
    calc _ ≤ (1 + 4 * b + 1553 / 100 * b ^ 2) * (1 + b ^ 4) :=
          mul_le_mul_of_nonneg_right h1 (by positivity)
      _ = 1 + 4 * b + 1553 / 100 * b ^ 2 + (1 + 4 * b + 1553 / 100 * b ^ 2) * b ^ 4 := by ring
      _ ≤ 1 + 4 * b + 1553 / 100 * b ^ 2 + 14 / 10 * (49 / 10000 * b ^ 2) := by
          have : 1 + 4 * b + 1553 / 100 * b ^ 2 ≤ 14 / 10 := by linarith
          linarith [mul_le_mul this q4 (by positivity) (by norm_num)]
      _ ≤ _ := by nlinarith [sq_nonneg b]
  have h3 : (1 + a) ^ 2 ≤ 1 + 403 / 200 * a := by nlinarith
  have h4 : 1 + 4 * b + 78 / 5 * b ^ 2 ≤ 13565 / 10000 := by linarith
  calc _ ≤ (1 + 4 * b + 78 / 5 * b ^ 2) * (1 + 403 / 200 * a) :=
        mul_le_mul h2 h3 (by positivity) (by positivity)
    _ = 1 + 4 * b + 78 / 5 * b ^ 2 + (1 + 4 * b + 78 / 5 * b ^ 2) * (403 / 200 * a) := by ring
    _ ≤ 1 + 4 * b + 78 / 5 * b ^ 2 + 13565 / 10000 * (403 / 200 * a) := by
        linarith [mul_le_mul_of_nonneg_right h4 (by positivity : 0 ≤ 403 / 200 * a)]
    _ ≤ _ := by linarith

/-- **One free side.**  If `t(n; ·) ≤ a` with side `n` and `≤ b` with side `2n` in direction
`μ`, then `t(n; ·) ≤ 2b + 12b² + 3a/2` with any side `v` between `n` and `4n`. -/
theorem free (hn : 1 ≤ n) (hw : ∀ j, 1 ≤ w j) (μ : Fin 3) (h1 : n ≤ v) (h2 : v ≤ 4 * n) {a b : ℝ}
    (ha : F.t n (Function.update w μ n) ≤ a) (hb : F.t n (Function.update w μ (2 * n)) ≤ b)
    (ha' : a ≤ 3 / 200) (hb' : b ≤ 7 / 100) :
    F.t n (Function.update w μ v) ≤ 2 * b + 12 * b ^ 2 + 3 / 2 * a := by
  have p1 := up_pos hw μ hn
  have p2 := up_pos hw μ (show 1 ≤ 2 * n by omega)
  have p4 := up_pos hw μ (show 1 ≤ 4 * n by omega)
  have pv := up_pos hw μ (show 1 ≤ v by omega)
  have ha0 : 0 ≤ a := (t_nonneg p1).trans ha
  have hb0 : 0 ≤ b := (t_nonneg p2).trans hb
  have X1 := lead_pos (F := F) p1
  have X2 := lead_pos (F := F) p2
  -- `c = X₁² / X₂`, the ratio of leading weights with the free side as time
  obtain ⟨c, hc⟩ : ∃ c, c = F.x (Function.update w μ n) 0 ^ 2 / F.x (Function.update w μ (2 * n)) 0 :=
    ⟨_, rfl⟩
  have hc0 : 0 < c := by rw [hc]; positivity
  have hcX : ∀ m : ℕ, (F.x (Function.update w μ n) 0 ^ m) ^ 2 =
      c ^ m * F.x (Function.update w μ (2 * n)) 0 ^ m := by
    intro m
    rw [← mul_pow, hc, div_mul_cancel₀ _ X2.ne', ← pow_mul, ← pow_mul, mul_comm]
  -- the exchange identity at side `u` of the free direction
  have ex : ∀ u, 1 ≤ u → (1 + F.t n (Function.update w μ u)) ^ 2 *
        (1 + F.t u (Function.update w μ (2 * n))) =
      c ^ u * (1 + F.t u (Function.update w μ n)) ^ 2 *
        (1 + F.t (2 * n) (Function.update w μ u)) := by
    intro u hu
    have pu := up_pos hw μ hu
    have e1 := dual (F := F) w μ u n
    have e2 := dual (F := F) w μ u (2 * n)
    rw [Z_eq hn pu, Z_eq hu p1] at e1
    rw [Z_eq (by omega) pu, Z_eq hu p2, pow_mul'] at e2
    have hY := pow_pos (lead_pos (F := F) pu) n
    have hX2 := pow_pos X2 u
    set Y := F.x (Function.update w μ u) 0 ^ n
    set P := F.x (Function.update w μ n) 0 ^ u with hP
    set Q := F.x (Function.update w μ (2 * n)) 0 ^ u with hQ
    have e3 : P ^ 2 = c ^ u * Q := hcX u
    refine mul_left_cancel₀ (mul_pos (pow_pos hY 2) hX2).ne' ?_
    calc _ = (Y * (1 + F.t n (Function.update w μ u))) ^ 2 *
          (Q * (1 + F.t u (Function.update w μ (2 * n)))) := by ring
      _ = P ^ 2 * (1 + F.t u (Function.update w μ n)) ^ 2 *
          (Y ^ 2 * (1 + F.t (2 * n) (Function.update w μ u))) := by rw [e1, ← e2]; ring
      _ = _ := by rw [e3]; ring
  -- `c ^ (4n)` is bounded, hence so is `c ^ v`
  have hB := enlarge' (F := F) hn hw μ hb hb'
  have h4 : F.t (4 * n) (Function.update w μ (2 * n)) ≤ b ^ 4 := by
    have d1 := t_double (F := F) hn p2
    have d2 := t_double (F := F) (show 1 ≤ 2 * n by omega) p2
    rw [show 2 * (2 * n) = 4 * n by ring] at d2
    calc _ ≤ _ := d2
      _ ≤ (b ^ 2) ^ 2 := pow_le_pow_left₀ (t_nonneg p2)
          (d1.trans (pow_le_pow_left₀ (t_nonneg p2) hb 2)) 2
      _ = _ := by ring
  have hc4 : c ^ (4 * n) ≤ (1 + (2 * b + 5 * b ^ 2)) ^ 2 * (1 + b ^ 4) := by
    have e := ex (4 * n) (by omega)
    have g1 : 1 ≤ (1 + F.t (4 * n) (Function.update w μ n)) ^ 2 *
        (1 + F.t (2 * n) (Function.update w μ (4 * n))) :=
      one_le_mul_of_one_le_of_one_le
        (one_le_pow₀ (by linarith [t_nonneg (F := F) (a := 4 * n) p1]))
        (by linarith [t_nonneg (F := F) (a := 2 * n) p4])
    have hc4' : 0 ≤ c ^ (4 * n) := by positivity
    calc c ^ (4 * n) ≤ c ^ (4 * n) * ((1 + F.t (4 * n) (Function.update w μ n)) ^ 2 *
          (1 + F.t (2 * n) (Function.update w μ (4 * n)))) := le_mul_of_one_le_right hc4' g1
      _ = (1 + F.t n (Function.update w μ (4 * n))) ^ 2 *
          (1 + F.t (4 * n) (Function.update w μ (2 * n))) := by rw [e]; ring
      _ ≤ _ := by
          refine mul_le_mul (pow_le_pow_left₀ ?_ (by linarith) 2) (by linarith) ?_ (by positivity)
          · linarith [t_nonneg (F := F) (a := n) p4]
          · linarith [t_nonneg (F := F) (a := 4 * n) p2]
  have hK1 : 1 ≤ (1 + (2 * b + 5 * b ^ 2)) ^ 2 * (1 + b ^ 4) :=
    one_le_mul_of_one_le_of_one_le (one_le_pow₀ (by linarith [sq_nonneg b]))
      (by linarith [pow_nonneg hb0 4])
  have hcv : c ^ v ≤ (1 + (2 * b + 5 * b ^ 2)) ^ 2 * (1 + b ^ 4) := by
    rcases le_total c 1 with h | h
    · exact (pow_le_one₀ hc0.le h).trans hK1
    · exact (pow_le_pow_right₀ h h2).trans hc4
  have hK := arith_free ha0 hb0 ha' hb'
  set K := (1 + (2 * b + 5 * b ^ 2)) ^ 2 * (1 + b ^ 4) * (1 + a) ^ 2 with hKdef
  have q2 : b ^ 2 ≤ 49 / 10000 := by nlinarith
  have hKs : K - 1 ≤ 2 / 5 := by linarith
  have key : (1 + F.t n (Function.update w μ v)) ^ 2 ≤
      K * (1 + F.t (2 * n) (Function.update w μ v)) := by
    have e := ex v (by omega)
    have hp : F.t v (Function.update w μ n) ≤ a := (t_anti hn h1 p1).trans ha
    have hp0 := t_nonneg (F := F) (a := v) p1
    have h0 := t_nonneg (F := F) (a := 2 * n) pv
    calc _ ≤ (1 + F.t n (Function.update w μ v)) ^ 2 *
          (1 + F.t v (Function.update w μ (2 * n))) :=
          le_mul_of_one_le_right (sq_nonneg _) (by linarith [t_nonneg (F := F) (a := v) p2])
      _ = _ := e
      _ ≤ _ := by
          refine mul_le_mul_of_nonneg_right ?_ (by linarith)
          exact mul_le_mul hcv (pow_le_pow_left₀ (by linarith) (by linarith) 2) (by positivity)
            (by positivity)
  refine arith_two (K := K) (t_nonneg pv) (t_anti hn (by omega) pv) (t_double hn pv)
    (by positivity) (by linarith) key (by nlinarith) ?_
  -- `(K - 1)(1 + V²) ≤ 2V` for `V = 2b + 12b² + 3a/2`
  have hV0 : 0 ≤ 2 * b + 12 * b ^ 2 + 3 / 2 * a := by positivity
  have hV : 2 * b + 12 * b ^ 2 + 3 / 2 * a ≤ 71 / 25 * b + 3 / 2 * a := by nlinarith
  have hV2 : (2 * b + 12 * b ^ 2 + 3 / 2 * a) ^ 2 ≤ 81 / 10 * b ^ 2 + 13 / 20 * a := by
    calc _ ≤ (71 / 25 * b + 3 / 2 * a) ^ 2 := pow_le_pow_left₀ hV0 hV 2
      _ = 5041 / 625 * b ^ 2 + 213 / 25 * (a * b) + 9 / 4 * (a * a) := by ring
      _ ≤ 5041 / 625 * b ^ 2 + 213 / 25 * (a * (7 / 100)) + 9 / 4 * (a * (3 / 200)) := by
          linarith [mul_le_mul_of_nonneg_left hb' ha0, mul_le_mul_of_nonneg_left ha' ha0]
      _ ≤ _ := by linarith [sq_nonneg b]
  have h5 : (K - 1) * (2 * b + 12 * b ^ 2 + 3 / 2 * a) ^ 2 ≤
      2 / 5 * (81 / 10 * b ^ 2 + 13 / 20 * a) :=
    mul_le_mul hKs hV2 (sq_nonneg _) (by norm_num)
  linarith [sq_nonneg b]

/-- One step of the bookkeeping in `shapes`, in units `σ ≤ 1/8100`. -/
lemma arith_chain {σ a b ca cb C : ℝ} (hσ0 : 0 ≤ σ) (hσ : σ ≤ 1 / 8100) (hb0 : 0 ≤ b)
    (ha : a ≤ ca * σ) (hb : b ≤ cb * σ) (hC : 2 * cb + 12 * cb ^ 2 / 8100 + 3 / 2 * ca ≤ C) :
    2 * b + 12 * b ^ 2 + 3 / 2 * a ≤ C * σ := by
  have h1 : b ^ 2 ≤ (cb * σ) ^ 2 := pow_le_pow_left₀ hb0 hb 2
  have h2 : (cb * σ) ^ 2 ≤ cb ^ 2 / 8100 * σ := by
    have := mul_le_mul_of_nonneg_left hσ (mul_nonneg (sq_nonneg cb) hσ0)
    calc _ = cb ^ 2 * σ * σ := by ring
      _ ≤ _ := this
      _ = _ := by ring
  have h3 := mul_le_mul_of_nonneg_right hC hσ0
  calc _ ≤ 2 * (cb * σ) + 12 * (cb ^ 2 / 8100 * σ) + 3 / 2 * (ca * σ) := by linarith
    _ = (2 * cb + 12 * cb ^ 2 / 8100 + 3 / 2 * ca) * σ := by ring
    _ ≤ _ := h3

lemma upd0 (a b c d : ℕ) : Function.update ![a, b, c] 0 d = ![d, b, c] := by
  funext j; fin_cases j <;> simp [Function.update]
lemma upd1 (a b c d : ℕ) : Function.update ![a, b, c] 1 d = ![a, d, c] := by
  funext j; fin_cases j <;> simp [Function.update]
lemma upd2 (a b c d : ℕ) : Function.update ![a, b, c] 2 d = ![a, b, d] := by
  funext j; fin_cases j <;> simp [Function.update]

lemma vec_pos {a b c : ℕ} (ha : 1 ≤ a) (hb : 1 ≤ b) (hc : 1 ≤ c) :
    ∀ j, 1 ≤ (![a, b, c] : Fin 3 → ℕ) j := by
  intro j; fin_cases j <;> simpa

/-- One scale: from the cube `(2M)³` at time `M` to all shapes in `[2M, 8M]³` at time `2M`. -/
theorem shapes_step (hM : 1 ≤ M) (h : F.t M ![2 * M, 2 * M, 2 * M] ≤ 1 / 90) {v₀ v₁ v₂ : ℕ}
    (h0 : 2 * M ≤ v₀ ∧ v₀ ≤ 8 * M) (h1 : 2 * M ≤ v₁ ∧ v₁ ≤ 8 * M)
    (h2 : 2 * M ≤ v₂ ∧ v₂ ≤ 8 * M) :
    F.t (2 * M) ![v₀, v₁, v₂] ≤ (90 * F.t M ![2 * M, 2 * M, 2 * M]) ^ 2 := by
  have m2 : 1 ≤ 2 * M := by omega
  have m4 : 1 ≤ 4 * M := by omega
  have p1 : 1 ≤ v₀ := by omega
  have p2 : 1 ≤ v₁ := by omega
  have hs0 : 0 ≤ F.t M ![2 * M, 2 * M, 2 * M] := t_nonneg (vec_pos m2 m2 m2)
  set s := F.t M ![2 * M, 2 * M, 2 * M] with hs
  -- the eight corners at time `M`
  have E0 : ∀ {b c : ℕ} {u : ℝ}, 1 ≤ b → 1 ≤ c → F.t M ![2 * M, b, c] ≤ u → u ≤ 3 / 50 →
      F.t M ![4 * M, b, c] ≤ 2 * u + 4 * u ^ 2 := fun hb hc h' hu => by
    simpa only [upd0] using enlarge (F := F) hM (vec_pos m2 hb hc) 0 rfl h' hu
  have E1 : ∀ {a c : ℕ} {u : ℝ}, 1 ≤ a → 1 ≤ c → F.t M ![a, 2 * M, c] ≤ u → u ≤ 3 / 50 →
      F.t M ![a, 4 * M, c] ≤ 2 * u + 4 * u ^ 2 := fun ha hc h' hu => by
    simpa only [upd1] using enlarge (F := F) hM (vec_pos ha m2 hc) 1 rfl h' hu
  have E2 : ∀ {a b : ℕ} {u : ℝ}, 1 ≤ a → 1 ≤ b → F.t M ![a, b, 2 * M] ≤ u → u ≤ 3 / 50 →
      F.t M ![a, b, 4 * M] ≤ 2 * u + 4 * u ^ 2 := fun ha hb h' hu => by
    simpa only [upd2] using enlarge (F := F) hM (vec_pos ha hb m2) 2 rfl h' hu
  have k1 : 2 * s + 4 * s ^ 2 ≤ 4089 / 2000 * s := by nlinarith
  have k2 : 2 * (4089 / 2000 * s) + 4 * (4089 / 2000 * s) ^ 2 ≤ 171 / 40 * s := by nlinarith
  have k3 : 2 * (171 / 40 * s) + 4 * (171 / 40 * s) ^ 2 ≤ 47 / 5 * s := by nlinarith
  have l1 : s ≤ 3 / 50 := by linarith
  have l2 : 4089 / 2000 * s ≤ 3 / 50 := by linarith
  have l3 : 171 / 40 * s ≤ 3 / 50 := by linarith
  have c422 := (E0 m2 m2 hs.ge l1).trans k1
  have c242 := (E1 m2 m2 hs.ge l1).trans k1
  have c224 := (E2 m2 m2 hs.ge l1).trans k1
  have c442 := (E1 m4 m2 c422 l2).trans k2
  have c424 := (E2 m4 m2 c422 l2).trans k2
  have c244 := (E2 m2 m4 c242 l2).trans k2
  have c444 := (E2 m4 m4 c442 l3).trans k3
  -- the corners at time `2M`, in units of `σ = s²`
  have hσ0 : 0 ≤ s ^ 2 := sq_nonneg s
  have hσ : s ^ 2 ≤ 1 / 8100 := by nlinarith
  have sqb : ∀ {a b c : ℕ} {C C' : ℝ}, 1 ≤ a → 1 ≤ b → 1 ≤ c → F.t M ![a, b, c] ≤ C * s →
      C ^ 2 ≤ C' → F.t (2 * M) ![a, b, c] ≤ C' * s ^ 2 := by
    intro a b c C C' ha hb hc h' hC
    have hp := vec_pos ha hb hc
    calc _ ≤ F.t M ![a, b, c] ^ 2 := t_double hM hp
      _ ≤ (C * s) ^ 2 := pow_le_pow_left₀ (t_nonneg hp) h' 2
      _ = C ^ 2 * s ^ 2 := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right hC hσ0
  have d222 := sqb m2 m2 m2 (C := 1) (C' := 1) (by rw [one_mul]) (by norm_num)
  have d422 := sqb m4 m2 m2 (C' := 21 / 5) c422 (by norm_num)
  have d242 := sqb m2 m4 m2 (C' := 21 / 5) c242 (by norm_num)
  have d224 := sqb m2 m2 m4 (C' := 21 / 5) c224 (by norm_num)
  have d442 := sqb m4 m4 m2 (C' := 183 / 10) c442 (by norm_num)
  have d424 := sqb m4 m2 m4 (C' := 183 / 10) c424 (by norm_num)
  have d244 := sqb m2 m4 m4 (C' := 183 / 10) c244 (by norm_num)
  have d444 := sqb m4 m4 m4 (C' := 442 / 5) c444 (by norm_num)
  -- free the three sides one after the other
  have e4 : 2 * (2 * M) = 4 * M := by ring
  have G0 : ∀ {b c : ℕ} {ca cb : ℝ} (C : ℝ), 1 ≤ b → 1 ≤ c →
      F.t (2 * M) ![2 * M, b, c] ≤ ca * s ^ 2 → F.t (2 * M) ![4 * M, b, c] ≤ cb * s ^ 2 →
      ca * s ^ 2 ≤ 3 / 200 → cb * s ^ 2 ≤ 7 / 100 →
      2 * cb + 12 * cb ^ 2 / 8100 + 3 / 2 * ca ≤ C → F.t (2 * M) ![v₀, b, c] ≤ C * s ^ 2 := by
    intro b c ca cb C hb hc g1 g2 g3 g4 hC
    have := free (F := F) (n := 2 * M) (v := v₀) m2 (vec_pos m2 hb hc) 0 h0.1 (by omega)
      (by rw [upd0]; exact g1) (by rw [upd0, e4]; exact g2) g3 g4
    rw [upd0] at this
    exact this.trans (arith_chain hσ0 hσ ((t_nonneg (vec_pos m4 hb hc)).trans g2) le_rfl le_rfl hC)
  have G1 : ∀ {c : ℕ} {ca cb : ℝ} (C : ℝ), 1 ≤ c →
      F.t (2 * M) ![v₀, 2 * M, c] ≤ ca * s ^ 2 → F.t (2 * M) ![v₀, 4 * M, c] ≤ cb * s ^ 2 →
      ca * s ^ 2 ≤ 3 / 200 → cb * s ^ 2 ≤ 7 / 100 →
      2 * cb + 12 * cb ^ 2 / 8100 + 3 / 2 * ca ≤ C → F.t (2 * M) ![v₀, v₁, c] ≤ C * s ^ 2 := by
    intro c ca cb C hc g1 g2 g3 g4 hC
    have := free (F := F) (n := 2 * M) (v := v₁) m2 (vec_pos p1 m2 hc) 1 h1.1 (by omega)
      (by rw [upd1]; exact g1) (by rw [upd1, e4]; exact g2) g3 g4
    rw [upd1] at this
    exact this.trans (arith_chain hσ0 hσ ((t_nonneg (vec_pos p1 m4 hc)).trans g2) le_rfl le_rfl hC)
  have G2 : ∀ {ca cb : ℝ} (C : ℝ),
      F.t (2 * M) ![v₀, v₁, 2 * M] ≤ ca * s ^ 2 → F.t (2 * M) ![v₀, v₁, 4 * M] ≤ cb * s ^ 2 →
      ca * s ^ 2 ≤ 3 / 200 → cb * s ^ 2 ≤ 7 / 100 →
      2 * cb + 12 * cb ^ 2 / 8100 + 3 / 2 * ca ≤ C → F.t (2 * M) ![v₀, v₁, v₂] ≤ C * s ^ 2 := by
    intro ca cb C g1 g2 g3 g4 hC
    have := free (F := F) (n := 2 * M) (v := v₂) m2 (vec_pos p1 p2 m2) 2 h2.1 (by omega)
      (by rw [upd2]; exact g1) (by rw [upd2, e4]; exact g2) g3 g4
    rw [upd2] at this
    exact this.trans (arith_chain hσ0 hσ ((t_nonneg (vec_pos p1 p2 m4)).trans g2) le_rfl le_rfl hC)
  have f22 := G0 (993 / 100) m2 m2 d222 d422 (by linarith) (by linarith) (by norm_num)
  have f42 := G0 (217 / 5) m4 m2 d242 d442 (by linarith) (by linarith) (by norm_num)
  have f24 := G0 (217 / 5) m2 m4 d224 d424 (by linarith) (by linarith) (by norm_num)
  have f44 := G0 (2159 / 10) m4 m4 d244 d444 (by linarith) (by linarith) (by norm_num)
  have g2' := G1 (209 / 2) m2 f22 f42 (by linarith) (by linarith) (by norm_num)
  have g4' := G1 566 m4 f24 f44 (by linarith) (by linarith) (by norm_num)
  have fin := G2 8100 g2' g4' (by linarith) (by linarith) (by norm_num)
  calc _ ≤ _ := fin
    _ = _ := by ring

/-- **All shapes.**  If `s = t(L;(2L)³) ≤ 1/90` then `t(2^(k+1) L; w) ≤ (90 s)^(2^(k+1))` for all
`k` and all transverse sides `w` with `2^(k+1) L ≤ w j ≤ 2^(k+3) L`. -/
theorem shapes (hL : 1 ≤ L) (h : F.t L (fun _ => 2 * L) ≤ 1 / 90) (k : ℕ)
    (hw : ∀ j, 2 ^ (k + 1) * L ≤ w j ∧ w j ≤ 2 ^ (k + 3) * L) :
    F.t (2 ^ (k + 1) * L) w ≤ (90 * F.t L (fun _ => 2 * L)) ^ 2 ^ (k + 1) := by
  have hs0 : 0 ≤ F.t L (fun _ => 2 * L) := t_nonneg fun _ => show 1 ≤ 2 * L by omega
  have ht := threshold hL h k
  set s := F.t L (fun _ => 2 * L) with hs
  have hM : 1 ≤ 2 ^ k * L := Nat.mul_pos (by positivity) hL
  have e1 : 2 ^ (k + 1) * L = 2 * (2 ^ k * L) := by ring
  have e3 : 2 ^ (k + 3) * L = 8 * (2 ^ k * L) := by ring
  have ec : (fun _ : Fin 3 => 2 ^ (k + 1) * L) =
      ![2 * (2 ^ k * L), 2 * (2 ^ k * L), 2 * (2 ^ k * L)] := by
    rw [e1]; funext j; fin_cases j <;> rfl
  have ew : w = ![w 0, w 1, w 2] := by funext j; fin_cases j <;> rfl
  rw [ec] at ht
  rw [e1, e3] at hw
  have h1 : (90 * s) ^ 2 ^ k ≤ 1 := pow_le_one₀ (by positivity) (by linarith)
  have h2 : F.t (2 ^ (k + 1) * L) w ≤ (90 * F.t (2 ^ k * L)
      ![2 * (2 ^ k * L), 2 * (2 ^ k * L), 2 * (2 ^ k * L)]) ^ 2 := by
    rw [ew, e1]
    exact shapes_step (F := F) hM (ht.trans (by linarith)) (hw 0) (hw 1) (hw 2)
  refine h2.trans ?_
  have m2 : 1 ≤ 2 * (2 ^ k * L) := by omega
  have h3 : 0 ≤ F.t (2 ^ k * L) ![2 * (2 ^ k * L), 2 * (2 ^ k * L), 2 * (2 ^ k * L)] :=
    t_nonneg (vec_pos m2 m2 m2)
  calc _ ≤ ((90 * s) ^ 2 ^ k) ^ 2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
    _ = _ := by rw [← pow_mul, ← pow_succ]

/-- The second weight for every shape in the window. -/
theorem gap_window (hL : 1 ≤ L) (h : F.t L (fun _ => 2 * L) ≤ 1 / 90) (k : ℕ)
    (hw : ∀ j, 2 ^ (k + 1) * L ≤ w j ∧ w j ≤ 2 ^ (k + 3) * L) :
    F.x w 1 ≤ (90 * F.t L (fun _ => 2 * L)) ^ (1 / (L : ℝ)) * F.x w 0 := by
  have hs0 : 0 ≤ 90 * F.t L (fun _ => 2 * L) :=
    mul_nonneg (by norm_num) (t_nonneg fun _ => show 1 ≤ 2 * L by omega)
  have h1 := shapes hL h k hw
  set s := 90 * F.t L (fun _ => 2 * L)
  have hN : 1 ≤ 2 ^ (k + 1) * L := Nat.mul_pos (by positivity) hL
  have hw1 : ∀ j, 1 ≤ w j := fun j => hN.trans (hw j).1
  have hx := lead_pos (F := F) hw1
  have h2 : F.x w 1 ^ (2 ^ (k + 1) * L) ≤
      F.t (2 ^ (k + 1) * L) w * F.x w 0 ^ (2 ^ (k + 1) * L) := by
    unfold t
    rw [div_mul_cancel₀ _ (pow_pos hx _).ne']
    exact (tail_summable hN hw1).le_tsum 0 fun j _ => pow_nonneg (F.nonneg w hw1 _) _
  have h3 : (s ^ (1 / (L : ℝ))) ^ (2 ^ (k + 1) * L) = s ^ 2 ^ (k + 1) := by
    rw [pow_mul', one_div, Real.rpow_inv_natCast_pow hs0 (by omega)]
  refine le_of_pow_le_pow_left₀ (n := 2 ^ (k + 1) * L) (by omega)
    (mul_nonneg (Real.rpow_nonneg hs0 _) hx.le) ?_
  rw [mul_pow, h3]
  exact h2.trans (mul_le_mul_of_nonneg_right h1 (pow_nonneg hx.le _))

/-- Sides at least `2L` and within a factor two of each other lie in one of the windows. -/
lemma exists_window (hL : 1 ≤ L) (h1 : ∀ j, 2 * L ≤ w j) (h2 : ∀ i j, w i ≤ 2 * w j) :
    ∃ k, ∀ j, 2 ^ (k + 1) * L ≤ w j ∧ w j ≤ 2 ^ (k + 3) * L := by
  obtain ⟨i, hi⟩ := Finite.exists_min w
  have hq : 1 ≤ w i / (2 * L) := (Nat.one_le_div_iff (by omega)).mpr (h1 i)
  refine ⟨Nat.log 2 (w i / (2 * L)), fun j => ⟨?_, ?_⟩⟩
  · have a1 := Nat.pow_log_le_self 2 (show w i / (2 * L) ≠ 0 by omega)
    calc _ = 2 ^ Nat.log 2 (w i / (2 * L)) * (2 * L) := by ring
      _ ≤ w i / (2 * L) * (2 * L) := Nat.mul_le_mul_right _ a1
      _ ≤ w i := Nat.div_mul_le_self _ _
      _ ≤ _ := hi j
  · have a2 := Nat.lt_pow_succ_log_self (b := 2) (by norm_num) (w i / (2 * L))
    have a3 := (Nat.div_lt_iff_lt_mul (show 0 < 2 * L by omega)).mp a2
    calc w j ≤ 2 * w i := h2 j i
      _ ≤ 2 * (2 ^ (Nat.log 2 (w i / (2 * L)) + 1) * (2 * L)) := Nat.mul_le_mul_left 2 a3.le
      _ = _ := by ring

/-- **Gap for all shapes from `P(L) ≤ 1/46`.** -/
theorem gap_shapes (hL : 1 ≤ L) (h : F.P L ≤ 1 / 46) (h1 : ∀ j, 2 * L ≤ w j)
    (h2 : ∀ i j, w i ≤ 2 * w j) :
    F.x w 1 ≤ Real.exp (-(109 / 10000) / L) * F.x w 0 := by
  obtain ⟨k, hk⟩ := exists_window hL h1 h2
  have ht := t_of_P hL h
  have hs0 : 0 ≤ F.t L (fun _ => 2 * L) := t_nonneg fun _ => show 1 ≤ 2 * L by omega
  have hw1 : ∀ j, 1 ≤ w j := fun j => (show 1 ≤ 2 * L by omega).trans (h1 j)
  refine (gap_window hL (ht.trans (by norm_num)) k hk).trans
    (mul_le_mul_of_nonneg_right ?_ (lead_pos hw1).le)
  have h3 : 90 * F.t L (fun _ => 2 * L) ≤ Real.exp (-(109 / 10000)) := by
    have := Real.add_one_le_exp (-(109 / 10000) : ℝ)
    norm_num at this ht ⊢; linarith
  calc _ ≤ Real.exp (-(109 / 10000)) ^ (1 / (L : ℝ)) :=
        Real.rpow_le_rpow (by positivity) h3 (by positivity)
    _ = _ := by rw [← Real.exp_mul]; congr 1; ring

end QV.Threshold.BoxFamily
