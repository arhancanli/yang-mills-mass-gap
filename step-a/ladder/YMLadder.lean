import Mathlib
import YMFinal
import Ladder
import LadderBox

/-!
# A lattice gap with a rate from one transport statement

Setting of `final/YMFinal.lean`: `G` is a compact second countable topological group with its Haar
probability measure `dU`, `ρ : G → U(N)` is a continuous unitary representation, and
`Z ρ dU b n` is the Wilson partition function of the periodic box with sides `n`, that is, the
integral over all link variables of `exp (-b ∑_p (1 - Re tr ρ(U_p) / N))`.  For `SU(2)` this `b` is
`4/g²`.

**The one open statement**, for a rate `κ > 0` and a starting size `T0`:

  `RangeTransport (boxNumber ρ dU) κ (1 / (8832 T0⁴)) T0`,

that is: for `T = 2^j T0` and `b ≥ 1 / (8832 T0⁴)`, if `P(T; b') ≤ 1/46` for all `b'` in `[0, b]`,
then `P(2T; b') ≤ 1/46` for all `b'` in `(b, b + κ log 2]`.

`gap_of_transport` turns it into a transfer matrix gap at every `b ≥ 0`, of size at least
`(0.00545 / T0) exp (-b/κ)`.  It has no other hypothesis: the base case and the doubling at fixed
coupling are proved.  The transport statement itself is not proved for any `κ > 0`.
-/

namespace QV.LatticeGauge

open MeasureTheory Set QV.Ladder

noncomputable section

/-! ## 1. The box number -/

/-- **The box number** `P(T;b) = 2 log Z(T, 2T, 2T, 2T) - log Z(2T, 2T, 2T, 2T)`. -/
def boxNumber {G : Type*} [Group G] [MeasurableSpace G] {N : ℕ}
    (ρ : G →* Matrix.unitaryGroup (Fin N) ℂ) (dU : Measure G) (T : ℕ) (b : ℝ) : ℝ :=
  2 * Real.log (Z ρ dU b ![T, 2 * T, 2 * T, 2 * T])
    - Real.log (Z ρ dU b ![2 * T, 2 * T, 2 * T, 2 * T])

variable {G : Type*} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [MeasurableSpace G] [BorelSpace G]
  {N : ℕ} {ρ : G →* Matrix.unitaryGroup (Fin N) ℂ}
  {dU : Measure G} [IsProbabilityMeasure dU]

omit [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G]
  [SecondCountableTopology G] [BorelSpace G] [IsProbabilityMeasure dU] in
/-- The same number from `wilsonZ` of `transfer/Wilson.lean`. -/
theorem boxNumber_eq_wilsonZ (T : ℕ) (b : ℝ) : boxNumber ρ dU T b =
    2 * Real.log (YangMills.Transfer.wilsonZ ρ dU b ![T, 2 * T, 2 * T, 2 * T])
      - Real.log (YangMills.Transfer.wilsonZ ρ dU b ![2 * T, 2 * T, 2 * T, 2 * T]) := by
  unfold boxNumber
  rw [Z_eq, Z_eq]

/-! ## 2. The base case, proved -/

/-- `P(T;b) ≤ 192 b T⁴`. -/
theorem boxNumber_le (hρ : Continuous ρ) {b : ℝ} (hb : 0 ≤ b) (T : ℕ) :
    boxNumber ρ dU T b ≤ 192 * b * (T : ℝ) ^ 4 := by
  have h1 := (log_Z_bounds (dU := dU) hρ hb ![T, 2 * T, 2 * T, 2 * T]).2
  have h2 := (log_Z_bounds (dU := dU) hρ hb ![2 * T, 2 * T, 2 * T, 2 * T]).1
  have h3 : ∏ μ, ((![2 * T, 2 * T, 2 * T, 2 * T] : Fin 4 → ℕ) μ : ℝ) = 16 * (T : ℝ) ^ 4 := by
    simp [Fin.prod_univ_four]; ring
  rw [h3] at h2
  unfold boxNumber
  linarith

/-- **Base case.**  `P(T;b) ≤ 1/46` for `0 ≤ b ≤ 1 / (8832 T⁴)`, for every group. -/
theorem boxNumber_small (hρ : Continuous ρ) {T : ℕ} (hT : 1 ≤ T) :
    ∀ b ∈ Icc (0 : ℝ) (1 / (8832 * (T : ℝ) ^ 4)), boxNumber ρ dU T b ≤ 1 / 46 := by
  intro b hb
  have hT' : (0 : ℝ) < T := by exact_mod_cast hT
  have h1 := (le_div_iff₀ (by positivity)).mp hb.2
  have h2 := boxNumber_le (dU := dU) hρ hb.1 T
  linarith

variable [dU.IsMulLeftInvariant]

/-- **Doubling at a fixed coupling, proved.**  `P(T;b) ≤ 1/46` implies `P(2T;b) ≤ 1/46`. -/
theorem boxNumber_double (hρ : Continuous ρ) : FreeDoubling (boxNumber ρ dU) := by
  intro T b hT hb h
  have e : ∀ L, boxNumber ρ dU L b = (boxT hρ hb (dU := dU) 1 le_rfl).P L := fun L => by
    simp only [boxNumber, Threshold.BoxFamily.P, boxT, mul_one]
  rw [e] at h ⊢
  exact pass_double hT h

/-- Transport with `κ = 0` holds.  The open part is a positive rise of the coupling. -/
theorem transport_zero (hρ : Continuous ρ) {T0 : ℕ} (hT0 : 1 ≤ T0) :
    Transport (boxNumber ρ dU) 0 0 T0 := by
  intro j b hb h
  rw [show 2 ^ (j + 1) * T0 = 2 * (2 ^ j * T0) by ring, zero_mul, add_zero]
  exact boxNumber_double hρ _ b (Nat.mul_pos (by positivity) hT0) hb h

/-! ## 3. The theorems -/

/-- The gap from a passing box of size at most `C exp (b/κ)`, on every box with transverse sides
at least `2T` that differ by a factor of at most two; the bound does not depend on the sides. -/
theorem gap_of_size (hρ : Continuous ρ) {b : ℝ} (hb : 0 ≤ b) {κ C : ℝ} (hC : 0 < C)
    {T : ℕ} (hT : 1 ≤ T) (hTC : (T : ℝ) ≤ C * Real.exp (b / κ))
    (h : boxNumber ρ dU T b ≤ 1 / 46) {w : Fin 3 → ℕ} (h1 : ∀ j, 2 * T ≤ w j)
    (h2 : ∀ i j, w i ≤ 2 * w j) {x : ℕ → ℝ} (hx : IsTransferWeights ρ dU b w x)
    {i : ℕ} (hi : 1 ≤ i) :
    x i ≤ Real.exp (-(0.0109 / C * Real.exp (-(b / κ)))) * x 0 := by
  refine (gap_all_shapes hρ hb hT h h1 h2 hx hi).trans
    (mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr ?_) (hx.nonneg 0))
  have hT' : (0 : ℝ) < T := by exact_mod_cast hT
  rw [neg_div, neg_le_neg_iff, Real.exp_neg, ← div_eq_mul_inv, div_div]
  exact div_le_div_of_nonneg_left (by norm_num) hT' hTC

/-- **Main theorem.**  Assume range transport with some `κ > 0` from the size `T0`.  Then for every
coupling `b ≥ 0` the box `T = boxSize κ T0 b = 2^⌈b / (κ log 2)⌉ T0` satisfies

* `T ≤ 2 T0 exp (b/κ)`,
* the test `P(T;b) ≤ 1/46`,
* on every box whose transverse sides are at least `2T` and differ by a factor of at most two, in
  particular on all cubes `(2^(k+1) T)³`, every weight of the transfer matrix after the first is at
  most `exp (-(0.0109 / (2 T0)) exp (-b/κ))` times the first. -/
theorem gap_of_transport (hρ : Continuous ρ) {κ : ℝ} (hκ : 0 < κ) {T0 : ℕ} (hT0 : 1 ≤ T0)
    (H : RangeTransport (boxNumber ρ dU) κ (1 / (8832 * (T0 : ℝ) ^ 4)) T0)
    {b : ℝ} (hb : 0 ≤ b) :
    (boxSize κ T0 b : ℝ) ≤ 2 * T0 * Real.exp (b / κ) ∧
    boxNumber ρ dU (boxSize κ T0 b) b ≤ 1 / 46 ∧
    ∀ w : Fin 3 → ℕ, (∀ j, 2 * boxSize κ T0 b ≤ w j) → (∀ i j, w i ≤ 2 * w j) →
      ∀ x, IsTransferWeights ρ dU b w x → ∀ i, 1 ≤ i →
        x i ≤ Real.exp (-(0.0109 / (2 * T0) * Real.exp (-(b / κ)))) * x 0 := by
  have hT' : (0 : ℝ) < T0 := by exact_mod_cast hT0
  have h1 := passes_boxSize hT0 hκ (by positivity) (boxNumber_double hρ)
    (boxNumber_small hρ hT0) H hb
  exact ⟨boxSize_le hκ hb, h1, fun w hw1 hw2 x hx i hi =>
    gap_of_size hρ hb (by positivity) (one_le_boxSize hT0) (boxSize_le hκ hb) h1 hw1 hw2 hx hi⟩

/-- **Sum over all higher weights** on the cubes of side `2^(k+1) T`, for times at least `2^k T`,
`T = boxSize κ T0 b`, under the same single hypothesis. -/
theorem tail_of_transport (hρ : Continuous ρ) {κ : ℝ} (hκ : 0 < κ) {T0 : ℕ} (hT0 : 1 ≤ T0)
    (H : RangeTransport (boxNumber ρ dU) κ (1 / (8832 * (T0 : ℝ) ^ 4)) T0)
    {b : ℝ} (hb : 0 ≤ b) (k : ℕ) {x : ℕ → ℝ}
    (hx : IsTransferWeights ρ dU b (fun _ => 2 ^ (k + 1) * boxSize κ T0 b) x)
    {S : ℕ} (hS : 2 ^ k * boxSize κ T0 b ≤ S) :
    Summable (fun i => (x (i + 1) / x 0) ^ S) ∧
      ∑' i, (x (i + 1) / x 0) ^ S ≤ 0.9891 ^ 2 ^ k / 90 :=
  tail_of_one_box hρ hb (one_le_boxSize hT0) (gap_of_transport hρ hκ hT0 H hb).2.1 k hx hS

/-- **Pointwise transport.**  Here the test on the base box is needed on a window of couplings of
length `κ log 2`; it is listed as a second hypothesis. -/
theorem gap_of_pointwise_transport (hρ : Continuous ρ) {κ b0 : ℝ} (hκ : 0 < κ) (h0 : 0 ≤ b0)
    {T0 : ℕ} (hT0 : 1 ≤ T0)
    (base : ∀ b ∈ Icc b0 (b0 + κ * Real.log 2), boxNumber ρ dU T0 b ≤ 1 / 46)
    (H : Transport (boxNumber ρ dU) κ b0 T0) {b : ℝ} (hb : b0 ≤ b) :
    ∃ T : ℕ, 1 ≤ T ∧ (T : ℝ) ≤ T0 * Real.exp ((b - b0) / κ) ∧ boxNumber ρ dU T b ≤ 1 / 46 ∧
    ∀ w : Fin 3 → ℕ, (∀ j, 2 * T ≤ w j) → (∀ i j, w i ≤ 2 * w j) →
      ∀ x, IsTransferWeights ρ dU b w x → ∀ i, 1 ≤ i →
        x i ≤ Real.exp (-(0.0109 / T0 * Real.exp (-(b / κ)))) * x 0 := by
  have hT' : (0 : ℝ) < T0 := by exact_mod_cast hT0
  obtain ⟨n, h1, h2⟩ := passes_of_transport hκ base H hb
  have hT : 1 ≤ 2 ^ n * T0 := Nat.mul_pos (by positivity) hT0
  refine ⟨2 ^ n * T0, hT, h2, h1, fun w hw1 hw2 x hx i hi =>
    gap_of_size hρ (h0.trans hb) hT' hT (h2.trans ?_) h1 hw1 hw2 hx hi⟩
  exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr
    (div_le_div_of_nonneg_right (by linarith) hκ.le)) hT'.le

/-- Pointwise transport alone, when the window fits into the proved base range:
`b0 + κ log 2 ≤ 1 / (8832 T0⁴)`.  This only covers very small `κ`; see `window_too_short`. -/
theorem gap_of_pointwise_transport_small (hρ : Continuous ρ) {κ b0 : ℝ} (hκ : 0 < κ)
    (h0 : 0 ≤ b0) {T0 : ℕ} (hT0 : 1 ≤ T0)
    (hsmall : b0 + κ * Real.log 2 ≤ 1 / (8832 * (T0 : ℝ) ^ 4))
    (H : Transport (boxNumber ρ dU) κ b0 T0) {b : ℝ} (hb : b0 ≤ b) :
    ∃ T : ℕ, 1 ≤ T ∧ (T : ℝ) ≤ T0 * Real.exp ((b - b0) / κ) ∧ boxNumber ρ dU T b ≤ 1 / 46 ∧
    ∀ w : Fin 3 → ℕ, (∀ j, 2 * T ≤ w j) → (∀ i j, w i ≤ 2 * w j) →
      ∀ x, IsTransferWeights ρ dU b w x → ∀ i, 1 ≤ i →
        x i ≤ Real.exp (-(0.0109 / T0 * Real.exp (-(b / κ)))) * x 0 :=
  gap_of_pointwise_transport hρ hκ h0 hT0
    (fun c hc => boxNumber_small hρ hT0 c ⟨h0.trans hc.1, hc.2.trans hsmall⟩) H hb

/-- For the rate `κ = 1/4.03` used for `SU(2)` the window has length above `0.17`, far more than
the proved base range `1/8832`.  So the pointwise form with this rate needs a stronger base case. -/
theorem window_too_short {T0 : ℕ} (hT0 : 1 ≤ T0) :
    1 / (8832 * (T0 : ℝ) ^ 4) < 17 / 100 ∧ (17 : ℝ) / 100 < 1 / 4.03 * Real.log 2 := by
  have h1 : (1 : ℝ) ≤ (T0 : ℝ) ^ 4 := one_le_pow₀ (by exact_mod_cast hT0)
  refine ⟨?_, ?_⟩
  · rw [div_lt_iff₀ (by positivity)]; linarith
  · have := Real.log_two_gt_d9; norm_num at this ⊢; linarith

/-- **Averaged form.**  Every coupling ends a chain of at most `b/(κ log 2) + c` comparisons; the
single steps may be of any size and sign. -/
theorem gap_of_chains (hρ : Continuous ρ) {κ : ℝ} (hκ : 0 < κ) (c : ℕ) {T0 : ℕ} (hT0 : 1 ≤ T0)
    (H : ∀ b, 0 ≤ b → ∃ n : ℕ, (n : ℝ) ≤ b / (κ * Real.log 2) + c ∧
      Chain (boxNumber ρ dU) (1 / (8832 * (T0 : ℝ) ^ 4)) T0 n b) {b : ℝ} (hb : 0 ≤ b) :
    ∃ T : ℕ, 1 ≤ T ∧ (T : ℝ) ≤ 2 ^ c * T0 * Real.exp (b / κ) ∧ boxNumber ρ dU T b ≤ 1 / 46 ∧
    ∀ w : Fin 3 → ℕ, (∀ j, 2 * T ≤ w j) → (∀ i j, w i ≤ 2 * w j) →
      ∀ x, IsTransferWeights ρ dU b w x → ∀ i, 1 ≤ i →
        x i ≤ Real.exp (-(0.0109 / (2 ^ c * T0) * Real.exp (-(b / κ)))) * x 0 := by
  have hT' : (0 : ℝ) < T0 := by exact_mod_cast hT0
  obtain ⟨n, h1, h2⟩ := passes_of_chains hκ c (boxNumber_small hρ hT0) H hb
  have hT : 1 ≤ 2 ^ n * T0 := Nat.mul_pos (by positivity) hT0
  exact ⟨2 ^ n * T0, hT, h2, h1, fun w hw1 hw2 x hx i hi =>
    gap_of_size hρ hb (by positivity) hT h2 h1 hw1 hw2 hx hi⟩

/-- For the Wilson theory a chain of `n ≥ 1` steps ending at `b` exists exactly when the box
`2^n T0` passes at `b`: the averaged form is the length bound itself in other words. -/
theorem chain_iff_box (hρ : Continuous ρ) {T0 n : ℕ} (hT0 : 1 ≤ T0) (hn : 1 ≤ n) {b : ℝ} :
    Chain (boxNumber ρ dU) (1 / (8832 * (T0 : ℝ) ^ 4)) T0 n b ↔
      boxNumber ρ dU (2 ^ n * T0) b ≤ 1 / 46 :=
  chain_iff (by positivity) (boxNumber_small hρ hT0) (fun j => by
    have := boxNumber_le (dU := dU) hρ le_rfl (2 ^ j * T0)
    norm_num at this ⊢; linarith) hn

end

/-! ## 4. `SU(2)` -/

/-- **The open statement for `SU(2)`** with the usual Wilson action, `b = 4/g²`. -/
def SU2Transport (κ : ℝ) (T0 : ℕ) : Prop :=
  RangeTransport (boxNumber (SU.incl 2) (SU.haar 2)) κ (1 / (8832 * (T0 : ℝ) ^ 4)) T0

/-- The open statement written out in terms of the partition function. -/
theorem SU2Transport_iff (κ : ℝ) (T0 : ℕ) : SU2Transport κ T0 ↔
    ∀ (j : ℕ) (b : ℝ), 1 / (8832 * (T0 : ℝ) ^ 4) ≤ b →
      (∀ b' ∈ Icc 0 b,
        2 * Real.log (Z (SU.incl 2) (SU.haar 2) b'
            ![2 ^ j * T0, 2 * (2 ^ j * T0), 2 * (2 ^ j * T0), 2 * (2 ^ j * T0)])
          - Real.log (Z (SU.incl 2) (SU.haar 2) b'
            ![2 * (2 ^ j * T0), 2 * (2 ^ j * T0), 2 * (2 ^ j * T0), 2 * (2 ^ j * T0)]) ≤ 1 / 46) →
      ∀ b' ∈ Ioc b (b + κ * Real.log 2),
        2 * Real.log (Z (SU.incl 2) (SU.haar 2) b' ![2 ^ (j + 1) * T0, 2 * (2 ^ (j + 1) * T0),
            2 * (2 ^ (j + 1) * T0), 2 * (2 ^ (j + 1) * T0)])
          - Real.log (Z (SU.incl 2) (SU.haar 2) b' ![2 * (2 ^ (j + 1) * T0),
            2 * (2 ^ (j + 1) * T0), 2 * (2 ^ (j + 1) * T0), 2 * (2 ^ (j + 1) * T0)]) ≤ 1 / 46 :=
  Iff.rfl

/-- **`SU(2)`: one hypothesis, a gap at every coupling with a rate.** -/
theorem SU2_gap_of_transport {κ : ℝ} (hκ : 0 < κ) {T0 : ℕ} (hT0 : 1 ≤ T0) (H : SU2Transport κ T0)
    {b : ℝ} (hb : 0 ≤ b) :
    ∃ T : ℕ, 1 ≤ T ∧ (T : ℝ) ≤ 2 * T0 * Real.exp (b / κ) ∧
      ∀ w : Fin 3 → ℕ, (∀ j, 2 * T ≤ w j) → (∀ i j, w i ≤ 2 * w j) →
        ∃ x, IsTransferWeights (SU.incl 2) (SU.haar 2) b w x ∧ ∀ i, 1 ≤ i →
          x i ≤ Real.exp (-(0.0109 / (2 * T0) * Real.exp (-(b / κ)))) * x 0 := by
  obtain ⟨h1, -, h3⟩ := gap_of_transport (dU := SU.haar 2) (SU.incl_cont 2) hκ hT0 H hb
  refine ⟨boxSize κ T0 b, one_le_boxSize hT0, h1, fun w hw1 hw2 => ?_⟩
  obtain ⟨x, hx⟩ := weights_exist (dU := SU.haar 2) (SU.incl_cont 2) hb w
  exact ⟨x, hx, h3 w hw1 hw2 x hx⟩

end QV.LatticeGauge

#print axioms QV.LatticeGauge.boxNumber_eq_wilsonZ
#print axioms QV.LatticeGauge.boxNumber_small
#print axioms QV.LatticeGauge.boxNumber_double
#print axioms QV.LatticeGauge.transport_zero
#print axioms QV.LatticeGauge.gap_of_transport
#print axioms QV.LatticeGauge.tail_of_transport
#print axioms QV.LatticeGauge.gap_of_pointwise_transport
#print axioms QV.LatticeGauge.gap_of_pointwise_transport_small
#print axioms QV.LatticeGauge.window_too_short
#print axioms QV.LatticeGauge.gap_of_chains
#print axioms QV.LatticeGauge.chain_iff_box
#print axioms QV.LatticeGauge.SU2Transport_iff
#print axioms QV.LatticeGauge.SU2_gap_of_transport
