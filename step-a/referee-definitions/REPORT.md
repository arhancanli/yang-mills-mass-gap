# Referee report on the Lean STATEMENTS of step A (22 Dec 2026)
Scope: definitions and theorem statements only. Proofs are left to the kernel (existing logs show propext, Classical.choice, Quot.sound; not rebuilt).
Read: transfer/{Lattice,Wilson,Kernel,Trace,Fock}.lean, YMBox.lean, threshold/YMThreshold.lean, weak-test/YMWeakBox.lean, B_PROOF 1-4, TARGET 2.1, COVER 5.1-5.4, construction text p.13-14, 265-266.

## Verdict
**The Wilson definitions are correct and no hypothesis is vacuous or wrong.** `wilsonZ` is the normalising integral Z_{N,R} of (3.1), p.14, for any four sides, and
`wilson_gap` is a true-to-meaning lattice gap statement at one fixed beta. No error found in a definition. Four things are missing or worded too strongly:

**M1 (most serious). The 1/46 theorem and the (T_q) theorem are not theorems about Wilson theory yet.** `threshold_P`, `gap_P`, `weak_test` take an abstract `BoxFamily`
(weights listed in DECREASING order, all integer multiples of the unit). No Lean term builds one from `wilsonZ`: `wilsonBox` builds the other structure, of YMBox.lean, with threshold 1/4096.
The files, STATE and README say so. The gap is only a join, true by this argument (hand proof, not Lean):
 fix a unit u >= 1; Z(a) := wilsonZ(u a); let q = q(w) be the sequence of `wilson_rect` for axis 0 and transverse sides u w; x(w) := decreasing rearrangement of (q_i^u)_i, padded by zeros.
 It exists because q is summable, so {i : q_i >= d} is finite for each d > 0. Dropping zeros and reordering do not change sum q_i^{ua}, a >= 1. Then `trace` is `wilson_rect` at T = ua, `symm` is `wilsonZ_symm`,
 `pos` is `wilsonZ_pos`, and `nonneg`, `summable`, `anti` hold by construction.
Until this is in Lean, say "1/46 is proved in Lean for the abstract family".

**M2. `wilson_gap` exports less than the continuum proof uses.** It gives only lambda_2/lambda_1. B_PROOF section 3, Step 3, (3.3) also needs the tail S(M/2;(M,M,M)) = sum_{i>=2} (lambda_i/lambda_1)^{M/2} -> 0.
The proof of `wilson_gap` has the needed bound and throws it away (`obtain ⟨-, ...⟩`): 512 D(k0+k) <= (1/8)^(2^k), and S(n;(2n)^3) <= e^{D(n)} - 1 by B_PROOF 2(a),(g). Fix: add that conjunct. (`threshold` in YMThreshold does
export the tail, abstractly.) Also only CUBES of side 2^k L are covered. Prop. A(iii), all shapes in [L,4L]^3, is not in Lean. For periods R = 2^k R_0 cubes are enough; for a general period list A(iii) is needed.

**M3. The operator is not in the statement.** `wilson_rect` and `wilson_gap` speak of a sequence q with Z(T) = sum q_i^T for all T >= 1; "transfer eigenvalues" occurs only in comments. This loses nothing, for two reasons (hand proofs):
 (a) q is unique up to order and zeros. The measure m = sum q_i delta_{q_i} is finite on a compact interval and its moments are Z(1), Z(2), ...; so m is determined, and the multiplicity of s > 0 is m({s})/s.
 (b) The proof uses K(x,y) = e^{S(x)/2} [int dg prod_l e^{-beta s(x_l (g.y)_l^-1)}] e^{S(y)/2}, S the slice weight. This is the kernel on p.266 (half of each endpoint weight, temporal links integrated as the gauge projection).
     K is continuous, positive and unchanged by gauge transformations of x or y, so its nonzero eigenvalues are those of T on the gauge-invariant slice space, trace class, Tr T^n = Z(n). With (a), q = spectrum of T with multiplicity.
 An outside reader will ask for this. Best fix: one more Lean theorem that names the operator, or (a) and (b) in the doc comment.

**M4. Wording.** README line 13, "a gap on ALL larger boxes": Lean proves it for cubes of side 2^k L only. step-a/README.md still says that Z = Tr K^side is an assumption; `wilsonBox` now proves it.
STATE line 289, "Theorem 3 of COVER PROVED in Lean": what is proved has other constants, B >= q + (q+1)^{q+1} - 1 and A larger by the factor q+1 at equal B. For q = 2 B is 28, not 16; for q = 8 it is 387420496, not 164567;
for q = 1 it is 4, not 8. (STATE line 290 says this; the headline and the doc comment "Theorem 3" do not.)

## Point by point
| Question | Finding |
|---|---|
| Plaquette | U(x,mu) U(x+mu,nu) U(x+nu,mu)^-1 U(x,nu)^-1. Correct. Same gauge law as p.15: U_xz -> t_x U_xz t_z^-1. Base point and orientation do not matter, since chi is a real-part class function |
| Each plaquette once | Yes: x over all sites, i < j (`Finset.Ioi i`), 6 per site. `action` sums ordered pairs with half the weight; `wilsonZ_eq` proves that this is the same |
| Shift, periodicity | `finRotate (n+1) i = i+1` (Mathlib `finRotate_succ_apply`), so a cyclic step in every direction. Right |
| Links, measure | One variable per site and positive direction; product of one probability measure |
| Haar | Left-invariant probability Borel measure on a compact second countable group: this is normalised Haar, and it exists. Integrand continuous and bounded, so no junk integral; `wilsonZ_pos` rules out log junk |
| Trace, coupling | exp(-beta sum_p (1 - Re tr rho(U_p)/N)), N = dimension of rho = d_rep. Identical to (3.1), and beta = 1/g_bare^2 of (2.28). For SU(N), defining representation, it is the usual beta (2N/g^2 for the usual trace) |
| rho | Any continuous unitary representation; the text wants a faithful one, so Lean is more general. N = 0 or trivial rho is allowed and gives an empty theory (D = 0). Harmless; quote it with rho faithful |
| beta >= 0 | Needed for positivity, and right |
| Second countable | Needed so that the Borel sets of a product are the product sets. Automatic for compact Lie groups. Hausdorff is not assumed; harmless |
| SU(N) in Lean | The theorem is never instantiated. A name search of Mathlib found no compactness instance for (special) unitary groups, so an SU(2) corollary needs a few lines. Worth adding |
| Time side | Axis 0 in `wilson_gap`, `YMBox` (T 0) and `vecCons a w`: consistent. `wilson_rect` allows any axis; `wilsonZ_symm` is under permutations. (B_PROOF 2(e) and TARGET say "SET of sides"; it must be the multiset) |
| Weights independent of T | Yes. The quantifiers are "exists q, for all T >= 1", q chosen from the other three sides. In `wilsonBox` one q serves times S, 2S, 4S |
| Side 1 | A link is a loop and a plaquette is a commutator: the standard one-site torus. T = 1 is Tr K, as it should be. For abelian G, Z(1,1,1,1) = 1 |
| Side 2 | The two links between neighbours are different variables, and the two plaquettes are counted separately. Correct torus; no identification |
| Minimum side | None: positivity comes from the kernel, not from reflections, so odd sides and sides 1, 2 are covered. The construction uses sides divisible by 4, so nothing degenerate enters |
| Side 0 | Z = 1; excluded by T >= 1 and m >= 1 |
| "2^k0 m" | Any L >= 1 is covered (k0 = 0, m = L); k0 is redundant. L = R_0/a_N with boxes 2^k L gives periods 2^k R_0, not 3R_0 |
| D, P, t, R, r | D is B_PROOF's D_beta(n). P(L) = 2 log Z(L;(2L)^3) - log Z((2L)^4) and t(a;w) are TARGET's. R_q, r_q, (5.1) are COVER's (e_k by Newton recursion, proved equal). Index 0 = first weight, so `x _ q` is the (q+1)-st |
| Field-independent constants | They cancel in D because both boxes have 6 plaquettes per site and volumes 1 : 16 |

## Is the test hypothesis satisfiable? Yes, with interaction
0 <= s <= 2 gives log Z(L) <= 0 and log Z(2L) >= -192 beta L^4, hence D(L) <= 192 beta L^4. So **for every G and rho the hypothesis of `wilson_gap` holds whenever beta <= 1/(786432 L^4)**, for instance L = 1.
It is not automatic: the abstract analogue with two equal leading levels has P near log 2 and fails (`variant_threshold_false`). At large beta the test for SU(2) is the open problem.

## What `wilson_gap` says in words
Given one compact G, one rho, one beta >= 0 and one side L with 16 log Z(L^4) - log Z((2L)^4) <= 1/4096. Then for every k >= 0, on the spatial torus (2^k L)^3, the transfer weights have a simple largest value and all others
satisfy lambda_i <= 2^{-1/L} lambda_1: a spectral gap >= (log 2)/L per lattice step, with the same L for all k. This is uniform in k. With L = R_0/a_N it is (log 2)/R_0 in physical units, if the test holds at each cutoff.
It does NOT give:
- an infinite-volume Hamiltonian or the uniqueness of the infinite-volume state (these need the correlation argument of B_PROOF section 3);
- other spatial shapes, or sides that are not 2^k L;
- anything across couplings. beta is the same in both boxes and for all k, while the construction uses beta_N(R). So the test is needed at the coupling of each large period, or ML1 is needed;
- any continuum statement, or any value of beta of continuum interest at which the test holds.

## Numerical check: test_defs.py, test_defs.log (28 s, all as expected)
The Lean text transcribed line by line and summed over all configurations, against two programs that use neither `shift` nor `plaq`: closed-surface expansion for Z_2, and Tr K^T with cells in doubled coordinates.
- Z_2: 2x2x1x1, 1x2x1x2, 2x1x1x1, 1^4, 3x2x1x1; beta = 0.3 and 1.1; agreement to 4e-15.
- Tr K^T for one K and several T: Z_2 (T = 1,2,3), Z_3 (T = 1,2,3), S_3 in dimension 2 and Q_8 in SU(2) (T = 1,2); agreement to 3e-15, eigenvalues >= 0 up to 2e-17.
- Permuted axes for S_3: equal.
- Planted errors that must differ, and do: every plaquette counted twice (76 %), second link not shifted (factor 120), third link not inverted (S_3 47 %, Z_3 99 %), last two factors exchanged (S_3, factor 11).
- **Z_2 cannot see a missing inverse** (checked: exactly equal), so a Z_2 test alone would not have tested orientation. The S_3, Z_3 and Q_8 runs do.
Limits: finite groups and at most 24 links; no box with all sides >= 2 was summed. SU(2) itself rests on reading the definitions.

## To do, in order
1. Lean: Wilson instance of the decreasing `BoxFamily` (M1); then 1/46 and (T_q) hold for Wilson.
2. Add the tail or D bound to the conclusion of `wilson_gap` (M2).
3. SU(2) corollary, and one theorem or comment that identifies q with the spectrum of T (M3).
4. Correct README line 13, step-a/README.md and the "Theorem 3" headline (M4).
