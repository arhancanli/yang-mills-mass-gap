# Referee report on ../TARGET.md

Referee 1, 22 Dec 2026, 14:00 (+04). Adversarial reading plus one program written from the statements (ref_target.py, ref_target.log: 35 tests, 0 failures, 4 s). TARGET.md was not edited.
Basis taken as given: CORE.md, COVER.md, B_PROOF.md, UNEQUAL.md with their revisions, and the OpenAI text behind them. Read in the author's scripts and logs only to see what they test.

## Verdict
**No false step in section 2.1 (Theorem 2), in its use in the chain, in Lemma 2.3, or in Theorems 1, 3 and 4.** The change of (*) from 2^-13 to 1/46 is correct.
Wrong or incomplete elsewhere, none of it used in 2.1: F1 (an asymptotic claim is false as stated), F2 (what the massless limits prove), F3 (uniformity missing in the reading of Theorem 4), F4 (an elimination too weak), F5-F8 (small).

## Findings, most serious first

**F1. Section 2.4, last paragraph: "new = O(q K(q))" is false for Theorem 3 as stated.** With B = (q+1)c the nodes fill [qc,(q+1)c] and are extrapolated to 2(q+1)c. In units of the half-length this is the point 2q+3, so ln Lambda ~ K ln(4q+6)
and the required E_{q+1} M is O(q K(q) log q). Computed ln Lambda / K: 2.62, 2.87, 3.61, 5.97, 8.24 for q = 2, 3, 8, 100, 1000.
*Repair, proved.* Take B = 2qc and W = {c,2c,...,2qc} and N, N in [qc,2qc]. Then 2kc is in W for k <= q and lies in (B,2B] for q < k <= 2q; 2s >= 2qc = B for s in N. Every other step of the proof is unchanged, ln Lambda / K tends to 2.28 for all q, and E_{q+1} M = O(q K(q)).
The numbers 530 (q = 2) and 3720 (q = 3) are right and belong to B = (q+1)c. "The best C(q) lies between ... and O(q K(q))" holds after the repair.

**F2. Section 0 item 2 and section 2.2: what the values 2.66, 0.71, 5.44 limit.** They limit every theorem whose hypotheses are only "Z = Tr T^a, T >= 0, Z a function of the set of sides". They do not limit a theorem that uses that the theory is an SU(2) gauge theory, or bosonic.
Within that class the fermion is a legitimate example, and more solidly than the document says: with antiperiodic conditions in all directions there is no sign in the trace, so the weights are positive; and it is realised on a lattice.
One massless Wilson-Majorana field (r = 1, isotropic, finite range) has log Z = sum_k log[(sum(1-cos k))^2 + sum sin^2 k]. I checked that this equals the trace over positive levels with time in each of the four directions, and P(L) = 4.056, 2.874, 2.707 at L = 8, 16, 32, tending to 2.657.
For gauge examples (photons with all fluxes) the minimum of P over the coupling is 5.533, at g^2 = 3.39 and at its dual 11.6; there E_2 M <= pi. So for "pure gauge" theorems only 5.53 is shown. Section 4 says this; section 0 should. "Within a factor 122 of the best possible" means: best possible for that class.

**F3. Section 3.3, Theorem 4: correct at one fixed coupling; in the continuum "from some size on" needs uniformity that is not written.** For a given theory (S_q) says exactly that u_k is strictly decreasing from k_0 and tends to 0, since phi may be chosen afterwards.
On a trajectory with cutoffs a_N, (S_q) with phi_N, k_0(N) depending on N gives (T_q) at a size that may go to infinity in physical units, and no gap. *Repair:* require phi, the starting size R_0 = 2^(k_0) in physical units, and a bound on u at R_0, all independent of N and of the period.
Then the number of steps to the threshold is bounded, (T_q) holds at one physical size for all large N, and COVER Theorem 4 applies. The converse, from (*_q), is uniform in the same sense.

**F4. Section 3.2 (e).** The product with Z = 1+e^(-delta V) has E_{q+1} L nondecreasing but constant from some L on (for delta V > E_{q+1} L of the massless factor). It eliminates "does not decrease", not "strictly increases".
*Repair, proved for small momenta and checked:* the massless lattice Majorana field above. cosh w = 1 + (M_k^2 + sum sin^2 k)/(2(1+M_k)), M_k = sum(1-cos k), so w^2 = k^2 - (sum k_i^4 + k^4)/3 + ... < k^2: E_2 M = 3.134, 4.203, 4.980, 5.309, 5.407, 5.433 for M = 2..64, strictly increasing to pi sqrt 3, 
with no gap. It has 16 equal first levels, so this covers q <= 16; for larger q the strict form is not settled by it.

**F5. Section 2.2, photon levels at g^2 = 2 pi.** E_{q+1} M = 2 pi holds for q = 13..84, not only 13..24 (60 two-unit flux states and 12 photon states). The other entries are right (8.886 for q = 85..108, 12.566 at q = 1000).
**F6. Section 2.1, "(*) may be replaced by D_infinity(R_0;b) < 1/46".** The quantifier "for all abs(b - beta-bar) <= eps(R_0)" of REDUCTION.md must be kept. The size of the gap must be restated too, see 1.3.
**F7. Theorem 1.** "Passes (T_8) at every size" (section 0) should read "at every size 2^k, k >= 1", as in 1.2.
**F8. Section 2.1:** at s = 1/90 exactly the bound gives no gap; one needs s < 1/90. P <= 1/46 gives s <= 0.01099, so the conclusion from P is unaffected.

## 1. Section 2.1 step by step

**1.1 The lattice statement. Correct.**
| Step | Check |
|---|---|
| (1) identity | From F(1,2) = 2e(1)+h(2;1) = e(2)+h(1;2): p(1;4,w') = 4h(1;2) - [4h(2;1) - 2h(4;1)] - h(4;2). The bracket is >= 2h(2;1) >= 0. So p <= 4h(1;2). Positivity is used at transverse sides 1, 2, 4 and times 1, 2, 4 (even multiples if T is only hermitian) |
| (2) | t < 1 from sum of squares <= largest weight; sum_{i>=2}(x_i/x_1)^2 <= t^2; 1+2t/(1+t^2) increases on [0,1]. The polynomial inequality is right: margin/u^2 = 2-4u-u^2-(2+4u)^2(4u+...) decreases and is 0.439 at u = 0.06 (exact rationals) |
| (3) several directions | The sides are enlarged one at a time: (2,2,2) -> (4,2,2) -> (4,4,2) -> (4,4,4), each time with that side as the variable and the other two fixed at 2 or 4. Inputs 0.01111, 0.02272, 0.04750, all <= 0.06. Factor (t/s)^2 <= 87.64 (exact). Only the ONE shape (L;(2L)^3) is needed as input, and it is reproduced at 2L |
| (4) | (11/1000) already violates 2t/(1+t^2) <= e^(1/46)-1, so t < 0.011 < 1/90 |
| D at later sizes | (n; n or 2n) with n = 2^k L is (2 x) shape (n/2; 2 or 4 times n/2), so t is at most the square of the bounds in (3), and p <= 2t. D(2^9 L) <= 1.09e-4 < 2^-13 = 1.22e-4, while k = 8 gives 1.9e-3: 2^9 is the right power |

**1.2 In the continuum. Yes: one inequality at one R_0, uniform in the cutoff and in the later periods.** If D_infinity(R_0;b) < 1/46 for all b in I = {abs(b - beta-bar) <= eps(R_0)}, then:
 (a) B_PROOF 5.3: D_N(R_0;.) -> D_infinity uniformly on the compact I, limit continuous. So there is ONE N_0 with D_N(R_0;b) <= 1/46 for all b in I, N >= N_0.
 (b) P1 (with ML1): for every admitted R >= R_0, beta_N(R;beta-bar) = beta_N(R_0;b_{R,N}) with b_{R,N} in I. eps depends on the smaller period only. So N_0 serves all later periods.
 (c) 1.1 runs at that single bare coupling, so D(2^9 R_0/a_N) <= 1.1e-4 at beta_N(R) for all N >= N_0 and all R. No comparison of couplings at 2^9 R_0 is needed, and no size between R_0 and 2^9 R_0 enters the hypothesis.
 (d) This is (T) of Theorem B1 with 2^9 R_0 (divisible by 4) in place of R_0 and R >= 2^10 R_0. B1 then gives everything in Theorem 2 of REDUCTION.md. The step of B1 for sides M not of the form 2^k uses Prop. A(iii) with D <= 1/6912, available from 2^9 R_0 on.
**1.3 The gap.** Quoting B1 gives gap >= (log 2)/(2^9 R_0) = 0.00135/R_0, not (log 2)/R_0. Better, from the same proof: S(2^k L;w) <= 2000 D(2^k L) <= C ((90 s)^(1/L))^(2^k L), and k -> infinity gives gap >= log(1/(90 s))/R_0 >= 0.0109/R_0.
**1.4 Stronger form, now available.** The document leaves "P alone" to the lane two-periods/unequal. Theorem V of UNEQUAL.md (with its revision) covers exactly the two boxes needed, (R_0,2R_0,2R_0,2R_0) and (2R_0)^4: e^(-P_N) = rho_N(2;(2,2,2);b).
So (*) may read: **rho_infinity(2;(2,2,2);b) > e^(-1/46) = 0.9785 for all b in I**, under eps(R_0) < r_b/2 and eps(R_0) <= beta-bar/8. The steps (a)-(d) are the same. It asks less, because D >= P. Its basis is wider: Read-off 4 of UNEQUAL.md.

**1.5 Own numerical test** (each shape computed from spectra; crossing Z(a;b) = Z(b;a) checked first)
| Model | Result |
|---|---|
| 2D Ising, 41 couplings, L = 1, 2, direct diagonalisation | p(1;4) <= 4h(1;2) in 82 cases, largest ratio 0.99995; step (2) holds in the 7 cases with u <= 0.06 |
| 3D Ising, L = 1, transverse up to 4x4 | 34 cases, largest ratio 0.9995; chain over two sides and time doubling, 6 cases |
| 4D massive scalar, 4D Wilson-Majorana, sums over up to 10^6 phases, products | 191 cases, largest ratio 0.999989; t and D at later sizes below the claimed bounds |
| Masses tuned so that P(L) = 1/46 exactly, L = 2, 4, 8 | s = 0.01093 < 1/90; at 2L t <= 1.5e-5, far below 90 s^2 = 0.0107 |
| Massless 4D Majorana, critical 2D Ising | never pass 1/46 (4D), 0.2306 (2D) |
| PLANTED: threshold 3 in 4D | caught: the massless field passes and P does not fall |
| PLANTED: threshold 0.8 in 2D; constant 3 in place of 4 | caught: critical Ising; 150 violations in 4D |
Fixed points of the exact recursion reproduced: P = 0.2306, 0.0758, 0.0232 for d = 2, 3, 4.

## 2. Constants for q >= 2 (2.3, 2.4)
Lemma 2.3 is correct: K+1 terms and K zeros make all coefficients nonzero and alternating, the zeros simple, and each derivative has the sign claimed; the scaling path keeps the order of the mu_i. Bases 0 and equal bases follow by taking limits, which 2.4 uses and should say.
Own test: 250 random cases including bases 0.999.. : largest ratio 0.9986, so the bound is attained in the limit.
Theorem 3 is correct. (a) (L1) for real powers and (L2) at time c give tails for b >= qc. (b) at b = 0 all power sums of the polynomial equal q, so it is e_{q+1} of q ones, 0. (c) 2W lies in W and (B,2B] because 2qc >= (q+1)c; abs(l_s) increases beyond the last node; Y^m <= f(c,m)^(q+1).
Reproduced: Lambda = 1.761e9, log10 A = 12.78, E M = 529.9 (old 4196.1). The set W starts at c, not at 1, so in the continuum c times the unit length must exceed R_adm*. The way back to COVER Theorem 4 (larger cubes by finitely many further steps at fixed k) is right.

## 3. Upper limits from massless theories
Reproduced independently: Weyl log Z(cube) = (2/3) log 2, also exactly, since the zeta function of the momenta is 16(1-2^-s)(1-2^(1-s)) zeta(s) zeta(s-1); D = 10 log 2; P = 2.6569. Photons: crossing holds with fluxes; P = 7.819, 5.650, 5.533. 2D Majorana 0.7081, D = (3/2) log 2; 2D critical Ising 0.785.
Entropy law for E_{q+1}: correct. E_{q+1} w_max L <= 2 pi ceil(q/4): correct. 4 pi in 2D: the state of the stress tensor needs c != 0; correct as quoted. Scope: F2.

## 4. Theta = pi with adjoint matter, and critical Ising
**Theorem 1: correct.** The order is lambda, then kappa, then b, on finitely many boxes, each limit on a compact space; so finite couplings exist. The constant c is one number: per site a factor of the h,k law, per link a factor from Haar invariance of w = g_x^-1 U g_y, and e^(12b)/8 from the signs.
The count 2^(V+3) of flat signs was verified by linear algebra on (2,2,2,2), (2,2,2,4), (2,3,2,4), so sides of length 2 cause no exception. The link term is 4(w_0^2 - w_3^2), maximal at w = +-1. The action is isotropic on the coarse lattice and blind to centre signs outside the b-term, so (Q1)-(Q3) and CORE Theorem 2 apply.
At size 2 the levels are squares, so nonnegative, and COVER Theorem 3 applies. The remark "at least two and at most q levels" is right; it needs P > 1/46 (so t >= 0.0109) and the tail at time 2^k L, transverse side 2^(k+1) L, which B >= 8q covers.
**Filter C: correct, relative to its QUOTED facts.** Checked: tr h^2 leaves h = +-1; K = 2 kappa; one rate m_0 near K_c, because A^6 eta < 1 is open; G(0,k) finite and G(t,k) continuous in k for K < K_c; -(1/t) log G(t,0) -> m(K) < m_0/4; distinct momenta give distinct levels; finite cubes converge at fixed t.

## 5. Section 3
- (S_q) equivalent to (T_q) from some size on: yes at one coupling (both directions, and (ii)); for the continuum see F3. For q = 1, P(2L) <= 45 P(L)^2 holds for P(L) <= 1/46, so 47 is safe.
- Theorem 4 (iii): correct under its hypotheses, including the end point u = 1/46. They describe a theory with a single scale and are not verified for SU(2), as stated.
- Eliminations: (a), (c), (d) correct. (a) G(L) = sum D(2^k L)/16^(k+1) rechecked, and the count of 3 or 4 flat directions gives (3/2) log beta for SU(2) and U(1). (b) rests on a QUOTED inequality. (e): F4.
- Weak-coupling sign: exponent 3/2, the logarithm (the radial integral at a central point is dr/r in four dimensions) and -0.386/beta are right as leading-order MODEL statements.

## Scope: not checked
The OpenAI text; the referee reports behind CORE, COVER, UNEQUAL; Theorem A and its tube numbers; the QUOTED facts (Ising mass, U(1) phase, Ginibre, monster theory, 4D Z_2 expansion); the one-site SU(2) and 3D Z_2 gauge simulations; Theorem 3 on an actual spectrum with q >= 2.
Run: python3 -I ref_target.py (one process, under 1 GB). No jobs running. Nothing committed.
