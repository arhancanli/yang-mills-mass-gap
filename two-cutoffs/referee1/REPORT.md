# Referee 1 on TWO_CUTOFFS.md (22 Dec 2026)

Internal adversarial referee. Scope: the deduction RELATIVE to the 15 Nov text (its one-step estimates are taken as given) and to ML1, P1, B1, B2 as refereed once.
Source pages opened: 36-48, 156, 159-166, 185-190, 193-208, 212-216, 260-262, 340-342; 2D model: sharp4/comparison.tex (covering identities, forest bound).
Not opened: pp. 75-106 (path arrays and loop matching; used through their summary on pp. 204-206), p. 268. Own checks: check_ref1.py, check_ref1.log (floating point, not proofs).

## Verdict

**First false step: the proof of Lemma 3.** It says that the two readings "describe the same function -log rho". They do not below level m_1: "Each normalized block penalty uses its actual current coupling" [p.340; p.37],
so the K-rule and N-rule chains apply DIFFERENT Markov kernels as soon as their couplings differ. The statement of Lemma 3 is true; a proof is in section 3 below. It also supplies the missing existence of the N-rule chain.
With this repair and the small ones of the table, **I found no error in Theorem A or Corollary B**, for D < 2 and for D < 1, on a schedule S* as corrected in section 5. Section 6 of the document (the exponent gain) stands.

| Step | Verdict |
|---|---|
| Lemma 1 | correct; rate of the arrays rests on Read-off 2, which can be weakened a lot (section 6) |
| Lemma 2 | correct; the size of kappa should read bh^-2, enough everywhere |
| Lemma 3 | statement correct, **printed proof wrong**, repaired |
| One step, difference form | certified; constants before L are displayed for the reset too [p.188-189, 215] |
| Lemma 4 | correct; three small gaps repaired (section 2) |
| Lemma 5 | certified (A = 0.50, B = 0.05); schedule quantifier to be fixed (section 5) |
| Section 5, (5.1) | correct once Lemma 3 is repaired (any normalised kernel keeps Z) |
| Lemma 6 | certified |
| Lemma 7 (i)-(iv) | certified; the best source for (iv) is p.340, not p.37 |
| Proposition 8 | certified |
| Proposition 9 | correct up to a constant (section 1) |
| Theorem A | correct after the repairs; quantifiers of D and S* must be exchanged or section 5 used |
| Corollary B | correct for trajectories with schedule S*, not for "every theory of the construction"; numbers correct |

## 1. Large fields (order of attack 1 and 2)

*Is one common regular set used?* No, and none is needed. The comparison is integrated: int e^X |Xi~ - Xi| is bounded term by term, and every term ends in a complete sum Xi(V') >= 0 of one true density. Normalisation enters only as E exp(theta sum Y_p) under that density.

**Lemma 6: certified.** Points I tried to break.
- g_rho <= C a rho outside U: shells give a 2^(4j) 2^(-3j), summed up to rho. In a cube at distance rho the average of g_rho is <= C rho^-3 sum_(B_C rho) f <= C a rho, because B_(C rho) contains a point outside U and has radius <= period/4 (this uses C rho_0 <= period/4).
- A random triangle from y passes within O(1) of a plaquette at distance s with probability <= C s^-2 (an arc in S^3 meets a ball of radius 1/s: codimension 2). Correct. Expected defect C a rho^2.
- 90% per edge: a 2-face with q edges needs q/10 < 1. Whitney faces with hanging vertices have more than 4 edges; replace 90% by 1 - 1/(2q_max). Harmless.
- Plaquettes with one vertex outside U satisfy r <= a, because radius 0 boxes are included. So T = V there is consistent.
- Holonomies of O(1), also around the torus, are spread over a mesh rho_0 = (c/a)^(1/2): curvature C/rho_0^2 = C a. Extension over 2-, 3-, 4-cells needs pi_0 = pi_1 = pi_2 = 0 of G. The quoted gauge on S^2, S^3 follows from two radial gauges: the transition map S^1 -> G or S^2 -> G is
  Lipschitz with a fixed constant and null-homotopic; Arzela-Ascoli gives a finite net and so a uniform extension; for small curvature it is C u-close to a constant. No Uhlenbeck theorem is needed. The extension over the 4-cell never meets pi_3, so instanton number is no obstruction. U = everything: V^ext = 1.

**Lemma 7.** (i) correct: outside U nothing but the noise changes. (ii) correct; two different regions E are farther than d from each other's FLAGS, so rows of I_E read no flag after replacement provided d >= (C+1) D_1 + 1; state this. (iii) correct.
(iv) certified. The dependence range, the conditional independence and the reflection action are displayed on p.340, (23.10) and the odd-side link seams on p.261. sum_(m>=1) (J_m+4) a_(m-1) <= 1.5 J_0 + 6.75, below the claimed 2 J_0 + 12. Seams at half-integers of the unit lattice are half-integers at every
finer level (all ratios and B odd), so the reflections respect every blocking. The fully copied test is bounded with coefficient exactly 1: the rows of J drop out, the others have the good sign, |Xi| <= e^v, Z^ >= e^(-Cv log h). Per occupied tile e^(C B^4 log h). Hoelder over the B^4 translates gives theta. Correct.

**Proposition 8: certified.** (6.2), (6.3) are the 2D identities with a read collar; a selected label whose collar meets a remaining region would have absorbed it when the groups were formed, so the one-sided definition of "hits" is enough. The gain needs (D_1/B) d^4 varpi^2 << varpi^2/d^4, i.e. B >= C d^9, and
varpi^2 >> d^8 B^4 log h ~ (log h)^45. With varpi = exp((log log)^2) this holds from log h of order e^22.5 = 6e9 (constants set to 1): finite, so (s5) is legitimate, but beta-bar is at least about exp(6e9).

**Proposition 9.** "C_h v delta <= 1" does not give a lower bound for the ratio: e - 1 > 1. Require C_h v delta_K <= log(3/2) (or enlarge C in Theorem A). Also the text uses Xi_N >= 0 and applies Proposition 8 to chain K, so it uses both chains. To use ONE chain, as claimed in answer 3, take rho = chain N:
 |Z^_K - int e^(X_N) Xi_K| <= (e^(Cv delta) - 1)(int e^(X_N) Xi_N + int e^(X_N)|Xi_K - Xi_N|), and the last integral is <= (e^(Cv delta) - 1) Z^_N by Proposition 8. QED

## 2. Lemma 4 (order of attack 3)

*Parity.* In the exponential chart theta acts exactly by u_mu(y) -> -u_mu(-y) about o, also for nonabelian fields, so a term of weights w_1 + ... + w_n gets (-1)^(sum w). Weight <= 4 dies by [p.165]; weight 5 (lin.quad; const.const.quad, const.lin.lin; const^3.lin; const^5) is odd. Correct for labels with no symmetry of their own:
only the presence of the image label in the family is used [p.44]. The inversion about o does not respect the blocks when o is not a root, and need not: it acts on the incoming fine family, and both labels are evaluated on the SAME field Ty. Everything that sees the blocks (tags, marginals, chi_int) is in the post-L errors.
*Constants and affine Hessians* are removed from F_i after the estimate, at a cost C_J per label [p.186-188]; they do not spoil it.
*Own test* (4D SU(2), nonsymmetric transported-difference label, L = 16..128): one label L^-5.04, with its image L^-6.00, planted wrong partner (one-axis reflection) L^-5.04.

Three gaps, all repairable.
1. **Pairing.** If the image carries a finite shift of its anchor (allowed on p.44), i -> i* is not an involution and "merge the pair" is ambiguous. Repair: i -> i* commutes with translations and permutes the translation classes, so it is a bijection of the labels and
   sum_i Lin_i = sum_i (1/2)(Lin_i + Lin_(i*)). Use the right side, averaged over h in H of h^(-1)((h i)*) to keep covariance. A shift of the centre by O(1) fine sites changes const, lin, quad by terms of one weight more, so the weight-5 parts still cancel (test: image shifted by (1,0,2,-1): L^-6.00).
2. **Fifth derivatives.** For j = 5 tested derivatives the second-order expansion in the noise needs 7 derivatives of E_i; only k >= 6 is assumed. Repair: for j = 5 expand to zeroth order; the error is C_L r^C (g/t) = C_L r^C / varpi, which still tends to 0 [p.39]. So write varpi^-1 instead of varpi^-2 (also in (s3)), or demand k >= 7.
3. P >= 3 and J_m >= 5 at EVERY level: true since both are nondecreasing [p.194]; Theorem 8.1 then allows v = 3 <= J_m - 2.

## 3. Lemma 3, corrected proof (order of attack 4)

Alignment of the two depths: levels are counted from the unit scale; L_m, J_m, bh_m, all thresholds are one sequence and N, K only say where it starts [p.194-196]. So steps m <= m_1 have equal ratios and rules, and after Lemma 2 the maps F_m, e_m are the same functions of (z,x). The difference then obeys Lemma 5, with no term that is a power of bh_m. The claim
"power of the scale, not of the running coupling" is correct, PROVIDED the depth-K chain in N-rules ends at h + O(e(M)). That is Lemma 3.

**Lemma 3'.** Same bare coupling, K-rule chain (z_j, x_j) in the bands at all periods R' = kR. Then the N-rule chain (z~_j, x~_j), started at level m_1 by Lemma 2, exists and stays in the bands down to level 0 at all these periods, and |z_j - z~_j| <= 6 U_j(R').
Proof. Induction downward. Claim(m): the N-rule chains exist down to m and lim_(R') z~_j = lim_(R') z_j for m <= j <= m_1. Claim(m_1) is Lemma 2. Let Claim(m) hold.
(a) *Existence.* z~_m is in its band, so the step is allowed. By (16.8) |z~_(m-1) - z_(m-1)| <= |z~_m - z_m| + 2(c_beta(J_m)+1), and c_beta + 1 <= (b_1/4) log L_m <= sqrt(bh_(m-1))/4 [p.195]. The successful chain keeps |z_(m-1) - bh_(m-1)| <= (b_1/4) s_(m-1) plus less than half the margin [p.342]. So z~_(m-1) is in [bh/2, 2bh].
(b) *Limits.* Repeat P1 for the N-rules on levels <= m_1, with start differences d_(m_1) <= (20/17)U_(m_1), Delta_(m_1) <= 1.45 U_(m_1) between two periods. With aa_j <= 1/20: d_j <= (1/0.85)(1.18 + 0.15 + 1) U_j <= 2.8 U_j. So z~_(m-1)(R') converges; so does z_(m-1)(R').
(c) *The two densities at level m-1* come from the same rho_(m_1) by kernels with couplings z~_j and z_j, m <= j <= m_1, and |z~_j - z_j| <= 4 U_j(R') by Claim(m) and (b). Join them by a segment. V enters only through the last kernel, whose logarithm has V-derivatives bounded by C z_m n (n = number of sites). So d^2_V log rho(V) at V = 1 is a
conditional covariance expression of bounded functions, and its derivative in a coupling z_j inserts -kappa sum_b s(V_b Q_b^-1) - const, bounded by C n_(j-1). Hence the two second derivatives differ by at most P(R') max_j U_j(R'), P a polynomial (K, N fixed): smaller than every power of 1/R'.
(d) *Read the couplings* on a transverse plane wave of smallest momentum p, as in the document: n z|p|^2 (1+O(p^2)) + n O(|p|^3) + n O(e^(-cR')) for each reading. The difference gives |z_(m-1) - z~_(m-1)| <= C|p| + P(R') max U_j/|p|^2 -> 0. This is Claim(m-1). At finite R', |z_j - z~_j| <= (1.18 + 2.8) U_j. QED

Toy check: with block noise 1.01 z in place of z the second derivative of -log rho at V = 1 changes (16.758 to 16.853), so the step (c) cannot be skipped.
Everything downstream (section 4 last paragraph, section 5) uses only Lemma 3', because Z is the same for every normalised kernel.
*Contraction of prescribed data* (metric (a_K/a_m)^2, arrays L^-2, L^-4, L^-2): confirmed on p.199 and p.204-206. Misprint: the alias weight is prod(1+|l_i|)^(-J_(m+1)) (a subscript), not -J_m-1; the sums still converge for J >= 4.

## 4. One step in difference form, Lemma 5, scalar

- (13.1) compares E with 0 at the same K [p.160], on the complex ball, constant fixed before L [p.215]. The reset is linear in eps_kin with cost C'_J eps_step [p.188], and the C_(3,4) change costs C_L (t')^3 |eps_kin|, post-L small. So q_m <= C*_J (1/L + eps_L) is right, and (s2) is meaningful. I looked for a post-L constant in front of 1/L here and found none.
- Lemma 5: recomputed, A + B <= 0.56 for D = 0.9 and 1.9.
- (5.1): v_N = 0 at the start [p.193]; Lemma 2 adds no constant because all moved terms vanish at V = 1. Correct.

## 5. The schedule (order of attack 5)

(s2)-(s5) are lower bounds on L(j) from data fixed earlier, or delays, or beta-bar large. The text allows "a finite list of additional requirements at each smoothing index" [p.194] and "one may require all displayed polynomial costs and stage constants to fit bh^nu'" [p.215]. (16.6) also only asks L(j) large. (s3) L^4 <= bh^(1/8) is a delay, stronger than b log L <= sqrt(bh).
S' and the added clause of the uniqueness proof (p_m <= K bh_m) are upper bounds by bh_m, i.e. delays. The period threshold uses only r_(m-1) a_(m-1) small. No conflict found.
**Quantifier.** With one fixed eta, S* gives only D <= sigma - 3 eta, while Theorem A says "use S*; for every D < 2". The proof takes eta = (sigma - D)/3, so S* depends on D. Repair (one schedule for all D): in (s2) take eta_j -> 0. Given D put eta' = (sigma - D)/2 and let m_* be a level after which eta_(J_m) <= eta' and
bh_m^(-0.9) <= (1 - 3^(-eta'))/50. In Lemma 5 use the weights prod lambda_j^-1 with lambda_j = L_j^D for j > m_*, lambda_j = 2 for j <= m_* (there q_j <= 1/3 = (2/3)/2). The same two lines give A + B <= 1, and the weight at level 0 is <= C(D) a_(m_1)^D. QED

## 6. The six read-offs (order of attack 6)

| | Traced to | Status |
|---|---|---|
| 1 ML1, P1 | ML1_PROOF 5-8, 12; B_PROOF 5.2 | used with a start at level m_1 instead of N: needs the version in 3(b), proved there |
| 2 Lipschitz in the kernels | p.199-200 (metric: displayed); p.204-206 (arrays: continuity only) | not displayed. Weaker is enough: if the kernels at level m differ by (a_K/a_m)^rho for ANY rho > 0, take a_(m_1) >= bh_K^(3/rho) a_K; only the power of bh_K in delta_K changes, D does not. So Hoelder dependence with any exponent suffices |
| 3 bounds with E or K set to 0 | p.160 (E = 0 comparison), p.215 (complex ball, uniform in the period), p.189 | displayed |
| 4 reset with a small quadratic perturbation | p.187-188, attachments p.160 | same operations; sum of the clovers is 0 since c_d + l(0)*l(0) = I for both metrics [p.188] and the momentum jet of the loop array is subtracted [p.206]. Certified as prose |
| 5 range, independence, covariance | p.37-38, **p.340** | displayed |
| 6 mirror pairs | p.44, 160, 187 | replaced by the averaged family of section 2, item 1 |

## 7. Corollary B (order of attack 7)

- b_K(M;h) = b_1 s_K (1+o(1)), uniformly in R and in h near beta-bar: displayed on p.197 (weighted Cesaro, from (16.6)). This is needed: the bound |z_m - bh_m| <= (b_1/4) s_m used in P1 [p.342] alone leaves a factor in [3/4, 5/4] and would destroy the exponent.
- Exact use of the hypothesis: only at ONE large K, at the side n = M_K/a_K, for the couplings b_K(M_K;h), |h - beta-bar| <= eps(M_K). So a bound along a sequence K -> infinity on these short b-windows is enough; "all b, all n" and the limsup are more than needed.
- Uniformity in h, the passage N -> infinity and the test of all later periods by (*) at R_0 = M: correct (Theorem 1, Theorem 2; M in 4B*N is admitted). M_K and B do not depend on N.
- Scope: S* is one admitted family of schedules (J_0 >= 5, P >= 3, (s2)-(s5), beta-bar huge). Replace "every infinite-volume continuum theory of the construction" by "... on a trajectory with schedule S*". Independence of the schedule is not proved anywhere.
- Numbers: C_A = 8 in the units b = 4/g^2, C_0 = 2.6917, 5/4 C_0 = 3.3646, 3/2 C_0 = 4.0376 = 36 pi^2/88; half-widths 0.467 and 0.389; angles 72 and 60 degrees. All correct.

## 8. Not covered

The estimates of the 15 Nov text; ML1, B1, B2 beyond their use here; the Lipschitz constants of pp. 75-106; any explicit C, B, K_1. Nothing here bears on whether a length bound with exponent below 3/2 holds.
