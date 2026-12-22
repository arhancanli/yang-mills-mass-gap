# Referee report on CERTIFICATE.md (Theorem 1: the box test up to b = 0.515)

22 Dec 2026. Independent and adversarial. Read: CERTIFICATE.md, params.json, all of code/ and out/, the statement and definitions of `gap_of_two_cubes` in Lean, and the quoted places of [BH].

## 1. Verdict

**No error found in Theorem 1 or in Lemmas 1 to 4, the expansion step and C1 to C9.** Every step was derived again by hand and each inequality was checked by a third program. The theorems listed as QUOTED are taken as true.
**One false quotation outside the proof** (section 6, "End of this method"): [BH] Prop. 121 does not say what is attributed to it. It must be corrected (R1). One number there is wrong in the second digit (R2).
The other changes close small gaps in the text; none changes a constant of the theorem. A better gap follows from the same numbers at no cost (section 4).

## 2. Changes, with exact text

**R1 (required, false quotation).** Section 6. Prop. 121 concerns the criterion of [BH] Lemma 115 with d >= 13/2500, and states 1.205 only for a <= 1/2 (1.28 for every a > 0). The certificate uses d = 1/1000, so it is not covered, and "any criterion" is not claimed there. Replace "More generally any criterion that sums |z| over the polymers at a link fails from b = 1.205 on ([BH] Prop. 121, QUOTED)." by
> More generally the criterion used here, sum over polymers at a link of |z| e^((a+d)|gamma|) <= a/2 with one constant a, fails from b = 1.21 on for every a > 0 and d >= 0 (CHECKED: the lower bound 12 c_6 e^(6(a+d)) + 180 c_10 e^(10(a+d)) of [BH] Prop. 121(a) exceeds a/2 there). The proposition itself states 1.205 for a <= 1/2 and 1.28 for every a > 0, both with d >= 13/2500. Criteria with other weights are not excluded by this.

**R2 (required, number).** Section 6: the full star needs kappa_h >= 0.4142 already at b = 0.940. Replace "With the present kappa_h this means b < 0.95" by "With the present star bound this means b < 0.94".

**R3 (required, the check is weaker than the claim).** Theorem 1 states 2 x 10^-8, but both programs test C8 only against 1/46. The printed 1.8034e-8 is right. Replace in cert_a.py `ck("C8 |D(T;b)| <= 1/46",D<arb(1)/46,D.str(5))` by `ck("C8 |D(T;b)| <= 2e-8",D<A_("1/50000000"),D.str(5))`, and in cert_b.py, in the line of C8, `<F(1,46)` by `<F(1,5*10**7)`.

**R4 (required, missing sentence: the torus of side 2T).** The programs evaluate C2, C5, C6 at L = T only, and the theorem needs both tori. After "(C9) Lemma 2 with the same kappa for all smaller b." add
> The programs take L = T. The left sides of C2, C5 and C6 decrease when L grows, so they hold for L = 2T, and for every larger side.

**R5 (required, undefined symbols).** Section 0, after Theorem 1, add
> Here Z(T^4;b) is the integral of the product of exp(b s_p) over the torus of side T with normalised Haar measure, D(T;b) = 16 log Z(T^4;b) - log Z((2T)^4;b), P(T;b) = 2 log Z(T,2T,2T,2T;b) - log Z((2T)^4;b), and x_1 >= x_2 >= ... are the transfer weights of the spatial cube. Lean uses the weight exp(-b(1 - s_p)); the extra factor cancels in D and in P.

**R6 (gap in the text).** Cancellation: "it has exactly |Lambda| translates" needs a reason, since a periodic set would have fewer. Replace "so it lies in a cut box; its weight is that of its lift to Z^4, and it has exactly |Lambda| translates." by
> so it lies in a cut box. A cluster is link-connected, so its projection to each axis is a point or an arc that is not the whole circle; therefore no translation of the torus maps it to itself, its lift to Z^4 is unique up to translation, and links and incompatibilities are the same for the lift. Its weight is that of the lift, and it has exactly |Lambda| translates.

**R7 (a quotation that is not needed, and a misattribution).** Paragraph "Smaller b". Replace "Program B uses that these increase with b" by "Both programs use that these increase with b", and replace "because I_(2j+1)(b)/I_1(b) does (QUOTED)" by
> because I_(2j+1)(b)/I_1(b) does: the coefficients of (b/2)^(2m+1) are 1/((m-j)!(m+j+1)!) (0 for m < j) and 1/(m!(m+1)!); their quotient, the product over i = 1..j of (m-i+1)/(m+i+1), increases with m, and a quotient of two power series with coefficients >= 0 increases when the quotient of the coefficients does

and replace "Up to b = 0.23 the suprema of g_h, g_i are below kappa_h, kappa_i, so Lemma 2 is trivial." by
> Up to b = 0.23 the suprema of g_h, g_i are at most sinh b and cosh b - 1 (note 1 - 1/c <= c - 1 <= cosh b - 1), which is below kappa_h, kappa_i, so the conclusion of Lemma 2 is trivial.

**R8 (hypothesis).** Lemma 3 uses that a link lies in six plaquettes and that two plaquettes share at most one link. Replace "Let Y > 0, pi = Y/(1+Y)" by "Let L >= 3, Y > 0, pi = Y/(1+Y)".

**R9 (precision).** Section 0 (i): 2.62 u and 4u are the limits for small b; at b = 0.515 the values are 2.64 u and 4.09 u. Replace "against 2.62 u for an L^6 bound and 4u for the maximum" by "against 2.64 u for an L^6 bound and 4.09 u for the maximum, all at b = 0.515".

**R10 (status line).** After R1 to R5: "PROVED = full argument here plus the finite checks of two programs; refereed once (referee1/REPORT.md)".

## 3. What was checked, step by step

**Set-up.** Mean 0, evenness, closedness and |E(gamma)| <= 2|gamma|: right.

**Lemma 1: certified.** Convolution with chi_j has norm |r_j|/(2j+1); evenness removes half-integer j and the mean removes j = 0, so sigma = max(c/3, rho/5) is right. Graphs without a vertex of degree one: 4 triangles, 3 four-cycles, 6 graphs K4 minus an edge, K4; no others.
Triangle and four-cycle are traces, any choice of the two Hilbert-Schmidt factors is allowed (adjacent or opposite). K4 minus an edge: the hub multiplies pointwise two kernels, so its sup norm is needed; the L^2 norm would be false (planted, detected). K4: each edge lies in 8 of 16 spanning trees, exponent 8 x 2/16 = 1.

**Lemma 2: certified.** After the cut, a plaquette (v - e_j; i,j) survives only if v_j >= 1, and then it was integrated earlier; if v_j = 0 it is lost. So when v is reached the surviving plaquettes on the links (v,i) are based at v, and the other two links belong to sites of larger coordinate sum. The bound of Lemma 1 is uniform in M and all factors are >= 0.
A plaquette survives (L-1)^2 L^2 of the L^4 cuts, so the exponent is (1 - 1/L)^2; g^q <= g needs only sup g <= 1.

**Lemma 3 (a): certified.** N_0 and N_1 exhaust the neighbours, and 6|E(gamma)| = sum of incidences >= 4|gamma| + 4|N_0| + |N_1|. l(p) is outside E(gamma), so no plaquette of gamma contains it, and p in J is alone on l(p) and outside every closed set. Hence the core is gamma plus the core of w', and gamma is a component with the labels (H,I).
The good event is, for given w', an intersection of decreasing events of the independent set J, so Harris gives a lower bound; x -> (1-pi)^x is convex, so Jensen also gives a lower bound. l(p) is touched by w' with probability at most h + m_p pi, the h part by the monotonicity in Q. n_p + m_p <= 5 since plaquettes of N_0 do not contain l(p).
The ratio W_t(Lambda)/W_t(Lambda without the plaquettes at e) is a sum of correlations with coefficients >= 0, so it increases with the set; the bound h passes to all subsets and may be used once for each link of gamma. The maximum of the linear function is at |N_0| = 2|gamma| or |N_1| = 8|gamma|, which gives C.
**(b): certified.** 15 pairs, 3h pi^2 because w_H and the marks of q_1, q_2 are independent as far as needed, and 5^3 pi^5.

**Lemma 4: certified.** Convexity in log t, equivalence of plaquettes on cubes, factor 1/2 x 6: right. The transfer operator in each direction is D^(1/2) K D^(1/2), with K the gauge projection times factors with eigenvalues 1 and t >= 0; double links at side 2 change nothing. So sides may be lowered from L to 2, 2, 3 for L >= 3.
Tr M^L <= 2^25 lambda_max^L since the weights are >= 0. Lower bound: when (v,1) is removed, the three cubes at v are still complete if v_2, v_3, v_4 are not last; for direction 2 the cube {2,3,4}; different cubes give different pairs of faces.

**Expansion: certified.** z(gamma) is a sum over the splittings H + I, covered by Lemma 3. The added sets of activity 0 satisfy the condition with a = 2A because a plaquette has four links. Tail: (96 + 96) T^4 x 2A e^(-dT) = 384 A T^4 e^(-dT) = 1.8034 x 10^-8.

**Smaller b: certified.** All monotonicity claims hold (R7 gives a proof of the quoted one). The widening for int |f_i| chi_1 is right because int |chi_1| <= 1 and |f_i(b) - f_i(b')| <= cosh(b')/c(b_a) - cosh(b_a)/c(b') on an interval [b_a, b'].

**The two programs.** Both verify the inequalities the proof needs, with correct rounding directions: lower bounds for the means in rho^2 and sup, upper bounds elsewhere; the ratio bound for the eigenvalue uses positive arithmetic (A), or an error bound that is far below the margin 5 x 10^-7 (B). Only R3 is weaker than the text.

**Lean.** `gap_of_two_cubes` has exactly the hypothesis D(L) <= 1/46 and the conclusion quoted, with b = beta for SU(2) in its defining representation.

## 4. A better gap from the same numbers (optional, proved here)

The Lean corollary gives 1.7 x 10^-7 per lattice unit. Since C1 to C8 hold for every side T >= 65536 with the same parameters (R4, and T^4 e^(-dT) decreases for T > 4000), one may add
> **Corollary.** For 0 <= b <= 0.515 and every integer T >= 65536, on the spatial cube of side 2T: log(x_1/x_2) >= d - log(1.01 x 384 A T^4)/T >= 2.7 x 10^-4, and the bound tends to d = 10^-3.
> Proof. Let s_n be the sum over i >= 2 of (x_i/x_1)^n. Then P(T) = 2 log(1 + s_T) - log(1 + s_2T) >= log(1 + s_T), as s_2T <= s_T. So (x_2/x_1)^T <= s_T <= e^(D(T)) - 1 <= 1.01 x 384 A T^4 e^(-dT). The bound increases with T. QED

This covers every even side from 131072, not only T times a power of 2. [BH] Cor. 34 has 6.5 x 10^-7 up to 0.3626.

## 5. Tests (programs in this folder, log in results.log, re-run with run_ref.sh)

| Test | Result |
|---|---|
| third_check.py: C2 to C9 from the text only; all 728 types, own list of graphs, midpoint rule with error bound, interval arithmetic; C2, C5, C6 also at 2T | PASS. C2 0.034151, C4 ratio 1.00342 (tightest type: six half-integer edges), C5 0.289439, C6 0.037458, C7 0.073711, C8 1.8034e-8, [0.23, 0.515] covered by 17 intervals. Nine planted wrong inputs rejected, among them b = 0.517 and T = 65000 |
| cw223.c: own code for the slice 2 x 2 x 3 | lambda_max <= 1.137899497492 |
| eigen_small.py, slice 2 x 2 x 2 by listing all 2^24 plaquette sets | 1.160016222826; z2_layer.c gives an upper bound 1.160016222827 |
| same, 3D tori 2x2x2 and 2x2x3 by listing all even sets | trace formula agrees to 1e-15 |
| same, 4D torus 2x2x2x3 as Tr M(2,2,2)^3 and as Tr M(2,2,3)^2 | 1.61780978263 both, relative difference 2e-14. This tests the 2^25 matrix itself |
| same, order of W^(1/volume) used in Lemma 4 | decreasing, and above the lower bound |
| lemma3_full.c: all configurations on three pieces of Z^4 (22, 20 and 24 plaquettes: a link with all six plaquettes; a 2x2x1 block; the whole 2-skeleton of the 4-cube with 38134 polymers), three (X,Y) | no violation of (a), of the count, or of (b). C needed 1.057, C of the lemma 1.121 at the certificate's (X,Y). Planted C = 1 + Y violated |
| z2_touch.c: touching probability at t = 0.29 | 0.0080(1) for L = 3, 4, 6, against h = 0.0347 |
| su2_tests.py: Lemma 1 with exact integrals (120-element group, 574 cases) | bounds hold, equality for triangle and four-cycle; planted c/4 violated |
| same, Lemmas 1 and 2 with the real f_h, f_i (Monte Carlo) | all types <= 0.93 of the bound; open 2^4 cell with 24 plaquettes 0.16 of the bound; planted kappa_h violated |

## 6. Prior art (seven searches, five papers opened: 2505.16585, 2509.04688, 2510.22788, 2606.19362, 2611.39042; the rest as quoted there or in search results; not exhaustive)

b = 4/g^2 throughout. The action N beta sum Re Tr U_p of the probability papers gives b = 4 beta for SU(2).

| Source | What is proved | Range for SU(2), d = 4 |
|---|---|---|
| Osterwalder-Seiler 1978, Seiler's book (originals not read; as quoted by later papers) | area law and exponential decay at small coupling | no number given |
| Shen-Zhu-Zhu, arXiv 2204.12737 | unique infinite-volume state, exponential decay: beta < 1/(16(d-1)) = 1/48 | b < 1/12 = 0.083 |
| Cao-Nissim-Sheffield, arXiv 2509.04688 | area law: beta < 1/(8(d-1)) = 1/24 | b < 1/6 = 0.167 |
| Cao-Nissim-Sheffield, arXiv 2505.16585 | area law for U(N), beta_0(d) not explicit | none |
| Nissim, arXiv 2510.22788 | decay for U(N), beta below a small constant | none |
| Shen, arXiv 2611.39042 (Nov 2026) | decay with beta_12, beta_34 arbitrary, the others small, constant not explicit | none for equal couplings |
| Adhikari-Cao, arXiv 2202.10375 | decay for finite groups at weak coupling | not SU(2) |
| Chatterjee 2021 (as quoted in 2509.04688) | a strong form of mass gap implies area law; conditional | none |
| Faizal-Shabir, arXiv 2606.19362 | expansion with constants not evaluated | none |
| [BH] v4, not peer reviewed | lattice gap on large cubes: 0.36092 (Thm. 22), 0.3626 (Prop. 41, Cor. 34); the box criterion with 1/4097 | 0.3626 |
| [BH], conditional | first strip reduced to Cor. A8, which is open | 0.600203, not proved |

[BH] uses beta_W = 4/g^2 with weight exp(beta_W cos t), the same as b. So **nothing above 0.3626 was found**, and Theorem 1 goes beyond all of these. It is a finite-box test and a lattice gap on cubes; it does not state an area law or a unique infinite-volume state, so it does not contain the theorems of Shen-Zhu-Zhu or Cao-Nissim-Sheffield. Suggested text for section 0, after "The best range we had seen proved is 0.3626 ([BH] Prop. 41, Cor. 34).":
> In the same normalisation, Shen, Zhu and Zhu (arXiv 2204.12737) prove uniqueness and exponential decay for b < 1/12, and Cao, Nissim and Sheffield (arXiv 2509.04688) the area law for b < 1/6; these are other statements. A limited search found no larger proved range.

## 7. Not checked

The Monte Carlo numbers of section 1; the remark on Kazakov-Zheng; the table "What would extend it"; the count of rungs; the quoted theorems themselves (Kotecky-Preiss, Griffiths-Kelly-Sherman, Harris, Collatz-Wielandt); a complete run of the authors' programs (done elsewhere). The inner proofs of [BH] were not refereed.
