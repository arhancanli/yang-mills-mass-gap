# Referee 1 on ZEROS.md (22 Dec 2026)

Scope: ZEROS.md; the parts of TOOLS.md, OBSERVABLE.md, FLOW.md, TWO_CUTOFFS.md it rests on, as statements. PROVED = proof here or in the lane text, checked by me. EXPECTED = physical argument. (UT) = the upper bound on the tension, below. Nobody has proved (UT).
C_0 = 3 pi^2/11, w* = pi/(4 C_0) = 0.2918. My programs are listed at the end. Not refereed by anyone: Propositions 1 and 2 below, which are mine.

## 0. Verdict
1. Lemma F is correct. It says nothing about Z_n alone on cubes.
2. **The kill is stronger than the document says in one geometry.** For long tubes the same bound holds for the ordinary partition function ALONE (Proposition 1). No twisted function is needed. So the hypothesis of FLOW Theorem 4, taken for all large slices on a region wider than w*, contradicts (UT).
3. For Z_n and Z_2n on cubes, which is what (Z_w) and Lemma C1 are about, the kill is EXPECTED, not proved. Verdict 1 ("is false if the string tension exists and scales") must be reworded: tension plus scaling on the real axis do not imply it. One also has to exclude an exact cancellation at complex b.
4. **No statement here is unconditional.** Even for the pair, "zeros exist" needs (UT). With what is known today (tension at most of order 1/b, from memory) Lemma F excludes no strip of any width.
5. Two factual errors, neither of which rescues the route: the list of hierarchical zeros is badly incomplete (section 5), and the one-tube zeros of section 3 item 1 disappear when the next term is kept (section 2.4).
6. The arithmetic is right. (Z_term) is a consistent weakening, but one normalisation is missing and its input (ii) is much stronger than the text suggests (section 6).

**(UT)**: there are eps > 0 and arbitrarily large b with tau(b) <= exp(-(2 C_0 - eps) b), where tau(b) = liminf_n -(1/n^2) log(1 - Z_n^tw/Z_n) on cubes, or tau(b) = liminf_w E_e(w;b)/w in Proposition 1.

## 1. Lemma F
**Statement and proof: correct.** Points checked.
- *(S').* A link integral vanishes unless an even number of half-integer plaquettes meet there, so the half-integer plaquettes form a mod-2 cycle S. The twist gives the sign (-1)^(S . stack). There are n^2 disjoint translates of the stack, and an odd S meets each of them, so |S| >= n^2. A polymer without odd cycles has the same activity in both functions.
  With the bound of tools/referee1/REPORT.md (b_0 = 1/500, c_1 = 1, alpha = 1/2) one gets explicitly |log(Z_n/Z_n^tw)| <= 6 n^4 e^(-n^2) for |b| <= 1/500.
- *Growth.* |Z^tw(b)| <= exp(6 n^4 |b|) and Z^tw(0) = 1. Borel-Caratheodory and three circles go through for the difference; A = max(C, 768 R/(1-u)) is more than enough.
- *Region.* Omega must be ONE simply connected domain free of zeros of both functions. It may have any shape, so the variable width w(x) of TOOLS Revision 1 is covered: a necessary condition is int_0^b pi dx/(2 w(x)) >= (2 C_0 - eps) b - O(log b).
- *Consequence (a)* omits a factor 1/log b coming from omega. Harmless, and removable (use the inradius of the image of the disc instead of Schwarz's lemma with R).
- *Consequence (b)* is right and can be sharpened: if the bound on the tension holds for all large n at one b, then for ALL large n, not only arbitrarily large n, the pair has a zero in the rectangle ending at b + w. It applies to (Z_w) as stated in TOOLS, since for fixed b the box n = m L^K tends to infinity with K.
- *Which tension.* It must be the flux (twist) tension. The Wilson-loop tension also works, by Tomboulis-Yaffe, W(C) <= 2 [ (1 - Z^tw/Z)/2 ]^(A_C/(L_mu L_nu)) (QUOTED, seen in arXiv 0808.3442 section 2, side ratios powers of 2, loop in the same torus). So a common zero-free region proves an area law with a rate.
- *Consequence (c)*: 0.233 and 0.195 are right.

**For Z_n alone on a cube Lemma F gives only this.** If Z_n is zero-free on a region wider than w* and (UT) holds, then Z_n^tw has zeros there for all large n. The same proof covers any two normalised combinations sum_k alpha_k Z(k), sum alpha_k = 1, of the 't Hooft twists whose difference contains an odd winding.
So at most one such combination can be zero-free there. Zeros of Z_n itself do not follow.

**Proposition 1 (tubes, Z alone). PROVED, given FLOW Lemma 3 (which I checked) and Vesentini's theorem.** Let w = (w_1,w_2,w_3) be a slice and Omega as in FLOW Lemma 3: simply connected, conjugation symmetric, containing [0,B]. Suppose that for every compact K in Omega, Z(m;w;z) has no zero on K for all large m.
Let E_e(b) = -log(||T_w(b) restricted to electric flux e|| / lambda_1(b)), with e_mu = 1. Then  **E_e(b) >= w_mu G_Omega(b,0)** for real b in Omega.
Proof. By Lemma 3, lambda_1(z) is simple, strictly dominant and nonvanishing on Omega. T_w(z) commutes with the centre transformation in direction mu, so M_e(z) = -log spr(T_e(z)/lambda_1(z)) is defined, superharmonic, and > 0 on Omega.
At z = 0: a gauge-invariant function odd under that transformation has, in every plane x_mu = const, an odd number of links with half-integer spin. So the sum of 2j over links is at least w_mu, and the kinetic factors 2 I_(2j+1)(z)/z = O(z^(2j)) give spr T_e(z) <= C |z|^(w_mu). Hence M_e >= w_mu log(1/|z|) - C.
The minimum principle for M_e - (w_mu - eps) G on an exhaustion gives the claim. QED
- Strip of half-width h: E_e(b)/w_mu >= log coth(pi b/(4h)) >= 2 exp(-pi b/(2h)). If the hypothesis holds for all large slices, tau(b) obeys the same bound, so (UT) forces h <= pi/(4 C_0 - 2 eps).
- FLOW Corollary 4(b) (zero-free image of a half-disc under a(b)) gives tau(b) >= c a(b): tension at least of the FIRST power of the mass scale, against the expected second power.
- Test in 2D SU(2), where E_e/w = log(I_1/I_2): strip h = 2.5 satisfies the hypothesis; ratio of the two sides 1.07, 1.20, 1.85, 5.87 at b = 0.1, 1, 3, 6.

## 2. Z_n alone on cubes: assumptions and loopholes
Assumptions used in section 3 item 2: (A1) tau > 0 and tau ~ Lambda(b)^2; (A2) this and the expansion of log Z_n continue to angles beyond 45 degrees with the same exponents; (A3) the growing term is not cancelled by neutral states; (A4) polynomial growth of log Z_n, which does follow from zero-freeness.
1. **Cancellation.** Write log Z_n = A + B, log Z_n^tw = A - B with B = (1/2) log(Z_n/Z_n^tw). The only loophole is A = -B + O(n^s) for all b in the sector, i.e. every zero sits in Z_n^tw. On the real axis A contains many terms larger than B (glueballs), so real-axis information cannot exclude it. PROVED impossible in tubes (Proposition 1).
   EXPECTED impossible on cubes: near 45 degrees |e^(-tau n^2)| is of order 1 and its phase runs through many turns as Re b moves; a phase shift by pi exchanges Z_n and Z_n^tw, so both have zeros at the same height. The hierarchical model shows this: counts 9 / 8 (n = 2^8) and 126 / 126 (n = 2^9) for untwisted / twisted.
2. **Unequal sides.** No way out. With bounded ratios the status is that of cubes; for long tubes the kill is proved. Making one side short (below 1/sqrt(tau)) makes that flux cheap on the real axis as well, and then the box test fails.
3. **Resolving sectors / summing over all twists.** The projection on flux 0 removes odd windings, and it escapes both Lemma F (as a single function) and Proposition 1 (flux sectors are no longer in the trace). **It does not allow a larger angle (EXPECTED): pairs give the same 45 degrees.** Reasons.
   (i) A pair has weight e^(-2 tau n^2), whose modulus passes 1 at the same line Re tau = 0; only the size of the exponent changes.
   (ii) A pair is not a removable resonance: seen with one direction as the compact one, the wound tube is a stable odd particle of a 2+1 dimensional theory with a Z_2 symmetry, and the neutral sector contains its exact two-particle states.
   (iii) In the dilute gas, Z_n = e^(A+B) and the projection is e^A cosh B, which has zeros at B = i pi/2 + i pi k, just below 45 degrees and tending to it. So projecting makes zeros easier, not harder.
   (iv) Exact cases (COMPUTED): 2D SU(2), first zero at 82.9 degrees in tau for the full sum and 88.7 for the neutral sum, both tending to 90 (= 45 in length). Hierarchical model: neutral sum 8 and 125 zeros in the document's window at n = 2^8, 2^9 (full: 9 and 126), lowest 0.2881, 0.2760, 0.2753 at n = 2^8, 2^9, 2^10.
   For two DIFFERENT combinations, for example neutral sum and full sum, Lemma F applies and the limit is proved, given (UT). For the fully neutral sum alone I have no theorem in any geometry.
4. **The one-tube formula of item 1 is not a zero locator.** 1 + K = 0 with K = 6 eta^-4 (s/2pi) e^(-s) reproduces 2.21/29.0, 3.35/36.1, 4.18/38.6. But K is a gas of tubes free to move in the transverse area, so the next term is about K^2/2 and the sum is e^K, which has no zeros: at the listed points 1 + K + K^2/2 = 1/2. Real zeros of such a gas need interactions or packing and lie at Re(tau n^2) = O(1).
   The 45-degree limit survives, since |tau n^2| -> infinity there; the individual zeros, "0.14 to 0.19 for every large n", and the prediction quoted again in section 5 do not follow from the formula. What supports them is the data plus the assumed continuum limit at complex size. The same objection applies to 1 + (8/pi) x K_1(x) = 0 for 2D O(4).
5. **45 degrees is an upper limit for the width, not its value.** A competing state with energy density of order Lambda^4 would give 90/4 = 22.5 degrees, Im b = 0.146; this is the 4D version of the document's own Gross-Neveu case (45 = 90/2 in 2D). I know no such state for SU(2), but "possible: yes" in the flux row of the table should read "not excluded by tubes".

## 3. Lemma C1 (OBSERVABLE) and FLOW Theorem 4
**C1 as written concerns Z_n and Z_2n on cubes. Lemma F does not refute it. EXPECTED false**, both in its zero-free part and in the bound |D_b(n)| <= M (1 + n|a|)^P, because the region Re(n a(b)) > R_1 reaches angles up to 90 degrees at every large n|a|.
**Proposition 2 (C1 for the pair). PROVED.** Assume C1's zero-free region for Z_n and Z_n^tw, and an area law log(Z_n/Z_n^tw) <= C n^4 e^(-c n^2) on the starting interval J (automatic if J lies in (0, 1/500]; otherwise an extra assumption, since a passing box test at J gives only e^(-cn)). Then tau(b) >= c' a(b) for small a(b).
Proof: the argument of OBSERVABLE Theorem 6(i) for log(Z_n/Z_n^tw) with n^2 in place of n gives log(Z_n/Z_n^tw) <= C n^s exp(-c n^2 (a(b) - (R_1+1)/n)); let n -> infinity. QED
- With C2 (a(beta_N) >= kappa a_N) this says tau(beta_N)/a_N^2 >= c/a_N: C1 for the pair together with C2 is possible only if the physical string tension is infinite. Under (UT) they are incompatible.
- Escape by another a(b)? One can choose a(b) ~ Lambda(b)^2, whose half-plane is the 45-degree sector. Then C1 may be true but C2 fails. So the pair C1 + C2 is what is closed, at the tiers above; C1 alone depends on a(b). Without C2 it still gives a lattice gap at every b.

**FLOW Theorem 4.**
- *One fixed slice w, b -> infinity*: no contradiction. For w << 1/sqrt(tau(b)) the flux energy in the small box is far larger than tau w, and Proposition 1 is a true but harmless inequality.
- *One fixed slice, moderate b*: dominance on Omega fails as soon as E_e(w;b)/w < G_Omega(b,0) at some real b in Omega. For a strip wider than w* this occurs once w is several times 1/sqrt(tau(b)) at a large enough b.
- *All slices w >= w(K)*, as the second half of Theorem 4 and Corollary (b) assume: incompatible with (UT) if the region is wider than w* at large b. PROVED for Z alone.
- Not affected: strips of width below w* (gap at every b with the non-sharp rate exp(-pi b/(2h))), Corollaries (c), (d) with discs of any fixed or slowly shrinking radius, inequalities (F) and (E), OBSERVABLE Theorems 5 and 5'. The routes to a LATTICE gap at every b by small discs stay open; what is lost is the physical rate from zeros of the bare torus functions.

## 4. Arithmetic
Correct. w <= w* = 0.2918 forces pi/(2w) >= 5.383 = 2 C_0, against the allowed (1 + D/4) C_0:
| D | allowed exponent | needed w | flux only |
|---|---|---|---|
| 1 | 3.365 | 0.467 (72 deg) | 0.233 |
| 2 | 4.038 | 0.389 (60 deg) | 0.195 |
| 4 | 5.383 | 0.292 (45 deg), equality, not enough | 0.146 |
| 6 | 6.729 | 0.233 (36 deg) | 0.117 |

So D > 4 strictly. TWO_CUTOFFS Theorem A has D < 2, hence exponent < 3/2 C_0, and does not come near.
**Improved action.** Logically consistent, since the 45-degree limit is a property of the scaling region and not of the action. It is not available within the published construction as cited in our files:
(i) D > 4 needs ALL operators of dimension 6 and of dimension 8 removed, leaving a^6; removing dimension 6 alone gives a^4, the equality case. (ii) The coefficients must be right to accuracy a^2 and better, i.e. exponentially precise in b. Perturbative improvement leaves a power of g^2 times a^2, so D stays 2.
(iii) The construction subtracts only the affine part of each local term; the best contraction we have is L^-2 (inversion). The new operators would have to be carried as extra couplings and matched at the terminal for both depths. (iv) Reflection positivity, used in TWO_CUTOFFS (answer 3) and in (P1) to (P3), is not available for the usual improved actions with larger loops (from memory).
(v) The tuned coefficients must be analytic functions of b on the whole complex strip, starting at Haar measure. None of these is supplied.
No cheaper geometry was found: the loss M^4 is the volume of the terminal box, and the cube test needs that box.

## 5. Numerical evidence
**Hierarchical model, own program** (weight multiplicities and FFT; zeros of the entire function Z_n counted by the argument principle, with poles of the normalised sum tracked through c_0). Window 1.90 <= Re b <= 2.16, 0.24 <= Im b <= 0.34:
| n | document: zeros, lowest | mine: zeros, lowest |
|---|---|---|
| 2^4 (one zero) | 1.07082 + 0.34497 i | 1.070821 + 0.344969 i |
| 2^6, 2^7 | 0, 0 | 0, 0 |
| 2^8 | 8, 0.2846 | 9, 0.2846 |
| 2^9 | 39, 0.2826 | **126, 0.2749** |
| 2^10 | "at least 27", 0.2901 | **about 2000 (1998 to 2010), 0.2734** |

- The counts 9 and 126 are the same for four contour steps from 8e-4 to 1e-5; a separate enumeration finds 9 and 124 distinct zeros. No zero with 0.02 < Im b < 0.27 at n = 2^9, 2^10, and none below 0.2725 at n = 2^11 in this window. The zeros 1.954704 + 0.274929 i (n = 2^9) and 1.955149 + 0.273443 i (n = 2^10) have winding number 1 in 40-digit arithmetic by a direct convolution.
- So "zeros sit at 0.283 to 0.290, prediction 0.287" is wrong as a list: the lowest height falls 0.2846, 0.2749, 0.2734, which is 42.9 degrees with the document's slope 2.74. The document's grid (0.0013) misses most zeros, and only the 2^10 line admits it. The conclusion ((Z_w) false in this model for w > 0.29) stands and becomes stronger: w > 0.2735.
- The number of zeros grows like n^4 (factors 14 and 16): a phase boundary in complex b, not a sparse finite-size family.
- One period higher (Re b 2.90 to 3.16) my counts at n >= 2^14 are not stable under contour refinement; I draw nothing from them.
- **Planted errors, all caught.** Tiling power 3 instead of 4: no zero near the n = 16 value, count 0 at n = 2^8 instead of 9. Moving power 3 instead of 4: the same; and winding 0 instead of 1 at both 40-digit zeros.
- Limits: the model has no glueball states winding the torus and no transverse motion of tubes, so it tests the statement "Re tau = 0 is the boundary" and not (A3). The d = 2 spin version was not repeated.

**4^4.** Own reanalysis of the three histogram files: 2.2041(19) + 0.1317(23) i, 2.2086(35) + 0.1342(33) i, third run not resolved (|Z| 0.8 noise units on the circle); joint 2.2048(23) + 0.1361(24) i, winding 1. Agrees with 2.204(3) + 0.137(4) i.
Own simulation, 305,000 sweeps at b = 2.20 (Creutz heat bath): |Z|/Z(Re b) at Im b = 0.05, 0.10: 0.4636(15), 0.0402(15), against 0.4643, 0.0395. It does not resolve the zero by itself. Mean at b = 0.5: 0.12387(7), strong coupling 0.12382. The value is 0.013 to 0.03 below the published ones; the document should say so. It is evidence at n sqrt(tau) near 2 only and does not bear on 45 degrees.
Not checked: the 2D O(4) table, the Gross-Neveu lines, values read from published plots.

## 6. (Z_term) and Lemma Z'
**Lemma Z' is correct after one repair.** |P_K(t)| <= P_K(Re t) since rho_K > 0; log P_K(0) = 0; the proof of Lemma Z applies with 6 n^4 R replaced by c M^4 and the starting disc |t| <= min(delta, t_0). A depends also on C.
**Missing normalisation.** If rho_K is the probability density, P_K(1,M) = 1 and D = 0 is empty. If it is the unnormalised marginal, P_K(1,M) = Z_n and (i) is false uniformly in K. One must set rho_K = e^(-E_K M^4) x (marginal of exp(b_K S)), with the same E_K for M and 2M; then 16 log P_K(1,M) - log P_K(1,2M) = D_(b_K)(M L^K). That such an E_K gives (i) for both boxes is part of what is unchecked.

**What the two unchecked bounds are.**
1. *(i), moment bounds.* int rho_K^(1+delta) dU <= e^(c M^4) and int rho_K^(-t_0) dU <= e^(c M^4), uniformly in K. The first asks for control of large fields at a power slightly above 1. The second is a lower bound on the density in the mean, including where all fields are large; upper bounds of the type "large fields are suppressed" do not give it.
   Repair: the second can be avoided in (i) by working in Re t > 0 and starting at a small t_1 > 0; log-convexity between t_1, 1 and 1 + delta gives log P_K(t_1) >= -c' M^4 from a lower bound on P_K(1). It is still needed for (ii) as stated.
2. *(ii), expansion at small t.* It needs log rho_K = sum of local terms with exponentially decaying range, bounded in sup norm over ALL fields, uniformly in K, the same terms for M and 2M up to e^(-c M). A power rho^t with t not an integer cannot be expanded from a representation of rho as a SUM over large-field regions.
   This is a statement that the blocked measure is Gibbsian with a good potential everywhere; blocked measures can fail to be so (van Enter, Fernandez, Sokal 1993, from memory). I would treat (ii) as an open lemma, not as a check.

**Size of M.** M* grows like exp(pi/(2 delta)) with delta in units of the path. For the Wilson test case with h = 2.3 this is exp(pi h/(2 delta_b)): about 3e5 at delta_b = 0.29 and 2e11 at 0.14, before constants. This is allowed, but runs at M = 6, 8 say nothing about zeros at M >= M*.
(Z_term) is not touched by the 45-degree limit: any positive delta serves. That is a correct and useful observation.

## 7. Texts to change
1. Verdict 1: "(Z_w) at the needed width is expected to be false (MODEL for cubes). PROVED, given (UT): for the pair {Z_n, Z_n^tw} on cubes, and for Z alone in the tube limit for all large slices." Verdict 4: "closed" with the same tiers.
2. State (UT) as unproved, define the tension, and add the 1/log b in (a).
3. Section 2, hierarchical bullets, and verdict 3: replace counts and heights by the table above.
4. Section 3 item 1 and the last bullet of section 5: withdraw the one-tube zeros as predictions.
5. Table of section 5, flux row: "not excluded by tubes". 6. Lemma Z': add E_K; call (ii) open.

Files here: ref_mk.py/.log, ref_mk_b.py/.log, ref_mk_c.py/.log (hierarchical model), ref_misc.py/.log (arithmetic, formulas, joint 4^4 zero; its last MK lines are unstable counts and are not used), ref_mc.c, ref_rw.py/.log (4^4). Floating point unless 40 digits is stated. Total about 8 minutes of machine time, more than the minute asked for.
