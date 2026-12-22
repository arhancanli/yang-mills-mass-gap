# The coupling derivative of one source blocking step

22 Dec 2026 14:24 (+0400). Status: PAPER PROOF, NOT REFEREED. Relative to OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026 (cym.txt, cited [p.N]): its constructions and its displayed estimates
at REAL vacuum are taken as given, not checked. Closes the "remaining dependence" of ../ML2_PROOF.md, Revision 1, item 1 (referee1/REPORT.md, R1(d)). No novelty claim.

## 0. Result

**Theorem D.** Let m be a level, R an admitted period, z real in the coupling band, x = (E,K) real with ||x|| <= 1/4, eps real with |eps| <= 1/2. Let Phi_m(z,x,eps; c,Rem) be the list of all labelled outputs of the source step
(regular remainders, forced remainders divided by kappa_c, generated coordinates), after the factor L^D, normed by the absolute sum over labels at the root, at every exponent of the text's finite list. Then label by label Phi_m is C^1 in z and

  sum over output labels of || d/dz Phi_m || <= (p_m / bh_m) L_m^D ( |c| + |Rem| ),                                                              (0.1)

uniformly in R, N, z, x, eps. p_m is a post-L power as in (12.2): C_L (1 + r + varpi + Upsilon)^C, C depending on the family. The same holds for every partial sum, in particular over R-small labels. In x and eps:
 || Phi_m(z_1,x_1,eps_1) - Phi_m(z_2,x_2,eps_2) || <= Lam_m ( ||x_1 - x_2|| + |z_1 - z_2| + |eps_1 - eps_2| ) ( |c| + |Rem| ),   Lam_m = 2 p_m L_m^D.       (0.2)

| Question | Answer |
|---|---|
| Is the statement needed by ML2 proved? | Yes, relative to the displayed real-vacuum estimates and to condition S'' (section 2). Pages 342-344 are not used |
| Constant | worse than the 1/r_m of the text's prose (a power p_m L_m^D is lost), which is harmless: (4.2) of ML2 keeps its form (section 5) |
| Theorems 1, 3, 5 of ML2 | follow with Lemma 3.2 replaced by (0.2) |
| Weakest bound that would do | section 6: any Hoelder bound with constant up to exp(X^{1/2}), or a logarithmic modulus of power > D + h |

**Why it is true.** In the coordinate x = a - a-bar (not Z = x/g) the coupling enters one step only as a number multiplying real local functions in exponents, and as powers of z. Every threshold, window, mean, covariance, path and predicate is
independent of z. So d/dz inserts one local action term into one constituent; the constituent's own exponential pays for it, at cost 1/z times a power of the size. *What does the work:* the text's gas estimates bound absolute values of integrands, so they
bear the insertion. *What must not be used:* cancellations. The sharp contraction (21.10) and the coordinate error epsilon come from cancellations and are lost here; ML2 can afford it, because at level m the coupling difference is exp(-c R X_m/bh_m) and
beats every power of X_m = 1/a_{m-1}. *Extremal case:* one long label near the anchor, with size-many constituents each differentiated. *Units:* z has the unit of beta; d/dz costs 1/bh_m = g^2.

## 1. The exact statement needed, and where it is used

ML2 compares the normalisations of one family at periods R <= R' from one bare coupling. Prop. 2.1 there writes an R-small output label as one function Phi(z, x^s, eps; c, Rem^s) for both periods. The arguments differ: z_m against z'_m, x^s against the
transplant x'', eps against eps'. **Needed (N):** at ONE period, for real z_1, z_2 in the band (couplings of two admitted trajectories, |z_1 - z_2| <= 2.62 U_m), real vacuum inputs in the 1/4 ball, |eps| <= 1/2 and every fixed finite family of weight
<= D, the sums over R-small output labels change by at most H_m |z_1 - z_2| (|c| + |Rem|) with H_m <= K X_m^h for some fixed h, uniformly in N and the period.
Used in: Lemma 3.2 -> Lemma 3.3 (the terms |z_m - z'_m|/r_m in g_m) -> Theorem 1 -> Theorem 3 (steps 1, 2) and Theorem 5. Not used in Theorem 2 (first proof) or Theorem 4. The remark "second route" after Theorem 2 still rests on pp. 342-344.

## 2. The coupling in one step

Fixed data, coupling-free: "The threshold neighborhoods and hard tests are fixed by numerical parameters while beta varies within the chosen band" [p.39]; "All data in the following list are independent of beta" (all linear kernels) [p.39]; the arrays r_2, r_3, r_4
and alpha [p.42-43]; the affine rows (10.15), hence L, f, A = P L*L P + I - P, j = P L*f, the windows, C = (R_0 + R_0*)/2, a-bar = -R_0* j [(10.18)-(10.19), p.119-124]; frozen logarithms (10.16), cut at c t; the tag law [p.134]; likelihoods; the
partition (10.10), cut at delta_fine t and W_0 t [p.115]. The profiles chi_chart, chi_hard, chi_out are functions of a and b at scales t, r_out [p.139]. chi_int and chi_rare are written with |Z| against delta_L varpi_*, varpi_* = t/g, that is |x| against
delta_L t: coupling-free in x (same convention [p.211]). Labels, supports, classifications do not depend on z or on amplitudes [p.147, 232, 239].
Notation: u = the real coupling z, g = u^{-1/2}, Z = u^{1/2} x. For a component Gamma: d = number of Gaussian coordinates <= C_L r^4 size(Gamma) [p.154], n_F = number of frozen links <= C_L r^4 per seed [p.213].

| Constituent [p.] | Formula in x (everything except u is coupling-free) | Real bound used | d/du |
|---|---|---|---|
| T1 Gaussian marginal [135, 146] | (u/2pi)^{d/2} (det C_G)^{-1/2} exp(-u x^t C_G^{-1} x/2) | probability law | (1/u)(d/2 - Z^t C_G^{-1} Z/2) times it |
| T2 required product B [137] | u^{n_F dim G/2} exp(-u Q_B) x (coupling-free factor); Q_B = rows (10.9) minus affine squares plus half of \|L a-bar + f\|^2 | (11.5): e^{-c varpi_*^2 m} | (n_F dim G/(2u) - Q_B) B, with \|Q_B\| <= C_L(1+r)^C m on the charts of item (4) [p.137] |
| T3 classical optional factor (rows, C_3, C_4, base tails) [138-144] | e^{-uF_c - F_u} - 1 | weight omega = bound of \|uF_c\| + \|F_u\| [p.149, (12.3)] | -F_c e^{-uF_c-F_u}, size <= (C/u) omega |
| T4 unscaled factors: C_2, Haar ratio, local logarithms, determinant chains, background complements, E terms (11.6), K, all source factors (21.9), (21.16) | no u | table [p.149], (21.16) | 0 |
| T5 ratio factor [127] | e^{u q(x)} - 1; j_res Z = -u(A a-bar + j)x, quadratic part u x^t(C^{-1}-A)x/2 | \|u q\| <= b P(Z), (10.25), (10.27) | q e^{uq}, size <= (1/u) b P e^{bP} |
| T6 scalar (11.3) | outside all components; the source is read relative to it [p.229, 247] | - | - |

T1-T5 are all constituents of a component [p.137-148]. For T2: the rows are bounded functions on the compact group with summable kernels, charts bound a, |a-bar| <= C_L t (10.20), and there are C_L(1+r)^4 m anchors.
The V-derivatives through order k are taken at held U or at fixed x (= fixed Z, since g does not depend on V); they act on the coupling-free functions, so each row keeps its form, with the derivative costs (12.7), (12.8), (12.3), (10.25) [p.151-155].

**Condition S''** (added to S'). The step hypotheses hold with every constituent weight doubled, the support exponents raised by a fixed number of units and the powers in p raised, on a band enlarged by a fixed factor. This is a finite list of the kind allowed on
[p.196, 211-212 ("absolute reserves also at twice the inherited caps"), 215]; the text does not assert this particular list. In most places nothing is needed: vacuum hits are g^{1-o(1)} against the required 1/(C r^4).

## 3. Proof of Theorem D: route (b), real differentiation

**Lemma M (positive majorants).** Let S(u) = sum_T a_T prod_{g in T} Phi_g(u), and let Maj be the power series with coefficients |a_T| in nonnegative weights. If |Phi_g| <= w_g and |Phi_g'| <= v_g, then for every s > 0
 sum_T |a_T| |(prod Phi_g)'| <= s^{-1} Maj(w + s v).                                                                                (3.1)
Proof. prod(w + s v) >= s sum_g v_g prod_{others} w, all terms being nonnegative. QED. It applies to norms that are multiplicative up to the costs the text already charges ((21.20), p.156).

**Step 1 (component integrals).** By the table, at fixed V (and with U held as in (12.6)),
 d/du u_G = int d(tags) dU_F E_u[ { (d + n_F dim G)/(2u) - Z^t C_G^{-1} Z/(2u) } prod Phi  +  sum_g Phi_g' prod_{others} Phi ].                              (3.2)
(The n_F part of the T2 derivative is written in the bracket, so Phi_g' for B is -Q_B B.) The first bracket is a polynomial factor <= (1/u) C_L (1+r)^C size(G) (1+|Z|^2); it goes into F_der of (12.5), which is defined to contain "any remaining polynomial factors" [p.152]. A T3 term keeps its weight, times C/u. A T5 term: with X = b^{1/2},
b P e^{bP} <= C X e^{2XP}, which is the integrand bound used to prove (10.27) [p.128-129]. A T2 term costs C_L(1+r)^C m, absorbed in the seed exponential like the loss (12.8) [p.155]. There are at most C size(G) terms. V-derivatives: the same, with (12.7),
(12.8) and at most k further differentiated factors. The integrand is dominated locally uniformly in (u,V) as on [p.154], so differentiation under the integral is allowed and commutes with the V-derivatives. Hence d/du u_G and d/du d_G
obey (12.9) with one more factor (1/u) C_L(1+r+varpi+Upsilon)^C size(G)^C. The size polynomial is absorbed by the support reserve and the seed energy [p.156], the rest is one p per component. This holds with or without source occurrences; the source weights
(21.16) are untouched, and the terms (21.15) are included: only the absolute bound is used for them.
**Step 2 (connected sums).** Let W_G be the majorants of (12.9), (21.19), at the raised exponent. Step 1: |u_G|, |d_G| <= W_G and |d/du| <= (p/u) W_G. The logarithm (12.14) and the omitted-cluster mergers [p.159-160, 236-238] are sums as in Lemma M with
coupling-free coefficients (Ursell functions, factorials). Take s = u/p: w + s v <= 2W. The unmarked hits (12.13) stay below (12.11) after doubling, so the source-rooted majorants stay <= p Theta. Every d/du of a label is therefore bounded by (p/u) times a
number whose rooted sum is <= p Theta. Forced labels keep their seed factor and so pay kappa_c^{-1}.
**Step 3 (resets and attachments).** The vacuum identities act on the marker-free part; the factors they leave multiply the source and are merged into forced labels [p.237]. Each is e^{v} - 1 with v one of:
 (i) indicator moves of the first two cumulant orders, of path conversions and of the C'_{3,4} terms: v = u^q kappa(V), q in {-1,0,1,2}, kappa coupling-free, since the polynomials (14.3) have vertices u^{0,1} and pairings C/u [p.168-169], and all later operations are
 linear and coupling-free and treat "beta^r, r = 0,1,2, separately" [p.180-184]; hits <= p g before any cancellation [p.169-170, 181, 183]; so |v'| <= 2|v|/u;
 (ii) profile-removal errors and path tails: tail integrals as in Step 1, or u^q kappa; hits <= g^{-C} p e^{-c varpi^2/(1+r)^C}, C_L e^{-cr} times powers [p.168, 170];
 (iii) indicator moves of remaining regular terms F_i, of constants F_i(1) and of clovers with B_i [p.186-187]: linear coupling-free functionals of F_i. F_i is a logarithm label minus its orders zeta, zeta^2, or a term (i), (ii). By Step 2, absolute hits
 are <= p g and those of the derivative <= p g/u, with no use of (13.1) or (14.5); the clover cost |B_i|(t')^2 is <= C_J times the norm of F_i [p.187];
 (iv) terms with alpha + eps: base reset, clipping, response clover minus atom, C'_{3,4} change [p.187-189]: coupling-free at fixed eps, hits <= C_L(1+r)^C (t')^2 for |eps| <= 1.
All hits are o(1), also doubled. Lemma M with s = u/p gives again (p/u) p Theta. The extraction (21.21) is linear and coupling-free (Jet, rep, (t')^l), bounded by (21.2), (21.3) [p.223-224, 238]; its corrections are merged in the same way. With Theta proportional to
|c| + |Rem| (linearity at a singleton [p.239]) and the factor L^D this is (0.1). The column B_tri D c of the canonical label is coupling-free. QED (0.1)
**Step 4 (x and eps).** In direction (E.,K.) of norm n the factor derivatives are -chi E. e^{-chi E} and K., so v_g = C||E._i||, ||K._g||. For ||x|| <= 1/4 and s = 3/(4n) the weights w + s v are those of an input of norm <= 1: apply the real bounds and (3.1). This gives
(4/3) n p Theta. For eps use s = 1/2 in (iv). Integrate along segments. Then (0.2), since p/u + 4/3 + 2 is absorbed in one p. No complex vacuum input is used, so R1(b) of the referee report is not needed either. QED

No period or number of labels away from the root enters any majorant. Exactness of the representation is used at real couplings only.

## 4. The same result by route (a), holomorphy on a disk (independent check)

Take |z - u_0| < rho_m := bh_m/(1+r)^3 and u = Re z. In the table: T1 has modulus (|z|/u)^{d/2} times the real law at u, since the exponent is linear in z; T2 has modulus (|z|/u)^{n_F dim G/2} |B(u)|, the energy being real; T3: |e^{-zF}-1| <= (|z|/u) omega e^{2 omega};
T5: |zq| <= (|z|/u) b P <= 2bP; (i): |z|^q. With |z|/u <= exp(rho^2/(2u^2)) the dimension cost is exp( C_L r^4 (1+r)^{-6} size ) <= e^{size}: one unit of the support reserve. So all absolute bounds hold on the disk with doubled weights. The label formulas are holomorphic by
dominated convergence, and Cauchy at fixed V gives p (1+r)^3/bh_m, i.e. (0.1). This is the text's own cost (19.1) [p.213] on a smaller disk. The harder part of pp. 342-344 (keeping the leading matrix and the contraction (21.27) on the disk) is not needed.

## 5. Theorems 1, 3 and 5 of ML2 with the new constant

**Lemma 3.2'** is (0.2). **Lemma 3.3'.** Put Om_m = Delta_m + |z_m - z'_m| + |e_m^R - e_m^{R'}| and g_m := 4 C_m (1+K_m) ( Lam_m Om_m + lambda_m e^{-a D*_m} ). Then the three conclusions of Lemma 3.3 hold unchanged.
Proof. As there, with Rem = Yc, |Rem| <= K_m |c|:
 |[(C+QY)_1 - (C+QY)_2]^s c| <= q_m y_m |c| + Lam_m (1+K_m) Om_m |c|,   |(D_1 - D_2)c| <= ( eta_m y_m + Lam_m (1+K_m) Om_m + 2 lambda_m (1+K_m) e^{-aD*_m} ) |c|.
Insert in the identity for (Y'_1 - Y'_2)^s: the y-terms give 2C_m(q_m + K_{m-1} eta_m) y_m <= (1/3)(K_{m-1}/K_m) y_m by (1.3). After division by K_{m-1} >= 1 the rest is <= 4C_m(1+K_m)(Lam_m Om_m + lambda_m e^{-aD*_m}).
delta_m = (D_1 - D_2)D_2^{-1}: factor 2C_m, and 2C_m eta_m K_m <= 1. QED
**Theorem 1.** By (4.1) the difference is <= K sum_j j X_j^{D+1} g_j. Om_j <= 7U_j + theta_j [ML2 section 4]; C_j(1+K_j) <= K X_j (22.1), L_j^D <= K X_j [p.22], p_j <= K bh_j <= K X_j (S'), so the vacuum part of g_j is <= K X_j^3 (U_j + theta_j).
With U_j <= 3 sum_{i>j} i theta_i, theta_i <= K bh_i exp(-R X_i/(K bh_i)) and X_i >= 3^{i-j} X_j, the sum is <= K sum_i i^2 X_i^{D+5} exp(-R X_i/(K bh_i)): formula (4.2) as printed, with another K. Theorem 1 follows, and Theorems 3 and 5 use only Theorem 1. QED

## 6. The weakest bound that would still be enough

Suppose instead of (0.2) one had, for the coupling argument, only H_m sigma(|z_1 - z_2|)(|c| + |Rem|). The proof of Theorem 1 needs exactly
 sum_m m X_m^{D+o(1)} H_m sigma( K exp(-R X_m/(K bh_m)) ) -> 0 as R -> infinity                                                         (6.1)
(condition number of P_{m-1} times g_m; U_m <= K exp(-R X_m/(K bh_m))). So each of these suffices:
 (W1) Hoelder: sigma(s) = s^alpha, any fixed alpha > 0, with H_m <= K exp(X_m^{1/2}): any power of the coupling, of L_m and of 1/a_m may be lost.
 (W2) logarithmic: sigma(s) = (log 1/s)^{-q}, H_m <= K X_m^h, with q > D + h.
Continuity without a rate, or (W2) with q < D, does not suffice for this proof: the coordinate map expands by X_m^D (planted case in section 8). This is a limit of the method, not a counterexample to Theorem 1.

## 7. Two consequences, and what remains taken from the text

**Vacuum step (z-part), same argument.** With the auxiliary circle |zeta| = R_g of (14.1) Lemma M gives p g^3/u for the derivative of orders >= 3 (14.2); terms with an E keep it: p delta/u; the low orders are u^q times small coupling-free terms (15.2), (14.5). So the
remaining regular family has sum ||d/dz F_i|| <= (p/bh)(delta + g^3), hence |d/dz eps_kin| <= p bh_m^{-11/10} and ||d/dz of the normalised output|| <= p/bh_m at real z and ||x|| <= 1/4. After delay these are below the constants a_m/r_m and 1/(4r_m) used in Theorem 17.4 [p.201].
So the z-disk of pp. 212-215 is not needed for these two constants either. (The startup map [p.341] is not treated here; it is not needed at a common bare coupling. The contraction 1/3 in x is not treated.)

**Still taken from the text.** (1) The real estimates (10.17)-(10.27), (11.5), (12.3)-(12.14), (14.1)-(14.3), (15.2), (21.2), (21.3), (21.11), (21.13), (21.16)-(21.21), as bounds of absolute integrands and absolute label sums, which is how they are displayed:
(12.5) bounds E|...|, (12.9) is a product of weights, (12.11)-(12.12) and (21.18) are sums of nonnegative weights. Not refereed by us. (2) Condition S''. (3) The formulas (7.4), (10.9), (10.15)-(10.19), (10.24), (11.2)-(11.6), as the complete list of places where the
coupling enters. Found: no displayed estimate is missing; what the text left in prose is derived in sections 3 and 4.

**Where a referee should press.** (a) Table, T2: that |Q_B| <= C_L(1+r)^C m on the chart support, including the affine squares and the first term of (11.2). (b) Step 3(i): that after pairing every low-order term is u^q times a coupling-free germ; it uses that C and a-bar are
coupling-free. (c) Step 3(iii): that the hits p g without cancellation are enough for (12.11) with the clover costs. (d) That chi_int, chi_rare and chi_out are fixed in x: a convention of the text [p.39, 139, 211], not a result. With thresholds fixed in Z the formula (3.2) is false (planted case, section 8).

## 8. Checks run

check_derivative.py (one program, floating point and 80 digits, 11 s; a sanity check, not a proof), log check_derivative.log. A: a two-link component with a cubic factor each, a ratio factor and smooth cut-offs fixed in x: (3.2) agrees with a difference quotient to 2e-6 and the
absolute bound holds at u = 40, 60, 100, 200. Planted: cut-offs moving with g give an error of 170 per cent or more; "derivative <= |signed value|/u" fails in 3 of 4 cases, so cancellations cannot be carried through d/dz. B: random recursions with D = 4 and coupling constant
bh^2 L^D: |A_N - 1| = 4e-6, 2e-41 at R = 200, 800, stable from N = 4 to 13; Hoelder 1/4: 4e-3, 2e-7, 1e-42 at R = 200, 800, 3200; logarithmic with q = 9: 2e-8, 3e-14, 1e-19. Planted, q = 1 < D: 0.1, 79, 6e4, 4e7 at N = 4, 7, 10, 13 for every R. No check touches the gas estimates.

## 9. Pages read

41-47, 119-128, 133-162, 166-173, 178-189, 201, 211-217, 218-224, 227-247, 340-346 in full or nearly; 39, 114-118, 129-132, 190, 196 in part. Not read for this file: 163-165, 174-177, 225-226, 248-268.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: one false bound, harmless (step 3 (iv): read t' + (t')^2 for (t')^2). Everything else certified relative to the text; ML2 Theorem 1 is now proved from displayed statements plus S, S', S'', ML1, P1.
Theorem 3 (uniqueness, q = 1) also needs the box test. Still used: the vacuum maps on the coupling disk through ML1 and Theorem 17.4 (bound displayed p.215, its proof is prose).
