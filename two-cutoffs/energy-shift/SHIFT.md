# SHIFT: can an energy-shift bound lower the bar of the comparison of two lattice spacings?

Lane two-cutoffs/energy-shift, 22 Dec 2026 (+04). NOT REFEREED. "The text" = OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026, cited [p.N]; not checked by us. Grades: PROVED (here, in full), RELATIVE (to the text and to
../TWO_CUTOFFS.md, called TC), CHECKED (floating point, one program), MODEL (scaling argument). Nothing here bears on the lattice bound itself. No novelty claim: the tools are Jensen's inequality, the variational principle and standard concentration.

## 0. Answers

1. **Under the present hypotheses the bar does not go down.** 3/2 is the end of every argument that uses only what Theorem A uses: positive, reflection positive, local densities at the unit scale that differ by O(a^2) per cell (Theorem 4, PROVED by an example).
   In the example every lattice satisfies the length bound with X = a^(-1/2), the value 3/2 exactly, and the limit has two vacua. So R(lambda) <= c lambda^2 Vol is not a technical bound: it says that **no second vacuum lies within O(a^2) of free energy per cell**.
2. **With one more hypothesis it goes down**, and that hypothesis can be stated at ONE lattice spacing, the one where the length bound is used (Theorem 1). If the unit-scale law at depth K in the box M has a Poincare (spectral gap) constant >= c M^(-theta), then for smooth densities

   | theta | 4 | 3 | 2 | 1 | 0 |
   |---|---|---|---|---|---|
   | allowed limsup log X/(C_0 b) below 1 + 4/(4+theta) | 3/2 | 11/7 | **5/3** | 9/5 | **2** |
   | mean drop per doubling, SU(2), above 0.2575/(that) | 0.1717 | 0.1639 | **0.1545** | 0.1431 | **0.1288** |

   theta = 2 is the value of a massive free field with length M. theta = 0 is the coordinator's assumption R <= c lambda^2 Vol.
3. **In our setting one more piece is not in the text**: the signed large-field sums must be compared to first order with a remainder, not only in size (G in section 5). Until that is written, the table is a theorem about smooth positive densities, and Corollary B of TC stands as it is.
4. The value 3 (no volume factor per state) would need that a state of energy about 1/X carries a bounded amount of the a^2-term. True for free fields (CHECKED), false at a first-order point.
5. OpenAI's O(3) and O(4) texts use the additive volume bound and no argument of this kind (section 8).

## 1. Intuition

*Units.* a_0 = 1 is the scale of fixed coupling; a = a_K; delta = C a^D, D < 2, is the size per unit cell of the difference of the two actions (TC, sections 2 to 5); M and X in units of a_0; lattice length = X/a, so limsup log X_lattice/(C_0 b) = 1 + z for X = a^(-z).
*Why there should be a gain.* The a^2-term changes the vacuum energy by delta Vol, but the test sees only energy differences. A state of energy Delta cannot carry much more of the a^2-term than the vacuum: otherwise a small change of the coefficient would push it below the vacuum. That is the variational principle.
*Where it can fail.* It needs that the vacuum itself reacts smoothly, energy shift c lambda^2 Vol. At a first-order point the reaction is |lambda| Vol, and a second vacuum of excess energy delta Vol is invisible at depth K once delta M^4 >> 1, and degenerate in the limit.
*Extremal example.* Two vacua whose free energies differ by exactly the a^2-term. *Which hypothesis does the work:* the one that excludes it. *Limits:* delta = 0 gives equality; M^4 delta -> 0 gives back Theorem A.

## 2. The comparison with every average taken at one spacing

Box R = periodic box of R^4 unit cells, R = M or 2M. rho_K, rho_N > 0 densities, Z(R) their integrals, D = 16 log Z(M) - log Z(2M). Suppose log rho_N - log rho_K = delta sum_x o_x + const * R^4 with o_x translates of one function, |o_x| <= 1, of range r. Averages <.>_(K,R) are for rho_K.
(rho_K may vanish somewhere if rho_N does there too, as in Theorem 4.) Suppose rho_K comes from transfer operators: for each transverse torus w, T_w >= 0, trace class, positive kernel, largest eigenvalue 1 after normalisation, simple; t_K(s;w) = Tr T_w^s - 1; all four axes equivalent.

**Theorem 1. PROVED.** With E_K(M) = log < exp( delta sum_x (o_x - <o>_(K,M)) ) >_(K,M) >= 0,
   **D_N(M) <= D_K(M) + 16 E_K(M) + 256 delta M^4 tau_K**,   tau_K = max of t_K(M-r;w) over w in {M,2M}^3.
Proof. The constant cancels in D. Put L(R) = log Z_N/Z_K = log <exp(delta sum o)>_(K,R). Then L(M) = delta M^4 <o>_(K,M) + E_K(M), and Jensen gives L(2M) >= 16 delta M^4 <o>_(K,2M). So D_N - D_K = 16 L(M) - L(2M) <= 16 E_K(M) + 16 delta M^4 |<o>_(K,M) - <o>_(K,2M)|. Lemma 2 bounds the last factor by 16 tau_K. QED
Nothing is asked of depth N except positivity. No reflection positivity of an interpolation, no point outside the segment, no second derivative along a path is used.

**Lemma 2 (size of the box). PROVED.** |<o>_(K,M) - <o>_(K,2M)| <= 16 tau_K.
Proof. Double one side s at a time. With P the projection on the top vector and Q = T_w - P, <o>_s = (<Omega,Phi Omega> + Tr Q^(s-r) Phi)/(1 + t(s)), where the kernel of Phi is dominated by that of T_w^r, so ||Phi|| <= 1. Hence |<o>_s - <Omega,Phi Omega>| <= t(s-r) + t(s) <= 2 t(s-r).
The same with 2s. So one doubling costs <= 4 t(s-r;w), and there are four. QED

**What the length bound gives by itself.** tau_K <= poly * e^(-M/2X) for M >= X^(1+eps), so the last term of Theorem 1 is harmless. For E_K there is only the trivial E_K <= 2 delta M^4: this is the old exponent 3/2 (one-sided form). Splitting the box in blocks of size about X and treating them as black boxes gives E_K <= C M^4 X^4 delta^2, small under the same
condition M^4 delta -> 0: **exponential decay with length X, used as a black box, gives 3/2 again and nothing more.**
**Converse.** If D_K(M) and the last term are small and D_N(M) >= c, then E_K(M) >= c/16 - o(1). So a failure between 3/2 and 2 always shows at depth K as a large exponential moment of the a^2-density; when the variance is <= C M^4, as rare configurations of the whole box (a metastable vacuum).

**Lemma 3 (a Poincare inequality is enough). PROVED.** If rho Var(f) <= <|grad f|^2> for smooth f, F has mean 0, |grad F| <= b, and delta^2 b^2 <= rho, then log <e^(delta F)> <= (2/3) delta^2 b^2/rho.
Proof. Put G(s) = <e^(sF)> and apply the inequality to e^(sF/2): G(s)(1 - s^2 b^2/(4 rho)) <= G(s/2)^2. Iterate; 2^n log G(s/2^n) -> 0, and -log(1-x) <= 4x/3 for x <= 1/4. The sum over halvings is (8/3)(s^2 b^2/(4 rho)). QED
For F = sum_x (o_x - <o>) with |grad o_x| <= C, b^2 <= C' M^4. So rho >= c M^(-theta) gives **E_K(M) <= C delta^2 M^(4+theta)**, and E_K -> 0 for M = a^(-z), z < 2D/(4+theta). With M >= X^(1+eps) this is the table. (A log-Sobolev constant does the same.)

## 3. The operator form (the coordinator's version)

H self-adjoint, bounded below, compact resolvent; V symmetric, form-bounded by H with bound 0; H_l = H - lV; E_0(l) <= E_1(l) <= ... with multiplicity; Delta_k = E_k - E_0.
Hypothesis (R): for l in [0,delta] and 0 < |m| <= ell,   E_0(l) - m <V>_(0,l) - E_0(l+m) <= c m^2 Vol.

**Theorem 3. PROVED.** Under (R), for all k:  sqrt(Delta_k(0)) >= e^(-delta/ell) sqrt(Delta_k(delta)) - delta sqrt(c Vol), and the same with 0 and delta exchanged. Hence for 0 < eta < 1 the excitation sums t(s) = sum_(k>=1) e^(-s Delta_k) satisfy
   t_0(s) <= exp( c delta^2 Vol s/eta ) t_delta( (1-eta) e^(-2 delta/ell) s ).
Proof. (R) makes E_0 differentiable. E_k is Lipschitz in l, with E_k' = -<psi,V psi> at almost every l for a unit vector psi of its eigenspace. The variational principle for H_(l+m) with psi gives m(<V>_psi - <V>_0) <= Delta_k + c m^2 Vol for both signs of m. Best m: |Delta_k'| <= 2 sqrt(c Vol Delta_k) if that m is <= ell, else m = ell gives
|Delta_k'| <= 2 Delta_k/ell. With u = sqrt(Delta_k): |u'| <= sqrt(c Vol) + u/ell; integrate. For the sum use (A-B)^2 >= (1-eta)A^2 - (1/eta - 1)B^2 and Delta_k >= 0. QED
With s about M and Vol = M^3 the loss is exp(c delta^2 M^4/eta): **the volume factor stays, but delta becomes delta^2.** This is theta = 0. It is weaker than Theorem 1 in one respect: (R) needs l beyond both ends, so also beyond the continuum point.

**Averaging over lambda does not supply (R). PROVED.** Let F be convex on [-1,1], |F'| <= 1 (minus the energy per volume). Except for l in a set of measure <= 4/A in [-1/2,1/2], F(l+m) - F(l) - mF'(l) <= A m^2 for all |m| <= 1/2.
(The left side is <= |m| nu(I), I the interval from l to l+m, nu = dF', total mass <= 2; one-sided maximal functions have weak constant 1.) So the good estimate holds from *most* starting points of a path of order-one length. But the continuum point is one given point, the bare actions of spacing a_K all lie within O(a_K^2) of it,
and over a window of that width the average of F'' is only known to be O(a_K^(-2)), which is the old bound. In Theorem 4 the continuum point is the exceptional point. A better path or a better lambda cannot be chosen.

## 4. The obstruction

**Theorem 4 (3/2 is sharp for the properties used). PROVED.** There are densities mu_K on the periodic boxes of Z^4, K = 1, 2, ..., infinity, such that (i) each is a nearest-neighbour ferromagnet in a field: nonnegative, reflection positive in all axes for site and link planes, invariant under all lattice symmetries;
(ii) mu_K and mu_N differ by exp(sum_x o_x) with single-site |o_x| <= a_K^2; (iii) D_K(M) <= 40 e^(-M/X_K) for all M, with X_K = a_K^(-1/2), i.e. the value 3/2; (iv) D_N(M) -> 15 log 2 as N -> infinity, for every M.
Proof. Spins +-1, all equal (nearest-neighbour coupling infinite), field a_K^2: Z = 2 cosh(delta R^4), delta = a_K^2, D_K = 16 log(1 + e^(-2 delta M^4)) - log(1 + e^(-32 delta M^4)) <= 16 e^(-2y^4), y = M/X_K, and 2y^4 - y >= -0.38. At field 0, D = 16 log 2 - log 2. QED
*Consequences.* (a) No proof from (i), (ii) and the length bound can reach a number above 3/2 (with a^D: 1 + D/4). (b) Using several spacings and extrapolating in a^2 does not help: all D_K with comparable K are tiny here. (c) A product with any gapped reference family has the same properties, so a marginal coupling does not repair it.
(d) Here E_K(M) = delta M^4 tanh(delta M^4) - log cosh(delta M^4) -> log 2 while the variance of the sum, M^8/cosh^2(delta M^4), tends to 0 once delta M^4 >> log M: a bound on the *variance* at depth K is not enough, the exponential moment is. (e) With finite coupling (two-dimensional Ising, exact strips) the same is CHECKED: D_N stays at 3 log 2 = 2.079, E grows as delta^2 M^4 instead of delta^2 M^2.
The example is not a gauge theory. It bounds the method; it does not say that the Wilson theory behaves so. *No false claim at a first-order point:* there E_K is about log 2, c in (R) is at least (jump)/(2 delta), and Theorems 1 and 3 return the old bound.

**A second sharp example (value 2). PROVED up to the elementary torus sums, exponent CHECKED.** Massless free field plus delta phi^2/2: the length is delta^(-1/2) = 1/a, D_K is small for M >> 1/a, and the limit is massless with D_N unbounded. So for D = 2 the number 2 cannot be passed without excluding a massless limit as well.
**General rule (MODEL).** If the a^2-term acts at long distance like an operator of dimension d, then X = a^(-2/(4-d)) and the critical number is 1 + 2/(4-d): d = 0 (two vacua) 3/2; d = 1 (lowest dimension of a scalar field in a unitary scale-invariant theory) 5/3; d = 2 the value 2; d = 4 no limit. So with a unique vacuum in a uniform sense one expects 5/3; we have no proof.

## 5. Transfer to the construction: which formulation, which properties

| Formulation | Verdict |
|---|---|
| Interpolation of exact effective actions with reflection positivity along the path | Not available: the unit-scale marginal need not be reflection positive (TC, Lemma 7 (iv)), an interpolated signed gas need not even have Z > 0. Theorem 1 does not need it. |
| Path of actions on the fine lattice | Fails: the sum over (M/a)^4 cells has variance of that order from short distances, so E is large; the bulk part would have to be cancelled between M and 2M, which the inequality at 2M (Jensen) does not do. |
| **Box partition functions of the unit-scale densities, averages at depth K** | Works for smooth positive densities (Theorem 1). Also for the shapes n x (2n)^3 and (2n)^4: 2 log Z(half) - log Z(full), same proof. |

Properties used, and where they are:
1. Common rules for both chains; difference of the data at the unit scale <= delta, D < 2: TC Lemmas 1 to 5 (read-offs 2, 4, 6 there; contraction [p.161, 189, 215]). **Supplied, RELATIVE.**
2. Bulk constants cancel inside each D up to e^(-cM), M >= C s_K: TC (5.1). **Supplied, RELATIVE.**
3. Transfer operators of the depth-K Wilson law and finite range of the blocked fields, for Lemma 2 with bounded local functions: [p.260-261], [p.37-38]. Terms with exponential tails are cut at range M^eps. **Supplied, RELATIVE.** tau_K from the length bound at M/2: ../../paper, step 1 and Lemma 3.1 (quoted).
4. The part X of rho = e^X Xi [p.45, 195] is a sum of local bounded terms, so X_N - X_K = delta sum o_x. **Supplied, RELATIVE** (TC Prop. 9). Bounded gradients in the unit-scale field: from analyticity of the regular labels (read-off, not checked in detail).
5. **(G), NOT supplied.** The factor Xi is a signed sum with exclusions; log(Xi_N/Xi_K) is not a sum of bounded local terms. TC Prop. 8 bounds its effect by exp(C w delta M^4) - 1, w the fixed cap of the large-field terms. w does not fall with K, so this alone gives 3/2 again. Needed: with FO(R) = d/ds log Z at s = 0 along the straight line of data from K to N,
   |16 FO(M) - FO(2M)| -> 0, log(Z_N/Z_K)(M) <= FO(M) + eps and log(Z_N/Z_K)(2M) >= FO(2M) - eps. The first should follow from the forest expansion of TC (6.2), (6.3), whose terms are quasi-local after the replaced links are integrated: SKETCH. The other two need the new hypothesis also for the large-field part.
   *A by-product, RELATIVE:* Proposition 8 used twice, each true chain as reference once, gives |log Z_N(R)/Z_K(R)| <= C_h R^4 delta for every R, without TC's condition C_h R^4 delta <= log(3/2).
6. **(E), NOT supplied, and the heart of it:** E_K(M) small. The text has no estimate that is uniform in a growing box at the unit scale; there the coupling is fixed and the question is as nonperturbative as the gap.

## 6. New form of Theorem A and Corollary B (CONDITIONAL)

**Theorem A'. RELATIVE, given (G).** With M, K, N, h as in Theorem A but without the condition C M^4 a_K^D <= 1:  D_N(M;h) <= D_K(M;h) + 16 E_K(M;h) + C M^4 a_K^D tau_K + eps_G + e^(-cM), where E_K is the supremum of the exponential moment over local o in the unit ball of the norm of the text.
**Corollary B'. RELATIVE, given (G).** Let 0 <= theta <= 4 and suppose (c) holds with  **limsup log X(b)/(C_0 b) < 1 + 4/(4+theta)**,  and for ONE large enough K, M = a_K^(-z) with z between that limsup minus 1 and 4/(4+theta), and all h in the window: E_K(M;h) <= C (a_K^(2D) M^(4+theta)) for D near 2 (for instance from a Poincare constant >= c M^(-theta), Lemma 3).
Then (*) holds with R_0 = M, hence the conclusions of Corollary B. Proof: every added term tends to 0; fix K; as in TC section 7. QED
*All G compact, simple, simply connected*, 1/C_0 = 11 C_A/(24 pi^2) in the units of [p.36]: log X may grow like sigma b with sigma below 36, **40**, **48** times pi^2/(11 C_A) for theta = 4, 2, 0. SU(2), b = 4/g^2: 4.038, **4.486**, **5.383**.
*Ladder.* The mean drop needed falls from 0.1717 to 0.1545 or 0.1288, i.e. the allowed lag behind the one-loop drop rises from 1/3 to 2/5 or 1/2; in ../../explicit-step Proposition 2 the mean of eta may be up to (2/3) log 2 or log 2 instead of (1/2) log 2. The extra hypothesis is needed only at the last box of the chain.
*Hypothesis (c) of the paper.* It should stay as it is. The version above may be added as a remark: (c) with a weaker exponent plus a spectral-gap (or no-metastable-vacuum) statement at one spacing. It is a trade, not a gain for free. It costs nothing if the lattice bound is proved through a Poincare or log-Sobolev inequality in physical units
that also controls the blocked field; it is not available if the lattice bound is proved by decay of correlations or box numbers alone.

**The other way to 2, without an infrared hypothesis: an improved bare action.** Theorem A's additive bound gives 1 + D/4. If the depth-K chain starts from an action whose terms of dimension 6 are tuned away, D could be near 4 and the number near 2 (sharp by Theorem 4 with delta = a^4). TC uses positivity and reflection positivity of one chain only,
which may be the Wilson chain of depth N. Costs: (c) is then needed for the tuned action, which has no positive transfer matrix in general; the text treats the uniform Wilson action only; the contraction must be carried to order 4 after three coefficients are removed. Not written.

## 7. Tests (check_shift.py, check_shift.log; one program, 30 s; RESULT OK)

- T1, two-dimensional Ising strips (4 log Z(M,M) - log Z(2M,2M), exact transfer matrices): Theorem 1 and Lemma 2 on 100 cases, no violation. At delta M^2 = 1.5, M = 3, 4, 5: E/(delta^2 M^2) = 1.149, 1.321, 1.385 in one phase (half the susceptibility from the series: 1.428); 2.01, 3.56, 5.57 with two phases. **Planted "theta = 0 always" fails there.**
- T2, quantum Ising chain, 6 and 8 spins, 3180 levels: Theorem 3 holds, largest ratio 0.42. Near the first-order point c rises from 0.4 to 3e4. Planted "shift <= C delta Delta" needs C = 6e4; planted "no square root" fails by a factor 6500.
- T3, four-dimensional free field, boxes to 128: with a rotation-breaking term of size a^2 = 1/M^2 the box number changes like M^(-4.1), i.e. a^2/M^2, no volume factor; planted M^4 a^2 fails. (Lap phi)^2 gives no change (it vanishes on shell). With delta phi^2: length exponent -1/2 (slope -2.013).
- T4, one to three rotors: Lemma 3 on 48 cases, largest ratio 0.375; planted power delta^3 fails. T5, Theorem 4: exponent 1/4, value 1.500; planted "D_N <= 3 D_K + C M^4 delta^2" needs C from 2e4 to 2e10.
- The first run failed five lines. Causes: c in T2 sampled too coarsely (missed both ends and small m); a planted threshold that no data could exceed; the on-shell vanishing term in T3; boxes too small for the slope in T3; a guessed threshold in T1, replaced by the series value. No statement above was changed because of them.

## 8. Comparison with OpenAI's two-dimensional O(3) and O(4) texts

O(3), section "Trace estimates uniform in the cutoff": box m_K with log_L m_K = (1-chi)K, error C m_K^2 delta_K, delta_K = L^(-(2-upsilon)K). This is the additive bound; in two dimensions with D = 2 its number is 2, and the input there is 4 pi - eta against 4 pi. O(4), "Relative comparison": |log Z_2/Z_1| small for M^2 <= e^(cK), again volume times discrepancy.
A word search of both sources (variational, convex, concave, susceptibility, second derivative, extrapolation, energy shift) finds no argument of the present kind; we did not read them whole for this purpose. They do not need it. Theorem A and the integrated comparison remain their method (credited in TC).
Other sources, from memory: exponential moments from a Poincare inequality (Gromov-Milman, Aida-Stroock, Bobkov-Ledoux); finite-size behaviour at first-order transitions (Borgs-Kotecky); improvement (Symanzik; Luscher-Weisz, including the loss of positivity).

## 9. Self-review and next attacks

- Theorem 1 is an identity plus Jensen; its content is that everything new sits in one number E_K at one spacing. (E) is a real hypothesis: in the frozen model it is exactly what fails.
- The table assumes D -> 2 (mirror average, TC read-off 6). With the printed contraction (D = 1) the numbers are 1 + 2/(4+theta): 5/4, 4/3, 3/2 for theta = 4, 2, 0.
- Weakest points for a referee: item 4 (gradients) and item 5 (G) of section 5; the domination ||Phi|| <= 1 for blocked observables with independent tags (use the conditional expectation on the bare field, TC Lemma 7 (iv)).
1. (G): first-order comparison of the signed sums, from (6.2), (6.3) of TC, with the finite-size difference.
2. Can a uniform infrared bound (theta = 2) be derived at depth K from reflection positivity in all axes plus the length bound? The zero-momentum mode is the difficulty; the frozen model shows that uniqueness of the vacuum must enter quantitatively.
3. Ask the curvature and spectral-gap lanes which theta their method would give if it worked.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own program): no error in Theorem 1 (constants 16, 256), Lemma 2, Lemma 3 and its table, Theorem 3, the averaging remark, Theorem 4 (i)-(iv) and (a)-(d), and the SU(N) numbers. Corrections (exact texts in the report):
1. **Hypothesis (G) of section 5, as printed, already contains (E)**, so E_K did no work in Theorem A' and Corollary B'. Replace it by: (G1) |16 FO(M) - FO(2M)| <= eps_G; (G2) log(Z_N/Z_K)(M) <= FO(M) + E_K(M;h) + eps_G; (G3) log(Z_N/Z_K)(2M) >= FO(2M) - eps_G, with eps_G -> 0; and 18 eps_G in Theorem A'. (G2) is a new hypothesis on the signed large-field part; none of the three was found in the text.
2. **Gradients are not bounded in the real setting.** The terms of the text carry hard good-set indicators [p.45], so Lemma 3 (the route through a Poincare constant, hence the table) applies only to the part with a smooth cut-off. Theorem 1 and E_K are not affected.
3. **Scope of the obstruction.** Theorem 4 excludes proofs that use only its list: positive, reflection positive, lattice-symmetric unit-scale densities that differ by O(a^2) per cell, and box numbers obeying the length bound. "Only what Theorem A uses" was too wide: Theorem A also uses a finite coupling and the gauge field.
   The referee gives a version with finite coupling (Ising type; checked by nobody else). **Arguments that use the gauge field itself are not excluded.**
4. theta = 0 read as a Poincare constant is much stronger than the assumption R <= c lambda^2 Vol; the two must be kept apart. Theorem 3 says nothing at a first-order point.
5. The proofs of the block claim and of the bound on tau_K were missing; they are in the report.
