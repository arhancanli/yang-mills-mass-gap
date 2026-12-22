# TOOLS: recent theorems that could supply the missing step (*) / (T_q)

Lane tools, 22 Dec 2026 13:45 +0400. OPENED = I read the statement in the paper. SUMMARY = abstract, listing or search summary only.
PROVED = proof written here, not refereed. MODEL = not proved. b = beta = 4/g^2, weight exp((b/2) sum tr U_p), D_b(n) = 16 log Z(n^4) - log Z((2n)^4).
C_0 = 3 pi^2/11 = 2.692: asymptotic freedom predicts lattice spacing a ~ exp(-C_0 b) for SU(2).

## 0. Verdict
1. **No theorem found proves (*) or (T_q), and none removes the open core.** Every source either stops at strong coupling, uses two dimensions, uses a positive spin or loop
   representation that SU(2) gauge theory is not known to have, or takes the gap (or an equivalent mixing bound) as its hypothesis.
2. Two tools survive CORE.md and U(1) as REDUCTIONS. Each replaces (*) by a different open statement, and they fit together:
   - T1: absence of complex zeros of two torus partition functions gives the box test, with an explicit rate (Lemma Z, PROVED given the strong-coupling expansion).
   - T2: the reference box needs only a non-sharp correlation-length bound. This corrects gap-routes/ROUTES.md 2.2, which says that the exponent must be sharp.
3. Together (section 4, conditional): **(*) follows from a zero-free strip of half-width w with C_0 w > (pi/2)/(1+D/4), where L^-D is the per-step error of the two-cutoff comparison.** That is 72 degrees for D = 1
   and 60 degrees for D = 2. The true scaling law corresponds to 90 degrees, so a definite loss is allowed. Both inputs are open.
4. Prior art to add to CORE.md section 7: Misumi, arXiv 2612.00849 (1 Dec 2026), overlaps Theorem T and Lemma 2 there (item 7 below).

## 1. Ranked list
**1. Zero-free regions imply decay.**
- OPENED Regts, arXiv 2111.04809: for the hard-core model on a graph family closed under induced subgraphs, no complex zeros near a parameter implies strong spatial mixing; also for homomorphism measures.
- OPENED Rayudu-Takahashi, arXiv 2607.10765, main theorem: for "Lee-Yang" qubit Hamiltonians H (Z-couplings dominate the X, Y ones) the gap of H - h sum Z_i is >= h/4, any size, any graph; proof from zero-freeness in h.
- 4D SU(2): neither theorem applies as stated (no field h, no Lee-Yang theorem, continuous spins). The mechanism does, in the variable b: section 2. Missing: the zero-free region itself.

**2. A physical gap from a non-sharp length bound.** OPENED OpenAI, "The canonical massive continuum limit of the 2D O(3) model", 4 Oct 2026: strategy, Thm 5.1, Prop 13.3, Lemma 13.4.
- Hypotheses used: exact block step whose normalised error contracts by q < L^(-2+u) per step; common terminal coupling; a preliminary mixing length X(b) <= C exp((4 pi - eta) b), any eta > 0, whereas the true exponent is 2 pi.
- Conclusion: one reference box passes at one depth K_0 and so at every finer cutoff; positive gap of the continuum Hamiltonian.
- 4D SU(2): asymptotic freedom and exact blocking are there. Missing: the two-cutoff comparison with a stated rate, and any mixing bound at all. The one-step lemma of the 15 Nov text (Lemma 13.1, p. 161, OPENED) gives C_J/L, not L^-2.

**3. Decrease of the pinned stiffness.** OPENED, same paper, Lemmas 2.2 and 2.3: for 2D O(3) squares with arbitrary pinned boundary spins and strengths in [0,b], a stiffness bound h drops to b^-D within logarithmic length 4 pi h + O(sqrt(h) log b),
uniformly in the pins. The identity behind it: stiffness = contact term - variance of the current, and a rotation about one axis feeds the variance of the others.
- 4D SU(2): the stiffness 1/g^2 is also dimensionless, and for U(1) the commutator gain is zero, as it must be. Missing: (a) a constant test field needs a colour frame, and transport inside the cube is random (our 22 Dec negative);
  (b) the last step (small stiffness -> mixing) uses independent site orientations with a Haar minorant, then Ising/XY inequalities. In a gauge theory orientations are gauge. What small stiffness would give is flux ratios near 1 (MODEL),
  and Theorems A and A' show that this does not force the test. So it is at most an ingredient for the length bound in item 2.

**4. Two-purity bootstrap.** OPENED OpenAI, "The periodic spin-one Haldane gap", 24 Sep 2026, Prop 4.3 and section 5. Hypotheses: Z_L(t) = Tr e^(-t H_L) = sum |lambda_i(t)|^L for even L; both purities >= 1 - u_0 at one box
(lengths n_0 and 2n_0), u_0 < 1/6. Conclusion: unique ground state and gap > log(1/r)/t_0 for all even L >= n_0. The spatial transfer operator need not be positive.
- 4D SU(2): satisfied in form; it is the d = 2 version of our Proposition A with a far better threshold and signed eigenvalues allowed. Its new part is the start: moments of SHORT boxes plus a trial-state lower bound for the top eigenvalue certify a long box.
- What is missing: the short boxes must still have physical cross-section. It improves constants; it does not produce the passing box.

**5. Complex or signed densities against a positive reference.** OPENED (introduction, Prop 2.2) OpenAI, "Exact mass asymptotics for the 2D O(4) model", 5 Oct 2026: a complex density is compared by integrating against the positive one, with errors small enough
for an exponentially small parity-odd trace. In 4D: the natural tool for complex b in T1 and for the flux sectors Z^0 +- Z^1 of CORE.md section 5. Missing: its sector comparison (Prop 2.2) rests on Ginibre and FKG inequalities for spins.

**6. Two-scale log-Sobolev inequality.** OPENED Piazza-Shen, arXiv 2610.35286, Thm 1.1: 2D SU(N) Wilson measure, every real coupling, constant uniform in the volume. Mechanism: given block boundaries the blocks are independent, and plaquette weights convolve to Haar.
- 4D SU(2): the first half holds, with a bad constant at fixed block size. The second half fails: the authors say conditional integration in higher dimension gives nonlocal larger loops. It would need the boundary interaction to be small already, i.e. blocks larger than the correlation length.

**7. Gap with 't Hooft flux on R^2 x T^2.** OPENED Misumi, arXiv 2612.00849, Thms 1-3: SU(2) Wilson theory, compact directions of a FIXED number N of sites, bare coupling small depending on N: infinite-volume vacuum, exponential clustering, area law tanh(b N^2)^Area,
full gap -> 2 arcsinh(sin(pi/(2N))), neutral gap -> twice that. The paper says no estimate is uniform as N -> infinity. In 4D: it is our Theorem T with more detail, and it is not (*). Useful for FL (CORE.md 5.3) only.

**8. Log-Sobolev inequality uniform in the cutoff.** OPENED Radu, arXiv 2611.01403, Thm A: massive 2D sine-Gordon on a fixed torus, 0 < beta < 8 pi, uniform in the spacing; uniform in the volume only when the coupling is small against the mass.
- 4D SU(2): it would transport a terminal inequality through the ultraviolet scales. Missing: the terminal inequality in large volume (that is the gap), a mass, a linear field space and a Hessian bound over ALL fields.

**Looked at and dropped.**
- Critical percolation on Z^3 (OPENED: Thm 1.1, Prop 2.1; the general-graph version: introduction). Finite-scale renormalisation without planarity, but it needs a product measure. For SU(2) the centre signs give a Z_2 gauge theory with couplings
  |tr U_p| of both signs, frustrated at monopoles, so no positive cluster measure is available (MODEL).
- Scale implies conformal symmetry in 4D (SUMMARY): assumes scale invariance and a discrete scaling spectrum. Nothing says that a failing test leads there, and a massless limit is allowed.
- 2D area law from a gap; gap of the SK model; log-Sobolev for subgaussian log-concave laws (SUMMARY; SK introduction OPENED): the first takes the gap as input, the second is mean-field, the third needs convexity.
- 3D U(1) area law for the Wilson action, arXiv 2611.38488 (SUMMARY): Ginibre plus monopole gas; abelian, and an area law only.
- Plaquette random-cluster models, spectral-gap certificates by semidefinite programs (SUMMARY): Potts groups; frustration-free or finite systems.
- arXiv 2611.11534 (SUMMARY): says itself that no positive bound along the continuum limit is established.

## 2. T1, one page: zeros of the partition function
**Lemma Z. PROVED here, given (S).** Z_n(b) is entire in complex b, Z_n(0) = 1, |Z_n(b)| <= exp(6 n^4 |b|).
(S) [QUOTED, polymer expansion, Osterwalder-Seiler 1978]: there are b_0, c_1, C_1 > 0 with |D_b(n)| <= C_1 n^4 e^(-c_1 n) for complex |b| <= b_0 (all clusters that do not wrap the torus cancel).
Let b > b_0 be real, and let Omega be a simply connected open set with {|z| <= b_0} and b in Omega, Omega in {|z| < R}, on which Z_n and Z_2n have no zero. Let psi: Omega -> unit disc be conformal, psi(0) = 0, u = |psi(b)|. Then
   **D_b(n) <= A n^4 exp(-c_1 omega n),   omega = (1-u)/(2 log(R/b_0)),   A = max(C_1, 768 R/(1-u)).**
Proof. (i) g = log Z_n o psi^-1 is analytic in the disc, g(0) = 0, Re g <= 6 n^4 R. Borel-Caratheodory: |g| <= 12 n^4 R r/(1-r) on |zeta| <= r. The same for 2n with 16 n^4. With r = (1+u)/2:
|D| <= 384 R n^4 r/(1-r) <= 768 R n^4/(1-u) on |zeta| <= r. (ii) By Schwarz's lemma |psi^-1(zeta)| <= R |zeta|, so |zeta| <= rho = b_0/R lies over {|z| <= b_0}, where (S) holds.
(iii) Hadamard's three circles at |zeta| = u: |D_b(n)| <= [768 R n^4/(1-u)]^(1-om) [C_1 n^4 e^(-c_1 n)]^om, om = log(r/u)/log(r/rho) >= omega, because log(r/u) >= (1-u)/(1+u) >= (1-u)/2. QED
**Strip form.** If Omega is the rectangle |Im z| < w, -w < Re z < b + w (b_0 < w), then 1-u >= c(w) e^(-pi b/(2w)). So the test passes for n >= C(w) b exp(pi b/(2w)). A bounded stretch where the strip is narrower only changes C.
A zero-free strip therefore gives a gap at every b, in lattice units, with a length bound of exactly the exponential type that T2 asks for.
Any one-parameter analytic family of actions that starts at Haar measure may replace b, so a bulk transition of the Wilson action for a larger group (SECOND-HAND: SU(N), N >= 5) can be bypassed.

**What is needed for us (OPEN), (Z_w):** for large K, with n = m L^K, Z_n and Z_2n have no zero in |Im b| < w, -w < Re b < b_K + w. Here the box is much larger than the expected correlation length.

**Checks.**
- *4D U(1).* Massless for large b, so D does not tend to 0 (QUOTED). By Lemma Z the zeros must enter every fixed neighbourhood of [0,b]. Published numerics agree: for U(1) zeros pinch the real axis near b = 1.0113; for SU(2) they "stay away
  from the real axis" and move almost horizontally as the volume grows (arXiv 1112.2734, abstract). So (Z_w) separates the two theories, and it does so by hypothesis.
- *theta = pi.* Theorem 2 of CORE.md gives D >= 1.15 at every even n and every b, also at b = 0, so (S) fails and the lemma has no starting point. CHECKED in 2D U(1): D(b = 0) = 2.138, 2.079, 2.079 at n = 2, 4, 8 (3 log 2 = 2.079).
  This is where positivity enters: the path starts at Haar measure without the phase.
- *Theorems A, A', H.* Zero couplings of the pattern, or kappa -> 0, start at Haar measure and end at a failing action. So zeros must pinch on those paths: (Z_w) is false in the class with general strengths, and any proof of it must use the uniform coupling.
- *Exactly solvable, 1D Ising.* All zeros have |Im b| = pi/4, so w = pi/4 and pi/(2w) = 2. The true length is e^(2b)/2: the exponent of the lemma is sharp there. CHECKED (check_zeros.log): least passing n times (1-|psi(b)|) = 9.53, 9.82, 9.84, 9.84 for
  b = 2, 4, 6, 8. Step (iii) on this model: cases 16, violations 0, smallest slack in log 0.0115 (the inequality is a theorem, so this tests the program).
- *Honest limit.* (Z_w) is stronger than the absence of phase transitions, and it is not known for any b beyond strong coupling. If the scaling law holds, a zero-free strip for all large n cannot be wider than pi/(2C_0) = 0.584 (MODEL).

**First step of a proof of (Z_w).** Bring Re b >= H, |Im b| <= w down to a terminal coupling H + iy, |y| <= w. One-loop flow lowers the real part and leaves the imaginary part fixed, so the coupling stays nearly real as long as H >> w.
1. Extend the one-step theorem (Theorem 7.1 of the 15 Nov text) to complex b with Re b >= H, |Im b| <= w, normalising by the complex Gaussian integral. That text already uses holomorphy in small discs of the coupling (seen, not studied).
2. Then Z_n(b) = (nonzero scalar) x (terminal integral on M^4 blocks at H + iy). For M <= M_1(H), Laplace's method including the flat directions should give no zeros: a finite statement.
3. Large M at terminal coupling H + iy is the open part: a statement on the continuum torus partition function at complex size M e^(i phi), phi = C_0 y.
Two cheap tests that could kill it: (a) zeros of Z_n for n = 4, 6, 8, 10 in the range Re b below the zero nearest the real axis (reweighting); (b) the same for 2D O(4), where the gap is a theorem, C_0 = pi and the allowed angle with D = 2 is 45 degrees.

## 3. T2, one page: one reference box with a non-sharp length bound
Set-up as in REDUCTION.md. b_K(h) = bare coupling at depth K with terminal coupling h at the unit block scale; K log L = C_0 (b_K - h) + O(log b_K).
**(C_D) two-cutoff comparison (OPEN in 4D):** there are D > 0 and C such that for all N >= K, h in the window of (*), and M with C M^4 L^(-DK) <= 1:   |D_{b_N(h)}(M L^N) - D_{b_K(h)}(M L^K)| <= C M^4 L^(-DK).
**(X_D) length bound (OPEN):** D_b(n) <= C (1+b)^p n^p exp(-n/X(b)) with X(b) <= C exp((1 + D/4 - eta) C_0 b) for some eta > 0, all large b.
**Lemma T. PROVED here (elementary).** (C_D) and (X_D) imply (*) with R_0 = M for some M. Proof. Let M = L^(zK), D/4 - eta < z < D/4. Then C M^4 L^(-DK) -> 0. The box has side M L^K = exp((1+z) C_0 b_K + O(log b_K)), which exceeds X(b_K) by a factor growing
exponentially in b_K because 1+z > 1 + D/4 - eta. So D_{b_K}(M L^K) -> 0, uniformly in h. Fix one K with both terms below 2^-15 and let N -> infinity. QED
Why the old remark was too strict: the error grows only like the VOLUME M^4 of the terminal box, so the box may exceed the unit scale by any power below L^(DK/4). In 2D the allowed factor is 1 + D/2 = 2, which is the 4 pi against 2 pi of the O(3) paper.

| D | allowed box M | allowed length exponent (true value 2.692) | zero-free half-width w needed with T1 |
|---|---|---|---|
| 1 (rate of Lemma 13.1 in the 15 Nov text, if it carries over to the comparison) | L^(K/4) | < 3.365 | > 0.467 (72 degrees) |
| 2 (as in O(3), by inversion symmetry) | L^(K/2) | < 4.038 | > 0.389 (60 degrees) |

**Checks.**
- *4D U(1).* No asymptotic freedom, so there is no such trajectory; and D_b(n) does not tend to 0 at large b, so (X_D) is false.
- *theta = pi.* (C_D) may well hold there, since it is a weak-coupling statement blind to theta. (X_D) is false by Theorem 2. So all the non-perturbative content sits in (X_D), as CORE.md section 3 requires.
- *Theorems A, A', H.* (X_D) is asked for the uniform Wilson action only. In the class with strengths in [0,b] it is false, and in contrast the 2D stiffness proof is uniform over that class: it cannot be copied word for word.
- *Known case.* For 2D O(3) the scheme is carried out in the cited paper (read in part, not checked by us).

**First step of a proof of (C_D).** (1) Redo the small-support estimate of Lemma 13.1 with the regular term averaged over reflection about its anchor. The next Taylor order after the removed affine part is odd and should cancel (gauge-invariant local terms have dimension 4, then 6),
giving L^-6 per anchored term instead of L^-5, i.e. D = 2 up to a small loss. (2) Write the two-boundary recursion for two depths with equal terminal coupling, as in Prop 13.3 of the O(3) paper: error up from the bottom, coupling difference down from the top.
(3) Integrate the comparison of densities with a loss linear in the volume. two-periods/ML1_PROOF.md compares two periods at one depth; here two depths at one period are compared. This part is weak coupling only and does not need the core.

## 4. The two together (conditional, MODEL until refereed)
If (C_D) holds, and (Z_w) holds along n = m L^K with **C_0 w > (pi/2)/(1 + D/4)**, then (*) holds. Proof: the strip form of Lemma Z needs n >= C b exp(pi b/(2w)); the side M L^K is available for 1 + z < 1 + D/4; the condition says pi/(2w) < (1 + D/4) C_0. QED
This trades (*) for a weak-coupling comparison, (C_D), and a statement about zeros of two explicit entire functions, (Z_w). (Z_w) is open and I know no method for it at intermediate coupling. It is a reformulation with a definite margin, not progress on whether (*) is true.

## 5. Next three attacks
1. Reweighting test of the zeros, SU(2) n = 4..10 and 2D O(4) (section 2, tests a and b). Zeros persisting well inside the angle of the table end T1 in this form.
2. (C_D) with D = 1 from the 15 Nov text, then the reflection argument for D = 2.
3. Referee for Lemma Z, Lemma T and section 4. (S) for complex b on the torus must be written out with constants.

## 6. Sources and files
OpenAI collection: contents with abstracts searched by keyword (756 manuscripts), 10 papers downloaded, of which read in part: Haldane periodic (sections 1, 4, 5 in part), O(3) (sections 1, 2, 5.1, 13), O(4) exact (introduction, section 2 in part), Z^3 percolation, quasi-transitive
percolation and SK gap (introductions). Not read beyond the abstract: 2D area law, subgaussian log-Sobolev, scale/conformal, Haldane boundary field. arXiv: 2612.00849, 2610.35286, 2611.01403, 2607.10765, 2111.04809 opened (first pages and main statements);
2611.11534 and 0707.2179 downloaded, not read. Four arXiv listing queries (lattice gauge, Yang-Mills, zeros) and ten web searches. No proof in any source was checked.
downloads/ = data only (13 MB). check_zeros.py, check_zeros.log = one floating-point program, under a minute. Nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: no error that breaks Lemma Z, Lemma T or section 4 (facts from the 15 Nov text taken as given). Corrections, exact texts and proofs in the report:
1. **(Z_w) with one constant width is withdrawn as a working hypothesis.** Published lowest zeros for 4D SU(2) lie near 2.20+0.15i (4^4) and 2.31+0.12i (6^4) (arXiv 1112.2734, Fig. 3, opened by the referee), inside the width 0.389 or 0.467 that section 4 asks for.
   Replacement: variable half-width w(x), exponent = integral of pi/(2 w(x)); a neck of bounded length and FIXED positive width costs only a constant (proved). The width condition is then needed at large b only.
2. Strip form: 1-u >= 0.839 exp(-pi b/(2w)) (Koebe). 3. (Z_w): m must grow like a_K^(-z); (C_D) must name the period, a_K^D for varying blocks, and the scalar.
4. For CORE Theorems A' and H all couplings must be scaled together to start at Haar measure. 5. (S) proved with b_0 = 1/500, c_1 = 1, C_1 = 96 (Kotecky-Preiss quoted).
6. For (T_q): the level count is constant along a zero-free region starting at Haar measure, so this route gives q = 1 only.
7. Prior art to read before any claim of novelty: Penrose-Lebowitz, Commun. Math. Phys. 39 (1974) 165.
