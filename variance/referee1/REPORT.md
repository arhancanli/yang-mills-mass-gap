# Referee 1 on VARIANCE.md (22 Dec 2026)

Read: VARIANCE.md, check_variance.log, tab.py; TARGET.md 2.1 and Revision 1; FLOW.md sections 2-4, 7, Revision 1 and its referee report; OBSERVABLE.md 4.1 with its referee's note; van Enter-Shlosman in both versions (arXiv cond-mat/0306362v1 and mp_arc 04-121, the CMP version). Nothing in the document was edited.
Own program: ref_variance.py, log ref_variance.log (one process, 23 s, floating point; Kaufman formula at 40 digits; 0 unexpected results). First run kept: ref_variance_run1.log, with two faults of MINE (section 7).

## 0. Verdict
Certified, given what they quote: Theorem 1, Theorem 2, its Corollary in the sense (i), 3.1, 3.2, **Theorem 3 (a)-(f)**, Theorem 4 for (V), for Theorem 2 and for 3(e), and what section 5 calls PROVED. No false step in a proof of these.
First unjustified steps, in order of weight:

| # | Place | Problem | Repair |
|---|---|---|---|
| 1 | Verdict 1 and 3, Corollary of Theorem 1, end of section 7 | "EQUIVALENT to the lattice gap at every coupling" is proved only with gap := (i), the box test. (V) => (i) => uniform spectral gap is proved. The converse, uniform spectral gap => (i), is nowhere proved; the referee of OBSERVABLE (point 5 of its revision) already recorded this | write "equivalent to the box criterion (i), which implies the gap". The conclusion "(V) is not an easier statement" stands: (V) is at least as strong as the gap |
| 2 | Theorem 4, "(E) of FLOW ... Each of them gives (i)" | Not justified for (E). (E) gives a lower bound on m_w uniform in w, i.e. the spectral gap, not (i) (same missing converse as 1). So the smoothness argument does not apply to (E) | delete (E) from the list, or give a separate proof (section 4) |
| 3 | Theorem 4, the action | The source has L(U) = Tr(U + U*), NOT normalised. For SU(2) this is 4s, so (1+L)/2 runs over [-3/2, 5/2] and the quoted model is not ((1+s)/2)^P | say so. The filter survives in either reading (section 4) |
| 4 | Theorem 4, "after b -> b/P the same naive continuum limit" | Factor 2: ((1+s)/2)^P = 1 - P(1-s)/2 + ..., so the match is b -> 2b/P (also for P = 1) | correct the factor; no consequence |
| 5 | 3.3(a) | If KL(J~‖J) is infinite the bracket can be infinity minus infinity (take a product of two point masses) | add "if KL(J~‖J) < infinity; otherwise the inequality is trivial" (1.1) |
| 6 | 3.3(f) | The proof stops one line early: KL(J~‖nu' x nu') is not the stated expression, it is smaller by Jensen | add the line in 1.6 |

## 1. Theorem 3
**1.1 (a): certified.** log K = log J* - log psi psi + (n/2) log lambda_1 and log Z - n log lambda_1 = log(1+t) give the identity; J* has marginals psi^2 because K psi = lambda_1^(n/2) psi. The bracket is >= 0 by dropping one variable. *Which circumference:* t is taken at the FULL circumference n, the cuts are n/2 apart. With t(n/2) the inequality is false (tested).
*Singular laws.* At finite b on a compact group J, J*, nu x nu, psi^2 x psi^2 have densities bounded above and below, so KL(J~‖J), KL(J~‖J*), KL(J~‖nu x nu) are finite together; then KL(nu~‖psi^2) and I(J~) are finite too. All four terms make sense exactly when KL(J~‖J) < infinity.
*Marginals.* Symmetry is not needed: with marginals nu_1, nu_2 the bracket is 2KL(J~‖J*) - KL(nu_1‖psi^2) - KL(nu_2‖psi^2) >= 0. T >= 0 is not used in (a), only a positive symmetric kernel. Gauge theory: the variables are the spatial links of the two slices, temporal links are integrated, and this is the law J.
**1.2 (b): certified.** e^(1/100) - 1 = 0.010050 <= 0.0101; 90 x 0.0101 = 0.909 <= 0.91. TARGET 2.1 needs time L and sides 2L, which is n x (2n)^3. I re-derived 2.1 (1)-(3): bounds 0.02272, 0.04750, 0.10402, factor 9.362, then 9.362^2 <= 90, and the shape returns at 2L. The powers are right. Largest I the proof accepts: log(1 + 1/90) = 0.01105.
**1.3 (c): certified.** On circumference 2m the cut distance is m and r = t(m;w), not t(2m;w). The density of nu is T^(2m)(x,x)/Z, which gives 1 + l_2^m (a-1); l_2^m <= r. *The factor 72:* V/2 oscillates by 3|w|, the 3|w| temporal plaquettes by 6|w|, so 9 per slice; 72 = 8 x 9 is a valid bound for log a and for |i|.
It is not sharp: lambda_1^m psi(x) = int K(x,y) psi(y) dy >= e^(-2 osc) K(x,x) sup psi gives log a <= 3 osc, i.e. **27 b|w|** (tested), and |i| <= 36 b|w|. Constants only.
"Below every power for n' >= A n log n": right with A depending on the power and on B.
**1.4 (d): certified.** H = (log K)' needs half weight for the plaquettes in the two cuts; full weight is false (tested). E[S_2 | x,y] = H by symmetry of K.
**1.5 (e): certified in the sense (i).** "If": on [0, b_I(n_{k-j})] (b), (c) apply at every coupling, so I(n_k) is below a power there; then I' <= 2C log n_k gives a step c/k and the sum over the chain k -> k + log_2(Ak) diverges. From I <= 1/100 back to (i): the smaller transverse shapes follow by doubling the time once and step (1) of TARGET, as its "use in the chain" says.
"Only if": E|i| <= I + 2 TV <= I + (2I)^(1/2), sup|i| <= 72 b|w|, Var H <= C n^8. Finitely many n are free by continuity (n >= 2, so log n > 0).
**1.6 (f): certified after one line.** The normalisations give KL(J~‖nu' x nu') = E_J~[i_b] - log E_{nu' x nu'}[e^{i_b}] <= E_J~[i_b] - E_{nu' x nu'}[i_b]. The first form is sharper and could be stated.
**1.7** "Best inequality from positivity alone" is only Cauchy-Schwarz under two assumed bounds; the bounds at the border are not proved. The sharpness is MODEL, as the text says.

## 2. Theorems 1 and 2
**(i) => (ii) certified.** C_0 eta = 0.2968; |Delta_h^J D / h^J - D^(J)| <= J h sup|D^(J+1)|; with h = e_j^(1/(2J)) both terms are below any power, since e_j is exponential in n_k. Near b = 0: right steps stay in [0, 2Jh]. Right end: left steps only, so b = B is included.
**(iii) => (i) certified** with the window of FLOW referee1: (sqrt(eta) - sqrt(0.297 eta)) sqrt(2/K) = 0.6435 sqrt(eta/K), attained by a parabola. If all b_k stayed below some B, one constant C(B) would serve and the sum would diverge. Use n_0 >= 2.
**Corollary: certified** in the sense (i): if D'' < 16 (log n)^2 below b_c for all large n, some b*(n_k) >= b_c, and by continuity and (P1) the test passes beyond b_c. b -> b_c by (ii).
**Theorem 2 certified**: Taylor with integral remainder; the lower terms are at b = a, the right end of the good interval, where (ii) holds with left steps (a >= Jh because b* increases along the sequence). Implicit: h_k bounded. The constant A_J does not depend on b.
Table and remark on 2D Ising: right (own values: D''/n^2 = 3.06, 2.31, 2.03 e-3 at n = 16, 32, 64 in the window; -7.115 at K_c, n = 32).
Own check of (ii): at K*(8), D'' = 1.95e-5 at n = 16 and 8.3e-15 at n = 32; at n = 64, 128 it is below the rounding of the program (printed 0), so only the first drop is evidence.

## 3. Section 3.1, 3.2: certified
sum_t t x^(t-1) = (1-x)^(-2) gives 2 sum t g(t) = 2 chi_F. "S of m slabs" means half weight on the two end slices. Own test: 3-state Potts 1.354855 on both sides, Z_2 gauge theory with exact gauge average 3.83195 against 3.83194. Count at b = 0, enumerated for n = 2 to 5: 1.5 n^3 - 0.375 n^2, with weight 1/4 for plaquettes in two faces.

## 4. Theorem 4
**Within the hypotheses of the quoted statement: yes.** Source: "lattice gauge models with plaquette action ((1+L(U_P))/2)^p ... in dimension 3 and more and p high enough ... the free energy is not differentiable"; variables "of a compact continuous gauge group, e.g. U(1), SU(n)". It is Theorem 2 on arXiv and Theorem 5 in mp_arc 04-121, which adds two Gibbs measures with different energy densities.
**What the source proves:** a sketch for U(1), a square well, d = 3. SU(2), d = 4 is asserted, not carried out, in both versions. The document's caution is correct and must stay attached to verdict 5.
*Support for d = 4 (mine, for the abelian count only).* Let r(O) be the number of independent constraints on a set O of ordered plaquettes. The lattice acts transitively on plaquettes and r is submodular, so the union of all densest sets is everything: r(O) >= (2/d)|O|, r per site d-1, d(d-1)/2 plaquettes per site.
For d >= 3 cubes are circuits and connect all plaquettes, so equality holds only for none or all. This is the strict loss the contour estimate needs; for d = 2 it is absent. Tested on period-2 patterns: least excess 1.33 (d = 3), 2.0 (d = 4) per 2^d cell. For SU(2) the volume count near non-trivial flat connections is not covered by this.
**Trace.** With the literal L the model for SU(2) is b((1+4s)/2)^P = b' ((1+4s)/5)^P: again one plaquette, positive character coefficients, |phi| <= 1, one maximum at s = 1. So a filter with all the stated properties exists in either reading.
**Smoothness: certified.** f = F_n/n^4 - sum_j D(2^j n)/(16^(j+1) n^4) (own check in 2D against Onsager: 1e-25). By (ii) all derivatives converge uniformly on [0,B]; contradiction at b_t.
**(E): not covered.** A route, not checked: use their estimate P(p ordered, q disordered) small on long cylinders at the coupling where P(ordered) = 1/2, against clustering at a uniform rate. It needs their contour bound on tori with one long side. Shortest repair: delete (E).

## 5. Section 5
**What smallness of D gives: certified** (Theorem 1 (ii) with left steps, Theorem 3 (c)).
**"Does not close": certified as an obstruction to the listed inputs**: 2D Ising and the 4D free scalar satisfy them and violate (V). Own scalar values at n = 64: nM* = 14.608, D' = 3.755e-6 n^2, D'' = 1.237e-7 n^4. It is not a proof that no bootstrap works.
Precision: the scalar excludes any step beyond n^-2 for ratio 2; for the ratio A log n a factor log^2 n is not excluded (irrelevant, since c/log n is needed).
The last sentence ("one input: no component of dimension < 4") is MODEL and incomplete: Theorem 4 of the same text shows that first-order transitions must be excluded too, and they need no light operator in either phase.

## 6. Own tests, planted wrong statements (all rejected)
Models: Ising strip 5, 3-state Potts strip 4, Z_2 gauge theory on a 2x2 slice with exact gauge average; 4D free scalar on n x (2n)^3 (exact: I = sum_k log((1+q)/(1-q)), q = e^(-n w_k)); 2D SU(2) Wilson; 2D Ising by Kaufman.
- (a): 36 cases x 6 trial laws, among them a diagonal law, rough laws, non-symmetric laws with 90 per cent zeros: defect 4e-15.
- (b): at I = 1/100, n = 2, 4, 8: t = 0.00501, bounds at 2n and 4n hold; three-side factor 8.14 (allowed 9.4). 2D SU(2): I' = 0.0924/n^2, as in the document.
- **Thresholds.** 2D Ising at K_c on n x 2n: I = 0.890, 0.780, 0.755 at n = 2, 4, 6, t -> 0.789 for ever: a threshold 0.95 is refuted. Two exact vacua in d = 4: I = log 2, t = 1 for ever: a threshold 0.7 is refuted. 1/100 is met by neither.
- Planted and rejected: bracket without the factor 2; log(1+t(n/2)) <= I; log(1+t) <= I/2; I <= t(n); I' = Cov; full weight on the cuts; reversed sign in (f); three-side factor 7.5; I' <= C log n for the 4D scalar; thresholds 0.95 and 0.7; step constant 0.66; (V) for 2D Ising in the window; difference = chi_F.

## 7. Corrections to my own program (run 1)
The search interval for M^2 ended below the root at n = 2, so t was read at the wrong mass (one false alarm). The plant "step three times larger" was not caught, because in 2D Ising the true step is 6.6 to 7.5 times the bound; replaced by the parabola, where the bound is attained.

## 8. Not checked
The 4D SU(2) Monte Carlo table (not re-run); the U(1), 1D Ising and photon rows; the cluster expansion (quoted); (P1)-(P3) beyond the reading of TARGET 2.1; the contour estimates behind the quoted theorem for SU(2), d = 4; novelty of 3(a). Whether (V) or (M) holds for SU(2): nothing here bears on it.
