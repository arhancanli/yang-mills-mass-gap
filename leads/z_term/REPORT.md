# (Z_term) and Lemma Z': the race between zero-free width and box size

23 Dec 2026. One agent, NOT REFEREED.
- Marks: PROVED (full argument here, given the inputs named); CHECKED (floating point); MODEL (physical argument); QUOTED (from memory or a summary, not opened).
- I read zeros/ZEROS.md with Revision 1, zeros/referee1/REPORT.md in full, tools/TOOLS.md sections 2 to 4, and gap-flow/FLOW.md Theorem 4 with its corollaries. I did not read the 15 Nov text.
- *Notation.*
  - t is the power in rho_K^t, and the path is t in [0,1]. delta is in t-units unless written delta_b (b-units, delta_b = h delta_t in the Wilson test case).
  - D(t) = 16 log P_K(t,M) - log P_K(t,2M).
  - rho_K = e^(-E_K M^4) x (marginal of exp(b_K S)), with the same E_K for M and 2M (the referee's repair). Then D(1) = D_(b_K)(M L^K).

## 0. Verdict
**(Z_term) is a correct reformulation, but it is not a route at this tier.** Its qualitative part is free; its quantitative part is a race that no bound we have wins.

**(a) Yes, and convergence in K is not needed.**
- Positivity plus the uniform bound (i) alone give a width delta(M) > 0, uniform in K (Proposition 1, PROVED by Montel's theorem). An explicit width is delta(M) >= 1/sup_t sd_t(log rho_K) (Proposition 2, PROVED).
- So the whole content of (Z_term) is the race. Lemma Z' can use width delta at box M only if M >= M*(delta) ~ e^(pi/(2 delta)) (exact form in Proposition 3). Equivalently, it needs **delta(M) >= (pi/2)(1 + o(1))/log M at one M.**
- Every width provable without a clustering input is a power of M:
  - M^-4 from (i) alone, and this is sharp for the class (Remark 1);
  - M^-2 given an extensive specific heat.
- Numbers for the Wilson test case at h = 2.3: the expected tube width delta_b = 0.29 needs M* = 9e8 terminal blocks; delta_b = 0.14 needs 1.5e15.

**(b) Input (ii) is not provable from what we have, but it can be weakened (Lemma Z'', PROVED).**
- Only REAL t in a small interval [t_a, t_b] inside (0,1) is needed, using the two-constants theorem with a segment, and negative t drops out.
- The inputs become:
  - an upper Renyi moment, int rho^(1+delta) <= e^(c M^4);
  - an extensive relative entropy of Haar measure with respect to rho;
  - the box test for the real measures rho^t on [t_a, t_b].
- Its core is unchanged: uniform quasilocality (a Gibbs property) of log rho_K at the terminal scale. As far as I know this follows only from a mixing input at that scale (QUOTED), so it is circular at this tier.

**(c) Strictly stronger than (*), at the same tier.**
- It implies (*) through Lemma Z'. Up to constants, its race form is equivalent to extensive cumulant bounds along the whole path, |d^n/dt^n log P_K(t,M)| <= n! C^n M^4 on [0,1] with C <= (2/pi) log M (Proposition 4, PROVED both ways given (i)).
- That is analyticity of the terminal torus free energy from Haar measure to h, controlled at box size M* ~ e^(2 C_0 h). This covers the middle range, again.
- No exponent has to be matched, and the cost is a fixed factor independent of K. That is the real gain over (Z_w).
- It passes the filters: in U(1), Z_2 and the first-order case the path crosses a transition and the zeros pinch at a power rate; at theta = pi positivity fails; with massless adjoint matter (ii) or the width must fail.

**(d) Test on the exact hierarchical SU(2) model (CHECKED).** The blocked density is exact there. Distance of the zeros of t -> P_K(t,M) from [0,1]:

| case | M = 2 | 4 | 8 | 16 | 32 | 64 | 128 | trend |
|---|---|---|---|---|---|---|---|---|
| d = 4, every b confines (gap), K = 6 | 0.088 | 0.065 | 0.062 | 0.061 | 0.061 | 0.061 | 0.061 | constant |
| d = 4, K = 0 (Wilson start) | 0.155 | 0.098 | 0.081 | 0.067 | 0.063 | 0.061 | 0.060 | to about 0.058 |
| d = 5 above b_c (no gap), K = 4 | 0.067 | 0.044 | 0.025 | 0.012 | 0.0057 | | | halves per doubling |
| d = 5 below b_c (gap), K = 4 | >0.8 | >0.8 | 0.60 | 0.50 | 0.49 | | | constant |
| a-priori width, d = 4 | 3e-2 | 8e-3 | 2e-3 | 5e-4 | 1.3e-4 | 3e-5 | 8e-6 | M^-2 exactly |

- *With a gap* the width is constant and uniform in K: K = 2, 4, ..., 12 give identical values (0.0615 around [0,1], 0.080 around [0.1,1]). It equals the 45-degree tube line divided by the terminal coupling (0.28/4.6).
- *Without a gap* it falls like 1/M.
- The box test at t = 1 passes at M = 2^15 to 2^16 (r_h = 0.7) and 2^8 to 2^9 (r_h = 0.5). Lemma Z' with the true width would need M* of order 1e14.

## 1. Set-up
- P_K(t,M) = int rho_K^t dU (Haar on the M^4 terminal links), so P_K(0,M) = 1.
- rho_K > 0 gives |P_K(t,M)| <= P_K(Re t, M), and log P_K(.,M) is convex on the real axis.
- **Lemma Z'** (ZEROS section 5, corrected by the referee).
  - Inputs, uniform in K:
    - (i) log P_K(t,M) <= c M^4 for real t in [-t_0, 1+delta] (16 c M^4 for 2M);
    - (ii) |D(t)| <= C M^4 e^(-c_1 M) for complex |t| <= t_0;
    - (iii) no zeros of P_K(.,M) or P_K(.,2M) in Omega = {dist(t,[0,1]) < delta} union {|t| < t_0}.
  - Conclusion: |D(1)| <= [128 c M^4/(1-u)]^(1-om) [C M^4 e^(-c_1 M)]^om, with om >= om_0 = (1-u)/(2 log(R/t_0)), R = 1 + delta and u = |psi(1)| = e^(-G_Omega(1,0)).
  - The constant 128 c replaces Lemma Z's 384 R. It comes from Borel-Caratheodory, 2c M^4 (16 + 16) r/(1-r) at r = (1+u)/2.

## 2. Question (a): the width is free, its size is not
**Proposition 1 (PROVED).** Fix M, c, t_0 > 0 and delta_0 > 0. There is delta(M) = delta(M, c, t_0, delta_0) > 0 with the following property. Every positive density rho with log int rho^t <= c M^4 for real t in [-t_0, 1+delta_0] has int rho^t != 0 within delta(M) of [0,1]. In particular this holds for all rho_K, uniformly in K. No convergence in K is used.
*Proof.*
1. On the strip S = {-t_0 < Re t < 1 + delta_0} every such P satisfies |P(t)| <= P(Re t) <= e^(c M^4). So the family is normal (Montel).
2. On [0,1], log-convexity with log P(0) = 0 gives 0 <= (t/(t+t_0)) log P(-t_0) + (t_0/(t+t_0)) log P(t). Hence P(t) >= e^(-c M^4 t/t_0) >= e^(-c M^4/t_0).
3. Suppose no delta works. Then there are densities rho_j and zeros t_j of P_j with dist(t_j,[0,1]) -> 0. Pass to a subsequence with P_j -> P_* locally uniformly on S and t_j -> t* in [0,1]. Then P_*(t*) = 0, but P_*(t*) = lim P_j(t*) >= e^(-c M^4/t_0). Contradiction. QED

**Proposition 2 (explicit width, PROVED).** For real t' and real s, |P(t'+is) - e^(isa) P(t')| <= |s| E_t'|log rho - a| P(t'), where E_t' is the expectation under rho^t'/P(t') and a = E_t' log rho.
Hence there is no zero within delta of [0,1] if delta < 1/sup_t sd_t(log rho) over t in [-delta, 1+delta]. Since sd <= osc(log rho)/2 <= c' M^4, this gives delta(M) >= 1/(c' M^4) with no input beyond (i). It gives about 1/(sqrt(chi) M^2) if the variance is extensive, Var_t(log rho) <= chi M^4.

**Remark 1 (M^-4 is sharp for the class, PROVED).** Take rho = e^(c M^4 eps), with eps = +-1 on two sets of Haar measure 1/2. Then int rho^t = cosh(c M^4 t). This satisfies (i), and has a zero at t = i pi/(2 c M^4). So Proposition 1 cannot be improved beyond M^-4 without using structure of rho_K, namely locality.

**Proposition 3 (the race, PROVED from Lemma Z').**
- *Sufficient condition for |D(1)| <= theta:*
  **c_1 M >= log(128 c M^4/((1-u) theta))/om_0 - log(128 c/(C (1-u)))**, with om_0 = (1-u)/(2 log((1+delta)/t_0)).
- *Size of 1-u* (race.py, race.log):
  - G_Omega(1,0) >= max over a^2 + h^2 <= delta^2 of 4 sinh^2(k a)/sinh(k(1+2a)), with k = pi/(2h). This is the inscribed rectangle [-a, 1+a] x [-h, h], first transverse mode only; all modes are positive, so it is a lower bound.
  - G_Omega(1,0) <= log coth(pi/(4 delta)), from the strip.
  - The two differ by a factor 0.13 to 0.4 for delta = 0.06 to 0.4. Check: the rectangle formula reproduces the strip value 2 e^(-pi/(2h)) to 7 digits as a -> infinity.
- *Asymptotically,* log M* = pi/(2 delta) + O(log(1/delta)) + log log M* + O(1), so the race needs delta(M) >= (pi/2)/(log M - O(log log M)).
- *Wilson test case* (rho = Wilson weight on M^4 at coupling t h). Constants: c = 6h(1+delta), t_0 = (1/500)/h, c_1 = 1, C = 100 (C and theta enter only through logarithms).

| h | delta_b | delta_t | 1-u >= | M* (theta = 1/46) | M* (theta = 2^-13) |
|---|---|---|---|---|---|
| 2.3 | 0.29 | 0.126 | 1.7e-6 | 9.2e8 | 9.6e8 |
| 2.3 | 0.25 | 0.109 | 2.1e-7 | 8.1e9 | 8.5e9 |
| 2.3 | 0.14 | 0.061 | 1.7e-12 | 1.5e15 | 1.6e15 |
| 4.55 | 0.29 | 0.064 | 5.5e-12 | 4.9e14 | 5.0e14 |

- *Inverse race* (h = 2.3): the width Lemma Z' can use at box M, against the a-priori bounds.

| M | needed delta_t | (pi/2)/log M | extensive-variance bound | no-input bound |
|---|---|---|---|---|
| 1e4 | 0.634 | 0.171 | 1.8e-9 | 7e-18 |
| 1e6 | 0.247 | 0.114 | 1.8e-13 | 7e-26 |
| 1e8 | 0.150 | 0.085 | 1.8e-17 | 7e-34 |
| 1e12 | 0.083 | 0.057 | 1.8e-25 | 7e-50 |

  At M = 1e2 and 1e3 no delta <= 2 suffices.
- *Reading.* With delta_t = w/h, the race gives M* ~ e^(pi h/(2w)). The tube limit w <= pi/(4 C_0) makes this e^(2 C_0 h): the exponent 2 C_0 of Lemma F, now as a fixed cost at the terminal coupling, independent of K. That is why any delta > 0 serves in principle, as ZEROS says.
  The referee's "about 3e5 before constants" at delta_b = 0.29 becomes 9e8 with the constants of Lemma Z'. The factors are log(R/t_0) = 7.1, the rectangle loss, and the logarithm inside.

**Proposition 4 (width = cumulant bound, PROVED given (i)).**
- (=>) If (iii) holds with width delta, then for t' in [0,1], Borel-Caratheodory on the disc of radius delta around t' gives |log P(t'+z) - log P(t')| <= 2V' on |z| <= delta/2, with V' = c M^4 (1 + 1/t_0). Cauchy's estimate then gives |kappa_n(t')| <= 2V' n! (2/delta)^n, where kappa_n = d^n/dt^n log P.
- (<=) If |kappa_n(t')| <= n! C^n V for all n and all t' in [0,1], the Taylor series of log P converges for |z| < 1/C, so P has no zero within 1/C of [0,1].
- So the race is: **extensive cumulant bounds for the action of the tilted measures, with growth constant C <= (2/pi) log M, at one M >= M*, for all t in [0,1].** Without clustering, cumulants are only bounded by n! (c M^4)^n.

## 3. Question (b): input (ii)
**What (ii) is.** A convergent expansion of P_K(t,M) for complex |t| <= t_0, the same for M and 2M up to e^(-c_1 M). It needs log rho_K = sum_X V_X with sup_x sum_(X contains x) ||V_X||_inf e^(a|X|) <= B uniformly in K. Then t_0 is of order 1/B (standard cluster expansion, QUOTED).
This is a statement that the terminal blocked measure is uniformly Gibbsian at all field values. I agree with the referee that it is an open lemma.

**Lemma Z'' (PROVED, given the classical two-constants theorem, QUOTED).** Replace (i) and (ii) by:
- (i*) int rho_K^(1+delta_1) dU <= e^(c M^4) for M and 2M. For 0 <= Re t <= 1, Hoelder gives int rho^s <= (int rho)^s, so nothing else is needed there.
- (i**) H(Haar | rho_K) = -E_Haar log rho_K <= c M^4. By Jensen this gives log P(t) >= -t c M^4, the lower bound Borel-Caratheodory needs at a real base point.
- (ii*) |D(t)| <= C M^4 e^(-c_1 M) for REAL t in [t_a, t_b], with 0 < t_a < t_b < 1.
- (iii*) no zeros of P(.,M), P(.,2M) in Omega' = {dist(t, [t_a, 1]) < delta}, with delta < min(t_a, delta_1).

Then |D(1)| <= B^(1 - om_E) eps^(om_E), where:
- B = 128 c'' M^4/(1-u'), from Borel-Caratheodory for log P(.,M) and log P(.,2M) separately, centred at t_a and using (i*) and (i**);
- eps is the bound in (ii*);
- om_E is the harmonic measure of [t_a, t_b] at 1 in Omega' minus [t_a, t_b].

*Proof.* log|D| is subharmonic on Omega' minus [t_a, t_b], at most log B on the outer boundary and at most log eps on the segment. Apply the two-constants theorem. QED
- *Gain.* No complex t near 0, no negative t, and no lower bound on rho except (i**) in the mean. The width only has to be measured from [t_a, 1]. In the hierarchical model this raises it from 0.0615 to 0.080, because the nearest zeros of the blocked weight sit at small negative t (section 5).
- *What remains.* (ii*) is the box test for the real measures rho^t at small t. For a positive density it holds under Dobrushin's uniqueness condition, which needs summable one-link oscillations of log rho_K, uniformly in K. That is a quasilocality input, weaker than sup-norm summability but of the same kind.
- *Can it be supplied?*
  - The referee notes that a power rho^t cannot be expanded from a representation of rho as a SUM over large-field regions. At moderate terminal coupling the large-field activities of such a representation are bounded, not small (MODEL; I have not read the 15 Nov text).
  - General results say that block-spin images are Gibbsian under strong mixing of the original measure (QUOTED from memory: Haller-Kennedy; Martinelli-Olivieri). That input is a gap at the scale of the blocks, so it is circular here.
  - Non-Gibbsian examples (van Enter-Fernandez-Sokal, QUOTED) involve phase coexistence, which is not expected for SU(2).
- *Replacement idea* (GUESSED, not checked): scale the polymer activities by t instead of taking a power. Then (ii) holds by construction, but positivity for real t in (0,1) is lost unless the activities are positive, and with it Proposition 1. Not pursued.

## 4. Question (c): strength and filters
- *Direction.* (Z_term) + (i) + (ii) => (*), by Lemma Z'. The converse, (*) => (Z_term), is not expected to be provable: (*) is one real box test, while (Z_term) asks for analyticity at all couplings of the path at a box of size M*. That is EXPECTED, not proved.
- *Not the open statement in disguise in the narrow sense.* No exponent is matched; the cost e^(2 C_0 h) is fixed. Its real form is a cumulant bound (Proposition 4).
- *But not weaker.* It needs clustering of the tilted terminal measures along the whole path, from Haar measure to h, at a box far beyond the one (*) needs: 9e8 against tens to hundreds. So the route moves the core into the bound C <= (2/pi) log M of Proposition 4.
- *Filters.* Lemma Z' is a theorem, so wherever the conclusion fails some hypothesis fails. The question is whether the failing hypothesis is the natural one.
  - *U(1), Z_2, metastable second phase.* The path from Haar measure to a deconfined or Coulomb terminal coupling crosses a transition, and the zeros pinch it. CHECKED in the hierarchical model in d = 5, where the width falls like 1/M (critical) and would fall like M^-4 at a first-order point (MODEL). The race is lost, as it must be.
  - *theta = pi.* rho is not positive, so |P(t)| <= P(Re t), Proposition 1 and (ii) all fail; D >= 1.15 already at b = 0 (CORE).
  - *Massless adjoint matter.* The gauge-field marginal contains a nonlocal determinant, so quasilocality, and with it (ii*), fails; or the width collapses. Which of the two is not decided here.
  - *Threshold.* The threshold 1/log M sits between a massive theory (constant width) and a massless one. At a Kosterlitz-Thouless point the width is expected to fall like (log M)^-2 (MODEL), which also loses.

## 5. Question (d): the test
**Model.** Migdal-Kadanoff SU(2), the exact partition function of a hierarchical lattice. One level is bond moving (power mv = 2^(d-2)) followed by decimation (character coefficients to the power 4).
- rho_K = product over plaquettes of F_K(U_p), where F_K is the plaquette weight after K exact blocking steps from bare b_K. b_K is tuned so that F_K has terminal ratio a_1 = c_(1/2)/c_0 = r_h, the same for every K.
- P_K(t,M) is the level-m partition function (M = 2^m) built from F_K^t. Zeros of the ENTIRE function P are counted by the argument principle, combining the windings of all normalisers as in zeros/referee1: W(C_k) = mv tl W(C_(k-1)) + tl W(Q_k).
- The reported y is the largest height with no zero in [-y, 1+y] x (0, y], so the distance of the nearest zero lies in [y, sqrt 2 y]. A star in the logs marks a bisection that ended on an unresolvable contour (overflow), so that y is a lower bound.

**Checks.**
- The program finds exactly one zero of Z_16 (Wilson start) in [1.06, 1.08] x [0.33, 0.36], where the referee found 1.070821 + 0.344969 i.
- D from the exact recursion D(m) = mv tl log S_m - tl log Q_(m+1) - log S_(m+1) agrees with the direct difference to 4e-13 at m = 1, 2. The direct difference loses about 0.1 to round-off near m = 12: a first run printed false exact zeros there, and I replaced it.
- The a-priori width scales by exactly 1/4 per doubling in d = 4 and by 1/sqrt(32) = 0.177 in d = 5, as the volume law says.

**Results.**
- **d = 4** (every real b confines):
  - The width is constant in M from M = 8 on (table in section 0).
  - It is uniform in K: kdep.log gives identical values for K = 2 to 12, because F_K has converged (range of log F_K = 16.34).
  - The nearest zeros for K >= 2 are at small negative t (Re t in [-0.1, 0)). The next ones, for K = 0, are at Re t of 0.2 to 0.35.
  - For K = 0 the width tends to about 0.058, i.e. 0.27 in b, the 45-degree line found by the referee (0.2734).
- **d = 5** (transition at b_c = 0.3636):
  - above b_c (r_h = 0.6): the width halves at each doubling, for K = 0 and K = 4 alike;
  - below b_c (r_h = 0.05): the width is constant, about 0.45 to 0.49.
- **Box test at t = 1** (mkd2.log), first m with |D| < 1/46:
  - d = 4: m = 15 to 16 (r_h = 0.7) and m = 8 to 9 (r_h = 0.5);
  - d = 5 below b_c: m = 2;
  - d = 5 above b_c: never; D grows to -140 at m = 7.

  So in the gapped model the race is won in principle, since the width tends to a constant. But the bound needs M of order 1e14 where M of order 3e4 suffices.
- **Limits.** In the hierarchical model rho_K is exactly a product of one-plaquette weights, so (ii) is trivially true there, and the test says nothing about (ii) in 4D. It also has no transverse motion of tubes and no glueballs (as the referee notes).

## 6. Self-review
- Proposition 1 uses (i) at negative t to bound P from below on [0,1]. Lemma Z'' avoids negative t, and there the lower bound comes from (i**). If neither is available, Proposition 1 has no lower bound and fails.
- Proposition 2 bounds zeros on vertical lines above real points of [-delta, 1+delta]. That covers the rectangle, hence the delta-neighbourhood.
- The race table uses Wilson-test-case constants: b_0 = 1/500 and c_1 = 1 from the referee of TOOLS; C = 100 is my guess and enters only through a logarithm. For the blocked density none of these constants is known.
- In Proposition 4 the constant 2V' uses (i) at negative t, through the lower bound of Proposition 1.
- The widths in section 5 are within a factor sqrt 2 of the true distance. A starred value is only a lower bound.

## Files
- mkz.py: zero counter in t, hierarchical model; runA.log, runC1.log, runC2.log.
- kdep.py and kdep.log: K-uniformity.
- mkd.py and mkd.log: box numbers by direct difference and the a-priori width (m <= 7). The direct D is fine there; its round-off grows with M.
- mkd2.py and mkd2.log: box numbers by the exact recursion.
- locate.log: where the nearest zeros sit.
- race.py and race.log: Green function bounds and the race.

Each run took under a minute and under 620 MB, one program at a time. Nothing committed, nothing running.
Credit: (Z_term), Lemma Z' and the 45-degree kill are from zeros/ZEROS.md and zeros/referee1; the Green-function form of the gap is FLOW Theorem 4.
