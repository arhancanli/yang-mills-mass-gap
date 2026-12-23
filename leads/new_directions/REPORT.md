# New directions on the core: an independent search

**Correction (23 Dec 2026, after a note from the coordinator; read this first).**
- *What changes.* Idea 1 is closed at this tier, and it was closed before I wrote it.
  - The window (0.389, 0.583] of section 1 is an upper limit computed from the gap alone.
  - Flux tubes that wind around the torus have weight exp(-sigma n^2), and sigma turns by twice the angle of the gap. So the strip cannot be wider than pi/(4 C_0) = 0.292, below the 0.389 that Theorem A needs.
- *Status of the 0.292 limit* (zeros/referee1):
  - EXPECTED (MODEL) for Z_n alone on cubes;
  - PROVED, given an upper bound (UT) on the string tension, for the pair (Z_n, twisted Z_n) and for Z alone in the tube limit;
  - checked on the hierarchical SU(2) model in d = 4: lowest zeros 0.2846, 0.2749, 0.2734 against pi/(4 C) = 0.287.
- *Why my test missed it.* The 2D O(N) model has no tubes, so it could not see this.
- *Credit.*
  - zeros/ZEROS.md (with Revision 1 and zeros/referee1/REPORT.md) has this kill, and its Lemma Z is the strip form of my Theorem A.
  - gap-flow/FLOW.md Theorem 4 (gap at least the Green function of the zero-free region; for a strip, m >= 4 log coth(pi b/(4h))) has the same exponent pi/(2h) as my Theorem A. My Theorem B is the gap-only version of the zeros/ limit.
- The surviving weakening, (Z_term), is examined in leads/z_term/REPORT.md.

23 Dec 2026. One agent, NOT REFEREED. Marks: PROVED (full argument here, relative to the files named), CHECKED (floating point), MODEL, QUOTED (read only in search summaries, not in the papers).
I read PAPER sections 7 to 9, routes-v2/ROUTES2.md and the verdicts of coarse/, response/, vacuum-field/ and truncation-test/ (with their revisions), plus my own reports. I did not read routes-v3/.

## 0. Verdict

**None survives as a route that is easier than the open statement.** One direction is new to our files as far as I can see, passes all five filters, and passes its cheap test. It is a *strengthening* of form 2, not a weakening, so by criterion (3) it does not survive as a route. I report it because it explains the 3/2 margin geometrically and gives one PROVED no-go on complex couplings.

**Idea 1: analytic continuation in the coupling.**
- Suppose the box number P(L;b) extends analytically and stays bounded by some M, uniformly in L:
  - on a strip |Im b| < h at large Re b, with h > 0.389;
  - and on some connected neighbourhood joining that strip to the strong-coupling segment, where P is already proved small.
- Then form 2 follows, by the two-constants theorem (Theorem A).
- The exponent comes from conformal geometry: log X(b)/b tends to pi/(2h). The bar 4.0376 corresponds to h = 0.389.
- Conversely, no such strip exists with h > pi/(2 C_0) = 0.583. Otherwise the proved lower bound on the length would be violated (Theorem B, PROVED relative to LADDER Corollary 2).
- So the margin 3/2 of the paper becomes a window of strip widths, h in (0.389, 0.583].
- *Test (exact, N = infinity O(N) model in 2D, CHECKED):* the strip of uniform boundedness is exactly the natural one, |Im beta| < pi/(2C) = 1/4. Inside it, P decays as the box grows; outside, it does not.
- *Literature (QUOTED):* SU(2) Fisher zeros near the crossover sit at Im b of about 0.15 and seem to stabilise there as the volume grows. That is a neck of bounded length, which costs only a constant.

Ideas 2 and 3: none of my other candidates got past the filters on paper (section 3).

## 1. Idea 1 in full

**(1) Statement.** Uniform boundedness of the box number in a complex strip of coupling of half-width h > 0.389, connected to strong coupling, implies form 2.

**Theorem A. PROVED, from the two-constants theorem of complex analysis (classical, QUOTED).**
- *Hypotheses.* Let D be a connected open set containing:
  - the real segment E = [0, b_E] (b_E = 0.91, or any segment where the box number is proved small);
  - the half-strip {Re b > b_1, |Im b| < h}.

  Suppose, for every L >= L_0 and every b in D:
  - (i) Z(L;(2L)^3; b) and Z(2L;(2L)^3; b) do not vanish;
  - (ii) |P(L;b)| <= M;
  - (iii) on E, P(L;b) <= A e^(-cL). This is proved, relative to the files named: SEEDS gives P(2;b) <= 0.0444 for b <= 0.91, and Theorem 3.0 then gives decay in L.
- *Proof.* log|P(L;.)| is subharmonic on D \ E, bounded by log M on the boundary of D and by log A - cL on E. So for real b in D: P(L;b) <= M^(1 - omega(b)) (A e^(-cL))^(omega(b)), where omega is the harmonic measure of E. In a half-strip of width 2h, omega(b) >= kappa e^(-pi b/(2h)); the neck between E and the strip changes only kappa.
- *Conclusion.* P(L;b) <= 0.058 once L >= L*(b) of order e^(pi b/(2h)). Theorem 3.0 and Lemma 3.1 of the paper then give the trace bound with limsup log X(b)/b <= pi/(2h). This is below (3/2) C_0 = 4.0376 iff h > 0.3890. QED

**Theorem B (no-go). PROVED, relative to LADDER Corollary 2 and (iii).** For h > pi/(2 C_0) = 0.5835, hypotheses (i) and (ii) cannot both hold on any such D.
*Proof.* Theorem A would give passing sizes T*(b) <= C e^(pi b/(2h)). Theorem 3.0 would then give S(n;(2n)^3) <= 1/180 at n of order 1000 T*(b), so limsup (log n)/b <= pi/(2h) < C_0. LADDER Corollary 2 says the limsup is >= C_0. QED
*Meaning.* At large b the SU(2) box number must have singularities or be unbounded within 0.583 of the real axis. This is a rigorous consequence of asymptotic freedom, as encoded in Corollary 2, about complex couplings.

**MODEL for where the edge is.** In the scaling region P is approximately F(L m(b)), with m proportional to e^(-C_0 b) b^(0.42). For complex b = b_r + i eta, arg m is about -C_0 eta. Decay e^(-mL) needs Re m > 0, so eta < pi/(2 C_0). The expected strip is exactly the one at which Theorem B bites, and Theorem A needs 2/3 of it.

**(2) Property of pure SU(2) at theta = 0 that it uses.** No phase boundary in a complex neighbourhood of the coupling axis, uniformly in the volume (a crossover in the complex plane), together with smallness at strong coupling. The five filters:
- *U(1), Z_2:* a transition at finite b, where the Fisher zeros pinch the real axis (QUOTED, standard), so no connected D exists. Theorem A itself shows (i) or (ii) must fail there, since the Coulomb phase has no gap.
- *Metastable second phase (first order):* zeros pinch at the transition.
- *theta = pi:* (iii) fails, because D >= 4 log(4/3) at every coupling (CORE).
- *Massless adjoint matter:* no gap, so by Theorem A, (i) or (ii) must fail on every candidate D.

**(3) Is it the open statement in disguise?** Not equivalent: it implies form 2, and form 2 does not imply it.
- *Better than the walls:* it asks only for boundedness, with no constant to fit and no smallness anywhere, and it needs no comparison of actions, no local norm and no factor of the volume.
- *But it is stronger than form 2:* it must control the complexified theory at the scale 1/m, which is the same middle range where nothing is small.
- *No tool proves it:* zero-free regions are proved by cluster expansions (small parameter) or by Lee-Yang-type theorems (ferromagnetic, complex field). Neither is available at complex temperature in the crossover.
- So it fails criterion (3) in the sense of the request. What it adds:
  - a translation of the 3/2 margin into strip widths (0.389 against 0.583);
  - a PROVED no-go on complex couplings (Theorem B);
  - a real-variable equivalent that can be measured: uniform Cauchy bounds |d^n P/db^n| <= M n! h^(-n). These are uniform bounds on 2 kappa_n(S; B_1) - kappa_n(S; B_2), the cumulant differences of the action, generalising Theorem V of RESPONSE to all orders.

**(4) Cheap decisive test, run now (largeN.py, largeN.log, 3.5 s).**
- *Setup:* the 2D O(N) model at N = infinity, exact saddle on the tori L x 2L and 2L x 2L. It is asymptotically free with a gap at every coupling, m proportional to e^(-2 pi beta), so C = 2 pi and the natural half-width is 1/4. The saddle is continued in Im beta from the real one in steps of 0.005.
- *What would kill the idea:* singularities or unboundedness well inside the natural strip, for example from the finite-volume saddle or from Fisher-zero analogues.

**(5) Result. Passes.** |P/N| at L = 256 (values for L = 8 to 128 in the log):

| beta | xi | eta = 0 | 0.10 | 0.20 | 0.23 | 0.27 | 0.30 |
|---|---|---|---|---|---|---|---|
| 0.5 | 4 | 3e-11 | 3e-11 | 1.1e-8 | 1.4e-3 | 4.5 | 7.5 |
| 0.7 | 14 | 1.3e-7 | 3.8e-6 | 0.027 | 0.64 | 2.95 | 4.8 |
| 0.9 | 50 | 0.024 | 0.065 | 0.91 | 1.9 | 3.7 | 5.1 |

- *Inside the strip* (eta < 1/4): bounded at every L. The largest value is 1.9; P peaks near L of about xi/cos(2 pi eta) and then decays.
- *Outside* (eta > 1/4): no decay. The argument of lambda approaches -pi, which is Re m = 0.
- So the uniform strip is the natural one, with nothing closer, and the conformal rate pi/(2h) tends to C as h tends to 1/4: sharp.

For SU(2) the decisive test would be the cumulant differences above, at b of 2.5 to 4 and T = 2 to 4. It needs Monte Carlo of high cumulants and was not run (machine busy, and T = 2 is too small to see the scaling region).

**Literature (QUOTED from search summaries; the papers were not read).** The Iowa group (Meurice, Velytsky, Denbleyker and others) put SU(2) Wilson Fisher zeros on L^4 near 2.23 + 0.155 i (L = 4). They stay away from the real axis and seem to stabilise at Im of about 0.15 as L grows to 6. That is consistent with (i) near the crossover, as a neck of half-width about 0.15 and bounded length. I found nothing on zeros at large b.
Sources: https://arxiv.org/abs/0810.1792, https://arxiv.org/abs/1005.1993, https://arxiv.org/abs/1112.2734.

## 2. What would make Idea 1 a route

The missing step is (ii) on the strip at large b. The only property that can give it is the absence of a complex-coupling phase boundary in the scaling region, uniformly in the volume. I know no method for that which does not already control the crossover. I would not start a lane on it. I would put Theorem B and the strip translation of the margin into the paper's section 7.3, as a statement of what any proof must respect.

## 3. Dropped on paper (filters and arithmetic; no test needed)

- **One-sided curvature of log xi(b) plus a slope at one coupling.** If log xi(b) were concave, a slope below 4.04 at one b would give form 2. *Dropped, CHECKED arithmetic:* two loops give xi proportional to e^(C_0 b) b^(-beta_1/(2 beta_0^2)), with beta_1/(2 beta_0^2) = 51/121 = 0.4215. So (log xi)'' = +0.42/b^2 > 0, convex at large b, with slope below C_0 and rising. The crossover slope is above C_0 (about 3.5 from Euclidean data, QUOTED from memory). So the slope is not monotone and neither one-sided form holds.
- **Area law implies a gap.** False with massless adjoint fermions, which confine and are gapless. A pure-gauge version would need the area law at weak coupling, which is as open as the gap and has the same 3/2-type margin (string exponent 2 C_0 = 5.38 against 8.07).
- **theta-positivity (Vafa-Witten type), finite-size criteria for the vacuum diffusion (Martinelli-Olivieri type), electric-basis positivity.**
  - The first and third are shared with U(1) (positive measure, stoquastic in the electric basis) and say nothing about a gap.
  - The second needs conditional gaps for every boundary field (excluded: vacuum-field 32/3 > 4.04, ROUTES2 F2). With typical boundaries only, it is (FG) or form 4 of coarse/.

## 4. Self-review

- Theorem A uses the two-constants theorem in its standard form; the bound on the harmonic measure of a segment seen from a far point of a half-strip is classical (QUOTED, not rederived).
- Theorem B is only as strong as LADDER Corollary 2 and the strong-coupling input. Both are relative to texts with one internal referee each.
- The large-N test continues the saddle along one path. A second sheet could carry a different continuation; inside the strip no Newton step failed and the values are smooth in eta.
- The MODEL for the edge (arg m = -C_0 eta) ignores b^(0.42) and finite-volume level crossings, which make single levels branch near the real axis. Z itself is entire in b at finite volume.

## Files

largeN.py and largeN.log. Nothing running, nothing committed.
