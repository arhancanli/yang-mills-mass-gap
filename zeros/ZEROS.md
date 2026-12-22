# ZEROS: is the zero-free hypothesis (Z_w) of tools/TOOLS.md true?

Lane zeros, 22 Dec 2026 14:3x +0400. NOT REFEREED. PROVED = proof written here. COMPUTED = floating point, no error bound. MODEL = physical argument. OPENED = read by me.
b = 4/g^2, C_0 = 3 pi^2/11 = 2.692 (4D SU(2)), sigma = string tension, m = mass gap, phi = C_0 Im b = angle of the complex length n/xi.

## 0. Verdict
1. **(Z_w) at the needed width (0.467 for D = 1, 0.389 for D = 2) is false if the string tension exists and scales as asymptotic freedom says.** The zeros of Z_n at n >> 1/sqrt(sigma) then lie near |Im b| = **pi/(4 C_0) = 0.292**
   (45 degrees), not pi/(2 C_0) = 0.584 (90 degrees). TOOLS.md section 2 ("honest limit") and section 0.3 used the mass gap and forgot the flux tubes that wind around the torus. Status: MODEL for Z_n itself; PROVED for the pair {Z_n, twisted Z_n} (Lemma F),
   given strong coupling and the upper bound sigma <= e^(-(2 C_0 - eps) b).
2. Why 45: the torus partition function contains wound tubes of weight e^(-sigma n^2). sigma scales with dimension 2, so at complex b it turns by 2 phi and Re sigma < 0 beyond phi = 45 degrees. A particle weight e^(-m n) turns only by phi.
3. Exact models agree. 2D SU(2): zeros tend to Re sigma = 0. Migdal-Kadanoff SU(2) in d = 4 (confining at every b, slope C = 2.74): in a fixed window of b, zeros sit at Im b = 0.283 to 0.290 while n sqrt(sigma) grows to 10-20; prediction 0.287. In d = 2, where there are
   no tubes, the same recursion gives 90 degrees.
4. So T1 + T2 as combined in TOOLS.md section 4 needs D > 4, and the Wilson action is expected to give at most D = 2 (errors of order a^2, MODEL). **That combination is closed at this tier.** Lemma Z and Lemma T themselves stand.
5. **Weakened form that survives: (Z_term), section 5.** Zero-freeness of ANY fixed positive width delta, for ONE pair of boxes M, 2M on the terminal (blocked) lattice, uniformly in the depth K. No length race, and (C_D) is not needed. OPEN. All data below are compatible with it.

## 1. Published zeros, 4D SU(2), Wilson action
| Source | n = 4, lowest zero | n = 6, lowest zero | Remark |
|---|---|---|---|
| Alves-Berg-Sanielevici 1992, as quoted in 0708.0438 (SECOND-HAND) | 2.23 + 0.155 i | | 0708.0438 calls its reliability unclear |
| Denbleyker et al. arXiv 1005.1993, Fig. 3 (OPENED, read off the plot, +-0.01) | 2.19 + 0.165 i | 2.28 + 0.168 i | further zeros above, near-vertical lines |
| Denbleyker et al. arXiv 1112.2734, Fig. 3 right (OPENED, read off, +-0.005) | 2.197 + 0.150 i | 2.314 + 0.122 i | roots of f'' at 0.077 and 0.091; no numbers in the text |
| This lane (section 4) | 2.204(3) + 0.137(4) i | | reweighting; own error estimate |

No table and no volume above 6^4 for SU(2) was found (8^4 only for U(1), whose zeros pinch at b = 1.0113(2)).
**What the data say.** For 2.2 <= Re b <= 2.31 there are zeros at Im b = 0.12 to 0.17, far inside 0.389. The two papers disagree at n = 6 by 0.046, about ten plotted errors. The real part moves right by 0.09 to 0.12 from n = 4 to 6, close to the shift of the deconfinement
coupling b_c(n) (2.299 to 2.427, SECOND-HAND, from memory). So it is a zero at fixed n sqrt(sigma) near 2, not at fixed b.
**What they do not say.** Nothing about n >> 1/sqrt(sigma) at Re b >= 2.3, which is the region of (Z_w). The abstract sentence "stabilise at a distance larger than 0.15" is about these two sizes and is already below 0.389.

## 2. Exact and hierarchical models
**2D SU(2), n x n torus (COMPUTED from the exact formula Z = sum_k (2 I_k(b)/b)^A, A = n^2).** Here sigma = 3/(2b), power scaling, so the natural region is a wedge. In t = A/(2b) the zeros of 1 + sum e^(-t(k^2-1)) have |t| = 1.12, 2.81, 5.18, ... at angles 82.9, 88.2, 88.5 ... -> 90 degrees in sigma,
i.e. 41 -> 45 degrees in length. Lowest zeros: n = 4: 2.059 + 7.000 i, n = 8: 4.122 + 28.576 i. A strip of any fixed width is free here only because Im b grows like n^2.

**2D O(4) (gap a theorem in the cited manuscripts; C_0 = pi; D = 2 needs 45 degrees).** n = 2 exact, n = 3..6 Monte Carlo reweighting (at 3 sigma or more on a circle around the zero). phi = (local slope d log xi/db) x Im b, first order; xi measured.
| n | zero b | n/xi | phi |
|---|---|---|---|
| 2 | 0.58546 + 1.1528 i (exact) | | |
| 3 | 1.005(1) + 0.890(1) i | 2.91 | 83 |
| 4 | 1.203(2) + 0.757(2) i | 2.83 | 68 |
| 5 | 1.335(6) + 0.667(3) i | 2.86 | 64 |
| 6 | 1.431(8) + 0.616(9) i | 2.91 | 64 |

n/xi is constant: this zero moves right as log n at a fixed complex value of n/xi. Leading estimate, vacuum plus one particle winding once, 1 + (8/pi) x K_1(x) = 0: 62.1 degrees, then 76.9, 81.1, 83.1 -> 90. So here Im b falls from above 0.5 towards about 0.35 for the zero at
n = 3 xi, and tends to 0.5 only for n >> xi (MODEL). The strip needed in 2D (45 degrees, 0.25) is free in all this data. In 2D the scheme passes; the obstruction is special to flux tubes.

**Large-N type models with one global constraint (COMPUTED, exact polynomials).** O(N): n = 2..8, N = 2, 4: lowest angle 88 to 169 degrees. Gross-Neveu type (vacuum energy of the opposite sign, two competing saddles): zeros at 21 to 28 degrees for n of order xi and 43 to 50 degrees at larger n,
although Re m > 0 up to 90 degrees; the two saddles cross at exactly 45. (Its discrete symmetry is broken, so it fails the box test anyway.) It shows that asymptotic freedom plus a mass does not give 90 degrees.

**Migdal-Kadanoff SU(2) (partition function of a hierarchical lattice; every real b flows to confinement; COMPUTED).**
- d = 4: slope C = log 2/shift = 2.74 at larger b (true theory 2.69). Re [sigma(b+iy)]/sigma(b) at y = .05,.10,.15,.20: 0.963, 0.856, 0.686, 0.460; cos(2 C y): 0.963, 0.854, 0.682, 0.459. The basin of confinement ends at y = 0.280 (one full period of Re b); pi/(4C) = 0.287.
- Zeros of Z_n in the FIXED window 1.90 <= Re b <= 2.16: n = 2^6, 2^7: none below 0.34. n = 2^8: 8, lowest 0.2846. n = 2^9: 39, lowest 0.2826. n = 2^10 (n sqrt(sigma) = 10 to 20): at least 27, lowest 0.2901 (the grid no longer separates all).
  So the zeros arrive when n passes a few 1/sqrt(sigma) and stay. (Z_w) is false in this model for every w > 0.29, for n >> correlation length.
- d = 2 spin version: C = 4.05, window 1.90 to 2.08, n = 2^14: lowest 0.3905; pi/(2C) = 0.388, i.e. 90 degrees. Same program, no tubes, no 45.

## 3. Where the zeros lie in 4D
**General form (MODEL).** log Z_n = n^4 f(b) + F(n Lambda(b)), Lambda ~ e^(-C_0 b). Every zero x_j = |x_j| e^(-i phi_j) of the continuum torus function gives, for every large n (Hurwitz), a zero of Z_n at Re b = (log n - log|x_j|)/C_0 + O(log b), Im b = phi_j/C_0.
1. *n of order one length.* 1 + 6 eta(i)^-4 (s/2pi) e^(-s) = 0, s = sigma n^2 (six planes, one tube, two transverse directions; two-tube terms dropped, so rough): n sqrt(sigma) = 2.21, 3.35, 4.18, 4.87 at 29.0, 36.1, 38.6, 39.9 degrees. Mapped to b with published tensions
   (SECOND-HAND): 2.16 + 0.20 i for n = 4 and 2.31 + 0.17 i for n = 6, against 2.20 + 0.14..0.165 i and 2.28..2.31 + 0.12..0.17 i in section 1. First-order angles of the data: 20 to 27 degrees. Hence, for every large n, a zero with Im b about 0.14 to 0.19 near b_c(n) - 0.1.
   **These do not hurt (Z_w)**: they have n sqrt(sigma) near 2, so Re b > b_K + w once M is larger than about 8/sqrt(sigma). They would hurt any version asked down to n of a few correlation lengths.
2. *n >> 1/sqrt(sigma), i.e. all smaller b at fixed n.* THIS is the danger. The finite part of log Z_n contains c s e^(-s). If Z_n had no zero at an angle phi > 45 degrees, log|Z_n| <= 6 n^4 |b| and Borel-Caratheodory would bound log Z_n by a power of n there; but the continued term
   has size exp(|s| |cos 2 phi|). So zeros enter near 45 degrees at every b from the scaling region up to b_K, denser as n grows. For phi < 45 the terms are small and nothing in this argument produces zeros.
3. *Moderate b (2.2).* Im b = 0.14 at n = 4. A bounded stretch, harmless as TOOLS.md says.

**Lemma F (PROVED here, given (S')).** Let Z_n^tw be the partition function with one centre twist (-1 on one coclosed stack of plaquettes in one plane). (S') [polymer expansion]: |log(Z_n/Z_n^tw)| <= C n^4 e^(-c n^2) for complex |b| <= b_0. (Links are integrated out only if an even number
of half-integer representations meet, so half-integer plaquettes form closed mod-2 surfaces. A cluster feels the twist only if it contains a surface that winds, and that has at least n^2 plaquettes.) If Z_n and Z_n^tw have no zero in a domain Omega as in Lemma Z, then
   **|log(Z_n(b)/Z_n^tw(b))| <= A n^4 exp(-c omega n^2),** with the omega of Lemma Z.
Proof: log Z_n and log Z_n^tw are analytic on Omega, vanish at 0 and have real part <= 6 n^4 |b|. Repeat steps (i) to (iii) of Lemma Z for their difference, with e^(-c n^2) in place of e^(-c n). QED
*Consequences.* (a) A strip of half-width w for all large n gives twist tension >= c(w) e^(-pi b/(2w)). (b) So if the tension is <= e^(-(2 C_0 - eps) b), a strip with w > pi/(4 C_0 - 2 eps) is impossible for the pair: Z_n or Z_n^tw has zeros in it for arbitrarily large n.
(c) The bound is sharp in the scaling law, and flux weights alone would need only half the width: w > (pi/(4 C_0))/(1 + D/4) = 0.233 (D = 1) or 0.195 (D = 2), below the limit 0.292. This gives at most the flux half of (*): by Theorems A, A' of CORE.md flux ratios near 1 do not force the box test.
*Must-fail check.* U(1), large b: the twist ratio does not tend to 1, so zeros must pinch, as they do. theta = pi: (S') fails at b = 0.

## 4. Own 4D run (evidence only)
Heat bath plus over-relaxation, 4^4, runs at b = 2.19, 2.19, 2.21, together 2.18 million sweeps: lowest zero 2.204(3) + 0.137(4) i, |Z| at least 4.2 noise units on a circle of radius 0.015-0.02 around it. Higher zeros are not resolved: |Z|/Z(Re b) is 0.002 at Im b = 0.13 and equals the noise
beyond 0.15. 3^4: 2.065(3) + 0.211(3) i. 2^4: 1.781(3) + 0.473(3) i. 6^4 is out of reach of plain reweighting.
**Checks.** Exact 2x2 O(4) zero 0.5855 + 1.1528 i against 0.5837(9) + 1.1525(8) i. Planted error (Haar acceptance step dropped): 0.5924(11) + 1.1739(11) i, caught at 19 errors. 2D gauge mean plaquette 0.43315 against exact 0.43313. 4D at b = 0.5: 0.12396 against 0.12370.
Hierarchical model: a second program (Clebsch-Gordan products, 40 digits) finds winding number 1 around the n = 16 zero 1.07082 + 0.34497 i; with a planted recursion error it finds 0. The 45-degree window itself was done with one program.

## 5. The weakened form and its effect on Lemma Z
Table (4D SU(2)): largest width compatible with the scaling law 0.292.
| Input | exponent from Lemma Z or F | needed w, D = 1 | D = 2 | possible |
|---|---|---|---|---|
| box test D_b, bare coupling | pi/(2w) >= 2 C_0 | 0.467 | 0.389 | no; only for D > 4 |
| flux ratio, bare coupling | pi/(4w) >= C_0 | 0.233 | 0.195 | yes, but only the flux half |

**(Z_term) [OPEN].** Let rho_K(U) > 0 be the density of the blocked field on M^4 unit blocks at depth K, terminal coupling h in the window of (*), and P_K(t, M) = int rho_K^t dU (Haar), so P_K(0, M) = 1. There are delta > 0 and K_0, independent of h, such that P_K(t, M) and P_K(t, 2M) have
no zero for t within delta of [0,1], all K >= K_0, for one M larger than an explicit M*(delta, constants below).
**Lemma Z' (PROVED, same proof as Lemma Z).** Assume, uniformly in K: (i) log P_K(t,M) <= c M^4 for real t in [-t_0, 1+delta], delta <= t_0 (and the same for 2M; the negative t need a lower bound on rho_K); (ii) (S) for P_K at |t| <= t_0: |16 log P_K(t,M) - log P_K(t,2M)| <= C M^4 e^(-c_1 M); (iii) (Z_term). Then D_{b_K}(M L^K) <= A M^4 exp(-c_1 omega M), with A and omega depending only on
delta, t_0, c. (The bulk factors of the blocking cancel in D; the path has length 1 for every K, so omega does not shrink.) With M such that the right side is below the threshold, this is (*) with R_0 = M.
- Gain: any delta will do, so the 45-degree limit and the finite-size zeros are harmless; no exponent has to be matched; (C_D) drops out.
- Price: rho_K is not explicit. (i), (ii) and the positivity need the terminal description of the 15 Nov text with large fields under a power t (NOT CHECKED). (Z_term) asks for one box pair but uniformly in K; K -> infinity is a statement about the continuum torus function.
- Cheaper test case: replace rho_K by the Wilson weight on M^4 at 0 <= b <= h. Then (Z_term) reads "no zero within delta of [0,h] for M and 2M". Known lowest Im b: 0.47, 0.21, 0.14, 0.12-0.17 for n = 2, 3, 4, 6; the tube picture predicts about 0.14 to 0.19 for the later finite-size zeros.

## 6. Limits of this note
- The kill of (Z_w) for Z_n itself rests on an area law with the asymptotic-freedom scaling and on continuing one term. It is not a theorem about 4D SU(2). If the true tension did not scale, (Z_w) would lose its purpose too, since C_0 enters both sides.
- Tensions, b_c(n) and the 1992 zero are second-hand. Zeros from the papers were read off plots.
- Next: (1) referee Lemma F and point 2 of section 3; (2) (i) and (ii) of Lemma Z' from the 15 Nov text; (3) delta for the Wilson test case at M = 6, 8 with a density-of-states method.

Files: exact_models.py/.log, mk.py/.log, mk2.py/.log, mk3.py/.log, predict.py/.log, mc.c, mcx.c, rw.py, comb.py, mc.log, h/ (histograms, 2 MB), downloads/ (three papers, data only). In mk.log and mk2.log the "bulk" lists are zeros of the normalising factor c_0(F_k^4), a one-plaquette closing,
and the "shift per doubling at b=3..16" line of mk.log is a one-step transient, superseded by mk2.log. The "2D O(4) predicted zeros b" lines of predict.log use a cubic extrapolation far off the axis and are not used. Nothing committed.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
1. Verdict 1 is weakened: for Z_n alone the failure of (Z_w) beyond 45 degrees is EXPECTED, not proved. Every proved version needs (UT), an upper bound on the string tension at large b, itself unproved. Lemma F is correct for the pair (Z_n, twisted Z_n).
2. In the tube limit the statement holds for Z alone: dominance on a region wider than 0.292 for all large slices contradicts (UT). 3. Summing over twists or unequal sides gives no larger angle.
4. The list of hierarchical zeros was incomplete (126 at 2^9, lowest 0.2749); the conclusion gets stronger. The one-tube zeros in section 3 item 1 are a truncation artefact and are withdrawn.
5. (Z_term) needs a factor exp(-E_K M^4), the same for M and 2M; its input (ii) is an open lemma.
