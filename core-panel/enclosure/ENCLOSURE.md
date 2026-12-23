# ENCLOSURE: what kind of object can be enclosed at order-1 coupling?

Panel member "enclosure", 23 December 2026, 10:02 to 10:50. Not refereed. 4D SU(2), weight exp(b sum a0(U_p)), a0 = tr/2, b = 4/g^2.
PROVED = full argument here; QUOTED; CHECKED (exact or ball arithmetic); MEASURED = Monte Carlo or floating point; MODEL; OPEN. No novelty is claimed.

## 0. Verdict in three lines
1. **None survives as a route to the open statement.**
2. One finite computation could cover all b up to infinity: the logical form is clean (Lemma 3) and the ball exists in the hierarchical model. In four dimensions there is no such ball in a norm that is uniform over fields: after ONE block step from b >= 3 the block law is not quasi-local at special block fields (MEASURED). In the mean-square norm we know no uniform step, and a dictionary needs 10^25 to 10^36 numbers per tensor (MODEL).
3. Semidefinite certificates can bound P itself, one certificate for a whole interval [0,b] (done for a ring of four SU(2) rotors), but they can never bound a decay rate directly (Proposition 2), and at T = 6 they are a factor of about 10^4 short in accuracy.

## 1. Intuition
- *Two ways only* to get all distances from finite data: (i) positivity, that is P on a finite torus; (ii) a mixing condition for a finite box, uniform in what surrounds it. (ii) has a real advantage: errors of the conditional laws cost no volume factor. It is also the one that dies in 4D.
- *Which norm?* The sup norm over all fields is contracted by a step when each block has finitely many variables (hierarchical model: factor 1/16). On a lattice the fine variables inside a FIXED block field form an infinite system, which can have a phase transition of its own. The mean-square norm gives rare fields their small weight, but there the price is the number of states.
- *Extremal block field:* V* = central signs with every block plaquette equal to -1. The fine field must turn by 180 degrees around each block plaquette and has to choose an axis. Choosing an axis everywhere is a broken rotation symmetry; a continuous symmetry can break in 3D and 4D and not in 2D. **So 2D rehearsals (O(4), SU(2) x SU(2) rotors) cannot see this failure.**
- *Units.* S(k) below is a squared mean spin per block site (0 to 4); shifts of beta are read on the bare coupling.

## 2. Idea A: conditional laws in place of an action
**Statement.** Describe the block theory by the law of one block link given its surroundings, distance = sup over surroundings of the total variation. If a finite-range reference law satisfies a Dobrushin-Shlosman box condition with a margin, a whole ball around it decays exponentially, with a radius that does not depend on the volume (QUOTED, standard).
**Property used:** none beyond a finite correlation length for all surroundings. **Not a disguise:** the mixing is asked of an explicit reference at one coupling. **Filter most at risk:** "bounds asked at every field". It fails there.

**Lemma 1 (PROVED).** Let pi be the conditional law of a block link under the exact block measure. Suppose there are delta > 0 and a field V* such that for every box and every tolerance there are two sets of surroundings of positive probability, both within the tolerance of V* in the box, for which pi differs by at least delta in total variation. Then every law gamma that is continuous at V* in the product topology (every finite-range continuous law, every uniform limit of such laws) satisfies ess sup |pi - gamma| >= delta/2.
Proof. delta <= |pi(w) - gamma(w)| + |gamma(w) - gamma(w')| + |gamma(w') - pi(w')|; the middle term tends to 0 as box and tolerance are improved. QED. *Extremal:* gamma = the average of the two limits, equality.
*Link with order.* At V* the surroundings leave a global rotation U -> gUg^-1 free. If the fine field at fixed V* has long-range order, a distant change of V picks the axis, and the log density of the block link has gradient kappa <w>, with w the vector part of (double link) x V*^-1. This is the mechanism of van Enter, Fernandez and Sokal (J. Stat. Phys. 72 (1993) 879).

**Test (bg.c; bg.log, bg2.log, bg3.log).** Block link = straight double link with the normalised kernel exp(kappa a0(U1 U2 V^-1)), kappa = 8b, V = V*, fine torus N^4, L = N/2 block sites a side. S = largest squared Fourier coefficient of w over the 16 corner momenta. Disorder: S ~ L^-4. Order: S constant.
| b | S, L = 4 | L = 6 | L = 8 | L = 12 | reading |
|---|---|---|---|---|---|
| 2.3 | 0.0032 | 0.0006 | 0.0002 | | disordered, from both starts |
| 2.6 | | 0.0008 | | | disordered |
| 2.8 | 0.0084 | 0.0011 | | | disordered |
| 3.0 | 0.030 hot, 0.084 cold | 0.003 | 0.0004 hot, **0.084** ordered start | | two metastable states |
| 3.5 | 0.152 to 0.156 | 0.152 | 0.147, from a hot start | **0.151** | ordered |
| 4.0 | 0.190 to 0.192 | | 0.188 | **0.187** | ordered |
| 6.0 | 0.267 | see note | 0.265 | | ordered |

V = 1 instead of V* (b = 2.3 to 10): white noise at every b. Softer kernel kappa = 2b: ordered at b = 4 and 6 (0.67, 0.79 at L = 6). Checks: plaquette 0.603 at b = 2.3 without kernel; b = 0: 1.2305 for the exact 1.2289.
*Honest notes.* L = 12 was started from a tiled ordered field with 250 + 150 sweeps: it shows that order persists, not that it is the stable phase; at 3.5 the hot start at L = 8 reached it by itself. Some other runs (b = 4, L = 8 hot and L = 12 from U = 1; b = 6 and 10, L = 6 and 8) were not in equilibrium (domains, lower plaquette) and are not used.
**Result.** Between b = 2.8 and 3 the constrained system orders, apparently with a jump. The mean |w| per link is 0.22 at b = 4, so kappa |<w>| is about 7: delta is of order one, not small. **For a first step from b >= 3 no continuous conditional law, no absolutely summable list of local terms and no ball around one contains the block theory, in the sup norm (MEASURED + Lemma 1).** It does not explain REMAINDER at b = 2.3, where we find disorder.
*Limits.* One kernel family, one V*, first step only. V* has probability zero; the discontinuity is a statement about its neighbourhoods. For typical V the statement may be harmless ("almost Gibbs", MODEL). At b <= 2.8 the idea is not excluded, but there the sup runs over all fields on a surface of (2T)^3 links, and we know no way to certify it: one block link and its 18 neighbours are 57 real variables; polynomials of degree 4 have 5 x 10^5 coefficients and no small remainder.

## 3. Idea B: semidefinite certificates for P
**Can loop equations and positivity bound a decay rate? No, at any finite level.**
**Proposition 2 (PROVED, given the standard facts on expansions at small b).** Infinite lattice, compact group, mu the Gibbs measure of bS. Let f_1..f_m be the finitely many local functions that occur in a relaxation and h one more local function, no combination of them equivalent to a constant after summing over translates. If b is small (depending on this list), there are s_0 > 0, c > 0 and translation-invariant Gibbs measures mu_s of local actions, |s| < s_0, with mu_s(f_i) = mu(f_i) for ALL i and mu_s(h) = mu(h) + cs + O(s^2). The mixture nu = (mu_s + mu_-s)/2 has exactly the data of mu, so it passes every test of the relaxation, and nu(h; h_x) -> c^2 s^2 + O(s^3) > 0 as |x| -> infinity.
Proof. Add s h + sum t_i f_i to the action. Expectations are analytic in (s,t) and correlations summable (QUOTED). The derivative of (mu_(s,t)(f_i)) in t at 0 is C_ij = sum_x mu(f_i; f_j,x), positive definite by strict convexity of the pressure (QUOTED). So t(s) with fixed data exists, and c is the Schur complement of C in the matrix for (f,h), positive for the same reason. Each mu_s is mixing, so nu(h; h_x) tends to ((mu_s(h) - mu_-s(h))/2)^2. QED
If f_i and h live in one cell, each mu_s is reflection positive in all site planes, so all such conditions together do not help. This is strong coupling, where decay is true: the relaxation cannot prove even that. **Hence decay must come through a criterion on one box, and P is the right target.**

**Smallest instance with a nonabelian group:** ring of four SU(2) rotors, weight exp(beta sum s_i.s_(i+1)), P(2) = 2 log Z(2) - log Z(4). Trick: take beta as a further variable. With y_(m,j) = int_0^1 t^j <x^m>_(t beta) dt the loop equations stay linear, and ONE program bounds int_0^beta <s.s> = log Z(4)/4 from below. It returns a bound on P, not on a plaquette, and covers all couplings in [0,beta].
| beta | order in x, in t | unknowns, equations, largest block | certified bound P(2) <= | exact |
|---|---|---|---|---|
| **0.3** | 4, 2 | 138, 95, 56 | **0.0443054** (below 0.058) | 0.0442943 |
| 1 | 4, 2 | same | 0.425402 (floating point) | 0.425025 |
| 1 | 4, 4 | 230, 189, 84 | 0.425060 (floating point) | 0.425025 |

The first row is **CHECKED**: verify.py, own polynomial code, exact rationals, positivity by LDL^T in ball arithmetic, residual 3.3 x 10^-6 included. Planted error (3 -> 2 in the divergence): bound 109, refused. Time 15 to 165 s. At fixed beta the window for <s.s> shrinks from order 2 to 4 as 0.11 -> 3 x 10^-6 (beta 0.3), 0.37 -> 4 x 10^-5 (1), 0.59 -> 5 x 10^-4 (2).
**In 4D.** An error of 0.01 in P means a relative error of the free energy of about 3 x 10^-5 at T = 2, b = 1.28 (1536 plaquettes in B_2) and 10^-7 at T = 6, b = 2.25 (1.2 x 10^5). The published accuracy for SU(2) in 4D is about 10^-3, in infinite volume, with loops up to length 24 (Kazakov, Zheng, JHEP 03 (2025) 099; QUOTED from memory). Missing: factors of 30 and 10^4, plus all loops that wind around the box. We have no measured rate in 4D, so we give no core hours.
**Property used:** none that separates SU(2) from U(1), being a computation at given b. **Not a disguise:** a finite certificate. **Filter:** none violated, but it says nothing at large b.

## 4. Idea C: one contraction for all couplings, and the dictionary it needs
**Lemma 3 (tube; PROVED).** Let R be the exact block step (P(T; Rx) = P(2T; x)), b(x) a coupling and N(x) >= 0 a distance. Fix b_0, D >= delta > 0, a function r, and U = {b(x) >= b_0, N(x) <= r(b(x))}. Assume (H1) the Wilson theory at b is in U for every b >= b_0; (H2) for x in U with b(x) > b_0 + D: b(x) - D <= b(Rx) <= b(x) - delta and Rx in U; (H3) P(T;x) <= 1/46 for x in U with b(x) <= b_0 + D. Then P(2^K T; b) <= 1/46 with some K <= 1 + (b - b_0)/delta, for every b >= b_0. If delta > 0.1717 this is form 2.
Proof. Iterate (H2) until b(x) <= b_0 + D, then (H3). QED
So b needs no accuracy, only a drop; all accuracy sits in N. (H3) is one compact set. (H2) is one analytic inequality for b >= b_1 plus finitely many cells on [b_0,b_1].
**Does the ball exist? In the hierarchical (Migdal-Kadanoff) model, yes (MEASURED, mk.py, high precision).** Step f -> (f^(*4))^4 on class functions of SU(2); distance of -log f over ALL angles, between theories that arrive at the same effective coupling after K and after 5 steps:
| arrival coupling | K = 1 | 2 | 3 | 4 | drop per step |
|---|---|---|---|---|---|
| 24 | 5.6 | 0.37 | 0.024 | 0.0015 | 1.01 |
| 6 | 1.07 | 0.082 | 0.0059 | 0.00039 | 1.06 |
| 3 | 0.28 | 0.029 | 0.0023 | 0.00015 | 1.4 |

Factor 1/10 to 1/16 per step, the same at all couplings: all starting couplings end on one curve. N(x) = sup |deviation from a parabola|/(b theta^4) is 0.042 for Wilson and at most 0.016 on the curve. Filters: U(1) stops at a line (drop 0.007 at b = 3.1, 0.0002 or less from 4.1 on), so (H2) fails, correctly; in 5D the coupling grows from b = 3 on, correctly. The model does not see theta or adjoint matter, so its success proves nothing about 4D.
**In 4D, no ball of this kind.** With N uniform over fields, (H1) and (H2) contradict section 2: from b = 3 on, one step leaves every ball of radius below delta/2 around a quasi-local theory. The hierarchical model hides this, because there a block has four variables and cannot order.

**The other norm: mean square, with a finite dictionary (tensors).** The step is known to contract near the trivial fixed point (Kennedy, Rychkov). A computer-assisted version exists in 2D (Ebel, Kennedy, Rychkov, arXiv:2506.03247v2, June 2026): it reaches beta = 0.12 for Ising (critical 0.44) and 0.19 for XY (about 1.12), so even in 2D it does not reach order-1 coupling.
**Lemma 4 (PROVED; Ky Fan).** Cut the torus at one time slice, A = the links of a block there, rho_A = the reduced density matrix, eigenvalues p_1 >= p_2 >= ... A projection of rank N inserted on A changes Z by a relative amount of at least 1 - (p_1 + ... + p_N), whatever the basis; equality for the top eigenvectors. *Escape:* operations acting on two neighbouring blocks before the cut (disentanglers).
Least N for relative error eps at one cut:
| region | 10^-1 | 10^-2 | 10^-3 | tensor entries N^8, work N^15 at 10^-2 |
|---|---|---|---|---|
| free gluons, 1 site (6 massless scalars, MODEL) | 7 | 7 | 28 | 10^6.8, 10^12.7 |
| free gluons, 2^3 sites | 70 | 3 x 10^3 | 7 x 10^4 | 10^28, 10^52 |
| b = 1.9, 1 site, 6 independent cut links (MODEL, label weights guessed around ROUTES2 4.1) | 91 | 1310 | 5822 | 10^25, 10^47 |
| b = 2.3, the same | 3422 | 3.5 x 10^4 | 1.2 x 10^5 | 10^36, 10^68 (about 10^54 core hours) |

Rehearsal in 2D O(4) (trg.py; o4.c is an independent Monte Carlo program), beta = 1.5: P(4) = 1.52, 1.07, 1.56, 1.60 with 5, 14, 30, 55 states; Monte Carlo 1.72(1). With 55 states the error is still about 0.045 in beta (100 s; work grows as N^7). At beta = 1: 0.335 with 30 states, Monte Carlo 0.367(8), about 0.015 in beta. The errors fall from 14 states on, slowly; the value at 5 states is chance, as with the short lists of TRUNCATION.
**Property used:** (H2) with delta > 0.1717 uses asymptotic freedom, (H3) the gap at order-1 coupling at theta = 0. **Not a disguise** in form, but (H2) for the steps from b = 3 to infinity in a norm that works is as open as before. **Filter most at risk:** adjoint matter: one Majorana flavour has a one-loop drop of 0.21 > 0.1717 and two vacua, so only (H3) can exclude it.

## 5. Best survivor and the missing step
None. What can be said exactly is which norm is missing. **Wanted:** a distance N on block theories such that (a) block fields like V* count with their probability, not with their sup; (b) P changes by at most C N, with C free of the volume; (c) one step contracts N transversally by a factor below 1, uniformly for b >= b_0. The sup norm has (c) in the hierarchical model and fails (a). The mean-square norm on closed slices has (a) and (b) (ROUTES2, Proposition 2); (c) is known only near the trivial fixed point, and a closed slice cannot be glued sideways, which brings the dictionary back.
Of use at fixed b only: the interval program of section 3 for 4D boxes with T = 1 or 2.

## 6. Self-review: attack in this order
(a) Section 2 is Monte Carlo; the jump near b = 3 rests on a few metastable runs. (b) The step from long-range order at V* to the hypothesis of Lemma 1 is a standard argument, sketched and not proved here; it needs that distant V can select the axis. (c) Straight double links, not the nested midpoints of KERNEL; V* for that kernel was not run. (d) The two lattice rows of the table of Lemma 4 use invented label weights, normalised to one measured number, and independent links. (e) The second program for the semidefinite bound shares the list of unknowns' names and the dual vector with the first; its algebra is its own. (f) mk.py ran out of precision below b of about 6 on long trajectories; those tails are not used.

## 7. Sources and files
arXiv:2506.03247; arXiv:2107.11464 (Kennedy, Rychkov); arXiv:hep-lat/9210032 (van Enter, Fernandez, Sokal); arXiv:2311.18706 (Fawzi, Fawzi, Scalet: certified thermal averages, no gap bound); arXiv:2610.06272 (October 2026: two-sided ground-state bounds, Z_2 gauge theory, no gap bound in the abstract). Search of 23 December for certificates of a gap or a decay rate in lattice gauge theory: nothing found.
bg.c, run_bg.sh (section 2); sdp.py, mkcert.py, cert.json, verify.py (section 3); mk.py, mk_test.py, trg.py, o4.c, rank.py, cut.py (section 4); logs beside them. In o4.log the rows T = 1 are wrong (a site is its own neighbour) and are not used. About 0.3 core hours in all. Nothing running, nothing committed.
