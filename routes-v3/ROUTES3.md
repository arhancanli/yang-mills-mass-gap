# ROUTES3: map of the wall, seven new directions, their tests

Lane routes-v3, 23 Dec 2026, 10:11 (+0400). Pure SU(2), theta = 0, four dimensions, b = 4/g^2, notation of ../paper/PAPER.md: Z(n;w) = sum lambda_i(w)^n, S(n;w) = sum_(i>=2) (lambda_i/lambda_1)^n, P(T) = 2 log Z(T;(2T)^3) - log Z(2T;(2T)^3).
PROVED = full argument here, **NOT REFEREED**. QUOTED = theorem or fact of others, from memory unless linked. CHECKED = floating point, exact models (logs in this folder). MODEL = expected, not proved. OPEN.
*Open statement* = PAPER 7.1, form 1. Left out on instruction: twisted-flux growth, one-plane or direction-dependent couplings, correlation inequalities for the positive-coupling Wilson action.

## 0. Verdict

1. **None of the seven directions is a route to the open statement.** None separates SU(2) from every massless counterexample.
2. **No single known property of pure SU(2) passes all filters.** Each one is shared by some counterexample (table 1.3). Only a conjunction passes: a positive homogeneous weight e^(bS) on one connected nonabelian group in d = 4 with no other field. In continuum words: positive measure, AND the action density is the only local scalar of weight at most 4, AND it is marginally relevant. No statement at coupling of order one is known that uses all parts.
3. **What survives is a better target, not a method (Theorem 1, section 3, PROVED relative to criterion (b) of the paper).** One hypothesis at one size suffices for a gap in every phase: boxes of EQUAL VOLUME have equal partition functions, up to an error fixed by the (finite) number of states in the cube. Second vacua, metastable phases, Z_2 levels and theta = pi do not violate it. So these filters no longer constrain a proof; the massless ones do. Price: absurdly small constants (10^-344).
4. Two new filters: SU(2) deformed at a root of unity (both ends gapped, one state on the torus, and its U(1) analogue is massless in between, MODEL) and theories with an exactly known box number (2.7).

## 1. The wall map

### 1.1 Approaches and where each stopped
| Approach (folder) | Exact statement at which it stopped | Cause |
|---|---|---|
| Two ends joined by block steps (two-ends, truncation-test) | block action at b of about 2 = short list + remainder below 10^-5 to 10^-6 per site. Measured: at least 0.18; box number of the lists does not converge (shift -0.165, -0.145 at b = 2.5, allowed 0.08) | A |
| Block variables only (coarse, coarse-mc) | the law of the block links passes: equivalent to form 1 given the fine gap. Blocks of half the box side carry 10 to 26 per cent of P | A |
| Response of P to a local change (response) | "no volume factor from a passing box alone": FALSE, exp(2 V_T eps) is sharp. Under (E_j) it is true, and (E_j) carries the gap itself | B |
| Flow of the gap in b (gap-flow, variance) | (E): E_sq[S] - E_grad[S] <= C(b). Equivalent to the gap at every b | A |
| Vacuum law alone (vacuum-field, orbit-curvature) | pointwise strain bound below 2.0188 in the mean. One field bounds ALL levels, strings fall at 2 C_0 = 5.38 > 4.0376 (MODEL); 32/3 at a link with frozen neighbours (PROVED there) | B |
| Zeros in complex b (zeros, one-observable) | zero-free half-width 0.389 or more; strings put zeros near pi/(4 C_0) = 0.292 (MODEL) | B |
| Contradiction from a massless limit (infrared) | every property used holds also for a legitimate massless theory | C |
| Boundedness from the weak side (box-number) | negative parts of 96 n^4 int [u_b'(n) - u_b'(2n)] summable. Would bound P, not make it small | A, C |
| Certified boxes (seeds, certificate) | b of about 1.3; a box is one point (T,b) and says nothing on b -> infinity | A |
| Inequality for all couplings at once (core, wilson-form, independence-bound) | false for strengths 0 and b in a period-2 pattern; one-link facts hold in d = 5 too | C |
| Transport by doublings (ladder, form 3) | one doubling raises b by more than 0.1717 at every size: a restatement for all b | A |

**Common cause.** What is known exactly is of two kinds. (1) Ultraviolet facts with a small parameter: they stop at the scale where the coupling is of order one, which is where P is decided (cause A). (2) Facts true at every coupling (positivity, convexity, symmetry of the sides, exact identities): massless theories share them (cause C). Attempts to add a certificate fail because it is asked of too much at once: all levels, all fields, all sites (cause B). **Missing is one statement of kind (2) that contains the sign of 11 C_A.**

### 1.2 Filters
*Theories (a proof must fail for them).* U: U(1) at weak coupling. Z: Z_2 and finite groups. T: theta = pi. A: massless adjoint matter. 5: five dimensions. H: couplings that depend on position. M: metastable phases. Also: plaquette action ((1+s)/2)^P with P large; SU(N), N >= 5, at the bulk transition; infrared-free theories. New: K = U(1) and SU(2) at a root of unity (2.3); W = theories with an exact index (2.7).
*Methods (a proof may not ask for this).* One bound for all levels at fixed lattice size (flux strings fall at 2 C_0 = 5.38 against the allowed 4.0376); a bound at every field; an error per site times the volume; a finite list of terms that reproduces the action.

### 1.3 Which fact excludes which theory
| Fact about pure SU(2), theta = 0 | Excludes | Shared by, so not enough alone |
|---|---|---|
| connected group: electric energy of a link is of order 1/b, not e^(-cb) | Z | U, T, A, 5 |
| nonabelian simple group | U | T, A, 5, H |
| exact value 11 C_A | A (all matter) | T |
| positive weight | T | U, Z, 5, H, A with a positive measure |
| no local scalar of weight below 4; the action density is the only one of weight 4 | A (phi^2, lambda lambda) | T, and U for scalars |
| ... and no field of weight 2 or 3 at all | A, U | T |
| dimensionless coupling, d = 4 | 5 | U, T, A |
| one homogeneous coupling | H | U, Z, 5 |
| one-link law with one maximum in every surrounding (wilson-form) | large P, SU(N >= 3) | U, 5 |
| weight is a mixture of heat kernels at random times (2.4) | large P; SU(3) at small b | U, 5 |
| charge odd with positive probability | massless fermions, T | adjoint scalars (infrared, Revision 1) |

**Pass all:** only conjunctions. Smallest found: {positive weight} and {no field of weight 2 or 3, action density marginally relevant} and {homogeneous, d = 4}. The second item is an ultraviolet fact; no proved way to use it at the scale R_0. **Not passed by any proved fact:** M away from the ultraviolet limit. The only protection we know there is numerical (no bulk transition seen for N <= 4). Large P and N >= 5 restrict statements at intermediate bare b (form 3), not form 1.

## 2. Seven directions

### 2.1 Geometry of flat tori: boxes of equal volume, sheared boxes
**Wanted.** At one physical size: boxes with the same volume and different shape have the same Z up to a small error, and the cube has at most Q + 1 effective states.
**Property used.** Positivity in all four directions and symmetry of the sides. No fact about SU(2).
**Why not form 1 again.** Strictly weaker in kind: allowed at theta = pi, for Z_2 and with a metastable phase, where form 1 fails. If Z = sum_i e^(-h_i V), the ratio of two boxes of equal volume is exactly 1 for all h_i. The constant per site cancels without a factor 16.
**Exact identity (PROVED, one line).** log Z(2a,2a;w') - log Z(a,4a;w') = -(1/2)[p(a;4a,w') - p(2a;2a,w')], p(n;w) = 2 log Z(n;w) - log Z(2n;w): both sides equal log Z(2a,4a;w') read in two ways. So an equal-volume number is half the DIFFERENCE of two box numbers, and k vacua cancel.
**Test (volume.log, shear.log; exact spectra).**
| 2D Ising | P of the box 4 x 8 | log Z(8 x 8) - log Z(4 x 16) |
|---|---|---|
| ordered, K = 1.2, field h = 0, 0.02, 0.066, 0.2 | 0.693, 0.416, 0.029, 0.000 | -6.6e-7, -4.2e-7, -1.2e-7, -2.0e-8 |
| critical | 0.81 | -0.49 |
| disordered, K = 0.25 | 0.104 | -0.103 |
At K = 1.2, P = 0.03: d log P/dh = -63 (volume 32), while the equal-volume number moves by 2.5e-6 per unit of h. Free scalar in 4D, 2^4 against 16 x 1^3: 6.7, 0.79, 0.030, 2.5e-5 at m = 1, 4, 8, 16: decays with the mass; order 10 when massless.
*Sheared version.* Q = weight of states with momentum not 0 = 1 - mean over shifts of Z(shifted)/Z. Photon: Q >= 0.62 in the box 1 x 2^3. Q stays small in the ordered phase (1.2e-4 at K = 0.8, T = 4, where P = 0.69), but its relative response to h still grows with the size (5, 11, 20 at T = 2, 3, 4). The lemma that would carry it to larger boxes, "a sheared section has the smaller P", is **FALSE**: 186 of 576 cases of the 3D Ising model, by up to 0.15.
**Result: survives as a target (section 3). Not a method:** it does not say why photons are absent.
*Prior art.* Shifted boxes, momentum distribution, and "with a gap Z does not feel the shift": Giusti and Meyer, [arXiv:1011.2727](https://arxiv.org/abs/1011.2727), [1211.6669](https://arxiv.org/abs/1211.6669). The nearest statement of ours is ../one-observable, Theorem 4. One search found no source for the converse with equal volumes; nothing of the last three months.

### 2.2 Several complex variables: the box size as a complex number
**Wanted.** Z(R) at small R, where the coupling is small, determines Z at R_0 by analytic continuation, with a usable error.
**Property used.** Positivity in all four directions at once, and that size and coupling are one variable in the continuum.
**Why not form 1 again.** It asks for accuracy at small R only.
> **Proposition 2 (PROVED, using the QUOTED flat tube theorem of Malgrange and Zerner; hypothesis: Z is defined and locally bounded for all real sides, as a Laplace transform of a positive measure in each side separately).** Z extends holomorphically to { sum_i |arg R_i| < pi/2 }. With all sides scaled together: to |arg R| < pi/(2d), that is pi/8 in d = 4. Sharp: Z = sum_n exp(-n^2 R_1 R_2 R_3 R_4) has these hypotheses and that natural boundary.
> Proof. In x_i + i y_i = log R_i the function is given and separately holomorphic on the flat pieces {|y_i| < pi/2, other y_j = 0}, bounded there by its value at (R_i cos y_i, other sides). The theorem extends it to the tube over their convex hull. QED

*Reading.* Particles, strings and phases give the sectors pi/2, pi/4, pi/8. 2D Yang-Mills attains pi/(2d) for d = 2; strings are the 45 degrees of ../zeros.
**Test (others.log B; harmonic measure of a slit strip, exact).** To know a bounded function at R_0 to 0.05 one needs at all R <= R_1 an accuracy exp(-4.7 (R_0/R_1)^4) in the proved sector, for large ratios. Exponent 2 if only strings, 1 if only particles occurred.
| R_0/R_1 | 1.1 | 1.5 | 2 | 4 |
|---|---|---|---|---|
| needed log(1/error), sector pi/8 | 6.3 | 23.7 | 75 | 1205 |
| the same if the sector were pi/2 | 4.1 | 6.4 | 9.0 | 18.6 |
| available with one instanton, (R_1 Lambda)^(22/3), R_0 Lambda = 1 (MODEL) | 0.7 | 3.0 | 5.1 | 10.2 |
**Result: dead, by a number,** even with the largest sector. The power 4 is the volume factor of the metastable phase again: e^(-h V) is invisible at small R. Theta = pi agrees too: same series at small R, different P.

### 2.3 Tensor categories: SU(2) at a root of unity
**Wanted.** Replace SU(2) by its deformation with spins up to k/2 and nondegenerate braiding. For b -> infinity at fixed k the 3D model is a Walker-Wang model with ONE state on the torus (QUOTED: von Keyserlingk, Burnell, Simon 2013), so P -> 0 at both ends. Wanted: one size T(k) at which P_k(T;b) is small for ALL b, then k -> infinity.
**Property used.** Nondegenerate braiding: it removes the topological levels that finite groups have at weak coupling. New compared with finite subgroups, which fail (filter Z).
**Why not form 1 again.** For fixed k the bad couplings form a bounded interval, and the weak end has an ordinary gap.
**Test (by hand).** Do the same with U(1), that is Z_N with nondegenerate braiding, N odd. The ends are the same: gap and one state. In between, for b large but below some power of N, the deformation is a small local perturbation of compact U(1), whose massless phase is stable (QUOTED for Z_N without braiding: Elitzur, Pearson, Shigemitsu; Froehlich and Spencer. MODEL with braiding). So "both ends pass, one state, hermitian" does not give a gap.
**Result: dead as a mechanism.** At finite k the weights are complex as well, so the positive measure is lost. For SU(2) the least gap would have to be of order e^(-C_0 b) at the far end of the bad interval, which grows with k: same difficulty. **New filter K.** *Search:* recent work is in 2+1 dimensions ([2304.02527](https://arxiv.org/abs/2304.02527), [2601.03843](https://arxiv.org/abs/2601.03843)); nothing found on phases in 3+1.

### 2.4 Probability: the Wilson weight as a heat kernel at a random time
**Wanted.** Treat the Wilson theory as an average over random plaquette times of heat-kernel theories, which compose exactly, and bound P by the average.
**Exact fact (one line from a QUOTED theorem, Hartman and Watson 1974).** e^(b cos t) = sum_n (2n I_n(b)/b) chi_n(t), and I_nu(b)/I_0(b) = E exp(-nu^2 tau/2) for a law of tau > 0 that depends on b only. Hence I_n/I_1 = E' exp(-(n^2-1) tau/2): the SU(2) Wilson weight is a positive mixture of heat kernels, for every b.
**Property used.** The Wilson form itself. **Test (others.log D).** Mixture fitted to the first 12 characters: relative error 1e-13 for Wilson at b = 0.5 to 12. For ((1+s)/2)^P, P = 2 to 8, no mixture exists: best error 0.07 to 0.16 at b = 0.5, 0.01 to 0.02 at 2.3. SU(3) fails at small b (PROVED: the logarithms of the coefficients of (1,1), (2,0), (3,0), of orders b^2, b^2, b^3, at Casimir 3, 10/3, 6 are not convex). One rotor: the Wilson levels are heavier than those of the heat kernel at the mean time (Jensen); P = 1.38 against 0.90 at b = 2.3, two steps.
**Why it is no route.** U(1) and d = 5 have the same representation. Conditional on the times the couplings depend on position (filter H), and the bad pattern has positive probability.
**Result: dead as a route, kept as a tool:** one isotropic time step is an average of continuous-time heat flows, which ../response Theorem L and ../vacuum-field lack ("discrete time not covered"). *Prior art, last three months:* the same mixture for U(1) is used in [arXiv:2611.38488](https://arxiv.org/abs/2611.38488) (28 Nov 2026, abstract read only). **Do not call it new.** No source found for SU(2).

### 2.5 Quantum information: entropy bounded by patches
**Wanted.** P <= S_1 (entropy of the thermal slice) <= sum over blocks of S(block | neighbours within distance l) <= 0.058, by strong subadditivity (QUOTED). A statement on patches, with typical fields only, no block action, no sup norm.
**Why not form 1 again.** It implies form 1 and is not implied by it. The hope is a patch much smaller than the box.
**Test (others.log E).** Ising ring of 10 sites, time 5, closed chain rule, l = 1 to 4. K = 0.25 (correlation length 1.1): P = 0.045, S_1 = 0.141, patch bound 0.37, 0.18, 0.17, 0.17. K = 0.2: P = 0.012, bound 0.19, 0.066, 0.062, 0.062. Weak field, K = 0.8: P = 0.011, bound 0.034. Critical: above 1.1.
**Result: true, no gain.** The bound saturates at 3 to 5 times P once the patch has about 5 correlation lengths, half the box here. Patches of that size sit at the same coupling of order one. It asks for more than form 1 at the same scale.

### 2.6 Operator theory: many copies restricted to coincidence
**Wanted.** Before the gauge projection the kernel at b_1 + b_2 is the entrywise product of the kernels at b_1 and b_2: k copies at b/k, each in the proved range, restricted to the set where they coincide. Wanted: P(b_1 + b_2) <= P(b_1) + P(b_2), or with a constant.
**Property used.** Positive definite kernels; several copies at once.
**Test (others.log F).** One SU(2) plaquette, two steps: 0.425 against 0.239 at b = 1: false (true from b of about 4 on). Ising rings, K = 0.3: 0.142 against 0.004: false by a factor 32.
**Result: false,** already at strong coupling, where P is a high power of b. With a constant it is false for U(1), whose copies all pass.

### 2.7 Supersymmetry: a box number that is known exactly
**Wanted.** Add one adjoint Majorana fermion with periodic boundary conditions. The weight stays positive (QUOTED), and at mass 0 the partition function is the index 2 for every size and coupling (Witten 1982, QUOTED), so P = log 2 exactly. Go to large mass, where pure SU(2) is left.
**Why not form 1 again.** One end of the path is known at coupling of order one, which no other path offers.
**Test (by hand).** The cubic model W = lambda Phi^3 has index 2 as well, so the same P = log 2 at every size, and it is massless (coupling free in the infrared). The exact number is blind to the gap. **Result: dead (new filter W).** The path in the mass is transport again, and the theory at mass 0 is not constructed.

### 2.8 Looked at and left without a number
A massless phase of the constructed theory has no parameter. Either it is stable in the infrared, or its unstable direction vanishes by accident. The free photon satisfies every constraint we could state for the first case, so there is no contradiction (same end as ../infrared).

## 3. The best survivor, one step further
Intuition: if Z sees only the volume, a fat box has the same levels as a long thin one, and a long thin box keeps only the levels that cost nothing, the vacua. Units: Q, eps, tau are numbers; L in lattice steps.

> **Theorem 1 (equal volumes). PROVED relative to criterion (b) of the paper.** Facts used: Z(n;w) = sum_i lambda_i(w)^n with lambda_i >= 0, and Z depends only on the set of sides. Let Q >= 1 be an integer, q = 2Q+1, B = B(q) and tau = tau_q as in PAPER section 3(b). Let M be an integer with Q 2^(1 - M^4)/q! <= tau/2, and let e^(2(q+1) eps) - 1 <= tau/3. Suppose at one coupling and one size L:
> (i) S(L;L,L,L) <= Q;
> (ii) |log Z(jML; ML w) - log Z(j |w| M^4 L; L,L,L)| <= eps for w in {1..B}^3, j = 1..q+1, |w| = w_1 w_2 w_3 (equal volumes).
> Then the quantity of test (b), for q levels at size ML, is at most (5/6) tau_q for every w in {1..B}^3.
>
> *Proof.* Let y_i = (lambda_i/lambda_1)^L on the section (L,L,L), 1 = y_1 >= y_2 >= ... By (i), (i-1) y_i <= Q for i >= 2, so y_i <= Q/(2Q+1) < 1/2 for i > q. Put N = |w| M^4 and u_i = y_i^N / sum_j y_j^N. Every set of q+1 indices has one above q, so e_(q+1)(u) <= e_q(u) sum_(i>q) u_i <= (1/q!) sum_(i>q) y_i^N <= Q 2^(1-N)/q! <= tau/2.
> By Newton's formula e_(q+1)(u) = (1/(q+1)!) sum_pi sgn(pi) prod_c r(|c|), r(j) = Z(jNL;L,L,L)/Z(NL;L,L,L)^j in (0,1]. By (ii) the number rho(j;w) = Z(jML;MLw)/Z(ML;MLw)^j is r(j) times a factor within e^(+-(1+j) eps). Over the cycles of pi the exponents add up to at most 2(q+1) eps, all products are at most 1, and the sum is an average over (q+1)! permutations. So the two signed sums differ by at most e^(2(q+1) eps) - 1 <= tau/3. QED

**Corollary (PROVED, from (b)).** Let R_0 and M R_0 be admitted, M R_0 with condition Win. If (i), (ii) hold with L = R_0/a_N at the bare couplings beta_N(M R_0;b), |b - bbar| <= eps(M R_0), for all large N, then every limit theory along the periods is a mixture of at most q^2 phases, each with a unique vacuum and a gap at least log(6/5)/(q M R_0).
**Reverse direction.** If form 1 holds, (i) and (ii) hold at all large sizes with Q = 1 (all box numbers tend to 0 by PAPER 3.0 and 3.1; the bookkeeping for the non-dyadic shapes is not written out: OPEN, routine). The converse is not expected: at theta = pi (i) and (ii) are allowed (MODEL) and form 1 is false (PROVED there).

**Sizes.** Q = 1: q = 3, B = 53, tau = 10^-343, M = 6, eps = 10^-344. Q = 2: tau = 10^-7338, M = 13. So the box must be about 800 correlation lengths long (MODEL), against a few for form 1. Weaker in logic, much worse in numbers.

**Extremal examples.** Equality in (ii) with eps = 0: Z = sum_i e^(-h_i V), any h_i >= 0, at most Q+1 of order one. Decoupled ordered layers (../one-observable, 2^(n^2/4) levels): log Z counts layers, not volume, so (ii) fails, as it should, although c tends to 0 there. Photons: (i) holds and the two sides of (ii) differ by a number of order M^4, the Casimir energy of the thin box times its length. Compared with ../one-observable Theorem 4 (second difference c in one direction plus S <= Q on all shapes): here S is needed on one cube only, where it is finite anyway, and a metastable phase with h V of order one, which c sees (0.014 in shear.log), is invisible.

**What a referee should attack.** (1) Is (b) applied as stated: same window, unequal sides up to 4 x 53^3 x 6^4 x L in one direction, limit in N? (2) Newton's formula with r(j) <= 1 and the count 2(q+1) of exponents. (3) The order of choice R_0, Q, M, eps and the window. (4) Whether (i) and (ii) are together really different from "(b) for some q": we show only that they imply it. (5) Theta = pi: are the lambda_i >= 0 there for odd time lengths? (CORE is quoted.) (6) The remark that form 1 implies (i), (ii).

**What it does not do.** It gives no reason for (ii). Remaining counterexamples: U, A, 5 and infrared-free theories, all massless. A proof of (ii) has to exclude these, so it needs the conjunction of 1.3 or something new.
**Hypothesis (i) is free (PROVED, relative to PAPER, Remark 3.2 and Proposition 4.1).** S(2n) <= S(n) gives 1 + S(L;L,L,L) <= e^(p(L;L,L,L)) <= e^(D(L)), and at a fixed physical size D converges as N -> infinity, uniformly on the window. So choose R_0 first, then Q, then M and eps. A bare coupling of the window of M R_0 is one of the window of R_0 (step 2 of PAPER 4), so D(R_0) bounds S for all of them. Everything open is in (ii), with an eps that depends on R_0 through D(R_0).
**First open lemma of this line.** The smallest instance of (ii): p(R;4R,2R,2R) - p(2R;2R,2R,2R) -> 0 along some sizes R -> infinity in the constructed theory, with no claim on the two box numbers themselves. *Extremal example:* k exact vacua, both numbers equal log k. *False for* every scale-invariant theory where the two shapes differ (photons: the oscillators alone give a difference of 5.2084, photon_shape.log; fluxes not included). It is necessary for the hypothesis (ii) on large boxes, not sufficient. We have no approach to it: positivity gives each number a sign, not the difference.
**Next attacks, in order.** (1) Referee for Theorem 1. (2) Replace tau_q by the better constants for several levels in SYLforge's test, to see whether 10^-344 can become a number one can measure. (3) In the constructed theory: log Z of two shapes of equal volume as the integral of the mean of T_aa - T_bb along a path of shapes. The unknown additive constant that stopped ../one-observable 1.3 (a multiple of delta_ab) drops out of this difference. Needs tori with real sides, which the text does not have.

## 4. Self-review
- The wall map is a reading of our own files; "cause" is a judgement, not a theorem.
- "No single property passes" means: none of the facts we could list.
- 2.1: Ising sections of 2 to 10 sites only; free scalar through a sum over windings. The false lemma was found on sections of 8 to 10 spins.
- 2.2: the hypothesis on real sides is not available for the construction (sides are multiples of 4). The accuracy available at small R is a MODEL.
- 2.3 and 2.7 rest on quoted facts and on MODEL statements. They serve only to drop the directions.
- 2.4: the constants of the SU(3) argument are orders in b only; "no mixture exists" for P >= 2 is a numerical fit on a grid of times, clear at b = 0.5 and 2.3, not resolved for P = 2 at b = 12 (3e-7).
- Theorem 1 was checked on 20000 random level sets and 300 signed sums, no violation (check_theorem.log). That does not test (b).
- One author, one program for each number. Five literature searches and one abstract; a missing hit proves little.
- An unused idea is kept out: with the boxes of 2.1 the thin box had the larger Z in every case computed (sign of the identity). Not proved, not needed.
Files: shear.py, others.py, volume.py, check_theorem.py, photon_shape.py, each with .log, together about one minute of processor time. No jobs running, nothing committed.
