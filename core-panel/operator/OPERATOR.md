# OPERATOR: algebraic field theory, entropy and conformal methods against a massless or infinitely degenerate SU(2) theory

Panel member operator, 23 Dec 2026, 10:17 +0400. PROVED = full argument here. QUOTED = theorem or physics result of others, from memory unless a source is named. CHECKED = floating point (check_operator.py, check_isolation.py). MODEL = expected, not proved. OPEN.
Not refereed. No novelty claimed; three literature searches, nothing found on idea 3 in that form.

## 0. Verdict
1. **No idea here reaches the open statement P <= 0.058, and none excludes a massless phase.** Ideas 1 and 2 are dead; the tests below show why.
2. Idea 3 survives as a partial result on the other half of the task (infinitely many vacua): two lemmas PROVED on the lattice, one step OPEN, and that step is logically as strong as the conclusion.
3. New filter for the panel: **SU(2) with one Weyl fermion of isospin 2.** It has the properties one would like to use, and it is massless at weak coupling.

## 1. Intuition
*Why a massless phase is hard to exclude.* Quantities that decrease along the flow bound the infrared from above by the ultraviolet value. Three photons are a large supply; one photon, or one scalar, is far below. A gap needs the loss to be total, and a monotone quantity never says that.
*Why infinitely many vacua are easier.* Two vacua that look almost the same on a box differ by a small local change. If one of them has a gap, small differences add up over a volume; but both obey the same local law, so the difference is fixed by a surface. Volume against surface.
*Extremal example:* the massless Gaussian field. A constant shift gives another vacuum, and there is no gap. *Hypothesis doing the work:* one common local law (idea 3); nothing in ideas 1 and 2 does enough.
*Units:* a is counted in real scalars (photon 62, Weyl fermion 11/2); m in inverse lattice units; chi^2 is a number. *Limit:* idea 3 says nothing about a single massless vacuum.

## 2. Idea 1: count degrees of freedom
**Statement.** The loss a_UV - a_IR is an integral of a positive density over all scales, so the controlled short scales alone force a definite loss; if it exceeds 124, one photon is impossible.
**Uses:** a_UV = 186 (three photons, no matter) and b_0 = 22/3. **Not the open statement:** it is a one-sided count in the continuum. **Filter at risk:** adjoint matter, which has the same count with a larger start.
**Facts.** QUOTED: a_IR < a_UV (Komargodski-Schwimmer); entropy form for a ball, R(R S'' - S')/8 <= a_UV at every R (Casini-Teste-Torroba; with a logarithmic coupling their ultraviolet conditions are borderline). Massless helicity >= 2 is excluded (Weinberg-Witten), half-integer helicity too, since all local fields have integer spin.
So a free infrared limit has 62 n_photon + n_scalar < 186: **at most two photons.** That is all the ultraviolet value gives.
**Test (CHECKED, leading order).** a(g) = 186 - 90 * 3 * b_0 g^2/(16 pi^2) = 186 - 12.54 g^2. The coefficient 90 is fixed by exact supersymmetric values (three cases, 90.03 to 90.34, tending to 90).

| | alpha = 0.1 | alpha = 0.3 | exclude 2 photons | exclude 1 photon | exclude 1 scalar |
|---|---|---|---|---|---|
| g^2 (b = 4/g^2) | 1.26 (3.18) | 3.77 (1.06) | 4.94 (0.81) | **9.89 (0.40)** | 14.75 (0.27) |
| lost, of 186 | 16 | 47 | 62 | 124 | 185 |

**Killed by:** the needed coupling, alpha = 0.79, is beyond the wall. In the new filter theory of section 3 the whole flow loses 0.42 of 213.5, so asymptotic freedom does not force a loss.
**Other counts.**
- Thermal pressure over T^4: that it always decreases is false in general. Critical 3D O(N) at large N has 4/5 N, its broken phase N - 1 (Sachdev, QUOTED): a rise by 5/4. For our theory it is the sign of the thermal trace, an ordering of plaquette averages on two boxes, which is out of bounds here.
- The box number P: only P(2L) <= 27 P(L) is known. "P in the infrared is at most P in the ultraviolet" would give finitely many vacua. It fails when a continuous symmetry breaks in d >= 3 (P grows like log R, MODEL). It holds in the 2D cases I computed: minimal models m = 3 to 40 flowing to m - 1 vacua (P minus log(m-1) from 0.092 to 0.176), compact boson with a cosine (0.181 at worst). I know no proof.

## 3. Idea 2: no light field, no current, no tuned parameter, hence no massless phase
**Statement.** A massless vector or scalar, or a conformal theory, at long distance needs a conserved current, a field of low dimension or a tuned parameter; this theory has none.
**Uses:** lowest gauge-invariant dimension 4, one conserved tensor, no free coupling. **Filter at risk:** adjoint matter. **Result: false, on three grounds.**

(a) *Currents.* 4D Z_N lattice gauge theory has an intermediate massless photon phase (Froehlich-Spencer, CMP 83 (1982) 411, QUOTED) with only a discrete symmetry in the action. The current of the photon emerges.
(b) *No exclusion of conformal theories.* One free scalar (a = 1) and free photons (a = 62) are unitary conformal theories without continuous ordinary symmetry. Published bounds need extra input: a scalar of given dimension (1009.2725), a U(1) current (2512.20710), or a gapped theory with given particles (2204.01786). None forbids a small a.
(c) *A massless theory without tuning.* SU(2) with one Weyl fermion of isospin j, loop coefficients to three loops (CHECKED; the third against the known QCD value):

| j | b_0 | b_1 | fixed point alpha* (2 loops, 3 loops) | centre Z_2 | remark |
|---|---|---|---|---|---|
| 1/2 | 7 | 41.3 | none | no | |
| 1 | 6 | 24 | none | yes | gluino, two vacua (MODEL) |
| 3/2 | 4 | -25.5 | 1.97, 1.05 | no | not controlled |
| **2** | **2/3** | **-141.3** | **0.0593, 0.0581** | **yes** | C_F alpha* = 0.36, b = 5.4: weakly coupled |

For j = 2 (MODEL, perturbation theory at small coupling): asymptotically free; same centre symmetry; real representation, so the measure can be taken positive as for a gluino; the only U(1) is anomalous and leaves Z_20, which forbids a mass; the stress tensor is the only conserved current; no parameter; **infrared limit an interacting conformal theory.**
So symmetry, positivity, asymptotic freedom, a unique stress tensor and the absence of tuning together do not exclude masslessness.
**What still separates pure SU(2):** this theory has fields of dimension 3. Among renormalisable gauge theories, "no gauge-invariant field below dimension 4" excludes scalars (dimension 2), fermions (3) and U(1) factors (2), and "one conserved tensor" excludes products. These two facts fix the class: pure theories of a simple group.
Hence no Lagrangian theory can serve as a counterexample to an argument that really uses both. I know no theorem that carries an ultraviolet dimension to long distance: a massless state may couple to a field of any ultraviolet dimension.

**By-product (MODEL, not progress on the open statement).** Suppose the continuum theory has one vacuum and a conformal infrared limit, and lattice errors are of order a^2.
- No relevant scalar (free photons): the massless phase is stable, so the Wilson theory is massless at all large b. A lattice gap at arbitrarily large b, however small, would then exclude the photon.
- A relevant scalar of dimension D: the lattice gap appears at log X/b = C_0 (1 + 2/(4-D)). D = 0 (several vacua) gives 3/2 C_0 = 4.0376, the threshold of form 2. Unitarity (D >= 1) gives at least **5/3 C_0 = 4.4862**. So against a massless phase with one vacuum a weaker length bound would do. Flux strings (5.38 = 2 C_0) are still outside.

## 4. Idea 3: a gapped vacuum is isolated (Goldstone in reverse)
**Statement.** If a lattice theory with one local law has infinitely many invariant phases, then some invariant state of it has no gap. (Proved below only under the hypothesis (Q').)
**Uses:** compact spins, one finite-range action at one coupling, reflection positivity, invariance of every phase. **Not the open statement:** it asserts no gap and gives no bound on P. **Filters:** all consistent. U(1) and adjoint matter with a continuum of vacua are massless; theta = pi and first-order points have finitely many phases, which is allowed; varying couplings break translation invariance.

**Setting.** Z^d, compact spins or links (gauge-invariant functions), bounded continuous action of range one. omega, omega': Gibbs measures for the same action, invariant under translations and the hypercubic group.
(G_m): |cov_omega(F,G)| <= e^{-mk} |F|_2 |G|_2 for F on {x_i <= 0}, G on {x_i >= k}, every direction i, k >= 1. By reflection positivity this is the statement that the transfer matrix of the phase omega has spectrum in {1} u [0, e^{-m}].
chi^2(A) = integral of (d omega'_A/d omega_A)^2 d omega_A - 1. It increases with A, and is finite on finite A. Put c = coth(m/2). P = [0,R)^(d-1) in a hyperplane, Q = P x [0,n), dQ = the variables lying in the faces of Q.

**Lemma 1 (volume growth). PROVED.** If omega has (G_m), then chi^2(P x [0,n)) >= (n/c) chi^2(P). The action is not used.
Proof. U = P x [0,n), u = d omega'_U/d omega_U - 1, v_j = the same for the layer P_j. Then v_j = E_omega[u | P_j], so <u,v_j> = |v_j|^2 = chi^2(P) =: p^2 by translation invariance. By (G_m), |sum v_j|^2 <= p^2 sum_{i,j} e^{-m|i-j|} <= n c p^2.
Hence n p^2 = <u, sum v_j> <= |u| p (nc)^(1/2). QED
*Extremal example:* omega' = a small change of omega along the slowest mode of the transfer matrix. CHECKED on Ising strips, 48 pairs: ratio >= 1, falling to 1.021 at n = 40; with c replaced by 1 the inequality fails (0.079), as it should.

**Lemma 2 (surface identity). PROVED.** chi^2(Q) = chi^2(dQ).
Proof. Every plaquette that contains a link of Q not lying in a face is contained in Q. So, given dQ, the interior has the same conditional law under both measures, and d omega'_Q/d omega_Q is a function of dQ. QED CHECKED: 2D Ising with + and - outside, 98.19329738 for 9 and for the 8 surface spins, 79.9 for 7.

**Corollary 3 (differences are collective). PROVED.** Let floor(R/n) >= (d-1)c. Then the sum of chi^2(face) over the 2d faces of Q is at most **(4c/n) chi^2(dQ)**.
Proof. A side face is, up to symmetry, [0,n) x [0,R)^(d-2), and P contains floor(R/n) disjoint translates of it. Lemma 1 for these blocks (distances at least those of single layers) gives chi^2(side) <= c chi^2(P)/floor(R/n). So the faces add up to at most (2 + 2) chi^2(P) <= (4c/n) chi^2(Q); use Lemma 2. QED
So a gapped phase can have a neighbour with the same action only if the difference is almost invisible on each face and visible on the closed surface as a whole.

**Missing step (Q'). OPEN.** There are K, eta > 0, n(R) -> infinity with n(R)/R -> 0, and eps(R) -> 0, such that chi^2(union A_i) <= K sum chi^2(A_i) + eps(R) whenever the right side is <= eta, for A_i = the 2d faces of Q, or the 2^(d-1) quarters of a patch.
**Proposition 4. PROVED, given (Q') for the pair.** There are delta > 0 and R_1 such that chi^2(P_R) <= delta for one R >= R_1 implies omega' = omega.
Proof. Let R_1 be so large that n(R) >= 8Kc, floor(R/n) >= (d-1)c and eps(R) is small for R >= R_1. Let p_R = chi^2(P_R). Lemmas 1, 2 and (Q') give 8K p_R <= (n/c) p_R <= chi^2(dQ) <= 4K p_R + eps(R), so p_R <= eps(R)/(4K).
(Q') for the quarters gives p_2R <= K 2^(d-1) p_R + eps(2R), again small, so the step repeats at 2R, 4R, ... Thus p at side 2^j R tends to 0; being increasing in j it is 0. Then chi^2(Q) = chi^2(dQ) <= eps -> 0 on growing boxes. QED
**Consequence, given (Q') uniformly.** The invariant Gibbs measures form a compact set, with densities on a fixed box uniformly bounded and equicontinuous. Infinitely many of them have an accumulation point, near which chi^2(P_R) -> 0 at fixed R. By Proposition 4 that point does not satisfy (G_m) for any m: it is a massless phase, or a mixture.
Where every limit of phases is again a phase (quoted in INFRARED.md for the continuum theory, p.389) the mixture is excluded, and scenario III would reduce to I.

**Tests of the mechanism (CHECKED).** Gaussian field of mass mu, omega' = constant shift, small shift. Then chi^2 is a capacity, which is subadditive: (Q') holds with K = 1 (largest value found 0.88).
Volume and surface values differ by 38 % (d = 2, mu = 0.5, n = 12), 30 % (d = 3, mu = 1, n = 12), 1.5 % (d = 3, mu = 0.2, n = 12). So the shift is not a phase for mu > 0, and it becomes one as mu -> 0. The mechanism excludes exactly what it should.

**Honest value.**
- *(Q') is not weaker than the conclusion.* If omega is isolated, (Q') is empty for small eta. So for Gibbs pairs it is equivalent to isolation. What stands without it is Lemma 1, Lemma 2 and Corollary 3.
- *What could break it:* an order seen only by closed surfaces. That is the relative of the hidden torus levels (scenario IV). For the two distant faces a nuclearity bound on the transfer matrix should give (Q') with K near 1 (MODEL); the edges where faces touch are the real gap.
- *It is a lattice result at one coupling.* For the continuum phases Lemma 1 holds for smeared fields, but Lemma 2 needs a common local law across a surface, and our files do not provide one for the constructed theory.

## 5. Verdict in three lines
Ideas 1 and 2 are dead: the count allows up to two photons and would need alpha = 0.79 to exclude one; "no current, no tuning" is refuted by isospin 2.
Idea 3 gives a proved lattice statement about neighbouring vacua, and a reduction of "infinitely many vacua" to "a massless vacuum" that rests on (Q'), OPEN.
Against a single massless vacuum my field has nothing: every monotone quantity is an upper bound on what survives, and none forces it to zero.

## 6. For a referee
First: Lemma 1, the use of (G_m) with L^2 norms for patch functions, and Corollary 3 for side faces that touch. Then: whether (G_m) in all directions really follows from reflection positivity and a gap for gauge-invariant functions. Then: j = 2, that no continuous symmetry survives, and the sign of the measure. The coefficient 90 is leading order only.
Run: python3 -I check_operator.py and check_isolation.py (logs beside them; each under a minute). Nothing running, nothing committed.
Sources: arXiv 1009.2725, 2204.01786, 2512.20710, 1006.0421 (SU(2), isospin 3/2 Dirac fixed point), 2603.10117 (abstracts or search summaries only); Froehlich-Spencer CMP 83, 411 (search summary of the introduction).
