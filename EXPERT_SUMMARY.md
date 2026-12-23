> **Superseded (23 December 2026).** **The mass gap is not proved.** The current statement, with the looser threshold 0.058 and fuller credit to others, is in paper/SUMMARY.md and paper/PAPER.md. This page is kept for the record.

# A one-box criterion for the mass gap of the constructed 4D Yang-Mills theory, and what a proof of it must do

Draft of 22 December 2026.

**How this was checked.** The arguments were written with AI systems. The main proofs (Theorems 1 to 7 below) each had one internal, AI referee.
No outside mathematician has read them. Part of the lattice half is also proved in Lean for the actual Wilson action of a compact group: one box of side L passing the test forces a transfer gap on all cubic boxes of side 2^k L at the same coupling. Results marked "numerical" are floating point and not refereed.
Everything about the continuum theory is relative to OpenAI, "Continuum Yang-Mills theory" (15 November 2026), whose estimates we take as given.

## 1. Setting

G is a compact, connected, simple group. It is enough to treat simply connected G: local fields built from the curvature do not see the difference on R^4 (Theorem 5). The construction gives Wilson lattice theories on periodic boxes of physical side R with spacing a_N -> 0
and bare coupling beta_N(R), tuned so that the inverse coupling at unit length is beta-bar. It takes a_N -> 0 at fixed R along the full sequence, then R -> infinity along a subsequence.
It claims neither a mass gap nor uniqueness of the infinite-volume limit.

For a periodic box with all sides n (even), at one bare coupling, put

    D(n) = 16 log Z(n,n,n,n) - log Z(2n,2n,2n,2n) >= 0.

Bulk free energy cancels in D. On a torus Z is the trace of a power of a positive transfer operator in each direction, so D is small exactly when the
trace is dominated by one state in all directions.

## 2. What is proved (relative to the construction)

**Theorem 1 (doubling).** If D(n) <= 2^-13 then D(2^k n) tends to 0 doubly exponentially, and the ratio of the second to the first transfer eigenvalue is at most 2^(-1/n)
on every torus of side 2^k n, in every direction. (Lean version for the Wilson action itself: `step-a/final/YMFinal.lean`, threshold 1/46, transverse sides at least 2n and within a factor two of each other. It speaks about the weights x_i in Z = sum of x_i^T and does not name the operator.)

**Theorem 2 (passage to the continuum).** Suppose that for every large admitted period R the test D <= 2^-13 holds at physical side R_0, at the coupling beta_N(R), for all large N.
Then every infinite-volume theory of the construction along such periods has a Hamiltonian gap of at least (log 2)/R_0 on the whole vacuum complement, a unique vacuum,
exponential clustering in every Euclidean direction, and a single phase.

**Theorem 3 (one box).** For trajectories with a suitably delayed schedule, one blocking step on two different periods agrees, on small supports and in the per-site constant, up to errors
exponentially small in R/a_m. Consequently the box number has a continuum limit D_inf(R_0; b), continuous in the unit-scale coupling b, and the hypothesis of
Theorem 2 follows from one inequality for one box size:

    (*)   sup over |b - beta-bar| <= eps(R_0) of D_inf(R_0; b) < 2^-13,   where eps(R_0) -> 0 as R_0 -> infinity.

**Theorem 3' (better threshold).** It is enough that at one size, for the same b,

    (**)   lim over N of Z(2R_0,2R_0,2R_0,2R_0) / Z(R_0,2R_0,2R_0,2R_0)^2  >  e^(-1/46) = 0.978...,

with gap at least 0.0109/R_0 as conclusion. In particular 2^-13 in (*) may be replaced by 1/46. The proof uses only positivity of the transfer operators and symmetry in the sides. With those assumptions alone the threshold
1/46 cannot be raised to log 2 = 0.69, the value for two degenerate vacua.

**(*) and (**) are open.** We have no evidence from our own work for or against them, and no method.

**Theorem 5 (a weaker test is enough; other groups).** Fix any finite q. Replace "one dominant transfer level" by "at most q": the test (T_q) asks that the (q+1)-st elementary symmetric function of the
normalised transfer weights is below an explicit threshold on boxes with sides jL, j = 1,...,B(q). It is a finite combination of ratios of partition functions. (T_q) survives doubling of the box. If it holds at one
physical size R_0, for all large N, at the couplings of the periods 2^k R_0, with one threshold, then every limiting theory is a mixture of at most q^2 vacuum phases, and each phase has a unique vacuum
and a Hamiltonian gap. The last step uses Lorentz invariance: a particle of mass below m would give infinitely many momenta below m. The hypothesis of Theorem 2 implies (T_q) in a larger box.
For every compact connected simple G, a theory for the universal cover satisfies the Jaffe-Witten conditions on R^4 for G, in our reading of that text.

So the target can be weakened from (*) to **(T_q) for one q and one R_0**. It is again one inequality about the continuum limit. With rho(j;w;b) the limit as N -> infinity of Z(jL,wL)/Z(L,wL)^j, L = R_0/a_N, it reads

    (*_q)   sup over |b - beta-bar| <= eps(R_0), max over w in {1,...,B(q)}^3, of (1/(q+1)!) sum over permutations pi of q+1 objects of sgn(pi) times the product over cycles c of rho(|c|;w;b)  <  (2q)^-(q+1) A(q)^-6.

The constants B(q), A(q) are explicit but far too large for numerical use (the threshold is about 10^-56 for q = 1 and 10^-116 for q = 2). (*_q) is open as well.

**Theorem 7 (a lattice bound with room to spare is enough).** For SU(2) and trajectories with a suitable schedule: box numbers at two lattice spacings, tuned to the same unit-scale coupling, differ by at most
C M^4 a_K^D, a_K the coarser spacing, M the box side in unit blocks, for every D < 2. Hence it is enough to have, at one sufficiently large bare coupling b = 4/g^2 (uniformly over the terminal window), a LATTICE correlation-length bound
of size exp(sigma b) with sigma < 4.03. The value expected from asymptotic freedom is 3 pi^2/11 = 2.69, so the exponent may be too large by any factor below 3/2.
Status: one internal referee, who repaired five steps. It uses one rate for the prescribed kernels that the published text does not display (any power rate suffices), and one estimate that it gives in prose only.

So the missing statement can be put on the lattice alone: **a mass gap for the 4D SU(2) Wilson theory at weak coupling, with a length bound exp(sigma b), sigma < 4.03. This is open.**

## 3. What a proof must do

**Theorem 4 (constraints; SU(2)).**
(a) Uniformity over couplings fails. With plaquette strengths 0 and b in a period-2 pattern, D(n) >= 0.35 n^2 for all even n once b >= b_0. So the 4D analogue of the uniform theorem for the 2D O(n) model is false.
(b) Positive Wilson-loop couplings do not prevent a Higgs phase: there is such an action, homogeneous on a coarse lattice, with D >= 2.30 at every even size.
(c) At theta = pi (when the partition function is not zero) D >= 4 log(4/3) = 1.15 at every even size and every coupling. Perturbation theory at fixed box and site-plane reflection positivity are the same as at theta = 0,
so they cannot give (*) by themselves.
(d) At theta = 0, D(n) <= 2^-13 forces odd topological charge with probability at least 0.34 in the box of side 2n.
Points (c) and (d) concern the original test, q = 1. For q >= 2 no obstruction of this kind is proved; whether one exists for 4D SU(2) is open. Point (a) excludes every fixed q. For the plain Wilson action (c) and (d) use a charge
local to one hypercube that we construct for almost every field; a second internal referee confirmed the construction and closed one gap in it (core/referee2/REPORT.md).

**Two approaches that do not work as we hoped.** (i) Zero-free regions of the torus partition functions in complex b do imply a gap, but flux tubes wound round the torus are expected to produce zeros beyond 45 degrees in the scaling variable,
which gives an exponent twice the true one, outside the margin of Theorem 7 (expected, not proved: it uses an unproved bound on the string tension). (ii) A variance inequality for the total action between a box and its double is equivalent to
the lattice gap at every coupling, so it is a restatement, not a simplification.

**A partial positive result (lattice).** On a fixed small l x l torus with 't Hooft twist -1, times Z^2, SU(2) Wilson theory has a transfer gap for beta >= beta_0(l). (Not new: T. Misumi, arXiv:2612.00849, is earlier and stronger.)

**Theorem 6 (a gap that survives the continuum limit, compactified case; SU(2)).** On R^2 x (twisted torus of side R), 't Hooft twist -1, at unit-scale inverse coupling bhat >= bhat_0 for the unit blocks into which R is cut
(their number grows like a power of log bhat), the transfer gap in each electric-flux sector is at least 0.78/R uniformly in the lattice cutoff, and limits of the e = 0 sector measures cluster at that rate for bounded block observables.
R is small in physical units and bhat_0 is astronomically large. This is not a statement about R^4, and nothing here carries it to large R. (Relative to the construction; one internal referee.)

**What happens when l grows (numerical).** In each flux sector the box number at sides (l,l,4l,4l) is 3.28e-4 + 3.32e-5 g^2 + O(g^4) in the continuum extrapolation, and the lowest energy times l is
pi - 0.0529 g^2 + O(g^4). So near weak coupling the test gets slightly worse as l grows. Nothing follows for g^2 of order one.

**Computer assistance.** The printed schedule of the construction needs a reference inverse coupling of at least exp(exp(16)) even with all unnamed constants set to 1. A finite computation starting from there is out of reach.

## 4. Questions for an expert

1. Is Theorem 2 right as an argument, in particular the use of the construction's slab bounds for unbounded fields?
2. Is the comparison of two periods in Theorem 3 right for the scalar term, which the published text excludes from its statements?
3. Is there a known inequality for SU(2) theory with uniform coupling that sees the topological charge and compares a box with its double?
4. Is Theorem 5 right, in particular the step from finitely many low torus levels to a gap in each phase?
5. Which parts are new? The one-box test and its doubling, the passage to the continuum under an existence hypothesis (unique vacuum, one phase, every compact simple group), the implication from zero-free regions to the gap, and the 45 degree limit are already in Bhattacharjee et al.,
preprints.org 202611.1282 v4 (8 December 2026, not peer reviewed). `prior-art/COMPARISON.md` has the item-by-item comparison.

## 5. Not settled

- (*), (**) and (T_q) themselves, or the lattice bound of Theorem 7.
- Independence of the infinite-volume limit from the sequence of periods. For the original test (q = 1) we have a proof with one internal referee (uniqueness/ML2_PROOF.md and
  uniqueness/derivative/DERIVATIVE.md), for schedules with a finite list of extra delays. For q >= 2 one further lemma is open.
- Whether a theory built directly on the lattice with G-valued links equals the one built from the cover. Not needed for the statement above.
- Full non-triviality of the construction (exclusion of every generalised free field), raised by J. L. Nielsen (PhilArchive NIETOA-3); our reading of that paper is in sources/OBJECTION_NIELSEN.md.

## 6. Where the proofs are

Theorem 1: step-a/YMBox.lean, continuum-transfer/B_PROOF.md section 2. Theorem 2: B_PROOF.md section 3, with section 10. Theorem 3: two-periods/ML1_PROOF.md, with section 12, and
B_PROOF.md section 5. Theorem 4 and the lattice gap: core/CORE.md, with section 9. Theorem 3': weak-target/TARGET.md section 2.1 with its Revision 1. Theorem 5: cover-groups/COVER.md, with section 7, and two-periods/unequal/UNEQUAL.md. Theorem 6: corridor/CORRIDOR.md with its Revision 1. Theorem 7: two-cutoffs/TWO_CUTOFFS.md with its Revision 1. Lean: step-a/. Numerics: one-loop/ONE_LOOP.md. Constants: weak-end/CONSTANTS.md. Referee reports: the referee1 folders.
