> **Superseded (23 December 2026).** The current statement, with the looser threshold 0.058 and fuller credit to others, is in paper/SUMMARY.md and paper/PAPER.md. This page is kept for the record.

# What is proved so far: the mass gap reduced to one inequality (22 Dec 2026)

Everything here is RELATIVE to OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026: its theorems and estimates are taken as given (its Lean
release was checked by the Yang-Mills group; the estimates we quote were not checked by us). Our proofs have each had ONE internal
referee, not an outside expert. Nothing here says whether the inequality is true.

Setting: G compact, connected, simply connected, simple. One Wilson trajectory of the construction with stipulation S and schedule S'
(two-periods/ML1_PROOF.md, sections 1 and 12). beta-bar = inverse coupling at unit length; R = physical period; b near beta-bar.
D_N(R_0; b) = 16 log Z(side R_0) - log Z(side 2R_0) at one bare coupling and lattice spacing a_N.

**Theorem 1.** D_N(R_0; b) converges as N -> infinity to a continuous function D_infinity(R_0; b). [B_PROOF 5.3 + ML1_PROOF]
**Theorem 2.** If for ONE admitted R_0 (large enough for eps(R_0) < r_b/2)
      sup over |b - beta-bar| <= eps(R_0) of D_infinity(R_0; b) < 2^-13,                                    (*)
then every infinite-volume theory of the construction on that trajectory has: Hamiltonian gap >= (log 2)/R_0 on the whole vacuum complement, unique vacuum,
exponential clustering in every Euclidean direction, one phase, joint spectrum in {0} u {p^2 >= ((log 2)/R_0)^2}. [B_PROOF 3, 5.4]
The lattice half (one passing box forces the gap) is also proved in Lean for the Wilson action, with threshold 1/46 (step-a/final/).

**Theorem 3 (weaker target, cover-groups/COVER.md, one internal referee).** (T_q), 'at most q low torus levels' for one fixed finite q, at one R_0 and the couplings of the periods 2^k R_0, already gives a gap in every vacuum phase.
It follows from ONE inequality (*_q) for the limits of the ratios Z(jL,wL)/Z(L,wL)^j at one R_0 (UNEQUAL.md, final inequality). So step C may aim at (T_q). Every compact connected simple G reduces to its simply connected cover.

**Threshold (weak-target/TARGET.md 2.1, one internal referee).** 2^-13 in (*) may be replaced by 1/46; stronger: rho_oo(2;(2,2,2);b) > e^(-1/46) at one R_0 for all |b - beta-bar| <= eps(R_0) gives a gap >= 0.0109/R_0.

Still open:
1. **(*) for one R_0. This is the whole remaining difficulty of the gap (step C). No known method. Constraints on any proof: core/CORE.md sections 2-4 and 9 (one internal referee).**
2. Independence of the infinite-volume limit from the sequence of periods: proved for q = 1 (uniqueness/ML2_PROOF.md with Revision 1, one internal referee) except for one derivative bound that the text gives only in prose. Open for q >= 2 (ML3). Not needed for the gap.
3. (closed 22 Dec) (T_q) as one inequality in the continuum: two-periods/unequal/UNEQUAL.md, one internal referee.
4. Existence itself rests on the construction above. The published objection (PhilArchive NIETOA-3) was read on 22 December: sources/OBJECTION_NIELSEN.md.
Prior art: the one-box reduction is in preprints.org 202611.1282 v4; see prior-art/COMPARISON.md.

**Lattice form (two-cutoffs/TWO_CUTOFFS.md, one internal referee, repairs in its Revision 1).** On trajectories with schedule S*, a lattice length bound exp(sigma b) with sigma < 4.03 (SU(2); expected 2.69) at one large b, uniformly over the
terminal window, gives (*). **Uniqueness (q = 1)** is proved from displayed statements plus schedule conditions (uniqueness/, two internal referees).
