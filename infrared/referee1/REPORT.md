# Referee 1 of INFRARED.md

22 Dec 2026, +04. Adversarial reading, no step taken on trust from the author. Not checked: the proofs inside the OpenAI text, the proofs of UNEQUAL, TWO_CUTOFFS and CORE, and the theorems quoted from memory.
Pages opened and compared with the quotations: 20-23, 331-332, 376-399, 408-411, 605-606, 666, 749-751. Every quotation used in Theorems 1, 3, 5, 6, 7 says what the document says, with the stated quantifiers
(ker H_alpha = C Omega_alpha for EVERY character, p.389; (46.4), (46.5) uniform in the character, p.391; (92.1) in every vacuum phase, p.749).
Program: check_referee1.py, check_referee1.log (one process, under 2 s, floating point, planted wrong case caught, 0 failures).

## 0. Result

The main bounds hold: the torus bound (2.1), Theorem 5 (all four parts), Theorem 6 (A), (B), (C), Theorem 7, Theorem 8, and the dichotomy (i)-(v).
Two printed statements are false: the excluding fact of scenario IV (E1) and formula (ii) of Theorem 3 (E2, repaired by one factor). One sentence after Theorem 6 is false (E3).
Four further statements go beyond their proofs (E4-E7). None of the eight candidate contradictions is wrongly dismissed.

## 1. Errors, most serious first

**E1. Section 6, scenario IV: the additional fact does not exclude the scenario. FALSE as printed.**
The row contains two branches: many levels with E -> 0, and "exponentially many levels (P >= c L)". The fact is "any q+1 torus levels below delta contain two that a local field tells apart".
In the second branch there may be no level below delta except the lowest one, and then the fact is true and empty.
Example, from the document's own section 2: (gapped theory with one phase) x (sheet model Z = sum_mu 2^(n_mu), sheets at unit physical distance, that no field sees). It has one phase, a gap and a stress tensor, so the facts of rows I to III hold as well. The torus gap is >= min(m, log 2) on every torus. Take q = 1, delta below that: one level below delta, so the fact holds.
But R_q(L;(2L)^3) >= binom(3*4^L, q) 2^(-qL) -> infinity, so every (T_q) fails at every size (log, IV). So the four facts of the table together do not give (T_q) for any q.
*What the fact lacks.* (a) sup_k P(2^k R_0) < infinity, which the text names only afterwards as "a smaller first target". It is a second necessary entry of row IV, not an option.
(b) A margin c > 0 and a finite list of fields, independent of the torus. Without it any two levels are told apart.
(c) Theorem 3 on the boxes w that occur in (T_q), not only on cubes.
*With (a), (b), (c) the exclusion is true.* Proof. If P is bounded, h(L;2Lw) <= C_w (the exchange identity as in Theorem 4; for sides that are not powers of 2, the free-side argument of B_PROOF A(iii)). If (T_Q) fails at 2L, the first Q+1 levels on the box 2Lw have E <= C/L, so each has weight p_i >= p_min > 0.
By Theorem 3 (corrected, E2) the vector of field values of EACH of these levels is within o(1) of a point of a simplex with k vertices. Cover the simplex by N(c,k) cells of diameter < c/2. If Q >= q N(c,k), one cell holds q+1 levels, no two of which are told apart: contradiction. QED (mine, not refereed)

**E2. Theorem 3 (ii), displayed formula: a factor e^(d eps_i) is missing. FALSE as printed, one-line repair.**
bold A is the slab operator of width d divided by lambda_1^(d/a_N); the factor e^(2 d eps_i) in nu_R^A shows this. For A = 1 it is e^(-dH), so <i|1|i> = e^(-d eps_i), not 1. The step "A = 1 gives sum c_beta = 1" is therefore wrong unless eps_i -> 0 in p-probability, and the left side depends on the width of the slab while the right side does not.
eps_i -> 0 is not automatic. With the invisible sheet factor on the cube of side R, weight 3/4 sits at eps = log 2 and sum p_i |<i|1|i> - 1|^2 = 0.1875 for every R (log, T3). This is again the exponential branch of scenario IV, where the theorem is supposed to help.
*Correct statement.* sum_i p_i | e^(d eps_i) <i|A|i> - sum_beta c_beta(i) S_beta(A) |^2 -> 0, c_beta(i) = e^(d eps_i) <i|e_beta|i>.
*Proof.* sum p_i |e^(d eps_i) <i|A'|i>|^2 <= nu_R^(A')({0}), and this tends to 0, since mu_(A') does not charge [-delta,delta], delta < m. For A = 1 both sides are 1 exactly. The correction that makes S_alpha(e_beta) = delta exact has size O(e^(-mt)), and the same formula bounds its diagonal in L^2(p) by O(e^(-mt)); no bound on operator norms on the torus is needed. QED
When P(R) = o(R) the printed form also holds, because then sum p_i eps_i = -h'(R) <= 2 h(R/2;(R)^3)/R <= 2 P(R/2)/R -> 0 (h is convex and decreasing in the time side).
The interpretation ("a level drawn with weights p_i looks like a mixture of the k phases") stands with normalised expectation values. The first half of (ii) is correct.

**E3. After Theorem 6: "If (PL) fails for every field, there is no scaling limit in this sense". FALSE.**
Generalised free field with masses 1/L_k, L_(k+1) = L_k^4, weights exp(-L_k^(1/2)). It is massless and G falls faster than every power: -log G(s)/log s is at least 4.8, 4e2, 1e14 on successive ranges.
At l_k = L_k^(7/8) only the term of mass 1/L_k matters, and G(l_k r)/G(l_k) -> r^-2, the massless free two-point function (log, T6: 1.0000 at r = 1/4, 1/2, 2, 4 for k = 2, 3).
(PL) is sufficient, not necessary. Write "the proof gives none; e^(-1/M) has none". Scenario II remains a correct class, but its heading "without a power law" does not mean "without an infrared limit".

**E4. Corollary to Theorem 7: "the constructed theory is never its own infrared limit". Not proved for the limits of this document.**
Proved: no covariance under a single dilation. So S is not the FULL limit l -> infinity of its own rescalings: f(s) = s^8 G_Theta(s) would satisfy f(ls) -> f(s) for all s, hence be constant, against (92.1).
The document only has limits along subsequences. There S* = S needs only f(l_k s) -> f(s), a recurrence, which the argument does not exclude: a mass density that contains longer and longer shifted copies of itself does this at the level of the trace two-point function, with the ultraviolet law (92.1) and with Theorem 5 satisfied.
Same remark for "a genuine flow between two different regimes". Restrict both sentences to full limits.
*Also:* "covariance forces weight 4 for T" uses that the dilation maps W_(<=4) to itself and that conserved symmetric tensors there form one line modulo delta_ab 1. That is Corollary 31.1 [p.331]; cite it.

**E5. Theorem 1 (vi): wrong range of R_0.** (F) speaks of every R_0. COVER Theorem 4(b) concludes only for hierarchies extracted along periods in {2^k R_0}. For S extracted along {4 * 2^k}, a passing (T_q), q >= 2, at R_0 = 12 says nothing about S: independence of the periods is proved for q = 1 only (B1 for all periods; uniqueness Theorem 3), for q >= 2 with an extra hypothesis (uniqueness Theorem 5).
*Repair.* In (F) and (vi) take only R_0 such that infinitely many periods of S lie in {2^k R_0}. Then the proof is right: on a subsequence of periods on which the hypothesis held, the limit is the same S. The last claim of section 6 ("excludes all four at once") has the same scope.

**E6. Row 5 and section 6: the reading of Theorem 8.** The theorem is correct and speaks of the first PASSING SIZE n(b): n(beta_N) a_N -> infinity. Row 5 turns this into "a lattice gap ... whose length exceeds every multiple of 1/a_N", section 6 into "a gap that is too small in physical units".
What is known is gap >= (log 2)/n(b). No converse is proved, and scenario IV is the case where it fails: the gap of the local fields stays >= m in physical units while no size passes. Write "passing size" in both places.

**E7. Section 5, last paragraph, property (3) does not separate SU(2) from filter A.** "Share of odd charge >= 0.218 at sizes with D_0 < 0.575" follows from D_pi >= 1.1507 and r <= 1. Both hold for SU(2) with adjoint SCALARS and a positive measure: (Q1)-(Q3) concern the links only, and TARGET Theorem 1 uses them for such a theory.
This class contains the version of A with a Coulomb phase and a photon. (3) separates only from versions with massless adjoint fermions, as row 6 says. Properties (1), (2) do separate.

**E8. Theorem 4, "if and only if".** Boundedness of P on the whole sequence is sufficient. Convergence along k_i needs only that P(2^(k_i + j) R_0) is bounded in i for each fixed j. "Only if" is unproved, and false for number sequences that obey only P(2L) <= 27 P(L).

**Small points.**
1. Theorem 6 (B): the bound proved is C_n delta^(-K'n) with K' > K, as in (A), not delta^(-Kn): with K itself the running minima need not go to infinity.
2. Section 1: "a stress tensor of size exactly (distance)^-4". Theorem 7 gives only that l_k^4 norm(I_T(c l_k)) does not tend to 0. The massless scalar with improvement term, quoted under Theorem 5, has size (distance)^-3.
3. Section 0 item 2 and "sharpest form": Theorem 3 covers cubes and levels weighted by p_i; the failing boxes have sides L and wL. "At most k classes" should be "mixtures of k phases" (a simplex, not k points).
4. Section 0 item 3: "every size" means every size 2^k R_0.
5. Section 0 item 5: argument 2 excludes helicity >= 2, not the theta = pi pattern.
6. "The flux sectors are exactly invisible to contractible loops": such loops have no matrix elements between sectors. Their expectation values in two sectors may differ on a finite torus.
7. check.log, first line, contains a local path. The folder is published: rerun without the warning.

## 2. Steps certified

**Theorem 1 (i)-(v).** (i): both sides are continuous in alpha for each fixed word polynomial and t; the converse is a spectral argument on a dense set. (ii): the spectral measure of psi_A is the mu-integral of those in the phases; a closed set of full measure is X by full support. (iii), (iv) correct. (v): exclusive and exhaustive (finitely many gapped phases have a common gap).
**Models.** (a) as quoted. (b): S_k -> S_infinity at separated points, gaps 1/k -> 0, limit phase gapped; correct, without stress tensor as stated. (c): correct, stress tensor and Ward identities hold phase by phase and are linear in S.
(d), q = 1: eight levels, one phase for gauge-invariant local fields. (d), every q: the 3n hyperplanes that contain the time axis give 4 levels each, the ones orthogonal to it a rank-one factor per time slice; every (T_q) fails at every size since the listed shapes include sides B(q)L.
All four alternatives occur; no single model has all proved properties of the construction, and the document says so for (b) and (d).

**Theorem 2.** t(2L) <= e^(-L Delta) t(L); h <= p; p(L;4L,w') <= 2p(L;2L,w') + p(2L;2L,w') <= 3p(L;2L,w') for arbitrary w', because p decreases in its time side (h is convex and decreasing); three sides give 27.
t(2L;(4L)^3) >= 1/90 follows from failure at all later sizes by TARGET Theorem 2 at 2L. log 90 = 4.4998 <= 4.5. Limit version: if liminf t < 1/90, then P_oo < 1/46 at some later size. The case q >= 2 is correct. The sheet model has gap log 2 and P = 2L log 2 + log(9/4) + o(1).
Independent check on 132 cases (lattice scalars x sheets with 2 or 3 colours x 1, 2, 8 vacua): 0 violations, largest ratio 0.304.

**Theorem 3 (i)**, first half of (ii), and the fact {M_A} = A_0 when X is finite: correct. Convergence of two-sided Laplace transforms on all of t > 0 controls both tails.

**Theorem 4** (the implication): correct, small shapes included. **Charge parity:** correct (0.2189); if Z(pi)(n) = 0 then all Z(pi)(kn) vanish and the claim is trivial.

**Theorem 5.** *Local finiteness:* on {1 <= |p| <= 2} the 00,00 component of spin 0 is (|p|/M)^4 and of spin 2 is (2/3)(|p|/M)^4, so M^-4 (d rho_0 + d rho_2) is finite on 0 < M <= 1.
*E(2):* on a finite-dimensional unitary representation the characters of the translations form a finite set invariant under rotations, so only 0. The symmetric tensors invariant under both null translations have dimension exactly 2, spanned by p_a p_b and eta_ab (rank computation, log T5). Conservation removes eta_ab, and the trace of p_a p_b is 0.
*Decay:* s^6 G_Theta = 9 int k(Ms) M^-4 d rho_0, k bounded by 0.3310, k(infinity) = 0; the part M > 1 is exponentially small. The integral 8/M^4 is correct. (ii) with the terms M^-4 d^4 Delta_M and the massless part is correct. No gap is used.

**Theorem 6.** (A): running minima exist and go to infinity for K' > K; limit non-zero, bounds r^-K' and r^-2 correct. (B): log n is convex (three lines, sup over the unit ball of V); one direction separates n points by c_n delta; O(4)-stability of V makes n(l) independent of the direction; the transverse derivative is controlled by |P| <= H; the listed properties are closed conditions. (C): correct, and the possible vanishing of S* is stated honestly.

**Theorem 7.** The scaling l^4 is exact in (3.9); constants drop out; derivatives converge with the family. The Corollary is correct for a single dilation (see E4).
**Theorem 8** and the convexity statement of row 4: correct. In row 4 the continuum part is correct: at output horizon 5 only the unit and Theta have one-point functions, so the difference is O(r^g), g < 6, if the values of Theta agree.

## 3. The eight candidate contradictions

| # | Verdict of the document | Referee |
|---|---|---|
| 1 | wrong argument | agree |
| 2 | excludes gravitons only | agree; Theorem 5 (iv) removes the coupling of massless scalars to Theta, not the scalars |
| 3 | removes the theta = pi pattern only | agree: Cor. 43.1 makes every phase reflection invariant, coexistence without symmetry remains |
| 4 | no contradiction | agree: equal values of Theta are compatible with (b), (c); convexity after N -> infinity is missing |
| 5 | wrong for both cases | agree; wording of the second case, E6 |
| 6 | no decay | agree; separates from massless adjoint fermions only, E7 |
| 7 | a count, no gap | agree (62 <= 186) |
| 8 | does not exclude flux-neutral massless sectors | agree |

I found no ninth contradiction.

## 4. The four scenarios

| Scenario | Does the named fact exclude it? |
|---|---|
| I | yes, for a scalar field O: (PL) + (VD) give a non-constant S* (G* <= r^-2), Theorem 7 forbids it |
| II | yes, in the stated sense: it is moved into I. See E3 for the wording |
| III | yes: dim ker H finite gives finitely many phases. For (b): m_alpha is upper semicontinuous by Theorem 1 (i), lower semicontinuity gives a positive minimum |
| IV | **no** (E1). Needs also sup P < infinity, a uniform margin, and Theorem 3 on the listed boxes |

The list is exhaustive under (F), with the scope of E5: every S is in (a), (b), (c) or (d), and I/II divide (a).
The final sentence on the length bound e^(sigma b) needs the window of couplings, "large enough b" without a number, and the special schedule S* (TWO_CUTOFFS, Corollary B and its Revision 1, item 3).
