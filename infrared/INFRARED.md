# INFRARED: what the constructed theory looks like if no box ever passes the test

Lane infrared, 22 Dec 2026, 18:28 +04. Paper proofs, NOT REFEREED. PROVED = proof here, relative to the construction and to the lane files named. QUOTED = text, with page, or a theorem of others (from memory unless a page is given).
CHECKED = floating point, check_infrared.py. MODEL = expected, not proved. No novelty claimed, no literature search.
[p.N] = OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026. F1-F8, Step n: ../continuum-transfer/B_PROOF.md. (T_q): ../cover-groups/COVER.md section 5. P, t, h, p: ../weak-target/TARGET.md.

## 0. Verdict

1. **No contradiction found.** The proved properties of the construction are compatible with every alternative below, as far as I can show.
2. **Four alternatives (Theorem 1, PROVED).** For a limit theory S: (a) some vacuum phase is massless; (b) every phase has a gap but the gaps have infimum 0; (c) one common gap, infinitely many phases; (d) finitely many phases with a common gap.
   (a), (b), (c) each force every (T_q) to fail at every size. In (d) a failure is due only to torus levels that local fields cannot tell apart (Theorem 3).
3. **On the torus (Theorem 2, PROVED).** If the q = 1 test fails at all sizes, then at every size L the first excitation energy on the torus of side 4L is at most (4.5 + 27 P(L))/L. So either the torus gap closes at least like 1/L, or P is unbounded.
4. **Proved infrared bounds.** In every phase the two-point function of the stress trace satisfies s^6 G_Theta(s) -> 0, also without a gap, and no massless one-particle state couples to Theta (Theorem 5).
   Infrared limits of two-point functions exist under one power-law hypothesis (Theorem 6). For n-point functions the limit exists but could be zero; one named bound is missing.
5. Of eight candidate contradictions, each is either consistent with a legitimate massless theory, or excludes only the theta = pi pattern (section 5).

## 1. Intuition

A failing box says: "the torus has more than one important state". There are three reasons. A light excitation (its momentum states crowd the bottom of the spectrum). Several vacua. States that differ only by something global, for example flux through a hole of the torus.
On R^4 only the first two leave a trace. The stress tensor decides whether the first is visible at large distance: Ward identities fix its normalisation, so any non-constant long-distance theory must carry a stress tensor of size exactly (distance)^-4.
*Extremal examples:* free photons (all sizes look alike), Z_2 gauge theory (hidden levels), a mixture of theories with different masses (many phases). *Hypothesis doing the work:* reflection positivity in all directions, and the conserved stress tensor.
*Units:* S lives at unit length a_0 = 1; L, R, s, lambda are lengths; G_Theta has dimension 8; P, D, t are numbers.
*Limit of the method:* every statement here holds also for legitimate massless theories, so none of it can produce the gap.

## 2. Dichotomy

**Hypothesis (F).** For every q and every R_0 the hypothesis of COVER Theorem 4(b) is false. **Hypothesis (F_1).** P_oo(2^k R_0) >= 1/46 for all k, P_oo the limit N -> oo, then R -> oo, of P at the couplings of the trajectory (it exists: B_PROOF P2, UNEQUAL Theorem V).
By TARGET Theorem 2, (F_1) says that the q = 1 test never passes on the sequence 2^k R_0. If P_oo < 1/46 at one size then P_oo -> 0.

QUOTED: S = integral of S_alpha d mu(alpha) over the compact metrizable space X of characters of the ground algebra A_0; mu has full support; alpha -> S_alpha(A) = alpha(M_A) is continuous [p.379-381]; ker H_alpha = C Omega_alpha for every alpha [p.389];
each phase is O(4) covariant, reflections included, and M_A = M_A^* for real clusters [Cor. 43.1, p.380-381]. Let m_alpha >= 0 be the infimum of spec(H_alpha) without the point 0.

**Theorem 1. PROVED.** (i) {alpha : m_alpha >= m} is closed for every m. (ii) spec(H) of the unselected S is contained in {0} u [m,oo) if and only if m_alpha >= m for all alpha. (iii) If m_alpha = 0 then spec(H_alpha) = [0,oo), and by Lorentz invariance
the masses in the phase have infimum 0. (iv) If every phase has a gap, then some open set of phases, of positive probability, has one common gap. (v) Exactly one of the alternatives (a), (b), (c), (d) of section 0 holds.
(vi) Under (a), (b) or (c) every (T_q) fails at every size, in the sense (F).
Proof. (i) m_alpha >= m if and only if S_alpha((Theta A) tau_t A) - |S_alpha(A)|^2 <= e^{-mt} [S_alpha((Theta A)A) - |S_alpha(A)|^2] for all t >= 0 and all word polynomials A: "only if" is spectral calculus; "if" is B_PROOF Step 5 and density. Both sides are continuous in alpha.
(ii) H on K^perp is the direct integral of the H_alpha on Omega_alpha^perp. A closed set of full measure is X. (iii) The joint spectrum is closed and invariant [p.21, 389]; a point of mass M gives all energies >= M. (iv) X is the union of the closed sets {m_alpha >= 1/n}; Baire;
non-empty open sets have positive measure [p.381]. (v) Clear. (vi) COVER Theorem 4: a passing (T_q) gives at most q^2 phases with one common gap. QED

**Models: each alternative occurs in general.**
| Alt. | Model | Status |
|---|---|---|
| (a) | free Maxwell field; 4D U(1) lattice theory at weak coupling | QUOTED (Guth; Froehlich-Spencer) |
| (b) | phases S_k with the one field phi_1 + c_k phi_(1/k), phi_m free of mass m, c_k -> 0. The limit phase phi_1 is gapped. This model has no stress tensor. With a canonical stress tensor I have no example (if the light field keeps its share of T, the limit phase is massless and (a) holds) | PROVED for the stated model |
| (c) | S = sum 2^-k S_(m_k), free fields of masses m_k = 1 + 1/k: covariant, reflection positive, with stress tensor, all phases of gap >= 1 | PROVED (direct integral) |
| (d), q = 1 fails | 4D Z_2 gauge theory at large coupling: 8 levels, one phase for local fields | QUOTED expansion |
| (d), every q fails | for each hyperplane of Z^4 (four orientations, all heights) an independent 3D Z_2 gauge theory in its deconfined phase: local, positive couplings, hypercubic symmetry, one phase for local gauge-invariant fields, gap; at least 4^(3n) degenerate levels on the three-torus of side n | PROVED from the QUOTED 3D Z_2 expansion. Not rotation covariant in a scaling limit; with rotation covariance I have no example |

**Theorem 2 (torus). PROVED.** One bare coupling, L even. Let Delta(4L) be the first excitation energy on the cubic three-torus of side 4L. If t(2L;(4L)^3) >= 1/90 (true whenever the test fails from 2L on), then
   **L Delta(4L) <= log 90 + h(L;(4L)^3) <= log 90 + 27 P(L).**                                                          (2.1)
Under (F_1) this holds at every size L = 2^k R_0, in physical units, up to o(1) as N -> oo (if t were below 1/90 in the limit, P_oo would tend to 0). Consequences: if P is bounded along the sizes, the torus gap is O(1/L) at every size. If Delta >= eps on all these tori, then P(L) >= (eps L - log 90)/27: exponentially many effective levels.
Proof. t(2L) <= e^{-Delta L} t(L) on the same torus. h = log(1+t), and h(n) <= p(n) because p(n) = 2h(n) - h(2n) and h decreases. By the exchange identity (B_PROOF 2(f)) and monotonicity of p in the time side, p(L;4L,w') <= 2p(L;2L,w') + p(2L;2L,w') <= 3 p(L;2L,w'). Three sides. QED
For q >= 2: if (T_q) fails at size 2L, some shape w in {1..B(q)}^3 has tail sum_{i>q} >= sigma_q at time 2L (converse of (L2)), so L E_(q+1)(2L w) <= log(1/sigma_q) + h(L;2L w).
*The second branch is real in the abstract class.* Z = sum over mu of 2^(n_mu) (hyperplanes orthogonal to one direction, each with one of two colours, all of one orientation) is local with T >= 0 in all directions, Delta = log 2 on every torus, and P(L) ~ 2L log 2. So a uniform torus gap does not imply the test. CHECKED.

**Theorem 3 (what local fields see). PROVED.** Periods R = R_j of the extraction, N large. Cubic three-torus of side R, energies eps_i above the lowest level, p_i = e^{-eps_i R}/sum e^{-eps_j R}. A a finite combination of smeared words in a slab of width d, bold A its slab operator,
nu_R^A = sum_{ij} p_i e^{2 d eps_i} |A_ji|^2 delta(eps_j - eps_i).
(i) nu_R^A converges to the spectral measure mu_A of H in psi_A, weakly after multiplication by e^{-t w}, t > 0.
(ii) In alternative (d) with gap m and k phases: for every delta > 0 the total weight sum p_i |A_ji|^2 over pairs with eps_j - eps_i in (delta, m - delta) tends to 0; and there are numbers c_beta(i) >= 0 with sum_beta c_beta(i) = 1 such that for every A
   sum_i p_i | <i|A|i> - sum_{beta <= k} c_beta(i) S_beta(A) |^2 -> 0.
So a torus level drawn with the weights p_i looks, on every fixed region, like a mixture of the k phases, however many levels there are.
Proof. (i) omega((Theta A) tau_t A) = integral of e^{-tw} d nu_R^A(w), and it converges to S((Theta A) tau_t A) for every t > 0 (smeared tests, [p.22, 379]). Convergence of Laplace transforms on an open interval gives weak convergence of the tilted measures. (ii) The first part is (i), since mu_A does not charge (0,m).
A_0 = C^k has finite dimension, so the linear space {M_A} is closed, and it is closed under products by (42.8) [p.379]; hence {M_A} = A_0. Choose e_beta, a limit of elements (Theta C) tau_t C, with character values S_alpha(e_beta) = delta_(alpha beta); then <i|e_beta|i> >= 0 up to small errors. A' = A - sum S_beta(A) e_beta has
M_(A') = 0, so mu_(A') has no atom at 0 and lives on [m,oo); by (i) the diagonal terms of A' vanish in the limit. A = 1 gives sum c_beta = 1 up to errors that can be moved into c. QED
*Limits.* The theorem speaks of cubic tori. For SU(2) the 8 electric flux sectors are exactly invisible to contractible loops. They alone cannot make every (T_q) fail: that needs infinitely many hidden levels inside one flux sector.

**Sharpest form.** Under (F): masslessness, or infinitely many vacua, or an unbounded number of torus levels of which local fields see at most k classes. The step that is missing, "hidden levels are finitely many", is not in the text and not in our files.

## 3. Infrared limits: box numbers

**Theorem 4. PROVED.** Assume (F_1) and sup_k P_oo(2^k R_0) < oo. Then along a subsequence k_i -> oo the normalised logarithms F(n) = log Z(2^(k_i) R_0 n) - f_i n_1 n_2 n_3 n_4 converge for all dyadic shapes n = (2^(j_1),..,2^(j_4)), j in Z^4. The limit F* is symmetric in the four sides,
F*(a;w) = -a E*(w) + log sum_i x_i*(w)^a with 1 = x_1* >= x_2* >= ... >= 0 in every direction, and **P*(2^j) >= 1/46 for every j in Z**, small sizes included.
Proof. Fix f_i by F(1,1,1,1) = 0. Doubling a side: F(2a;w) = 2F(a;w) - p(a;w), so all values are fixed by the numbers p. These are bounded for each shape: lower the time side to half the shortest transverse side (p increases), then p(n;2v,w') <= 2p(n;v,w') + p(n;2n,w') for v >= 2n, by the exchange identity.
Diagonal subsequence. x_i <= C/i at half the time gives convergence of the sums; symmetry and P >= 1/46 pass to the limit. QED
So a complete "infrared torus theory" exists if and only if the effective number of levels stays bounded. The bound is not proved: positivity gives only P(2L) <= 27 P(L). An infrared-free theory violates it (MODEL: P grows like log log R).

**Charge parity.** From the proof of the CORE Corollary: -log r(2n) = -16 log r(n) + D_pi(n) - D_0(n), r = Z(pi)/Z(0) in [0,1], D_pi >= 1.1507 (when Z(pi) != 0). PROVED consequence at every size: **D_0(n) >= 0.575, or odd charge has probability >= 0.218 in the box 2n.** It passes to the limits of Theorem 4.
It does not contradict failure: a failing box may have large D_0, and photons have D = 33 (OBSERVABLE).

## 4. Infrared limits: local fields

Fix a phase alpha. O^c = O - <O>. I_O(l) = the slab operator with O^c at the centre of a slab of width l, so I_O(l+2s) = E_s I_O(l) E_s [p.379, 383]. O^l(x) = O^c(l x).

**4.1 Without normalisation. PROVED from (42.8) [p.379].** S(O_1(l x_1)..O_n(l x_n)) converges as l -> oo, for all distinct x_i, no subsequence, to the integral of prod S_alpha(O_i) d mu(alpha). It is a constant and records only the one-point functions of the phases (only O(4) scalars survive, pseudoscalars vanish by Cor. 43.1).

**Theorem 5 (decay, no gap assumed). PROVED.** In every phase:
(i) (QUOTED, (46.4)-(46.5) [p.391]) spectral weight of a smeared word in {0 < E <= u} is <= C u^2 and its connected two-point function is <= C s^-2, C independent of the phase. For a scalar field, s^2 G_O(s) is even non-increasing, because Delta_M(s) s^2 decreases in s.
(ii) the connected two-point functions of the stress tensor are <= C s^-6 for s >= 1;
(iii) **s^6 G_Theta(s) -> 0 as s -> oo**, and the integral of |x|^2 G_Theta(x) over |x| >= 1 is finite;
(iv) no massless one-particle state couples to Theta: the spectral measure of Theta has no mass at p^2 = 0.
Proof. Let N_(ab,cd) be the two-point spectral measure of the Minkowski stress tensor: positive, tempered, covariant, with p^a N_(ab,cd) = 0 [Prop. 46.4, p.396]. At mass M > 0 the little group is SO(3), and conservation leaves symmetric spatial tensors = spin 2 + spin 0, each once:
N = integral of (d rho_2 Pi_2 + d rho_0 Pi_0), Pi_0 = t t, t_ab = eta_ab - p_a p_b/M^2. The 00-components contain |p|^4/M^4, and N is finite on compact sets, so the integral of M^-4 (d rho_0 + d rho_2) over M <= 1 is finite.
At p^2 = 0, p != 0: the quotient by null vectors is a finite-dimensional unitary representation of the little group E(2), so its translations act trivially; the invariant symmetric tensors are A p_a p_b + B eta_ab, and conservation gives B = 0. The trace is 0: (iv). At p = 0 there is only the vacuum [p.389].
So G_Theta(s) = 9 int Delta_M(s) d rho_0, and s^6 M^4 Delta_M(s) = k(Ms), k(x) = x^5 K_1(x)/(4 pi^2), bounded by 0.332 (CHECKED), k(0) = k(oo) = 0. Dominated convergence with M^-4 d rho_0 gives (iii); int |x|^2 Delta_M d^4x = 8/M^4 gives the integral.
(ii) is the same estimate for N; the massless part p_a p_b p_c p_d gives s^-6. QED
The rate in (ii) is reached by a massless scalar phi with T containing (d_a d_b - delta_ab box) phi. A scale-invariant infrared theory would have s^-8.

**Theorem 6 (limits with normalisation).** (A) PROVED. Let O be a scalar field in the phase with G_O(l_j) >= l_j^-K for some l_j -> oo (PL). Then there are l_k -> oo such that G_O(l_k r)/G_O(l_k) converges, locally uniformly in r > 0, to G*(r) = int Delta_M(r) d rho*(M^2), G*(1) = 1,
G*(r) <= r^-K' for r < 1 and <= r^-2 for r > 1: a non-trivial, covariant, reflection-positive two-point function.
(B) PROVED. Let V be a finite-dimensional O(4)- and adjoint-stable space of fields and n(l) = sup over |O| <= 1 in V of ||I_O(l)||. If n(l_j) >= l_j^-K for some l_j -> oo, then for suitable l_k -> oo all n-point functions of O^(l_k)/n(l_k) converge on separated configurations, to a hierarchy S*
that is symmetric, translation and O(4) covariant with the same label matrices, reflection positive in every hyperplane, and bounded by C_n delta^(-Kn).
(C) What (B) does not give: S* may vanish. It is non-trivial if in addition **(VD)** n(l_k) <= C G_O(l_k)^(1/2) for some O in V (vacuum dominance). OPEN.
Proof. log G_O is convex; log n is convex by the three-lines theorem for z -> e^{-zH} I e^{-zH}. Let phi = -log of either: concave, increasing. For K' > K, phi - K' log l takes values tending to -oo along l_j, so it has running minima l_k -> oo; there phi(l_k) - phi(c l_k) <= K' log(1/c) for all c in [l_0/l_k, 1]. CHECKED.
(A) The rescaled mass measures are bounded on compact sets and their tails are controlled by the bound at smaller r; take a weak limit. (B) For distinct points with minimal distance delta some direction e separates all of them by >= c_n delta; write the correlation as a product of slab operators in that direction. It is <= prod n(c l_k)/n(l_k).
Derivatives cost ||H e^{-sH}|| <= 1/(es), so the family is equicontinuous. Arzela-Ascoli; all listed properties are closed conditions. QED
If (PL) fails for every field, there is no scaling limit in this sense: a generalised free field with mass density e^{-1/M} is massless, and its two-point function falls faster than every power.

**Theorem 7 (the stress tensor in the limit). PROVED.** T^l(x) = l^4 T^c(l x) satisfies the Ward identities (3.9) [p.20] for the rescaled fields exactly, at every l. Suppose in (B) that S* is not constant. Then along l_k, for some c > 0, l_k^4 ||I_T(c l_k)|| does not tend to 0. If l_k^4 ||I_T(c l_k)|| is bounded for each c, T^(l_k) converges along a subsequence,
the limit T* is conserved, non-zero, and generates the translations of S*.
Proof. In (3.9) put chi(y/l) and y = l z: the factors give l^4 T(l z). Constants in T drop out, since the flux of a constant over a closed shell is 0. Bound the left side by slab operators as in (B): it is <= C l_k^4 ||I_T(c l_k)|| times bounded factors. If this tends to 0, every derivative of S* vanishes. QED
**Corollary. PROVED.** If l^4 ||I_T(l)|| -> 0 in a phase, then no normalised limit (B) in that phase is non-constant. By (92.1) and the Ward identity the phase itself is not covariant under any single dilation l != 1: covariance forces weight 4 for T, so s^8 G_Theta(s) would be constant along s = l^(-k), but it is
~ a/log^2(1/s) with a > 0 [Prop. 92.1, p.750]. So a massless phase is a genuine flow between two different regimes; the constructed theory is never its own infrared limit.

**What survives, what is bounded, what is missing.**
| Property | In the limit |
|---|---|
| reflection positivity in every hyperplane, O(4), translations, symmetry of the hierarchy | survives (Theorem 6) |
| conserved stress tensor | survives with canonical normalisation if l^4 norm(I_T(l)) is bounded. Only the two-point bound l^8 G_T <= C l^2 is proved |
| non-zero trace | need not survive. (92.1) is a statement at s -> 0 and says nothing at large s. Proved: l^8 G_Theta(l) = o(l^2). Theta* = 0 is what makes the limit scale invariant; this is not proved either way |
| positivity of the measure | through its consequence only: reflections act trivially on the ground algebra [Cor. 43.1], so pseudoscalar one-point functions vanish in every phase. A measure for S is not claimed in the text |
| charge parity | survives in the box form of section 3; no local charge density is constructed in the continuum |
| graded field content (3.8) | need not survive: labels may become null in the limit |
Monotone or bounded, proved: G_O and ||I_O|| (log-convex, decreasing); s^2 G_O for scalars; p in its own time side; P >= 1/46 or P -> 0. **None of these is a scale-free quantity that must decrease along the flow.** The natural one is the thermal pressure divided by T^4 (its monotonicity is the sign of the thermal trace): not proved, and it would bound P-type numbers from above.
Missing: (PL) and (VD) for at least one field; an upper bound for l^4 ||I_T(l)||; boundedness of P.

## 5. Candidate contradictions

Filters: U = 4D U(1) at weak coupling; F = free photons; A = SU(2) with adjoint matter (MODEL: Coulomb phase with photon, conformal window with a positive measure, or two gapped vacua, all asymptotically free); T = theta = pi.
| # | Argument | What is true | Test | Verdict and what would have to enter |
|---|---|---|---|---|
| 1 | "The trace is not zero, so there is a scale, so there is a gap" | S is not scale covariant (Corollary, 4) | A: trace non-zero, massless in the infrared | wrong. Needs the infrared content; the pure-gauge field content (no fields of weight 2, 3) or 11 C_A in (4.1) must enter |
| 2 | "Massless particles need T; a gauge-invariant local T forbids them" | helicity >= 2 is excluded (Weinberg-Witten, QUOTED, physics); massless scalars decouple from Theta (Theorem 5) | F, A: photons are allowed | excludes gravitons only |
| 3 | "A vacuum degeneracy needs a broken symmetry, and there is none" | every phase is invariant under O(4) with reflections (positivity, Cor. 43.1); no non-unit field of weight < 4 [p.605] | T is excluded, correctly (positivity fails there). A: two vacua from a chiral symmetry, which has weight-3 fields | removes the theta = pi pattern. Accidental coexistence remains: strong first-order points exist in lattice models without symmetry |
| 4 | "All phases have the same energy density" | lattice: for all but countably many couplings, all translation-invariant phases have the same mean plaquette (convexity). Continuum: phases are told apart at weight <= 5 only by <Theta>; if <Theta> agrees, they agree to O(r^g), g < 6, instead of g < 4 | consistent with U, F, A, T | sharpens (c), no contradiction. Missing for the continuum: convexity after N -> oo |
| 5 | "Strong coupling passes; no transition on the way" | (F_1) forces either a last passing coupling b_c < oo, where every size fails, or a lattice gap at all b whose length exceeds every multiple of 1/a_N (Theorem 8) | U: b_c < oo. 3D compact U(1): gap at every b (Goepfert-Mack, QUOTED), continuum limit massless (Gross, QUOTED) | wrong for both. The Wilson form at intermediate b and the non-abelian running must enter |
| 6 | "Odd charge is common" | section 3 | T: does not apply, it uses the positive measure at theta = 0. A, massless adjoint fermions: odd charge has weight 0 and D >= 1.15 (MODEL) | the best separation from A. It gives no decay by itself: it holds in boxes that fail as well |
| 7 | "Degrees of freedom decrease": a_IR < a_UV | a-theorem, QUOTED, physics proof; pure SU(2) has a_UV = 3 photons = 186 scalar units | F, A pass | one photon (62) is allowed. A count, not a gap |
| 8 | "Flux through the torus must be cheap or cost area" | Lemma 1 of CORE: a passing box makes all single-plane twist ratios 1 | U, F: flux energies ~ 1/L | an area law would remove the photon of a broken SU(2) (MODEL), but not a massless theory in the flux-neutral sector |

**Theorem 8 (lattice form of failure). PROVED.** b*(n) as in OBSERVABLE 4.1, n = 2^k n_0. If b_c = lim b*(2^k n_0) < oo, then D_(b_c)(n) >= 1/2431 at all these sizes, while every b < b_c passes at large size. If b_c = oo, the lattice theory has a gap at every b, and (F_1) says that the first passing size n(b) satisfies n(beta_N) a_N -> oo along the trajectory.
Proof. b* increases strictly along doublings, so every b < b_c passes. If D_(b_c)(n) < 1/2431 for one n, then by continuity also just above b_c, and doubling with compactness of [0,b_c] gives b*(n') > b_c for a larger n'. Second part: passing at n gives passing at every even n' >= 16n (OBSERVABLE 4.1), and (F_1) says that R_0/a_N, which is even, does not pass for any R_0, N large; so 16 n(beta_N) > R_0/a_N. QED

**Proof of row 4.** Lattice: any translation-invariant phase at b gives a supporting line of the convex function f(b) with slope its mean action (variational principle); f is differentiable outside a countable set. Continuum: M_A is O(4) invariant, so only invariants have one-point functions; at weight <= 5 these are 1 and Theta
(weight 4: one even scalar [p.666], the odd one is removed by Cor. 43.1; weight 5 has an odd number of indices). Insert this in (50.4) [p.409] with output horizon 5, as in the proof of Cor. 71.2 [p.605]. QED

**The property that must enter.** Every argument above uses only: reflection positivity, covariance, the Ward identities, asymptotic freedom, symmetries. Filter A has all of these, some versions with a positive measure. What SU(2) with uniform positive plaquette coupling has and A has not: (1) no local field of weight 2 or 3; (2) the coefficient 11 C_A;
(3) a fixed positive share of odd charge at sizes with D_0 < 0.575; (4) the pure Wilson weight at intermediate coupling (its variants with a sharp plaquette power have a transition, ../variance). (1) and (2) are ultraviolet facts; I know no proved way to carry them to large distance. (3) and (4) are statements about the box.

## 6. Smallest list of scenarios left

| Scenario | Looks like | One additional fact that would exclude it | Status of that fact |
|---|---|---|---|
| I. massless phase with a power law | photon, or an interacting scale-invariant theory; torus gap ~ 1/L, P bounded | **l^4 norm(I_T(l)) -> 0 in every phase** (faster than canonical decay of the stress tensor), together with (VD). It excludes every non-constant infrared limit (Theorem 7) | OPEN. False for photons, true with a gap. It asks for a better power, not for an exponential |
| II. massless phase without a power law, or with (VD) failing | mass density like e^{-1/M} | a lower bound G_O(l_j) >= l_j^-K for one field in every massless phase, and (VD). It turns II into I | OPEN |
| III. infinitely many phases: gaps -> 0 (b), or a common gap (c) | accidental continuum or sequence of vacua, with equal <Theta> generically | ker H has finite dimension. For (b): the gap function is also lower semicontinuous on X (then X compact gives a common gap) | OPEN |
| IV. finitely many gapped phases, hidden torus levels | flux-like or layered degeneracy, unbounded in number, or exponentially many levels (P >= c L) | for some q and delta: any q+1 torus levels below delta contain two that a local field of fixed size tells apart | OPEN. It holds in the examples with rotation covariance that I know |
(T_q) at one R_0, for the couplings of all periods 2^k R_0, excludes all four at once. On the lattice (F_1) means one of the two cases of Theorem 8: b_c < oo, or a gap that is too small in physical units. A length bound exp(sigma b), sigma < 4.03, at one large b (TWO_CUTOFFS) excludes (F_1) itself.
A smaller first target than the gap is the upper bound sup_k P(2^k R_0) < oo. It removes the exponential branch of IV and infrared-free behaviour, gives (2.1) the rate 1/L, and makes Theorem 4 apply.

## 7. Self-review
- First points for a referee: Theorem 5, local finiteness of the 00-component and the E(2) step; Theorem 3 (ii), closedness of {M_A} under products; Theorem 6 (B), direction-independence of n(l) (used: V is O(4) stable); Theorem 4, bound of p for shapes shorter than wide.
- Theorem 1 (b): that the infimum 0 can occur with a canonical stress tensor and no massless phase is not shown.
- Rejected on the way: "sup P bounded implies finitely many phases" (levels with E -> 0 but E R -> oo can carry phases); "Theta decaying exponentially implies a gap" (a light sector could decouple from Theta, by Theorem 5 even a massless particle does); "different <Theta> contradicts scaling" (needs the exact relation between b and the unit of length, not in the text).
- Theorems 5, 7 use [p.396, 389, 750]; Theorem 3 and 4.1 use [p.379-381]. If those pages fail, so do they.
Next: (1) referee for Theorems 2, 3, 5, 6; (2) an upper bound for P by comparing with weak coupling, one doubling at a time; (3) (VD) from the uniform slab bounds [p.378] at scale l instead of scale 1.

## 8. Files
check_infrared.py, check.log: (2.1) and p <= 27 P on 63 lattice-scalar cases (0 violations, largest ratio 0.19), sheet model, kernel k and s^6 G_Theta, running minima, constants. One program, floating point, 2 s. Run: python3 -I check_infrared.py. Nothing running, nothing committed.
Pages read: 14, 18-28, 260-266, 331-333, 349-354, 376-393, 396-399, 408-411 (part), 605-606, 666, 749-755.

## Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)
Referee 1: no error in Theorem 1 (i)-(v), Theorem 2 (first excitation on side 4L at most (4.5 + 27 P(L))/L), Theorem 3 (i), Theorem 4 (existence), Theorem 5, Theorem 6 (A)-(C), Theorem 7, Theorem 8, or in the verdicts on the eight candidate contradictions. Corrections:
1. FALSE and withdrawn: section 6, scenario IV. The named fact does not exclude it (example: a gapped theory times an invisible sheet model). It needs in addition sup P < infinity, a uniform margin, and Theorem 3 on the boxes used in (T_q); short proof in the report, itself unrefereed.
2. FALSE formula in Theorem 3 (ii): the factor e^(d eps_i) was missing; repaired in the report.
3. FALSE and withdrawn: "if (PL) fails there is no scaling limit" (example: a massless generalised free field).
4. Not proved: "never its own infrared limit" along subsequences; Theorem 1 (vi) for periods outside the sequence 2^k R_0; Theorem 4 "only if".
5. Overstated: row 5 and section 6 read Theorem 8 as a gap length; it concerns the first passing size. Section 5 property (3) does not separate SU(2) from adjoint scalars.
