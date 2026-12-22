# COVER: the conditional mass gap for every compact connected simple gauge group

22 Dec 2026. Paper proofs, NOT REFEREED. Prior art not searched, so no claim of novelty.
Labels: PROVED (here) / QUOTED (source named) / DEFINITION / MODEL (expected, not proved).
[p.N] = OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026, page N. [JW] = Jaffe and Witten, "Quantum Yang-Mills theory", section 4 (Clay text, read 22 Dec 2026).
B_PROOF = ../continuum-transfer/B_PROOF.md; its facts F1-F8 and section 10 are used as stated there. Everything about the continuum is relative to [p.N].

## 0. Result

| Item | Status |
|---|---|
| A theory satisfies the [JW] conditions for G if and only if it satisfies them for the universal cover G~ (G connected) | PROVED (Theorem 1), given the reading D(G) of [JW] in 1.2 |
| D(G) is what [JW] asks on R^4 | DEFINITION, our reading; the quoted words use G only through its local invariant polynomials |
| Conditional gap for G~ gives the conditional gap for G | PROVED (Theorem 2) |
| Every compact connected simple G has a compact simply connected cover admitted by the construction | PROVED from two QUOTED classical theorems (section 3) |
| A box test that tolerates q near-degenerate sectors and still forces a gap for local fields, for theories built directly from G | PROVED (Theorems 3 and 4) |
| That test holds for some G | OPEN; it contains the gap itself, like (*) |
| The direct Wilson theory of G and the theory built from G~ have the same local correlations | OPEN; not needed |

**Consequence.** (*) of ../REDUCTION.md is needed for simply connected groups only: one inequality per compact simple Lie algebra. Nothing extra is needed for SO(3), PSU(N), SO(n).

**Intuition.** Fields built from F see G only through the adjoint action, and the centre acts trivially there. R^4 has no holes, so bundles and gauge transformations of G lift.
On a torus they do not lift. The extra sectors are finitely many almost degenerate lowest levels of the transfer operator, and that is why D stays near 15 log q.
A real particle of mass below m would instead put a growing number of levels below m on the torus, one for each allowed momentum. So "a bounded number of low
levels" already excludes light particles. Lorentz invariance makes this exact.

## 1. What a quantum Yang-Mills theory with gauge group G on R^4 means

### 1.1 QUOTED wording
[JW, section 4]: "To establish existence of four-dimensional quantum gauge theory with gauge group G, one should define a quantum field theory (in the above
sense) with local quantum field operators in correspondence with the gauge-invariant local polynomials in the curvature F and its covariant derivatives, such as
Tr F_ij F_kl(x). Correlation functions of the quantum field operators should agree at short distances with the predictions of asymptotic freedom and perturbative
renormalization theory [...] the existence of a stress tensor and an operator product expansion, having prescribed local singularities predicted by asymptotic freedom."
"A quantum field theory has a mass gap Delta if H has no spectrum in the interval (0, Delta) for some Delta > 0. The supremum of such Delta is the mass m, and we
require m < infinity." "Prove that for any compact simple gauge group G, a non-trivial quantum Yang-Mills theory exists on R^4 and has a mass gap Delta > 0.
Existence includes establishing axiomatic properties at least as strong as those cited in [45, 35]." (Garding-Wightman; Osterwalder-Schrader.)

### 1.2 DEFINITION D(G)
G compact, connected, simple; g its Lie algebra; <,> an invariant inner product on g. A theory for G on R^4 is a set of correlations such that
(Y1) the Wightman and Osterwalder-Schrader axioms hold, with a unique vacuum, and the vacuum is cyclic for the local fields;
(Y2) the local fields are labelled, with weights and derivatives, by E(G) = union of E_d(G), the G-invariant polynomials in the jets of F and its covariant derivatives [p.15-16],
     with the ranks and symmetry of [p.19, (3.8)];
(Y3) stress tensor, operator product expansion and short-distance behaviour are those of the perturbation expansion of the action with data (g, <,>, E(G)), running coupling
     with coefficient C_A as in (4.1) [p.22];
(Y4) it is not trivial (no field class is lost, not free).
This is our reading. Two features of the words matter: G enters only through "gauge-invariant local polynomials" and the perturbative predictions, and the problem asks that a
theory exists, not that it is the limit of one particular lattice action. A reader who wants "theory for G" to mean "scaling limit of the lattice theory with
G-valued links" is asking for something else; for that reading use section 5, not section 2.

### 1.3 Theorem 1. PROVED
Let p: G~ -> G be the universal cover, Gamma = ker p, a finite central subgroup isomorphic to pi_1(G). Identify the Lie algebras by dp.
(a) E_d(G) = E_d(G~) for every d, with the same weights, derivatives, O(4) action, Bianchi and Maxwell relations, and the same free comparison space W^0 of [p.19].
(b) On R^4 the classical problems coincide: every G-bundle is trivial, connections are g-valued one-forms for both groups, and the gauge orbits are the same.
(c) The data of (Y3) are the same.
Hence a set of correlations satisfies D(G) if and only if it satisfies D(G~).

Proof. (a) For x = p(x~), p(x~ y x~^{-1}) = x p(y) x^{-1}; differentiate at y = 1: Ad_G(x) = Ad_{G~}(x~). As p is onto, Ad(G) and Ad(G~) are the same subgroup of
Aut(g) (the inner automorphisms). E_d is defined by invariance under this subgroup acting on g-valued jets; the relations and W^0 use only g, <,> and this action.
(b) R^4 is contractible, so bundles are trivial. A smooth u: R^4 -> G lifts to a smooth u~: R^4 -> G~ because R^4 is simply connected; u~ is unique up to Gamma, and
p is a local isomorphism, so u A u^{-1} - du u^{-1} = u~ A u~^{-1} - du~ u~^{-1}. Conversely p u~ is a G-gauge transformation. So the orbits, and the action, agree.
(c) The expansion about A = 0 uses the bracket, <,>, the coupling and E. If <,> is replaced by c<,>, then beta becomes beta/c and C_A becomes C_A/c,
(-tr_g(ad Y ad Z) is fixed), so (4.1) is unchanged: the choice of representation, which only sets <,>, does not matter. QED

### 1.4 G-specific data that do not enter on R^4
| Data | Where it lives | Why it is absent from D(G) |
|---|---|---|
| Wilson lines in representations nontrivial on Gamma; 't Hooft lines with charge in pi_1(G) | operators on curves | not polynomials in F at a point; not in E(G). PROVED only in this sense: D(G) does not mention them. They do distinguish G from G~ as theories with lines |
| Sum over bundles with class in H^2(M, Gamma) | compact M, for example T^4 or T^3 x R | H^2(R^4, Gamma) = 0 and all bundles are trivial (1.3(b)) |
| Instanton number on S^4 | pi_3 | pi_3(G) = pi_3(G~), so no difference |
| Theta angle and its period | M compact | the construction has theta = 0 |
The Hilbert space of (Y1) is generated from the vacuum by local fields, so flux sectors of a torus are not extra states on R^4.

Connectedness is used in (a). For a disconnected group with simple Lie algebra (allowed at [p.14]) E(G) can be smaller: charge conjugation of SU(3) changes the sign of
d_abc F^a F^b F^c. If "simple group" is meant to include these, use section 5, which needs no connectedness. The usual convention is that a simple Lie group is connected.

## 2. Theorem 2: the conditional gap for G. PROVED
**Theorem 2.** Let G be compact, connected, simple, G~ its universal cover with a faithful unitary representation. Suppose that for (G~, that representation) there is a
trajectory as in ../REDUCTION.md and one admitted R_0 with (*). Then there is a theory satisfying D(G), with Hamiltonian gap >= (log 2)/R_0 on the whole vacuum complement,
unique vacuum, exponential clustering in every direction, joint spectrum in {0} u {p^2 >= ((log 2)/R_0)^2}, and finite mass m.
Proof. Section 3 makes G~ admissible. Theorem 4.2 [p.22-23] gives (Y1)-(Y4) for G~ (vacuum uniqueness in a phase; by the reduction there is one phase). ../REDUCTION.md
Theorem 2 gives the spectral statements. Theorem 1 turns D(G~) into D(G); the Hilbert space, H and the fields are literally the same objects, so the spectrum is the same.
m < infinity: some field has a nonzero component orthogonal to the vacuum [p.383, B_PROOF Step 6], so H has spectrum in [(log 2)/R_0, infinity). QED

It relies on: (1) the construction for G~ (QUOTED, unchecked by us); (2) ../REDUCTION.md Theorems 1 and 2 (internal, one referee each); (3) (*) for G~ (OPEN); (4) Theorem 1;
(5) the reading D(G); (6) the classical facts of section 3. It does not say that the lattice theory with G-valued links converges to this theory.

## 3. Every compact connected simple G is covered. PROVED from QUOTED classical facts
Weyl: for a compact connected Lie group with semisimple Lie algebra, pi_1 is finite, so the universal cover is compact. It is connected, simply connected, with the same
simple nonabelian Lie algebra. Peter-Weyl: every compact Lie group has a faithful finite-dimensional unitary representation. [p.14] asks for exactly this: "a compact group with
nonabelian simple Lie algebra" and "a faithful unitary representation"; it need not be irreducible, since -tr(XY)/d_rep is invariant and positive in any case.
Explicit list (a nontrivial representation has a finite central kernel, so it is faithful iff it is faithful on the centre):

| G~ | centre | faithful representation | quotients it serves |
|---|---|---|---|
| SU(n), n >= 2 | Z_n | C^n | SU(n)/Z_k, PSU(n), SO(3) |
| Sp(n), n >= 2 | Z_2 | C^{2n} | PSp(n), SO(5) |
| Spin(2k+1), k >= 3 | Z_2 | spinor, 2^k | SO(2k+1) |
| Spin(2k), k >= 4 | Z_4 (k odd), Z_2 x Z_2 (k even) | S+ plus S-, dimension 2^k | SO(2k), PSO(2k), half-spin groups |
| G2, F4, E8 | 1 | 7, 26, 248 | none |
| E6, E7 | Z_3, Z_2 | 27, 56 | adjoint forms |

## 4. Why the original test fails for a direct theory of G
PROVED: the lattice theory of G at any size is the lattice theory of G~ with plaquette weight exp(-beta s(p(U_p))) (Haar measure of G~ maps to that of G). This weight is invariant
under U_e -> gamma_e U_e, gamma_e in Gamma, separately on every link, so it has |Gamma| equal maxima on each plaquette. It is not a weight of the construction for G~.
QUOTED (../continuum-transfer/referee1/REPORT.md section S, relative to the standard low-temperature expansion of Z_2 gauge theory): for SU(2) x Z_2, D >= 15 log 8 - o(1) at every R_0.
MODEL: for connected G the three-torus has |Gamma|^3 magnetic sectors H^2(T^3, Gamma) with nearly equal lowest energies, so D -> 15 log |Gamma|^3 when there is a gap.

## 5. A box test that tolerates finitely many sectors
G is any group admitted at [p.14], connected or not. Fix q >= 1, the number of tolerated levels.

### 5.1 The test
T_w is the transfer operator with transverse sides w = (w1,w2,w3), eigenvalues lambda_1 >= lambda_2 >= ... >= 0. Fix L. Sides are written in units of L: Z(a;w) has sides aL, w_iL, and
x(w) is the sequence lambda_i(T_{Lw})^L, so Z(a;w) = sum_i x_i(w)^a. Let e_k be the elementary symmetric functions (all sums converge). Put
  r_q(a;w) = e_{q+1}(x(w)^a) / Z(a;w)^{q+1},   R_q(a;w) = e_{q+1}(x(w)^a) / x_1(w)^{a(q+1)},
  e_{q+1}(x^a) = 1/(q+1)! sum over permutations pi of sgn(pi) prod over cycles c of pi of Z(|c| a; w).                                  (5.1)
So r_q is a finite combination of ratios of partition functions of periodic boxes, and the bulk free energy cancels in each term. For q = 1, r_1 = (1 - e^{-p})/2 with p of B_PROOF section 2.
K(q) = number of monomials prod_c y_{j_c}(c) with c running over the parts of a partition of q+1 and 1 <= j_c <= q: K(1) = 2, K(2) = 10, K(3) = 51, K(8) = 164560.
B = max(q + K - 1, 8q),  A = 3 * 9^B * (2q(q+1))^{q+1}.

**Test (T_q)** at size L: R_q(1;w) <= eta for all w in {1,...,B}^3, where A^6 eta < 1. [By (L3) it is enough that r_q(1;w) <= (2q)^{-q-1} eta.]

### 5.2 Four elementary facts. PROVED. Let x_1 >= x_2 >= ... >= 0 be summable, x_1 > 0, R = e_{q+1}(x)/x_1^{q+1}, r = e_{q+1}(x)/(sum x)^{q+1}
(L1) e_{q+1}(x^2) <= e_{q+1}(x)^2: the square of a sum of nonnegative terms is at least the sum of the squares. So R_q(2a;w) <= R_q(a;w)^2.
(L2) If x_1 = 1 then sum_{i>q} x_i^b <= R for every b >= q, and x_{q+1}^q <= R. Proof: let u = x_{q+1}, s = sum_{i>q} x_i. Keep the terms x_1...x_q x_i, i > q: R >= u^{q-1} s >= u^q.
     And sum_{i>q} x_i^b <= u^{b-1} s <= u^{q-1} s.
(L3) r <= R; and if r < 2^{-q}/(q+1)! then R <= (2q)^{q+1} r. Proof: t_i = x_i/sum x. Choosing the q+1 indices one after another, (q+1)! e_{q+1}(t) >= prod_{j=1}^{q}(1 - j t_1) if q t_1 <= 1.
     If t_1 <= 1/(2q) this is >= 2^{-q}. So t_1 > 1/(2q), and R = r/t_1^{q+1}.
(L4) If Phi(b) = sum_{k<=K} C_k z_k^b with z_k in [0,1] and |Phi| <= M at b_0,...,b_0+K-1, then |Phi(b_0+m)| <= 3^m M for all m >= 0. Proof: Newton interpolation of z^m at z_1..z_K:
     z^m = sum_{i<K} h_{m-i}(z_1..z_{i+1}) prod_{l<=i}(z - z_l) on the nodes; 0 <= h_{m-i} <= C(m,i), and the product has coefficients of absolute sum <= 2^i; sum C(m,i)2^i <= 3^m.
     No lower bound on differences z_k - z_l is needed. This is the point that makes near-degenerate sectors harmless.
Converse of (L2): R <= s (q+s)^q/q!. So if on the listed boxes all but q levels are negligible, the test holds. The test says exactly "at most q levels matter".

### 5.3 Step Lemma (enlarging one side). PROVED
Fix w' = (w2,w3). If R_q(1;(b,w')) <= rho <= 1 for b = 1..B, then r_q(1;(b,w')) <= A rho/(2q)^{q+1} for B < b <= 2B, and R_q(1;(b,w')) <= A rho if A rho <= 2^{-q}/(q+1)!.
Proof. Let x(b) be the spectrum for transverse (b,w') and y(c) = x((c,w')) the same family read with the first transverse direction as time (Z depends only on the set of sides):
  f(c,b) := Z(c;(b,w')) = sum_i x_i(b)^c = sum_j y_j(c)^b.
Let g(c,b) = sum_{j<=q} y_j(c)^b. For c <= q+1 <= B and b >= q, (L2) gives 0 <= f - g <= rho y_1(c)^b. Let E(b) = e_{q+1}(x(b)), a polynomial (5.1) in f(c,b), c <= q+1, and F(b) the
same polynomial in g(c,b). Put Y = max over partitions of q+1 of prod_c y_1(c).
(i) |E(b) - F(b)| <= (q+1)^{q+1} rho Y^b for b >= q, because prod(q+rho) - prod q <= l (q+1)^{l-1} rho for l <= q+1 cycles.
(ii) Y^b <= f(1,b)^{q+1}, because y_1(c)^b <= f(c,b) <= f(1,b)^c. And f(1,b) <= (q+1) y_1(1)^b for b >= q, so f(1,b)^{q+1} <= (q+1)^{q+1} Y^b.
(iii) For q <= b <= B: 0 <= E(b) <= rho f(1,b)^{q+1} <= (q+1)^{q+1} rho Y^b, so |F(b)| <= 2(q+1)^{q+1} rho Y^b.
(iv) F(b)/Y^b is a sum of K exponentials with bases in [0,1]. The last K values b <= B lie in [q,B] since B >= q+K-1. By (L4), |F(b)| <= 2 * 9^B (q+1)^{q+1} rho Y^b for b <= 2B.
With (i), (ii): E(b) <= 3 * 9^B (q+1)^{q+1} rho f(1,b)^{q+1}. Then (L3). QED

### 5.4 Theorem 3 (doubling with q sectors, one bare coupling). PROVED
If (T_q) holds at L then for all k >= 0 and all w in {1,...,B}^3
  R_q at time 2^k L and transverse sides 2^k L w is <= A^{-6} (A^6 eta)^{2^k},   and   lambda_{q+1}/lambda_1 <= (A^6 eta)^{1/(qL)} on every such torus.
Proof. Enlarge the three transverse sides one after another by the Step Lemma: R_q(1;w) <= A^3 eta for w in {1..2B}^3 (the conditions hold since A^3 eta <= A^{-3} <= 2^{-q}/(q+1)!; when the
j-th side is enlarged the inputs have at most j-1 large sides). By (L1), R_q(2;w) <= A^6 eta^2 there, in particular for w in 2{1..B}^3. This is (T_q) at 2L with eta' = A^6 eta^2.
Iterate. The second claim is x_{q+1}^q <= R_q from (L2). QED

### 5.5 Theorem 4 (gap for the local fields). PROVED, relative to F1-F7
**(a) Counting criterion.** Let R run through an unbounded set of admitted periods, M = R/a_N, and let m > 0, delta_R -> 0, N(R) be such that for N >= N(R), at the coupling beta_N(R), on the
cubic three-torus of side R:  lambda_{q+1}/lambda_1 <= e^{-m a_N}  and  sum_{i>q} (lambda_i/lambda_1)^{M/4} <= delta_R <= 1.
Then for every hierarchy S of Theorem 4.2 extracted along these periods: S is a finite convex combination of at most q^2 vacuum phases S_alpha, and every phase has a unique vacuum and
spec(H_alpha) in {0} u [m, infinity). Also spec(H) in {0} u [m, infinity) for S itself.
**(b) One-box form.** Let R_0 be admitted and let the periods lie in {2^k R_0} (allowed by F1). If for each such R there is N(R) such that (T_q) holds at L = R_0/a_N and coupling beta_N(R) for
all N >= N(R), then (a) applies with m = log(1/(A^6 eta))/(q R_0).

Proof of (b). R = 2^k R_0. Take L' = 2^{k-j} L with 4q <= 2^j <= 8q <= B; the cube of side M is 2^j L'(1,1,1). Theorem 3 gives the first condition. (L2) at L' gives
sum_{i>q}(lambda_i/lambda_1)^n <= A^{-6}(A^6 eta)^{2^{k-j}} for all n >= qL', and qL' <= M/4.

Proof of (a). *Step 1, torus.* Normalise lambda_1 = 1. Let A be a finite combination of words of normalised cylinders in the slab 0 < time < d, all time coordinates in a word distinct, and Theta A its
reflection. As in B_PROOF Step 2, with Z/lambda_1^M <= q+1, their slab operators are bounded by a constant C_A independent of N and R. Spatial translations U(x) commute with T; use a joint
eigenbasis |i> with T-eigenvalues e^{-a_N eps_i} and momenta p_i. For m_1 a_N = t fixed and m_2 = M - m_1 - 2d/a_N >= M/4,
 omega((Theta A) tau_{t,x} A) = sum_{i,j<=q} c_ij e^{(eps_i - eps_j)t} e^{i(p_j - p_i)x} + error,  |c_ij| <= C_A^2 e^{-eps_i(R-2d)},  |error| <= C_A^2 (e^{-mt} + delta_R).
(States i > q in the trace cost delta_R; intermediate states j > q cost e^{-mt}.)
*Step 2, limit.* N -> infinity first (full sequence, uniform on separated compacts [p.22]), then R; for each R pick N so large that the difference is <= 1/R on growing compacts. Pass to a subsequence on
which all eps_i, eps_i R, c_ij, p_j - p_i converge (infinity allowed). If eps_i R -> infinity the term vanishes at fixed t; otherwise eps_i -> 0. If eps_j -> infinity it vanishes for t > 0.
If |p_j - p_i| -> infinity it vanishes after integration against a Schwartz function h(x). So for all t > 0
 integral h(x) S((Theta A) tau_{t,x} A) dx = sum_{l<=q^2} c_l e^{-E_l t} h^(k_l) + O(e^{-mt}).                                                    (5.2)
*Step 3, spectrum is a finite set below m.* The left side is the integral of e^{-Et} h^(k) d mu_A(E,k), mu_A the joint spectral measure of energy and momentum in the vector psi_A. A finite complex measure on
[0,infinity) whose Laplace transform is O(e^{-mt}) is supported in [m,infinity) (in s = e^{-E} its moments are O(e^{-mn}), so its Cauchy transform is analytic outside |s| <= e^{-m}).
Hence mu_A restricted to {E < m} is a sum of at most q^2 atoms. The bound q^2 does not depend on A.
*Step 4, finitely many phases.* For A_1..A_n the Gram matrix of the projections of psi_{A_a} to ker H is a limit of a sum of at most q^2 matrices of the form u_a v_b. So dim ker H <= q^2. The ground algebra A_0 is
commutative and acts on K = ker H with a cyclic and separating vector [p.380], so it has at most q^2 characters, each of positive mass mu_alpha [p.381], and S = sum mu_alpha S_alpha. Uniqueness of the
transform gives mu_A = sum mu_alpha mu_A^alpha. So for every alpha and A, mu_A^alpha has at most q^2 atoms and nothing else in {E < m}.
*Step 5, Lorentz invariance.* The space H_alpha carries a unitary representation of the proper orthochronous Poincare group with these translations [p.21, p.389]. Let P(.) be the spectral projections of
translations. Suppose P({p}) != 0 for some p != 0 with energy < m. Then P({Lambda p}) != 0 for all Lambda, and near p the orbit contains q^2 + 1 distinct points with energy < m. The vectors not killed by any
of these q^2+1 projections form an open dense set, and the psi_A^alpha are dense, so some mu_A^alpha has q^2 + 1 atoms in {E < m}: contradiction. So the only atom below m is p = 0, and
H_alpha has no spectrum in (0,m). Then neither has H. ker H_alpha = C Omega_alpha for every character by Theorem 46.1 [p.389]. QED

**Corollary (PROVED).** Under (T_q) for a direct Wilson theory of G, connected or not, each phase S_alpha satisfies Theorem 4.2 (3)-(5) for G with a gap >= m: this is the [JW] conclusion for G without the cover.
It is conditional on (T_q), which is open.

### 5.6 What the test does and does not see
- For SU(2) x Z_2 (PROVED relative to the QUOTED Z_2 expansion): if the SU(2) factor passes the original test at some size R_1 along the couplings used, then (T_8) holds at 2^j R_1 for large j. Proof: T is a tensor
  product. B_PROOF A(ii),(iii), and then finitely many uses of the Step Lemma with q = 1 (range 4 to B(8)) make the SU(2) tail e_1 -> 0 on all listed shapes. In the Z_2 factor, Z = 8e^{fV}(1+o(1)) gives sum x_i^a -> 8
  for a = 1,2,3, so sum x_i(1-x_i)^2 -> 0: eight levels tend to 1 and the tail e_2 -> 0. The total tail is <= 8e_1 + e_2 + e_1 e_2; use the converse of (L2). The original test fails there and (T_8) does not.
- It tolerates any reason for q low levels, including several genuine vacua of local fields. So it does not prove that all phases are equal. The conclusion is a gap in each phase, which is what [JW] asks of a theory.
- For simply connected groups it is a WEAKER hypothesis than (T), after enlarging the box: (T) at R_0 gives (T_q) at 2^j R_0 for large j (argument of the previous bullet), and the converse fails (SU(2) x Z_2, admitted at [p.14]).
  "At most q low levels, some finite q" is enough for a gap in every phase, so step C may aim at that. At a fixed box size the two tests are not comparable, because eta depends on q.

### 5.7 What is still blocked for direct theories
1. (T_q) is not proved for any G. It contains the mass gap.
2. The form "one inequality in the continuum" for R_q needs the comparison lemma of ../two-periods for the group G and for boxes with unequal sides jR_0, j <= B. That lemma is written for cubes of G simply connected. Not done.
3. The constants are explicit but useless in practice: for q = 8, B = 164567 and A is about 10^157057 (for q = 2: B = 16, A about 10^19). The loss is in 9^B, from extrapolating a K-term recurrence.
4. That q = |Gamma|^3 is the right number for SO(3) and PSU(N) is MODEL. The proof does not use it; a wrong q only makes the test fail.
5. Equality of the direct theory of G with the theory from G~ is not proved.

## 6. Checks and self-review
check_cover.py, check.log (one program, floating point with 120 or 40 digits, a sanity check only): (L1)-(L4) and the converse on 3000 random spectra, 0 violations. Exact 2D Ising (Kaufman; agrees with brute force to 1e-119), q = 2,
shapes L{1,2,4,8}: ordered phase r_2 = 3.6e-2, 6.6e-4, 1.2e-7, 2.1e-15 at L = 4, 8, 16, 32 while D stays at 2.079 = 3 log 2. Two phases with different bulk energy: r_2 still falls to 1.2e-9 while the degeneracy is being lifted.
Control, critical point: r_2 stays at 0.146, as it must. 4D massive scalar gauged by a flat Z_2 connection: D = 31.35, 31.21 (original test fails), r_8 = 1.6e-10, 1.5e-11 at L = 2, 3.
Not tested numerically: the size of A, the 4D step with three enlarged sides, Theorem 4.
Weakest points for a referee: Step 1 (uniform C_A with q+1 in place of 2; joint eigenbasis when lambda_q = lambda_{q+1}), Step 4 (common subsequence for A_1..A_n), Step 5 (the representation is used in the phase, not in S).

Next, in order: (1) a referee for sections 1 and 5; (2) the step-C lanes should decide whether "finitely many low levels" is easier than one level for simply connected G; (3) reduce B(q), using that near-degenerate bases need fewer terms.

## 7. Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)

Referee 1: no error in Theorems 1-4, (L1)-(L4) or the Step Lemma. Repairs with proofs are in the report; they replace the text above where they differ.
1. **5.6, last bullet.** Proved: (T) at R_0 gives (T_q) at 2^j R_0 for large j, so step C may aim at (T_q). NOT proved for simply connected G: that the converse fails. (On the lattice, flat Z_2 theory is an unconditional
   counterexample to the converse.)
2. **5.6, first bullet.** The Step Lemma holds with any range B' >= max(q+K-1, q+1); this is what the bullet uses for q = 1.
3. **5.5, Step 1:** the error term carries an extra factor q. **Step 2:** take p_j - p_i in the Brillouin zone and words with pairwise distinct coordinates. **(b):** one eta < A^-6 must serve all the periods R.
4. **Theta = pi:** core/CORE.md section 3 excludes only q = 1. For q >= 2 no obstruction is proved (2D U(1) at theta = pi passes (T_2)); for 4D SU(2) this is open. CORE's Theorem A still excludes every fixed q.
5. 1.4, theta row: inaccurate as written and not used; ignore it.
