# From one box test on the lattice to a mass gap in the continuum

22 December 2026. Paper proof. One internal (AI) referee has read this version in full and found no error in sections 3 to 6, given C0 to C6 (final/referee1/REPORT.md). There has been no external review.
No claim of novelty is made. Section 7 says what an earlier preprint already contains and what is borrowed from it.

**The mass gap is not proved here.** The text proves an implication: a box test, which is an open hypothesis, implies the gap for the theory built in the source paper.

Sources.
- [p.N]: OpenAI, "Continuum Yang-Mills theory", 15 November 2026, page N ("the construction"). Its theorems are taken as given.
- BH: Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford, Singha Roy, "Proof of the Yang-Mills Mass Gap from a Finite-Volume Bound", preprints.org 202611.1282 v4, 8 December 2026, not peer reviewed; PDF pages.
- Lean: the released code of the construction. Oct = release of 28 October 2026, Nov = release of 4 November 2026 (folder lean/). File names are relative to the release.

## 1. Statements

### 1.1 Setting

G is a compact group with simple nonabelian Lie algebra, with a faithful unitary representation of dimension d_rep; s(U) = 1 - Re tr(U)/d_rep [p.14].
The lattice spacings are a_0 = 1, a_m = a_{m-1}/L_m with L_m odd, so 1/a_N is an integer. The admitted periods R form an unbounded list of integers. omega_{N,R} is the Wilson state on (a_N Z/RZ)^4 with bare coupling beta_N(R) [p.14, (3.1)].

For integers n_1,...,n_4 >= 2 and b >= 0, Z_b(n_1,n_2,n_3,n_4) is the Wilson partition function on the periodic box with these sides, relative to product Haar probability measure, with weight exp(-b sum_p s(U_p)). Put

    P_b(n) = 2 log Z_b(n,2n,2n,2n) - log Z_b(2n,2n,2n,2n),      D_b(n) = 16 log Z_b(n,n,n,n) - log Z_b(2n,2n,2n,2n).

By 3.2(d) below 0 <= P_b(n) <= D_b(n). So a bound on D is also a bound on P.

S denotes a continuum hierarchy of the construction: the iterated limit (3.6) of [p.18], first N -> infinity at fixed R, then R = R_j -> infinity. Every increasing sequence of admitted periods contains such a sequence R_j [p.22, Theorem 4.2(2)]. If the facts C3 to C6 need a further subsequence of the R_j, S does not change, because the limit along the R_j already exists.
H_0 is the reflection-positive Hilbert space of S, Omega its vacuum, H >= 0 its Hamiltonian, E_t = exp(-tH) [p.19, 352, 377]; it is rebuilt in 5.3. The phases S_alpha are those of [p.381, (44.1)].

### 1.2 Theorem 1 (one level)

Let R_0 be a positive integer and 𝓡 an unbounded set of admitted periods. Suppose that for every R in 𝓡 there is an infinite set 𝒩(R) of cutoffs with

    (T)    P_b(R_0/a_N) <= 1/46    at b = beta_N(R), for all N in 𝒩(R).

Put m_* = 0.0109/R_0. If the bound in (T) is 2^-13 instead of 1/46, in particular if D_b(R_0/a_N) <= 2^-13, put m_* = 5.2/R_0.
Let S be extracted along periods R_j -> infinity in 𝓡. Then:

1. **Gap and vacuum.** spec(H) is contained in {0} u [m_*, infinity) and ker H = C Omega, on the whole of H_0. Moreover [m_*, infinity) contains a point of spec(H), so the mass is finite. H_0 is the closed span of all positive-time words of the local gauge-invariant fields. Nothing is said about states that these fields do not generate from the vacuum.
2. **One phase.** The construction gives exactly one phase for S, and it is S itself.
3. **Clustering.** For any two clusters A, B of fields at distinct points there are C, b_0 with |S(A tau_b B) - S(A)S(B)| <= C exp(-m_* |b|) for all b in R^4 with |b| >= b_0.
4. **Spectrum.** The relativistic theory of S [p.23, Theorem 4.2(4)] has a unique vacuum, and its joint energy-momentum spectrum lies in {0} u {p : p^0 > 0, p^2 >= m_*^2}.

The box in (T) has the fixed physical size R_0, while the coupling is the one the construction uses at the later period R. No relation between couplings at different periods is used.

### 1.3 Theorem 2 (at most q levels)

Fix an integer q >= 1. For a box with time side aL and transverse sides Lw = (Lw_1, Lw_2, Lw_3) let lambda_1 >= lambda_2 >= ... >= 0 be the eigenvalues of the transfer operator T_{Lw} of 3.1, x_i(w) = lambda_i^L, and

    R_q(a;w) = e_{q+1}(x(w)^a) / x_1(w)^{a(q+1)},     e_{q+1} = elementary symmetric function of degree q+1.

Let K(q) be the number of monomials prod_c y_{j_c}(c), c running over the parts of a partition of q+1 and 1 <= j_c <= q (K = 2, 10, 51 for q = 1, 2, 3). Put B = q + K(q) - 1 and A = 3 * 9^B * (2q(q+1))^{q+1}.

Let R_0, 𝓡, 𝒩(R) be as above and suppose that for ONE number eta with A^6 eta < 1

    (T_q)    R_q(1;w) <= eta    for L = R_0/a_N, b = beta_N(R), all w in {1,...,B}^3, all R in 𝓡 and all N in 𝒩(R).

Put m_q = log(1/(A^6 eta))/(q R_0). Let S be extracted along periods in 𝓡. Then:

1. dim ker H <= q^2, and S is a convex combination of at most q^2 phases S_alpha, each with positive weight.
2. In every phase spec(H_alpha) lies in {0} u [m_q, infinity), the vacuum is unique, the joint spectrum lies in {0} u {p^0 > 0, p^2 >= m_q^2}, and clustering holds as in Theorem 1(3) with m_q.
3. spec(H) lies in {0} u [m_q, infinity).

R_q(1;w) is computable from partition functions of periodic boxes (end of section 3.4). The test says that at most q levels matter. It does not say that the phases are equal, and for q >= 2 it does not give a unique vacuum for S.
B(1), B(2), B(3) = 2, 11, 53 and log10 A = 3.6, 14.2, 56.6. These constants are not meant to be practical.

## 2. What is used about the construction

### 2.1 The list

PUB: part of the statement that the release compares. INT: a theorem inside the release, outside the compared statement. "Used in" refers to Theorem 1 / Theorem 2.

| | Fact | Page | Used in | Lean |
|---|---|---|---|---|
| C0 | The set-up of 1.1: Wilson measure (3.1), 1/a_N an integer, unbounded list of integer periods, and beta_N(R) > 0 for N large, uniformly in R | 14; 22, (4.1) with m = N | all | Oct PUB: `wilsonLaw`, `WilsonFamily` (PublicWilson.lean:29, 35), `running` (ChallengeSpec.lean:13) |
| C1 | **Convergence.** For every finite list of labels and every smooth test with compact support in configurations of distinct points, the limit (3.6) exists: the full sequence N -> infinity at each fixed R, then R_j -> infinity. It is given by a smooth kernel S on configurations of distinct points | 18-19; 22, Theorem 4.2(2) | all | Oct PUB: `WilsonFamily.Converges` (PublicWilson.lean:85), `JointExistence` (ChallengeSpec.lean:186), `Reconstructed.smooth` (ChallengeSpec.lean:129). Nov PUB: `FixedPointReturns.tested` (YangMills/FiniteVolume.lean:35), `ContinuumLimit.smeared` (YangMills/Existence.lean:23) |
| C2 | **Exact symmetries of the lattice fields.** O_N(v;x) is a bounded function of the links in a fixed finite stencil at x (continuous, hence bounded, since the group is compact), a literal translate of one cylinder. For a signed coordinate permutation sigma, U_sigma O_N(v;x) = O_N(rho(sigma)v; sigma x), and the complex conjugate of O_N(v;x) is O_N(v-bar;x). The unit label gives a constant | 16, 18; 247-248, Lemma 22.2; 260; 270 | all | Oct PUB: `continuous` (hence bounded), `invariant`, `localSupport` (ChallengeSpec.lean:15, 16, 19). Oct INT: `Family.translation`, `reality`, `rotated`, `constant`, `localO` (YM/Source/Construction.lean:71, 74, 88, 100, 109), `reflectedK` (YM/Extraction/Pairs.lean:17) |
| C3 | **Euclidean covariance.** S is invariant under all translations of R^4 [p.19, 270]. S and every S_alpha are covariant under a continuous action of SO(4) on positions and on the field classes W_{<=d}; S and S_alpha depend on a label only through its class | 22-23, Theorem 4.2(3); 376; 381 | clustering in all directions only | Nov PUB: `StressWardLaws.covariance` (YangMills/StressTensor.lean:71), for S and all phases. Oct INT: field `sym` of `Selection.Certificate` (YM/Phase/Mixture.lean:142) |
| C4 | **Phases.** A commutative C*-algebra A_0 of operators on K = ker H has Omega as a cyclic vector. Its characters alpha give the phases S_alpha(A) = alpha(M_A), where S(A) = (Omega, M_A Omega). S is the average of the S_alpha for a probability measure mu that charges every nonempty open set. Each S_alpha has a smooth kernel, its own space H_alpha and a contraction semigroup exp(-tH_alpha) | 379-382 | 1(2), 1(4); 2(1)-(3) | Oct INT: `ground` (YM/OS/Core.lean:14), `algebra`, `Out`, `barycenter` (YM/Phase/Mixture.lean:54, 78, 113), `full` (YM/Ground/Compress.lean:145). Oct PUB: `mixture`, `fullSupport` (ChallengeSpec.lean:133, 125) |
| C5 | **Relativistic boundary of a phase.** Its Hilbert space carries a unitary representation of the proper orthochronous Poincare group with joint translation spectrum in the closed forward cone, and is unitarily H_alpha with the same vacuum and translations. For every alpha, ker H_alpha = C Omega_alpha | 388-390, Theorem 46.1 | 1(4); 2(2), 2(3) | Oct INT: `WightmanAxioms`, `Reconstruction.characters` (YM/Nonperturbative/HeadlineSpec.lean:52, 79), `Completed.into_onto`, `euclid`, `mink` (YM/EveryPhase/Extension.lean:53-55), `links` (YM/EveryPhase/Pack.lean:128). Oct PUB for one selected phase: `Reconstructed.axioms` (ChallengeSpec.lean:118) |
| C6 | **The theory is not trivial.** A label whose field vanishes in a phase is zero, and the field spaces have the ranks (3.8) of the free comparison | 19, (3.8); 23; 389 | "the mass is finite" only | Oct INT: `retains` (field of `Selection.Certificate`, YM/Phase/Mixture.lean:143). Oct PUB: `TraceTest.centered`, `shortDistance` (ChallengeSpec.lean:169, 173) give the same conclusion, see 5.6 |

**The gap, the unique vacuum and decay in the time direction use only C0, C1 and C2.**

### 2.2 What is not used

- No bound on unbounded fields: neither the one-cell bound (Lemma 23.2 [p.262]) nor the slab operator bound ((23.16) [p.266], Lemma 42.1 [p.378]). The construction's own proof of C1 does use its cell bounds. So that dependence sits inside a quoted theorem; it has not disappeared.
- No comparison of two periods or two cutoffs, no statement on the effective densities, no convergence of box numbers, no special form of the list of periods.
- The exponential decay (5.2) needs no Hilbert space of the construction. H_0 and H are rebuilt in 5.3 from C1 and C2.

### 2.3 Lean status

Every fact C0 to C5 was found in the released Lean code by reading, and so was the first half of C6. We did not look for the ranks (3.8); the public trace test gives the conclusion of 5.6 without them. We did not compile the releases. A statement marked INT is not visible in the compared public theorem.
The lattice statement 3.1 (transfer operator on boxes with unequal sides) was found in Lean for cubes only (`step_positive`, `partition_seen`, YM/Slice/Positive.lean:81 and YM/Slice/Calendar.lean:34). It concerns a finite integral, not the construction, and is proved below.

## 3. The lattice part: one box controls all larger boxes

One bare coupling b >= 0 is fixed in this section.

### 3.1 Transfer operator on any box

**Lemma 3.1.** Let w = (n_1,n_2,n_3) be transverse sides. There is a positive Hilbert-Schmidt operator T_w on L^2 of the links of one slice such that Z_b(w,n) = Tr T_w^n for all n >= 2. Z_b depends only on the set of the four sides (with multiplicity).

Proof. A slice has configurations Q = (Q_e). Let W(Q) = exp(-b sum s(Q_p)) over the plaquettes in the slice, and k(Q,Q') = prod_e exp(-b(1 - Re tr(Q_e Q'_e^†)/d_rep)).
Re tr(XY^†) is a real inner product of the matrix entries. So it is a positive definite kernel, and so is its exponential (nonnegative power series, products of positive definite kernels). Hence k defines a positive operator.
A plaquette in the time direction at the link e = (x,y), with time links V_x, V_y, contributes Re tr(Q_e (V·Q')_e^†), where V·Q' is the gauge transform of Q' by V. So integrating the time links between two slices gives the kernel of k Pi, where Pi is the average over gauge transformations, a projection.
k(V·Q, V·Q') = k(Q,Q') and W is gauge invariant, so Pi commutes with k and with multiplication by W. Give each slice weight half to each neighbouring step. Then one step is T_w = W^{1/2} Pi k Pi W^{1/2} >= 0, with a bounded continuous kernel, and the cyclic product of n steps is Z_b.
Finally the Haar measure and s(U_p) are invariant under permutations of the axes. QED [The same argument: p.260-261, 265-266, for cubes; BH Lemma 11 and Proposition 29, pp. 33 and 77.]

**Slab operators.** Let F be a bounded measurable function of the links in the slab between slices 0 and w. Integrate F against the weight of the slab over all links except those of the two end slices, with half weight for the end slices. This gives an operator X_F, equal to T^w for F = 1.
F^θ denotes the complex conjugate of F composed with the time reflection. It lives in the slab [-w,0] and its operator is X_F^*. For slab functions F, H on [0,w], M time steps in all, and shift s >= 0 with M >= 2w + s,

    Z ω(F) = Tr(X_F T^{M-w}),      Z ω(F^θ τ_s H) = Tr(X_F^* T^s X_H T^{M-2w-s}).                       (3.1)

### 3.2 Elementary facts

For transverse sides w let λ_1 >= λ_2 >= ... be the eigenvalues of T_w, e(w) = log λ_1, t(n;w) = sum_{i>=2} (λ_i/λ_1)^n, h(n;w) = log(1 + t(n;w)), p(n;w) = 2 log Z(w,n) - log Z(w,2n) = 2h(n;w) - h(2n;w).

(a) t and h decrease in n, and t(2n;w) <= t(n;w)^2.
(b) With x_i = λ_i^n: exp(-p) = sum x_i^2/(sum x_i)^2, so 0 <= h <= p and exp(-p) <= 1/(1+t).
(c) n e(w) + h(n;w) = log Z(w,n) is symmetric under the exchange of n with any transverse side.
(d) D_b(n) = 8p(n;n,n,n) + 4p(n;2n,n,n) + 2p(n;2n,2n,n) + p(n;2n,2n,2n), because Z depends only on the set of sides. All terms are >= 0 and the last one is P_b(n).

**Lemma 3.2 (one longer side).** Fix two transverse sides w'. For integers L >= 2 and v >= 2L: h(L;v,w') <= p(L;v,w') <= (v/L) h(L;2L,w').

Proof. Drop w'. By (c), log Z(L,v) = L e(v) + h(L;v) = v e(L) + h(v;L), and the same with 2L in place of L. So with κ = 2e(L) - e(2L)
 p(L;v) = 2 log Z(L,v) - log Z(2L,v) = vκ + 2h(v;L) - h(v;2L).
At v = 2L this reads 2h(L;2L) - h(2L;2L) = 2Lκ + 2h(2L;L) - h(2L;2L), so Lκ = h(L;2L) - h(2L;L). Insert this:
 p(L;v) = (v/L) h(L;2L) - (v/L) h(2L;L) + 2h(v;L) - h(v;2L) <= (v/L) h(L;2L), since v/L >= 2 and h(v;L) <= h(2L;L). QED [BH Lemmas 31, 32, pp. 78-79, in substance.]

### 3.3 Proposition 1 (q = 1)

**Proposition 1.** Let P_b(n) <= 1/46, or more generally σ := t(n;2n,2n,2n) <= 1/90. Then for all k >= 0

    t(2^k n; (2^{k+1}n)^3) <= (90σ)^{2^k}/90.                                                            (3.2)

If M >= 2n is an integer and L = 2^k n is such that 2L <= M < 4L, and if (90σ)^{2^k} <= 0.9, then on the cubic torus of side M

    t(L;(M,M,M)) <= (90σ)^{2^k},       λ_2/λ_1 <= (90σ)^{1/n}.                                            (3.3)

P_b(n) <= 1/46 gives 90σ <= 0.98910 and log(1/(90σ)) >= 0.0109. P_b(n) <= 2^-13 gives 90σ <= 0.0055 and log(1/(90σ)) >= 5.2.

Proof. *One side from 2L to 4L.* Let u = t(L;2L,w') <= 0.06 and t = t(L;4L,w'). By Lemma 3.2 with v = 4L, p := p(L;4L,w') <= 4 log(1+u). By (b), 1/(1+t) >= exp(-p) >= 1.06^-4 > 1/2, so t < 1.
By (a) and (b), (1+t)^2/(1+t^2) <= exp(p) <= (1+u)^4, that is 2t/(1+t^2) <= (1+u)^4 - 1. The left side increases on [0,1]. Put τ = 2u + 4u^2 <= 1. The inequality 2τ >= (1+τ^2)((1+u)^4 - 1) reduces, after division by u^2, to
 2 - 4u - u^2 >= (2+4u)^2 (4u + 6u^2 + 4u^3 + u^4).
The left side decreases and the right side increases in u; at u = 0.06 the values are 1.756 and 1.318. So t <= τ = 2u(1+2u).
*Three sides.* From t(L;(2L)^3) = σ' <= 1/90 the three steps give at most 0.02272, 0.04750, 0.10402 (the inputs stay below 0.06), and in all t(L;(4L)^3) <= 9.3615 σ'. By (a), t(2L;(4L)^3) <= 87.7 σ'^2 <= 90 σ'^2. This is the same shape at 2L, and 90σ'^2 <= 1/90. Iterate: (3.2).
*Other cubes.* Apply Lemma 3.2 three times with v = M < 4L: h(L;(M,M,M)) <= 64 h(L;(2L)^3) <= (64/90) x with x = (90σ)^{2^k} <= 0.9. The convex function exp(64x/90) - 1 - x is 0 at x = 0 and negative at x = 0.9, so t(L;(M,M,M)) <= x. And (λ_2/λ_1)^L <= t(L;(M,M,M)), with L = 2^k n.
*From P to σ.* By (b), exp(-P) <= 1/(1+σ) gives σ < 1, and 2σ/(1+σ^2) <= exp(P) - 1. For P = 1/46 this gives σ <= 0.0109900, for P = 2^-13 it gives σ <= 6.104e-5. QED

### 3.4 Proposition 2 (q levels)

For a sequence x_1 >= x_2 >= ... >= 0 with finite sum and x_1 > 0. Exponents are real.
(L1) e_{q+1}(x^2) <= e_{q+1}(x)^2.
(L2) If x_1 = 1 and ρ = e_{q+1}(x), then x_{q+1}^q <= ρ and sum_{i>q} x_i^c <= ρ for every real c >= q. Proof: let u = x_{q+1}, s = sum_{i>q} x_i. Then ρ >= x_1...x_q s >= u^{q-1}s >= u^q, and sum_{i>q} x_i^c <= u^{c-1}s <= u^{q-1}s.
(L3) Let r = e_{q+1}(x)/(sum x)^{q+1}. If r < 2^{-q}/(q+1)!, then e_{q+1}(x)/x_1^{q+1} <= (2q)^{q+1} r. Proof: let t_i = x_i/sum x. If t_1 <= 1/(2q), choosing q+1 distinct indices one after another gives (q+1)! r >= prod_{j<=q}(1 - j t_1) >= 2^{-q}. So t_1 > 1/(2q).
(L4) *Extrapolation.* Let 0 < s_1 < ... < s_K < m be real, z_k in [0,1], Φ(s) = sum_{k<=K} C_k z_k^s with complex C_k. Then |Φ(m)| <= (max_j |Φ(s_j)|) sum_j |l_j(m)|, l_j(m) = prod_{i≠j} (m-s_i)/(s_j-s_i).

Proof of (L4). Drop zero z_k, merge equal ones, and add terms with coefficient 0 until the z_k are K distinct numbers exp(-μ_k), 0 <= μ_1 < ... < μ_K. We use Descartes' rule: a real combination of exponentials exp(-sμ) with distinct s has at most as many real zeros, with multiplicity, as its coefficients (ordered by s) have sign changes.
So there are unique λ_j with z_k^m = sum_j λ_j z_k^{s_j} for all k, and Φ(m) = sum_j λ_j Φ(s_j). It is enough to show |λ_j| <= |l_j(m)|.
Let ψ(μ) = exp(-mμ) - sum_j λ_j exp(-s_jμ). It has K+1 terms and K zeros μ_k. So the zeros are simple, there are no others, the λ_j alternate in sign with λ_K > 0, and ψ > 0 for μ < μ_1; thus ψ'(μ_k) has sign (-1)^k.
Differentiate with respect to the parameter μ_k: χ = -sum_j (∂λ_j/∂μ_k) exp(-s_jμ) vanishes at μ_i, i ≠ k, and χ(μ_k) = -ψ'(μ_k), of sign (-1)^{k+1}. It has K terms and K-1 zeros, so its coefficients alternate and it has no other zeros. There are k-1 zeros to the left of μ_k, so χ > 0 near -infinity, hence ∂λ_K/∂μ_k < 0. By alternation ∂λ_j/∂μ_k has the sign opposite to λ_j for every j.
So every |λ_j| grows when all μ_k are multiplied by ε < 1. As ε -> 0 the span of the functions s -> exp(-sεμ_k) tends to the polynomials in s of degree < K (divided differences), so λ_j tends to the Lagrange coefficient l_j(m). QED

**Step Lemma.** Fix w' = (w_2,w_3) and L. Suppose R_q(1;(c,w')) <= ρ <= 1 for c = 1,...,B. If Aρ <= 2^{-q}/(q+1)!, then R_q(1;(v,w')) <= Aρ for every real v in (B,2B] with vL an integer.

Proof. x(v) is the sequence x((v,w')) and y(c) = x((c,w')). By Lemma 3.1, f(c,v) := sum_i x_i(v)^c = Z(cL;vL,w'L) = sum_j y_j(c)^v for integers c <= q+1 <= B.
e_{q+1}(x(v)) =: E(v) is a polynomial in the power sums f(c,v): a signed combination, with absolute coefficients adding up to 1, of the products prod_{c in ν} f(c,v) over partitions ν of q+1. Let F(v) be the same polynomial in g(c,v) = sum_{j<=q} y_j(c)^v, and Y = max_ν prod_{c in ν} y_1(c).
(i) By (L2) for y(c), 0 <= f - g <= ρ y_1(c)^v if v >= q. So |E(v) - F(v)| <= (q+1)^{q+1} ρ Y^v.
(ii) y_1(c)^v <= f(c,v) <= f(1,v)^c, so Y^v <= f(1,v)^{q+1}. For v >= q, f(1,v) <= (q+1) y_1(1)^v, so f(1,v)^{q+1} <= (q+1)^{q+1} Y^v.
(iii) For integers q <= v <= B: 0 <= E(v) <= ρ f(1,v)^{q+1} <= (q+1)^{q+1} ρ Y^v, so |F(v)| <= 2(q+1)^{q+1} ρ Y^v.
(iv) F(v)/Y^v is a sum of at most K = K(q) exponentials z^v with z in [0,1]. Use (L4) with the nodes B-K+1,...,B, which start at q. For m <= 2B,
 sum_j |l_j(m)| <= 2^{K-1} prod_{i<K}(m-s_i)/(K-1)! <= 2^{K-1} C(B+K-1,K-1) <= 2^{B+2K-2} <= 9^B, because K <= B+1.
So |F(v)| <= 2 * 9^B (q+1)^{q+1} ρ Y^v for v in (B,2B]. With (i) and (ii), E(v) <= 3 * 9^B (q+1)^{q+1} ρ f(1,v)^{q+1}, that is r <= Aρ/(2q)^{q+1}. Now (L3). QED

**Proposition 2.** Suppose R_q(1;w) <= η for all w in {1,...,B}^3 at L = n, with A^6 η < 1. If M > Bn is an integer, choose k with v = M/(2^k n) in (B,2B]. Then on the cubic torus of side M

    λ_{q+1}/λ_1 <= (A^6η)^{1/(qn)},        sum_{i>q} (λ_i/λ_1)^M <= (A^6η)^{2^k}.                          (3.4)

Proof. Let η_k = A^{-6}(A^6η)^{2^k}. Claim: R_q(1;w) <= η_k at L = 2^k n for w in {1,...,B}^3. Given this for k, enlarge the three sides one after another by the Step Lemma (when the j-th side is enlarged, the earlier ones already have their new values; the last use has Aρ = A^3η_k < A^{-3} <= 2^{-q}/(q+1)!).
So R_q(1;w) <= A^3η_k for all w whose entries are integers in [1,B] or numbers v in (B,2B] with vL an integer. By (L1), R_q(2;w) <= A^6η_k^2 = η_{k+1} for these w; for w = 2w', w' in {1,...,B}^3, this is the claim for k+1.
For w = (v,v,v), (L2) gives (λ_{q+1}/λ_1)^{Lq} <= A^3η_k <= (A^6η)^{2^k}, and the second bound since M = vL with v > B >= q. QED

R_q(1;w) is a rational function of the numbers Z(c;w), c <= q+1, up to the factor (x_1/sum x)^{q+1}: by (L3) it is enough to bound e_{q+1}(x)/(sum x)^{q+1} = sum over permutations π of q+1 letters of sgn(π)/(q+1)! prod_{cycles c} Z(|c|;w)/Z(1;w)^{|c|} by (2q)^{-q-1}η. The bulk free energy cancels in it.

### 3.5 Result: the spectral input

Let the hypothesis of Theorem 1 or Theorem 2 hold; put q = 1, m = m_* or m = m_q. Let N be large enough that beta_N(R) > 0 (C0) and R_0/a_N >= 2. Apply Proposition 1 or 2 with n = R_0/a_N and M = R/a_N. For R in 𝓡 large and N in 𝒩(R) large, on the cubic torus of side R at coupling beta_N(R):

    (I_q)   λ_{q+1}/λ_1 <= exp(-m a_N),     sum_{i>q} (λ_i/λ_1)^{R/a_N} <= κ_R,     κ_R -> 0 as R -> infinity in 𝓡, and κ_R does not depend on N.

Indeed k depends only on R/R_0 and tends to infinity with it; for q = 1 use t(M;w) <= t(L;w). Only (I_q) is used from here on.

## 4. Two lemmas borrowed from BH

They are Lemma 14 (p. 40) and Lemma 12 (p. 36) of BH. The idea of using them to pass renormalised fields to the continuum, so that all constants are again correlations at separated points, is theirs. The proofs are written in our words.

Setting: one torus with M time steps, normalised operator T^ = T/λ_1 with eigenvectors φ_i and eigenvalues r_1 = 1 > r_2 >= ... >= 0, Ω = φ_1, Z' = Tr T^^M = 1 + κ. For a slab function G on [0,w] let X_G now be normalised by λ_1^{-w}. Torus state: ω. Vacuum value: ω^0(G) = <Ω, X_G Ω>; it does not change if the slab is enlarged or G is shifted, because T^Ω = Ω.
By (3.1), ω^0(F^θ τ_s H) = <X_F Ω, T^^s X_H Ω>.

**Lemma A (BH Lemma 14).** If w >= 1 and M >= 2w+1 (BH: M >= 2w+2), then |ω(G) - ω^0(G)|^2 <= κ (ω(G^θ G) - |ω(G)|^2).

Proof. X_G is Hilbert-Schmidt, because its kernel is bounded, so the sums below converge. Let p_i = r_i^M/Z', a probability vector with p_1 = 1/(1+κ), and a_i = r_i^{-w}<φ_i, X_G φ_i> where r_i > 0. By (3.1), ω(G) = sum p_i a_i, the mean of a, and
 ω(G^θG) = (1/Z') sum_i r_i^{M-2w} ||X_G φ_i||^2 >= sum_i p_i |a_i|^2. So the variance of a under p is at most ω(G^θG) - |ω(G)|^2.
Let ā be the mean and split off i = 1: the variance is at least p_1|a_1 - ā|^2 + (1-p_1)|ā' - ā|^2, where ā' is the mean over i >= 2 and (1-p_1)(ā' - ā) = -p_1(a_1 - ā). This equals |a_1 - ā|^2 p_1/(1-p_1), and p_1/(1-p_1) = 1/κ. Finally a_1 = ω^0(G). QED

**Lemma B (BH Lemma 12).** Let r_2 <= ρ. For slab functions F, H on [0,w] and integers s >= s_1 >= 0,
 |ω^0(F^θ τ_s H) - conj(ω^0(F)) ω^0(H)| <= ρ^{s-s_1} [V_F(s_1) V_H(s_1)]^{1/2},    V_F(s) = ω^0(F^θ τ_s F) - |ω^0(F)|^2 >= 0.

Proof. Let u_F be the component of X_F Ω orthogonal to Ω. The left side is |<u_F, T^^s u_H>|. On the complement of Ω write T^^s = T^^{s_1/2} T^^{s-s_1} T^^{s_1/2}, where the middle factor has norm at most ρ^{s-s_1}, and use Cauchy-Schwarz; ||T^^{s_1/2}u_F||^2 = V_F(s_1). QED

## 5. Proof of Theorem 1

### 5.1 Lattice functions

A *positive cluster* is a list of labels v_1,...,v_n with a smooth φ of compact support in configurations of n distinct points whose times are all > 0. A *positive combination* F is a finite linear combination of positive clusters and a constant. Choose an integer d with all times of F in (0,d). Its lattice function at (N,R) is the same combination of
 a_N^{4n} sum_x φ(x) prod_i O_N(v_i;x_i),
a **finite** sum of bounded functions on a compact space. *The size of the bound is never used.* The stencils are fixed, so for large N it is a function of the slab between times 0 and d.
F^θ, the conjugate of the reflected function, is by C2 the lattice function of the clusters with labels J_E v = ρ(θ)v-bar and test φ-bar(θx) [p.18]. Its times lie in (-d,0). Let 𝔻 be the set of all numbers j a_m with integers j, m >= 0. It is dense in [0,infinity), and for t in 𝔻 and N >= m the shift τ_t is a lattice translation.
So for positive combinations F, H and t in 𝔻 the product F^θ τ_t H is again a combination of lattice functions of clusters at distinct points, and by C1

    ω_{N,R}(F^θ τ_t H) -> S(F^θ τ_t H)      (N -> infinity, then R = R_j -> infinity).                      (5.1)

Shifted by d it is a positive combination, so it may be reflected and multiplied once more. The function t -> S(F^θ τ_t H) is continuous on [0,infinity), because S has a smooth kernel and the supports stay compact in configurations of distinct points.

### 5.2 Exponential decay in time

**Proposition 3.** For positive combinations F, H and all t >= 0
 |S(F^θ τ_t H) - conj(S(F)) S(H)| <= exp(-m_* t) [S(F^θF) - |S(F)|^2]^{1/2} [S(H^θH) - |S(H)|^2]^{1/2}.            (5.2)

Proof. Let t be in 𝔻. *Vacuum values.* Let G be any positive combination. Lemma A and (I_1) give |ω(G) - ω^0(G)|^2 <= κ_R ω(G^θG) at (N,R), N in 𝒩(R), for R >= 2d_G + 1. By (5.1) the right side tends to κ_R times a number that stays bounded as R = R_j -> infinity. Since κ_R -> 0,
 lim_j limsup_{N in 𝒩(R_j)} |ω^0(G) - S(G)| = 0.                                                              (5.3)
*Decay.* Lemma B with ρ = exp(-m_* a_N), s = t/a_N and s_1 = 0 is the inequality (5.2) for ω^0 in place of S. Its five entries are ω^0 of F, H and of the shifts by d of F^θτ_tH, F^θF, H^θH, all positive combinations. By (5.3) the inequality passes to the limit. Continuity in t gives all t >= 0. QED

### 5.3 The Hilbert space

On positive combinations put (F,H) = S(F^θ H). By (3.1), ω(F^θτ_tF) = ||T^^{s/2} X_F T^^{(M-2w-s)/2}||_2^2/Z' >= 0 (Hilbert-Schmidt norm), and ω(F^θH) is hermitian in (F,H). Translation invariance of ω gives ω(F^θ τ_tH) = ω((τ_tF)^θ H). In the limit, for t in 𝔻 and then for all t >= 0:
 (F,F) >= 0, (F,τ_tF) >= 0, (F,τ_tH) = (τ_tF,H). By (5.2) with H = F, (F,τ_tF) <= (F,F).
So ||τ_tF||^2 = (F,τ_{2t}F) <= ||F||^2. Let H_0 be the completion modulo null vectors, ψ_F the class of F, Ω the class of 1. Then τ_t defines symmetric contractions E_t with E_sE_t = E_{s+t}, E_tΩ = Ω, strongly continuous because the correlations are continuous. Hence E_t = exp(-tH) with H >= 0 self-adjoint.
This is the space of [p.352, 377], built from positive-time words. S(F) = (Ω,ψ_F).

### 5.4 Gap, unique vacuum, one phase

*Gap.* Let u = ψ_F - S(F)Ω. By (5.2), (u,E_tu) <= exp(-m_*t)||u||^2 for all t >= 0. If ε > 0 and Q is the spectral projection of H for [0,m_*-ε], then exp(-(m_*-ε)t)||Qu||^2 <= (u,E_tu) <= exp(-m_*t)||u||^2, so Qu = 0.
The vectors u are dense in the orthogonal complement of Ω. So spec(H) lies in {0} u [m_*,infinity) and ker H = CΩ.
*One phase.* By C4 the algebra A_0 acts on K = ker H = CΩ. So A_0 = C, it has one character α, and S_α(A) = α(M_A) = (Ω,M_AΩ) = S(A).

### 5.5 Clustering in every direction, and the joint spectrum

*Vectors of point clusters.* For distinct points with positive times, let φ tend to the delta function at the configuration. The Gram numbers S(F^θH) converge since S is continuous at distinct points, so the vectors ψ_F converge in H_0.
*Clustering.* Let A, B be clusters at distinct points in the ball of radius r about 0, |b| >= 2r+2. Choose g in SO(4) with g e_4 = b/|b|. By C3, S(A τ_bB) = S(g^{-1}A τ_{|b|e_4} g^{-1}B). Put F_g = (τ_{-r-1}g^{-1}A)^θ and H_g = τ_{r+1}g^{-1}B; their times lie in [1,2r+1]. Then
 S(A τ_bB) = (ψ_{F_g}, E_t ψ_{H_g}),   t = |b| - 2r - 2,   conj(S(F_g)) = S(A),  S(H_g) = S(B).
By 5.4 the difference from S(A)S(B) is at most exp(-m_*t)||ψ_{F_g}|| ||ψ_{H_g}||. The squared norms S(F_g^θF_g), S(H_g^θH_g) are continuous in g on the compact group SO(4), hence bounded. So C does not depend on the direction of b.
*Joint spectrum.* By C5 the relativistic Hilbert space of the only phase is H_0 with the same translations and vacuum. The joint spectrum Σ is closed, lies in the closed forward cone and is invariant under proper orthochronous Lorentz maps. Let p ≠ 0 be in Σ and p^2 = μ^2, μ >= 0. The orbit of p contains points with p^0 = μ if μ > 0, and with p^0 > 0 arbitrarily small if μ = 0. All energies in Σ other than 0 are >= m_*, and p^0 = 0 only at p = 0. So μ >= m_*. The point 0 has the eigenspace CΩ. This proves (3) and (4).

### 5.6 The mass is finite

If H_0 = CΩ, all fields of the theory act as numbers on the vacuum domain. So for every label v some v - c·1 has a vanishing field, and by C6 it is zero: the field spaces would have dimension 1. The ranks (3.8) say otherwise, because the Wick square of the free curvature has weight 4, vanishing expectation and a nonzero free two-point function with itself, so it is a nonzero class different from the unit in the free space of [p.19]. Hence H has spectrum in [m_*,infinity). QED
In Lean the same follows from public statements: the centred trace field has zero vacuum expectation (`TraceTest.centered`) and a two-point function that is not zero at short distance (`TraceTest.shortDistance`).

## 6. Proof of Theorem 2

Write m = m_q. The device of Lemma A, that errors are bounded by separated correlations and a small trace, is used again, now for the states i > q.

### 6.1 The torus correlation

Normalise as in section 4, now with eigenvalues 1 = r_1 >= r_2 >= ... (repetitions allowed). Put ε_i = -log(r_i)/a_N, X_ji = <φ_j, Xφ_i>, w = d/a_N. For integers σ >= 1, s = σ/a_N, by (3.1),

    ω(F^θτ_σH) = sum_{i,j} T_ij,     T_ij = (1/Z') r_i^{M-2w-s} r_j^s conj((X_F)_ji) (X_H)_ji.                  (6.1)

Let I_R = {i <= q : ε_i <= R^{-1/2}}. It contains 1.

(a) *States i not in I_R.* Take H = F and let Q be F^θτ_σF shifted by d. Its slab [0,W], W = 2w+s, has the operator Y = X_F^*T^^sX_F, and the terms with i not in I_R add up to (1/Z') sum r_i^{M-W}Y_ii = sum p_i r_i^{-W}Y_ii with p_i = r_i^M/Z'. By Cauchy-Schwarz, for R >= 4d + 2σ + 1,
 sum_{i not in I_R} sum_j T_ij <= (sum_{i not in I_R} p_i)^{1/2} (sum_i p_i r_i^{-2W}|Y_ii|^2)^{1/2} <= (κ_R + q exp(-√R))^{1/2} ω(Q^θQ)^{1/2}.
Here p_i <= r_i^M = exp(-ε_iR), and (I_q) bounds the states i > q.
(b) *States i in I_R and j > q.* Here r_i^{-s} <= exp(σ/√R) and r_j^s <= exp(-mσ). So their sum is at most exp(σ/√R - mσ)(1/Z') sum r_i^{M-2w}|(X_F)_ji|^2 <= exp(σ/√R - mσ) ω(F^θF).
(c) In the same way the sum over i in I_R and all j is at most exp(σ/√R) ω(F^θF). This and (a) hold for every shift σ in 𝔻.
For F ≠ H the bounds hold with geometric means of the bounds for F and for H (Cauchy-Schwarz). So

    ω(F^θτ_σH) = sum_{i in I_R, j<=q} c_ij(F,H) exp((ε_i-ε_j)σ) + error,   c_ij(F,H) = (1/Z') r_i^{M-2w} conj((X_F)_ji)(X_H)_ji.      (6.2)

c_ij does not depend on σ, is a sesquilinear form of rank at most one, and |c_ij(F,H)|^2 <= ω(F^θF) ω(H^θH).

### 6.2 The limit

By (a), (c) and (5.1), S(F^θτ_tF) <= S(F^θF) for t in 𝔻, hence for all t >= 0. So 5.3 applies word for word and gives H_0, E_t, H.
Let 𝔉 be a countable set of positive combinations, containing the constant 1, built from bases of the label spaces, rational coefficients and a countable set of tests that is uniformly dense on each compact set of configurations. The Gram numbers of S and of every S_α are continuous in the test, so the vectors of 𝔉 are dense in H_0 and in every H_α. Choose R_k in the sequence R_j, increasing to infinity, and N_k in 𝒩(R_k), so large that (I_q) holds at (N_k,R_k), such that all correlations of F^θτ_σH and of Q^θQ, for F, H in 𝔉 and integers σ >= 0, converge along (N_k,R_k) to their values under S. This is a diagonal choice for countably many limits (5.1).
Pass to a subsequence along which I_R is a constant set I, ε_j -> e_j in [0,infinity] for j <= q, and c_ij(F,H) converges for F, H in 𝔉. For i in I, ε_i -> 0. So for F, H in 𝔉 and σ >= 1

    S(F^θτ_σH) = sum_{j<=q, e_j<infinity} C_j(F,H) exp(-e_jσ) + δ_σ,    |δ_σ| <= exp(-mσ) ||ψ_F|| ||ψ_H||,        (6.3)

where C_j = sum_{i in I} lim c_ij is a form of rank at most q. **The numbers e_j do not depend on F and H.** Let 𝓔 = {e_j : e_j < m}, a set of at most q numbers.

### 6.3 Below m the Hamiltonian has at most q energies

Let F be in 𝔉 and ν_F the spectral measure of E_1 in ψ_F, a measure on [0,1] with S(F^θτ_σF) = ∫ s^σ dν_F(s). Put g(s) = prod_{e in 𝓔}(s - exp(-e))^2 >= 0. Expand g in powers of s and use (6.3): the terms with e_j < m cancel, those with e_j >= m and δ are O(exp(-2mσ)). So
 ∫ g(s) s^{2σ} dν_F(s) = O(exp(-2mσ)).
On the set {s >= exp(-m+ε), |s - exp(-e)| >= ε for e in 𝓔} g has a positive minimum, so its ν_F-measure is O(exp(-2εσ)), hence 0. Thus ν_F has no mass on (exp(-m),1] outside {exp(-e) : e in 𝓔}. By density of 𝔉, **spec(H) ∩ [0,m) is contained in 𝓔**.
*Ground space.* Let σ -> infinity in (6.3): (ψ_F, P_0ψ_H) = sum_{j : e_j = 0} C_j(F,H), P_0 the projection on ker H. This form has rank at most q^2, so dim ker H <= q^2.

### 6.4 The phases

By C4, A_0 is a commutative C*-algebra acting on the space K = ker H of dimension at most q^2. So it has at most q^2 characters. The space of characters is finite, so each has weight μ_α > 0, and S = sum μ_αS_α. This is (1).
For each α let ν_F^α be the spectral measure of exp(-H_α) in the vector of F. Both sides of S(F^θτ_σF) = sum μ_αS_α(F^θτ_σF) are moments of measures on [0,1], so ν_F = sum μ_αν_F^α. Hence ν_F^α <= ν_F/μ_α, and spec(H_α) ∩ [0,m) is contained in 𝓔, a finite set.
*Lorentz invariance.* Let Σ_α be the joint spectrum of the phase (C5) and suppose p ≠ 0 is in Σ_α with p^0 < m. The orbit of p under proper orthochronous Lorentz maps lies in Σ_α, and its energies fill an interval that contains p^0. So H_α would have infinitely many spectral points below m, a contradiction. Hence every p ≠ 0 in Σ_α has p^0 >= m, and as in 5.5 p^2 >= m^2.
So spec(H_α) lies in {0} u [m,infinity), and ker H_α = CΩ_α by C5. Clustering follows as in 5.5, with C3 for S_α. This is (2).
Then ν_F gives no mass to (exp(-m),1), because no ν_F^α does. This is (3). QED

## 7. Comparison with the earlier preprint (BH)

**What BH proves.** Theorem 14 (p. 84): if a family of lattice theories has a continuum limit with phases, hypothesis (W), and one cube of fixed physical size satisfies psi <= 1/4097 at the couplings of all large periods and cutoffs, then all phases coincide and the continuum Hamiltonian has a gap and a simple vacuum. psi at size T is our P(T).
Theorem 15 (p. 87) with Proposition 30 (p. 89): the same gap and unique vacuum if only the iterated limits of the smeared correlations exist, along subsequences; and the gap of a Wightman theory with these Euclidean correlations. It holds for every compact simple group and does not depend on a particular construction. Remark 2 (p. 88) names the construction used here as a possible source of the limits, not checked there.

**Consequence.** The mechanism of Theorem 1(1) is BH's: one box controls all larger boxes, the torus state is replaced by the vacuum state, and all constants are separated correlations. BH is earlier and more general in its assumption on the limit. The proof in sections 4 and 5 follows their method.

| Item | BH | Here |
|---|---|---|
| Exchange of directions, one long side | Lemmas 31, 32, Theorem 11 (pp. 78-81); Lemma 34 (p. 79) has the better factor 3 instead of 4 for h itself when a side is doubled from 2T to 4T | Lemma 3.2, in substance Lemmas 31, 32, stated for p |
| Test on the box (2L)^3 x L | psi <= 1/4097 (Theorem 12). Iterating the doubling accepts every pressure X below 1/4160 (Theorem 13), and the finer steps of Corollary 36 (p. 254) accept X <= 2.0336e-3; by Lemma 35 these are psi up to about 1/2080 and 1/247 (our conversion), with a smaller gap | P <= 1/46 |
| Tests on wider boxes | (24T)^3 x T with psi <= log(3/2) (Theorem 63, p. 287); every fixed psi < log 2 on wide enough boxes (Theorem 67, p. 293). Stronger than ours on such boxes | none |
| Hypothesis on the limit | (W), or only the existence of the limits | C1 of the construction, a theorem of the source paper, with C2 checked in it |
| q near-degenerate levels | not found by our search as a test. BH treat near-degenerate flux sectors by projecting on zero electric flux (Propositions 90 to 92, pp. 218-221), a different device | Theorem 2 |
| Clustering in all directions, joint spectrum | phases coincide, spectrum of H, unique vacuum | derived from C3 and C5 |

"Not found" means that a search of the text and a reading of the relevant sections did not find it. It is not a claim that it is new.
Lemma 3.1 is a standard fact (Osterwalder-Seiler, Luescher; cited at [p.260, 265]).

**Difference from our earlier version** (note B_PROOF.md). That proof bounded the slab operators of unbounded fields by the one-cell and Schatten bounds of the construction. Sections 4 to 6 replace this. The period list {2^k R_0} needed in the earlier q-level version (note COVER.md, 5.5) is no longer needed, because (L4) allows real side ratios.

## 8. What remains an assumption

1. **The tests (T) and (T_q) are hypotheses.** They are not proved for any trajectory of the construction, for any group. Nothing here bears on whether they hold.
2. **The construction.** C0 to C6 are taken as given. We did not check their proofs and did not compile the Lean releases; the Lean column was made by reading statements. Oct and Nov are two releases; C3 for S itself is quoted from Nov, and for the phases from Oct.
3. **The coupling.** The test is needed at beta_N(R) for unboundedly many R. Reducing this to one inequality at the period R_0 needs a comparison of two periods, which is not part of this text.
4. **Uniqueness of the theory is not claimed.** Different sequences of periods may give different limits; each has the gap.
5. **Groups that are not simply connected.** The theorems hold for them as implications, but (T) is expected to fail for some of them although there is a gap: finitely many almost degenerate flux sectors on the torus spoil a one-level test (for SU(2) x Z_2 this follows from the standard low-temperature expansion of Z_2 gauge theory, not written out here). So (T) is sufficient, not necessary.
6. **Classical facts used without proof:** the spectral theorem for symmetric contraction semigroups, Descartes' rule for sums of exponentials, uniqueness of the Hausdorff moment problem, characters of finite-dimensional commutative C*-algebras.
7. **Refereeing.** Read by one internal (AI) referee in earlier notes: Proposition 1 up to (3.2), the bound |λ_j| <= |l_j(m)| in (L4), (L1) to (L3), the Step Lemma for integer ratios, sections 5.4 (one phase) and 5.5 (joint spectrum), and the earlier forms of 6.3 and 6.4.
   Written by a referee as a replacement for our earlier proof, with Lemmas A and B, and read by a second one for this version: 5.1, 5.2 and the clustering part of 5.5.
   New in this version, read once by the referee of this version: Lemma 3.2 in the form given, (3.3), the constant 5.2, the Step Lemma for real ratios and Proposition 2 in this form, section 5.3, and sections 6.1 to 6.4 in the form without spatial momenta.

**Numerical check.** check_transfer.py (output check_transfer.log): constants of Proposition 1 in rational arithmetic; Lemma 3.2 on a 4D massive lattice scalar, 288 cases, largest ratio 0.9989; Lemmas A and B and bound 6.1(a) on 3000 random positive operators; (L4) with real m; K(q). No violation. With half the constant Lemma 3.2 is violated, as it should be. This is a sanity check, not part of the proof.
