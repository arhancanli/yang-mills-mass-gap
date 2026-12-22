# STEP B: from one finite-box test to a mass gap in the continuum theory

Date: 22 Dec 2026. Status: PAPER PROOF, NOT REFEREED. No claim of novelty is made (prior art not searched).
Source, quoted by page as [p.N]: OpenAI, "Continuum Yang-Mills theory", 15 Nov 2026, 1,147 pages (cym.txt).
Template: OpenAI 2D O(4) paper, finite-volume.tex and physical.tex.

## 0. Result in one page

Notation. a_0 = 1, a_m = a_{m-1}/L_m, L_m odd >= 3, s_m = log(1/a_m). omega_{N,R} is the Wilson state (3.1) on
(a_N Z/RZ)^4 with bare coupling beta_N(R) [p.14]. Z_beta(n1,..,n4) is the Wilson partition function relative to
probability Haar measure. D_beta(n) = 16 log Z_beta(n,n,n,n) - log Z_beta(2n,2n,2n,2n). eta_* = 2^-13, C_0 = 2431.

| Item | Status |
|---|---|
| Prop. A (doubling, all box shapes between L and 4L) | proved here, section 2 (elementary) |
| Theorem B1 (test at the couplings the construction uses => gap, unique vacuum, one phase) | proved here, section 3, from quoted facts only; no missing lemma |
| B1 with the test made only at the coupling of the period R_0 | needs Missing Lemma 1 |
| B2: D_N converges, from the text alone | NOT a consequence of the text. The scalar does not cancel for free |
| Theorem B2 (D_N -> D_infinity, and one inequality suffices) | proved here, section 5, from Missing Lemma 1 |
| B3: every infinite-volume limit is a pure gapped phase | proved here, from B1 |
| B3: the limit is the same along all periods | proved here from Missing Lemmas 1 and 2; not otherwise |

The one inequality: **D_infinity(R_0; b_infinity) < 2^-13 for one admitted period R_0** (section 5.4).

## 1. Facts taken from the text

F1. Periods. "Take the physical period R to be an integer divisible by four"; every such R above one common threshold
R_adm is admitted [p.196]. Definition 4.1 asks only for an unbounded list of integers divisible by four [p.22], and the
infinite-volume extraction can be made inside any strictly increasing sequence of prescribed periods [p.22, item 2].
So if R_0 >= R_adm is divisible by 4, then {2^k R_0} and all multiples of 4 above R_adm are legitimate lists.
R_0/a_N = R_0 L_1...L_N is an integer divisible by 4.

F2. The bare coupling depends on the period. "The bare parameter beta_N may depend on N and R" [p.14; also p.22].
Lemma 16.2: "for every admitted R and finite cutoff depth N, one may choose a bare Wilson coupling whose admitted
trajectory reaches beta_0 = beta-bar. The choice may depend on N, R" [p.196]. Uniqueness and real-analytic dependence on
the target b = beta_0 in a disk |b - beta-bar| < r_b independent of N and R: Prop. 34.1 [p.340]. The only comparison
between periods in the text is |beta_m - beta-bar - b s_m| = o(s_m), uniformly in N >= m and R [p.197]. That does NOT
bound beta_N(R) - beta_N(R') by a constant.

F3. Transfer operator. In each axis direction T >= 0 is Hilbert-Schmidt on the gauge-invariant slice space and
Z = Tr T^{R/a_N} [p.265-266]. The derivation (and reflection positivity in site and link planes, [p.260-261]) never uses
equal sides, so it holds on every box with sides n_i >= 4 (even sides where reflections are used).

F4. Slab operators. F a gauge-invariant cylinder strictly inside a slab of width 2s centred at a site slice, p_s = R/(2s)
an even integer. The operator B(F,s) satisfies ||B(F,s)||_{p_s} <= Z^{1/p_s} z*_s(F) (Schatten norm) [p.266, (23.16)].

F5. One-cell bound. For the normalised cylinders O_N of weight <= D and s = a_m, m past their reference levels:
z_{s,N,R}(O_N) <= C_{eps,D} s^{-D-eps} "for sufficiently fine N at each fixed side ... and uniformly in admitted R"
[p.262, Lemma 23.2]. Hence z*_s(O_N) <= c(O,s) for N >= N_0(O,s), all admitted R.

F6. Fixed period: point correlations converge along the full sequence N -> infinity at generic points, for lattice points
tending to them [p.270, Lemma 23.4]; and then along the extracted periods.

F7. The limiting hierarchy S: smooth kernels on separated configurations [p.19, 22]; reflection-positive space H_0, vacuum
Omega, contractions E_t = e^{-tH}, H >= 0 [p.352, 377]; (psi_A, E_t psi_B) = S((Theta A) tau_t B). Slab operators I_A(d)
are bounded [p.378, Lemma 42.1]. K = ker H, the ground algebra A_0 acts on K, is commutative and Omega is cyclic and
separating for it on K [p.379-380]. S = integral of S_alpha d mu(alpha) over the characters of A_0 [p.381]; the
boundary Wightman space of a phase is unitarily H_alpha, intertwining translations [p.389, Theorem 46.1].

F8. The scalar is excluded. "The per-site scalar v' retains the actual normalization; the theorem makes no thermodynamic or
large-volume assertion about it" [p.47]. "A field-independent constant not fixed by normalization is excluded from the
represented data in this statement" [p.212, Theorem 19.1]; "the field-independent scalar is excluded" [p.340, Prop. 34.1].

## 2. Proposition A: doubling and all intermediate shapes, at ONE bare coupling

Fix beta. For a direction of length n and transverse sides w = (w1,w2,w3) let lambda_1 > lambda_2 >= ... >= 0 be the
eigenvalues of T_w and
 S(n;w) = sum_{i>=2} (lambda_i/lambda_1)^n,  p(n;w) = 2 log Z(n,w) - log Z(2n,w),  rho(w) = lambda_2/lambda_1.
Facts: (a) with t_i = lambda_i^n/Z, e^{-p} = sum t_i^2 <= t_1 = 1/(1+S), so p >= 0 and S(n;w) <= e^{p(n;w)} - 1.
(b) p(n;w) = 2 log(1+S(n;w)) - log(1+S(2n;w)) <= 2 S(n;w). (c) S(jn;w) <= S(n;w)^j, S decreases in n, rho^n <= S(n;w).
(d) e^P - 1 <= 1.137 P for P <= 1/4. (e) Z depends only on the set of sides.
(f) Exchange identity: p(n;2v,w') = 2p(n;v,w') - 2p(v;n,w') + p(v;2n,w') (expand both sides).
(g) Telescoping: D(n) = 8p(n;n,n,n) + 4p(n;2n,n,n) + 2p(n;2n,2n,n) + p(n;2n,2n,2n), all terms >= 0.

**Proposition A.** (i) If p(r;2r,2r,2r) = e <= 1/108 then D(2r) <= C_0 e^2 <= C_0 D(r)^2, C_0 = 2431.
(ii) If D(n) <= eta <= 2^-13 then D(2^k n) <= C_0^{-1}(C_0 eta)^{2^k} for all k >= 0 (C_0 eta <= 0.297).
(iii) If D(L) <= 1/6912 then for ALL integer w in [L,4L]^3: p(L;w) <= 1728 D(L) and S(L;w) <= 2000 D(L).

Proof. (i) If w' is fixed and Q = p(r;2r,w') <= 1/4, then (f) with n = r, v = 2r, p >= 0, (b), (c), (a) give
 p(r;4r,w') <= 2Q + p(2r;2r,w') <= 2Q + 2S(r;2r,w')^2 <= 2Q + 2.6 Q^2 <= 3Q.   (2.1)
Enlarging one side after another: p(r;w) <= 3^j e when j sides are 4r and the others 2r. Then
p(2r;w) <= 2S(r;w)^2 <= 2.6 p(r;w)^2 <= 2.6 * 9^j e^2, and by (g) at 2r: D(2r) <= 2.6 e^2 (8 + 4*9 + 2*81 + 729).
(ii) Iterate; e <= D(r) by (g).
(iii) By (g) all p(L;w), w in {L,2L}^3, are <= P_0 := D(L). As in (2.1), all w in {L,2L,4L}^3 give p <= 27 P_0. Now free
one side v at a time in [L,4L], the others w' fixed. Let e(n) be the log of the top eigenvalue of the operator in the
v-direction with transverse (n,w'), and kappa = 2e(L) - e(2L). Using v as time,
 p(L;v,w') = v kappa + 2 log(1+S(v;L,w')) - log(1+S(v;2L,w')).
At v = 4L this gives 4L kappa <= p(L;4L,w') + S(4L;2L,w'). If P bounds p(L;v',w') for v' in {L,2L,4L} and P <= 1/4, then
S(4L;2L,w') <= S(L;2L,w')^4 <= (1.137P)^4 and S(v;L,w') <= S(L;L,w') <= 1.137P, so (whatever the sign of kappa)
 p(L;v,w') <= P + (1.137P)^4 + 2.274P <= 4P.
Three sides cost 4^3; 27*64 = 1728, and the largest P used is 27*16 D(L) <= 1/16. Finally 1.137*1728 < 2000. QED

Only (i)-(ii) is Step A; it is included so that this file does not depend on the wording of Step A elsewhere.

Single-torus form of the test (exact, not used below). On the torus (2n) x w let j(U,V) be the joint density of the slices
at times 0 and n relative to Haar^2. Then j(U,V) = K_n(U,V)^2/Z(2n,w), so e^{p(n;w)/2} = integral of j(U,U)^{1/2} dU. With
w = (2n)^3 the test of (i) is a statement about ONE normalised cubic torus of side 2n. It lives on bare slices.

## 3. Theorem B1

**Theorem B1.** Let R_0 be divisible by 4. Let 𝓡 be an unbounded set of admitted periods such that

 (T)  for every R in 𝓡 there is N(R) with D_{beta_N(R)}(R_0/a_N) <= eta <= 2^-13 for all N >= N(R).

Let S be any continuum hierarchy of Theorem 4.2 extracted along periods R_j -> infinity in 𝓡 (it exists by F1). Put
m_* = log(1/(C_0 eta))/R_0, which is >= (log 2)/R_0. Then:
(1) spec(H) is contained in {0} u [m_*, infinity) and ker H = C Omega, on the whole space H_0 of the UNSELECTED S.
(2) For any two separated clusters A, B there are C, b_0 with |S(A tau_b B) - S(A)S(B)| <= C e^{-m_* |b|} for all b in R^4,
    |b| >= b_0 (every Euclidean direction, same constants).
(3) The ground algebra is C, mu is a point mass, and S = S_alpha for its only character.
(4) The Wightman theory of Theorem 4.2(4) has a unique vacuum and its joint spectrum lies in {0} u {p^2 >= m_*^2, p^0 > 0}.

Note the form of (T): for each large period R the coupling is the one the construction uses AT R, and the test box is R_0.
No common coupling for different k is needed, because for each R the doubling from R_0 up to R is run at the single
coupling beta_N(R). This is how point (i) of the brief is handled without any new lemma.

Proof. *Step 1, spectral input.* Fix R in 𝓡, R >= 2R_0, N >= N(R), beta = beta_N(R), n_0 = R_0/a_N, M = R/a_N. Choose j with
L = 2^j n_0 and M in [2L,4L]. By Prop. A(ii) D(L) <= C_0^{-1}(C_0 eta)^{2^j} =: d_j, and by A(iii) with w = (M,M,M)
 S(L;w) <= 2000 d_j,  rho := rho(w) <= S(L;w)^{1/L} <= (C_0 eta)^{1/n_0} = e^{-m_* a_N},                  (3.1)
because 2000 < C_0. Also S' := S(M/2;w) <= S(L;w) <= 2000 d_j, which tends to 0 as R -> infinity, uniformly in N >= N(R).

*Step 2, operator bounds for unbounded fields, uniform in N and R.* This replaces sup norms. Let A be a word of normalised
cylinders at lattice points in a time interval of width d with pairwise distinct times. Fix s = a_m so small that 2s is
below every time gap and boundary distance, and m is past the reference levels. Let T^ = T/lambda_1 and
𝔸 = T^{g_0} B^_1 T^{g_1} B^_2 ... B^_l T^{g_l}, where B^_i = B(O_i,s)/lambda_1^{2s/a_N} and the g_i >= 0 fill the slab.
F4, F5 and operator norm <= Schatten norm give, with Z/lambda_1^M = 1 + S(M;w) <= 2 and p_s = R/(2a_m) (an even integer),
 ||𝔸|| <= prod_i (1+S(M;w))^{1/p_s} z*_s(O_i) <= 2 prod_i c(O_i,s) =: C_A   for N >= N_0(A), R >= R(A).      (3.2)
C_A does not depend on N or R. The factors T^{s/a_N} inside each slab are the positive-time regularisation: no bound on the
norm of the unregularised lattice vector, or on a renormalisation constant, is used.

*Step 3, covariance on the torus.* Let A, B be such words in slabs of width d separated by time m_1 a_N, with M even and
m_2 = M - m_1 - 2d/a_N >= M/2. Write T^m = P + r_m, P the vacuum projection, ||r_m|| <= rho^m, ||r_m||_1 = S(m;w). Then
omega(AB) = Tr(𝔸 T^{m_1} 𝔹 T^{m_2})/(1+S(M;w)). Expanding T^{m_2}, then T^{m_1}, and doing the same for omega(A), omega(B),
 |omega_{N,R}(AB) - omega_{N,R}(A) omega_{N,R}(B)| <= C_A C_B (rho^{m_1} + 8 S')   when S' <= 1/2.          (3.3)
[First error C_A C_B(rho^{m_1} + S(m_2) + S(M)); each one-point function differs from its vacuum value by <= 2C S'.]

*Step 4, limits.* Take A' = Theta A (labels transformed, times in (-d,0)) and tau_t B, with all coordinates of the joint
configuration pairwise distinct. Let N -> infinity at fixed R (F6), then R = R_j -> infinity. By (3.1), (3.3)
 |S((Theta A) tau_t B) - S(Theta A) S(B)| <= C_A C_B e^{-m_* t}, t >= 0.                                   (3.4)
C_B is locally uniform in the positions, so continuity of S on separated configurations removes the genericity of
the relative position and allows B = A. Finite linear combinations are immediate.

*Step 5, spectrum.* Let u = psi_A - S(A) Omega, A a finite combination of generic positive-time words. By (3.4)
(u, E_t u) <= C_u e^{-m_* t} for all t >= 0. If the spectral projection F = 1_{[0, m_* - eps]}(H) had F u != 0, then
(u, E_t u) >= e^{-(m_* - eps)t} ||Fu||^2, a contradiction for large t. So 1_{[0,m_*)}(H) u = 0. The psi_A are dense in
H_0 (ties are removed by continuity), so the u are dense in the complement of Omega. This proves (1).

*Step 6.* K = C Omega by (1), so A_0, acting on K, is C; it has one character, mu is a point mass and S(A) = (Omega,
M_A Omega) = alpha(M_A) = S_alpha(A) [F7, p.381]. This is (3). For (2) take the time axis along b (S is O(4)-covariant,
[p.376]) and write S(A tau_b B) = (Omega, I_A(d) E_t I_B(d) Omega) with bounded slab operators and t = |b| - 2d >= 0; the
slab norms are uniform over rotated clusters [p.380], so C does not depend on the direction of b.
For (4): H on the Wightman space of the phase is unitarily the H above [p.389], so energies lie in {0} u [m_*,inf) with a
one-dimensional zero space. The joint spectrum is closed and invariant under proper orthochronous Lorentz maps, inside the
forward cone. If p != 0 is in it with p^2 = M^2, boosts bring p^0 to M if M > 0 and arbitrarily near 0 if M = 0. Hence
M >= m_*. The complement of Omega is not zero because no field class is lost in a phase [p.383]. QED

What B1 does not use: convergence of D, any comparison of periods, any property of the unit-scale density.

## 4. Why B2 does not follow from the text

Blocking is exact and preserves total mass, and the unnormalised Wilson weight starts with scalar v_N = 0 [p.193]. With
nc = (R/a_{m-1})^4 output cells the scalar obeys v_{m-1} = L_m^4 v_m + w_m, w_m = w_m^{N,R}(beta_m, x_m) per output cell
[p.186, 189]. So, at a bare coupling beta,
 Z_beta(R/a_N) = exp(R^4 v_0^N(R)) Z^_0^N(R),  v_0^N(R) = sum_{m=1}^N a_{m-1}^{-4} w_m^{N,R},                (4.1)
where Z^_0^N(R) is the Haar integral of the unit-scale density WITHOUT its scalar, and therefore
 D_N(R_0) = 16 R_0^4 [ v_0^N(R_0) - v_0^N(2R_0) ] + 16 log Z^_0^N(R_0) - log Z^_0^N(2R_0).                  (4.2)

- The last two terms are controlled by the text, each at its own calibrated coupling: the represented data converge at fixed
  period [Theorem 19.1, p.212], the integral is continuous in them [p.268], and e^{-C R^4} <= Z^_0 <= e^{C R^4} [p.197].
- The bracket is a difference of scalars at two DIFFERENT periods. v_0^N(R) depends on R through finite-size corrections at
  every level, each multiplied by a_{m-1}^{-4}. The text proves nothing about it (F8). "The extensive constant cancels" is
  true only for a constant that is the same on both tori, and the text does not say that it is.
- The two tori must have the same bare coupling, but the construction gives beta_N(R_0) != beta_N(2R_0) in general (F2).

So the answer to B2 is NO from the text alone. What is missing is one local statement, next.

## 5. The missing lemma and what it gives

### 5.1 Missing Lemma 1 (one blocking step sees the period only through exponentially small terms)

Write the vacuum recursion at period R as in (17.3) [p.200]: x_{m-1} = F_m^{N,R}(z_m,x_m), z_{m-1} = z_m + alpha_m^N +
e_m^{N,R}(z_m,x_m), with x_m the normalised regular and forced families. The text gives |e_m| <= 𝔞_m, F_m into the 1/4-ball, the
Lipschitz constants (1/3, 1/(4 r_m)) for F_m and (4𝔞_m/3, 𝔞_m/r_m) for e_m [p.201], and sum 𝔞_m/r_m < 1/10, 𝔞_m <= 1 <= r_m,
uniformly in R [p.217]. alpha_m^N and the arrays r_2, r_3, r_4 do not depend on R: they are defined on the lattice cover, and
alpha by the period limit [p.43, 75-76]. For R <= R' let Delta_m(x,x') be the norm of x - x' over translation classes of
labels that are nonwrapping at period R (they have a unique lift, [p.44]).

**ML1.** For every admitted R there are theta_m(R) >= 0, m >= 1, and W_m >= 1 such that for all admitted R' >= R, all N >= m,
all z, z' in the coupling band and all x, x' (periods R, R') occurring on admitted trajectories:
 (a) Delta_{m-1}(F_m^{N,R}(z,x), F_m^{N,R'}(z',x')) <= Delta_m(x,x')/3 + |z-z'|/(4r_m) + theta_m(R);
 (b) |e_m^{N,R}(z,x) - e_m^{N,R'}(z',x')| <= (4𝔞_m/3) Delta_m(x,x') + (𝔞_m/r_m)|z-z'| + theta_m(R);
 (c) |w_m^{N,R}(z,x) - w_m^{N,R'}(z',x')| <= W_m (Delta_m(x,x') + |z-z'|) + theta_m(R), and w_m^{N,R} converges as N -> inf
     on fixed inputs;
 (d) the Wilson startup data at the same bare coupling satisfy Delta_N <= theta_{N+1}(R);
 (e) with T_m = sum_{j>m} theta_j, U_m = T_m + (4/3) sum_{j>m} 𝔞_j T_j:
     Lambda(R) := sum_{m>=1} a_{m-1}^{-4} (3 W_m U_m + W_m theta_m + theta_m) < infinity, and U_0(R) -> 0 as R -> infinity.
Expected size: theta_m(R) = A_m exp(-c_m R/a_{m-1}), A_m and 1/c_m subpowers of 1/a_m. Then (e) is immediate, since
R/a_{m-1} >= 3^{m-1} R.

For R = R' all three hold with theta = 0. For (a)-(b) this is the text's own Lipschitz bound; for the scalar w_m the text
states continuity in the inputs [p.47, 190], and the Lipschitz form with W_m is part of ML1. The new content is theta_m: SAME inputs, two periods.
What the text already has towards it, none of which is the statement:
- finite-period versus period-limit kernels, per coarse cell, differ by <= C_L e^{-c_L R/a_{m-1}} [p.43, p.76, p.93 Lemma 9.3];
- kernels are periodisations of kernels on the cover with exponential path weights [p.60, 75, 88-89];
- selectors, trees, tags, covariance windows and hulls have finite range and fit inside the period [p.133, 139-142, 196];
- wrapping supports pay the full exponential support weight, and vacuum bounds hold at a higher exponent [p.44, 337];
- the analogous two-CUTOFF comparison at one period is Lemma 18.4 [p.208-210]. The text warns that its domination argument
  "relies on fixed period" [p.216], so it cannot be quoted for two periods; it must be redone with rooted sums.
To prove ML1: repeat sections 10-15 once, for each connected component whose lifted hull is nonwrapping at R, and bound the
difference of its integral on the two tori by the periodisation tails; put every other component into theta_m.

### 5.2 Consequence P1: one bare coupling at two periods

**Lemma P1.** Assume ML1 and put eps(R) = (20/17) U_0(R), with eps(R) <= min(r_b/2, beta-bar/8). Let R <= R' be admitted and
let one of the two periods carry a successful trajectory (z_m) with target b, |b - beta-bar| <= r_b/2. Run the other period from
the same bare coupling. Then its trajectory (z'_m) stays in the bands, |z'_m - z_m| <= (20/17) U_m and Delta_m <= U_m + T_m,
and it is the unique successful trajectory of its period with target b' = z'_0, |b' - b| <= eps(R).
Proof. Let d_m = |z_m - z'_m|, d_N = 0. Iterating (a) downward from (d), and r_j >= r_m for j >= m,
Delta_m <= (3/8) max_{j>m} d_j / r_{m+1} + T_m. Insert in (b) and sum: d_m <= (3/2)(1/10) max_{j>m} d_j + U_m. Downward
induction gives max_{j>=m} d_j <= U_m/(1 - 0.15) = (20/17)U_m. The successful trajectory obeys |z_m - beta^_m| <= (b_1/4)s_m plus
less than half the remaining margin [p.342; b_1 = 11C_A/(24 pi^2)], and the band is [beta^_m/2, 2beta^_m], so the extra beta-bar/8
does not leave it and every step is legitimate. Uniqueness is Prop. 34.1 [p.340, 342]. QED

Write phi^N_R(b) for the target at period R_0 with beta_N(R_0; phi^N_R(b)) = beta_N(R; b).

**Lemma P2.** Assume ML1 and eps(R_0) small as above. (i) |phi^N_R(b) - b| <= eps(R_0), and phi^N_R is Lipschitz with constant
1.5, uniformly in N, R. (ii) phi^N_R(b) -> phi_R(b) as N -> infinity. (iii) phi_R(beta-bar) converges, as R -> infinity
through all admitted periods, to a number b_infinity, |b_infinity - beta-bar| <= eps(R_0).
Proof. (i) First part: P1. Second: for two targets at one period, the same summation without theta gives
sup_m |z_m(b) - z_m(b')| <= 1.2|b - b'|; going down at the other period from bare couplings this close costs another 1.2.
(ii) Let N -> infinity. At period R the data converge fully [Theorem 17.4, p.201]. At R_0 take any subsequential limit
(z',x'); as in Theorem 17.4 it solves the limiting recursion at R_0, and |z'_m - z_m| <= (20/17)U_m -> 0 as m -> infinity. Two
such limits have difference d_m -> 0 (m -> infinity), and d_m <= 0.15 sup_{j>=m} d_j + lim_j d_j, so d = 0. All
subsequential limits agree. (iii) For R <= R', P1 gives beta_N(R';beta-bar) = beta_N(R;b') with |b' - beta-bar| <= eps(R), so
|phi^N_{R'}(beta-bar) - phi^N_R(beta-bar)| <= 1.5 eps(R), which tends to 0. QED

### 5.3 Theorem B2 (conditional on ML1)

For |b - beta-bar| <= r_b/2 let D_N(R_0;b) = D_beta(R_0/a_N) at beta = beta_N(R_0;b).
**Theorem B2.** Assume ML1, eps(R_0) small as above. Then D_N(R_0;b) -> D_infinity(R_0;b) as N -> infinity, along the full sequence,
uniformly on compact sets of b, and D_infinity(R_0; .) is continuous.
Proof. Use (4.2). The torus 2R_0 at this bare coupling has target b'_N, |b'_N - b| <= eps(R_0), and b'_N converges, by the
argument of P2(ii). The two integrals converge, locally uniformly in b, by F2, [p.268], [p.340] and the bounds [p.197].
For the bracket, (4.1), ML1(c) and Delta_m + d_m <= 3U_m bound the m-th term by a_{m-1}^{-4}(3W_m U_m + theta_m),
summable uniformly in N and b, and each term converges as N -> infinity. So the bracket converges (dominated convergence) to
some sigma(b) with |sigma(b)| <= Lambda(R_0). Every term is equicontinuous in b, so the limit is continuous. QED

### 5.4 The one inequality

**Corollary (one inequality).** Assume ML1. If for ONE R_0 >= R_adm divisible by 4, with eps(R_0) small as above,

  **D_infinity(R_0; b_infinity) = 16 log Z^_{R_0} - log Z^_{2R_0} + 16 R_0^4 sigma < 2^-13,**                (5.1)

then (T) holds for all large admitted R, and Theorem B1 gives a gap >= (log 2)/R_0 for every limit hierarchy S.
Proof. beta_N(R;beta-bar) = beta_N(R_0; phi^N_R(beta-bar)); by P2 and B2 D_{beta_N(R)}(R_0/a_N) -> D_infinity(R_0;phi_R(beta-bar)) as
N -> infinity, and phi_R(beta-bar) -> b_infinity as R -> infinity; D_infinity is continuous. QED

In (5.1): Z^_{R_0} is the integral over G^{links of (Z/R_0 Z)^4}, probability Haar, of the UV-limit unit-scale density with its
scalar removed, at coupling b_infinity; Z^_{2R_0} the same on (Z/2R_0 Z)^4 at the coupling b' reached there from the same bare
coupling, |b' - b_infinity| <= eps(R_0); sigma = lim_N [v_0^N(R_0) - v_0^N(2R_0)], |sigma| <= Lambda(R_0). R_0 is in units a_0 = 1.

Class of that density (formula (7.4) at level 0, smoothing index J_0, reference coupling beta-bar large, g^ = beta-bar^{-1/2}) [p.44-45]:
  rho(V) = exp( - beta A_base(V) - sum_i 1_{G_{X_i}}(V) I_i(V) ) * sum_{admissible b} prod_{alpha in b} K_alpha(V),
- A_base: gauge-invariant quasi-local quadratic-type plaquette action, c_d r_p^2/2 for plaquette chord r_p <= t, b t r_p above,
  plus (1/2) sum |(l V k)_p|^2 with an exponentially decaying row kernel l; t = g^ exp((log log beta-bar)^2);
- I_i from {beta C_3 r_3, beta C_4 r_4, C_2 r_2, E_i}: path-summed curvature terms with exponential path weight, and regular
  terms E_i with rooted, exponentially support-weighted C^k norm <= (g^)^{11/5} (k >= 6), E_i(1) = 0, zero affine Hessian;
- K_alpha: bounded forced terms on supports carrying at least one flagged site, hit sum <= exp(-(t/g^)^{1/5}), pairwise
  disjoint supports covering exactly the flagged sites;
- symmetries: translations, signed coordinate permutations, gauge. The bounds are uniform in R_0. I found no statement in
  Part I that rho itself is reflection positive (it is a block marginal of a reflection-positive measure), so the doubling argument must stay on the bare lattice, as it does above.
The constants entering these norms are "sufficiently large/small" choices in the text, not numbers. A computer check of (5.1)
would first need explicit values of beta-bar, L_m, t and the norms.

## 6. B3: uniqueness of the infinite-volume limit

6.1 From B1 alone (no missing lemma). Under (T) for all large admitted R, EVERY limit hierarchy, along any admitted
periods and not only 2^k R_0, has the same lower bound m_*, a unique vacuum, and is its only phase. Different extractions
could still give different pure phases or different theories; B1 does not exclude it. Two causes: beta_N(R) moves with R, and the
cylinders do too, because the normalisation map N_{N,R} "depends on the period R" [p.18, (3.5)].

6.2 At one bare coupling (no missing lemma, bounded observables). Let D_beta(n_0) <= 2^-13, and let F be a gauge-invariant
cylinder with |F| <= 1 in a cube of side d. If the sides of a box all lie in [2L,4L], L = 2^j n_0 >= d, and one side is changed inside
[2L,4L], use that side as time: both expectations differ from the vacuum value of the same transverse operator by at most
2S(L;w) <= 4000 d_j, so they differ by <= 8000 d_j. Four sides give |omega_box(F) - omega_box'(F)| <= 32000 d_j, d_j = C_0^{-1}(C_0 eta)^{2^j}. This is summable in j,
so the limit over all boxes whose sides tend to infinity with ratios <= 2 exists and is unique, with doubly exponential rate.
The same holds for a cylinder with one-cell seminorms z on the smaller cube: lengthening a side from R to R' multiplies the
replication expectation Tr (GG*)^p / Z by at most (Tr (GG*)^p)^{p'/p}/Z', so z' <= z (1+S)^{2/#cells}, and (3.2) holds on every
box with sides in {R,R'}.

6.3 **Missing Lemma 2 (sources).** At a common bare coupling the normalisation maps of two admitted periods R <= R' satisfy
limsup_N || N_{N,R} N_{N,R'}^{-1} - 1 || <= theta^src(R) -> 0 for each fixed finite label family (so O_{N,R'}(v) =
O_{N,R}(N_{N,R} N_{N,R'}^{-1} v) is a small relabelling of O_{N,R}); and at fixed R the fixed-period
correlations are continuous in the real target b on |b - beta-bar| <= r_b/2. (Prop. 34.1 states the second part on a disk about
beta-bar whose radius may depend on the period [p.340-341]; its proof uses only the real lower bound at the centre [p.344].)

**Theorem B3 (conditional on ML1 and ML2).** If (5.1) holds, S_R at the original target beta-bar converges as R -> infinity
through ALL admitted periods. No subsequence is needed, and the limit is the theory of B1.
Proof. Fix R_1 large and R >= R_1. Work at the one bare coupling beta = beta_N(R;beta-bar), for which the test at R_0 holds
(section 5.4), and with the literal cylinders O_{N,R}. Change the torus R into the torus R_1 through the intermediate cubes
2^i R_1 as in 6.2. The one-cell bounds needed there hold because O_{N,R} is a relabelling of O_{N,2^i R_1} with norm <= 2 (ML2)
and F5 holds for the latter: beta is the successful coupling of the period 2^i R_1 for a target within eps(2^i R_1) of beta-bar
(P1), and F5 is uniform over such targets (same bands, [p.345]). This costs C sum_{i>=0} d_{j(R_1)+i}. On the torus R_1 replace
O_{N,R} by O_{N,R_1}; this costs C theta^src(R_1). The result is the correlation of the construction at period R_1 with target
phi_R^{(R_1)}(beta-bar). Let N -> infinity:
 S_R[beta-bar] = S_{R_1}[phi_R^{(R_1)}(beta-bar)] + O(err(R_1)),  err(R_1) = C ( sum_{i>=0} d_{j(R_1)+i} + theta^src(R_1) ).
As R -> infinity the target converges (P2(iii) with base R_1) and S_{R_1}[.] is continuous (ML2), so the oscillation of
S_R[beta-bar] at infinity is <= 2C err(R_1). Since err(R_1) -> 0, the limit exists. QED

## 7. Exact list of what is missing

- **ML1** (5.1): one-step comparison of the vacuum recursion at two periods, including the per-cell scalar. Needed for the test at
  R_0 only, for convergence of D, and for the reduction to (5.1). Not needed for Theorem B1.
- **ML2** (6.3): the same comparison for the field normalisation, plus continuity in the real target. Needed only for full
  uniqueness in B3 (together with ML1).
- **The inequality (5.1)** itself, or directly (T). Nothing in this file bears on whether it is true.
No other gap is known to the author of this file. Not checked independently: the text's own proofs of F1-F8 (taken as stated).

## 8. Corrections for the other lanes

- gap-routes/ROUTES.md 5.3 says the same constant per site occurs on both tori, so it cancels in Delta. In the OpenAI
  construction this is not given: the per-site scalar depends on the period (section 4), and ML1(c) is needed. For any block RG the
  same point has to be proved: finite-size corrections of the scalar at level m are multiplied by a_{m-1}^{-4}.
- The test must be made at the couplings beta_N(R) with R -> infinity (or at b_infinity), not at beta_N(R_0).

## 9. Checks run

check_inequalities.py (in this folder; one program, a sanity check, not a proof): Kaufman's exact 2D Ising torus against brute force;
exchange identity; the 2D versions of (2.1) and of A(iii) for L = 4..16, five couplings; (3.3) on 4000 random positive transfer
operators; the recursion bound in P1 on 4000 random instances. No violation: largest ratios to the claimed bounds
0.67, 0.17, 0.95, 0.88. Prop. A(iii) with three free sides and Theorem B1 were checked by hand only.

## 10. Revision 1 (22 Dec 2026, coordinator, after referee1/REPORT.md)

Referee 1: no error in Proposition A or Theorem B1, given facts F1-F8. The corrections below replace the text above where they differ.
1. **Scope.** From here on G is a compact, connected, SIMPLY CONNECTED simple group. For other matrix groups allowed by the text the test
   can fail although there is a gap: for SU(2) x Z_2 in the representation u + eps the partition function factorises and D >= 15 log 8 - o(1) = 31.2
   (uses the standard low-temperature expansion of 4D Z_2 gauge theory, not written out). For SO(3), PSU(N) the same is expected (heuristic).
   So (T) is sufficient for a gap, never claimed necessary. For a group with a nontrivial cover, the local curvature fields on R^4 are the same
   polynomials as for the cover, so the theory on R^4 is to be built from the cover (interpretation; to be stated with care in the final text).
2. **6.2, boxes with side ratios <= 2.** Not every such box lies in one window [2L,4L]. Let all sides lie in [2L,8L], L = 2^j n_0, L' = 2L. Lower each side
   above 4L to 4L, using it as time: transverse sides stay in [L',4L'] and times stay >= L', so A(iii) at L' bounds each move by 8000 d_{j+1}.
   Then use the window argument. For two boxes in [2L,8L] the total is 64000 d_{j+1} + 32000 d_j, still summable: the statement stands.
3. **ML1(c)** must include the same-period clause: at R = R', |w(z,x) - w(z',x')| <= W_m(||x - x'|| + |z - z'|) in the FULL norm, theta = 0.
   ../two-periods/ML1_PROOF.md section 6 contains this bound in its proof (one-period Cauchy estimate); it is under its own referee.
4. **5.3.** Use Delta_m + d_m <= 2.62 U_m from the sharper line in the proof of P1, not the displayed Delta_m <= U_m + T_m. Take eps(R_0) < r_b/2 strictly.
5. **5.4, usable form of the one inequality:** sup over |b - beta-bar| <= eps(R_0) of D_infinity(R_0; b) < 2^-13, for one R_0. This avoids b_infinity.
6. **ML2** must read: S_{N,R}[b_N] -> S_R[b] whenever b_N -> b (continuity of the limit alone is not enough), and R_1 is taken in {2^k R_0}.
   ML2 is needed only for independence of the infinite-volume limit from the sequence of periods, not for the gap.
7. (22 Dec, from prior-art/referee1/REPORT.md, part B) Steps 2 to 4 and the slab operators in Step 6 (2) can be replaced by Lemmas 12 and 14 of Bhattacharjee et al., preprints.org 202611.1282 v4. Theorem B1 then uses no bound on unbounded fields.
