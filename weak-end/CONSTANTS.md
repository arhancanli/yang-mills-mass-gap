# Constants in the weak-coupling flow of OpenAI, "Continuum Yang-Mills theory", Part I (pp. 29-217)

Lane weak-end, 22 Dec 2026, 12:0x-12:3x +04. Source: text extraction cym.txt; page numbers are the manuscript's.
Labels: TEXT = printed there. DERIVED = arithmetic from a printed inequality. ESTIMATE = our modelling. MODEL = not proved.
Read closely: pp. 29-47, 109-133, 138, 148-168, 180-197, 210-217. Read in part, by search: 48-108, 133-147, 166-180, 198-209.
Numbers: `thresholds.py` (output `thresholds.out`). Side test: `obstacle_mc.py`. Nothing here is refereed.

## 0. Answer

1. The text gives NO numerical threshold. Constants are named (C_J, c_J, C_L, powers C) and shown finite, never evaluated.
   So "the smallest inverse coupling at which the flow is proved" is not a number that can be read off. (TEXT)
2. What can be derived is how large it must be AT LEAST, with every unnamed constant set to its best value.
   For the schedule as printed: reference inverse coupling >= exp(exp(16)) = 10^(3.9e6) from two printed clauses, and
   >= exp(exp(32)) = 10^(3.4e13) once the third clause is used with power 1. (DERIVED, section 3)
3. Unnamed constants only push this up. The form is a double exponential: exp(exp(32 sqrt(M_pow (c_beta+1)))).
4. After re-tuning every free function ourselves but keeping the architecture, about 10^80 to 10^260. (ESTIMATE)
5. With each loss we could name also removed, the floor is still about 10^9, because of the cap g^(11/5). (ESTIMATE)
Units: beta here is the usual Wilson one. The cost is s(U) = r^2/2 = 1 - Re tr U/d (p. 36), and in that metric C_A = 2N^2,
so for SU(2) b = 11 C_A/(24 pi^2) = 0.3715 per e-fold, the standard one-loop rate of beta = 4/g0^2. Crossover is near 2.2-2.6.

## 1. The class of densities carried by the flow (pp. 38-39, 43-46)

A density on the links of a torus, relative to Haar measure, of the exact form (7.4), p. 45:
  exp( v|Lambda| - beta A_base - sum_i 1[no flag on X_i] I_i ) * sum over admissible families of prod K_alpha.
- Running coupling. beta = g^-2 multiplies A_base. It is read off as the affine (constant-curvature) Hessian of the action;
  every regular term has that Hessian removed (pp. 44, 187). It may move in the band [bhat/2, 2 bhat] around a fixed
  comparison value bhat_m = bbar + b s_m, s_m = log(1/a_m) (p. 195). ghat = bhat^(-1/2).
- A_base. Quadratic in plaquette curvature, with a prescribed two-form metric e_H, H(0) = I, exponentially local (p. 40).
  The metric is not free: it is recomputed at each level from the free Wilson blocking history (p. 48).
- Small field. A site is flagged ("Bad") if a plaquette at it has chord r(U_p) > t (p. 43). Regular terms live only on
  unflagged supports: beta C_3 r_3, beta C_4 r_4 (cubic and quartic curvature terms, prescribed by classical matching),
  C_2 r_2 (one-loop term, coefficient norm <= Upsilon), and the remainder E_i.
- Norm of the remainder (p. 44). Sum over terms anchored at a site, weight exp(a_in * number of r-balls covering X_i),
  k >= 6 link derivatives in directions of size t(1+distance)^P, P >= 2. Cap: ||E|| <= delta = ghat^(11/5).
  Each E_i vanishes at the identity and has zero Hessian on affine fields. This is what makes it irrelevant.
- Large field. Above t the base action is clipped to a positive linear cost b_f t r_p, b_f < c_d/16 (p. 45). Factors K_alpha
  carry the flags exactly once each. Cap on the sum over supports hitting a site: w = exp(-varpi^(1/5)) (p. 45).
- Functions of the comparison coupling, example schedule (pp. 38, 195): r = (log bhat)^2 (localisation radius, coarse units),
  varpi = exp((log log bhat)^2), t = ghat varpi, Upsilon = 2 varpi^(c_loop).
- Boxes. Only tori with side >= C_{J,L,k} r in output sites are admitted (p. 39).

## 2. Every choice of a large or small constant

x = log beta, y = log x. "none" = the text gives no number. Last column: DERIVED unless marked; unnamed constants set to 1.

| # | Choice | Where | Depends on | Number? | Inequality that fixes it | What it needs |
|---|---|---|---|---|---|---|
| 1 | smoothing index J | 37, 196 | user | J >= 4 | fine differences of the stationary column | - |
| 2 | block noise kappa | 37, 47 | user | none | any compact positive interval | - |
| 3 | derivatives k, weight P, support a_in | 44 | user | k >= 6, P >= 2 | sharp contraction uses degree 4 plus 1, second differences | - |
| 4 | chart constants delta_F, delta_Q, eps_J | 37, 71 | G, J | none | uniqueness of group averages; links <= eps_J/L | - |
| 5 | momentum strip eta, rates c_J | 40, 52 | J | none | kernels analytic on the strip | c_J <= log 2, see (a) |
| 6 | metric correction sigma(j) | 67 | J, J+1 | sigma >= 2 | sigma(j) >= 2 + max(C_1(j), C_1(j+1)) | - |
| 7 | direct coefficient c_d, clip b_f | 45, 68, 190 | sigma | c_d < 1/(1+16 sigma) <= 1/33; b < c_d/16, 1/8 | positivity margin | b < 1/528 |
| 8 | seed threshold delta_fine | 115 | J | < 1/2 | (10.10) | - |
| 9 | L, linear data | 67 | J | none | L^2 >= sigma(j) C_2(J) | - |
| 10 | L, classical terms | 90 | J | 1/8 | C_step(mu^2 R_3 + mu^4 R_3^2 + mu^4 R_4) terms each <= 1/8, mu of order 1/L | - |
| 11 | L, loop term | 76, 195 | J | 1/4 | C_J L^-2 <= 1/4 in ||r_2'|| <= C_J L^4 + C_J L^-2 Upsilon | - |
| 12 | L, energy | 116-118 | J | none | C_J L^-2 losses < fraction of b_f t r_p | - |
| 13 | L, remainder | 161, 166, 195 | J, k, P | 1/8 | inherited contraction C_J/L < 1/8 | - |
| 14 | L, coupling drift | 195 | J, G | min(b/4, 1/j^2) | (c_beta(j)+1)/log L(j) <= min(b/4, 1/j^2) (16.6) | L >= e^16 = 8.9e6 at j = 4 |
| 15 | support reserve | 148 | J, k | none | C a_out/L < a_in/2 (12.1) | - |
| 16 | W_0, c_chart, c_frozen, delta_L | 115-130, 195 | L | none | (10.11), (10.16), (10.32) | after L |
| 17 | path cut | 114 | r | r/10^5 | tail C_L e^(-c_L r) beats every power of g | x >= 3.0e5, beta >= 10^(1.3e5), see (a) |
| 18 | halos | 115-154 | r | 10r, 20r, 100r, 300r, 500r, 600r | locality; windows r/20, gap r/25 (p. 124) | enter the seed count |
| 19 | very large field level | 117-118 | g | ghat^0.98 | r^4 t/t_large = o(1); r^6 t_large^2/t = o(1) | beta >= 10^7528 |
| 20 | seed energy against volume cost | 138 | L | none | C_L (1+r)^4 (1+log 1/g) < c_L varpi^2 | beta >= 10^203 (L=3), 10^3372 (L=e^16), see (b) |
| 21 | chart condition | 114 | L, J | none | C_J r t < delta_chart(L, J) | beta > 10^6 |
| 22 | tree test | 157 | L, k | 1/2 | C(1+r)^4 sup sum omega e^((a+1) d) <= 1/2 (12.11) | - |
| 23 | correction to contraction | 161, 166 | L | none | C_L r^C (t + varpi^-2) + poly g << 1/8 | y >= 4.7 (L=3), 8.1 (L=e^16) if C=4, C_L=L^4, ESTIMATE |
| 24 | new terms below the cap | 47, 185 | L, J, k, P | 11/5 | C_J T + C_L(1+r+varpi+Upsilon)^C t'^3 < ghat'^(11/5) | beta >= 10^94 with the polynomial set to 1 |
| 25 | loop cap | 195 | L | c_loop <= 1/j and <= 1/(j^2 M_pow) | varpi^(c_loop) >= C_J L(j)^4 | y >= 16; y >= 32 sqrt(M_pow), see (c) |
| 26 | step not too long | 195 | L | none | b log L <= sqrt(bhat) | beta >= 35 |
| 27 | coupling reset | 195 | L | 1 | abs(eps_kin) <= 1 (16.7) | weaker than 24 |
| 28 | complex disks (convergence only) | 212-213 | L | eps <= 1/50, c/J | C_L (1+r)^C bhat^(-2 eps) <= c/J | - |
| 29 | summed feedback (convergence only) | 217 | c_* | 10^-3 | c_*^-1 sum_m (bbar + b m log 3)^(-11/10+eps+nu) < 10^-3 | bbar >= 10^44 for SU(2), c_* = 1 |

(a) At the top scale e_H^-1 = 1 + sigma d2* d2 with sigma >= 2 (pp. 67, 190). The symbol has its pole at cosh(q) = 1 + 1/(2 sigma) <= 5/4,
so the kernel cannot decay faster than exp(-q length) with q <= log 2. Cut at r/10^5 with a factor beta in front, tail below
ghat^(11/5): r >= 2.1e5 x/log 2. With r = x^2 this is x >= 3.0e5. The 10^5 is a convenience, not a necessity.
(b) Links within 10r of a seed are frozen (p. 119): up to 4(20r)^4 L^4, each costing (dim G/2) log beta (pp. 138, 213).
One seed at the threshold is worth at most about varpi^2/8 (delta_fine < 1/2, Wilson metric). The 1/8 is an ESTIMATE.
(c) log varpi = y^2, so y^2 >= (4 log L + log C_J)/c_loop. With log L = 16 and c_loop = 1/4: y >= 16. With c_loop = 1/16: y >= 32.

## 3. Order of the choices and the resulting bound

Order (TEXT, pp. 194-196): (1) stage data at index j: J, k, P, supports, kernels, widths, c_d, b_f, sigma, all C_J. (2) Block ratio
L(j), odd, above rows 9-15. (3) At that L: W_0, chart sizes, delta_L, all powers C. (4) Reference coupling bbar, thresholds,
loop cap, length of each plateau, common period, and last the bare coupling, by a shooting argument.
Theorem 7.1 (p. 46) needs (1)-(3) then "bhat large"; the schedule (16.6) and row 25 are extra and belong to the trajectory.

Steps for SU(2), first plateau, j = 4, all unnamed constants 1 and c_beta = 0 (DERIVED):
1. (16.6): log L >= max(4/b, j^2) = max(10.8, 16) = 16. A block has at least 6e27 fine sites.
2. Row 25 at the first plateau (it binds at the reference scale m = 0, since it is imposed on varpi_(m-1)):
   log varpi >= 4 * 16 * 4 = 256, y >= 16, bbar >= exp(e^16) = 10^(3.9e6).
3. With the clause c_loop <= 1/(j^2 M_pow), M_pow >= 1: log varpi >= 1024 M_pow, y >= 32 sqrt(M_pow), bbar >= exp(e^32) = 10^(3.4e13).
4. General form: bbar >= exp exp( 32 sqrt(M_pow (c_beta+1)) ). Example, not a claim: M_pow = 12, c_beta = 9 gives y >= 350.
5. Smallest admitted box at the reference scale: r = x^2 = e^64 = 6e27 sites a side at y = 32, times an unnamed constant.
Status: steps 1-4 are necessary conditions derived from the printed inequalities, so they bound the proof's threshold from BELOW.
They are not a coupling at which the flow is proved. No finite sufficient number can be given without evaluating C_J, C_L and the powers C.
The table of scales is offered "for example" (p. 195), so steps 2-5 bind that example, not every possible proof.

Theorem 7.1 alone, literal r and varpi, no loop delay: row 17 dominates, beta >= 10^(1.3e5); if the 10^5 is removed, row 19 (10^7528);
if 0.98 is replaced by 2/3, row 20.

Our re-tuning (ESTIMATE): r = 2.5 log beta/mu, varpi^2 = just enough for row 20, constant loop cap. beta must exceed:
| L | tail rate mu | from r t < 1 | from t^3 < g^(11/5) |
|---|---|---|---|
| 3 | 1/25 (window) | 10^33 | 10^105 |
| 3 | 1 | 10^23 | 10^82 |
| e^16 | 1/25 | 10^61 | 10^207 |
| e^16 | 10^-5 (printed cut) | 10^83 | 10^263 |
Best case with the volume cost of row 20 also removed (varpi^2 = 12 log beta, rate log 2, L = 3): 10^5.5 and 10^9.

## 4. Proved error of one step

TEXT, pp. 46-47, 185, with t' the coarse threshold:
- remainder: ||E'|| <= C_J[(C_J/L + eps_L) ghat^(11/5) + T] + C_L(1+r+varpi+Upsilon)^C t'^3,
  T = C_L(1+r+varpi+Upsilon)^C [ g^3 + g^-C ( e^(-c_L r) + e^(-c_L varpi^2/(1+r)^C) ) ] = g^(3-o(1));
- coupling: beta' = beta - b log L + O(C_J) + eps_kin, abs(eps_kin) <= C_J t'^-2 [ (C_J/L + eps_L) ghat^(11/5) + T ];
- contraction error: eps_L <= C_L r^C (t + varpi^-2) + poly * g (pp. 161, 166);
- large field: ||K'|| <= exp(-c_L varpi^2).
The meaningful ratio is (new terms)/(allowed cap) = poly * beta^(-2/5). It must be below 1, or the class does not reproduce.
Lower bound on that ratio using only the printed t'^3, all else 1 (DERIVED):
| beta | t | t^3/cap |
|---|---|---|
| 10^6 | 1 | 10^6.6 |
| 10^20 | 10^-3.6 | 10^11 |
| 10^50 | 10^-15 | 10^9.3 |
| 10^94 | 10^-34 | 1 |
| 10^150 | 10^-60 | 10^-15 |
So with the printed varpi it stops being below 1 at beta about 10^94, before any unnamed constant. If the polynomial has
power C and C_L = 1 the crossing is 10^148 (C=4), 10^715 (C=12), 10^11200 (C=100): log beta of order C (log log beta)^2.
The coupling error is harmless by comparison: its inherited part is C_J^2 L^-1 beta^(-1/10) varpi^-2 against a drift b log L.

## 5. Verdict

1. No. From this proof's threshold to couplings of order one no finite computation is conceivable: at least 10^(1.3e5) for one step as printed,
   10^(3.4e13) for the trajectory, and about 10^80 even after our re-tuning. Sites a side there are about exp(beta/b).
2. For the printed trajectory, the loop cap (row 25) with the drift rule (16.6) costs most. A constant cap 2 C_J L^4 at each fixed index
   should do the same job (it satisfies (9.4) once C_J L^-2 <= 1/4) and would bring the bound to 10^(1.3e5). Cheap; not worked through.
3. The estimate that matters structurally is row 20: Haar-frozen halos cost r^4 L^4 log(1/g) per seed, forcing varpi of order r^2.
   A comparison with cost O(1) per seed would take the re-tuned floor from about 10^80 to about 10^9.
4. Below that the cap g^(11/5) with new terms t^3 is the wall. Couplings near 10 need another norm, with numerical rather than power-of-g caps.
5. The usable fact is uniformity: the step is a perturbation of g = 0, uniform in the number of steps. An explicit version should treat
   g in [0, g_1] as one compact interval at L = 2 or 3 with new norms. That is a new construction, not an evaluation of this one.

## 6. What is soft and what is not

Uses only gauge invariance, positivity or normalisation, and compactness:
- exact blocking with a normalised kernel, for any input measure (pp. 29-30, 37-38);
- tree gauge and invariance of Haar measure (pp. 38, 109, 134);
- invariant forms on a simple Lie algebra are scalar, so the kinetic shift is one number (pp. 36, 187);
- axial-gauge comparison and coarse curvature from fine curvature plus noise, Lemmas 10.1-10.2, all real fields (pp. 111-114);
- the square-completion identity (10.9), algebra (p. 115); exact regrouping into components, given summability (pp. 133-148);
- tree sums, connected logarithm, restoring exclusions (pp. 156-160), given small weights;
- vanishing of low Taylor terms by gauge invariance, (13.12) (p. 165), given the affine-Hessian normalisation;
- the lattice Bianchi step (p. 185); continuity and connectedness in the shooting lemma (pp. 196-197).
Uses closeness to the Wilson trajectory:
- the metric e_H and stationary column, computed from the free Wilson history (pp. 40, 48, 67);
- cubic, quartic and loop matching, and the drift alpha = -b log L + O_J(1) (pp. 42-43, 76, 89-90, 195);
- positive energy per flagged plaquette, (10.11) and (11.5) (pp. 116-118, 138): a flag must cost beta t^2;
- the Gaussian gap and windows (pp. 122-128) and cancellation of linear and quadratic terms (pp. 129-131, 150-151);
- the caps ghat^(11/5) and exp(-varpi^(1/5)) on the input (pp. 44-45), hence the whole contraction (pp. 160-166);
- startup: only the Wilson action is shown to enter the class (pp. 190-193);
- the sign b > 0 in the barrier argument (pp. 195-196); the calibrated coupling in the convergence proof (pp. 197-201, 212-217).
Count: no estimate of decay or smallness in Part I comes from the soft list alone.

### 6.1 The obstacle in the working log: the example fails; the conclusion needs another example
The example: h_x Haar at each coarse site, weight exp( kappa sum Re tr(h_x U_xy h_y^-1 U_xy^-1) + b sum Re tr U_p ), kappa, b > 0.
Claim there: at kappa = infinity U is forced into the U(1) commuting with h. That is true only for a FIXED generic h. Haar measure
over h chooses h = +-1, where U is not constrained at all.

Lemma (short proof, unrefereed). SU(2), d = 4, torus with V sites, b, kappa >= 1, eigenvalue angles theta_x of h_x. For eps > 0,
  P( all theta_x in [eps, pi-eps] ) <= ( C_eps b^6 kappa^(-5/2) )^V.
Proof. Re tr(h U h'^-1 U^-1) = 2 cos(theta-theta') - 2 sin(theta) sin(theta')(1 - n.R_U n'). Divide by the maximal weight.
Upper bound: drop the b-deficits. R_U n' is uniform on the sphere, so each of the 4V links contributes at most
(1/2) int_{-1}^{1} exp(-2 kappa sin^2(eps)(1-c)) dc <= 1/(4 kappa sin^2 eps).
Lower bound for the partition function: restrict h_x to distance kappa^(-1/2) of 1 and U to distance b^(-1/2) of 1. All deficits are O(1)
per site and the volume is at least (c kappa^(-3/2) b^(-6))^V. Divide. QED.
At fixed volume, kappa -> infinity, all theta_x agree and the limit lives on h = 1 or h = -1, with U distributed over all of SU(2).
Check in floating point on 3^4 (MODEL): started from h = i sigma_3, U = 1, the mean of |cos theta| drifts to the h = +-1 value: 0.978 at
(kappa,b) = (5,3), 0.957 and rising at (20,3), 0.53 and rising at (20,10), 0.19 and rising at (80,10), against 0.26 or less in the first
fifth of each run. Runs are short (600-900 sweeps); the last two had not settled.
The model is 5D SU(2) with one site in the fifth direction. There the one-loop potential favours the unbroken point (Hosotani; from
memory), so the expected phase is SU(2) with a massive adjoint scalar, not a Coulomb phase (MODEL).
Reach of the lemma: kappa >> b^(12/5). For smaller kappa at large b only the one-loop argument and the runs at b = 10 speak.
What survives:
- With SIGNED bounded couplings the obstacle can be repaired: add -lambda sum (tr h_x)^2, i.e. a doubly wound loop with negative coefficient.
  At lambda = kappa = infinity h_x = i n_x.sigma, one orbit, and U is exactly U(1) at coupling 2b, massless at large b (cited from memory).
  So gauge invariance plus bounded couplings of either sign is not enough in that limit. Finite lambda, kappa is expected, not proved.
- With all couplings POSITIVE, the U(1) example gives nothing. A different warning remains: the SU(2) fundamental-adjoint plaquette action
  (adjoint = doubly wound plaquette, positive coefficient) has a first-order line ending near (1.5, 0.9) (numerical, search result,
  hep-lat/0404015; the nature of the endpoint is disputed). On such a line two phases coexist and the box number tends to
  15 log 2, so the one-box test fails at every size there. A theorem uniform over ALL positive bounded couplings is therefore not to be expected
  in the form of our test, but the reason is a bulk transition at moderate coupling, not a Coulomb phase at weak coupling.
- Consequence for step C: "soft arguments cannot work" is not established for the positive-coupling class at weak coupling. That door is open again.
- Natural hypothesis class if closeness is used: densities of form (7.4) at one large bhat. The STATE example is outside it (every site flagged
  at no energy cost), so the class is not touched by either example.

## 7. Next three attacks
1. Fresh referee for the lemma in 6.1, then restate the obstacle in the working log.
2. Write one RG step for g in [0, g_1] at L = 2 or 3 for 2D SU(2), where everything is computable, with numerical caps instead of g^(11/5).
3. In 4D: replace the Haar-frozen halo (row 20) by a reference measure with O(1) normalisation cost per seed.
