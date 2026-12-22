# FRAMES: inequality (D) for block plaquettes of 4D SU(2), and what the moving frames really cost

Lane explicit-step/frames, 22 Dec 2026. Continues ../energy-bound/ENERGY.md (referee1 of that folder read: Theorem A, Theorem B in the form R2, R3, Lemma 1 and Theorem C are used as refereed). Units as there: action b S, S = sum of (1 - Re U_p), b = 4/g^2, SU(2) = unit sphere, c_p = 2 sin(angle_p/2), s_p = c_p^2/2. L = 2^j.
PROVED = full argument here, **NOT REFEREED**. CERTIFIED = ball arithmetic. NUMERICAL = double precision with a safety factor on every sum, not ball arithmetic. CHECKED = floating-point test. QUOTED, ESTIMATE, OPEN as marked. No novelty is claimed.
**No mass gap. (D) is not proved uniformly in j. Proved: the frames cost nothing; the bound for one, two and three complete steps with numbers; for every j with constants that grow like a power of 2^j.**

## 0. Answers

1. **Task 1, better than asked. The frames are free (Theorem 1, PROVED).** In the original Wilson measure, at every b, in every dimension, the exponential moment of a flux with moving frames has exactly the constant sum w^2 h^2/(2b). There is no term kappa x 16^j/b and no term proportional to the number of frame links. The only trace of the frames is a factor 1 - 2.04/b per link of the path. One vector h serves all time steps of a cell.
2. **Two steps (Theorem 3).** P(angle of a block plaquette >= th) <= 4 x 10^(-4), all six planes, NUMERICAL constants on top of a paper proof:
   | th | 0.01 | 0.03 | 0.06 | 0.12 | 0.25 |
   |---|---|---|---|---|---|
   | b, one step (Theorem C of ENERGY.md) | **185000** (390000) | **31500** (54500) | **12000** (17700) | **5400** (6400) | 3500 (**2400**) |
   | b, two steps, block side 4 | 900000 | 275000 | **145000** | 88000 | 88000 |
   | b, three steps, block side 8 | | | 2700000 | | 2000000 |
3. **Task 2: the accumulation is linear in j, of size j/b, not a convergent sum.** Second order in the free measure: the part of the block plaquette not covered by the flux with averaged frames has b^2 E|Q|^2 = 0.84, 0.95, 1.10, 1.22, 1.42 after 1 to 5 steps (mean of three planes), increments 0.09 to 0.27, all positive (CHECKED). The estimate "convergent sum over scales" of ENERGY.md, section 7, is not confirmed. With *thin* frames the same number roughly doubles at each step (2.3, 6.2, 15, about 30, about 60): thin frames are the wrong comparison for many steps. Heat bath on 8^4 at b = 40 and 400 agrees with the free numbers.
4. **Task 3: general j is OPEN.** What is left is one kind of term: commutators of two *electric* fluxes at different times, on every scale. Neither clouds on averaged links nor absolute values can beat a number of steps of order log b (section 6, with the reason). The missing inequality (M) is stated there; it is smaller than (D).
5. **Correction of the target.** (D) must be stated for 2 Vec(V^(1/2)), of length 2 sin(angle/2), not for Vec V (referee1 of ENERGY.md, E3: a law at V = -1 satisfies the old form). Everything below is for 2 Vec(V^(1/2)).
6. **A statement uniform in j at fixed b is false** if the coupling runs as perturbation theory says; (D) with b in the exponent can survive until b_j is about b/3, that is j of about 2.6 b (ESTIMATE).

## 1. Intuition

- *Why frames should be free.* A frame is a rotation of the vector h. Moving a link by a rotation-dependent amount is still a measure-preserving map of the slice, hence a unitary operator, however wild the dependence. A unitary has norm one. The price was an artefact of freezing the frames at random group elements.
- *Where the unitary has to sit.* In the **middle** of a time step, between two halves of the kinetic operator. At the slices it would act on the magnetic action. For this the kinetic kernel e^(b Re q) must have a square root with a positive kernel, or be a mixture of such: it is, because it is Brownian motion on the sphere stopped at an independent random time.
- *Extremal case.* Two dimensions: equality in Theorem 1.
- *Which hypothesis does the work.* The slice factor is the same at all times (needed for Hoelder: with factors changing in time the quotient reaches 9 in a finite model, section 8), and the map preserves the measure (without it: 3.9).
- *What is not free.* The square of a commutator. The unitary sees the field at one time. A frame that remembers another time is not a function on a slice.
- *Units and limit.* b has no dimension in 4D; commutators of two block fluxes have the same size 1/b on every scale and weights with sum of squares of order one: marginal, so j equal contributions. In 2D sum w^2 = 4^j and everything fails at 4^j of order b, as it must.

## 2. Theorem 1: frames at no cost

**Lemma 1 (random time). PROVED** (the mixture is also QUOTED: Hartman and Watson, Ann. Probab. 2, 1974, 593-607, abstract seen). Let p_tau be the heat kernel of Laplacian/2 on SU(2). There is a positive measure eta_b with e^(b Re q) = integral eta_b(d tau) p_tau(q), all b > 0. Under the law of tau given q at angle phi,
   **E[tau | phi] = phi/(b sin phi) - (1/b) e^(-b cos phi) integral_0^infinity e^(-b cosh v)/(cosh v + cos phi) dv <= phi/(b sin phi).**
Proof. Brownian motion in R^4 is a radial motion and an independent Brownian motion on S^3 run with the clock integral ds/R_s^2. Given the radius at the end, the direction has density proportional to e^(b Re q), b = R_0 R_t/t. That is the mixture. For the mean: the coefficient of e^(b cos phi) on sin(r phi)/sin(phi) is (2/b) r I_r(b), and tau has eigenvalue derivative -(1/r) d/dr, so E[tau | phi] (b/2) e^(b cos phi) = -sum_r (d/dr I_r)(b) sin(r phi)/sin phi. Insert the integral representation of I_nu, differentiate in nu at integers, sum the sine series. QED (CHECKED to 2e-7.)

**Lemma 2 (middle of the bridge).** Let m have density proportional to integral eta_b(d tau) p_(tau/2)(A,m) p_(tau/2)(m,B), angle(A,B) = phi <= 0.3. Then E Ad(m) = D Ad(mid(A,B)), D symmetric in the axes of B A^(-1), and 0 <= 1 - D <= 2 E[tau | phi] <= 2.04/b. PROVED, one interval of tau CERTIFIED.
Proof. m = e^(xi) mid with a law invariant under xi -> -xi and rotations about the axis, so the odd part vanishes, 1 - D <= 2 E sin^2|xi| <= 4(1 - E z), z = cos|xi|. At fixed tau, with u = 1/2, 3/2, ... and r = 1, 2, ...: E z = e^(-tau/8) sum_u e^(-u^2 tau/2)[2u cos(phi/2) sin(u phi) - sin(phi/2) cos(u phi)] / (2 cos(phi/2) sum_r r e^(-r^2 tau/2) sin(r phi)). This gives 1 - E z <= tau/2: for tau <= 1/4 by the leading image term (0.377 tau), on [1/4, 2] by ball arithmetic, beyond because E z >= 0. QED

**Theorem 1. PROVED.** SU(2), d >= 2, torus, time direction e with n slices, 0 <= nu_p < b. For a time step t let the slice links be ordered and let y_l(m) be vectors in R^3 such that
 (i) |y_l| is a fixed number, (ii) y_l depends only on the links before l, (iii) y_l is gauge covariant, except at one base point per cell, where a fixed vector h is attached and carried along the base time line.
Let q_l = U_l(t+1) U_l(t)^(-1) (carried by the time links), x_l = Vec q_l, b_l = b - nu_l. Then for the insertion at time steps t in a set of m steps, k cells:
   **E prod_t exp( sum_l b_l [sin|y_l| y^_l . x_l - (1 - cos|y_l|) Re q_l] ) prod_p e^(nu_p s_p) <= e^(12 b k m/n) prod_p zeta(b - nu_p)/zeta(b),**
where y^_l = mean of the unit vector y_l/|y_l| over the bridge middles m of the earlier links. The first factor is 1 in the limit of long time extent.
Proof. *The operator.* Let mbar_l = e^(y_l/2) m_l, with y_l computed from the earlier mbar; phi(m)_l = e^(y_l) m_l. The map is triangular and a left translation in each link, so it preserves Haar measure and (Sf)(m) = f(phi(m)) is unitary. Put T = integral eta(d tau) K_(tau/2) S K_(tau/2), one time tau_l for each link. For each tau, |<f, K_(tau/2) S K_(tau/2) g>| <= <f, K_tau f>^(1/2) <g, K_tau g>^(1/2). Integrate with Cauchy-Schwarz: |<f,Tg>| <= <f,Kf>^(1/2) <g,Kg>^(1/2), K with couplings b_l. As operators K <= [prod zeta(b_l)/zeta(b)] K_b (Theorem A). So T = K_b^(1/2) B K_b^(1/2) with norm of B at most that product. No kernel is compared pointwise here.
*Its kernel.* In the variables mbar the kernel is integral prod_l p_(tau_l/2)(e^(y_l/2) U_l, mbar_l) p_(tau_l/2)(mbar_l, e^(-y_l/2) U_l'). Integrate over (tau_l, mbar_l) from the last link to the first: each gives e^(b_l Re(q_l e^(-y_l))), and Re(q e^(-y)) = cos|y| Re q + sin|y| y^ . Vec q. So T/K = the mean of the exponential over the chain of bridge middles, at least the exponential of the mean (Jensen).
*Trace.* Fix the time links of the base lines to 1 on the active steps by a gauge transformation. The operators commute with the gauge projection P' at all other sites. Hoelder: at most prod |B_t| times Tr(P' G^n)^(m/n) Tr(P G^n)^(1-m/n), G = K_b^(1/2) A^2 K_b^(1/2), where the factors e^(nu s) of slice plaquettes stay in A^2 and go through Theorem A in the next directions. Tr(P' G^n)/Tr(P G^n) is the density at 1 of the holonomies of k closed time lines; moving one time link changes 2(d-1) = 6 plaquettes (d = 4) by at most 2b each, so it is at most e^(12 b k). QED
*Use.* b_l sin|y_l| = lam w_l gives the exponent lam h^ . Psi - (lam^2/2b) sum w_l^2 (1 + small), Psi = sum w_l Ad(gamma_l) x_l, frames gamma_l along paths of earlier links with mean Ad(gamma_l(Umid)) up to 2.04/b_i per link i of the path and up to |y_i| phi_i/2 for flux links on the path (the middle of the bridge between e^(y/2)U and e^(-y/2)U'). Average over the direction h^: S(x) = sinh(x)/x,
   E S(lam |Psi|) <= e^(lam^2 sigma^2/(2b)) up to these corrections, **three components, no cost per frame link.**
*Remarks.* (a) Frames may be any functions of the slice field obeying (ii): magnetic fluxes in the coefficients are allowed at no cost. Without (ii) take S f = J^(1/2) f(phi); the Jacobian J then appears in T/K. (b) U(1): the same with trivial frames. (c) ENERGY.md, Theorem B, paid 0.75 kappa/b per frame link, kappa at least of order 2^j, so 32^j <= b. That condition is gone.

## 3. Theorem 2: continuous time, and memory carried by parallel transport

H = -(1/(2b)) Laplacian + V on the fields of a finite slice, V smooth, ground state Om, infinite time.
**Theorem 2. PROVED.** (a) For every smooth 1-form alpha on the slice fields (not only gradients), E exp( integral alpha(U_s) o dU_s - (1/(2b)) integral |alpha(U_s)|^2 ds ) <= 1.
(b) Let omega be a smooth 1-form with values in R^3 and V_s the solution of dV = omega(o dU) V, V_0 = 1. For real smooth f on SU(2) and unit vectors g_1, g_2 >= 0 of L^2(SU(2)):
   E integral dZ g_1(Z) g_2(V_T Z) exp( f(V_T Z) - f(Z) - (1/(2b)) integral |omega^T grad f(V_s Z)|^2 ds ) <= 1.
Proof. (a) The weight belongs to the generator (1/(2b)) (grad + alpha)^2 - V - |alpha|^2/(2b) = -H + (1/(2b))(alpha . grad + grad . alpha); the last bracket is antisymmetric, so the semigroup is bounded by e^(-t E_0). (b) The pair (U, VZ) has the generator (1/(2b)) sum X_a^2 - V, X_a = grad_a + omega_a . R, R = generators of left translations of V. The X_a are antisymmetric on L^2(fields x SU(2)), the semigroup has a positive kernel, and Om x 1 is a positive eigenfunction with eigenvalue E_0, so E_0 is the bottom of the spectrum. Conjugate with e^f as in Theorem D of ENERGY.md. QED
So in continuous time neither non-commuting frames nor **one** variable that remembers the past by parallel transport costs anything per unit of time: the ordered product V_T, with all its time-ordered commutators, obeys the same bound as its linear part, with sup |omega|^2; only the end vectors g cost a constant (not computed). With |omega|^2 taken inside the expectation, magnetic pins enter through their time average, not through a supremum. A discrete-time version of (b) is not written.

## 4. Theorem 3: j complete steps

**Lemma 3 (exact inequality). PROVED, sums NUMERICAL (cell.py).** Cell of 2L x 2L x L x L sites, time direction e, plane (e,m). If all c_p <= d in the cell and the angle caps in the program hold,
   |2 Vec(V_c^(1/2))| <= |Psi| + sum_p R_p c_p^2,  Psi = sum_l w_l Ad(gamma_l(Umid)) x_l,  sum w = 4^j,  sum w^2 = sigma_j^2 = ((2L^2+1)/(3L^2))^2,
gamma_l the thin path from the one base point: time line first, then the other two directions, then m.
Proof. Induction over the 4j sub-steps with three families of non-negative linear forms in the fine angles: angle of every plaquette of the current lattice, deviation of every averaged link from the straight thin line, weights w.
*In the plane:* h_V = H_2^(1/2) H_1 H_0^(1/2), H_i transported along the straight averaged line. *Across:* h_V is the mean of the copies h and U_D h(x+D) U_D^(-1) up to the error of ENERGY.md, Lemma 1. Remainders are sums of products (X . angles)(Y . angles); a product is at most sum over p of (X_p sum Y + Y_p sum X) angle_p^2/2.
*Back to the standard path:* a transport over the distance k in direction D is a thin line up to the deviations of its averaged links; exchanging it with the earlier parts of the path sweeps rectangles, each fine plaquette once. Rotating x_l by an angle a costs 2 a |x_l|. Replacing U(t) by Umid costs half an electric angle per frame link. Last, 2 sin(a/2) - sin(a) <= a^3/8. QED

| | one step | two steps | three steps |
|---|---|---|---|
| S_j = sum R_p, range over the six planes | 55 to 62 | 1960 to 2210 | 31800 to 34700 |
| plaquettes in the cell, N_j | 148 | 4048 | 80704 |
| largest quotient (left side minus abs(Psi))/sum R c^2 on thermal, sparse, smooth, twisted fields | 0.067 | 0.046 | not run |

**Theorem 3. PROVED given the NUMERICAL sums.** For cells of one tiling class, in the limit of long tori: P(angle V_c >= th on Y) <= q^|Y|, q = q_1 + N_j (bound of Theorem A for c_p > d),
 log q_1 = - log S(2 lam sin(th/2)) + sum_l b_l (1 - cos|y_l|) - (3/2) sum_p log(1 - nu_p/b) + sum_p (lam R_p' - nu_p/2) d^2 + clouds,
 nu_p = min(2 lam R_p', chi b), R' = R with the corrections of Theorem 1, any lam > 0, 0 < chi < 1. For arbitrary Y: q^(|Y|/24) as in ENERGY.md (sides divisible by 2L).
Proof. On the event that all c_p <= d, 1 <= S(lam|Psi|) e^(lam sum R c^2)/S(2 lam sin(th/2)), since log S has slope at most 1. Of 2 lam R_p s_p the part nu_p s_p goes into Theorem 1, the rest is at most its value at c_p = d (referee1, R6). zeta(b-nu)/zeta(b) <= (b/(b-nu))^(3/2). Expand the product over cells into alternatives as in Theorem C. With d = y/sqrt(b) the exponent is -(constant) b + O(log b), so the bound improves with b. QED
**(D) in this range.** For |h| <= b/S_j, on the event that all c_p <= d: E prod_c S(h |2 Vec(V_c^(1/2))|) <= prod_c 27 exp((h^2 sigma_j^2/(2b)) x 1.08) for j = 1, 2, 3 (d = 0.02, 0.005, 0.001; evaluated at three values of b each, from 10^4, 10^5, 10^6 on, all six planes; NUMERICAL). So the constant c of (D) is replaced by 1/S_j, and S_j grows by 33 and 16 per step.

## 5. The accumulation, second order in the free measure

Q = second-order part of 2 Vec(V^(1/2)) - Psi^av, where Psi^av is the flux with *averaged* frames (the recursion of Lemma 3 with transports along averaged links, nothing taken back to thin lines). Q is gauge invariant in second order (CHECKED to 2e-14). With exp(A)exp(B) = exp(A + B + A x B + ...) the block map is evaluated on two plane waves and b^2 E|Q|^2 = 3 x double momentum integral of sum |Z_mu,nu(k,k')|^2 G(k) G(k'), G = 1/(sum 4 sin^2(k/2)); eight-dimensional integral by sampling with weight on k + k' near the reciprocal lattices of all coarser levels (without this the growth is missed).

| b^2 E of abs(Q)^2, three components | j = 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| plane (3,0) | 0.835(16) | 0.932(23) | 1.065(33) | 1.154(38) | 1.425(80) |
| plane (1,0) | 0.787(16) | 0.890(20) | 0.999(30) | 1.131(35) | 1.236(51) |
| plane (3,2) | 0.898(16) | 1.043(28) | 1.226(63) | 1.365(73) | 1.585(129) |
| thin frames, plane (3,0) | 2.49(5) | 6.3(2) | 13.9(9) | 35(6) | 71(12) |
| b x variance of the flux per colour (bound sigma_j^2) | 0.235 (0.5625) | 0.171 (0.473) | 0.156 (0.451) | 0.150 (0.446) | 0.150 (0.445) |

| 8^4 heat bath | plane (1,0) | (3,0) | (3,2) | free infinite lattice |
|---|---|---|---|---|
| one step, b = 400 | 0.809(7) | 0.847(8) | 0.891(6) | 0.787, 0.835, 0.898 |
| one step, b = 40 | 0.825(9) | 0.871(7) | 0.904(5) | |
| two steps, b = 400 | 0.873(21) | 0.931(24) | 0.982(23) | 0.890, 0.932, 1.043 |
| two steps, b = 40 | 0.895(31) | 0.936(22) | 0.989(25) | |

*Reading.* Increments per step about 0.11 to 0.17 on average. Reason: at every scale Q contains commutators of two block field strengths, of size 1/b, with weights whose squares sum to a number of order one. In the exponent h^2 sigma^2/(2b) this is a relative cost of about 0.08 to 0.13 times j/b (Q alone). It has the form (D) allows and the order of the running of the coupling (0.2575 j/b in one-loop perturbation theory, QUOTED from KERNEL.md); Q is not the whole second order. The full difference b^2 (E|V|^2 - E|Psi^av|^2), which contains the cross terms, is 0.8 to 0.9 after one and 0.2 to 0.6 after two steps at b = 40 (at b = 400 consistent, errors 0.1 to 0.3): no sign of a worse growth.

## 6. General j

**What is proved.** Theorem 3 for every j with finite S_j. The bound is useful while S_j x 35/b is below about th/4. If S_j keeps growing by 16 per step (seen from j = 2 to 3; rectangles swept by thin frames give 4^j x 4^j), this is j <= (1/4) log2(th b) - 2.5: still **order log(th b)** (ESTIMATE). With averaged frames in the slice, free by Theorem 1, the count would be 4^j: twice as many steps, not more.

**What the induction hypothesis must be.** Three statements at level i, constants independent of i:
 (I1) *Flux:* Theorem 1 or 2 for 1-forms whose frames are built from averaged links of level <= i of the same slice. **Proved here** (triangular frames in discrete time, any frames in continuous time).
 (I2) *Pins:* E exp(mu b t^2) <= C_0 for the pins of level i, mu small and fixed. They enter through averages over the cells (each averaged link stretches gradients by 1/cos t), so they cost a factor 1 + C j th^2 in the exponent, the form allowed by (D) (sketch, not a proof). (I2) at level i follows from (D) at level i.
 (I3) *Memory:* the ordered commutators M_c = sum over t < t' in a window of length 2^i of [x_c(t), x'_c(t')], x_c and x'_c averaged electric fluxes of level i. Needed:
   **(M)  log E exp( sum_c eps_c h_c . M_c ) <= C sum_c eps_c^2/b^2  for |eps_c| <= c b, C independent of i and of the number of cells.**
Given (I1) to (I3), Hoelder over the scales gives E S(h|2 Vec V^(1/2)|) <= C exp((h^2 sigma^2/(2b))(1 + C j/sqrt b)) for |h| <= c sqrt b, so all j <= c sqrt b; the sharper C j/b needs in addition that the cross terms of different scales cancel (sketch).

**Why (M) is not covered, and what cannot work.**
 (a) *Absolute values.* At level i there are 16^(j-i) cells with weights 4^(-(j-i)). The sum of the weights is 4^(j-i), against th: only 4^j <= c th b.
 (b) *Clouds on the averaged links (the plan of task 1).* A cloud of strength kappa on a quantity of level i costs of order kappa/b to close and eps^2/(kappa b) in noise. The minimum over kappa is of order eps/b: **the same first order in eps as absolute values.** Clouds on averaged links repair the frames but not the memory, whatever the scale.
 (c) *Parallel transport* (Theorem 2 (b)) is free for one variable; used for the 16^(j-i) small cells its end vectors cost first order again.
 (d) *The first order is not there in truth.* M_c changes sign under reversal of time, so its operator is antisymmetric and E exp = E cosh: the cost is of second order for one cell. For many cells one needs that sum_c eps_c M_c has variance at most C sum eps_c^2/b^2: a bound on the correlations of a composite field of dimension four at zero momentum, on every scale. No positivity we know gives it. In the free measure it holds, with the increments of section 5 as constants.
 (e) Removing the terms of perturbation order p by hand improves absolute values only by a fixed factor in the number of steps: any fixed order gives order log b.
So the obstruction is not the frames and not the bulk constant. It is the decay of correlations of commutators within a scale.

**Where (D) must fail.** The free variance is 0.150/b, the bound uses 0.444/b, a reserve of 3.0. If b_j falls by about 1 in the first step and 0.2575 afterwards, the Gaussian form with b survives until b_j = b/3, j of about 2.6 b, and is false for larger j (ESTIMATE). A theorem must therefore have a range j <= c b. In 2D there is no reserve (independent plaquettes): it fails at 4^j of order b th^2.

## 7. Consequence: irregular blocks

P(all blocks of Y have a plaquette angle >= th) <= 0.01^|Y| for arbitrary Y, all planes, factor 24 included (NUMERICAL):
| th | 0.01 | 0.03 | 0.06 | 0.12 | 0.25 |
|---|---|---|---|---|---|
| after one step (ENERGY.md) | 1500000 | 190000 | **60000** (80000) | **28000** (29000) | (9500) |
| after two steps | 2400000 | 570000 | 470000 | 470000 | 470000 |
| after three steps | | | 9200000 | | |
(The entries at 0.12 and 0.25 after two steps follow from the one at 0.06.) The value 4 x 10^(-4) of section 0 is what a link with 25 plaquettes near it needs for 0.01.
*KERNEL.md, section 7.* **7.1** (tail for later steps): supplied for the block plaquettes after one, two and three complete steps, that is, for the second, third and fourth step, in the original measure, at the listed b; not uniformly in the number of steps. **7.2** (partition function of the fluctuation), **7.3** (convexity for later actions) and the six orientation-dependent couplings: untouched. The bound is not conditional on neighbouring blocks beyond the product form.
*What it is not.* All of this holds for U(1), where there is no gap at weak coupling. It is a tool for small coupling.

## 8. Test cases and checks

| Check | Result |
|---|---|
| bridge.py (Lemmas 1 and 2) | formula for E[tau given phi] against the series: 2e-7; middle of the bridge against direct integration: 1e-9; 1 - E z <= tau/2 CERTIFIED on [1/4, 2] (5944 boxes); planted 0.36 refused |
| check.py 3: Theorem 1 in a finite model (quaternion group, traces, 900 potentials) | largest quotient 0.834 (bound 1); planted: map that does not preserve the measure 3.9, slice factors changing in time 9.1, both refused |
| 2D SU(2), exact | log E = 7.965 against 8.000 (b = 400, 16 plaquettes); planted 0.9 of the bound refused. P(angle >= 0.25) at b = 400: 0.000, 0.099, 0.663, 0.938, 0.989, 0.996 for j = 0 to 5, Haar 0.997 |
| U(1), two steps | block angle = linear flux to 3e-17: no Q, no R, no memory; uniform in j as in ENERGY.md |
| check.py 1: Lemma 3 with separate blocking code, 8^4 | quotients 0.067 and 0.046; without R and with R/500 refused |
| check.py 2, second_order.py | section 5 |
| certificate.py | all rows OK; planted and refused: b = 9000 at 0.06 and 4200 at 0.12 (one step), 110000 at 0.06 and 700000 at 0.01 (two steps) |

*Weak points, in order.* (1) Theorem 1: the triangular order of the bridge integration and the Jensen step should be read first. (2) The factor e^(12 b k m/n): the bounds are for tori long in all four directions, or for limits of them. (3) Lemma 3 is a recursion executed in double precision with safety factors 1 + 10^(-9) per sub-step; it is not in ball arithmetic, and a second program for R does not exist. (4) R is far from sharp (0.05). (5) The error formula across the plane is taken from ENERGY.md, Lemma 1 (refereed). (6) Theorem 2 is for the Hamiltonian lattice theory. (7) The integrals of section 5 are sampled; the increments have errors of 0.02 to 0.12. (8) Section 6, (I2) and the sentence after (M) are sketches. (9) One author for all programs. (10) An early version of the certificate used the bridge bound only up to angle 0.1 and the concentration b in place of b - nu; both were corrected before the final run; the values q moved by at most 4 per cent. The row (three steps, 0.25) was first tried at b = 1600000, failed (q = 5.5 x 10^(-4)) and was raised to 2000000.

*Related work.* Bounds of generating functions of plaquette fields: P. A. Faria da Veiga and M. O'Carroll, arXiv:2005.00899, 2205.07376 (U(N), named by referee1 of ENERGY.md, not read here). The splitting into forward and backward martingales of a reversible diffusion (Lyons and Zheng) gives the same constant as Theorem 2 (a).

## 9. Next attacks

1. (M) at the finest scale by conditional expectations: given everything else, a link has a Fisher law centred at its staples. For x = U_1 - U_0, x' = U_2 - U_1 (free theory, 4D) the mean of [x, x'] over U_1 is (2/3)[S - U_0, U_2 - S], S = mean of the four spatial staples: the commutator moves to smoother fields, and each move costs only second order in eps by the exponential moment of the Fisher law (staples of size about 6b). Iterate until the scale is coarse enough for absolute values. Needed: control of the non-linear staples, uniformly.
2. Averaged frames in the slice in Lemma 3 (free by Theorem 1 if ordered triangularly): S_j from 16^j to 4^j, first gain at two steps (145000 should fall, amount not estimated).
3. Theorem 2 (b) in discrete time.
4. Ball arithmetic and a second program for R.

## 10. Files
cell.py (recursion for R, Chernoff bound), certificate.py/.log with table.json (argument 1: one step; 2: two and three steps; 3: sets; 4: planted), bridge.py/.log, second_order.py/.log, check.py/.log (arguments 1, 2, 3). Python with numpy, scipy, python-flint. Nothing running, nothing committed.

## Revision 1 (23 Dec 2026, coordinator, after ../effective-action/referee1/REPORT_FRAMES.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own programs): no error in Theorem 1 (order of integration, Jensen, unitarity, the factor 1 - 2.04/b, field-dependent frames) and Theorem 2; the recursion and b = 12000, 145000, 2700000 are confirmed for all six planes; (D) holds in the stated range. Corrections:
1. **Section 7, factor 6 missing.** The rows 60000, 470000, 9200000 (0.01^|Y|) are for sets of block plaquettes. For sets of blocks with at least one bad plaquette out of six, b must be about 78000, 590000 and 1.2 x 10^7.
2. **Size of the torus.** The factor e^(12 b k m/n) in Theorem 1 needs sides far above 6 x 10^5 to 5 x 10^8. The referee gives a replacement that needs about 10^4 to 4 x 10^5; its proof has had no second reader. "Exactly the constant" (section 0) is too strong.
3. "Linear, not convergent" for the accumulation is not proved; the increments of about 0.1 per step are confirmed for 1 to 4 steps. The step-count estimate of section 6 disagrees with the table of this document by a factor of about 30 and is withdrawn.
