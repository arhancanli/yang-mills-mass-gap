# EFFECTIVE: the action after one midpoint sub-step, with explicit caps, and the six couplings

Lane explicit-step/effective-action, 22 Dec 2026. Continues ../kernel/KERNEL.md (with its Revision 1) and referee1/REPORT.md; same notation: S = sum over plaquettes of (1 - Re U_p), action b S, V = block field, u = fluctuation, t = angle of u, c_p = |1 - V_p| = 2 sin(angle/2). First sub-step: direction 0 is blocked; "m-links" are the block links in directions 1, 2, 3, "e-links" those in direction 0.
PROVED = full argument here, **NOT REFEREED**. CERTIFIED = finite part in ball or exact integer arithmetic. CHECKED = floating point. ESTIMATE, ARGUMENT, OPEN as marked. No novelty is claimed.
**No mass gap, no complete repeated step, and no threshold for one. The caps hold where the block field is regular everywhere; they are 2000 to 20000 times larger than the one-loop terms they bound.**

## 0. Answers

1. **Effective action after the first sub-step (task 1). PROVED, constants CERTIFIED.** If every block plaquette has c_p <= delta = 0.005 and the fluctuation is integrated over t <= r = 0.04, then for every b >= 50000 and every torus with block sides above 24
   A_reg(V) = c_0 per link + b S_cl(V) + Gamma(V),  S_cl(V) = min over u of S(V,u),
   first derivatives of Gamma at most 111 (m-links) and 69 (e-links), second derivatives at most E2 e^(-0.2 d), d = distance in block units, E2 = 4.9 x 10^4 to 1.2 x 10^5 at b = 10^5. Without the decay factor the cap for two m-links is 1.03 x 10^4, that is **1 per cent of the action at b = 10^5 and 0.1 per cent at 10^6**. Gamma is of order b^0. As b grows it tends to the one-loop term.
2. **Irregular links.** The exact action is A = A_reg + log P_V(all t <= r). The first derivative of the last term is at most 1.7 x 10^5 b sum_l P_V(t_l > r) e^(-0.2 d) (PROVED), and the mean of P_V(t_l > r) is below 10^(-52) at b = 40000. Lost: a bound for each single V, second derivatives of this term, and everything near an irregular block plaquette.
3. **Block action (task 2).** Plaquette terms with coefficients (b + 0.042)/2 for the planes (0,m) and 2 (b - 0.469) for the planes (m,n), up to a remainder that vanishes as b grows; the irrelevant part has the cap of item 1.
4. **The six couplings (task 3): the anisotropy of KERNEL.md does not exist in the exact step. CHECKED.** With the whole chain of four sub-steps integrated exactly (45 variables, no replacement action) the one-loop shift is **-0.7071 for all six orientations** (spread below 10^(-4)). The values -0.91 to -1.06 came from replacing the action after each sub-step by a weighted Wilson form. A plaquette coefficient that depends on the orientation is marginal, but the exact step does not generate it at one loop. A class of actions that forgets the irrelevant terms generates it falsely, 0.15 per step, and it adds up.
5. **Convexity in the second sub-step (task 4): yes, PROVED, constants CERTIFIED.** The flat constant 4 becomes 2 for links in the direction blocked first and 8 for the others, and the convex region becomes smaller: at delta = 0.005 and angles <= 0.003 the constants are 1.23 and 1.64, at angles <= 0.005 they are 0.79 and 1.07. The two sub-steps together have a log-Sobolev constant 4 + 0.71 b and 4 + 0.44 b there.
6. **Limits.** U(1) has all these statements too. Nothing here is a source of a gap.

## 1. Intuition

- *Why Gamma has order b^0.* The fluctuations have size b^(-1/2). The value of b S at the minimiser is of order b, the logarithm of a Gaussian integral of order 1. Every term that would be of order b^(1/2) is odd in the fluctuation.
- *Which hypothesis does the work.* The pair of copies: S contains (V u)_p and (V u^(-1))_p with the same weight, so this part of S is **exactly even** in log u for every V. Only the plaquettes (0,m) between the pairs push the fluctuation away from 0, with a force of at most 2 delta.
- *Why the couplings stay equal.* The order of the directions enters the block field only through commutators of plaquettes. Such a change of variable moves only irrelevant terms.
- *Extremal case and size.* The largest contribution to the cap is the covariance of two quadratic terms. The bound adds all entries with the same sign; the true sum has colour signs and cancels.
- *Units.* b and all shifts have no dimension in 4D. In 2D the shift is a number times 1/b relative to b as well, but b itself is halved in every sub-step.
- *Limits.* V = 1: all first derivatives vanish. U(1): no charged loop, no measure term.

## 2. Setting

**Lemma 1 (parity). PROVED.** Write u_l = exp(xi_l). S = S_even + S_odd, where S_odd contains only the odd parts of the plaquettes (0,m); pins and pairs of copies are even in xi. S(V,1) = sum over planes (0,m) of s_p(V) + 2 sum over planes (m,n) of s_p(V). |grad S(V,1)| <= 2 delta at each link.
Proof. xi -> -xi exchanges the two copies and leaves Re u^2 fixed. At u = 1 the odd plaquette (0,m) is the block plaquette; each link lies in two of them and |Vec V_p| <= c_p. QED

Coordinates: xi in the product B of the balls |xi_l| <= r in R^3. The law has density e^(-Phi), Phi = b S + sum U(xi_l), U = -2 log cos t - 2 log(sin t/t), convex, |grad U| <= 2.7 t. n_p-fold derivatives of e^xi have norm <= e^t.
**Lemma 2 (convexity in xi). PROVED.** With X = delta + 4r, X_o = delta + 2r: Hess S >= Lambda = 4 cos 2r - 8(X + X^2/2) - X_o^2 - (2r/3)(8X + 2X_o) on B. (2.51 at delta = 0.005, r = 0.04.)
Proof. KERNEL.md, Theorem 2, plus the acceleration of the curve exp(xi + s zeta) in the group, at most (2/3) t |zeta|^2, times the gradient of the plaquettes other than the pins, at most 8X + 2X_o. The pins are treated directly: 1 - cos 2|xi| has Hessian >= 4 cos 2t. QED
Hence Var f <= E|grad f|^2/(b Lambda) (Brascamp-Lieb on a convex set), and, with weights as in KERNEL.md, Theorem 3 (ii), the same with factor e^(-m d) and Lambda_m = Lambda - 26(cosh m - 1).

## 3. The minimiser and the inverse Hessian in the maximum norm

**Flat resolvent. CERTIFIED (flat.py, exact integers).** H_0 = Hessian at V = 1, u = 1 on Z^4. Sum over l of |H_0^(-1)(l,l_0)| <= 0.7062; with weight e^(m d): 0.874, 1.12, 1.51, 2.21, 4.11 for m = 0.1, 0.2, 0.3, 0.4, 0.5. (Weighted row sums by exponential weights alone lose a factor of about 50; this is why Theorem 4 of KERNEL.md needed sin(angle) < 0.0008.)
**Theorem 2. PROVED, constants CERTIFIED.** Let c_p <= delta for all block plaquettes, r = 0.04, torus sides > 24. Then S(V,.) has exactly one critical point xi* in B, it is the minimum, and
| delta | \|xi*\| <= | \|H*^(-1)\| in the maximum norm <= |
|---|---|---|
| 0.001 | 1.48 delta | 0.737 |
| 0.002 | 1.55 delta | 0.771 |
| 0.005 | 1.82 delta | 0.908 |
| 0.009 (r = 0.05) | 2.94 delta | 1.47 |
The free value is 1/4 of the flux, so 1.4 to 2.9 is what absolute values cost.
Proof. Transport colour vectors from the site of l_0 along a comb path (order 0, 2, 3, 1). G_V(l,l_0) = H_0^(-1)(l,l_0) x transport (cut off at distance 11). An entry of H_V(xi = 0) between two letters of a loop is a rotation along the loop up to c_p; comparing with the comb paths costs 2 delta x (area swept). Summed exactly over all loops: the column sums of |H_V(0) G_V - 1| are at most 40.93 delta + 10 x 0.7062 x delta^2/2. For xi different from 0: the copies are even, so their Hessian changes by at most 256 e^(4t) |xi|^2 per row; an odd plaquette with trivial holonomy is even too, so it changes by 8 e^(4t)|xi|^2 + 8 e^(2t) delta |xi|; pins by 8|xi|^2. Call the total kappa(|xi|). The map xi -> xi - G_V^T grad S(V,xi) has derivative of norm <= kappa and moves 0 by at most 2 x 0.7062 delta; if this is <= (1 - kappa(x_0)) x_0, Banach's theorem gives a zero of G_V^T grad S with |xi*| <= x_0, and G_V^T is invertible. Uniqueness in B: Lemma 2. |H*^(-1)| <= 0.7062/(1 - kappa). QED
*When it applies.* A block plaquette depends on at most 6 fine ones (two copies and four pins, or one odd plaquette and two pins). If these have c <= delta/2.02, the block plaquette has c_p <= delta (Lemma 1 of KERNEL.md along u^s, or the triangle inequality). So by Theorem A of energy-bound/ENERGY.md (quoted) a given block plaquette has c_p > 0.005 with probability below 0.01 from b = 3.7 x 10^6. This concerns one plaquette; the theorem asks for all of them. The bounds themselves hold from b = 50000 for the fields that satisfy the hypothesis.

## 4. The caps

A_reg(V) = -log of the integral over B; S_cl(V) = S(V,xi*(V)); Gamma = A_reg - b S_cl - c_0 x (number of links), c_0 = (3/2) log(b/2 pi) - log(4/pi^2). D_j = derivative along a unit vector at the block link j.
**Theorem 3. PROVED, constants CERTIFIED (caps.py).** Let c_p <= delta on the whole block lattice, r = 0.04, b >= b_1, torus sides > 24. Then |D_j Gamma| <= E1 and |D_j D_k Gamma| <= E2 e^(-0.2 d(j,k)), with
| delta | b_1 | E1: m, e | E2 without decay factor: (m,m), (m,e), (e,e) | E2 with e^(-0.2 d) | E2(m,m)/(10 b) |
|---|---|---|---|---|---|
| 0.005 | 50000 | 111, 69 | 12600, 13700, 20000 | 6.2, 9.1, 16.5 x 10^4 | 2.5 % |
| 0.005 | 10^5 | 110, 66 | 10300, 9620, 13100 | 4.9, 6.5, 11.4 x 10^4 | 1.0 % |
| 0.005 | 10^6 | 107, 60 | 9070, 7800, 10500 | 3.9, 4.7, 8.0 x 10^4 | 0.1 % |
| 0.002 | 10^5 | 94, 35 | 5200, 4800, 7100 | 1.7, 1.9, 3.4 x 10^4 | 0.5 % |
| 0.0005 | 10^8 | 88, 19 | 3290, 2610, 5000 | 0.9, 0.9, 1.9 x 10^4 | 3 x 10^(-6) |
(10 b = second derivative of b S(V,1) at V = 1 and one m-link: two plaquettes with weight 1, four with weight 2. For b S_cl it is 9.81 b, for an e-link 4.25 b, CHECKED.)
The classical part is local by itself: |D_j D_k S_cl| <= 11 e^(-0.2 d) for links without a common plaquette.
Proof. Notation: eta = xi - xi*, f_j = D_j S, g_j = grad f_j(xi*), alpha_j = H*^(-1) g_j, a_j = alpha_j/b, M_1 = sup_l |E eta_l|, M_2 = sup_l E|eta_l|^2.
(0) *Identities.* D_j A_reg = b E f_j; D_j S_cl = f_j(xi*); D_j D_k A_reg = b E f_jk - b^2 Cov(f_j,f_k); D_j D_k S_cl = f_jk(xi*) - g_j . H*^(-1) g_k. For a constant vector field a: E(F a.grad Phi) = E(a.grad F) - boundary term, and the boundary term is at most |a|_1 sup|F| phi, phi = largest flux of the law through a sphere |xi_l| = r.
(1) *Boundary.* With the radial field that is 0 for t <= 0.8 r and 1 at t = r: phi <= (7.5/r + b (4r + 2X_o + 8X)) P(t_l >= 0.8 r), and Gaussian concentration with constant b Lambda bounds the probability. (10^(-4) at b = 50000, 10^(-15) at 10^5.)
(2) *Moments.* Lemma 2 gives M_2 <= 3/(b Lambda) + M_1^2 and E|eta_l|^4 <= M_2^2 + 4 M_2/(b Lambda). Put F = 1 in (0) and expand grad S around xi*: b H* E eta = -b E(second and third order) - E grad U - boundary. By parity the second-order tensor at xi* has row sums N_3 <= 544 e^(4r)|xi*| + 8 e^(2r) delta, the third-order one N_4 = 544 e^(4r). This is an inequality M_1 <= F(M_1) with F convex and increasing; for b -> infinity in a fixed volume M_1 -> 0, M_1 is continuous in b, and F decreases in b, so M_1 stays below the smaller fixed point for all b >= b_1. Result: b M_1 <= 4.25, b M_2 <= 1.2.
(3) *First derivative.* b E(f_j - f_j(xi*)) <= b |g_j|_1 M_1 + (b/2) n_2 M_2, n_2 = sum of the entries of f_j'' <= 136 e^(2r) (m) or 24 e^(2r) (e); |g_j|_1 <= 4 e^r + 128 e^(2r)|xi*| (parity) or 12 e^r.
(4) *Second derivative.* Put r_j = f_j - a_j . grad Phi. Using (0) twice,
   Cov(f_j,f_k) = E(a_j.grad f_k) + E(a_k.grad r_j) + Cov(r_j,r_k) + boundary.
The first term is g_j.H*^(-1)g_k/b plus terms with M_1 and M_2. At xi* the gradient of r_j vanishes up to the U-term, so the second term again contains only M_1 and M_2, and |Cov(r_j,r_k)| <= (E|grad r_j|^2 E|grad r_k|^2)^(1/2)/(b Lambda) = O(b^(-2)). Multiplied by b^2 everything left over is O(1). The entries |alpha_j|_inf are bounded by |g_j|_2/Lambda. Weights: each local tensor moves by at most 1, so the same estimate holds with e^(0.2 d) if the weighted norm 1.12 of H_0^(-1), Lambda_m, and one factor e^(0.2) per tensor are used. QED

**Theorem 3' (limit). PROVED for each finite volume.** As b -> infinity, Gamma(V) -> Gamma_1(V) = (1/2) log det H*(V) + sum U(xi*_l), with two derivatives. Gamma_1 obeys the same caps. The rate b^(-1/2) uniform in the volume follows from one more use of (0), constant not evaluated (sketch only).

**Flat field: marginal and irrelevant part. PROVED.** At V = 1 the quadratic form Pi(p) of Gamma (color-diagonal by symmetry) is transverse, because A_reg is gauge invariant and V = 1 is critical, and it is symmetric under the reflections of the axes. With the decay e^(-0.2 d), uniform in the volume, it has four finite moments (limit of large tori, along a subsequence), so
   Pi(p) = sum over m < n of beta_mn |p_m A_n - p_n A_m|^2 + R(p), |R(p)| <= C |p|^4 |A|^2, beta_mn = -(1/2) sum_y y_n^2 Pi_mm(y).
(Second order in p: reflections leave Pi_mm = sum c_mr p_r^2, Pi_mn = d_mn p_m p_n, and transversality forces c_mm = 0, c_mn = -d_mn.) So the block action near flat fields is one coefficient per orientation plus a part that is irrelevant, with a cap of order b^0. Bounds of beta and C by the caps are finite but useless in size (the moments of e^(-0.2 d) are of order 10^5 and more).

**One loop against the caps.**
| | planes (0,m) | planes (m,n) | status |
|---|---|---|---|
| classical coefficient, p -> 0 | b/2 | 2b | PROVED (KERNEL.md, Theorem 6) |
| one-loop shift, p -> 0 | +0.021 | -0.938 | CHECKED twice: oneloop.log and oneloop_exact.log |
| part of the shift depending on p | up to 0.15 | up to 0.05 | CHECKED (oneloop.log) |

| second derivative at one link, V = 1 | one-loop term (check.py, 4^4 blocks) | cap at delta = 0.005, b = 10^5 |
|---|---|---|
| m-link | -4.61 | 10300 |
| e-link | -0.67 | 13100 |
The caps have the right power of b and are 2000 and 20000 times too large: a factor of about 3 comes from delta, the rest from absolute values in the covariance of two quadratic terms and in the third-order terms, where the true sums cancel by colour.

## 5. Irregular links

**Theorem 4. PROVED, given Theorem A of energy-bound/ENERGY.md for the numbers.** Let c_p <= delta everywhere, r = 0.04. Then |D_j log P_V(all t <= r)| <= C b sum over l of P_V(t_l > r) e^(-0.2 d(l,j)), C = 1.7 x 10^5. The average over V of P_V(t_l > r) restricted to such V is at most P(t_l > r) <= 10^(-52) at b = 40000 and 10^(-134) at 10^5.
Proof. The derivative is b (E_V f_j - E_reg f_j). Condition on the set I of links with t > r and on all u at I and at its neighbours; the remaining links keep Lambda, because all their neighbours have t <= r. Replacing the frozen values by regular ones along a linear path of potentials changes E f_j by the integral of a covariance with a gradient supported next to I, of size at most 20 b per link, and Theorem 3 (ii) of KERNEL.md gives the decay. Each irregular link has at most 27^2 links within two steps; |grad f_j|_2 <= 12.3. If a letter of f_j is itself frozen the change is at most 20. QED
**What is lost.** (a) P_V(t_l > r) is small on average over V, not for each V. A bound for each regular V needs a comparison of energies in a neighbourhood without an error per site: neighbours at the edge of their balls can push a link out, and the exponential moment needed for them is just above what Lambda allows. OPEN. (b) Second derivatives of log P_V need the mixing of the irregular set. OPEN. (c) V with an irregular plaquette: Theorem 3 holds with the links near it frozen, for derivatives at distance, not near it.

## 6. The six couplings

**Exact one-loop step. CHECKED (nested.py, oneloop_exact.py).** All sub-steps are integrated at once from the Wilson action: a fine link is a product V u^(4) ... u^(1), 45 variables per block for one step, 765 for two. Second order in an abelian plane wave, loop momenta summed over the Brillouin zone, value at p = 0 subtracted.
| after sub-steps | variables | shift divided by the classical coefficient, planes 01, 02, 03, 12, 13, 23 (p = pi/6) |
|---|---|---|
| 1 | 3 | 0.032, 0.032, 0.032, -0.466, -0.466, -0.466 |
| 2 | 9 | 0.317, -0.475, -0.475, -0.474, -0.474, -0.745 |
| 3 | 21 | -0.355, -0.356, -0.764, -0.355, -0.763, -0.763 |
| 4 | 45 | -0.719, -0.720, -0.720, -0.719, -0.719, -0.719 |
After each sub-step planes of the same shape have the same shift, whatever the order. For the complete step, p -> 0 from p = pi/8 and pi/12 (8 blocks across): **-0.7071, -0.7071, -0.7071, -0.7071, -0.7071, -0.7071** (eight choices of polarisation and momentum, all between -0.70706 and -0.70709). The order (2,0,3,1) gives the same numbers at finite p with the axes renamed, as it must.
KERNEL.md has -1.0029, -1.0577, -1.0577, -0.9749, -0.9749, -0.9062 because sub-steps 2 to 4 used the weighted Wilson form W_a. Only sub-step 1 of that table is the true one. **So the mean -1.0 and the spread 0.15 are both errors of the replacement, and the eighth missing ingredient is absent at one loop.**

**Two complete steps (765 variables, CHECKED on small momentum grids).**
| p | planes 01, 02, 03, 12, 13, 23 after two steps | after one step, same grid |
|---|---|---|
| pi/4, 4 blocks across | -1.1424, -1.1433, -1.1440, -1.1409, -1.1416, -1.1400 | -0.7903, -0.7912, -0.7917, -0.7900, -0.7906, -0.7898 |
| pi/8, 4 blocks across | plane 23: -1.0366 | -0.7262 |
The spread 0.004 has the size of the one after one step on the same grid (0.002), which goes to zero with p; p -> 0 was not reached for the spread after two steps. The second step contributes -0.350 at p = pi/4, -0.310 at pi/8, linearly extrapolated about -0.30 (ESTIMATE; finite-size effects of about 0.005). The first step exceeds the continuum value -11 log 2/(3 pi^2) = -0.2575 by 0.45, the second by about 0.04. This fits an approach by lattice corrections; the value -0.2575 itself is not reached here.

**Response to an anisotropy (ESTIMATE, smallest grid).** Give the planes the starting coefficients b(1 + eps_mn). In the second step the shift changes by -0.31 eps for a change of the lattice spacings (01 up, 23 down) and by -0.50 eps for the other type (01 and 23 up, 02 and 13 down), while the isotropic shift there is -0.32. So the first type keeps eps, as it must, and the second loses about 0.18 eps/b per step: eps falls like a power of b, about b^0.6, on the way to small b. No anisotropy grows relative to b at one loop.

**Why (ARGUMENT, not a proof).** Two orders of the directions give block fields V and V' = V exp(w), where w is gauge covariant and local. Its linear part vanishes, since the linear theory is the plain average over 2^4. So w starts with commutators of plaquettes, of dimension 4 or more. Changing variables from V to V' changes the action by w times the equation of motion, of dimension 7 or more, and by a Jacobian. The first cannot change a plaquette coefficient; that the Jacobian does not is what the numbers show.

**Marginal, and does it accumulate?**
- *Marginal: yes.* Classically a coefficient per orientation is reproduced exactly by a complete step (constant flux F: 16 plaquettes with flux F/4). Three of the five anisotropies are changes of the lattice spacings in the four directions, two are not. Nothing shrinks them by a power of 2.
- *Exact step: no source at one loop* in the first step (below 10^(-4)) and none seen in the second (below 0.004 at p = pi/4). Later steps were not computed; the argument above is the same for them.
- *Class that forgets the irrelevant terms after each sub-step:* false source of 0.15 per step in every step, always with the same sign if the order is fixed: 1.5 after 10 steps, 15 after 100. The mean is wrong as well (-0.996 against -0.707), so b itself is carried with an error of 0.29 in the first step.

**The three cures.**
| cure | Theorem 1, reflection positivity | effect |
|---|---|---|
| average over the 24 orders | conditionally on the order yes; a mixture of reflection positive measures is reflection positive; Z is preserved | the logarithm of the mixture is **not local**: the order is one global variable and the 24 actions differ by a sum over all sites. Not usable |
| change the order from step to step | yes, at every step | in the forgetful class: up to 6 distinct orders leave a sum of at least 0.069; the 12 even orders balance all planes exactly (orders.py), so the anisotropy stays bounded (at most 12 x 0.09). The mean stays wrong |
| anisotropic starting couplings | yes (weights) | cancels a false source by changing the theory: different couplings are different lattice spacings. Wrong for the exact step |
**What cures it is to keep the classical action exactly.** Carry b S_cl (defined by the chain of minimisations, no truncation) and one number b, and put only Gamma minus its plaquette part into the cap. Theorem 1 and reflection positivity are untouched, because nothing is replaced. If a truncation is needed, use the 12 even orders in turn.

**An exact symmetry that survives. PROVED.** For any orders in any number n of steps, Z'(T_0,T_1,T_2,T_3) = Z(2^n T_0,...,2^n T_3), so the block partition function is symmetric under permutations of the four sides although the block action is not. Proof: KERNEL.md, Proposition 2 (a), and the symmetry of the Wilson action. QED Couplings b_mn that drift apart by more than a constant would change the box partition functions at order one. This is the statement that can control the couplings beyond one loop.

**To be proved beyond one loop.** (1) |beta_mn - beta_kl| <= C uniformly in the number of steps, from the exact symmetry: needs Z' of a box as a function of the six coefficients up to o(1), so a cap that is summable over the box, not only per link. (2) The one-loop isotropy itself for all p -> 0 (the Jacobian above). (3) Theorem 3 with b S_cl replaced by the classical action after n steps: convexity and parity must be found again, see section 7. (4) The large fields.

## 7. The second sub-step

**Theorem 5. PROVED, constants CERTIFIED (second.py).** Direction 0 is blocked first, direction 1 second. Let A^(1)(V) be the action after the first sub-step with the fluctuation integrated over t <= r_1. Write V = W w and V' = W w^(-1) for the pairs in direction 1. If all plaquettes of W have c_p <= delta and the angles of w are at most r_2, then for every b > 0 and every volume
   Hess_w (A^(1) - log density of w) + Ricci >= 4 + b D,  D = D_0 on links of direction 0, D_2 on links of directions 2, 3:
| delta | r_1 = r_2 | D_0 | D_2 | joint constant g |
|---|---|---|---|---|
| 0 | 0 | 2 | 8 | 1.17 |
| 0.001 | 0.001 | 1.75 | 2.84 | 1.03 |
| 0.005 | 0.003 | 1.23 | 1.64 | 0.71 |
| 0.005 | 0.005 | 0.79 | 1.07 | 0.44 |
| 0.01 | 0.005 | 0.61 | 1.27 | 0.34 |
| 0.01 | 0.006 | 0.31 | 1.08 | 0.17 |
(D_0 was maximised; D_2 can be raised at its cost.) The joint law of both fluctuations on the product of balls has log-Sobolev constant 4 + b g and covariances that decay exponentially.
Proof. *Convexity passes through integration.* The second derivative of A^(1) along a geodesic is E Phi'' - Var(Phi'), and Var(Phi') <= E grad Phi' . (Ric + Hess Phi)^(-1) grad Phi' on the convex product region. So Hess A^(1)[Y,Y] >= b E inf over X of S''[(Y,X)], and it is enough to bound the joint second derivative of the Wilson action at each point.
*One loop.* S_p'' = cos(theta)|sigma|^2 + 2 v . sum_(a<b) X_a x X_b, sigma = sum of the transported velocities. For four letters split X_a = sigma/4 + rest: the part without sigma is at most |v| sum |X_a|^2, the mixed part at most sqrt5 |v||sigma||X|. So S_p'' >= (cos theta - h)|sigma|^2 - (|v| + 5 v^2/(4h)) sum |X_a|^2 for each h > 0. A fine link V u has velocity X + Ad(u^(-1)) Y and one more term 2 v.(Y x X).
*Links of directions 2, 3.* The two copies of the plaquette (1,m) between the pair have flux -2Y + G and -2Y - G up to rotations by the angles of u and w; the sum of the two squares is at least 8|Y|^2 minus these errors. *Links of direction 0.* The odd plaquette (0,1) between the pair has flux 2Y + a + b with a, b the velocities of two first-step links, whose pins give 2|a|^2 + 2|b|^2 as their share; the infimum is 4|Y|^2/(1 + 1) = 2|Y|^2. All other loops are bounded below by their losses: an m-link of the first step lies in 8 copies and 2 odd plaquettes; a w-link of direction 2 or 3 in twice as many; a w-link of direction 0 in 12 odd plaquettes. The four parameters h, h', tau, tau' are chosen by a search and the result is evaluated in ball arithmetic. QED
*Comparison with D = 4 - 4 sqrt h - h.* The pointwise star bound does not carry over literally, since after the first integration D contains an average over the first fluctuation; what survives is a bound on a product region with the constants above. The losses are linear in the angles, as before.
CHECKED: flat values 2.0000 and 8.0000 after integrating the first links; on random fields at the edge of the region the true Hessian minus the bound is at least 0.76 (12 fields each, 432 variables).
*When typical links are inside.* P(t > 0.005) < 0.01 needs b of about 2 x 10^5 for the first links by the tail bound for single plaquettes; delta = 0.005 needs 3.7 x 10^6 as in section 3.
*Third and fourth sub-steps.* The same method applies (flat values 4 and 8, KERNEL.md, Theorem 6), constants not evaluated. Because every step is a marginal of one joint convex law, no information is lost by iterating; but the losses add up over the letters, so the region shrinks with the number of sub-steps. After several steps the region would have to shrink with every step. **This is the obstacle to a repeated step: convexity must be taken from the action b S_cl of the previous step and not from the original fine plaquettes.** OPEN.

## 8. Controls

- **2D SU(2), one sub-step, constant block flux theta. CHECKED (control.py).** Midpoint blocking in 2D gives a chain that a transfer matrix solves without any cut: the exact action minus 2b(1 - cos(theta/2)) agrees with the one-loop formula log((A + sqrt(A^2-4))/2) + (1/2) log cos(theta/2) - 2 log cos(theta/4) - (value at 0), A = 2 + 4 cos(theta/2); the remainder times b is constant: 0.0011, 0.0097, 0.028 at theta = 0.2, 0.6, 1.0 for b = 20 to 160. So here the remainder is of order 1/b and tiny. The shift is -1/(4 sqrt 2), and nested.py reproduces it (planted -0.25 refused). (Decimation, not midpoints, gives the exact convolution in 2D.)
- **U(1), Wilson action. CHECKED.** The shift comes from the neutral loop alone: -0.2349 after one complete step, -0.2497 after two, the same for all six planes, tending to -1/4 (the mean plaquette). It converges, so b stops moving, as it must; for the Villain action it is 0. (KERNEL.md, section 8, says zero without this distinction.)
- **SU(2) in 4D:** the shift per step does not converge to zero. This is the only trace of the difference.

## 9. Next attacks

1. A cap in the size of the one-loop term: bound Cov(r_j,r_k) with the matrix H* in place of the scalar Lambda, and keep the colour signs at the flat field; expected gain a factor of 50 to 100.
2. A bound of P_V(t > r) for each regular V (section 5 (a)): two balls r < r', matrix Brascamp-Lieb for the exponential moment.
3. Isotropy at one loop as a proof: compute the Jacobian of V -> V exp(w) to second order.
4. Theorem 5 for sub-steps 3 and 4 with the actual constants, then with b S_cl as the starting action.

## 10. Checks and self-review

| Program | What | Result |
|---|---|---|
| flat.py (1 min) | resolvent in exact integers; transport errors | residual 3 x 10^(-6); planted 0.70 refused |
| caps.py (1 s) | Theorems 2, 3, 4 | RESULT OK; planted refused: delta = 0.012, b = 5000, C = 1.4 x 10^5 |
| check.py (1 min) | Theorem 2 on nonabelian fields, 4^4 blocks; true one-loop second derivatives | \|xi*\| = 0.18 to 0.33 delta, \|H*^(-1)\| = 0.65, all below the bounds |
| second.py (3 s) | Theorem 5, flat gaps, random fields, Hessian against differences | RESULT OK; planted refused: delta = 0.02 with r = 0.015, D_0 = 2.2 |
| oneloop_exact.py A to D (pieces of 1 to 3 min) | section 6 | sub-step 1 agrees with oneloop.log; reflection symmetry of the sum to 10 digits |
| orders.py, control.py (2 min) | orders; controls | RESULT OK |

Weak points, in order: (a) Theorem 3, step (4): the bookkeeping of the sums; no second program evaluates the caps. (b) Theorem 2: the area count of the comb transports. (c) The hypothesis "every block plaquette regular" is needed in the whole volume; the version with distant irregular plaquettes is only indicated. (d) The caps are far from the true size. (e) Section 6: floating point, abelian background, second order; two complete steps on small momentum grids only. (f) Theorem A of ENERGY.md is quoted and is itself with a referee. (g) All programs have one author.

## 11. Files
nested.py (shared code), flat.py, caps.py, check.py, second.py, oneloop_exact.py, orders.py, control.py, each with its log. Python with numpy, scipy, python-flint.

## Revision 1 (23 Dec 2026, coordinator, after referee1/REPORT_EFFECTIVE.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own programs): no error in Theorems 2, 4 and 5; the constants 1.23/1.64 and 0.79/1.07 are reproduced and a search over 338 fields found no violation. The six one-loop couplings do not split (first complete step from the Wilson action): confirmed. Corrections:
1. **Theorem 3, decay e^(-0.2 d): the proof has a gap.** The boundary term from integration by parts has no decay as written; the stated cap does not follow beyond distance 18 at b = 50000 and beyond 146 at b = 10^5. The referee's repair (radial field from 0.9 r, plus a covariance bound) keeps every entry of the table; it has had no second reader. The caps without decay and the first derivatives are confirmed.
2. The one-loop values labelled "p -> 0" (+0.021, -0.938) are values at p = pi/4; the limits are +0.0215 and -0.9286. The replacement error of the first step is 0.26, not 0.29.
3. "CERTIFIED" is too strong for the double-precision sums in flat.py.
