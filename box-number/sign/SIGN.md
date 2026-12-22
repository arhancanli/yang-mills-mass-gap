# SIGN: does the smaller torus have the larger mean plaquette?

Lane box-number/sign, 23 Dec 2026. Follows ../BOXNUMBER.md section 5 (estimate (E)) and ../../routes-v2/ROUTES2.md section 3.1. SU(2), four dimensions, weight exp(b sum tr U_p/2), V = n^4, u_b(n) = mean of tr U_p/2 on the torus n^4, u_b(oo) its limit; F, Phi, X, h, P, D, Theorem 1 as in BOXNUMBER.
PROVED = full argument here, **NOT REFEREED**. QUOTED = theorem or result of others. CHECKED = floating point or Monte Carlo, one program, one author. MODEL, FORMAL, OPEN as marked. No novelty is claimed. **(E) is not proved. The box number is not proved bounded. No mass gap.**

## 0. Verdict

1. **The missing inequality gets weaker and exact.** It is enough to compare the torus with infinite volume instead of the torus 2n: (E') in section 5. In summed form it is equivalent to a bounded box number (Theorem 2, PROVED on the lattice).
2. **Weak coupling: the sign is right at every fixed n** (Theorem 1, PROVED): b dD/db -> 45/2. The next two orders are positive too: MEASURED against a formula with no free constant at first order. No expansion in 1/b can reach the sizes (E) needs: it ends where the box is of physical size one.
3. **Solvable models: the sign holds in every asymptotically free model tried**, at all sizes where an exact tool exists: O(N) at N = infinity (known), first 1/N correction (CHECKED, uniform in the size), 2D O(3) and O(4) on the infinite cylinder (PROVED from the quoted Bethe equations), 2D gauge theory with heat-kernel action for every compact group (PROVED).
4. **What fixes the sign.** In 2D on the infinite cylinder: positive energy together with boosts (Proposition 4). On the torus one also needs a single vacuum. In 4D the same argument gives only rho >= p, while (E) needs rho >= 3p. No c-theorem or a-theorem gives that.
5. **New filter.** One open spatial plaquette with SU(2) and the Wilson action has the WRONG sign for b >= 4 (CHECKED, exact transfer matrix). So the sign does not follow from the group and the action link by link: a proof must use the closed torus.

## 1. Intuition

- *Why it should be true.* A periodic box adds closed paths and closed surfaces that wind around it. They favour order, so the small torus is a little more ordered: larger mean plaquette. In the N = infinity model this is the whole proof.
- *Second reading.* Phi_b(n) = log Z_n - f n^4 >= 0 is the logarithm of the number of states the box adds to the bulk. The sign says: this number grows when the bare coupling gets weaker at fixed n.
- *Extremal examples.* Photons: P constant along the flow, lattice sign strictly positive. 2D Ising in the ordered phase: the number of states tends to 2 from above, wrong sign.
- *Which hypothesis does the work.* Two separate facts: (i) monotone in b at fixed n, a statement about one lattice; (ii) b+ > b, i.e. the trajectory reaches a larger box through a stronger coupling. (ii) is asymptotic freedom and is supplied by the construction. Only (i) is missing.
- *A correction to the filter in BOXNUMBER section 5.* A theory that is free at large distance violates the trajectory form of (E) through (ii). It need not violate (i): the O(N) model at N = infinity in three dimensions satisfies (i) at every b (ROUTES2, Proposition 4), and yet its box number grows like log n in the ordered phase. So "free at large distance" is not an objection to a proof of (i).
- *Units.* D, P, Phi, b dD/db are numbers. *Limits.* b -> infinity at fixed n (section 2); n -> infinity at fixed b, where the sign says that the decay rate falls with b (section 5).
- *Toolbox.* Laplace asymptotics with a degenerate minimum, 1/N expansion, thermodynamic Bethe ansatz, comparison principle for monotone systems, convexity and positivity of the energy, exact transfer matrices.

## 2. Weak coupling, constant modes included

**Theorem 1. PROVED** (from BOXNUMBER Theorem 3 and one QUOTED theorem). For every n >= 2 there are A_n and eps > 0 with
   **b dD_b(n)/db = 45/2 + 16/(log b + A_n) - 1/(log b + A_2n) + O_n(b^(-eps)).**  Hence u_b(n) > u_b(2n) for all b >= b_0(n).
Proof. Let S = sum (1 - tr U_p/2), real analytic on a compact manifold. Then int e^(-bS) has a complete asymptotic expansion in terms b^(-r) (log b)^k, r rational, which may be differentiated term by term (QUOTED: resolution of singularities; Varchenko, Atiyah). BOXNUMBER Theorem 3 gives the leading term const b^(-(9V-3)/2)(log b + A_n).
So b E_n S = (9V-3)/2 - 1/(log b + A_n) + O(b^(-eps)), and b dD/db = b (E_2n S - 16 E_n S). QED  (45/2 alone needs only convexity of log Z in b.)

*The constant A_n (derived by matching, CHECKED).* The weight is carried by constant fields. Near the 16 central points they are 12 variables with quartic action; away from them they are abelian, with angles t in 4 directions and one-loop weight w_n(t) = prod_p [sum_mu 4 sin^2((p_mu + t_mu/n)/2)]^(-2), which behaves like |t|^(-4) at the centre. Hence the logarithm, and A_n = 4(j_0 + o_n): j_0 = -1.029 from the centre, o_n = finite part of the integral of w_n.

| n | 1 | 2 | 3 | 4 | 6 | 8 |
|---|---|---|---|---|---|---|
| A_n | 5.47 | 0.04 | 2.13 | 4.79 | 7.80 | 8.80 |

Independent check at n = 1: b^3 Z = 0.128, 0.157, 0.186, 0.215, 0.244 at b = 10^2..10^6 against 0.126(3), 0.155(1), 0.185(1), 0.216(4), 0.243(1) measured earlier in ../check_boxnumber.log.
So replacing log b + A_n by log b, as BOXNUMBER did in its remark at n = 2, happens to be right at n = 2 only.

*Second order.* Write b dD/db = (formula of Theorem 1) + C_n/b. By perturbative renormalisability C_n = (45/2)(11/(3 pi^2)) log n + const + o(1) = 8.36 log n + const (MODEL: b is replaced by b_n = b - 0.3715 log n - c). MEASURED, b dD/db:

| n | b | measured | formula without C_n | with running, c = 1.10 |
|---|---|---|---|---|
| 2 | 10, 20, 40, 100 | 30.64(11), 28.16(11), 26.76(12), 25.69(13) | 29.18, 27.64, 26.67, 25.84 | |
| 3 | 10, 20 | 30.7(6), 27.6(5) | 26.0, 25.5 | 30.7, 27.6 (fitted) |
| 3 | 5, 3.5, 2.8 (from ../../routes-v2/sign.log) | 37.6(1.1), 51.6(1.2), 72.0(1.2) | 26.7, 27.1, 27.4 | 38.6, 48.8, 61.9 |

C_2 = 14.6(1.1) and 10.4(2.2), C_3 = 47(6) and 42(10) at b = 10 and 20. **Sign: positive at each order seen, and the second order grows like log n.** So the data of routes-v2 at b >= 3.5 are weak-coupling physics: first order, constant modes and running, with one fitted constant. They say nothing new about large boxes.

*How far can an expansion with a rigorous remainder go?* The sign needs b E_n S to an error below 1 in total, i.e. an error per site below n^(-4).
(a) An expansion with proved error C_k b^(-k) per site reaches n <= c_k b^(k/4). The only bound per site we have, b^(-1/6) for b E_n S up to a logarithm (INDEPENDENCE Theorem 3), needs n >= (b/log b)^(1/3) and would allow n of order b^(1/24): empty range.
(b) The best truncation of the series for the plaquette is expected to leave an error of the size of the condensate, (a Lambda)^4 ~ e^(-10.7 b) (MODEL). That allows n up to a small multiple of e^(2.69 b), which is a box of small PHYSICAL size.
(c) A multiscale expansion, as in the construction, has the same end point for the same reason: b_n must stay large. **(E) starts where this ends.** No order in 1/b helps.

## 3. Models in which the sign can be decided

**Proposition 1 (commuting case). PROVED.** Let Z_n(b) = sum_r m_r lambda_r(b)^n, m_r >= 0, and let the r be ordered so that lambda_r falls and a_r = d log lambda_r/db rises, for every b. Then u(n) = mean of a_r in the weights m_r lambda_r^n is non-increasing in n.
Proof. d/dn of the mean is the covariance of a_r and log lambda_r, which is <= 0 (Chebyshev). QED
*Covers:* 2D gauge theory, heat-kernel action, every compact group, every area (lambda_r = e^(-C_r/b), a_r = C_r/b^2, exponent = number of plaquettes); 2D SU(2) with Wilson action (I_(k+1)(b), ratios increase in b, QUOTED; also CHECKED); rings of O(N) spins. So the sign can fail only because electric and magnetic parts of the energy do not commute.

**First 1/N correction, 2D O(N). CHECKED (bign.py).** log Z = N F_0 + F_1 + O(1/N), F_1 = V log b - (1/2) sum_p log B(p), B = Fourier transform of G(x)^2, G the propagator at the saddle. Read D = (N-1) delta and D(2n) = (N-1)[sigma_0(delta) + sigma_1(delta)/N]. The step delta -> delta' at doubled size is downwards at this order if and only if N > theta(delta).

| m_n n (size/length) | 9.2 | 5.1 | 3.8 | 2.7 | 2.0 | 1.5 | 0.88 | 0.38 | 0.19 |
|---|---|---|---|---|---|---|---|---|---|
| theta, n = 16 | 0.00 | -0.01 | -0.07 | -0.36 | -0.64 | -0.23 | 0.16 | 0.25 | 0.21 |
| theta, n = 128 | 0.00 | -0.01 | -0.07 | -0.36 | -0.62 | -0.21 | 0.17 | 0.29 | 0.30 |

At this order the sign holds for every N > 0.30 in this range, so for all N >= 2, **uniformly in the size and with a limit as n grows.** The way of reading matters: at fixed b the ratio -D_1'/D_0' has maximum 1.1, 1.5, 2.2, 3.0 at n = 4, 16, 64, 256 and keeps growing. That is only the 1/N shift of the length at fixed b, which an expansion at fixed b cannot resum. For b -> infinity, fixed n: D' = (N-1)(3/2)/b, reproduced to 0.3 per cent.

**Proposition 2 (integrable models on the infinite cylinder). PROVED for the equations; that they describe the model is QUOTED.** Let log Y_a = - m_a r cosh(t) + sum_b I_ab phi * log(1 + Y_b) with I_ab >= 0, phi >= 0 even, m_a >= 0, Y the minimal solution (assumed finite), and c(r) = (3/pi^2) r sum_a m_a int cosh(t) log(1+Y_a) dt, so that the ground-state energy is -pi c/(6 R). **Then c(r) is non-increasing: the mean trace has the sign (E) at every size.**
Proof. Take the source nu_a = m_a (x e^t + y e^(-t))/2, x, y > 0. Iteration from Y = 0 is monotone, so the minimal solution falls when x or y grows. A shift of t shows Y^(x,y)(t) = Y_r(t + (1/2) log(x/y)) with r = (xy)^(1/2). Hence G(x,y) = sum m_a int e^t log(1+Y_a^(x,y)) dt = (y/x)^(1/2) g(r), where r g(r) = (pi^2/3) c(r). At x = 1, G falls in y, so y^(1/2) g(y^(1/2)) falls. QED
O(4) (nodes 0; +-1, +-2, ..., mass on node 0) and O(3) (mass node attached to the second magnon) have this form with phi = 1/(2 pi cosh t). CHECKED (tba.py): c falls from 2.57 to 0.003 (O(4)) and 1.75 to 0.002 (O(3)) for r = 0.001 to 8; - r c' agrees with the formula (3/pi^2) r^2 int n_0 (e^t X^- + e^(-t) X^+)/2, all factors positive, within 1.3 x 10^(-5) (24 magnon levels kept, then the constant solution).
The hypothesis that does the work is I >= 0 and phi >= 0: effective attraction. *Not covered:* the torus, which needs all excited levels. There: Monte Carlo at 40 points (ROUTES2 4.2), sizes from about 0.06 to 5 correlation lengths.

**Where the sign fails. CHECKED (filt.py).**

| Model | dP/db |
|---|---|
| one open spatial plaquette, SU(2) Wilson, n = 1 to 16 time steps | positive for b <= 2, **negative for b = 4 to 32** at every n: the lowest gap rises from 3.24 to 3.50 |
| Ising ring in a transverse field, ordered side, b = 1.05 to 1.3 | **negative** for all sizes 8 to 64; dh/db negative from some size on; both positive for b <= 1 |

*Reading of the first row.* tr U/2 is a cosine, softer than a harmonic well, so levels are pulled down at order 1/b and the gaps RISE with b. On the torus the constant modes (45/2) and the running outweigh this in every measurement. With open sides there are no constant modes, and the sign is lost already for one plaquette. Any argument that would also apply to an open box is therefore excluded.

## 4. The structural question: the trace in a finite box

**Decomposition. PROVED.** Phi(n^4) = eta_0 + n eta_1 + n^2 eta_2 + n^3 eta_3, where eta_j(n) >= 0 is log(1 + t) at n time steps, per unit volume of j infinite spatial directions, the other 3 - j sides being n. Proof: F(M,w) = M e(w) + h(M;w) read in one side after the other, M -> infinity (as in BOXNUMBER Theorem 1). And
   d eta_j/db = 6 n^(4-j) x [thermal mean plaquette - ground-state mean plaquette] in the same spatial box.
So (i) follows from four statements of one kind: **heating a spatial box at fixed bare coupling does not lower the mean plaquette.** For j = 3 this is the sign of rho - 3p, the "interaction measure" of lattice thermodynamics; it is positive in the simulations of pure gauge theory known to us (from memory), and "has a sharp peak at the deconfinement temperature" ([arXiv 2207.06753](https://ar5iv.labs.arxiv.org/html/2207.06753), search extract).

*Electric and magnetic form (Hamiltonian limit). PROVED for finite matrices.* H = H_E + H_B, H_E ~ 1/b, H_B ~ b, A = -dH/db = (H_E - H_B)/b. Then <A>_beta - <A>_ground = (1/b) int_beta^oo [Var(H_E) - Var(H_B)] d beta', Var in the Kubo-Mori inner product; the mixed terms cancel. **Sufficient: the electric energy fluctuates at least as much as the magnetic one.** Equality for photons (duality); for the Ising ring the two parts change places when b -> 1/b (up to sectors). So the sign says that SU(2) is on the electric side of its own duality. This names the difficulty and does not remove it.

**Proposition 4 (what positive energy and boosts give). PROVED under two hypotheses.** Let p(l) be the pressure at inverse temperature l in d dimensions, vacuum subtracted. Assume, for a large box of volume L, up to o(L):
(Spec) H - E_0 >= |P_1|;  (Cov) log Tr e^(-B(H - E_0) + y P_1) = L B p((B^2 - y^2)^(1/2)) for |y| < B.  **Then l^2 p(l) is non-increasing, i.e. rho >= p.**
Proof. By (Spec) the left side of (Cov) does not grow under (B,y) -> (B+s, y+s). Put x = B - y, z = B + y: ((x+z)/2 + s) p((x(z+2s))^(1/2)) <= ((x+z)/2) p((xz)^(1/2)). Let x -> 0 with xz = l^2 and z + 2s = k^2 z: k^2 p(kl) <= p(l). QED

*Consequence.* N(R) = R^(d-1) x (R p(R)) is the thermal logarithm of the number of states in a volume R^(d-1), the bulk part of the box number (n^3 eta_3). The ladder, k >= 1:

| Inequality for the thermal state | Growth of N | Source |
|---|---|---|
| rho >= 0 | N(kR) <= k^(d-1) N(R) | positivity alone, now in BOXNUMBER |
| rho >= p | N(kR) <= k^(d-2) N(R) | Proposition 4 |
| rho >= (d-1) p | N(kR) <= N(R) | what (E) needs |

- **In two dimensions the second and third rows coincide:** boosts and positive energy decide the sign on the infinite cylinder, for every theory with (Spec) and (Cov). This also explains Proposition 2, whose proof is the same argument with x and z. The torus can still fail (ordered Ising) through eta_0, a second vacuum.
- **In four dimensions two powers are missing:** R^2 in place of R^3 for the bulk part, if (Cov) is available. For the construction (Cov) at positive temperature is not proved; its texts treat cubic tori along the axes (../../one-observable/OBSERVABLE.md 1.3). It is a statement about restored rotation symmetry, not about a gap.
- **rho >= (d-1) p is not a general law.** CHECKED at N = infinity, 3D O(N) on the ordered side: rho - 2p = -0.013, -0.014, -0.008, -0.001 (in T^3, per component) at stiffness/T = 0.05, 0.1, 0.2, 0.4, while rho - p > 0 throughout. In 4D it fails for a coupling that falls towards large distance (p/T^4 = const - C g^2(T); MODEL).
- *Known inequalities compared.* The c-theorem and the a-theorem compare the two ends of a flow in infinite space, through positive two-point functions or a forward amplitude; they give no sign for a one-point function in a finite box. "Thermal" versions (degrees of freedom at low temperature not above those at high temperature) are conjectures for asymptotically free theories and compare ends only (from memory). A positive trace has been proposed for dense matter, and is reported to be negative at large isospin density ([arXiv 2403.02538](https://arxiv.org/pdf/2403.02538), search extract). Nearest theorem found: for massless bosons without long-range forces and with a weakly coupled completion, the leading corrections T^(2D-4+4k), k > 0, to the pressure are strictly positive ([Cheung and Rosen, arXiv 2606.05136](https://arxiv.org/abs/2606.05136), abstract read, proof not). That is the right sign at the far end of such a flow and excludes the logarithmic case k = 0, as it must.

| Filter | lattice statement (i) | rho >= p | rho >= 3p, i.e. (E) |
|---|---|---|---|
| U(1), photons | holds at large b (45/2) | holds | equality |
| free at large distance | not excluded | not excluded | fails (MODEL) |
| 2D Ising, ordered | **fails** on the torus | holds on the cylinder | same as rho >= p in 2D |
| open plaquette | **fails** | - | - |
| theta = pi, mass gap | does not decide a gap | does not | does not |

## 5. Best theorem, and the exact missing inequality

**Theorem 2 (exact form). PROVED, lattice only.** Let n be even, b < b*, J = 6 n^4 int_b^(b*) [u_b'(n) - u_b'(oo)] db'. Then **P_b(n) <= 17 D_(b*)(n) - 16 J  and  J >= -16 P_b(n/2).**
Proof. d Phi_b(n)/db = 6 n^4 [u_b(n) - u_b(oo)] for almost every b, so J = Phi_(b*)(n) - Phi_b(n). BOXNUMBER Theorem 1: P <= D <= 16 Phi(n), and Phi(2n) <= 16 D(n), so Phi(n) = (D(n) + Phi(2n))/16 <= (17/16) D(n). Therefore P_b(n) <= 16 Phi_b(n) = 16 Phi_(b*)(n) - 16 J <= 17 D_(b*)(n) - 16 J. Second: J >= -Phi_b(n) >= -16 P_b(n/2). QED
*Meaning.* Let b* be such that n is a box of fixed physical size at b*, with D there bounded (for n = R_0/a_N the construction gives this). Then P is bounded at (b,n) if J is bounded below, and J is bounded below if P is bounded at (b,n/2). Nothing is lost. Sizes between two steps of the trajectory are treated in Theorem 3.

> **Missing inequality (E'). OPEN.** There are b_0, C with  6 n^4 int_b^(b*) [u_b'(n) - u_b'(oo)] db' >= -C  for all b >= b_0, all n and b* > b as above.
> Pointwise form: **u_b(n) >= u_b(oo) for b >= b_0: the periodic box does not have a smaller mean plaquette than infinite volume.**

*Relation to (E).* u_b(n) >= u_b(2n) for all n implies u_b(n) >= u_b(oo); the converse is not claimed.

**Theorem 3 ((E') along the construction). PROVED relative to the files used in BOXNUMBER Theorems 5 and 6.** Replace D by Phi_oo(M;h) = lim_N Phi at the bare coupling beta_N(M;h) and size M/a_N, that is sum_k 16^(-k-1) D at the sizes 2^k M and this same coupling, and E(M) by E'(M) = 6 n^4 int_b^(b+) [u(n) - u(oo)] db'. If the negative parts of E' are summable over shells, in the sense of (E), then P_oo is bounded for all sizes.
Proof. Phi = sum_k 16^(-k-1) D(2^k .) since Phi(2^k .)/16^k -> 0. TWO_CUTOFFS A at the sizes 2^k M (their end points differ from h by at most C eps(M), P1) gives, for 2^k <= M^(1/2) and a_K <= M^(-10), errors 16^(-k) C (2^k M)^4 a_K^(4/5) <= C M^(-4) each. For larger k use D(2^k M) <= C 8^k D(M) (BOXNUMBER Theorems 1, 2): the tail is at most C D(M)/M^(1/2).
So Phi_oo(M;h) = Phi_oo(M/L;h') - E'(M) + O(M^(-4) + M^(-1/2) D_oo(M)). In the proof of Theorem 6 every step is a bound on a change of Phi or X; the extra factor 1 + C M^(-1/2) is already allowed there. Then P <= 16 Phi. QED

**What the pointwise form contains (PROVED).** If u_b(n) >= u_b(2n) for all b >= b_0 and all n, then D_b(n) is non-decreasing in b. So if D_b(n) -> 0 as n -> infinity at some b_1, this holds on all of [b_0, b_1], and the rate -limsup log D_b(n)/n is non-increasing in b. In words: the correlation length would be proved monotone in the coupling. For abelian models correlation inequalities give such statements (from memory); we know of none for SU(2). So the pointwise form is stronger than needed, and the integrated form (E') is the one to attack.

**Evidence for (E').**

| Region | Status |
|---|---|
| b -> infinity, n fixed | PROVED (Theorem 1), with 45/2 |
| b >= 2.8, n = 2, 3 | MEASURED, explained by first order, constant modes and running |
| b = 1 to 2.6, n = 2 to 6 | MEASURED positive (BOXNUMBER, ROUTES2); largest at the crossover |
| strong coupling | leading order positive (tubes around the box, ROUTES2) |
| asymptotically free models, all sizes | N = infinity PROVED; 1/N CHECKED; O(3), O(4) on the cylinder PROVED from quoted equations |
| 4D, b large, n = R/a with R of order one or more | **no evidence of any kind; this is what is missing** |

## 6. Self-review and next attacks

- Referee first: Theorem 2, then Proposition 4 (use of (Spec) for densities), then Theorem 3 (window for h at the sizes 2^k M; it uses BOXNUMBER Theorem 6 line by line), then the claim in Theorem 1 that the quoted expansion may be differentiated.
- Proposition 4 uses boosts with speed tending to 1. Euclidean rotations give only imaginary speed; the continuation needs p analytic or a separate argument. In 4D the hypothesis is therefore more than rotation symmetry of slabs.
- The matching that gives A_n is not written as a proof. C_n is measured, not calculated: no two-loop computation was done. The value 1.10 is a fit to two points, and the prediction misses 72.0(1.2) by 14 per cent at b = 2.8.
- The Monte Carlo at n = 6 has 6 x 10^4 sweeps and single runs. The 1/N result is numerical, for sizes 0.19 to 9.4.
- One-plaquette filter: exact matrices in floating point, 90 characters.

Next, in order. (1) *Bulk part in 4D from Proposition 4:* prove (Cov) for slabs closed along a lattice vector off the axes. It would turn R^3 into R^2 for n^3 eta_3 and is a question about small scales. (2) *2D O(4), torus:* the excited levels are given by the same positive equations with extra source terms; ask whether the comparison proof of Proposition 2 survives level by level. (3) *rho >= 3p for the regulated theory:* write rho - 3p as in Proposition 4 with boosts in all three directions and look for the additional positivity; the 3D ordered model must be excluded by the hypothesis used. (4) Referee Theorem 2 and replace (E) by (E') in the main text if it holds.

## 7. Files

weak.py/.log (A_n, comparison with Monte Carlo), wk.c, run_wk.sh, wk.log (Monte Carlo, about 7 min in all), bign.py/.log (1/N), tba.py/.log (O(3), O(4)), filt.py/.log (open plaquette, Ising ring, 3D O(N), 2D SU(2)). Run: `python -I weak.py` (reads wk.log), and so on, under 1 min each; run_wk.sh needs BIN = a directory outside this folder with the compiled wk.
Planted and caught: logarithm with twice its coefficient (0.489 for 0.243), heat bath without its acceptance step (71.90 for 71.57 at n = 2, b = 10), 1/N without the constant mode (+1.50 for -1.50), Bethe formula with undressed charges. Nothing running, nothing committed.

## Revision 1 (23 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, on a different model from the author, own program): no false step in Theorem 1 (the quoted expansion is valid with the flat directions), Proposition 4 (in the continuum, under real boosts), Theorem 3, Theorem 2 and the result on one open plaquette. Exact texts R1 to R6 are in the report. Corrections:
1. **Theorem 3:** the error is O(M^-4 log M), not O(M^-4); its window rests on TWO_CUTOFFS.md (answer 4) and B_PROOF.md 5.4, not on P1.
2. **"(E') is equivalent to a bounded P"** holds only up to one halving: it needs P bounded at physical sizes between R_0/2 and R_0, and b < b*(n) must be stated.
3. **Open plaquette:** "every n" was checked only up to n = 16; "a proof must use the closed torus" was too strong. The result shows only that this one local comparison has the wrong sign for b = 4 to 32.
