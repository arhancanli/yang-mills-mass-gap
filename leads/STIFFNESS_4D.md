# Is there a four-dimensional SU(2) version of the O(4) stiffness mechanism?

Lead, 22 Dec 2026, late evening (+04). **Verdict: GUESSED overall. Four small PROVED pieces (P1 to P4), one CHECKED piece (shared with ONE_PLANE.md). None of it is refereed. The mass gap is not proved here.**
PROVED = full argument written here, NOT REFEREED. QUOTED = theorem of others. CHECKED = floating point or Monte Carlo. GUESSED = not proved.
Question: in the 2D O(4) model the gap comes from a stiffness bound that falls by (log l)/pi per scale factor l (ladder/o4/O4.md, section 5, reading [S] = OpenAI, "Sharp mass bounds for the two-dimensional O(4) model", OpenAI Math Release, 23 Sep 2026, not peer reviewed as far as we know). Is there a 4D SU(2) version?
**I did not read [S] itself.** Everything said about [S] here comes from the ten-item summary in O4.md section 5. The statements about [S] below are only as good as that summary.

## 0. Answers

1. **Yes, in a corner of the anisotropic 4D SU(2) theory, and literally (P1).** With the (1,2) couplings at infinity (trivial holonomy) and the (3,4) coupling at zero, the links in directions 3 and 4 *are* independent 2D O(4) models of coupling eps, the coupling of the four mixed planes. So [S] applies word for word: the gap there comes from the O(4) stiffness, which falls by (log l)/pi per scale factor l. In gauge language this stiffness is the response of the free energy to a constant mixed-plane field strength F_13. ONE_PLANE.md shows that this is also where the one-plane box test fails.
2. **For the uniform Wilson action, the literal transfer breaks at the first step.** On a periodic box a continuous colour twist is a change of variables and does nothing. The only twists left are centre twists (P2). So a 4D stiffness has to be defined with **fixed walls**: the Hessian of the cell's boundary effective action in the directions of the wall links. With that definition the recursion identity of [S] (direct cost minus the variance of conditional currents) holds exactly (P3), and the direct cost is at most b, as in O(4).
3. **Gauge directions give nothing (P4).** The non-commuting rotations that produce the variance in O(4) must, in 4D, be rotations of the gauge-invariant content of the walls. Pure gauge rotations of the walls contribute zero.
4. **The precise open statement** is (S4) in section 4: the sup over walls of the scale-normalised cell stiffness falls by at least delta log l per scale factor l, with delta > (2/3) c1 = 0.2477 per unit log l (that is 0.1717 per doubling, the drop the project needs). One loop predicts c1 = 11/(3 pi^2) = 0.3715. So a method may lose at most one third of the one-loop rate. According to the O4.md reading, [S] loses only o(b) in the exponent in 2D.
5. **Whether (S4) holds is open.** It passes two of the project's filters (core/CORE.md): it is false for U(1), as it must be, since commuting rotations give no variance; and its proof needs a positive measure, so it says nothing at theta = pi. Of the ten facts [S] uses, eight have a 4D counterpart (table, section 3). One has none: the splitting of S^3 into two circles with Ginibre and FKG inequalities (item 9). That item is used only to pass from small stiffness to decay, where a 4D strong-coupling criterion could take its place (GUESSED).

## 1. The corner: the O(4) model inside 4D SU(2) gauge theory

Weight exp(sum_p beta_p (1/2) tr U_p) on the periodic lattice, with one coupling per plane: beta_12 = B, beta_34 = e34, and eps on the four mixed planes (1,3), (1,4), (2,3), (2,4).
**(P1) Corner identity. PROVED.** Let M(eps) be this theory with U_1 = U_2 = 1 imposed and e34 = 0. For each (x_3, x_4) and nu in {3,4}, write s_nu(x_1,x_2) for the unit quaternion U_nu(x). Then the measure of M(eps) is the product, over the 2 L_3 L_4 pairs (nu; x_3, x_4), of 2D O(4) models on the (1,2) torus with weight exp(eps sum s.s'), each bond once.
Proof. With U_1 = U_2 = 1 the (1,nu) plaquette is U_nu(x+e_1) U_nu(x)^(-1), and (1/2) tr(A B^(-1)) = a.b for unit quaternions a, b. The same holds for (2,nu). The (1,2) plaquettes are constant. With e34 = 0, no other plaquette contains U_3 or U_4. QED
*Status as a limit.* For B -> infinity on a fixed finite lattice, the (1,2) layers become flat. Up to gauge, U_1 = U_2 = 1 except for one commuting pair of holonomies per layer, and the transverse fields become O(4) models whose boundary conditions are twisted by these holonomies, on the left by one layer and on the right by the next. M(eps) is the sector of trivial holonomy. That this is the sector that matters is GUESSED.
*Consequences, relative to [S] and [E] (QUOTED via O4.md):* in M(eps), m(eps) = c eps^(1/2) e^(-pi eps)(1 + o(1)), and every statement of O4.md Theorems 1 to 5 holds for each column, with the box number of M equal to 8T^2 times the O(4) one on the box T x (2T)^3 (ONE_PLANE.md, Theorem 3).
*What the stiffness is here.* [S] twists the spins of a column by a rotation e^(theta x_1 X), X in so(4) = su(2) + su(2). In terms of the links this is U_nu(x) -> e^(theta x_1 Y) U_nu(x) e^(-theta x_1 Y') (left and right parts of X). Then the (1,nu) plaquettes carry e^(theta Y) on one side and e^(-theta Y') on the other: a constant field strength F_(1 nu) in the background, colour Y on layer x_nu and Y' on layer x_nu + 1. So the stiffness is the response to a constant mixed-plane field strength: the 1/g^2 of the mixed planes, defined by the response of the free energy. Its rate (log l)/pi = 0.318 log l in the corner can be set beside the isotropic one-loop rate c1 log l = 0.3715 log l. Both are O(1), both are one-loop numbers, and they are not the same.
*CHECKED (ONE_PLANE.md, section 6).* At finite B the transverse fields are O(4) spins in a random SO(4) background, the layer gauge field, whose curvature per plaquette is of order B^(-1/2). The measured decay rate of 1 x r loops in the mixed planes agrees with the corner value when the corner correlation length is small compared with sqrt(B); see that section for the numbers and their limits.

## 2. Why the uniform theory needs fixed walls

**(P2) Continuous twists do nothing. PROVED.** On the periodic lattice, let Omega be in SU(2) and define the twisted theory by replacing U_l by U_l Omega for every link l in direction mu that crosses a fixed slice x_mu = c. (This is the lattice form of the boundary condition U(x + L e_mu) = Omega U(x) Omega^(-1) up to gauge.) Then its partition function and all of its gauge-invariant expectations equal those of the untwisted theory. A plaquette insertion tr(C U_p) on a stack of plaquettes is invariant under all gauge transformations if and only if C is central, that is C = +-1.
Proof. The Haar measure of each crossing link is right-invariant, so U_l -> U_l Omega is a measure-preserving change of variables that turns the twisted weight into the untwisted one. For the second claim, a gauge transformation at the base point of p sends tr(C U_p) to tr(C g U_p g^(-1)) = tr(g^(-1) C g U_p). This equals tr(C U_p) for all U_p if and only if g^(-1) C g = C for all g, that is, C is central. QED
In O(N) the corresponding twist acts on site variables, which are not integrated against a translation-invariant measure on bonds, so it is not a change of variables. This is the structural difference. On a periodic box the only gauge-theory twists are the 't Hooft centre twists, whose free energies are discrete. They have no second derivative, so there is no "direct cost minus variance" structure. The flux route (core/CORE.md, "odd-flux growth"; Tomboulis's programme for vortex free energies, from memory and not opened) is a different mechanism.
So **a continuous 4D stiffness needs boundary data that are not integrated**: fixed wall links, as in the Schroedinger functional (Luescher, Narayanan, Weisz, Wolff 1992, from memory) and as in [S], which fixes all boundary spins.

**Definition.** For a cell c (a box of side L) with fixed wall links W, let Gamma_c(W) = -log Z_c(W), the integral over the interior links with Haar measure. For a field X of Lie-algebra elements X_l on the wall links, put W_eta(l) = W(l) e^(eta X_l) and
   H_c(W;X) = d^2/d eta^2 Gamma_c(W_eta) at eta = 0,   J_c(W;X) = d/d eta Gamma_c(W_eta) at eta = 0.
Under a gauge transformation g at the wall sites, with X transformed covariantly, both are invariant (Haar invariance of the interior links next to the walls).

**(P3) Recursion identity and direct cost. PROVED.** Tile a box of side lL by l^4 cells. Let W_out be the outer walls and W_in the inner walls, and let mu be the law of W_in given W_out, which is the marginal of the Wilson measure. Let X be supported on outer wall links. Then
   H_box(W_out;X) = E_mu[ sum_c H_c(W;X) ] - Var_mu( sum_c J_c(W;X) ),
and for every cell and wall field, H_c(W;X) <= sum_{p touching supp X} beta_p (sum_{l in p} |X_l|)^2 <= 4 sum_p beta_p |X|_p^2, with |X|_p^2 the sum of the squared norms of X on the links of p (norm: |X|^2 = (1/2) tr(X^* X)).
Proof. Given W_in the cells are independent, so Gamma_box(W_out e^(eta X)) = -log E_mu-free[ prod_c Z_c ], and differentiating twice in eta is the law of total variance applied to S'(eta) = sum_c J_c. In detail, H = E[S''] - Var(S'), and Var(S') = E[Var(S'|W_in)] + Var(E[S'|W_in]); the first two terms combine cell by cell into E_mu[sum_c H_c]. For the bound: H_c = E[S''] - Var(S') <= E[S''] <= sup S''. For one plaquette with one link in supp X, d^2/d eta^2 of -(beta/2) tr(A e^(eta X) B) at eta = 0 is -(beta/2) tr(A X^2 B) = (beta/2) |X|^2 tr(U_p) <= beta |X|^2, because X^2 = -|X|^2 1 for X in su(2). With k <= 4 links of p in supp X, each second-derivative term is (beta/2) times the trace of a product of unitaries with two factors X_l, X_l', so it is at most beta |X_l| |X_l'|. Summing gives beta (sum_l |X_l|)^2 <= 4 beta |X|_p^2. QED
This is items 2 and 3 of O4.md's list, in 4D, without change: "direct cost at most b; cells independent given their walls; a lower bound on the variance lowers H."

**(P4) Gauge directions give no variance. PROVED.** Let Y be the generator of a gauge transformation at inner wall sites: left multiplication of every link leaving a site and right multiplication of every link arriving at it, applied to all links, inner walls and the interior links of the cells next to them. Then the variance bound Var(f) >= <delta_Y f>^2 / <(delta_Y log rho)^2> gives zero for f = sum_c J_c.
Proof. delta_Y of a function that is gauge invariant at inner sites is zero, and sum_c J_c(W;X) is such a function (X lives on outer links). QED
So the gain has to come from rotations that change the gauge-invariant content of the inner walls, for example a left rotation of the links of one wall face that is not extended to the links leaving it inside the cells. In O(4), rotating the boundary spins of a cell is already such a physical change.

## 3. The ten facts of O4.md section 5, in 4D SU(2)

| # | Fact used for O(4) (as summarised in O4.md) | 4D SU(2), fixed walls | Status |
|---|---|---|---|
| 1 | spins are SU(2) elements, Haar measure, local left rotations | links are SU(2) elements | holds |
| 2 | H = direct cost minus variance of a current; direct cost <= b | (P3) | PROVED |
| 3 | cells independent given boundary spins; H of the large square = mean of cell values minus variance of conditional currents | (P3); cells independent given walls (also used in ../explicit-step/STEP.md) | PROVED |
| 4 | [u,v] = 2 u x v: the derivative of a current contains the rotated current with factor 2 | same algebra; but only non-gauge wall rotations count (P4) | GUESSED that the gain survives |
| 5 | a unit generator perpendicular to the twist always exists (dim 3 against 2 columns) | given X_l at each wall link, a perpendicular generator exists link by link | holds pointwise; whether one exists that is coherent across a face is GUESSED |
| 6 | 2D: the sum of 1/k^2 between two scales is a logarithm, so every scale gives the same | 4D gauge field: the one-loop correction is the integral of d^4k/k^4, also a logarithm | holds at one loop (marginal coupling) |
| 7 | compact spins: all moments of cell currents bounded by powers of b, uniformly in boundary spins, coupling signs and twists | compact links: same bounds uniformly in walls. **Not uniformly in coupling signs**: with couplings of both signs an embedded U(1) Coulomb phase is expected (the working log, obstacle of 22 Dec 11:58, which survives only for mixed signs) | holds for positive couplings only |
| 8 | small H gives decay: rotations are cheap, coarse orientations can be coupled, disagreement spreads along rare chains | small sup over walls of H_c means coarse links almost Haar, so a strong-coupling criterion at the coarse scale applies (for example ../certificate, b <= 0.515) | GUESSED; it needs control of Gamma_c, not only of its Hessian at one point |
| 9 | S^3 = two circles with an angle; Ginibre, FKG, random cluster | no gauge-theory analogue known to us | **missing** |
| 10 | from decay to partition functions: exchange of axes, positive transfer matrix | the same for the Wilson action (../step-a, Lean) | holds |

## 4. The statement that would be the 4D version

Normalise: for a cell of side L let N_L(X) be the classical value of H_c at W = 1 (flat walls) for a fixed shape of X (one colour, a constant field strength in one plane, scaled to side L). In 4D this number is independent of L for fixed b, because the gauge coupling is dimensionless (CHECK not done: the shape must be chosen so that this holds exactly on the lattice).
   h(L;b) = sup over wall fields W and over admissible X of H_c(W;X) / (b N_L(X)).
(P3) gives h <= C for all L, b.
**(S4) GUESSED. There are delta > (2/3) c1 and C such that for all L, l and all b >= 0: h(lL) <= h(L) - delta log l / b + C/b^2, as long as h(L) >= h_0.**
In words: the effective 4/g^2 of a cell, taken as a worst case over its walls, falls by at least delta per unit of log scale, until it is of order one. delta = c1 is the one-loop value.
*What it would give (GUESSED).* (S4) with any delta > (2/3) c1, together with item 8 of the table, would give a passing box at a length log l(b) <= b/delta + O(log b) < 4.04 b, the length bound of the paper (paper/SUMMARY.md). With delta > 0 alone it would give a lattice gap at every b.
*Two warnings.* (a) **The sup over walls may not fall at all.** CORE.md (row "bounded scale-normalised response to boundary holonomy") notes that for U(1) such a response is bounded above but does not fall, and that the SU(2) version is not eliminated. Walls far from flat, with large field strength, could keep the worst-case cell stiff even when typical cells are soft. O(4) has no such walls, because every boundary condition is a configuration of unit vectors. (b) A. Francescato's 3D counter-model (sources/watch/WATCH_20261222.md, item I2: reflection positive, linear action, group SU(2) x (Z/32)^3) violates an induction rule of this type. So any proof must use something special to plain SU(2). (S4) uses the commutator; whether the extra Z/32 factors in that model also defeat a commutator argument is not checked.
*Budget.* One loop splits 11/3 as 4 (gluon spin, the non-commuting part) minus 1/3 (orbital) (Nielsen and Hughes, from memory). If a variance bound captured only the spin part and the orbital part were lost entirely, the rate would be c1 x 12/11 minus the loss, which is enough. If the crude bound "direct cost <= b" loses the orbital diamagnetic part twice, the rate falls to 10/11 c1 = 0.338 per unit log l, which is still above 0.2477. These are bookkeeping guesses, not computations.

## 5. Tests

- U(1) filter (CORE.md): (S4) must fail for 4D U(1). It does, because commuting rotations give no variance gain and the response stays at b (CORE.md, row 2). Passed, by reasoning, not computation.
- theta = pi filter (CORE.md): the argument uses positivity of the measure (variance, Cauchy-Schwarz), so it says nothing at theta = pi. Passed, by reasoning.
- Corner (P1): there the statement is [S] itself, with rate 1/pi, so delta = 0.318 > 0.2477. Passed, relative to [S].
- Planted wrong version: "(S4) with delta = c1 for U(1)". It is excluded by the U(1) filter, since U(1) has no running at all. A filter that cannot reject this would be useless; this one does.
- No numerical test of (S4) itself was run. A first one would be the one-loop (Gaussian) value of the variance term of (P3) for one doubling on small 4D lattices with flat walls, compared with c1 log 2 = 0.2575.

## 6. Weak points

- [S] was not read. The ten facts are taken from O4.md, section 5, which is itself an AI reading not checked against [S] line by line.
- In (P1), the claim that the trivial-holonomy sector is the relevant part of the B -> infinity limit is GUESSED. Along the base of ONE_PLANE.md, B is finite and the layers are not flat.
- (P3) uses the definition of H with X on outer links only. [S]'s "constant twist" may be distributed over the bulk. In gauge theory a bulk twist with a continuous parameter is excluded by (P2), unless a background field is chosen, and then the definition depends on it.
- (S4) is stated as a worst case over walls. A version averaged over walls would be easier to believe and harder to iterate. Which one [S] uses, I do not know without reading it.
- The normalisation N_L(X) is not computed, and the exact lattice scale invariance claimed for it is not checked.
- The "budget" paragraph is from memory and has no lattice computation behind it.

## 7. Prior work and novelty

No novelty is claimed. Fixed boundary fields and the free-energy response are the Schroedinger functional (Luescher, Narayanan, Weisz, Wolff 1992; from memory, not opened). Vortex free energies as the order parameter: 't Hooft, Mack and Petkova, and Tomboulis (all from memory, not opened). Literature checked against sources/watch/WATCH_20261222.md: H. Shen, arXiv:2611.39042 (anisotropic gap, mixed couplings below about 7e-12 for SU(2), as read in a related-work page); the rStation note on flat tubes in anisotropic theories; A. Francescato's 3D no-go (I2). None of these, as summarised there, contains (P1) or (S4). (P1) is an elementary observation that others may well have made. (P2) and (P3) are standard.

## 8. Files

None of its own. The checks it cites are in one_plane/ (see ONE_PLANE.md). Nothing committed, nothing published, nothing running.

## Revision 1 (23 Dec 2026, after referee1/REPORT.md). NOT REFEREED. The text above is unchanged.

1. **(S4) is false as printed.** The referee's proof (referee1/REPORT.md 6.1) is right; I checked each step and
   recomputed its numbers independently (stiffness_s4/cell4d.py: 6.296, 11.721, ..., 44.342 and 0.667, ..., 3.423,
   equal to the referee's). Cause: X was fixed while the sup ran over walls, so gauge-rotated walls rotate X link
   by link. Points 6.2 (a) to (c) and 6.3 are also right.
2. **Corrected statement (S4c), GUESSED** (stiffness_s4/REPORT.md section 2): X covariant (parallel transport of the
   constant shape), walls restricted to a class W_kappa, one doubling per step with a floor on b h. On flat walls
   covariance gives exactly the flat value (PROVED there, Lemma A), so the flat-wall example does not apply. It
   needs seven inputs, N1 to N7: tree independence, closure of the wall class, consistency across cells, a
   variance gain that beats the contact terms, the start value, decay, and torus traces.
3. **Why it does not close (MODEL, with a PROVED and a CHECKED part):** a constant field strength forces the twist
   potential to grow across the cell (Stokes, PROVED). On walls whose small holonomies do not commute, every
   covariant twist then pays a contact term of order b (frustration) |X|^2 per wall link, and the frustration does
   not fall with size (CHECKED: about 0.9 phi^2 per link; 0 for flat or abelian walls). The walls of the Wilson
   measure are rough at every scale (<1 - tr U_p/2> = 3/(4b), from BOXNUMBER Theorem 3). So the cell values carry
   about c L/b relative contact terms, and the drop delta log 2 would have to be read off the variance to relative
   precision 1/L. I therefore think no version of this kind (sharp integrated walls, continuous twist, bound on cell
   values) can work. O(4) escapes because its twist is a global symmetry; pure SU(2) has none except the centre.
4. Answer 4, Answer 5 and section 4 of this file are superseded by points 1 to 3. The replacements of referee1
   sections 5 and 7 for (P1) to (P4) are not rechecked here; only section 6 was.
