# Referee 1 on ../STAGE2.md (sharper convexity, second stage of the block-2 step)

22 Dec 2026, 21:2x (+04). Own programs, written from the statements: ref_a.py (24 s), ref_b.py (38 s), ref_c.py (18 s), logs beside them; all RESULT OK, 16 planted wrong statements refused. Every proof in sections 2 to 5 was redone by hand. The only file taken from the lane is lmi_solution.json, tested here in exact integer arithmetic.

## Verdict

- **Correct as printed:** Theorem A (i), (ii); all 19 certified values of Lambda_d(h); Corollary A with its table; Lemma B with all three constants; every constant of Lemma C1; the formula and the numbers 889, 936, 391, 412, 196, 206 of Theorem D.
- **Correct after small repairs:** Lemma C1 and Theorem C. Two sentences on connectedness are missing (R1) and the hypotheses are too loose (R2). The constant 2 + 2.06 b, its independence of the volume and the arbitrary frozen cells stand.
- **Counterexample to the literal coupling lemma: confirmed, and now proved** for b to infinity (R3).
- **Wrong numbers, without effect on any theorem:** "about 63/h" (R5), two search values (R6), "about 4 m(W)" (R3).
- **What is missing for a complete step** is said, but not completely (R4).

First unjustified step in the order of the text (after the summary): last lines of the proof of Lemma C1.

## Required changes, most serious first

**R1. Connectedness is used for more than is proved (Lemma C1, end; Theorem C, start).**
(a) The proof joins the points of R_h inside {V <= N e^(beta h)}. The last sentence then uses that this whole set is connected; it could have further components that do not meet R_h. (b) Theorem C uses that Omega = {V <= v} is connected, "by Lemma C1". Omega is larger than R_h, so the lemma as stated does not cover it. Both are repaired by the same proof, because all constants have a margin and the sets are nested.

Replace the last three sentences of the proof of Lemma C1 ("Hence points of R_h are joined ... is connected. QED") by:
> Hence any two points of R_h are joined in C_beta = {V <= N e^(beta h)}, N the number of cells outside X. Now C_beta lies in R_{h + (log N)/beta}, and C_beta decreases when beta grows, because C_beta says that the power mean (N^(-1) sum_c e^(beta(G_c - h)))^(1/beta) is at most 1. Let C'_beta be the component of C_beta that contains R_h. These are compact connected sets, decreasing in beta, with intersection R_h; so R_h is connected.
> *Addition.* All strict inequalities used have a margin, so there is h_1 > 0.22 such that everything above holds for h <= h_1. If N e^(beta h) <= v <= e^(beta h_1) and beta is large, any two points of {V <= v} lie in R_{h_1}, are joined in {V <= v'} by the path, and therefore in {V <= v}. So **{V <= v} itself is connected.** QED

In Theorem C replace "on the domain Omega = {V <= v}, v close to N e^(beta h) and regular. Omega is compact, connected (Lemma C1), and R_h lies in Omega." by:
> on the domain Omega = {V <= v}, where v >= N e^(beta h) is a regular value with v <= 2N e^(beta h) (V has finitely many critical orbits there). Omega is compact with smooth boundary, connected (Lemma C1, Addition), and R_h is contained in Omega, which is contained in R_{h + (log 2N)/beta}.

**R2. Hypotheses of Lemma B's sum, Lemma C1 and Theorem C.** "Every volume" must mean a periodic box. With open boundary a face lies in one cell only, so sum_c G_c is not S_4 + S_3 and |Y|^2 is counted once; the same proof then gives only 2 + 1.03 b. With side 2 the two sides of a face are the same cell. "Not empty" is not enough for a probability law (the region can be a single orbit).

At the start of section 4 insert:
> Volume: a torus with even sides, each at least 4, so that every 3-cell lies in exactly two different 4-cells and the 56 links of a closed cell are distinct.

In Theorem C replace "for which R_0.22 is not empty" by "for which R_0.22 has positive Haar measure".

**R3. The literal lemma: stronger statement possible, one wrong description.** Own search over divergence-free plaquette fields (the condition for a minimiser) gives -0.3440, -0.8852, -0.9511, -1.0491, -1.8615, -3.6653 at m(W) = 0.05, 0.2, 0.22, 0.25, 0.5, 1: agreement. For one wall with rational data the inequality m(W) < 1/4 and 2 x (lowest eigenvalue of Hess m) < -1.04 is certified (ref_b.py, B4). A simple explicit example: three mutually adjacent spokes, the three plaquettes between them rotated by equal angles about one axis, all others 1: -1.08 at m(W) = 0.3.
"About 4 m(W)" is wrong for small walls: the ratio is 6.9 at 0.05, and below that the loss goes like 1.2 to 1.5 times sqrt(m(W)) (0.027 at m(W) = 0.0005). Also, 0.95 was the old room. With the new room Lambda_3(1) > 1.90 the search does not contradict a literal lemma for m(W) up to about 1/2.

Replace the last three sentences of the paragraph "The lemma of STEP.md, section 7, read literally" ("Reflecting such a cell ... not a small constant.") by:
> Reflecting such a cell in all its walls gives a field on the whole lattice (sides divisible by 4) with the same number. So eta_0 < 0.95 fails for walls with m(W) = 1/4 when b is large: PROVED (one wall with rational data, m(W) < 1/4, value below -1.04, certified by the referee; the minimiser is unique and nondegenerate by Theorem A, so Hess(-log Z_W)/b converges to Hess m(W)). By the search it fails from about 0.22 on. The loss is about 4 m(W) for m(W) between 1/4 and 1; for small walls it is larger, of order sqrt(m(W)). With the new room 1.90 in place of 0.95 the search leaves the literal lemma possible up to m(W) of about 1/2; it is not proved there, and Lemma B does not need it.

In 0.2 replace "eta_0 < 0.95 fails from about 0.22 on (CHECKED)" by "eta_0 < 0.95 fails at m(W) = 1/4 (PROVED for b to infinity), and from about 0.22 on (CHECKED)". In section 1 replace "loses about 4 m(W) b" by "loses about 4 m(W) b or more". In 8(d) replace "is numerical (two minimisers agree at m = 0.05), at b = infinity" by "is proved at m(W) = 1/4 only in the limit b to infinity; no finite b is given".

**R4. What is missing for a complete step (header, 0.3, 0.5, section 6).** The text says that there is no complete step and names stage 3, the kernel and the inequality. Three more things are missing and should be named: the partition function of stage 2 as a function of w (it is the input of stage 3; Theorem C is only about the conditional law); any statement about the links of bad cells; and that the two stages together hold from 889, not from 13.

In the header replace "Two of the three stages of the first step now have explicit constants." by:
> Outside bad cells, two of the three stages of the first step now have explicit constants; the two together from b = 889 on.

In 0.3 replace "so it also speaks about large boxes" by "so it also speaks about the links outside the bad cells of a large box; about the links inside bad cells it says nothing".

Replace 0.5 by:
> 5. **No threshold for a complete step is stated.** Missing: (a) the partition function of stage 2 as a function of the class-2 links w: bounds on its second derivative, bad cells included (this is the coupling lemma of stage 3); (b) the tail of stage 3; (c) decay of covariances with a rate; (d) an averaged kernel and a class of actions that the step reproduces; (e) the inequality 2 e_1 - e_2 <= eps of STEP.md, section 2, to which nothing here contributes yet. Theorem D is proved for the Wilson action only, so it does not carry over to a second step.

**R5. Section 5, "Without it b would be about 63/h".** exp(-x + 40.5 + 40.5 log(x/40.5)) = 0.004 at x = bh = 65.5; at 63 it is 0.010. Replace by "Without it b would be about 65.5/h (298 for h = 0.22)". The window 85.6 = 5.88 + 27.49 + 52.23 is right.

**R6. Two search values in the table of Theorem A.** At d = 4, h = 3 and 7/2 the text has 1.807 and 1.324. Three different methods here give 1.8118 and 1.3606 (about 80 starts per value in ref_a.py), and the lane's own log has 1.8118 at h = 3. Replace 1.807 by 1.812 and 1.324 by 1.361, or give the configuration. All other search values are reproduced; new ones: 0.600 (4, 17/4), 3.104 (3, 1/4), 2.358 (3, 3/4), 0.286 (2, 9/10).

**R7. Table of Corollary A: who is covered.** The row "b >= 11" is for walls <= 1/2, and at b = 11 the lane's own simulation has P(m(W) > 1/2) = 0.94; at b = 12 the row "<= 3/4" also misses many walls (0.35 at b = 11, 0.094 at b = 13). In 0.1 replace "Stage 1 now holds from **b = 11, 12, 13** for walls of minimal action <= 1/2, 3/4, 1 (excluded probability < 0.004)." by:
> Stage 1 now holds from **b = 13** for walls of minimal action <= 1 (excluded probability < 0.004); for walls <= 1/2 and <= 3/4 from b = 11 and 12, but there most, respectively many, thermal walls are larger.

**R8. Header, "All theorems here hold for U(1) too".** Not with these numbers: U(1) has no Ricci term, and its zeta has the exponent 1/2. Replace by "All theorems here have analogues for U(1), with the same proofs and K = 2.06 b in place of 2 + 2.06 b (other tail numbers), so they cannot contain the mechanism of the gap."

**R9. Small.**
(a) Theorem A, "How sharp": two plaquettes that share a spoke must have their other two spokes in different pairs. If these are opposite the value is 1.172 in place of 0.838. Write "(three spokes from three different pairs)".
(b) "For very small h the bound of STEP.md is slightly better": only for d = 4 and h below 0.0175. For d = 3 and 2 Theorem A is better at every h tested (0.001 to 0.1).
(c) Theorem D: replace "Averaging this choice over translations and axes" by "Averaging this choice over even translations, permutations and reflections of the axes (transitive on the 24N class-2 plaquettes)".
(d) Section 5, "Given the lower links": write "For each fixed cell c, outside a set of w ...".
(e) 8, first weak point: after R1 the order is: beta fixed, tau to 0, then beta to infinity, for each fixed volume. This order is right.

## What was checked, step by step

1. **Theorem A.** Flat part, loss of one plaquette (maximum over the angle between Y_i and Y_j), vertex argument, Cauchy: by hand. In (ii) the vectors have four components and |Im(conj(z_j) z_i)|^2 = R^2 - t^2, so nothing changes. Concavity: sqrt of the second elementary symmetric function is concave on the positive cone; Euler's identity gives the bound by the largest partial derivative at any point. Own certificate over ALL choices of plaquettes, without the transitivity argument: the same 1, 5, 29, 4 cases, the same numbers (at 17/4: 0.246 certified, 0.15 claimed). Search with three methods (alternation from vectors, from plaquettes, quasi-Newton): nothing below the bounds; 5 - sqrt 5 and 4 - sqrt 10 are attained. Planted 0.84, 2.77, 2.10, 0.80 and "positive at h = 5" refused.
2. **Corollary A.** Lambda_4(h) > 0 excludes critical points on {S = h} for m(W) < h, so the boundary is smooth and the referee's earlier check of Corollary 1 applies unchanged. All thresholds and probabilities of the table reproduced, also those for d = 3 and 2.
3. **Lemma B.** Second derivative: by hand and against finite differences on a closed cell with independent links (5e-9). The rotation into the frame of the centre is one rotation per face, so it keeps |Y|, sum_j Y_ij = 0 and S_3. One-plaquette lemma: the two evaluations at (u, -t w), (w, t u) add up as claimed. Certificate: M > 0, the sum on the 47-dimensional horizontal space, and all 120 plaquette blocks, for each of the three h, by integer elimination with all leading minors positive (own matrices, own orbit numbering). Refused: kappa = 1.05, h = 0.23, cross term 5/4. Search over free plaquette values: 3.525, 3.246, 3.184, 2.424, 1.357, 0.565, 0.143 at G_c = 0.1, 0.22, 0.25, 0.5, 0.8, 1, 1.1.
4. **Lemma C1.** sigma_f, theta_f, the factor 1/rho, the bound of S_4 on the path (each A_ij is in exactly one plaquette of S_4(c)), convexity of S_3 along the segment, frozen faces (they do not move): right. 1.03, 1.0097, 0.229, 1.07, 0.4831 certified with own subdivision; 1.02 and 1.05 refused. The rotation k to 1 needs the spokes of both cells of a free face; both are free. Morse step: the orbit directions (eta_c - Ad(U_i) xi_f, xi_f) meet the horizontal space of Lemma B only in 0, so the Hessian is positive transversally to each critical orbit, and each orbit is connected. Right, with R1.
5. **Theorem C.** Invariance: rotations at centres of 4-cells and free 3-cells act by isometries for every tau and leave V, the action and f unchanged. The orthogonality relations are as stated; Ricci as a form does not depend on tau; geodesics and Hessians do not either. Boundary: {V = v} is smooth, so corners never occur; V'' is at least the weighted sum of the G_c''; the errors of size tau are absorbed by |y|^2/200 because the weights lie between 1 and e^(beta h'). For fixed beta the law does not depend on tau, so tau to 0 is allowed first; beta enters only through (log N)/beta, so the constant does not depend on the volume. Frozen cells only remove variables. Direct test on a 4^4 lattice, all links of classes 3 and 4 free, no cell-by-cell argument: lowest constants 3.90 and 3.81 at max G_c = 0.22, above 2.06; planted 4 refused.
6. **Theorem D.** Planes x_mu = even contain sites, the period is a power of 2 with at least 4 cells per direction, G_c depends on the closed cell only and is invariant under the reflections; the event is about the full Wilson measure, for which reflections through sites are positive. This is the situation of the quoted chessboard estimate. Counts: 24N class-2 plaquettes, 21N - 3 independent and 3(16N - 1) in all (rank on side 4); 48N + 1 free links; Jensen and the lower bound for Z by hand. Decrease in b for b > 72.1/h and in N: right. eps < 0.004 from b = 889 at N = 256.

**Not checked:** the heat-bath numbers (P(m(W) > ...), mean G_c; only the count 72 x 0.75/b = 54/b), the proof of the chessboard estimate, the estimates of section 7 (0.6 for the mixed method, 3.8b).
