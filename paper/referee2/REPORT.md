# Referee 2 on PAPER.md, version 2 (22 Dec 2026)

Internal adversarial referee (AI), not an outside expert. Version read: sha256 34ea69094ec8. Scope: the deduction RELATIVE to the 15 Nov text ([p.N]) and to the component documents with their Revisions, and above all the changes made after referee 1. The estimates of the text were not checked.
Pages opened. Text: 22-24, 54-57, 86-90, 185-189, 194-200, 208, 211-216, 340-342, 400-402 in full; 209, 210, 231, 238, 245, 262, 345, 750, 754, 759 and the pages behind quotations in part. Preprint 202611.1282 v4, PDF pages: 1-4, 238, 241, 242, 248 in full; the statements on 40, 77, 80-88, 278, 287, 294.
Own checks: check_ref2.py, check_ref2.log (one floating-point program with planted wrong cases; not proofs).

## Verdict

**No false step found in the Main Theorem, Proposition 2.1, Lemma 3.1, Remark 3.3 or the conclusion of Lemma 5.1.** Hypotheses (a) and (b) in limsup form are enough. What is wrong is in the accounting and in the open-problem section. In order of weight:

| # | Where | Problem | Change |
|---|---|---|---|
| 1 | 6.4 and its last paragraph; 6.1; 6.2 | "The gap under (a) or (b) uses items 1, 2, 3 and 7" is false as an account. Three readings of the text are used and not listed; section 5 itself names one of them | R1 |
| 2 | 7, item 2 | The problem as stated has a FIXED drop at every step, so "on average" does not follow from it. The preprint's weaker condition (Definition 21) is not credited. It is not said that the ladder is no weaker than (c). It has had a referee | R2 |
| 3 | 3, Jaffe-Witten sentence; Status, objection | Non-triviality is claimed through COVER 1.2 and called "not addressed" elsewhere. The sentence on uniqueness is too wide | R3 |
| 4 | 1, item 3; 4, step 4 | The preprint says itself that its theorem would apply to this construction if some conditions match (Remark 2, p. 88). Not credited | R4 |
| 5 | 4, step 2 | "Only four numbers per step are sums over all supports" is false (ML1 row 9 and Revision 1, item 5). Harmless | R5 |
| 6 | 6.4, item 9 | A quotation is not in the text | R6 |
| 7 | Lemma 5.1 | Power of the sinc factor too small; the page cited has a constant that may depend on the level; K means two things in one sentence. Harmless | R7 |
| 8 | 7, item 8; 8 | Out of date | R8 |
| 9 | Remark 3.3 | The use in place of (a) is justified; the label can change | R9 |
| 10 | Prop. 2.1 | Three small completions | R10 |
| 11 | whole paper | Not readable without the component documents | R11 |

## 1. Proposition 2.1: CERTIFIED

- *Order.* It is the order of [p.194-196, 401-402]: finite tests and orders, widths, L, constants after L, coupling thresholds, bbar, plateaus, period. No step uses a later one. The conditions that bound L from above ([p.22]: a_m >= c a_(m-1)^2, log L_m = o(s_(m-1)); [p.195]: b_1 log L_m <= bh_(m-1)^(1/2), and the loop condition with C_J L^4) all have a growing quantity on the other side. p.402 says that expressions in s_0 = 0 are finite-constant checks.
- *S34.* p.341 has exactly this sum and asks that it be below 10^-3 when bbar is chosen. Its exponent is 11/10 - e - nu > 1. Correct, and the remark on the localisation length is correct.
- *Family after the schedule.* The text has the same rule: "for each d, include the full requirements ... once J >= d + 3 and its stencil, support, projection, and H requirements are available", and one reference level m_d, "with the finite stencil and support bounds imposed at the smallest prescribed period" [p.400]. So (i) and (ii) may be imposed on m_d. A step is measured at its output index J_(m-1) [p.194], as in (i).
- *Small hulls.* A hull of radius C_d r_(m-1) with the stencil has diameter <= R_*/(40 a_(m-1)) <= R/(40 a_(m-1)) by (ii). ML1 2.3 asks for less than kappa_(m-1) R/a_(m-1) with kappa >= 1/20. Correct for every admitted R >= R_*.
- *Existence of m_d.* If C_d contains constants fixed after L, S' bounds them by a multiple of bh_m <= 2 bh_(m-1); r_(m-1) is at most a multiple of bh_(m-1). So the left side of (ii) is at most a constant times (1 + bh_(m-1)^2) e^(-s_(m-1)), which tends to 0. Correct.
- *Where S'' is used.* DERIVATIVE Theorem D enters ML2 only through Lemma 3.3', and (4.1) there runs over m > m_d. Correct. The gap statement does not use it.

## 2. The limsup form: CERTIFIED

From limsup_N max_b P_N < 1/46 choose eta below 1/46 and N_0 with P_N(R_0;b) <= eta for N >= N_0 and all b in the window. Each later use, followed through the component documents:

| Step | What it uses | Limit of a box number? |
|---|---|---|
| P1 (B_PROOF 5.2) | ML1 (a), (b), (d), the sums U_m, Prop. 34.1, at each finite N | no |
| Test at beta_N(R;bbar) | P1 with R_0 the smaller period; the box 2R_0 is taken at the same bare coupling, so it needs no calibration of its own | no |
| Lemma 3.1 | one bare coupling | no |
| B1 | (T) for all N >= N(R); its limits are those of correlations at fixed R (F6), from the text | no |
| ML2 Theorem 3 | (6.1) only in step 0. Step 3 uses P2(ii), convergence of couplings, and Theorem 2, convergence of correlations | no |
| UNEQUAL Theorem W | only "r_q <= (2q)^-(q+1) eta for N >= N_0, all listed w, all b". Theorem V supplied N_0; the limsup now does | no |
| COVER Theorem 4(b) | (T_q) for N >= N(R), one eta below A^-6 for all periods 2^k R_0. Finite N, unequal boxes at one bare coupling: only the trace formula | no |
| Theorem A, step 6 | compares two finite depths. Lemma 3' uses R' -> infinity of couplings at fixed depths. ML1 (c), (c') as bounds | no |

The constants of the Main Theorem follow: log(1/(2431 eta)) >= 1.21 > log 2 for eta <= 2^-13, and log(tau_q/X_q)/(q R_0). In Remark 3.2 "each limsup is a limit" is right, since the convergence is uniform on the window.

## 3. Lemma 5.1 (ii): conclusion CERTIFIED, three corrections (R7)

- *Phase.* From [p.198] T_M(u/M)/M = e^(i(M-1)u/(2M)) B_M(u/M). In (17.1) the star is taken "at fixed l", as the continuation of the complex conjugate, so the phase times its star is 1 on the strip. Correct. Planted case without the star: factor 3.0 per level.
- *Factors.* Common numerators cancel. The extra numerators of depth N have P >= a_m/a_K. The estimate (J_m + N - m) 9^-(N-K) <= J_m + K - m + 1/9 gives the bound claimed for the first factor. **But the power is wrong:** with the line factor and the star it is up to 2(J_K + 1) <= 2(J_m + K - m + 1), not J_m + K - m. Only the constant changes.
- *Range.* The split at |u|^2 = 1/((1+K-m) x_m^2) is correct. It includes the aliases that depth K does not have, since these have |u| >= about pi/x_m. For l = 0 a large value of (1+K-m)x_m^2 occurs only for bounded K - m, where the claim is trivial.
- *Constant.* On p.199 the bound is "C_m omega(l)^2/(1+|l|^2)", and C_m may depend on the level. The version with a constant fixed before L is on p.54, after (8.10). Cite p.54: (s2) needs it.
- Own test of one alias at three momenta: past the first one or two levels the relative change falls by 8.1 to 9.3 per level, as (1+K-m) x_m^2 predicts.
- (i), (iii), (iv): correct against p.54-57.

## 4. Lemma 3.1: CERTIFIED

90 s = 0.989091 <= e^-0.01095 = 0.989110; k = 7 is the first k with P(L_k) <= 1/108; D(L_10) <= 1.62e-5 (k = 9 fails: 4.4e-3); 2000 * 2431/2025 = 2401. The time side L_k and the transverse sides R/a_N in [2L_k, 4L_k] are in the range of Prop. A(iii).
Every R >= 2^11 R_0 has a k >= 10 with 2^k R_0 in [R/4, R/2], and no smaller R does. At R = 2^11 R_0 the bound is only 0.0033/R_0; it tends to 0.01095/R_0. The text says "tends to", correctly.

## 5. The one-torus test in place of (a): JUSTIFIED

J = K^2/Z needs K >= 0 as a function (true for the Wilson weight) and T symmetric. n = R_0/a_N is divisible by 4. With q x q = nu x nu: 1 - tv <= overlap <= (1+S)^(-1/2), so tv <= 1/200 gives S <= 0.010076 < 0.01099 (tv = 1/180 would not do: 0.0112).
The proof of Lemma 3.1 uses P(L) only to get S(L;(2L)^3) <= 0.01099. The test is made at finite N, on the same window, so step 3 applies word for word, and D < 2^-13 at 2^10 R_0 gives uniqueness as before. All conclusions under (a) follow. The two sentences after it ("not a weaker condition", "a spectral gap alone") agree with Revision 1 of INFORMATION.

## 6. The ladder (section 7, item 2)

The numbers are right: 1/C_0 = 0.37151; 0.37151 log 2 = 0.2575; log 2/4.03 = 0.1720; 3.49e-5 + 1.6e-4 = 1.95e-4 < 1/4160 = 2.40e-4. As stated the problem implies (c) for SU(2). What is wrong:
1. *"on average along the orbit".* The displayed inequality has the drop kappa log 2 at every step. A ladder with drops 0.30, 0.05, 0.30, ... has mean 0.175 and is not covered. The average form needs free couplings b_j. This was already said in prior-art/COMPARISON.md, Revision 1, item 2.
2. *"for all b > 1/3 and j >= 1"* also asks for boxes that no ladder visits (fixed size, b -> infinity). There the sign of the difference is not known (prior-art/referee1, 2.6, item 5).
3. *Credit.* Definition 19 asks for the full drop, but Definition 21 (p. 241) allows a bounded total lag, and p. 242 asks only for some positive drop on a bounded window. Only the linearly growing lag is added here.
4. *Strength.* With only the end points kept, the condition is equivalent to (c) (prior-art/referee1, 2.4). The paper must say that it is not a weaker hypothesis.
5. *"not refereed"* and "none" in section 8 are out of date: prior-art/referee1/REPORT.md, section 2.

## 7. Prose inputs (6.4)

Confirmed on the pages cited: item 1 (the bounds on p.215 are displayed, the argument on p.212-216 is prose, (15.6) is for real inputs), 2 (p.187-189 use only |alpha + eps_kin| <= C_L + 1), 3 (p.187: "Use the union of its old support and the clover support"), 4, 5, 7. For item 6, (21.13) is an absolute sum over labels and coordinates.

**Missing.**
- *7a, locality.* That a term with a small support is the same function at every period is the heart of ML1. ML1 3.1 and ML2 2.1 prove it by going through the operations one by one, and many entries are read from prose. The text states it for single operations (p.146: "This coefficient is determined by the recorded local data"; p.180). That the table is complete is a reading. It is used for (a), (b) and (c).
- *7b, the array recursion.* Section 5 says itself: "That every step map is given by them is our reading of p.86-109, not one displayed sentence." It is missing in 6.4 and in "(c) adds items 4 and 5".
- *7c, where the coupling enters.* DERIVATIVE, section 7, "still taken from the text", (3): the formulas "as the complete list of places where the coupling enters". Used for uniqueness.
- Item 8: UNEQUAL Revision 1 (R3) also uses Lemma 8.2 [p.50-51] for unequal periods.

**Quotation.** Item 9 quotes "constant extractions" [p.209]. These words are not in the text. p.209 has "constant or affine extractions and their clover resets". The other two quotations of item 9 are exact.

## 8. Attribution and the objection

- Authors, title, date, version, length, "not peer reviewed", threshold, Theorems 11-15, 57, 63, 67, Prop. 29 and 123, Definition 19, Conjecture 1, Remark 36: agree with the preprint. "For every compact simple group" is right (Prop. 29, Theorem 15, abstract).
- *Missing.* Remark 2 (p. 88) of the preprint: if the fixed-volume limits of the construction "can be taken on the symmetric tori ..., then it supplies (Wlim), and the gap of every such limit follows from (M) alone", with the boundary conditions, couplings and observables not checked there. This is the plan of our step 4. It must be credited (R4).
- *The objection.* The two points named are the two that sources/OBJECTION_NIELSEN.md calls substantial, and the restriction to the October release is right. "Published" should be "posted". What follows here is independence of the sequence of periods for the 15 November construction at one schedule and one bbar, not uniqueness for the October release.
- *Generalised free fields.* p.750 says that a "generalized free field with arbitrary continuous mass law" is not meant in its exclusion. So "not all excluded" is true of the text too, by its own words. The Jaffe-Witten sentence of section 3 must say which non-triviality is meant.

## 9. Readability for a mathematical physicist

**Where such a reader stops, in order.**
1. *Section 1:* "File names are relative ...". From here ML1, ML2, B1, P1, TARGET, COVER, UNEQUAL, DERIVATIVE, B_PROOF, TWO_CUTOFFS, "read-off 2", F1-F7, T_q are used without explanation. R11a.
2. *Table 2.1, rows S', S'', (s2), (s3), Per.* Undefined: hull, lift, tie, path, label, anchor, support exponent, constituent weight, plateau, forced and regular terms, stage constant, C_L, c_L, W_m, varpi_m, Y_m, p_m, source power, reset, forest sum. varpi_m = exp((log log bh_m)^2) [p.195] is nowhere written. R11a.
3. *2.2, "small, in the sense of ML1 2.3".* No definition. R11a.
4. *2.3, "The 1/46 theorem".* It is stated nowhere, only used inside the proof of Lemma 3.1. R11b.
5. *Hypothesis (b):* "the combinatorial number of COVER 5.1". R11c.
6. *Step 2:* the two-period comparison is described and never stated. It is the main technical input. R11d.
7. *Section 5.* Undefined: H~, ell, s, a_i, R_i, Ghat_i, h, f_i, B_M, omega(l), M, M_N, Q_0, f, P_3, P_4, norm (9.2). R11e.

**Letters with two meanings that are not harmless.** K is the depth and the precision in ONE sentence of Lemma 5.1. M is the box side in (c) and step 6, and a_m/a_K in section 5. P is the box number, and P_3, P_4 are action jets. N is the depth, and in "M in 4T_0 N" the positive integers. "Cover" is the universal cover G~, the lattice Z^4 over the torus, and the cover number of a support. q is the number of levels, and an index 2, 3, 4 in Prop. 5.2.

## Replacement text

**R1a.** After item 7 of 6.4 insert:

> 7a. **Locality of a step.** The coefficient of a term with a small support is computed inside that support by rules fixed once on Z^4, so it is the same function at every period. We obtained this by going through the operations of one step one by one (ML1 3.1; for sources ML2 2.1). The text says it for single operations (for example [p.146, 180]); that the list is complete is our reading. Used in ML1, hence in (a), (b), (c), and for sources.
> 7b. **The array recursion.** That every step map of the arrays is given by the displayed formulas (9.22), (9.36), (9.47) and fixed linear maps is our reading of p.86-109 (section 5). Used only for (c).
> 7c. **Where the coupling enters.** The formulas of one source step are displayed; that the table in DERIVATIVE, section 2, contains every place where the coupling enters is our reading. Used only for independence of the periods.

**R1b.** First sentence of the last paragraph of 6.4:

> So, with the limsup form of section 3, the gap under (a) or (b) uses items 1, 2, 3, 7 and 7a; uniqueness across periods adds items 6 and 7c; and (c) adds items 4, 5 and 7b and the bounds ML1 (c), (c'), but not item 9.

**R1c.** 6.2, second column: row ML1, P1, P2 "prose items 1, 2, 3, 7, 7a"; row Uniqueness "prose items 1, 2, 3, 6, 7, 7a, 7c"; row Theorem A "prose items 1 to 5, 7, 7a, 7b". 6.1: "[1,2,3,7]" becomes "[1,2,3,7,7a]", "one source step [6]" becomes "one source step [6,7a,7c]", "text: recursions p.86-109" becomes "text: recursions p.86-109 [7b]". Item 8, page list: "[p.50-51, 110-128, 133-193, 341]".

**R1d.** Section 5, third and fourth sentences:

> This replaces one input of Theorem A that the text does not display ("read-off 2" of TWO_CUTOFFS, a rate) by a weaker one: that the displayed formulas are the whole step map (6.4, item 7b). Others remain (6.4, items 1 to 5, 7 and 7a).

**R2.** Section 7, item 2, whole item:

> 2. **A ladder with room (open problem; one internal referee, prior-art/referee1/REPORT.md, section 2).** Take SU(2) and the Wilson action, and put E(n;b) = log(1 + S(n;(2n)^3)) at bare coupling b and n_j = 1012 * 2^j.
>
>    *Problem.* Find kappa > 1/4.03 and c_0 such that every large b has a chain: an integer n <= (b - 1/3)/(kappa log 2) + c_0, couplings b_n = b, b_{n-1}, ..., b_0 with b_0 in [0,1/3], and eps_j >= 0 with sum eps_j <= 1.6e-4, such that for j = 1, ..., n
>
>        E(n_j; b_j)  <=  E(n_{j-1}; b_{j-1}) + eps_j.
>
>    *What it would give.* Add the n inequalities. Theorem 57 of the preprint bounds E(1012;b_0) by 3.49e-5 (taken as stated), so E(n_n;b) <= 1.95e-4, below the fixed point 1/4160 of its Theorem 13. The result is (c), full trace included, with a length of at most C exp(b/kappa), 1/kappa < 4.03 < 4.038; hence, through step 6, (a) for SU(2).
>    *Margin.* Only the mean drop of the coupling per doubling counts. It must be at least 0.172; the one-loop value is 0.2575. The lag behind one-loop running may grow linearly, up to one third of it.
>    *What is earlier.* The ladder is the preprint's. Its Definition 19 (p. 238) asks for 0.2575 at every doubling; its Definition 21 (p. 241) allows a bounded total lag, and on a bounded window of couplings it asks only for some positive drop (p. 242). Only the linearly growing lag is added here, and it can be used only because of the margin 3/2 of (c).
>    *Limits.* This is not a weaker hypothesis than (c): with only the end points kept it is equivalent to (c), and as a ladder it asks for comparisons at couplings from large b down to 1/3. It implies a lattice gap at every b_j. No such chain exists at large b for Z_2 or for U(1), so a proof must use the nonabelian group. We have no method.

**R3a.** Section 3, replace "In each case the theory ... its perturbative data." by:

> In each case the theory (each phase, under (b)) satisfies, for G, the conditions of Jaffe and Witten on R^4 in the reading of COVER 1.2, with non-triviality in the sense of the text: no field class is lost in a phase [p.23], and the identifications with free fields named in its Propositions 92.1 and 93.1 are excluded [p.750, 754]. The text does not claim to exclude every generalised free field [p.750]. In this reading G enters only through its local invariant polynomials and its perturbative data.

**R3b.** Status, third bullet, from "A published objection" to the end:

> An objection posted by J. L. Nielsen (PhilArchive NIETOA-3, November 2026) concerns the October 2026 Lean release, not the text. In our reading (sources/OBJECTION_NIELSEN.md) its substantial points are that uniqueness of the infinite-volume limit is not proved and that generalised free fields are not all excluded. On the first: under hypothesis (a) or (c) of section 3 the limit of the construction of the text does not depend on the sequence of periods, for one schedule and one bbar. The second is not addressed here.

**R4.** Section 1, item 3, after "(its Lemma 14)":

> It also remarks (Remark 2, p. 88) that its theorem would then apply to the construction of OpenAI if the boundary conditions, couplings and observables match, which it did not check.

**R5.** Step 2, replace "Only four numbers per step ... the localisation length." by:

> Only a few quantities per step are sums over all translates. The low-order jets are made of short terms and are the same at every period. The others are the shift of the coupling and two parts of the scalar. In them the long supports cost exp(-c R/(r_{m-1} a_{m-1})), r_{m-1} the localisation length, and the determinant costs exp(-c R/a_{m-1}).

**R6.** Item 9 of 6.4, last sentence:

> The argument is in its prose: componentwise convergence, with "constant or affine extractions and their clover resets" [p.209], one majorant "including the translation sums" [p.210], "scalar and kinetic terms" [p.216].

**R7.** Lemma 5.1. Statement: "the precision K are" becomes "the precision K_kin are" (and "Delta K" becomes "Delta K_kin", "only through K" becomes "only through K_kin", in Prop. 5.2). *Factors*, first sentence:

> What is left of an alias at the two depths differs by factors that are all even in u: sinc(u/2P) with P >= 1/x_m; sinc(u x_m/2) to a power <= 2(J_m + K - m + 1); for depth N also the denominators sinc(u/(2M_N)), M_N = a_m/a_N, to a power <= 2(J_m + N - m + 1); and at both depths the lattice Laplacian M^2 Delta(u/M), M the ratio of a_m to the bare spacing.

*Range:* "<= C_J omega(l)^2/(1+|l|^2) [p.199]" becomes "<= C_J omega(l)^2/(1+|l|^2), omega(l) = prod_i (1+|l_i|)^(-J_{m+1}) [p.54, 199]".

**R8.** Section 7, item 8:

> 8. *Next checks of this work:* an outside reading of step 4 and of ML1; the prose items 1 to 3, 7a and 7b. With Lemmas 12 and 14 of the preprint step 4 needs no bound on unbounded fields (written out, with credit, in prior-art/referee1/REPORT.md, section 3); uniqueness still uses the slab bounds.

Section 8, row "Section 7, item 2": referee "one"; last column "Definitions 19, 21". Status, second bullet, last sentence:

> Version 2 was read by a second internal AI referee (referee2/REPORT.md). The changes made after that have not been read again.

**R9.** Remark 3.3, replace "one internal referee, except the last sentence of this paragraph" by "one internal referee; its use in place of (a): referee2/REPORT.md, section 5", and replace "*Not refereed:* the proof" by "The proof". 6.2, row Remark 3.3: "one internal referee for each part".

**R10.** Proposition 2.1. Row 3 of the table, last column: "(s2), the lower bounds on L that S'' needs with its raised exponents, and the text's bounds [p.195]; **all are lower bounds**". In (ii) after "Y_d the stencil of the family": "(C_d may contain constants fixed after L; S' bounds them)". The quotation: weight d is included "once J >= d + 3 and its stencil, support, projection, and H requirements are available", with one reference level [p.400].

**R11a.** New subsection at the end of section 1:

> *Names used below.* TARGET: weak-target/TARGET.md. B_PROOF: continuum-transfer/B_PROOF.md; its Theorem B1 is step 4, its Lemma P1 is the comparison of couplings in step 2, its F1-F7 are the facts taken from the text (periods, transfer operator, slab operators, one-cell bound, limits at fixed period, reconstruction). ML1: two-periods/ML1_PROOF.md (interactions at two periods). UNEQUAL: the same for unequal sides. ML2 and DERIVATIVE: uniqueness/ (normalisation of the fields at two periods). TWO_CUTOFFS: two spacings. COVER: cover-groups/COVER.md (q levels, and other groups). (T_q) is the inequality of hypothesis (b) on one lattice. A "read-off" is a statement read from prose of the text.
>
> *Words of the text.* A *label* is one term of the effective action, a function of the links in a finite set, its *support*; its *anchor* is a chosen site of the support. *Regular* terms sit in the exponent and are small; *forced* terms live where some plaquette is far from 1. The *cover* of a torus is Z^4; a small support has a unique *lift* to it. A *hull* is a box of radius a multiple of r_m around a support. We call a support at level m *small* if its diameter is below kappa_m R/a_m, with kappa_m between 1/20 and 1/10 (ML1 2.3). The *reset* moves the quadratic part of the new terms into the coupling. A *plateau* is a run of levels with the same smoothing index. varpi_m = exp((log log bh_m)^2) is the threshold factor: a plaquette is "large" beyond varpi_m bh_m^(-1/2). C_J, D_J are constants fixed before L; C_L, c_L, W_m are fixed after L.

**R11b.** Before Lemma 3.1:

> **Theorem 3.0 (one box; TARGET Theorem 2).** At one bare coupling let s = S(L;(2L)^3) <= 1/90. This holds, with s <= 0.01099, if P(L) <= 1/46. Then S(2^k L;(2^(k+1) L)^3) <= (90 s)^(2^k)/90 for all k >= 0.

**R11c.** In (b), replace "K(q) is the combinatorial number of COVER 5.1, with" by:

> K(q) is the number of monomials prod_c y_{j(c)}(c), where c runs over the parts of a partition of q+1 and 1 <= j(c) <= q:

**R11d.** At the start of step 2:

> **Proposition 4.1 (two periods; ML1 (a), (b), (d) and B_PROOF P1).** Let R <= R' be admitted and eps(R) as in Win. Run both periods from one bare coupling, one of them with end point within r_b/2 of bbar. Let d_m be the difference of the couplings at level m and Delta_m the normalised difference of the terms with small support. Then d_N = Delta_N = 0,
>
>     Delta_{m-1} <= Delta_m/3 + d_m/(4 zeta_m) + theta_m(R),    d_{m-1} <= d_m + (4 aa_m/3) Delta_m + (aa_m/zeta_m) d_m + theta_m(R),
>
> so d_m <= eps(R) for all m, and both trajectories exist down to unit scale. The bound does not depend on N or R'.

**R11e.** After the sentence "C_J denotes constants fixed before L." in section 5:

> In Lemma 5.1, p is the momentum at level m, G_i the covariance of the potential in direction i, s(p) = M^2 Delta(p/M) the lattice symbol of -Laplace at the bare spacing, a_i/s the part of the zero alias and R_i the rest [(8.10), p.54]; h and H are given by (8.11), (8.13); H~ is H modified as in (17.2) [p.198], ell the kernel of (H~ - c_d I)^(1/2) [Remark 17.2, p.200], and K_kin = d_1^* H d_1. f_i is the product of the box and line filters, B_M the box filter [p.198]. In Prop. 5.2, P_3, P_4 are the cubic and quartic jets of the one-step action, f the covector of its cubic jet and Q_0 its gauge-completed Hessian [p.84-86].

In row Shapes and in step 6 write "M a multiple of 4T_0" for "M in 4T_0 N". In section 5 say once that M there is a ratio of spacings, not the box side.

## Not covered

The estimates of the text; the proofs of the component documents beyond the uses named above; section 5 after Lemma 5.1 except the solving step, which is correct; the pages behind items 4, 5 and 8 in full; the table of C_0 (read, consistent with check_paper.log); the preprint's proofs; the Lean files (step-a/final was still changing). Nothing here bears on whether (a), (b) or (c) holds.
