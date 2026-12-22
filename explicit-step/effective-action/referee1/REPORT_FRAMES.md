# Referee 1 on ../../frames/FRAMES.md

23 Dec 2026. Internal AI referee with own programs (nothing imported from the folder under review). Read with it: ENERGY.md with Revision 1, KERNEL.md with its Revisions. No mass gap and no uniform statement is at stake in the document, and it says so.

## 1. Verdict

**No false step found in Lemmas 1 and 2, Theorems 1 and 2, Lemma 3 and Theorem 3, as statements about cells of one plane in the limit of long tori.** The numbers of the two- and three-step rows are confirmed by a second program. Five statements around them are wrong or stronger than what is proved; the first two change what a reader may use.

| Item | Verdict |
|---|---|
| Lemma 1, Lemma 2 | correct (derived again; law of the middle of the bridge computed without any reference to the random time) |
| Theorem 1: order of integration, Jensen, unitarity, trace step | correct; the torus factor is far worse than "long in all directions" suggests, and can be improved (F2) |
| Theorem 2 (a), (b) | correct |
| Lemma 3, sums R, S_j, N_j | confirmed: all 18 sums and N = 148, 4048, 80704 agree to every printed digit |
| Theorem 3, rows for one plaquette | confirmed, all six planes, also for three steps |
| **Section 7, sets of blocks** | **wrong as worded: a factor 6 per block is missing (F1)** |
| (D) with 2 Vec(V^(1/2)), range b/S_j, constants 27 and 1.08 | confirmed, and it holds for all larger b (F3) |
| "The accumulation is linear" | numbers confirmed by a different method for 1 to 4 steps; the word "linear" and the reading as a cost are not proved (F4) |
| Section 6, estimate of the number of steps | contradicts the document's own table by a factor of about 30 (F5) |

## 2. Findings, most serious first

**F1. Sets of blocks (section 7).** The certified inequality is q^(1/24) <= 0.01 for a set Y of block *plaquettes* (4 tilings x 6 planes). The text says "P(all *blocks* of Y have a plaquette angle >= th)". A block has six plaquettes, one for each plane. Choosing the bad one costs up to 6 per block, so the certified rows give 6 q^(1/24) = 0.019 to 0.049, not 0.01. Corrected b (rows_six.log): factors 1.25 to 1.30.

**F2. The torus factor in Theorem 1.** e^(12 b k m/n) is a correct bound, but it is 1 only for n far above 12 b m: n of order 6 x 10^5 (one step, b = 12000), 10^7 (two steps, 145000), 5 x 10^8 (three steps, 2.7 x 10^6). With m = total number of active steps and k = total number of cells it is also useless when the cells fill the time direction (k m/n = k). Both points are repaired by R2: use the number of base points active at each time, and spread the holonomy over the whole time line. The condition becomes n^2 >> 30 b m per cell, that is n of 10^4 to 4 x 10^5 for one per cent accuracy in the three cases. Section 0 states the rows without the condition on the torus.

**F3. Item 1 of section 0 says "exactly the constant sum w^2 h^2/(2b)" and "the only trace of the frames is a factor 1 - 2.04/b".** Proved is: sum of b_l (1 - (1 - (w_l h/b_l)^2)^(1/2)), which is larger by the factor 2/(1 + (1 - x^2)^(1/2)), x = w h/b (2 at x = 1); the factor 1 - 2.04/b is proved only where the ends of the bridge are within angle 0.3 (near angle pi the middle is not even defined); flux links on the path add a rotation |y| phi/2; and the torus factor. Section 2 has all of this, section 0 does not.

**F4. "The accumulation is linear in j, of size j/b, not a convergent sum."** Own group-element simulation (Gaussian fields, no expansion): means over the three planes 0.841(1), 0.952(4), 1.07(2), 1.16(8) after 1 to 4 steps, increments 0.111(4), 0.12(2), 0.08(7); the document has 0.84, 0.95, 1.10, 1.22. So the numbers stand. But five values cannot separate a linear law from a slowly convergent one, and the document itself reports that the full second-order difference, with the cross terms, *falls* from 0.8-0.9 to 0.2-0.6. The cost "0.08 to 0.13 times j/b" is an ESTIMATE for one part of the second order.

**F5. Section 6, first paragraph.** "Useful while S_j x 35/b is below about th/4", hence j <= (1/4) log2(th b) - 2.5. In the document's own rows at th = 0.06, S_j x 35/b is 0.21, 0.49, 0.52 while th/4 = 0.015; and the formula allows 0.8 steps at b = 145000 and 1.8 steps at b = 2700000, where two and three steps are certified. What decides is the noise of the quadratic term, 3 S_j/b against th: 0.29, 0.70, 0.74 times th in the three rows.

**F6. Small.** (a) The three-step rows were certified for three planes (two for sets), the text says "all six"; my program ran all six for single plaquettes, so the claim is true. (b) The table of section 0 mixes rows of Theorem C (2400) and Theorem 3; the first needs no long torus. (c) Theorem 3 for arbitrary sets needs sides divisible by 4, 8, 16.

## 3. Theorem 1, step by step

1. *Map.* phi(m)_l = e^(y_l) m_l with y_l a function of the earlier e^(y/2) m: triangular left translations, Haar measure preserved, S unitary whatever the dependence. Correct.
2. *Norm.* |<K_(tau/2) f, S K_(tau/2) g>| <= product of the two norms; then Cauchy-Schwarz for the positive measure of the times. S does not depend on the times. Correct. Kernels are not compared here, so the point repaired by R2 of the ENERGY report does not arise.
3. *Kernel.* In the variables mbar the kernel is p(e^(y/2) U, mbar) p(mbar, e^(-y/2) U'). Integrating the last link first gives e^(b Re(q e^(-y))) because y_l depends only on earlier mbar. The product of these masses is averaged over the *normalised* chain; Jensen is applied once, to the sum over all links. Correct. The means of products Ad(m_1)...Ad(m_k) are taken from the last factor inwards with a bound uniform in the earlier ones, so the errors add. Correct.
4. *Middle of the bridge.* Joint coefficients (2/b) I_nu(b), nu^2 = (r^2+s^2)/2: b(1 - D) = 0.93 to 1.02 for b = 6 to 150 and phi <= 0.3; claimed 2.04. The rotation of the centre is at most 1.004 x |y| phi/2 for |y|, phi <= 0.15; the program allows twice that. Correct.
5. *Trace.* The base vector h breaks gauge invariance only at the base point; the active base time links form a forest and can be set to 1; all operators commute with the projection at the other sites; Hoelder with B_t and P' G_t. Slice factors that change in time go through G_t and Theorem A. Correct.
6. *Use in Theorem 3.* The event c_p <= d is used only through the pointwise lower bound for T/K. Correct. The concentration of the frame clouds uses b - nu of the frame link. Correct.

## 4. Numbers of Theorem 3 (frames_rows.py)

| | document | own program, worst of six planes |
|---|---|---|
| th 0.01, 0.03, 0.06, 0.12, 0.25, one step | 1.7e-4, 8.4e-5, 6.8e-5, 1.0e-4, 1.4e-4 | 1.7e-4, 8.4e-5, 5.8e-5, 5.5e-5, 7.7e-5 |
| 0.01, 0.03, 0.06, 0.12, two steps | 4.9e-5, 3.8e-6, 7.2e-7, 2.7e-5 | 4.4e-5, 3.6e-6, 1.8e-6, 1.0e-4 |
| 0.06, 0.25, three steps | 8.8e-6, 8.8e-6 | 3.6e-5, 3.6e-5 |
| sets, q^(1/24) | <= 0.0081 | <= 0.0081 (worst row 0.03, one step) |

(Differences: other values of d, own optimiser.) Refused: b = 9000 and 4200 (one step), 110000 (two steps). Paths walked link by link and in summed form give the same R to 4e-14. The inequality of Lemma 3 with own blocking code on 8^4, five kinds of fields: largest quotient 0.14 (one step), 0.024 (two steps); R/100 refused. R is double precision with factors 1 + 10^(-9); the label NUMERICAL is right.

## 5. Exact replacement texts

**R1.** Section 7, first line and table: "P(all plaquettes of Y have angle >= th) <= 0.01^|Y| for every set Y of block *plaquettes*, all planes, factor 24 included (NUMERICAL): [table as printed]. For a set Y of *blocks* that each have at least one bad plaquette among their six the bound is (6 q^(1/24))^|Y|; it is <= 0.01^|Y| at b = 2000000, 250000, 78000, 35000 (th = 0.01, 0.03, 0.06, 0.12, one step), 3000000, 720000, 590000 (0.01, 0.03, 0.06, two steps), 12000000 (0.06, three steps)."

**R2.** Theorem 1, right-hand side: "<= exp( (d-1) pi^2 b sum_c m_c/n^2 ) prod_p zeta(b - nu_p)/zeta(b), m_c = number of active steps of cell c." Last sentences of the proof, from "Hoelder:" on: "Hoelder with the set A_t of base points active at time t: at most prod_t |B_t| [Tr(P'_(A_t) G_t^n)]^(1/n). For one closed base line let rho(W) be the partition function with holonomy W, so that Tr(P' G^n) = rho(1) and Tr(P G^n) = integral rho(W) dW. By a gauge transformation at the base points all n time links are e^(X/n) for W = e^X. A plaquette at the line is Re(e^(X/n) A) up to orientation, and the mean over X and -X is cos(|X|/n) Re A >= Re A - |X|^2/(2n^2). There are 2(d-1) n of them, so (rho(e^X) + rho(e^(-X)))/2 >= rho(1) e^(-(d-1) b |X|^2/n). Integrate over X, |X| <= pi: rho(1) <= e^((d-1) pi^2 b/n) integral rho. Take several lines one after the other. QED"
(This argument is the referee's; it should be read once more. The printed bound e^(12 b k m/n) is correct too, with sum_c m_c in place of k m.) Section 0, item 2, add: "All rows for more than one step, and the rows below those of Theorem C, are for the limit of tori long in all directions; with R2 a side n with n^2 >= 3000 b x 2L changes q by at most one per cent."

**R3.** Section 0, item 1, second and third sentence: "In the original Wilson measure, at every b, in every dimension d >= 2, the exponential moment of a flux with moving frames has the constant sum w^2 h^2/(2b), up to the factor 2/(1 + (1 - x^2)^(1/2)), x = w h/b, of the exact form b(1 - cos), and a factor that tends to 1 on long tori. There is no term kappa x 16^j/b and no term proportional to the number of frame links. Where the electric angles are at most 0.3, the frames appear with a factor 1 - 2.04/b per link of the path (and a rotation of at most about |y| phi/2 at flux links on the path)."

**R4.** Section 4, last paragraph, after "NUMERICAL)": "For |h| = x b/S_j, x <= 1, the quadratic term is proportional to b with a ratio below 1.08, and the noise and cloud terms fall as b grows; so the inequality holds for every b above the first of the three values." (Checked up to b = 10^7, 10^8, 10^9: largest excess 3.05, 3.00, 3.00 against log 27 = 3.30.)

**R5.** Section 0, item 3, first sentence: "*Task 2: no sign of convergence of Q over five steps; the increments are compatible with a linear growth.*" and at the end: "This concerns Q alone. The full second-order difference, with cross terms, does not grow in the two steps measured." Section 5, Reading: insert "(ESTIMATE)" after "0.08 to 0.13 times j/b (Q alone)".

**R6.** Section 6, first paragraph: "The bound is useful while 3 S_j/b (noise of the quadratic term) is below about 0.7 th. If S_j keeps growing by 16 per step, this is j <= (1/4) log2(th b) - 1.3 (ESTIMATE; it reproduces the rows at th = 0.06): still order log(th b)."

**R7.** Section 4, Theorem 3, first sentence: "For cells of one tiling class (sides divisible by 2L), in the limit of long tori". Section 8, weak point (3): delete "and a second program for R does not exist"; add "R was recomputed by the referee's program with the same result".

## 6. Scope, and what was not checked

Labels otherwise right: PROVED for Theorems 1, 2 and the paper part of 3; NUMERICAL for all b of more than one step; OPEN for general j. All statements concern SU(2), the Wilson action, d = 4 (Theorem 1: d >= 2), the original measure, large b, and events for block plaquettes; nothing is conditional on neighbouring blocks. Not re-run: the finite model with the quaternion group, the thin-frame column of section 5, the heat-bath table, the fifth step. Section 6, (I2), the sentence after (M) and the count for averaged frames were read as sketches, which is how they are labelled.
Programs: frames_rows.py (rows_1, 2, 3, sets, six, D .log), bridge_check.py/.log, second_order_mc.py/.log and lemma3_test.log. One reader wrote all of them.
