# Referee 1: report on TWO_ENDS.md

22 Dec 2026. Internal AI referee; no human has read this. Read: TWO_ENDS.md, check.py, check.log; KERNEL.md with Revision 1; PAPER.md sections 3, 7 and 6.4; TWO_CUTOFFS.md Corollary B with Revision 1; the quoted places of EVIDENCE, ENERGY, STEP, LADDER and the watch file. Own program: ref_check.py, log ref_check.log (15 s, floating point, RESULT OK, ten planted wrong statements caught). check.py was run again: same output as check.log, line by line.

## 1. Verdict

- **Theorems 1, 2, 3 and J are correct as stated.** No false step found. Proofs were redone by hand (section 2).
- **No theorem is empty, but one clause lets the hypothesis swallow the conclusion** (R1), and the tolerance of Theorem 3 cannot be used in Theorem J as printed (R2).
- **Wrong are three claims outside the theorems:** the gain of device 1, which is Answer 6 (R3); the reading of the angle column, which is Answer 5 (R4); the wrapping terms, whose own number at T = 5 is above the whole margin (R5, with a repair).
- The count 37 is a correct subtraction from a starting point that has no support (R6). The list of missing pieces lacks two entries and has two false sentences (R7).

## 2. What was certified

| Statement | Result |
|---|---|
| Theorem 1 | correct. 2 x 8T^4 + 16T^4 = 32T^4. Only half of the hypothesis is used (R1, last part) |
| Theorem J (i), (ii) | correct, given Theorem 3.0 and Lemma 3.1. D(n) <= 30 max S by counting 16 + 8 + 4 + 2 doublings; D <= 192 b n^4 by Jensen (96 b n^4 is enough); 192 e^(512 gamma) = 52255 < 72030; X(b) = 2L/gamma with L = 2^K T |
| Theorem J (iii) | correct: log 2/4.0376 = 0.17167. The conclusion is form (c) of the paper, for b >= b_* only, which is all that (c) asks. It says nothing below b_*, and the continuum still needs step 6 and the listed items |
| Fine box number controlled by the block one | an identity, for every b and K. It needs only the normalised kernel |
| "No positivity of an approximate action is used" | true. Used: rho_2 >= 0, H real, and positivity, trace formula and equal sides for the fine Wilson theory |
| Theorem 2 | correct with all constants, also for functions that are not gauge invariant and that contain time links. F must be real (R8). Tested exactly on 2D SU(2) (55 boxes, extremal F, ratio 1 - 10^-6) and on 3D Z_2 gauge theory with arbitrary functions of all links of a slab (48 cases, ratio 0.9988). Planted e^(P/4): refused |
| Positivity in Theorem 2 | **not needed.** For even n only K^2, K^4, K^6 enter, so a real symmetric kernel is enough. Tested with a transfer operator whose lowest eigenvalue is -0.96 times the highest |
| Theorem 3 | correct: Hoeffding term (2a_s)^2/8, tilt e^(a_s) of the bad part, path argument, continuity. Tested with adversarial terms at P = 1/46 in 2D SU(2): largest ratio 0.047; dropping the first-order term is refused |
| Slab count of nested midpoints (weak point (a)) | correct: a spatial block link uses less than 1 block time, a time link less than 2 (limit reached), for ten steps and any place of the time direction in the order; T >= 2(h+1) follows |
| Tolerances 2.1e-5, 4.2e-6, 1.3e-6, 1.8e-5 and the other entries of the table | all recomputed and correct |
| "The block measure is close to Wilson" is empty | correct in this sense: it implies nothing about P. A better example is the kernel that draws every block link from Haar measure, independently: it is **local**, and the block law is exactly Wilson's at b_0 = 0 on every box. In 2D SU(2) at b = 30, box 4 x 8: P = 0.343, P_H = 0 |
| U(1), bound 0.2575 on the drop | correct; the second relative to the construction, as a statement on the lower limit of b/K(b) |

The meeting table: T*, links, both tolerance columns, "Thm A", "Block" and the step counts are reproduced by ref_check.py. T* above b = 2.84 is two-loop running, not data. The fits for T = 2, 3 were rerun, not redone; the T = 4 slope is a model value.

## 3. Corrections, with exact text

**R1. What the hypothesis contains (section 1, and section 2 after (A5)).** If the block law equals e^(-H_j)/Z_H on both boxes, then rho_j = e^(c_j - H_j) with c_j = log Z(2^K B_j) - log Z_H(B_j), so **2c_1 - c_2 = P(2^K T;b) - P_H**. Given closeness of the laws, "one number v" is therefore the same statement as P = P_H. This is not a flaw, but it must be said: v cannot be read off from the measures. Also, the sentence "Terms that wrap and are known explicitly may be put into H_j" has no limit: with H_j = v|B_j| - log rho_j, e = W = 0, hypothesis (A) is the conclusion.
Replace that sentence by:
> "H_j may also contain a finite list of wrapping terms, fixed in A in advance, with coefficients in given intervals and computed on both boxes by the same rule. Without this limit one could take H_j = v|B_j| - log rho_j, and (A) would be the conclusion."

Add after the "Where the content sits" item of section 1:
> "Exactly: if the block laws are e^(-H_j)/Z_H on both boxes, then rho_j = e^(c_j - H_j) with 2c_1 - c_2 = P(2^K T;b) - P_H. So, given closeness of the laws, 'one number v' says the same as P = P_H. It can only come from a computation of log rho_j by one local rule on both boxes, never from information about the measures."

Add after Theorem 1 (this makes End B easier):
> "Only half of (A1) to (A3) is used: on Omega_1 the upper bound log rho_1 <= v|B_1| - H_1 + |B_1| eps_1 + omega_1, on Omega_2 the lower bound log rho_2 >= v|B_2| - H_2 - |B_2| eps_2 - omega_2. The loss is 16 T^4 (eps_1 + eps_2) + 2 omega_1 + omega_2 + the delta terms, and the unknown errors need not be the same functions on the two boxes. Theorem 3 needs the same functions e^s on both."

**R2. Theorem J does not give the tolerance of Theorem 3.** (B) in Theorem J asks for 32 T^4 eps + ... <= m, the tolerance 1.3e-6 at T = 4. The value 1.8e-5 needs a path in b. That asks for End B at **every** number of steps and at all couplings from the base upwards, not only for large b, and for a base box. Add after Theorem 3:
> "**Theorem J' (chain form).** Let T >= 4 and b_(K0) <= b_(K0+1) <= ... with b_K -> infinity. Suppose the fine box 2^(K0) T passes at b_(K0), and for every K > K0 the hypothesis of Theorem 3 holds for K steps at every b in [b_(K-1), b_K]. Then the box 2^K T passes on this window, for every K > K0. So (i) and (ii) of Theorem J hold for all b >= b_(K0) with K(b) = the least K with b <= b_K, and (iii) if liminf b_K/K > 0.1717. Proof: 2^(K-1) T passes at b_(K-1); doubling; Theorem 3; induction. Compared with Theorem J the price is a certificate at one coupling for the base (K0 = 0: the Wilson box T itself) and End B at all couplings above it, the first steps included."

In Answer 3 replace "1.8e-5 at T = 4, a factor 14 better (Theorems 2, 3)" by:
> "1.8e-5 at T = 4, a factor 14 better, but only for terms that extend over at most one block spacing in time (T >= 2(h+1) for h spacings), and only in the chain form J'. Longer terms keep 1.3e-6."

Write the same condition under the column "eps, Thm 3" of section 4.

**R3. Device 1 is over-stated (Answer 6; section 5, device 1; piece 5).** Theorem 3 has two losses, the first-order response and the second-order term a_s^2/2. Device 1 improves the first only.
- With C <= V eps^2 chi and nothing else, a_s^2/2 <= 1/92 still forces eps <= 3.6e-5 at T = 4: a gain of at most 1.9, not 20.
- The value 4e-4 needs in addition the bound of section 3 on the variance under **all tilts**. The tilted laws are not the positive fine theory, so "It uses only the positive fine theory" is wrong for this half.
- With both, and with the full statement P/V in first order, the second-order term gives eps <= 2.3e-3 chi^(-1/2) at T = 4 and 1.0e-3 chi^(-1/2) at T = 6, not 10^-2. So "up to four orders of magnitude" is at most 3.2, and at chi = 10 about 2.7.
- For the route named there (a side 2T as time): if correlations fall by the factor 0.011 over the side 2T, as a box number of 1/46 suggests, the sum gives chi of about 105 at T = 4 and 355 at T = 6. The tolerance is then 5.3e-5 and 1.1e-5, a gain of about 3 (ESTIMATE).
- "const eps P/V" with one constant for all boxes at one coupling is false in general: in 2D SU(2) the ratio grows like V (b = 2.6: 1.08, 1.63, 2.18 for n = 2, 3, 4). At P = 1/46 it stays below 1 there (0.90, 0.37, 0.18, 0.09 for T = 2, 4, 8, 16). So the statement should be asked at P of about 1/46 only.

Replace Answer 6 by:
> "6. **What would relax the accuracy most:** two bounds together, (a) local expectations in the two boxes differ by P/volume at P of about 1/46, and (b) the variance of the sum of the unknown terms on the full box is at most volume x eps^2 x chi under all tilts exp(s sum e). With both, the tolerance at T = 4 would be about 2 x 10^-3 chi^(-1/2) in place of 1.8 x 10^-5 (ESTIMATE). With (a) alone the gain is at most a factor 2. (b) does not follow from positivity of the fine theory. Neither supplies the missing steps between b of about 4 and 2."

Replace device 1 by:
> "1. **Response of local terms.** Two bounds are needed: (a) C <= V eps^2 chi for the exact theory on B_1, (b) variance <= 16 T^4 eps^2 chi on B_2 under all tilts exp(s sum e^s_x), 0 <= s <= 1. Together: 1.8e-5 becomes 5e-4 to 2e-4 at T = 4 for chi = 1 to 10. With (a) alone at most 3.6e-5. If (a) is sharpened to |<e>_2 - <e>_1| <= const eps P/V, asked at P of about 1/46 only, the limit is set by (b): 2.3e-3 chi^(-1/2) at T = 4, 1.0e-3 chi^(-1/2) at T = 6. (a) concerns the positive fine theory; reading B_1 with a side 2T as time gives by itself chi of about 100, a gain of about 3 (ESTIMATE). (b) concerns tilted laws, for which positivity is not available. Both OPEN."

In the last line of section 5 write "10^-3" for "10^-3 to 10^-2", and "Devices 1 (both parts), 2 and 3". In piece 5 write "**Response bound** (a) and tilted variance bound (b)", known method: "(a) partly; (b) none known to us".

**R4. "Always contains angles of 1.6 or more" is the reverse of what was computed (Answer 5; section 4, "Bad blocks").** check.py solves (number of plaquettes) x (Gaussian tail) = 0.002. At the angle 1.6 the *expected number* of plaquettes in the box is 0.002, so the box almost never contains one. Own numbers:

| b_0 | 1.28 | 1.9 | 2.08 | 2.25 | 2.44 | 2.83 | 4 | 6 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| angle with expected number 1 | 1.38 | 1.25 | 1.27 | 1.31 | 1.37 | 1.46 | 1.57 | 1.66 | 1.78 |
| expected number above 1.6 | 0.08 | 0.003 | 0.002 | 0.003 | 0.005 | 0.02 | 0.3 | 31 | 3e16 |

The conclusion survives for another reason. Replace Answer 5 by:
> "5. **'Rare bad blocks' do not help at the meeting point** (ESTIMATE). In the Gaussian estimate the largest block angle in a box that passes is typically 1.25 to 1.5 for b_0 from 1.9 to 2.8 and tends to 1.8 for large b_0; to keep the excluded probability at 0.002, angles up to 1.6 to 1.8 must be admitted. For a reference law like Wilson's at b_0 of about 2 angles above 1.6 are common: about 8 per cent of the plaquettes in a one-plaquette law with the measured mean. So large fields must be carried as local terms, equal in both boxes."

In "Bad blocks" replace "In the Gaussian estimate the box contains angles of 1.6 to 2.1, half of the group." by "In the Gaussian estimate the largest angle is typically 1.25 to 1.8, and Omega must admit 1.6 to 2.1 to exclude no more than probability 0.002." Rename the column "angle to be admitted (expected number 0.002)".

**R5. Wrapping terms: prefactor one was put in without saying so (section 4).** The numbers 55, 39, 23 and 0.10, 0.014, 0.002 are 32 T^4 e^(-mu T) with E = 1.
- By these numbers T = 5 already fails: 0.014 is above the whole margin 1/92 = 0.0109.
- The table from which mu is taken (KERNEL, linear.log, part B) also gives the prefactor. Recomputed here with another method: the same rates (1.27 and 2.83), and shell(r) = 508 e^(-2.83 r) with noise kappa/b = 8 (Frobenius norm, link variables, units of b), not e^(-2.83 r).
- Two different sizes must be told apart. All values are linear theory, noise kappa/b = 8, b_0 = 2.2:

| T | 4 | 5 | 6 | 7 |
|---|---|---|---|---|
| document (E = 1), 2 omega_1 + omega_2 | 0.10 | 0.014 | 0.002 | 0.0002 |
| abs(W_2) on one plane wave with all block plaquettes <= 1 (lower bound for a sup over such fields) | 0.23 | 0.034 | 0.0041 | 0.00045 |
| typical W_2 under the Gaussian block law, mean and standard deviation | 0.0033, 0.0020 | 0.00007, 0.00014 | 1e-6, 1e-5 | 2e-8, 7e-7 |

As a sup over all fields with plaquettes up to 1 (the half box adds about as much, angles up to 1.6 a factor 2.6), T = 5 is excluded and T = 6 uses most or all of the margin. This sup is not needed: the exceptional fields are very rare, and Omega_j may be defined by W_j itself. Replace the item "Wrapping terms" by:
> "- **Wrapping terms.** Take Omega_j = {abs(W_j) <= omega_j} in (A3); a sup over all fields is not affordable at T <= 6. In the linear theory with noise kappa/b = 8 (mu = 2.83), W_2 is typically 0.003, 0.0001, 0.00001 at T = 4, 5, 6 (referee1, CHECKED). Single plane waves with block plaquettes up to 1 give 0.23, 0.034, 0.004 at b_0 = 2.2; the margin is 0.011. For hard midpoints the typical value is still about 0.4 at T = 6. So noise, or a similar kernel, is a necessity at small T, and T = 5 is the smallest box at which locality gives room. The price is a bound on the probability of abs(W_1) > omega_1 in the exact measure (A4) and of abs(W_2) > omega_2 in the reference law (A5). At T = 2 the blocked action is in effect one function of 1024 links."

Add to (A3): "Omega_j may be the set where this holds." The choice T = 5 or 6 of Answer 4 can then stand; add there "(with wrapping terms bounded in probability, not in sup norm)".
Also "For b_0 <= 2.3 the box has T <= 6" should read "For b_0 <= 2.25".

**R6. The count of about 37 steps.** log2 of T*(12)/6 is 37.1: correct. But 12 is the coupling of a test (6 of 8 fields on 4^4), and KERNEL, Revision 1, item 1 withdrew every threshold drawn from it. "b from about 12 (at best)" brings it back. The count depends on the start:

| start b | 4 | 6 | 8 | 12 | 14 | 20 | 25 | 50 | 147 | 665 |
|---|---|---|---|---|---|---|---|---|---|---|
| doublings to 2.25 | 7 | 14 | 22 | 37 | 45 | 68 | 87 | 184 | 560 | 2571 |

In piece 1 replace "b from about 12 (at best) to 2.2, some 37 of them, the last 8 to 10 with accuracy 4^(-j) x tolerance, on all fields" by:
> "from the coupling b_w where End B stops down to 2.2. No b_w is proved for a repeated step. For illustration: 37 steps from b_w = 12, 87 from 25, 184 from 50, about 2570 from 665. In the last 8 to 10 of them an error made j steps before the end may be 4^j x tolerance (MODEL), on all fields"

The sign matters: the document's own section 4 says that an error j steps earlier counts 4^(-j), so it may be larger by 4^j, not smaller. Moreover 1/4 holds for smooth fields after the constant and the plaquette part are taken out. For an error bounded only in sup norm the count is 16^(+j).
In section 4, "End B, accuracy": 8 steps above T = 4 end at b = 4.2, 10 steps at 4.7 (above T = 6: 4.3 and 4.9), and above 2.84 this is the two-loop MODEL, not EVIDENCE.

**R7. Missing pieces (section 6).**
- *False sentence:* "Without it the other pieces give a lattice gap for b <= b_0 only". End A certifies an interval as long as one drop, for a non-Wilson action. Replace by: "Without it End A gives a gap only at couplings at which a box is certified for the Wilson action itself. It gives nothing between such couplings (that P grows with b is seen, not proved) and nothing at large b."
- *Not in the list, first:* that a local action with small remainder **exists** near all fields. Omega must be nearly everything (R4). It is known for spin systems that exact block transformations can have no quasilocal action at special block fields, although the fine theory is harmless (Griffiths and Pearce; Israel; van Enter, Fernandez and Sokal 1993; quoted from memory, not opened). Add as piece 1a: "**A quasilocal block action on nearly all fields.** log rho_j as a finite list plus a remainder of 10^-6 to 10^-3 per site, uniformly in the number of steps, on a set Omega that contains large block fields. Known method: none known to us; for spin systems there are counterexamples at special block fields. Next task: search the constrained fine theory at fixed rough block fields (all block plaquettes near -1, or alternating) for two competing minima at b = 2.3 to 4." Piece 4 covers regular fields only and is correct for them.
- *Not in the list, second:* the base box and the first steps, if the tolerance of Theorem 3 is used (R2). Add to piece 2: "For the chain form J' also the Wilson box itself at one coupling b_(K0), and End B for every number of steps from there on."
- *Order.* Pieces 1 and 1a belong together and are the largest. That piece 1 is larger than piece 2 is a judgement based on the number of steps; it is reasonable and not proved. Piece 3 is ranked too mildly if 12 is the goal: from b = 665 it means about 2530 steps with uniform explicit constants.

**R8. Small points.**
1. Theorem 2: write "let F be a bounded **real** function". For complex F the reflection must include complex conjugation (planted case: F = iG makes the right side negative).
2. Theorem 2: "with K >= 0 as operator and with a non-negative kernel" can be "with K a real symmetric trace-class kernel, n even"; positivity is not used in the proof.
3. (A3): the sum over all extents r >= T gives omega_j = |B_j| E e^(-mu T)/(1 - e^(-mu)); factor 1.40 at mu = 1.25, 1.06 at 2.83.
4. Threshold 0.058 (table of section 3, device 6): the watch item states a gap on larger tori. The paper says that a gap alone does not imply (c). So these rows support (i) of Theorem J; for (ii) and (iii) a trace bound from 0.058 is needed. Add: "For (ii) and (iii) a trace bound starting from 0.058 would be needed as well."
5. Device 6: factor 2 to 3.3 (Theorem 3: 1.95, Theorem 1: 3.3).
6. Answer 3: "that is several per cent" should read "8, 3 and 2 per cent".
7. "A direct route to (a), through steps 1 and 4 only" is a route to the gap that avoids (a). The bound on 2^K(b) a_N is needed uniformly in N and for unboundedly many R.
8. The threshold of "passes" for one orientation of B_1 is enough. If the order of the sub-steps breaks the symmetry of the axes, End A may use the most favourable short direction.

## 4. Not checked
Theorem 3.0, Lemma 3.1, the construction text and the preprints (quoted); EVIDENCE beyond the numbers used; Theorem A of ENERGY (refereed there; only its numbers were recomputed); the Monte Carlo data. All statements on wrapping terms and Gaussian block angles are linear theory, used far outside its range at b_0 of about 2. Theorem 1 and Theorem 3 were tested in two dimensions only, where nothing wraps.
