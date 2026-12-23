# Referee 6 on PAPER.md, version 9, with APPENDIX, SUMMARY, the front page and the Lean package

23 December 2026, 09:50 to 10:07 (+04). Internal AI referee, not an outside expert. I read PAPER, APPENDIX and SUMMARY completely, the front page, the text of step-b/release/README.md, Frequent.lean, AnyGroup.lean, and the statements and definitions in Gap58.lean, Join.lean (`Construction`), Limit.lean and Box.lean. I built no Lean file and opened no page of OpenAI's text.

## 1. Verdict

**Ready after these changes.** No error in the mathematics, in the constants or in the Lean statement. No text claims the mass gap. The open link is stated as open in the first lines of the front page, SUMMARY, PAPER, APPENDIX and the package README. The changes are two missing conditions in the short texts (findings 1, 2), one section that is behind today's results (3), and wording.

- **Frequent.lean: the statement is right** (section 4).
- **Appendix H, end of step 8 (0.07/R_0 on paper): right** (section 5). It can be called refereed.

Counts: ERROR 0, GAP 3, WORDING 9, REMARK 5.

## 2. Findings

**1. GAP. The coupling of the test is missing in the short statements of the Lean theorem** (README.md line 21; SUMMARY line 15; step-b/release/README.md line 5). The test is taken at the bare coupling of the late period R_j, not at the coupling of the period R_0. Hypothesis (a) of the paper is at beta_N(R_0;b) on a window. Between the two stands step 3 of section 4, which is on paper only. A reader of the short texts cannot see this. Replace

README line 21, "if, for infinitely many of the periods, the box of one physical size R_0 passes the test with 0.058 at infinitely many lattice spacings, then" by
> if, for infinitely many of the periods R, the box of one physical size R_0, **taken at the bare coupling that belongs to R**, passes the test with 0.058 at infinitely many lattice spacings, then

SUMMARY line 15, the two sentences from "*Continuum:*" to "(0.035 is on paper, refereed; 0.07 in Lean.)" by
> *Continuum:* if for infinitely many of the periods R the box of physical size R_0, at the bare coupling that belongs to R, passes with 0.058 at infinitely many spacings, the limit theory has a gap of at least 0.07/R_0 and a unique vacuum. The open inequality above implies this condition by the comparison of two periods, which is proved on paper only. (0.035 is on paper, refereed; 0.07 in Lean.)

Package README line 5, "passes a numerical test at infinitely many lattice spacings" by
> passes a numerical test at infinitely many lattice spacings, at the bare coupling of that period

**2. GAP. README.md line 17: "for larger d, and for groups such as Z_2 and U(1) for every d > 0, it is false."** For SU(2) and d > 0.2575 this rests on LADDER, Corollary 2, which is proved relative to OpenAI's text and only on paper. PAPER line 203 says so since referee5, finding 4; the front page does not. Replace by
> for larger d it is false, relative to OpenAI's text (paper proof, not in Lean); for groups such as Z_2 and U(1) it is false for every d > 0 (quoted)

**3. GAP. PAPER section 9 and SUMMARY line 17 are behind the results of 23 December.** Line 303 ends: "the box number itself may be much less sensitive than this norm, but we know no method to use that". Since then the box number itself was measured (truncation-test/), and a bound that would use this was shown to be false in general (leads/referee_response/, response/). Four lines of work are public and are not mentioned in the paper. Texts: section 6 below. In SUMMARY line 17 replace the last sentence by
> A plan to join the two ends by block steps failed two numerical tests in the form we tried: the remainder is too large in the norm the theorem needs, and short lists of local terms do not reproduce the box number of the blocked theory reliably (T = 2, two couplings).

**4. WORDING. Who has read version 9 and Frequent.lean.** After this report:
- PAPER line 7, last two sentences: "Versions 1, 2, 4, 6, 8 and 9 of this paper were read as a whole by one such referee each (referee1 to referee6); another read the threshold 0.058 and our account of earlier work (prior-art/overlap/referee1). The corrections after the last report have not been read again."
- PAPER line 209, last sentence: "Comments were corrected afterwards, and the form with infinitely many j was added (it follows by passing to a subsequence). A fourth referee read this last file (paper/referee6) and found its statement right."
- PAPER line 186, last column: "statements: one each for the assumptions with the limit, the lattice part, and the rest; one for the final form".
- APPENDIX line 3, last sentences: "In H, steps 1 to 8 are the text of referee4, derived again in referee5 and referee6; step 9 is taken from OVERLAP. The better number at the end of step 8 was read by referee6."
- SUMMARY line 15: "Three internal AI referees read the statements and the list" becomes "Four internal AI referees read the statements, one of them also the list".
- README line 31: "the referee reports on versions 1, 2, 4, 6, 8 and 9".
- Package README line 321, last sentence: "The final text of `Frequent.lean` and `AnyGroup.lean` was read later by a fourth internal AI referee (paper/referee6 in the main folder), who found the statements right. The corrected comments in the other files have not been read again." In line 236 add this section to the list of what was changed after the run.

**5. WORDING. Rows of the front page that can be read as results without a condition** (README lines 20, 24, 26).
- Line 20, "The gap passes to the continuum theory": write "**If** a box passes at one physical size, the gap passes to the continuum theory".
- Line 24, "Unique infinite-volume theory (original test)": write "**If** the original test holds: a unique infinite-volume theory".
- Line 26: write "A gap in the continuum on R^2 x (small twisted torus), SU(2). This is not R^4".

**6. WORDING. EXPERT_SUMMARY.md and REDUCTION.md** (public, superseded) do not say in their first lines that the gap is not proved; the title of REDUCTION.md begins "What is proved so far: the mass gap". In both banners, after "Superseded (23 December 2026).", add
> **The mass gap is not proved.**

In CHANGES.md the same sentence is missing; add to line 5: "In no version is the mass gap proved."

**7. WORDING. APPENDIX line 237.** The seven printed values do not follow from each other: from the printed 3.545 one gets 3.5869 and not 3.588, from 3.848 one gets 4.2169 and not 4.217, from 4.217 one gets 4.9689 and not 4.970. They are right only if the unrounded values are carried on. Replace the heading and the numbers by
> *A better number (checked by two programs, check_rate9.py and referee6/rate6.py).* ... From z = 3.51042 at t = 1 the sizes t = 2, 3, 5, 8, 14, 25 give z = 3.54577, 3.58820, 3.68400, 3.84865, 4.21823, 4.97134 (unrounded values are carried on) and the final slope (4.97134 - 3.13640)/25 = 0.07340.

**8. WORDING. PAPER line 299, "All ranges of the box test named above end between b = 0.3626 and b = 0.91."** Section 7.2 names a range that ends at 1/3 (the base S_0 = 1012), and 7.1 one that ends at 1/(8832 T_0^4). Write "All ranges of the box test named in this section".

**9. WORDING. README line 15.** "within a factor two of each other" belongs to the older theorem only. With 0.058 (L >= 20) and with 0.030 (every L) the boxes may have any shape (PAPER lines 198, 199). After "within a factor two of each other" add "(any shape with the later theorems for 0.058 and 0.030)".

**10. WORDING. README line 34.** "In each folder: ... then `referee1/REPORT.md`" is not true of about a dozen folders, among them truncation-test, vacuum-field, coarse-mc, coarse-weak, evidence and routes-v2. Write "then `referee1/REPORT.md` where there is one; a text without it is not refereed, unless it names a report in `leads/`".

**11. WORDING. README line 27, "Where".** Add the lines closed on 23 December: `coarse/`, `coarse-mc/`, `response/`, `truncation-test/`, `vacuum-field/`.

**12. WORDING. SUMMARY line 15, "One complete run of the check".** Add the number that the other texts give: "(43 files)".

**13. REMARK. The Main Theorem may now carry 0.07 on paper.** PAPER line 87 could read:
> Under (a): m >= 0.07/R_0, proved on paper (Appendix H, end of step 8) and, from (a'), in Lean. With one use of the closing step the numbers are 0.035/R_0 at 0.058, 1.30/R_0 if the bound in (a) is 1/46, and 6.70/R_0 if it is 2^-13 (Appendix H). All are refereed.

Then also: line 177 "0.035/R_0" to "0.07/R_0" and delete "and with 0.07/R_0"; line 185 add 0.07 (one referee, referee6, with his own program); SUMMARY line 5 "0.035/R_0" to "0.07/R_0"; SUMMARY line 15 "(0.035 is on paper, refereed; 0.07 in Lean.)" to "(0.07 is also proved on paper.)". If the authors keep 0.035, findings 4 and 7 are enough.

**14. REMARK. APPENDIX line 232, "C(h) ... increases for h <= 1/4" has no reason given.** One line: C = q(A + B) with q = (1+h)/(1-h), A = (1+h^2) log(1+h)/h, B = -h log h. Here q'/q = 2/(1-h^2) >= 2; A' >= -(1+h^2)/2 >= -17/32, since log(1+h)/h is the integral of 1/(1+ht) over t in [0,1]; B' = -log h - 1 > 0; A + B >= 4 log(5/4) > 0.89. So C'/C >= 2 - 0.60 > 0.

**15. REMARK. leads/referee_response/REPORT.md, section 1:** P = 0.058 belongs to r = 0.02988, not 0.0302 (which gives 0.0586). So 0.684 should be 0.674 there, 0.171 should be 0.1685 and 0.043 should be 0.042. Nothing else changes. The text in section 6 below uses 0.674.

**16. REMARK. REDUCTION.md, first paragraph:** "its Lean release was checked by the Yang-Mills group" has no source, and PAPER 6.3 says that we did not build the release. Delete the words in brackets.

**17. REMARK. Names.** The package README and Gap58.lean show `mass_gap_of_test_058` under "The theorem", while PAPER 6.2 and SUMMARY quote `mass_gap_of_frequent_test_058`. The README explains it at line 51. No change is needed.

## 3. The chain, link by link

| Link | Paper | Lean (step-b/release) | Same? |
|---|---|---|---|
| Construction | C0, C1, C2 of 6.1, facts of the text | the 20 fields of `Construction`, assumed: n N = 1/a_N, n N divides n (N+1); periods R j -> infinity; beta N (R j) >= 0 for large j, then large N; limits N first, then j | yes, as labels. Not compared with the source by me |
| **Open** | (a): limsup_N max over abs(b - bbar) <= eps(R_0) of P at beta_N(R_0;b) < 0.058 | not in Lean | the only open link on this road; (a) is not a hypothesis of the Lean theorem |
| (a) to (a') | step 3 of section 4, by Proposition 4.1 (paper, one referee) | **not in Lean** | said in PAPER 6.1, 6.2; not in the short texts (finding 1) |
| (a') | one integer R_0 >= 1; unboundedly many R; at each, infinitely many N; P(R_0/a_N) <= 0.058 at beta_N(R;bbar) | `1 ≤ R₀`; `∃ᶠ j, ∃ᶠ N, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)`, that is 2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) <= 0.058 | yes: same box, coupling of the late period, same order, same units (a_0 = 1) |
| One box to larger boxes | Theorem 3.0: L >= 256, lambda_2/lambda_1 <= e^(-0.01/L) on sides >= 2L; S(s;w) <= e^(-0.01 s/L), w in [2L,2s]^3; 17 <= L <= 255 for the ratio | `gap_of_one_box_058` (L >= 20, 0.01/L), `gap_of_one_box_058_17` (0.001/L), `tail_of_one_box_058` (L >= 256, T >= L, w <= 2T, with a further factor 1/30) | yes; Lean is stronger by 1/30 in the tail and weaker at L = 17 to 19, as the paper says |
| the same for L >= 10^6 | Appendix H, end of step 8: 0.07 in the limit | `gap_of_large_box_058`, `tail_of_large_box_058`: 0.07/L | yes |
| Gap of the limit | Main Theorem under (a): spectrum in {0} u [m, oo), m >= 0.035/R_0, unique vacuum, one phase, no dependence on the periods | `mass_gap_of_frequent_test_058`: 0.07/R_0, unique vacuum, spectrum of e^(-tH), lower bound for H | constants as stated; one phase, independence of the periods, decay in all directions and a finite mass are on paper only, as the paper says |

Strict and non-strict: (a) has "< 0.058" for a limsup, (a') and Lean have "<= 0.058". (a) gives (a'). Right.

**Sentences that could be read as a claim.** I searched all texts for claims without a condition. Apart from the three rows of finding 5 and the title in finding 6 there are none. Conditional, and clear in context: SUMMARY line 5; PAPER lines 6, 86, 205 and 253; the docstrings of Gap58.lean and Frequent.lean; the title of the package README. The public "About" text says that the gap is not proved.

**Numbers in all texts.** 0.515 (side 65536), 0.91 (threshold 0.0445), 0.8123, 0.81379, 0.6246, 0.672487, 665, 4.037, 0.1717, 0.2575; 43 files, 121 theorems, 41 files through the kernel, 12 planted variants, 2080 declarations; 08:24 to 09:47: the same wherever they occur, and the last group agrees with logs/full-check-final.log (RESULT OK; it lists Frequent.lean and its four theorems). PAPER_v8.md has the checksum given in CHANGES.

## 4. Frequent.lean

**The statement is right and says what the paper and the docstring say.** Read by hand, not compiled by me; the log of the complete run has it.
- *Quantifiers.* `∃ᶠ j in atTop` is "for infinitely many j". As R j -> infinity, these are infinitely many different periods. `∃ᶠ N` at each of them. No uniformity between them is asked.
- *Coupling and box.* `C.β N (C.R j)` is the coupling of the period R_j at the cutoff N; `R₀ * C.n N` = R_0/a_N; `Z ... ![L,2L,2L,2L]` has time side L.
- *Proof.* `extraction_of_frequently_atTop` gives a strictly increasing φ with the test at every φ j; `Construction.subseq` keeps n, β and S and replaces R by R ∘ φ. I went through its 20 fields: those of the form "for large j" go through φ -> infinity, `fn_slab` keeps d_0, `lim_period` is a subsequence of a convergent sequence. So the conclusion is about the same S and the same Hilbert space.
- *Conclusions* 1 to 4 are those of `mass_gap_of_test_058`, word for word, with 0.07/R_0. Point 4 is the bound for H in the form of a difference quotient, with the right sign.
- *Comments.* All correct. "The strongest form" is right within the package: "for all large j" implies "for infinitely many j", and the theorem with 1/46 has a stronger hypothesis and a smaller rate.
- *Not empty, not more than said.* `any_group_058` satisfies the hypotheses with constants only. That the Hilbert space is more than the vacuum line is not asserted; paper and README say so.

AnyGroup.lean, read as well: statements and comments right.

## 5. Appendix H, end of step 8

**The proof is right.** By hand: steps 1 to 6 again (derivative of e, convexity, monotonicity in p, the bound E increasing, the two brackets, three sides then time, the induction). Then:
- Step 6 may start at any size s_0 = tL, because r_s is the largest parameter over w in [2L,2s]^3 with the original L. It asks for z >= m s_0 + c(1 + 1/s_0) and r e^(c/s_0) < h, c = 3C(h). In the limit L -> infinity h may tend to e^(-z), so the slope is (z - c)/(tL), c = 3C(e^(-z)).
- It gives z_s >= m s + c for all s >= tL, so at t'L: z' >= (z - c) t'/t + c. Right. z increases because z > c, and C increases (finding 14), so the next c is smaller.
- z' is increasing in z (its derivative is t'/t - c'(z)(t'/t - 1) > 0, c' < 0). So the number holds for every p < 0.058 too.
- For a fixed w, s -> infinity gives lambda_2/lambda_1 <= e^(-m) on all boxes with sides at least 2L, so on the torus of every period R >= 2R_0. The tail S(R/a_N) needs only some rate, and has 0.035/R_0 from step 8. So step 4 of section 4 applies with m = 0.07/R_0. The errors in 1/s_0 are uniform on the window; the room is 0.0733 against 0.07.

*Own program* (rate6.py; mpmath intervals, not python-flint). First run, before 09:55, 5 seconds: z = 3.5104266, 3.5457748, 3.5881999, 3.6839983, 3.8486539, 4.2182256, 4.9713419; c = 3.1363973; slope 0.07339778. The exact recursion of step 5, without the bound C(h), gives the closing slopes 0.0897 at L = 300 and 0.0922 at L = 1000, so more than 0.07 already at these sizes (double precision). Limit of infinitely many sizes: 0.09601; the paper says "about 0.096". One use: 0.035348; at 1/46: 1.30844; at 2^-13: 6.70195. F changes sign between 0.0594 and 0.0595. Step 7: r_L = 0.029884, c = 3.48345, all conditions hold at L = 256. The recursion closes with 0.058 and 0.01/L at L = 17, 18, 19, 20, 64, 255 and not at 14, 15, 16; with 0.030 and 0.03/L at L = 1, 2, 3, 4, 8. Planted: 0.0734 is not reached; 0.0595 fails.
In that run three of my own test lines failed, none of them against the paper: a wrong divisor in my formula for C_0 (44 for 88; by hand C_0 = 24 pi^2/88 = 2.6917), an interval test for C' that was too coarse near 0 (replaced by the proof in finding 14), and the test behind finding 7. The output of this run is in rate6_run1.txt. The corrected script was started, was paused by the machine's load governor before it printed anything, and was ended; so the corrected version has not been run. The part on the seven sizes was not changed.

## 6. Section 9 and Appendix E

Appendix E and the other items of section 9 stand; nothing found today contradicts them. In PAPER line 303 delete the last sentence ("What this does not exclude: ... no method to use that.") and add these four items after the first one:

> - **The same plan, measured on the box number itself** (truncation-test/TRUNCATION.md; Monte Carlo at T = 2, one author, not refereed). After one block step from the Wilson action the blocked action is replaced by a fitted list of local terms. At b = 2.3 lists of 1, 2 and 4 terms miss P by more than 0.2 in b, lists of 8, 16 and 43 terms by -0.002(9), +0.024(10) and +0.046(10); at b = 2.5 lists of 16 and 43 terms by -0.165(9) and -0.145(11). The plan can afford about 0.08 per step. Longer lists are not better. P is about 2 and 9 there, far above the threshold; larger T, and couplings with P near 1/46, are not decided.
> - **A passing box gives no bound free of the volume** (leads/referee_response/REPORT.md; response/RESPONSE.md, Theorem G, with leads/referee_response2). One would like: if the action changes by at most eps per site, log P changes by at most C eps, with C independent of the box. This is false. In the two-dimensional Ising model at inverse temperature 0.6, in a field chosen so that P = 0.03, a change of the field by 0.071, 0.024, 0.012, 0.0071 at T = 2, 3, 4, 5 gives P = 0.058 (exact transfer matrices). The tolerance tends to 0.674/(2 m* V), V = 2T^2 the number of sites and m* = 0.974, because the weight of the second phase changes by a factor e^(2 m* V eps). For changes inside time slices the general bound t' <= e^(2 V eps) t is proved, t the sum of (lambda_i/lambda_1)^T over i >= 2, and it is sharp up to a few per cent. Bounds free of the volume are proved for scalar fields only, under hypotheses that a passing box does not give.
> - **Splitting off the fine field** (coarse/COARSE.md, Revision 1; one internal referee). P is exactly the sum of a number that depends only on the joint law of the block links of two opposite time slices, and of a fine part, bounded by a conditional variance. If the fine field at fixed block field has a gap of the order of the inverse block size (proved for free fields and convex scalars, open for SU(2)), the first number decides. The two statements together are at least as strong as form 1, so nothing becomes easier.
> - **The vacuum law alone** (vacuum-field/VACUUM.md, Revision 1; leads/referee_vacuum, written independently; Hamiltonian lattice). If the vacuum law moves with b by a flow whose strain is at most c(b) at every field, then -d log m/db <= 1/b + 2 c(b). For SU(2) the mean of 2 c(b) at large b is at least 8/3 on every fixed lattice, and at least 32/3 for one link with frozen neighbours, where form 2 allows less than 4.0376 in all. The bound holds for all levels at once, and flux strings are expected to fall at 2 C_0 = 5.38 (not proved). If so, this certificate cannot give form 2.

These are source statements at their own grade; I checked them against the files and revisions named, and the constant 0.674 by hand. My own program for the Ising example (ising6.py) is written and was not run, for the same reason. The example has two programs by other authors (leads/referee_response/response_ising.py and response/ising.py), which agree on the effect.

## 7. Referee5, finding by finding

| Finding | State in version 9 |
|---|---|
| 1 (L = 17 to 19) | done, line 97; CHANGES marks the old item as withdrawn |
| 2 (very unequal sides) | done, lines 198, 201 |
| 3 (42 and 40 files) | done with the new numbers 43 and 41, line 210 |
| 4 (false for d > 0.2575) | done in the paper, line 203; **not done on the front page** (finding 2 above) |
| 5 (rounding, shared parts) | done, line 280 |
| 6 (why 1/46) | done, line 238 |
| 7 (corrected versions not read) | done, SUMMARY line 17 |
| 8 (interval and chain) | done differently, line 299 ("of the box test" added; finding 8 above) |
| 9 (credit SYLforge's table) | done, lines 97, 280 |
| 10 (L3, first sentence) | done, line 205; the last sentence was left out, rightly |
| 11 (three referees) | done, lines 184, 185 |
| 12 (0.02105) | done, line 9 |
| 13 (which inverse) | done, APPENDIX line 97 |
| 14 (two meanings of b; h) | done, line 43 and Appendix H |
| 15 (0.07 on paper) | done, APPENDIX line 237; refereed here |
| 16 (0.85 to 0.91) | no change was asked |
| 17 (0.1717) | done, line 244 |
| 18 (every shape after the induction) | done, line 252 |
| 19 (two clauses) | done, lines 69, 113 |
| Ten places | 2 to 10 done; 1 done differently (inside the first status item, which is better) |

## 8. Links

links6.py takes every path or file name in 13 texts and looks for it in the working folder and in the public copy. None is missing. Short names (TARGET.md, B_PROOF.md, SEEDS3.md, UNEQUAL.md, WATCH_20261223.md, overlap/referee1, check_all.log) resolve through section 10 or the sentence they stand in. The public repository is at commit 1177fca, the same as the local public copy, and 15 main files are byte for byte those of the working folder. The public front page and the page of the package README open. The front page has no hyperlinks, only paths; the package README has three outside links (elan, Zenodo 25508176, the repository of da Silva Junior). I opened the second: it opens, and it calls itself a reduction, as we describe it.

## 9. Not checked

- OpenAI's text: no page opened. So neither its estimates, nor the page numbers, nor the list `Construction` against the source.
- Lean: nothing built, no proof read except those in Frequent.lean and AnyGroup.lean. I relied on the log.
- The proofs in ML1, ML2, DERIVATIVE, B_PROOF, UNEQUAL, TWO_CUTOFFS, TRANSFER, COVER, LADDER, the seeds, the certificate and explicit-step. Sections 4 and 5 and Appendices A and B were read, not derived again in full; Appendix G only read.
- The proofs in coarse/, response/ and vacuum-field/, and all Monte Carlo numbers. I compared the proposed texts with the files, not with the raw data.
- The Ising table and the corrected rate6.py with my own programs (load governor, see sections 5 and 6).
- Works of others, except the Zenodo page above. The links elan and da Silva Junior's repository were not opened.
