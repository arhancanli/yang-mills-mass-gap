# Changes to PAPER.md (22 and 23 December 2026)

## Version 10 (from version 9 to version 10)

Version 9 is kept as PAPER_v9.md. "Fn" is finding n of referee6/REPORT.md. Version 9 was read as a whole by referee6 (internal AI): no error in the mathematics, the constants or the Lean statement; ready after these changes. The corrections of version 10 have not been read again.

- **F1:** the short statements of the Lean theorem say that the test is taken at the bare coupling of the late period (front page, SUMMARY, package README).
- **F2, front page:** that transport is false for d > 0.2575 is relative to the text, on paper.
- **F3, section 9 and SUMMARY:** the last sentence of the first item is removed; four items on the work of 23 December are added.
- **F4:** who has read version 9 and the final `Frequent.lean` is brought up to date.
- **F5, front page:** three rows now state their condition, or that the space is not R^4.
- **F6:** "The mass gap is not proved" added to the banners of EXPERT_SUMMARY.md and REDUCTION.md, and to this file.
- **F7, Appendix H:** the seven sizes are printed to five decimals; the number is now marked as checked by two programs.
- **F8, section 8:** "named in this section".
- **F9, front page:** the later theorems for 0.058 and 0.030 allow boxes of any shape.
- **F10, front page:** not every folder has a referee report.
- **F11, front page:** five folders closed on 23 December are listed.
- **F12, SUMMARY:** the complete run had 43 files.
- **F13:** the Main Theorem carries 0.07/R_0, on paper and in Lean; 0.035/R_0 is the number with one use of the closing step.
- **F14, Appendix H:** the reason why C(h) increases is given.
- **F15, leads/referee_response:** 0.674, 0.1685, 0.042 and r = 0.02988, with the table column and the predicted value that follow from them.
- **F16, REDUCTION.md:** the unsupported remark that the Lean release "was checked by the Yang-Mills group" is removed.

## Version 9 (from version 8 to version 9)

Version 8 is kept as PAPER_v8.md (sha256 c03b340ced91). It was read as a whole by referee5 (internal AI), who found no error in the Main Theorem, its constants or the complete proofs. Version 9 applies that report and has not been read again. In no version is the mass gap proved. "Fn" is finding n of referee5/REPORT.md, "Tn" its place n for a first reader (section 4 there).

**Added after the final check of the Lean package (23 December, 09:47):** the Lean theorem with the test at infinitely many periods R_j in place of every large one; the result of the one complete run from an empty folder (43 files). Places: 6.2, L3; SUMMARY, "Machine-checked".

*From referee5:*
- **F1, Theorem 3.0:** the constant 0.01 at L = 17, 18, 19 has three programs. The item of version 8 that said "one program" is withdrawn; it undid a correction of referee4.
- **F2, L1:** the theorem with 0.030 covers every shape, so the restriction for 1/46 is removed.
- **F3, L3:** the number of files that passed the second check by the kernel was wrong (40 of 42 then; 41 of 43 in the final text); the other two only import them.
- **F4, L2:** that the hypothesis is false for d > 0.2575 is relative to the text, and on paper.
- **F5, section 8:** what the rounding bound assumes and what the two programs share.
- **F6, 7.1:** why "passes" keeps 1/46: a box that passes still passes after doubling.
- **F7, SUMMARY:** no referee has read the corrected versions of the small-box files.
- **F8, section 8, end:** the interval from 0.3626 to 0.91 is compared with the length of the chain of 7.2, and only ranges of the box test are named.
- **F9, Theorem 3.0 and section 8:** SYLforge's table of thresholds is credited.
- **F10, F11, F12:** L3 begins with "This implication is proved in Lean"; three referees with own programs in the table 6.2; 0.02105 in place of 0.0210.
- **F13, Appendix B:** which inverse belongs to which depth.
- **F14:** the two meanings of b are stated in section 1; the auxiliary number of Appendix H is now h.
- **F15, Appendix H, step 8:** a paper proof of the rate 0.07/R_0, marked as not yet refereed. The seven sizes are checked by a program of our own in ball arithmetic (check_rate9.py, check_rate9.log). The Main Theorem keeps 0.035.
- **F17, F18, F19:** "rounded up" at 0.1717; the gap on every shape after the induction in 7.2; R_0/a_N is even in Remark 3.3, and R_0 in (a') need not be an admitted period.
- **T1 to T10:** the texts are in Status, sections 2, 3, 4, 6.2 and 7.2. The test in the form at the end of 6.1 now has the name (a'). The paragraphs of 6.2 are called L1, L2, L3. T1 stands inside the first status item, not before it, so that "The mass gap is not proved here" stays the first sentence. T3 replaces a sentence that said the same. T8 is run together with the sentence that follows.

*New facts of 23 December:*
- **6.2, 6.1, section 10, SUMMARY:** the Lean statements have been read (step-b/release-referee-lattice, step-b/release-referee-continuum): no error, no hidden, false or empty hypothesis. The files for 0.058 have a complete run (step-a/threshold-058/check-from-scratch.log, 21 files, nothing reused).
- **Credit, T. Grover** (Status, SUMMARY, Appendix F): his paper is about quantum lattice systems, not gauge theories.
- **Credit, SYLforge** (Status, 6.1, section 10, SUMMARY, Appendix F): "Exterior powers and gaps above a finite band", Section 10, has the whole implication on paper, with the order of limits and the quantifiers of our Lean theorem.
- **Section 8, Appendix F:** ranges claimed by others: H. T. Rajabu, 0.8123 on large periodic boxes and 0.46 on boxes with spatial sides from 5 on (before 0.45, second-hand); 109/300 in the repository of the preprint.
- **7.1, Appendix F:** the global formulation in the repository of Bhattacharjee et al., and the exact formula of R. Gounder and S. Schmidt.
- **Status, Appendix F:** the replay of the October release by Y. Liu; the Lean definition of the gap by H. Jiang.

*Shortened to make room:* Status (credits in one place, identifiers in Appendix F); section 1; the paragraph "What is earlier" of section 3; the end of 6.1, now that (a') has a name; the table on weak coupling in section 8 (its rows are in Appendix G, with the sizes added in G.5); section 9 (curvature, one-link and O(4) results only in Appendix E; details of the energy shifts and of the second program for the two-ended plan); section 10 (the column of referees, which are in 6.2 and in the sections; earlier work that the text names at the place); Appendix E, F and G (single sentences); one sentence on the localisation length in step 2.

## Version 8 (from version 7 to version 8)

Version 7 is kept as PAPER_v7.md (sha256 a364335d67b6). Version 8 has not been read as a whole by a referee. No new mathematics in the paper itself: every new number is taken from the file named. APPENDIX.md and SUMMARY.md are changed with it.

*Out of date in version 7:*
- **Section 8, small box 2 x 4^3; section 10; Appendix F; SUMMARY:** b <= 0.91 in place of 0.77, because the longer range is now proved and refereed in parts (seeds/v2/SEEDS2.md to 0.85, seeds/v3/interval/INTERVAL.md from 0.85 to 0.91). P <= 0.0444; gap 0.0123 per step (before 0.0111), and 0.517 for b <= 0.8 (before 0.266 for b <= 0.75). Bounds below 1/46 now up to b = 0.8 (before 0.72). The sentence "A further range, b <= 0.85, is being refereed" is removed.
- *A step made here:* the gap 0.0123 is stated in SEEDS2 for b <= 0.85, from P <= 0.0444. The bound 0.04424 on [0.85, 0.91] is smaller, so the same corollary gives it up to 0.91.
- **Section 8, work of others:** the comparison with 0.672487 and 0.81379 is reworded, because 0.91 is larger as a number but a different statement (finite periodic boxes, not infinite volume).
- **Section 8, last paragraph:** "within four doublings" in place of "within three steps", because the interval now ends at 0.91 (0.547/0.1717 = 3.2).
- **6.2, item 1; Theorem 3.0; table; section 10:** the threshold 0.058 is proved in our Lean files on the lattice (step-a/threshold-058). Version 7 said that no completed check was on record.
- **6.2, item 3; 6.1; table; section 10; SUMMARY:** one Lean package leads from the test with 0.058 to a gap 0.07/R_0 and a unique vacuum (step-b/release). The formula for time slabs is proved there and no longer a hypothesis (step-b/slab). The list of assumptions now has one internal referee (step-b/referee1). Not yet done, and said so: a referee for the new statements, and one complete check from an empty folder.
- **Main Theorem, "Constants in the continuum", Appendix H, step 8:** which number is proved where: 0.035/R_0 on paper, 0.07/R_0 only in Lean. The Main Theorem keeps 0.035.
- **7.1:** the reason for keeping 1/46 in "passes" is that it is enough at every size; the old reason (only 1/46 was in Lean) is gone. The Lean version of form 3 with 0.058 is named.
- **Status, first lines of the appendix:** which version was read by whom.
- **SUMMARY, question 3:** b between 0.91 and about 1.3, before 0.8 and about 1.3.

*Corrected:*
- *(Withdrawn in version 9, F1: three programs have the constant.)* **Theorem 3.0, smaller boxes; Appendix H, step 7:** version 7 said "two programs" for the bound with 0.01 at 17 <= L <= 255. By prior-art/overlap/referee1 (E8) two programs confirm the threshold and one the constant. In Lean the constant 0.01 holds from L = 20 on, and L = 17 to 19 have 0.001. The text now says this.
- **Section 8:** "in simulations" for the end of the test on 2 x 4^3 is now "by simulations and estimates, not by proof", as in SEEDS.

*Clearer for a first reader:*
- Status, prior art: P(L) is written out where the test is first named; "our box" is replaced; Zenodo numbers are left to Appendix F.
- Status, third item: "for one schedule and one bbar", two words not yet defined there, is put in plain words.
- Section 1, reading guide: how short file names are resolved, and where the Lean results are.
- Section 2: "schedule" is defined; "the component documents" is replaced.
- 7.2, 7.3, section 8: "ladder" is explained; "rung by rung" and "steps of the ladder" are replaced.
- 7.3: the theta term is named as a topological term.

*Shortened, because said elsewhere:* section 1 (earlier work on the mechanism, version 5 of the preprint), section 3 (*What is earlier*), step 1 (a remark on one file), step 5 and 7.2 (pointers to Sussman and Alpoege, which stay in Status and section 10), 6.2 (q-level test, now only in Appendix E), section 9 (curvature, numbers in Appendix E), SUMMARY question 3 (tensor renormalisation, in Appendix F).

## From version 6 to version 7

Version 6 is kept as PAPER_v6.md (sha256 8e52165c4454). "Rn" is the replacement n of referee4/REPORT.md, the report on version 6 as a whole. Version 7 applies that report and has not been read again. No new mathematics.

- **R1, R3 (sections 8 and 9):** the two-ended plan was tried and fails in the form stated; the theorem, the measurement and what the measurement does not exclude. The open term in the tail for later steps is named, and no growth law is claimed for it.
- **R2, R4, R5 (section 8; G.5, G.6):** "in any volume" is replaced by the sizes the proofs need; the status of frames and effective-action is "one internal referee"; the decay of the second derivatives rests on a repair without a second reader.
- **R6 (step 2, 6.4 item 7a; SUMMARY, question 1):** what is the same at every period is the function, not its value.
- **R7 (Status, section 1, References, Appendix F; SUMMARY):** classical sources, Sussman and Alpoege before Grover, A. R. Cohen, three more related works. Volume, first page and year of Luescher, of Osterwalder and Seiler, and of the first and last papers of Balaban's series were confirmed by a web search; the papers were not opened. Differences from the text of the report: in section 1 a clause says that the text uses repeated block averaging, because "in this sense" had nothing to refer to; the source of b <= 0.35 (Peev and Dogra) is a draft in their repository, not its README; the entry on Cohen is marked "Page", because the abstract was read for this version. Section 10, step 1, names Sussman and Alpoege too.
- **R8 (Theorem 3.0; new Appendix H):** proof of SYLforge's theorem and of the constants in the continuum. Added to the text of the report: step 9, the proof of the second part of Lemma 3.1, taken from OVERLAP, Corollary 2.
- **R9 (6.1), R12 (section 3, Theorem 3.0, 7.1), R13 (SUMMARY):** constants, the two thresholds and the condition on R_0.
- **R10 (section 8, section 10, SUMMARY):** seeds has one internal referee. A further range, b <= 0.85, is named as being refereed, without details.
- **R11 (SUMMARY, question 3):** applied before this version.
- **R14 (6.2, SUMMARY):** step-b/check.log ends with RESULT OK (21 theorems, standard axioms, two false variants rejected), so the text of the report for that case is used: an abstract implication, with the facts about the construction as hypotheses. step-a/threshold-058/check.log had no result line when this version was finished, so 0.058 stays "no completed check on record".
- **R15 (Status, first lines of the appendix):** which version was read by whom.
- *Reading guide in section 1* (section 6 of the report): the list of complete proofs also names what they quote: a finite computation for L <= 255, the earlier version of Theorem 3.0, and Proposition A of B_PROOF.
- prior-art/COMPARISON.md has a Revision 3: items 1 and 5 of its Revision 2 are superseded.
- 6.70/M under (c), marked in the list below as not seen by a referee, was derived again in referee4, section 2.

## From version 5 to version 6

Version 5 is kept as PAPER_v5.md (sha256 077c80e70418). Version 6 has not been read as a whole by a referee. "Report" means prior-art/overlap/referee1/REPORT.md. No new mathematics: every changed constant is taken from a file named here.

- **Hypothesis (a): 0.058 in place of 1/46** (SYLforge; OVERLAP, Theorems 1 and 3; Report 5.2). Gap 0.035/R_0 at 0.058, 1.30/R_0 at 1/46 (before 0.0109/R_0), 6.70/R_0 at 2^-13 (before 5.2/R_0). Changed with it: Theorem 3.0 (new statement for L >= 256, the finite range from L = 17, the old statement kept as the earlier version), the formula for the constants in the continuum, Lemma 3.1 (second part), steps 1, 4 (periods from 2R_0 on) and 5 (2^11 R_0), the table 6.2, Form 1, and the sentence in 6.1 on a direct lattice proof. "Passes" in forms 2 and 3 keeps 1/46, as in Lean.
- *Under (c): 6.70/M in place of 5.2/M.* The Report does not mention this line. It follows from the line for (a) with 2^-13, because step 6 gives (a) with that bound; the referee has not seen it.
- Remark 3.3: total variation 1/70 (before 1/200), and mutual information 0.029 (SYLforge).
- 7.3: at theta = pi also P > 0.058 at every even L >= 512 (Report, Proposition H), so the remark is no longer restricted to the D form of (a).
- **Credit:** Status, sections 1, 3, 8 and 10 with the replacement texts of OVERLAP section 7 as corrected by Report section 5. Added to them: version 5 of the preprint, Section 13.3, has not been read by us; the Lean proof that transport gives a lattice gap in the list of what we did not find elsewhere. New Appendix F, a dated list of who had what and how we know it. The three-dimensional counter-model of Francescato in 7.3. The nLab sheet on perturbation theory in Status.
- 6.2: what is in our Lean files and what is not, with the state of the files at the time of writing.
- **Section 8:** new box 2 x 4^3 for b <= 0.77 (not refereed); ranges by others; the sentence that 0.3626 was the largest range found elsewhere is removed. Weak coupling is now one table; the statements on the first two stages moved to Appendix G, with the results of kernel, energy-bound, frames and effective-action. The bad-cell bound starts at b = 665 (energy-bound, Revision 1), before 889.
- **Section 9:** the two-ended plan, the independence bound and the logarithmic-time test are added.
- SUMMARY.md: rewritten; question 3 of version 5 is answered by the literature found on 22 December and is replaced; questions 1 and 2 kept, the second with the counter-model.
- README.md of the project: the paragraph on prior art.

## From version 4 to version 5

Version 4: sha256 030e34465956. "R n" is the replacement n of referee3/REPORT.md. R1 to R12 are applied with the texts of the report. Version 5 has not been read again by a referee. New file: APPENDIX.md. The main text is not longer than version 4 (7,852 words by wc).

- Title and Status (R11): "a construction" in place of "the constructed theory"; the text is not peer reviewed, as far as we know; three internal AI referees read versions 1, 2 and 4. The sentence of R11c is worded as "version 5 applies the third report and has not been read again".
- Section 2 (R1): eps(R) is defined, through the error terms theta_m of Proposition 4.1. "Projections" is removed from the list of rules, to agree with Appendix A.
- Section 3: 4.037 with the exact bar 18 pi^2/44 (R8; also in 7.1 and twice in SUMMARY.md); for q = 1, (b) implies (a) (R10d).
- Section 4: constants of (b) are those of TRANSFER (R10e); Proposition 4.1 defines "small support" and the normalised difference, and the reason is the finite range and locality of a step, not the mass (R6).
- Sections 2, 5, 6.4 and 10 (R7): the proofs of Propositions 2.1 and 5.2, the list of words and the prose items 8 to 10 are in APPENDIX.md, A to D. PAPER_v3.md is not needed by the reader. The appendix also has the paragraphs before the table of conditions, which define the symbols of the table, and one line on the symbol A_0.
- Section 6.1 (R9): a direct lattice proof needs steps 1 and 4 and one fixed size R_0; the sentence that this is also the form of the hypothesis of the preprint is removed.
- Section 6.2: label of step-a/ladder (R11d): statements compared by one internal referee, Lean proofs not read. The log of the full check from scratch (14 files, none reused) agrees with the text. Label of Proposition 5.2: two internal referees, a third for the part on aliases, since the third referee read the proof again.
- Section 6.4, item 1 (R10b).
- Section 7: the finite, pointwise variant of form 3 with its sizes and couplings (R2); it is not known that a continuum gap implies form 1 (R2); Z_2 and U(1) with references (R10c); theta (R4).
- Section 8: second stage refereed, five missing pieces, U(1) analogues (R5); small boxes (R10a).
- Section 9: energy shifts (R3); label "one internal referee".
- Section 10: labels (R7, R11d); two references added.
- SUMMARY.md (R12): the implication, the open inequality, the two stronger statements, questions 1 and 2.
- Labels checked against the folders: SHIFT and STAGE2 now have one internal referee each. WEIGHTS, MATRIX and EVIDENCE have none.
- Moved to Appendix E, to keep the length: details of the q-level test in Lean, the caveats on the published Lean release, the numbers of the curvature result, the one-link results and the two-dimensional O(4) model.
- Cut because said elsewhere: the list of the order of choice in section 2 (now in Appendix A); the closing paragraph of 6.4 (each item says where it is used, and 6.1 gives the items by step); the exponent 5/4 in step 6 (6.4, item 5); repeated credits to the preprint in section 3, Remark 3.3 and steps 4 and 7 (they remain in Status, section 1 and section 10); some single sentences.

## From version 3 to version 4

Version 3 is kept as PAPER_v3.md (sha256 eb01737c9140). Not read again by a referee. Sections 1 to 6 keep their numbers; sections 7 to 10 are new or rewritten. New file: SUMMARY.md, one page.

- Status: "refereed" is defined once (one internal AI referee). "No evidence for or against" is removed, since section 9 now cites numerical evidence, marked as proving nothing.
- Section 2: the table of conditions, the order of choice and the list of mismatches are cut; they and the proof of Proposition 2.1 are in version 3, sections 2.1 to 2.3. The glossary of section 1 is cut with them.
- Section 3, hypothesis (b): constants of TRANSFER, B(q) = q + K(q) - 1 = 2, 11, 53 in place of max(q + K(q) - 1, 8q) = 8, 16, 53. The threshold tau_q is now about 10^-22 and 10^-87 for q = 1, 2 (before 10^-56 and 10^-116). (b) is no longer called weaker than (a).
- Section 3, conclusions: under (b) all sequences of admitted periods, not only 2^k R_0. The gap is 5.2/R_0 (before (log 2)/R_0) at the threshold 2^-13, and 5.2/M under (c). A sentence says which Hilbert space is meant. Source: TRANSFER, Theorems 1 and 2, with step 3.
- Lemma 3.1: stated for the box number and the trace tail; the bound on the gap at every period is now in TRANSFER. One sentence on how a passing box gives the trace bound in (c).
- Section 4, step 4: rewritten after TRANSFER (refereed); no bound on unbounded fields is used directly. The slab bounds remain in step 5.
- Section 5: statement and idea only; the full proof is in version 3, section 5.
- Section 6.1: the facts C0 to C6 replace F1 to F7 for step 4; the dependency graph is replaced by a paragraph.
- Section 6.2: Lean paragraph rewritten with the wording of step-a/final/referee1: weights and not the operator; for q >= 2 the q-level test is not weaker at the same size; only the ratio bound is stated for it; what is not covered. New: step-a/ladder, compiled, not refereed.
- Section 6.4: quotations of p.180 added to item 7a; items 8 to 10 (used only for Remark 3.2) shortened; last paragraph restated; no item of 6.4 is needed if the test is proved directly at the couplings beta_N(R;bbar).
- Section 7: the open problem stated once in three forms with the implications. The chain with errors of version 3 is replaced by the transport statement; the finite form is that of ladder/LADDER.md, Revision 1, item 3.
- Section 7.2: version 3 called the finite transport statement "stronger than (c)". It is a statement up to one coupling, so it does not give (c) at all large b; it gives (a) directly. The text now says this.
- Section 8 (new): strong coupling up to b = 0.515, weak coupling (first stage refereed, second not), lower bound on the length.
- Section 9 (new): limits of methods; the two-dimensional O(4) model; numerical evidence.
- Credits: Theorem 67 and Remark 36 of the preprint moved to section 3; polymer expansion and criterion of section 8 credited to the preprint; Shen, Zhu and Zhu; Cao, Nissim and Sheffield; Moncrief, Marini and Maitra; Creutz. List of references added.

## From version 2 to version 3

Version 2: sha256 34ea69094ec8. "R n" is the replacement n of referee2/REPORT.md. All of R1 to R11 are applied. The changes below have not been read again by a referee.

- Status (R3, R8): second referee named; the claim on uniqueness is narrowed to independence of the sequence of periods, for one schedule and one bbar.
- Section 1, item 3 and step 4 (R4): Remark 2 (p. 88) of the preprint credited: it names this construction as a possible case of its theorem.
- Section 1, new part "Names and words used below" (R11a): the component documents, the construction in brief, and the words of the text. Added to the referee's list: depth, trajectory, scalar, constituent, path, tie, support exponent, source power, stage constant, forest sum. New guide for reading.
- Section 2 (R10, R11e): three completions in Proposition 2.1; letters with two meanings in section 5 named; "M a multiple of 4T_0". Section 2.3 shortened: old items 3 and 4 are one item.
- Section 3 (R3): the sentence on Jaffe and Witten says which non-triviality is meant and that not all generalised free fields are excluded.
- Section 3 (R11b, R11c): Theorem 3.0 (the 1/46 theorem) stated in full; K(q) defined.
- Remark 3.3 (R9): its use in place of (a) now has a referee.
- Section 4, step 2 (R5, R11d): Proposition 4.1 (two periods) stated in full; the false count "only four numbers per step" corrected.
- Section 4, step 4: a shorter version of the passage to the continuum (continuum-transfer/final/TRANSFER.md) is mentioned, with credit to Lemmas 12 and 14 of the preprint and marked "not refereed"; the refereed B_PROOF stays the reference.
- Section 5 (R1d, R7, R11e): symbols defined; the precision is written K_kin; power of the sinc factor and the page of the alias bound corrected.
- Section 6 (R1, R6): items 7a (locality of a step), 7b (array recursion), 7c (where the coupling enters) added; the gap under (a) or (b) uses items 1, 2, 3, 7 and 7a; graph and table updated; one quotation corrected; pages 50-51 added to item 8.
- Section 6.2: the Lean entry rewritten from step-a/final (check_all.log ends with RESULT OK), with its limits: weights and not the transfer operator, the test itself only for b <= 1/8832, no independent referee for two files, no infinite volume and no continuum.
- Section 7, item 2 (R2): the ladder restated as chains with free couplings; credit to Definitions 19 and 21 (pp. 238, 241-242); said not to be weaker than (c); present status added from ladder/LADDER.md with its Revision 1.
- Section 7, item 8, and section 8 (R8): brought up to date.
- Shortened for length: the text on the limits of Remark 3.2 in step 2, Remark 3.3, the checks in sections 5 and 8, items 3, 4 and 7 of section 7.

## From version 1 to version 2

Version 1: sha256 5d9a340ec4eb. "R n" is the row n of the verdict table in referee1/REPORT.md. No item below has been read again by a referee.

- Status: version 1 had one internal AI referee; this version applies the report and has not been read again; "none" entries are in sections 6 and 8.
- Status, prior art (R6): the preprint is described with its full scope (same quantity P, every compact simple group, larger boxes, continuum spectrum, unique vacuum, one phase, Theorems 11, 12, 14, 15).
- Status, prior art (R6): removed credits for results that this paper does not contain.
- Status and section 7, item 7: the published objection (PhilArchive NIETOA-3) has been read; its two substantial points are stated, with what follows here and what does not.
- Section 1 (R6): the one-box mechanism is credited to the two-dimensional O(4) manuscript and the preprint; the passage to the fields is credited to the preprint under its hypothesis.
- Section 1: the first thing to supply is now the comparison of couplings at two periods; the continuum limit of the box numbers is no longer needed.
- Section 2.1 (R2): separate letters, r_m for the localisation length and zeta_m for the coupling-disk radius; the report writes rho_m, but rho is the representation here. One line says why the S34 sum converges.
- Section 2.1: the rate in Theorem A is written alpha, since d is the weight of a field; harmless double letters are listed.
- Section 2.1 (R1): S'' is asked only above the reference level m_d; "source hulls small" is removed from Per.
- Section 2.1 (R4): the loop bound Y_m is listed among the stage constants of (s3).
- Proposition 2.1 (R1): repaired order (family, reference level m_d, constants, small hulls), weights <= j-3 at index j, with proof; it affects only the uniqueness across periods.
- Section 2.3, item 2: the gap constant holds for admitted R >= 2^11 R_0, not for every period.
- Section 2.3, item 5: the referee's abstract example (ratio bound without trace bound) is cited.
- Section 3 (R3): hypotheses (a) and (b) use limsup in N of the maximum over the window; checked against P1, Theorem W, B1, ML2 Theorem 3 and Corollary B, which use only "the test holds for all N >= N_0 on the window".
- Section 3 (R6): source of (a) and of the conclusions named (preprint, Theorems 12, 14, 15), with the differences.
- Lemma 3.1 (R6): "new here" replaced by "written for this paper", one internal referee; range of periods stated; prior form named.
- Remark 3.2 (new): the limits exist, are not used, and rest on three more prose inputs.
- Remark 3.3 (new): the one-torus test with total variation 1/200; its use in place of (a) is marked not refereed.
- Section 4, step 2: P1 on cubes is separated from the limits of box numbers.
- Section 4, step 3: no limit in N is used.
- Section 4, steps 1, 4, 7 (R6): references to the preprint added; step 4 says R >= 2^11 R_0 and that the q-level test enters directly.
- Section 4, step 6: ends in the limsup form; the role of the scalar bounds ML1 (c), (c') is stated.
- Section 5: no longer described as closing the only undisplayed input; read-off 2 is one of several.
- Lemma 5.1 (ii) (R4): the three missing points are written out (phase, extra factors, range of the alias momentum); (iv) notes that s depends on the depth.
- Proposition 5.2: count of the powers of bh_K written out; status "one internal referee"; the remark on weaker rates is removed for length.
- Section 6.1 (R5): new graph with arrows, including Lemma 3.1 to uniqueness, P1 and reflection positivity to Theorem A, and the q-level test directly to step 4.
- Section 6.2 (R5, R6): grades updated; "own Lean" explained; prior forms named; definitions read by an internal AI referee and by no human; step-a/final described as in progress and not used.
- Section 6.4 (R3): list completed (mirror average, scalar convergence, startup disk on unequal boxes) and split into inputs of the Main Theorem (1 to 7) and of Remark 3.2 only (8 to 10).
- Section 7, item 1 (R6): the preprint also leaves its inequality open.
- Section 7, item 2 (new): the ladder form as an open problem with its margin, marked not refereed.
- Section 7, item 4 (R6): the preprint's limit log 2 and its stronger result on wider boxes are named.
- Section 8 (R5, R6): referee column updated; new column with the earlier statements of the preprint.

- Version 5, after its completion (coordinator): section 8, "for the set {cell action <= 2}" added to the sentence on b = 26, and "bad cell" defined.
- Version 5, after its completion: the five replacement texts of step-a/ladder/referee1/REPORT.md (P1 to P5) are applied in sections 6.2, 7.1, 7.2 and 7.3. The finite variant of form 3 follows from form 3 (section 7.2 said that it is not a special case); the range of d for which form 3 is open or false is stated; first-order transitions for SU(N), N >= 5, are added. SUMMARY.md repeats none of the corrected claims and is unchanged.
