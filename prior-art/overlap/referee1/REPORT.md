# Referee report on OVERLAP.md, sections 1, 2, 3, 5 and 7

22 December 2026. Written by an AI agent acting as referee; no human has checked it. The mass gap is not proved in the reviewed text or here.
PROVED = proof written here or checked line by line. CHECKED = computed. READ = statement read in the source, its proof not checked.

## 1. Verdict

- **Section 1, Theorem 1 (0.058 for L >= 256, 0.055 for L >= 64): no error found.** Every step is certified, with three short additions (section 3 below).
- **Table 1.3 (0.030 at every L >= 1; 0.052 at every L >= 4): correct for every L**, now with two programs for every size.
- **Section 2: correct,** except one sentence that compares it with the old Lemma 3.1.
- **Section 3, Theorem 3 (continuum; 0.035/R_0 at 0.058, 1.30/R_0 at 1/46): no error found,** relative to the construction and to steps 2 and 3 of the paper.
- **Section 5, Theorem 4 (1/70, 0.029, overlap): no error found.** One remark after it is false (E2).
- **1.1, theta = pi: "keep 1/46" is not necessary.** 0.058 holds there too for even L >= 512, by a proof of three lines (E4).
- **Section 7: three statements about the work of others are wrong or unfair** (E1, E2, E3). They should be corrected before the text is used.

## 2. Errors and corrections, most serious first

**E1. "In all of them the box inequality is open" is false (section 7, PAPER and README).** The list includes OpenAI's manuscripts on the Haldane gap and on the two-dimensional O(4) model. There the initial inequality is part of what is proved, and our own paper uses the O(4) case as an example where form 2 holds (section 9). For the spin chain I rely on the related-work page of da Silva Junior ("a uniform spectral gap from two initial purities"); I did not open the manuscript. Misumi's theorem has no box inequality at all. Exact text in 5.1 and 5.4.

**E2. Two statements on the information test are wrong (section 5, last paragraph; section 6, row "Test on two slices").**
(a) *"for the information no bound uniform in the cutoff is proved"* is false. The SYLforge draft, Lemma 5 (Section 5 there), has the upper bound I <= -sum p_j log p_j. It is the known bound of the accessible information of a pure state by its entropy. With it, for even L (first step: Holevo's theorem, quoted; second step: proved here):

    I(L;w)  <=  -sum p_j log p_j  <=  2 log Z(L/2;w) - log Z(L;w)  =  p(L/2;w).

Second step: by concavity sum p_j log(1/p_j) = 2 sum p_j log p_j^(-1/2) <= 2 log sum p_j^(1/2), and sum p_j^(1/2) = Z(L/2;w)/Z(L;w)^(1/2). So the information is bounded by a box number at half the time side. It has no volume factor and no coupling, and it converges when the cutoff is removed wherever Theorem V of UNEQUAL.md covers the boxes (R_0/2;(2R_0)^3) and (R_0;(2R_0)^3). CHECKED on 30 Potts tori.
The same correction applies to information/INFORMATION.md: verdicts 1 and 2 ("the Shannon version has the factor b|w| in its converse"; "proved only for free fields") and "OPEN" in its section 3. Its theorems are not affected.
(b) *The overlap form is not only ours.* The proof of the same lemma of SYLforge is: P >= p_1^2 for the purity P, overlap <= sqrt(p_1), overlap >= e^(-I/2). That is our Theorem 4(i) for the product of the marginals. Their Section 6 also gives e^(-P) itself as an integral of square roots of the joint density. What is left in our text is a general product law, the total variation form, and the limit of log(1+S).

**E3. SYLforge's own step to the continuum is not mentioned (sections 3, 6, 7).** "An information test on one Wilson torus", Section 6, "Refinement" (READ): if a size L <= A_0 D passes at arbitrarily large periods and arbitrarily fine resolutions, all phase gaps are at least 0.01/A_0, under the reconstruction hypotheses of their draft "Exterior powers" (D = sites per unit length). So the step from 0.058 to a continuum gap has an earlier conditional form by the same author. Left to our Theorem 3: the window at one period, the larger constant F, one vacuum and one phase for our limit.

**E4. theta = pi.** PROVED:
> **Proposition H.** Let T be hermitian in all four directions and let Z(n;w) = sum_i lambda_i(w)^n for even n and even sides, with Z > 0 there and depending only on the set of sides. If P(L) <= 0.058 at one even L >= 512, then |lambda_2|/lambda_1 <= exp(-0.01/L) on every transverse box with even sides at least 2L, |lambda_i| in decreasing order.

Proof. Z'(t;v) := Z(2t;2v) = sum_i (lambda_i(2v)^2)^t is positive, depends only on the set of sides, and has weights >= 0 for every integer t >= 1. Its number at L/2 is P(L). Theorem 1 for Z' at L/2 >= 256 gives lambda_2^2/lambda_1^2 <= exp(-0.01/(L/2)). QED
In the same way every row of table 1.3 holds for hermitian T and even L with L/2 in place of L in the first column: 0.055 for even L >= 128, 0.052 for even L >= 8, 0.030 for every even L.
Consequence: at theta = pi, where D(n) >= 4 log(4/3) at every even n, P(L) > 0.052 at every even L >= 8 and P(L) > 0.058 at every even L >= 512, where the partition function is not zero. (With E8: at every even L >= 34.)
What is true in 1.1: the proof *as written* uses odd times, and there step 1 can fail. For levels 1, 0.3, -0.3 one has P(3) < 0.

**E5. The change of hypothesis (a) in PAPER.md is incomplete.** "Credit Theorem 3.0 to SYLforge" is not enough. Theorem 3.0 is the doubling theorem with 1/90 and Lemma 3.1 assumes P <= 1/46. Steps 1 and 5 and Form 1 in section 7.1 use them. Exact texts in 5.2.

**E6. Section 2, last sentence.** "has no lower limit k >= 10" is misleading. D < 2^-13 needs n >= 1250 L here and n >= 1024 L in the old lemma. What improves is that D is bounded from n = 2L on, and at every n.

**E7. Theorem 3 and the bullets after it.** R_0 must be an *admitted* period. In the bullet on Theorem 1 of TRANSFER.md the constant may be 0.035/R_0 in place of 0.01/R_0, because the side R_0/a_N tends to infinity there too.

**E8. L >= 256 is not needed for 0.058.** CHECKED with two programs (outward rounding; mine, and the function `run` of check_purity_a.py): the recursion of step 5 closes from P(L) <= 0.058 for every L = 17,...,255, with gap at least 0.01/L (the constant by my program only). It does not close at L = 16. So 0.058 is enough at every L >= 17. The sentence in 1.2 "this is the only reason for L >= 256" should say that 256 comes from asking the closing conditions at the first step.

**E9. A missing earlier source.** H. T. Rajabu, "A uniform transfer gap and a pressure bound for periodic four-dimensional SU(2) Wilson theory", 12 December 2026 (known to us second-hand, from the related-work page of da Silva Junior): on periodic tori, for b <= 0.45, log of our ratio is below 0.022 for time sides >= 460. This is our P at strong coupling, before SYLforge and before us. It belongs in section 6 (row "Strong coupling") and in PAPER, section 8.

## 3. Step by step

| Step | Finding |
|---|---|
| Setting | Correct for n >= 2 (TRANSFER.md, Lemma 3.1). At L = 1 one needs Z = Tr T at length 1 and sections with a side 1. True: T has a continuous positive definite kernel on a compact space, so Mercer's theorem gives trace class and Tr T = integral of the diagonal. Convention: every site carries six plaquettes, also on sides 1 and 2 |
| 1, parameter r | Correct. Addition: p_1 >= sum p_i^2 > 1/2, which is needed to choose the root |
| 2, time | Correct. Derivative formula, convexity, Jensen and monotonicity in p re-derived: with p = p_1, e = sum p_i^2 the argument p(1-p)/(e-p^2) has the numerator (p-e)^2 + e(1-e), and it is >= 1 because p >= e. Equality for two levels, so this step cannot be improved |
| 3, loss | Correct. All three inequalities re-derived; (1-r^2) log(1/r) = 1.2996 at r = 1/4 and it decreases in r. The proof uses only sum x_i <= r. In that form the claim is false for sums near 0.95 (two levels near 0.47, v near 1: excess 0.2), so r <= 1/4 does real work. Infinitely many levels: by truncation |
| 4, one longer side | Correct. In the isotropic case the two parameters are the same number, 2 log Z(s,2s) - log Z(2s,2s). The first one uses the exchange of axes, the second step 3 at time s. All times used are s, 2s and 2vs, all integers >= L |
| 5, induction, integrality | Correct. 2vs = 2s+1 or 2s+2, so v = 1 + 1/(2s) or 1 + 1/s = u. Every integer shape in [2L,2s+2]^3 comes from one in [2L,2s]^3 by at most three such steps, so no shape between 2L and larger is missed. At s = L only the cube (2L)^3 is needed |
| 6, closing | Correct. C increases: the logarithmic derivative is at least 2 - 0.6. w phi'(w) = 2w(1-w)/((1+w)(1+w^2)) rises up to 1/4. Addition: a continuity argument, since the bound on U_v is used to show that the output stays below b (text in 4.1) |
| First step | For both rows the bound z_s increases from s = L on. For the small sizes this is not so: at L = 1,...,5, with the values of table 1.3, the bound on the excited weight first rises and then falls. It falls from the first step on, by the closing conditions, for every L >= 34. The table is right because it uses the exact recursion |
| Every L | L >= 64: the four conditions are monotone in L, so checking L = 64 and L = 256 proves all larger L. L = 1 to 63: a finite computation, by program A (ball arithmetic) and by my program (integer arithmetic with outward rounding), **both for all 63 sizes.** So 1.3 holds for every L >= 1; the sample of program B is no longer needed |
| Corollary 2 | Correct: 15 terms, all inside [2L,2n]^3 for n >= 2L; 30 e^(-12.5) = 1.118e-4 is below 1.221e-4 and 1.447e-4; 2000 x 30 = 60000 by Proposition A(iii) |
| Theorem 3 | Correct. m s_0 = mu - c/s_0 gives exactly the closing condition. The box (s;(s,s,s)), s = R/a_N >= 2 s_0, lies in the range of Theorem 1. Used from TRANSFER.md: C0 (positive couplings, integer sides, unbounded periods), Lemma 3.1 and (I_1); after that the text is unchanged. kappa_R = exp(-mu' R/R_0) with mu' < mu does not depend on N. The limits p' -> p and b -> R' are allowed because the conclusion holds for each smaller constant |
| "Over 256 sites" | Correct: the side R_0/a_N is an integer that tends to infinity, so the condition removes finitely many N. In Theorem 3 even this is not used, only s_0 -> infinity |
| Theorem 4 | Correct. (i) sqrt(J) is the kernel of T^(L/2)/sqrt(Z); norm sqrt(p_1). (ii) Jensen. (iii) overlap >= 1 - TV, -4 log(69/70) = 0.05756. Consistent with INFORMATION.md, Theorem 1(c) with Revision 1. In the continuum limit 1/68 is allowed: -4 log(67/68) = 0.05926 < 0.05943 |
| Section 4 | Correct. The remark that the four time directions are all needed for unequal couplings is right: in 3 of 4 anisotropic Potts examples the side step fails if only one direction is tested |

**Numbers confirmed:** R* = 0.030642, p* = 0.0594257; margins of both rows; gap constants 0.0353, 0.1118, 0.2462, 0.5484, 0.9171, 1.3084, 6.7019; e^(-0.058) = 0.9436.

## 4. Replacement text for OVERLAP.md

**4.1, step 1,** last sentence: "Proof: p_1 >= sum p_i^2 > 1/2, and sum p_i^2 <= p_1^2 + (1-p_1)^2, so p_1 >= 1/(1+r)."
**Step 6,** after "at v = 1 it equals C(r).": "U_v(r) is continuous in v and equals r at v = 1. As long as it is at most b, it is at most r exp((v-1) C(b)). So if r exp((u-1) C(b)) < b it cannot reach b for v <= u."

**4.2, section 1.1, first bullet,** replace the last two sentences by:
> For hermitian T and even L the same theorem follows from Theorem 1 applied to Z'(t;v) = Z(2t;2v), whose weights are squares. So 0.058 is enough for even L >= 512, 0.055 for even L >= 128 and 0.030 for every even L, with the conclusion on even sides (referee1/REPORT.md, Proposition H). At theta = pi this gives P(L) > 0.058 at every even L >= 512 where the partition function is not zero.

**4.3, section 1.2,** replace "The step is small only if s is large: this is the only reason for L >= 256." by:
> The step is small only if s is large. The value 256 comes from asking the closing conditions of step 6 at the first step. If the recursion of step 5 is run first, 0.058 is enough at every L >= 17 (referee1, two programs).

**4.4, table 1.3,** last column of the row "4 to 63": "recursion of step 5, then step 6. Two programs, all 60 sizes (program A and referee1)". New row before it: "| 17 to 255 | 0.058 | 0.01/L | the same; referee1 for the constant, both programs for the threshold |". Rows 1, 2, 3: "the same, three programs".

**4.5, section 2, last sentence:**
> This replaces Lemma 3.1 of the paper. D(n) is bounded at every n >= 2L and not only at n = 2^k L with k >= 10; D(n) < 2^-13 needs n >= 1250 L (1024 L before).

**4.6, section 3.** In Theorem 3: "Let R_0 be an admitted period with condition Win". Replace "not refereed" by "read by one internal AI referee (referee1)". Add after the theorem:
> SYLforge's draft has a conditional form of this step (its Section 6, "Refinement"): if a box of bounded physical size passes 0.029 at arbitrarily large periods, all phase gaps have a common lower bound, under the hypotheses of the draft "Exterior powers".

In the first bullet: "m_* = 0.035/R_0" in place of "m_* = 0.01/R_0".

**4.7, section 5.** Theorem 4: write "(i), for the product of the marginals, is contained in the proof of (ii) in SYLforge's draft." Replace the last sentence of the section by:
> All three have bounds without cutoff. For the information this is SYLforge's Lemma 5: I <= -sum p_j log p_j, hence I <= 2 log Z(L/2;w) - log Z(L;w), the box number at half the time side. What we have proved only for log(1+S) is that it converges when the cutoff is removed (INFORMATION.md, Theorem 3).

**4.8, section 6.** Row "Test on two slices", second column: "BH Proposition 123, Theorem 63. SY: information 0.029, and in its proof the overlap with the product of the marginals". Third column: "The overlap with any product law, total variation 1/70, and the limit of log(1+S) without cutoff". Row "Passage to the fields", add: "SY, one-box draft, Section 6: conditional, common gap in all phases". Row "Strong coupling", add: "Rajabu, 12 December: our ratio below 0.022 for b <= 0.45 and time side >= 460 (second-hand)".
In section 3, bullet on the logarithmic-time test, add: "Its conclusion is a common gap in every phase; it does not say that there is one phase."

**4.9, prior-art/COMPARISON.md, Revision item 1:** "1/46 stays in our Lean files; for hermitian transfer operators 0.058 holds for even L >= 512." **Item 5:** delete "The overlap form (order 1/2) and" and write "The limit of log(1+S) without cutoff was not found elsewhere; the overlap with the product of the marginals is in SYLforge's proof."

## 5. Section 7: replacement text

### 5.1 PAPER.md, Status, "Prior art"
Accurate as far as the sources could be compared, except for these places.
- Maloney: write "M. Maloney (Zenodo 24628312, 28 November; for SU(3), 1 - e^(-P) <= 1/48, that is P <= 0.0210; abstract only)".
- After the sentence on version 5 insert: "SYLforge's draft has a conditional continuum form of its test (Section 6)."
- da Silva Junior: write "has a Lean proof, over the November construction and for every gauge group in it, that a box of bounded physical size passing at the couplings of infinitely many periods gives a gap and one phase for a suitable refinement; with the threshold 0.058, credited there to SYLforge, since 21 December. We read the statements and did not build the files."
- Sussman and Alpoege: write "derive for SU(2)" in place of "derive", and add "The authors say that the text has not been satisfactorily vetted."
- Replace "None of these works is peer reviewed, as far as we know, and in all of them the box inequality is open at weak coupling." by:

> None of these works is peer reviewed, as far as we know. For Yang-Mills theory in three and four dimensions the box inequality is open at weak coupling in all of them. In OpenAI's models in one and two dimensions it is part of what is proved.

### 5.2 PAPER.md, hypothesis (a) with 0.058
The numbers given (0.058, 0.9436, 0.035/R_0, 1.30/R_0, 6.70/R_0) are right. These texts must change together with them.

**Theorem 3.0:**
> **Theorem 3.0 (one box; SYLforge, "An information test on one Wilson torus", 13 December 2026, Theorem 2; proof in our notation: prior-art/overlap/OVERLAP.md, section 1).** Fix one bare coupling b >= 0. Let P(L) <= 0.058 for one L >= 256. Then S(s;w) <= e^(-0.01 s/L) for all integers s >= L and all integer w in [2L,2s]^3, and lambda_2/lambda_1 <= e^(-0.01/L) on every transverse box with all sides at least 2L.
> *Earlier version, for every L >= 1 (TARGET.md, Theorem 2; machine-checked, 6.2):* if P(L) <= 1/46, then s = S(L;(2L)^3) <= 0.01099 and S(2^k L;(2^(k+1) L)^3) <= (90 s)^(2^k)/90 for all k >= 0.

**Lemma 3.1:** keep the present statement for P(L) <= 1/46 (sections 7 and 8 use it) and add:
> *With 0.058:* if P(L) <= 0.058 and L >= 256, then D(n) <= 30 e^(-0.01 n/L) for all n >= 2L. For n >= 1250 L this is below 2^-13, and S(n;w) <= 60000 e^(-0.01 n/L) for all integer w in [n,4n]^3 (OVERLAP.md, Corollary 2).

**Step 1,** after "is beaten by the square once P <= 1/46.": "Growing the box by one site in the time side and two in the others, instead of doubling it, allows 0.058 (SYLforge)."
**Step 5,** last sentence: "which Lemma 3.1 provides at 2^11 R_0."
**Section 7.1, Form 1:** replace "the box R_0/a_N passes, with a margin that does not depend on N" by "P(R_0/a_N; .) is below 0.058, with a margin that does not depend on N". The word "passes" in forms 2 and 3 keeps 1/46, as in Lean.
**Paragraph "What is earlier",** if (a) is changed: replace "SYLforge allows 0.058 in place of 1/46 when the box has at least 256 sites a side, and at most k phases in place of q^2" by "the threshold 0.058 in (a) is SYLforge's, and their test for several levels gives at most k phases in place of q^2".
**Remark 3.3:**
> "limsup_N of the maximum of tv over the window is below 1/70" can replace the inequality in (a), with the same conclusions; so can "the mutual information of the two slices is below 0.029" (SYLforge). Neither is a weaker condition than (a).

**theta = pi:** replace "The theta = pi statements and the Lean statements keep 1/46" by "The Lean statements keep 1/46. The theta = pi statements hold with 0.058 for even L >= 512 (OVERLAP.md, 1.1)."

### 5.3 PAPER.md, sections 1, 8 and 10
Section 1, item 3, and section 10: accurate. Section 8: the new sentence drops a credit that is still due. Use:
> The preprint has 0.3626 (Proposition 41, Corollary 34; its treatment up to 0.600 is conditional). Larger ranges are claimed in unrefereed preprints that we have not checked: the same box test for b <= 0.6246 on much larger boxes (J. C. da Silva Junior, Zenodo 25303933), and a lattice gap in infinite volume for b <= 0.672487 (Y. Yan, Zenodo 24245672) and, with free boundaries, for b <= 0.81379 (H. T. Rajabu, Zenodo 25434121). H. T. Rajabu also has a uniform gap and a bound on the same ratio on periodic boxes for b <= 0.45 (12 December; second-hand).

### 5.4 SUMMARY.md and README.md
SUMMARY: accurate. Add after "among others": "The initial inequality is proved in OpenAI's low-dimensional models and open for Yang-Mills theory at weak coupling." If (a) changes, the displayed inequality becomes "< 0.058" and "0.0109/R_0" becomes "0.035/R_0"; the 1/46 in the transport paragraph stays.
README: replace "None is peer reviewed, as far as we know, and the inequality is open in all of them." by:
> None is peer reviewed, as far as we know. For Yang-Mills theory in three and four dimensions the inequality is open at weak coupling in all of them; in OpenAI's models in one and two dimensions it is part of what is proved.

After "The passage to the continuum, with one vacuum and one phase: Bhattacharjee et al., and da Silva Junior in Lean over OpenAI's construction (Zenodo 25508176)." insert "A conditional form with a gap in every phase: SYLforge."

## 6. The referee's program

check_referee.py, output check_referee.log, 45 s, run with `python3 -I` (needs numpy). Written from the statements, without code of the reviewed text.
1. Integer fixed-point arithmetic with 160 bits and outward steps of 2^-100: both rows of Theorem 1; table 1.3 for every L = 1 to 300; 0.030 for every L = 1 to 300; 0.058 for L = 17 to 255; the limit of large L; all gap constants. Planted thresholds are rejected: 0.035 (L = 1), 0.050 (2), 0.053 (3), 0.060 (4), 0.0594 (64), 0.0600 (256), 0.0595 (300 and the limit).
2. Search for a counterexample by hill climbing, 4000 starts, one to six excited levels: none to steps 2 and 3; largest excess below 1e-9, at two levels, where there is equality. Planted sharper versions fail.
3. Exact transfer spectra of 2D three-state Potts tori: 16 checks of steps 4 and 2, largest ratio true/bound 0.9965; the chain P/2 <= -log p_1 <= -2 log overlap <= I <= entropy <= p(L/2) on 30 tori.
"Rejected" means that this method does not close there. It does not show that the gap fails above 0.0594.

## 7. Scope

Not checked: the construction; steps 2 and 3 of the paper; Theorem V; the proofs in any outside source. READ in our copies of the sources: SYLforge one-box draft, Theorems 1, 2, Lemma 5, Section 6; logarithmic-time draft, Theorem 1; "Six tori", main theorems; Sussman and Alpoege, box definition and the theorems on one label and on one cutoff; da Silva Junior, documentation and the Lean statements of the bridge, the purity theorem and the single phase. Not opened by me: the works of Bhattacharjee et al. (only their repository page), Grover, Maloney, Remondiere, rStation, Rajabu, Yan, Misumi and OpenAI's low-dimensional manuscripts. For these I compared the text only with the lane's notes.
