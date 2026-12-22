# The threshold 0.058, and what in our text others already have

22 December 2026. Written by an AI agent; no human has checked it. **The mass gap is not proved here or in any source compared here.** Every source below is, as far as we know, not peer reviewed.
Marks: PROVED = full proof here or in the file named, relative to what is stated. CHECKED = computed. READ = we read the statement in the source, not its proof. PAGE = we read only a web page, abstract or README. WATCH = taken from sources/watch/WATCH_20261222.md.
Notation: Z(n;w) = periodic Wilson partition function, time side n, transverse sides w. P(L) = 2 log Z(L;(2L)^3) - log Z(2L;(2L)^3). S(n;w) = sum over i >= 2 of (lambda_i/lambda_1)^n. "The construction" = OpenAI, "Continuum Yang-Mills theory", 15 November 2026.

## 0. Answers

1. **P(L) <= 0.058 for L >= 256 is right.** We found no false step in the proof (SYLforge, "An information test on one Wilson torus", 13 December 2026, Theorem 2). Sections 1 and 2 give it in our notation, with every inequality re-derived and the arithmetic done by two programs of our own.
2. **It carries over to the continuum, and there the condition on L costs nothing:** a box of fixed physical size has more than 256 sites on every fine lattice. In the continuum the same proof allows every value below 0.0594, and at our old value 1/46 it gives a gap of 1.30/R_0 in place of 0.0109/R_0 (section 3).
3. **Our q-level test is not new either.** SYLforge has a test for at most k low levels with at most k phases in the limit (13 December). It is better than ours in the number of phases and in the constants.
4. **What we found only in our text** (section 6), all in four dimensions and relative to the construction: the comparison of two periods at one bare coupling, hence a test at one period on a window of couplings; convergence of the box number; independence of the sequence of periods; the comparison of two lattice spacings with the exponent 3/2. For the last three a three-dimensional version is earlier (Sussman and Alpoege).

## 1. The theorem (credit: SYLforge) and its proof in our notation

**Setting.** Z is positive on integer boxes, depends only on the set of its four sides, and Z(n;w) = sum_i lambda_i(w)^n with lambda_i >= 0 for every integer n >= L. This holds for the isotropic Wilson action of every compact group.

> **Theorem 1 (SYLforge).** Let L >= 256 and P(L) <= 0.058. Then for all integers s >= L and all w in [2L,2s]^3: S(s;w) <= exp(-0.01 s/L). On **every** transverse box with all sides at least 2L: lambda_2/lambda_1 <= exp(-0.01/L). The same holds for L >= 64 with 0.055 and 0.03.

L need not be even here. Evenness is needed only for the test on two slices (section 5).

**Step 1, one parameter for the purity.** Let p_i = lambda_i^n/Z and e^(-P) = sum p_i^2 > 1/2. Define r in [0,1) by P = phi(r), phi(r) = 2 log(1+r) - log(1+r^2). This is the ratio of two levels that would give the same P. Then S <= r. Proof: sum p_i^2 <= p_1^2 + (1-p_1)^2, so p_1 >= 1/(1+r).

**Step 2, time.** r(un) <= r(n)^u for real u >= 1. Proof: with e = e^(-P),
de/dlog n = 2 sum_{i<j} p_i p_j (p_i - p_j) log(p_i/p_j). Keep the pairs with i = 1. The function x -> (p-x) log(p/x) is convex, so Jensen gives de/dlog n >= 2p(p-e) log[p(1-p)/(e-p^2)], p = p_1. For fixed e this increases in p, because the argument of the logarithm has derivative with numerator (p-e)^2 + e(1-e) > 0. So its least value is at p = 1/(1+r), the two-level case, where it says dlog r/dlog n <= log r. Hence (log r)/n does not increase. QED

**Step 3, loss.** If r(n) <= 1/4 and v >= 1, then v log Z(2n;w) - log Z(2vn;w) <= v log(1+r^2) - log(1+r^(2v)). Proof: put x_i = (lambda_i/lambda_1)^n for i >= 2, sum x_i <= r, S_b = sum x_i^b. The left side is v log(1+S_2) - log(1+S_2v). Its derivative in x_i is 2v E(x_i), E(x) = x/(1+S_2) - x^(2v-1)/(1+S_2v).
E increases on [0,r]: (2v-1) r^(2v-2) <= exp((2v-2)(1+log r)) <= exp((2v-2) r^2 log r) <= (1+S_2v)/(1+S_2). The second inequality is (1-r^2) log(1/r) >= 1, true for r <= 1/4 (value 1.2996 there). The third is Jensen with weights proportional to 1, x_i^2, and x log(1/x) increasing below 1/e. So moving mass to the larger coordinate, and adding mass, never lowers the left side; the maximum is at one coordinate equal to r. QED

**Step 4, one longer side.** Let two sides be s (time) and 2s, the others fixed, and let 1 <= v <= u = 1 + 1/s with 2vs an integer. From log Z(s,2vs) <= v log Z(s,2s) (a sum of v-th powers is at most the v-th power of the sum),

    2 log Z(s,2vs) - log Z(2s,2vs) <= v [2 log Z(s,2s) - log Z(2s,2s)] + [v log Z(2s,2s) - log Z(2s,2vs)].

The first bracket is phi of the parameter in the first direction. The second is step 3 in the other direction, at time s, on a section with a side 2s. If both parameters are at most r, the new one is at most U_v(r) = phi^(-1)(2v log(1+r) - log(1+r^(2v))), which increases in v and r.

**Step 5, induction.** Let r_s be the largest parameter at time s over all w in [2L,2s]^3. To reach the sides 2s+1 and 2s+2, lengthen at most three sides, one after another; both inputs of step 4 have one long side less. Then use step 2 on each new section: r_(s+1) <= (U_u(U_u(U_u(r_s))))^u. At s = L the only box is the cube (2L)^3, so r_L = phi^(-1)(P(L)).

**Step 6, closing.** Let C(b) = (1+b)/(1-b) [(1+b^2) log(1+b)/b - b log b], increasing for b <= 1/4. Then U_v(r) <= r exp((v-1) C(b)) while input and output are at most b: the derivative of log U_v in v is a quotient whose numerator falls with v and whose denominator w phi'(w) rises for w <= 1/4, and at v = 1 it equals C(r).
So z_s = -log r_s satisfies z_(s+1) >= (1+1/s)(z_s - c/s), c = 3C(b). If z_L >= mL + c(1+1/L) with m > 0 and r_L e^(c/L) < b, then z_s >= ms + c(1+1/s) for all s >= L, z_s increases, and the bound b is never reached. Taking s-th roots on a fixed section gives the gap. QED

**Arithmetic (CHECKED, both programs).** L >= 256: r_L <= 0.0299, b = 0.0305, c = 3 x 1.162, m = 0.01/L; margins 3.0e-5, 8.5e-4, 1.9e-4, 2.8e-4, all positive. L >= 64: 0.0283, 0.03, 3 x 1.160, 0.03/L; margins 1.3e-5, 1.1e-3, 1.2e-4, 5.2e-4. The conditions get easier as L grows.

### 1.1 Referee's points
- No step uses more than the setting. The proof uses **every** integer time s >= L, so T >= 0 is needed, not only T hermitian. Our Theorem 2 of weak-target/TARGET.md uses doublings only and covers hermitian T at even L. **So the statements at theta = pi keep 1/46.**
- All four directions must have the same law. Otherwise P must be small for each choice of the time direction. The patterned couplings of core/CORE.md show that this matters.
- A form of this theorem for the Wilson action of every gauge group of the construction has a Lean proof by J. C. da Silva Junior (21 December). We read the statement and did not build it.

### 1.2 Where the factor 2.7 comes from, and why L must be large
Our proof doubles the box at once: each of three sides costs a factor 2 in S to first order, and doubling the time then squares S. The balance (8S)^2 = S gives S = 1/64. Growing the box by the factor k instead gives S = k^(-3k/(k-1)), which rises to e^(-3) = 0.0498 as k -> 1.
Our TARGET.md 2.1 names this limit as a model remark; the SYLforge proof carries it out with k = 1 + 1/s, the smallest step an integer box allows. The step is small only if s is large: this is the only reason for L >= 256. A second, smaller gain is step 1, which avoids turning P into S and back at every step.
Terms of higher order lower e^(-3) to R* = 0.030642, the root of -log R = 3C(R). So this method ends at **P = phi(R*) = 0.0594257** as L -> infinity (CHECKED, both programs). No threshold can exceed 2.66 in four dimensions (TARGET.md).
*In box size the gain is small.* Where P falls like exp(-n/xi), going from 0.058 to 1/46 costs about one correlation length xi (MODEL).

### 1.3 Every size (their table has rows for L = 1, 2, 3, 4, L >= 64 and L >= 256)
| L | P(L) at most | gap at least | how |
|---|---|---|---|
| >= 256 | 0.058 | 0.01/L | proof above |
| >= 64 | 0.055 | 0.03/L | proof above |
| 4 to 63 | 0.052 | 0.049/L | recursion of step 5, then step 6. Program A: all 60 sizes. Program B: L = 4, 5, 9, 17, 33, 63 |
| 1, 2, 3 | 0.030, 0.044, 0.049 | 0.055/L, 0.050/L, 0.068/L | the same, both programs |
So **P(L) <= 0.030 is enough at every L >= 1**, and 0.052 at every L >= 4. The row "4 to 63" is ours; the rows for single sizes and the method are SYLforge's. For L = 1 the trace formula is needed at length 1 too.

### 1.4 Tests (CHECKED, floating point)
Steps 2 and 3 hold on 49104 random spectra, and slightly sharper false versions fail 24025 and 21189 times. Step 4 holds in 18 cases of the 2D Ising model with exact transfer spectra (largest ratio true/bound 0.998). Steps 4 and 5 hold in 36 checks of the 4D massive lattice scalar (0.998). A scalar with P(64) = 0.055 has gap 5.87/L; the theorem certifies 0.03/L.

## 2. What it gives on the lattice at one coupling

**Corollary 2. PROVED.** If P(L) <= 0.058 and L >= 256, then D(n) = 16 log Z(n;n^3) - log Z(2n;(2n)^3) <= 30 exp(-0.01 n/L) for every n >= 2L. For n >= 1250 L this is below 2^-13, and S(n;w) <= 60000 exp(-0.01 n/L) for all integer w in [n,4n]^3.
Proof. D is a sum of 8+4+2+1 = 15 terms p(n;w), w in {n,2n}^3, inside [2L,2n]^3, and p <= 2S. 30 e^(-12.5) = 1.12e-4 is below 2^-13 = 1.22e-4 and below 1/6912; then Proposition A(iii) of continuum-transfer/B_PROOF.md. QED
This replaces Lemma 3.1 of the paper, holds at every size n and not only at 2^k L, and has no lower limit k >= 10.

## 3. The continuum

Put F(R) = -log R - 3C(R), decreasing on (0,1/4], F(R*) = 0, p* = phi(R*) = 0.05942.

> **Theorem 3 (one box; SYLforge's theorem put into our chain). PROVED relative to the construction and to the steps of the paper named in the proof; not refereed.** Let R_0 satisfy condition Win and let p = limsup_N max over |b - bbar| <= eps(R_0) of P_N(R_0;b). If **p < p***, all conclusions of the Main Theorem under (a) hold, with
> **m >= F(phi^(-1)(p)) / R_0.**

| p below | 0.058 | 0.055 | 0.05 | 0.04 | 0.03 | 1/46 | 2^-13 |
|---|---|---|---|---|---|---|---|
| m R_0 at least | 0.035 | 0.111 | 0.246 | 0.548 | 0.917 | **1.30** | 6.70 |
| before | | | | | | 0.0109 | 5.2 |

Proof. Take p < p' < p*, R' = phi^(-1)(p'), and b slightly above R' with mu = -log R' - 3C(b) > 0. The lattice side is s_0 = R_0/a_N -> infinity. So for large N, uniformly in the window, r_(s_0) <= R', R' e^(c/s_0) < b, and step 6 applies with m s_0 = mu - c/s_0.
Step 3 of the paper brings the test to the couplings beta_N(R;bbar) for all admitted R >= R_0. For R >= 2R_0 put s = R/a_N, w = (s,s,s), which lies in [2s_0,2s]^3. Then lambda_2/lambda_1 <= exp(-m) and S(s;w) <= exp(-(mu - c/s_0) R/R_0), which tends to 0 with R and is bounded independently of N.
This is the input (I_1) of continuum-transfer/final/TRANSFER.md 3.5, and only (I_1) is used from there on. Let p' -> p and b -> R'; the spectrum is closed. For independence of the periods the input is D < 2^-13 at the couplings beta_N(R;bbar); Corollary 2 with mu in place of 0.01 gives it at a multiple of R_0. QED

- Theorem 1 of TRANSFER.md becomes: (T) with 0.058 in place of 1/46, m_* = 0.01/R_0; finitely many cutoffs with R_0/a_N < 256 are dropped. This version (test at the coupling of each later period) is already in Lean by da Silva Junior, for every gauge group of the construction, for a refinement that the proof chooses.
- With "< 0.058" for the limit of P_N the inequality is still one inequality without cutoff (two-periods/unequal, Theorem V).
- Hypothesis (c) and the exponent 3/2 do not change: only the constant in front of the length changes. Hypothesis (b), q >= 2, does not change.
- A weaker hypothesis than any fixed box is stated in SYLforge, "A logarithmic-time test", Theorem 1 (READ): on the cube of period R it is enough that Z(t)^2/Z(2t) at the time t = c log R grows more slowly than exp(R^delta) for every delta > 0 (we rephrase); the gap is then at least 3/c. We did not check its proof. It should be refereed next.

## 4. Unequal shapes

- **The conclusion** holds for all transverse shapes with sides at least 2L. Our Lean theorem and TARGET 2.1 have sides within a factor two of each other.
- **The test box** is already unequal, (L;2L,2L,2L). Its number has a limit in the construction (UNEQUAL.md, Theorem V), so no cube test is needed.
- **Other test boxes** (L;kL,kL,kL), k not 2: the proof does not carry over as it stands. Step 4 reads the box with sides 2s and 2s in the other direction, so 2s must be an allowed transverse side at every s from L on; the range [kL,ks] contains 2s at s = L only for k = 2. For wide boxes the result of Bhattacharjee et al. (v4, Theorem 67) is the one to use.
- **Unequal couplings:** P must be small for each of the four time directions.

## 5. The test on two slices

Let L >= 256 be even, J the joint law of the spatial links on the slices 0 and L/2 of L x (2L)^3, BC(J,Q) = integral of sqrt(JQ).

> **Theorem 4. PROVED.** Each of the following gives P(L) <= 0.058, hence Theorem 1.
> (i) BC(J, q1 x q2) >= e^(-0.0145) = 0.98561 for some product law. (ii) Mutual information of the two slices at most **0.029** (SYLforge). (iii) Total variation distance between J and some product law at most **1/70**, in place of our 1/200.

Proof. sqrt(J) is the kernel of T^(L/2)/sqrt(Z), whose largest singular value is sqrt(p_1). So BC <= sqrt(p_1), and P <= -2 log p_1 <= -4 log BC. This is (i). For (ii), BC(J, nu x nu) >= e^(-I/2) by Jensen; for (iii), BC >= 1 - TV, and -4 log(1 - 1/70) = 0.05756. QED
(i) is implied by the other two. (ii) and (iii) are not comparable. In the continuum the exact limits of the argument are 0.0297 for the information and 0.01474 (so 1/68) for total variation.
The information form is the more generous one for typical laws, because I <= 0.029 allows a total variation up to 0.12. The forms (i) and (iii) keep one advantage: log(1+S) and BC have cutoff-free bounds and log(1+S) has a limit in the construction (INFORMATION.md, Theorems 1 and 3), while for the information no bound uniform in the cutoff is proved.

## 6. Overlap, result by result

Short names. **OAI**: OpenAI, Haldane gap manuscript, 24 September, released 6 October 2026. **SA**: Sussman and Alpoege, 3D manuscript YM3_II, 1 November (WATCH), Definition 19.1, Theorems BK, BL, BM (READ). **Gr**: Grover, arXiv:2611.07400, 5 November (PAGE, first 40 per cent). **BH**: Bhattacharjee et al., preprints.org 202611.1282, v1 12 November, v4 8 December (READ in part), v5 (README of their repository only; dated 21 December there, 18 December on da Silva Junior's page).
**Re**: Remondiere, Zenodo 24287758, 16 November (PAGE). **Ma**: Maloney, Zenodo 24628312, 28 November (PAGE). **rS**: rStation note 4, 2 December (PAGE). **SY**: SYLforge, 13 December (READ). **dS**: da Silva Junior, Lean files, 16 to 22 December (statements READ, not built). Ours: 22 December.

| Our result | Who has it, in which form, since when | Left in our text |
|---|---|---|
| **One box passes, gap on all larger boxes at the same coupling** | OAI (one dimension). Gr: every dimension, cubic ratio, 1/450 for 3+1 dimensions. BH: our box, 1/4097. Re: cubes, D <= 2^-9. **Ma: our box, 1 - e^(-P) <= 1/48, that is P <= 0.02105, gap 0.0408/L, for SU(3).** rS: cubes, 1/69, every torus shape. SY: 0.058 | **Nothing.** 1/46 is within 4 per cent of Ma, 24 days later and with a smaller gap |
| **Passage to the fields** | BH Theorems 14, 15 (8 December). Re: under convergence hypotheses. **dS: Lean, over the November construction, for every gauge group there; gap 16 December, one phase and vacuum 20 December.** BH v5, Section 13.3 (Proposition 13.14, Theorem 13.15, Corollary 13.17): for constructions on symmetric tori such as OpenAI's | **Nothing of substance.** Decay in every direction and the joint spectrum follow from covariance |
| **Two periods at one bare coupling** (Proposition 4.1) | Nothing found. In 3D the bare coupling is label over spacing and does not depend on the period, so the step does not arise. The 4D text of SA has an exact dilation identity and lists a two-run comparison as required input (keyword search only) | **The proposition, and the test at one period on a window of couplings** |
| **Convergence of the box number; one inequality without cutoff** | **SA, Theorem BM, 3D:** clauses 1 and 6 for the cube number, clause 5 for our box under an extra hypothesis. BH v4 names the limit as a hypothesis | The 4D statement |
| **Independence of the sequence of periods**, q = 1 | **SA, Theorem BK, clauses 2 and 3, 3D:** one limit for every order of the limits and every shape. BH v4 does not claim it; the README of v5 speaks of limits along subsequences; dS: one refinement | The 4D statement, for one schedule and one bbar. BH v5 was not read |
| **Two lattice spacings; exponent 3/2** | **One cutoff decides: SA, Theorem BM, 3D, with margins.** The use of a length bound with an exponent up to 3/2 times the predicted one: nothing found | Theorem A in 4D with rate a^alpha, alpha < 2, and the exponent 3/2 |
| **All simple groups** | BH v4 Theorem 15; dS (Lean); OpenAI's construction itself | Only the remark that a theory for the cover answers the question for G |
| **q low levels, several phases** | Gr, Section IV: nearly degenerate levels tied to a finite symmetry. **SY, "Exterior powers" and "Six tori" (13 December): at most k low levels in 4D, exterior powers, six partition functions with sides up to 3L, tolerance 1.65e-21 for k = 2, at most k phases with a common gap** | Two details: one period on a window, and a Lean proof of a lattice form. Ours has q^2 phases and tau_2 about 10^-87, so theirs is better |
| **Test on two slices** | BH Proposition 123, Theorem 63. SY: information 0.029 | The overlap form and its limit without cutoff |
| **Transport (form 3)** | BH v4, Definitions 19 and 21 | A lag that grows linearly (usable because of 3/2); the Lean proof of "transport gives a lattice gap" |
| **Lean files** | One box: Re (abstract, November); **dS, 21 December, 0.058, every gauge group, and the continuum step.** BH: finite arithmetic | 1/46 at every L >= 1 for a general compact group and representation; a q-level test; transport. We claim no priority |
| **Strong coupling, b <= 0.515** | da Silva Junior: the same test to 0.6246 (WATCH) | A smaller box, 65536 |

**Only in our text, as far as we can see:** (1) Proposition 4.1 and the one-period window; (2) in 4D, convergence of the box number and (3) independence of the periods; (4) in 4D, the two-spacing comparison and the exponent 3/2; (5) the Lean proof that transport gives a lattice gap. Items 1 to 4 rest on the estimates of the construction, on the prose items of the paper, 6.4, and on internal AI referees. "Not found" does not mean new.

*Corrections to the watch file.* I1 is for every gauge group of the construction, not only SU(2). In I6 the value 0.030 is a row for L = 1 only; that it is enough for every L >= 1 is our table 1.3.

## 7. Replacement text

**PAPER.md, Status, the bullet "Prior art":**

> - **Prior art. Most of the implication is not new.** The one-box test goes back to OpenAI's manuscript on the Haldane gap (September 2026) and was extended to higher dimensions by T. Grover (arXiv:2611.07400, 5 November). On our box in four dimensions it is in Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford and Singha Roy ("the preprint", preprints.org 202611.1282, v1 12 November, v4 8 December 2026; threshold 1/4097), in M. Maloney (Zenodo 24628312, 28 November; 1/48) and in SYLforge ("An information test on one Wilson torus", 13 December; 0.058 for sides of at least 256 sites, the best value we know). K. Remondiere (Zenodo 24287758, 16 November) and rStation note 4 (2 December) have the test on cubes.
>   The passage to the continuum fields is in the preprint (Theorems 14, 15), whose version 5 treats constructions such as OpenAI's (Section 13.3; we have read only its description). J. C. da Silva Junior (Zenodo 25508176, 16 to 22 December) has a Lean proof, over the November construction and for every gauge group in it, that a box passing at the coupling of each of infinitely many periods gives a gap and one phase for a suitable refinement. A test for at most k low levels, with at most k phases, is in SYLforge ("Exterior powers and gaps above a finite band", "Six tori and a bound on the number of vacuum phases", 13 December).
>   In three dimensions, E. Sussman and L. Alpoege (manuscript YM3_II, 1 November) derive from one box inequality one limit for every order of the limits, one vacuum, a gap and an area law (Theorem BK), and prove that one cutoff decides (Theorem BM). None of these works is peer reviewed, as far as we know, and in all of them the box inequality is open at weak coupling. We did not find elsewhere, for four dimensions: the comparison of two periods at one bare coupling, so that one period on a small window of couplings is enough; convergence of the box number; independence of the sequence of periods; and the comparison of two lattice spacings with the exponent 3/2. This is the result of a limited search (prior-art/overlap/OVERLAP.md). We make no claim of novelty.

**PAPER.md, section 1,** replace the sentence "This mechanism is in OpenAI's manuscript on sharp mass bounds for the two-dimensional O(4) model and, in four dimensions, in the preprint." by:

> This mechanism is in OpenAI's manuscripts on the Haldane gap and on the two-dimensional O(4) model and, in four dimensions, in several works of November and December 2026 (Status).

and in item 3 of the list replace "The preprint does this ... We follow its method." by:

> The preprint does this under an existence hypothesis (its Lemmas 12 and 14); its version 5 is described as covering constructions on symmetric tori such as OpenAI's, and da Silva Junior has a Lean proof over that construction. We follow the method of version 4.

**PAPER.md, section 3, the paragraph "What is earlier":**

> *What is earlier:* Status and section 10. The one-box test, the passage to the fields and a test with several low levels are earlier, with better constants: SYLforge allows 0.058 in place of 1/46 when the box has at least 256 sites a side, and at most k phases in place of q^2. In three dimensions convergence through all periods, one inequality without cutoff and one cutoff that decides are in Sussman and Alpoege. Not found elsewhere in four dimensions, which is not a claim of novelty: one period on a window of couplings, convergence of the box number and of the theory through all admitted periods, and (c) with the exponent 3/2.

**PAPER.md, hypothesis (a)** (a change of the theorem; after a fresh referee has read section 3 above): replace "< 1/46" by "< 0.058", "0.9785" by "0.9436", "Under (a): m >= 0.0109/R_0, and m >= 5.2/R_0 if the bound in (a) is 2^-13" by "Under (a): m >= 0.035/R_0; m >= 1.30/R_0 if the bound in (a) is 1/46, and m >= 6.70/R_0 if it is 2^-13", and credit Theorem 3.0 to SYLforge. Remark 3.3: "below 1/70" in place of "below 1/200". The theta = pi statements and the Lean statements keep 1/46.

**PAPER.md, section 8,** replace "The largest range we found proved elsewhere is 0.3626 (preprint, Proposition 41, Corollary 34; its treatment up to 0.600 is conditional); our search was not exhaustive." by:

> Larger ranges are claimed in unrefereed preprints that we have not checked: the same box test for b <= 0.6246 on much larger boxes (J. C. da Silva Junior, Zenodo 25303933), and a lattice gap in infinite volume for b <= 0.672487 (Y. Yan, Zenodo 24245672) and, with free boundaries, for b <= 0.81379 (H. T. Rajabu, Zenodo 25434121).

**PAPER.md, section 10, last column:** Step 1: "OpenAI, Grover, the preprint (Theorems 11, 12, 67), Maloney, rStation note 4, SYLforge; q levels: SYLforge". Steps 2, 3: "not found; convergence in three dimensions: Sussman and Alpoege, Theorem BM". Step 4: "the preprint, Theorems 14, 15, and version 5, Section 13.3; da Silva Junior (Lean)". Step 5: "in three dimensions: Sussman and Alpoege, Theorem BK". Step 6: "one cutoff decides, in three dimensions: Sussman and Alpoege, Theorem BM". Step 7: add "da Silva Junior". Remark 3.3: add "SYLforge".

**SUMMARY.md, the paragraph "Prior art":**

> **Prior art.** Most of the implication is not new. The one-box test comes from OpenAI's work on the Haldane gap (September 2026); in four dimensions it is in Bhattacharjee et al. (preprints.org 202611.1282, 12 November), Maloney (28 November, threshold 1/48) and SYLforge (13 December, threshold 0.058, better than our 1/46), among others. The passage to the continuum is in Bhattacharjee et al. and, as a Lean proof over OpenAI's construction, in da Silva Junior (Zenodo 25508176). In three dimensions Sussman and Alpoege (1 November) have the whole pattern: one box, one limit, one vacuum, a gap, and one lattice spacing that decides. None of these works is peer reviewed, as far as we know. In four dimensions we did not find elsewhere the comparison of two periods at one bare coupling, the independence of the sequence of periods, or the exponent 4.037 in the length bound. We claim no novelty.

and replace "Nothing about the continuum is in Lean." by:

> Nothing about the continuum is in our Lean files; da Silva Junior has a Lean proof of the step from the test to the continuum gap.

**README.md, the paragraph "Prior art":**

> **Prior art.** Most of the implication is not new. The one-box test: OpenAI (Haldane gap, September 2026), Grover (arXiv:2611.07400), Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford and Singha Roy (preprints.org 202611.1282, v1 12 November 2026), Remondiere (Zenodo 24287758), Maloney (Zenodo 24628312), rStation note 4 and SYLforge, who has the best threshold, 0.058, and a test for several low levels. The passage to the continuum, with one vacuum and one phase: Bhattacharjee et al., and da Silva Junior in Lean over OpenAI's construction (Zenodo 25508176). The three-dimensional version of the whole pattern, with one limit for every order of the limits: Sussman and Alpoege (1 November 2026). The implication from zero-free regions to the gap: Bhattacharjee et al. The lattice gap at a fixed twisted torus: T. Misumi, arXiv:2612.00849 (1 December 2026), earlier and stronger. None is peer reviewed, as far as we know, and the inequality is open in all of them. In four dimensions we did not find elsewhere: two periods at one bare coupling, convergence of the box number, independence of the sequence of periods, and the exponent 3/2. "Not found" does not mean new: `prior-art/overlap/OVERLAP.md`, `prior-art/COMPARISON.md`.

## 8. Limits
- **Not read:** version 5 of Bhattacharjee et al., Section 13.3. Their repository has no text of the paper, only Lean files and a README, and the preprint site blocks automated reading. A person should read it before any claim on independence of the periods.
- Read as a page or summary only: Remondiere, Maloney, rStation note 4. Grover: the first 40 per cent. In the 3D manuscript we read the statements of Theorems BK to BM and Definition 19.1, not their proofs; its box theorems are for SU(2). Its 1400-page 4D companion was searched by keywords only.
- Dates are those of the documents or of the public commit records.
- Next: a fresh referee for sections 1 to 3 and 5; a referee for the logarithmic-time test; a person to read version 5, Section 13.3.

Files: check_purity_a.py and .log (ball arithmetic), check_purity_b.py and .log (decimal arithmetic with outward slack; tests). Run with `python3 -I`; they need python-flint and numpy. Both end with RESULT ... OK.

## Revision 1 (23 Dec 2026, coordinator, after referee1/REPORT.md). This replaces the earlier text where they differ.
Referee 1 (internal AI, own program): no error in Theorem 1 (threshold 0.058, all shapes with sides >= 2L), the table of section 1.3, Corollary 2, Theorem 3 (gap 0.035/R_0 and 1.30/R_0, relative to the construction and to the paper's steps 2 and 3) and Theorem 4 (total variation 1/70). Exact texts are in the report. Changes:
1. **Every L is proved:** L >= 64 by monotone conditions, L = 1 to 63 by two programs at all sizes. New: 0.058 suffices already from L = 17 (two programs; the gap constant 0.01/L there by one).
2. **theta = pi:** 1/46 need not be kept. Theorem 1 applied to Z(2t;2v) gives 0.058 for even L >= 512, on even sides.
3. **Section 5, false remark:** a bound uniform in the cutoff for the information exists: I <= entropy of the weights <= 2 log Z(L/2;w) - log Z(L;w) (SYLforge, Lemma 5). The overlap form with the marginals is also in their text.
4. **Section 7:** "the inequality is open in all of them" is false for OpenAI's one- and two-dimensional models, where it is proved. Credit also SYLforge's conditional continuum step (their Section 6) and Rajabu, 12 Dec (same ratio at strong coupling, second-hand).
5. If the paper adopts 0.058 in hypothesis (a), then Theorem 3.0, Lemma 3.1, steps 1 and 5, Form 1 and Remark 3.3 change too.
