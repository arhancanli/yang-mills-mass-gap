# Summary for a reader with five minutes

22 December 2026. **The mass gap is not proved. No outside mathematician has checked this work. It was written with AI systems.** Full text: PAPER.md, with APPENDIX.md.

**The implication.** OpenAI, "Continuum Yang-Mills theory" (15 November 2026, not peer reviewed as far as we know) constructs a four-dimensional Yang-Mills theory from lattices of spacing a_N -> 0 on periodic boxes. We take its estimates as given and did not check them. Suppose that a periodic box of one fixed physical size R_0 passes a test on its partition functions, on all fine enough lattices and for all couplings in a small window. Then the continuum theory has a mass gap of at least 0.0109/R_0, one vacuum and one phase, and, for one fixed choice of the renormalisation schedule, it does not depend on the sequence of periods used in the construction. This holds for every compact connected simple gauge group; the box is always that of the simply connected cover.

**The open inequality.** Z(n;w) is the Wilson partition function on the periodic lattice box with time side n and transverse sides w, counted in lattice steps. beta_N(R_0;b) is the bare coupling at spacing a_N and period R_0 whose running coupling at unit scale is b; bbar is the value that the construction uses; eps(R_0) is a number that falls exponentially in R_0 (PAPER.md, section 2). With n = R_0/a_N and bare coupling beta_N(R_0;b):

    limsup_{N -> infinity}  max_{|b - bbar| <= eps(R_0)}  [ 2 log Z(n;(2n)^3) - log Z(2n;(2n)^3) ]  <  1/46.

The bracket is small exactly when one transfer state dominates the box. Two stronger statements also suffice for SU(2), with b = 4/g^2. *Length bound:* the traces on lattice tori decay on a length of at most C exp(sigma b), for all large b, with sigma <= 4.037; asymptotic freedom predicts 2.692. *Transport:* say that the box T passes at b if the bracket with n = T is at most 1/46. There are one starting size T_0 and one d > 0.1717 such that, for every T = 2^j T_0 and every b >= 1/(8832 T_0^4), if the box T passes at every coupling up to b, the box 2T passes at every coupling up to b + d. One-loop running predicts d = 0.2575. **We have no method for any of them.** For SU(2) the test is proved for b <= 0.515, and one stage of a block step is controlled in most cells for b >= 26. Between these we know of no method.

**Prior art.** The one-box test (threshold 1/4097), the gap on all larger boxes and the passage to the continuum under an existence hypothesis are in Bhattacharjee et al., preprints.org 202611.1282 v4 (8 December 2026, not peer reviewed). We claim no novelty.

**Machine-checked (Lean 4, standard axioms), for the Wilson theory on finite boxes:**
- one box that passes gives a gap in the transfer weights, with a rate, on all larger boxes with transverse sides within a factor two of each other;
- the transport statement, with any d > 0, gives such a gap at every coupling. One internal AI referee compared the statement with the paper; the Lean proof was not read.

The definitions and statements have been read by AI systems only. Nothing about the continuum is in Lean.

**Read only by internal AI referees:** the comparison of two periods at one bare coupling; the passage to the fields; independence of the periods; the comparison of two lattice spacings, which gives 4.037; the range b <= 0.515 (with two programs). Several steps rest on our reading of prose in the construction (PAPER.md, 6.4).

**Three questions.**
1. In the construction, is each term of the effective action whose support is small compared with the period given by the same function of the fields at every period? Proposition 4.1 of PAPER.md rests on this. It says that one bare coupling, run at two periods R <= R', gives running couplings that differ at every scale by at most a number exponentially small in R.
2. For SU(2) lattice gauge theory with the uniform Wilson action, is there an inequality that controls the box 2T at coupling b + d by the box T at couplings up to b, with one d > 0 for all sizes T, or a reason why none can hold? For d = 0 it is a theorem. Any d > 0 would give a lattice gap at every coupling; the continuum needs d > 0.1717.
3. Is a lattice gap proved for four-dimensional SU(2), with the uniform Wilson action, at any coupling above b = 0.814? Larger ranges are claimed in unrefereed preprints: the same box test for b <= 0.6246 (J. C. da Silva Junior, Zenodo 25303933, 16 Dec 2026), a lattice gap in infinite volume for b <= 0.672487 (Y. Yan, Zenodo 24245672, Nov 2026) and, for the state with free boundaries, for b <= 0.81379 (H. T. Rajabu, Zenodo 25434121, Dec 2026); we have not checked these proofs and found nothing above that range.
