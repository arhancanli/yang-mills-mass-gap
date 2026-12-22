# Summary for a reader with five minutes

22 December 2026. **The mass gap is not proved. No outside mathematician has checked this work. It was written with AI systems.** Full text: PAPER.md.

**The implication.** Take the four-dimensional Yang-Mills theory constructed in OpenAI, "Continuum Yang-Mills theory" (15 November 2026), whose estimates we take as given and did not check. If one box of one physical size passes a test on its partition functions, on all fine enough lattices, then the continuum theory has a mass gap of at least 0.0109/R_0, one vacuum and one phase, and does not depend on the sequence of periods used in the construction. This holds for every compact connected simple gauge group.

**The open inequality.** Z(n;w) is the Wilson partition function on the periodic box with time side n and transverse sides w. For one physical side R_0, at the bare couplings beta_N(R_0;b) that give the coupling b at unit scale,

    limsup_{N -> infinity}  max_{|b - bbar| <= eps(R_0)}  [ 2 log Z(R_0;(2R_0)^3) - log Z(2R_0;(2R_0)^3) ]  <  1/46.

The bracket is small exactly when one transfer state dominates the box. Two stronger statements also suffice for SU(2): a correlation-length bound exp(sigma b) on lattice torus traces with sigma < 4.038, where b = 4/g^2 and asymptotic freedom predicts 2.692; or a transport statement: if the box T passes at all couplings up to b, the box 2T passes up to b + d, for a fixed d > 0.1717 (one-loop value 0.2575). **We have no method for any of them.** For SU(2) the test is proved for b <= 0.515, and one stage of a block step is controlled in most cells for b >= 26. Between these we know of no method.

**Prior art.** The one-box test (threshold 1/4097), the gap on all larger boxes and the passage to the continuum under an existence hypothesis are in Bhattacharjee et al., preprints.org 202611.1282 v4 (8 December 2026, not peer reviewed). We claim no novelty.

**Machine-checked (Lean 4, standard axioms), for the Wilson theory on finite boxes:**
- one box that passes gives a gap in the transfer weights, with a rate, on all larger boxes with sides within a factor two of each other;
- the transport statement, with any d > 0, gives such a gap at every coupling. This part has had no referee.

The definitions and statements have been read by AI systems only. Nothing about the continuum is in Lean.

**Read only by internal AI referees:** the comparison of two periods at one bare coupling; the passage to the fields; independence of the periods; the comparison of two lattice spacings, which gives 4.038; the range b <= 0.515 (with two programs). Several steps rest on our reading of prose in the construction (PAPER.md, 6.4).

**Three questions.**
1. Is Proposition 4.1 of PAPER.md right? It says that one bare coupling, run at two different periods, gives nearly the same running couplings at every scale. It rests on the claim that a blocking step computes each term of small support by the same local rule at every period.
2. Is there a known inequality for a nonabelian lattice gauge theory that compares a box at one coupling with its double at a larger coupling, uniformly in the size, or a reason why none can hold?
3. Is a lattice gap, or exponential decay with an explicit range, proved for four-dimensional SU(2) at any uniform coupling above b = 0.515? We found nothing above 0.3626 in a limited search.
