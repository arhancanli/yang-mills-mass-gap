# Step A: one finite box controls the full gap (4D)
File: YMBox.lean. Checked 22 Dec 2026 with Lean 4.33.1 + Mathlib (project LEAN_PROJECT);
axioms: propext, Classical.choice, Quot.sound only.
Statement: D(k) = 16 log Z(box side 2^k n) - log Z(side 2^(k+1) n). If D(k0) <= 1/4096 then for all k
512 D(k0+k) <= (1/8)^(2^k), and every non-leading transfer weight on that torus is <= (1/2)^(2^k) times the leading one,
i.e. lambda_2/lambda_1 <= 2^(-1/(2^k0 n)) uniformly in k. Doubling constant proved: 512.
Inputs taken as hypotheses (structure BoxFamily), true for the Wilson action of any compact group: Z = Tr K^side with K >= 0
trace class in each axis direction, and invariance under permuting axes. Written proof still to be added in full.
PRIOR ART: idea and 2D case in OpenAI's O(4) sharp-mass paper; the 4D reduction is also claimed by Bhattacharjee et al.,
preprints.org 202611.1282 (unrefereed, seen through a search summary only). NOT NEW. It is our own checked foundation.
