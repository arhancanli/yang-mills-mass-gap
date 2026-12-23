# RECHECK: independent re-measurement of two-ends/remainder, b = 2.3

23 Dec 2026, 00:4x (+04). This is numerical evidence, not proof, and it has not been refereed. MEASURED means Monte Carlo with errors. CHECKED means an identity verified to rounding.
I wrote my own program from the definitions in REMAINDER.md section 2 and KERNEL.md section 3. **I did not read block.c, terms.py, fit.py or any other code of that lane.**

## Verdict

**The typical-field number is confirmed.** The force remainder and the one-link remainder agree with REMAINDER.md, well inside a factor of 2, at the list lengths I measured (2 and 4 terms):

| b = 2.3, block lattice 4 x 4^3 (fine 8 x 4^3) | this check | REMAINDER.md |
|---|---|---|
| force remainder φ, n = 2 (the two plaquette classes) | **18.8 ± 0.2 %** | 20.0 % (fine 8^4) |
| force remainder φ, n = 4 (mine: w_E, w_M, w_E^2, w_M^2) | 17.2 ± 0.2 % | 16.1 % (their best 4, a different list) |
| one link moved: rms change of the remainder, n = 2 | **0.35 ± 0.05** (24 moves) | 0.39 ± 0.05 (36 moves) |
| the same, n = 4 | 0.32 ± 0.04 | 0.30 ± 0.05 |
| rms angle of the move | 0.72 | 0.70 |
| rms full change of log ρ' | 1.24 | 1.9 |

- **The 43-term value 0.26 was not re-measured**, because I used at most 4 terms. My numbers fall slowly from 2 to 4 terms (0.35 to 0.32), as theirs do. A list of 43 terms can only lower the value, so 0.26 is consistent with my data, but I have not confirmed it.
- **The all-fields number 0.18 (D1) was not re-measured.** That needs log ρ' itself, by integrating in b at a fixed block field, on hand-picked extreme fields. I did not do it.
- **One unexplained difference:** the full change of log ρ' is 1.24 here against 1.9 there. My moves are heat-bath draws under the two-term list action, with the same rms angle. Their definition of the move may differ. This does not affect the remainder, which agrees.

So the claim that one ordinary link move changes the remainder by about 0.3 is confirmed by an independent program. That is about 30 times the 0.011 that Theorem 1 of TWO_ENDS allows for the whole box.

## Method (written from the definitions only)

- **Fine field.** Heat bath with overrelaxation, Wilson weight exp(b Σ (1/2) tr U_p). Fields 30 sweeps apart.
- **Midpoint map.** Gauge U_0(x) = 1 at even x_0. Then V_0 = U_0(x+e), V_m = (P + P')/|P + P'|, u_m = V_m^(-1) P. The block action S(V,u) is coded as 12 terms per block site (pin, odd, two copies), built as lists of factors.
- **Conditional sampler.** At fixed V the u are updated by Metropolis on the hemisphere, with target a0^2 exp(-b S). Each run starts from the exact u of the fine field, which is an exact draw.
- **Exact force.** E[-b ∇S | V] along left multiplication on each block link. Four quarters of 600 sweeps each; halves A and B give an unbiased |∇R|^2.
- **Fit.** Least squares, with jackknife errors over 24 fields.
- **One-link move.** V_l is replaced by a heat-bath draw from the two-term list action, keeping its neighbours. The change of log ρ' is the force integrated along the geodesic, with 4-point Gauss-Legendre and 300 + 1600 sweeps at each node.

## Checks, each with a planted wrong statement

1. **The block action equals the fine Wilson action** after the map. The difference is below 1.4e-12 on 3 thermal fields; mean plaquette 0.60. Min Re u is 0.34, so u stays in the hemisphere. CHECKED.
2. **Sampler.** The mean pin Re u^2 drifts by -0.0014 ± 0.0035 from the exact start, so there is no bias. **PLANTED:** the same sampler without the factor a0^2 drifts by -0.111 ± 0.005. Caught.
3. **Recovery of known coefficients.** Replace the force by the exact gradient of the known action 0.9 O_E + 1.2 O_M + 0.3 Σ w_E^2, plus the measured noise of the run. The fit returns 0.900(1), 1.200(2), 0.300(1), 0.000(1), with φ = 0.00 %. **PLANTED:** fitting the same data with a list that lacks the w_E^2 term gives φ = 10.7 ± 0.1 %. A remainder is seen.
4. **Path integration against reweighting** on 3 small moves (angle 0.15): -0.501 against -0.492, 0.108 against 0.120, 0.335 against 0.331. They agree to the noise, about 0.01.

Bug found and fixed before these results: the first analysis of the moves read the wrong columns, giving an rms angle of 2.0 and remainders above 3. The raw data were right; only the column indices changed.

## Weak points

- Small lattice, and only 24 fields and 24 moves.
- n ≤ 4 terms, so the 43-term values were not checked, and D1 and D3 were not touched.
- A single b.
- The finite-size difference between block 4 x 4^3 and 4 x 8^3 was not measured. It may explain 18.8 against 20.0.

Files: mid.c (build with `cc -O3 -o mid mid.c -lm`; modes check, force, move), fit.py, moves.py, check.log, fit.log, small_moves.txt, moves_a.txt, moves_b.txt, moves.log, force_b2.3.txt (raw forces, 8 MB). Runs: `./mid check 2.3 1`; `./mid force 2.3 11 24 2400`; `./mid move 2.3 7 12 1.696 3.038 300 1600 4` and the same with seed 8; small moves `./mid move 2.3 5 3 1.696 3.038 300 1600 4 0.15`. Each run takes a few minutes. No compiled program is kept, and nothing is running.

## Addendum (23 Dec, after reading block.c, mode L, and analyse.py section 4): the difference 1.24 against 1.9

**The two programs move the link in the same way.** They agree on every point:
- fine lattice 8 x 4^3;
- which link: a random block site, with the direction cycling 0..3 in block.c and random in mine (6 of my 24 moves are on V_0);
- proposal: an exact heat-bath draw under the plaquette list action, with kE, kM = 1.695, 2.991 there and 1.696, 3.038 here. Both heat baths have weight exp(Re(U t)), checked line by line;
- path: the geodesic from the old link to the new one (their right multiplication, my left; it is the same curve);
- one fresh configuration per move.

The only differences are 5 Gauss points there against 4 here, and 40 + 800 sweeps continuing between nodes there against 300 + 1600 restarted from the exact u here. Neither changes the size of the full change.

**Exact identity, MEASURED on my data.** If V_l is drawn by heat bath from the list action L, then E[exp(ΔR)] = 1 exactly, where ΔR = Δ log ρ' - ΔL. My 24 moves give 1.04 ± 0.08, with mean ΔR = -0.02. The rms of ΔL alone, which depends only on the field and the heat bath and not on any force, is 1.37 here. The bootstrap 95 % range of my rms of Δ log ρ' is 0.93 to 1.54, so 1.89 lies outside it.

**Not explained.** Suggested test on their raw output (L_2.3.out is not in the repository, so I could not run it): the rms of ΔL = kE ΔO_E + kM ΔO_M alone, and the mean of exp(ΔR). If their rms of ΔL is also about 1.9, the difference lies in the fields or the draws. If their ΔL is about 1.3 and their integral is 1.9, then their integral should fail the identity.
