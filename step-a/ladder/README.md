# One transport statement gives a lattice gap with a rate, in Lean 4

`YMLadder.lean` proves for the Wilson theory: if doubling a box extends the range of couplings on which the box test passes by a fixed amount, then the transfer matrix has a gap at every coupling, with an explicit exponential lower bound. **The transport statement is the only hypothesis, and it is open.** No gap at large b is proved here.

    ./check.sh

compiles everything, checks the axioms (`propext`, `Classical.choice`, `Quot.sound`; no `sorry`, no `native_decide`) and checks that the two false variants in `Planted.lean` are rejected. The output is kept in `check.log`. Lean 4.33.1, Mathlib v4.33.1.

## Setting

As in `../final/README.md`: G is a compact second countable group with Haar probability measure, rho : G -> U(N) is a continuous unitary representation, Z(n0,n1,n2,n3) is the Wilson partition function of the periodic box with weight exp(-b sum_p (1 - Re tr rho(U_p)/N)), and x_1 >= x_2 >= ... are the weights of the transfer matrix. For SU(2), b = 4/g^2.

- **Box number** (`boxNumber`): P(T;b) = 2 log Z(T,2T,2T,2T) - log Z(2T,2T,2T,2T). The box T *passes* at b if P(T;b) <= 1/46.
- d = kappa log 2 is the rise of the coupling for one doubling.

## The open statement

**Range transport** (`RangeTransport`; for SU(2) `SU2Transport kappa T0`). For T = 2^j T0 and b >= 1/(8832 T0^4): if T passes at every coupling in [0,b], then 2T passes at every coupling in (b, b+d].

`SU2Transport_iff` writes it out in terms of Z. T0 >= 1 and kappa > 0 are free parameters. A larger T0 asks for fewer boxes.

## Theorems

1. **Main theorem, all couplings b >= 0** (`gap_of_transport`; for SU(2) `SU2_gap_of_transport`). Range transport with some kappa > 0 gives, for every b >= 0, the explicit box T(b) = 2^ceil(b/d) T0:
   - T(b) <= 2 T0 exp(b/kappa), and T(b) passes at b;
   - on all transverse sides that are at least 2 T(b) and within a factor 2 of each other, in particular on all cubes of side 2^(k+1) T(b), x_i <= exp(-(0.0109/(2 T0)) exp(-b/kappa)) x_1 for i >= 2;
   - on those cubes the sum over i >= 2 of (x_i/x_1)^S is at most 0.9891^(2^k)/90 for S >= 2^k T(b) (`tail_of_transport`).
2. **Base case, proved** (`boxNumber_le`, `boxNumber_small`). P(T;b) <= 192 b T^4, so T passes for 0 <= b <= 1/(8832 T^4).
3. **Doubling at fixed coupling, proved** (`boxNumber_double`). If T passes at b, so does 2T. So transport holds with kappa = 0 (`transport_zero`); the open part is a positive rise of b.

### The pointwise form, and which couplings it reaches

Pointwise transport: if T = 2^j T0 passes at b, then 2T passes at b + d. Each step moves b by exactly d, so the base decides which couplings are reached.

4. **One hypothesis, some couplings** (`gap_on_orbits`). Pointwise transport for all b >= 0 gives the box and the gap at b = c + n d with 0 <= c <= 1/(8832 T0^4) and n = 0, 1, 2, ... Other couplings are not covered.
5. **Two hypotheses, all couplings up to M** (`gap_of_orbit_transport`). The second hypothesis is a base box T0 that passes on [0,B] with B >= d. Transport is then needed only on the orbits: at the size 2^j T0 for B - d < b <= B + j d with b + d <= M.
   - For kappa = 1/4.03 the window d is longer than 0.17, and the proved base range is far too short (`window_too_short`).
   - The window cannot be dropped: `point_base_insufficient` gives box families with pointwise transport for all b >= 0 and passing boxes on [0,eps], eps < d, that have a coupling where no box passes.
6. **What transport on orbits is** (`orbit_transport_iff_ranges`). Under the base hypothesis of 5 it holds if and only if, for every j, the box 2^j T0 passes on the whole range [0, min(B + j d, M)]. So it is a bound on the length at every coupling up to M.
7. **Averaged form** (`gap_of_chains`). It is enough that every b >= 0 ends a chain of at most b/d + c comparisons, with no condition on single steps. This is the length bound itself in other words: a chain of n >= 1 steps exists exactly when 2^n T0 passes at b (`chain_iff_box`).

Pointwise transport from b0 >= 0 implies range transport from b0 + d (`rangeTransport_of_transport`).

## The statement can hold and it can fail

`LadderBox.lean` shows this for abstract box families, not for the Wilson theory.

- The family `run kappa'` has one excited level and needs boxes of size proportional to exp(b/kappa'). Both forms of transport hold for it when kappa <= kappa' (`run_transport`, `run_rangeTransport`) and fail, from every starting point, when kappa > kappa' (`run_not_transport`, `run_not_rangeTransport`).
- So the statement is neither contradictory nor automatic, and kappa measures the exponent of the length.

## Not proved

- Transport for the Wilson theory with any kappa > 0.
- A base box that passes on a window of length d for the rates of interest. The main theorem does not need it; the pointwise form does.
- Anything about the continuum limit. The step from the lattice rate to the continuum is not part of these files.

## Files

| File | Content |
|---|---|
| `Ladder.lean` | the statements and the induction, for an arbitrary function P(T;b) |
| `LadderBox.lean` | doubling at fixed coupling for box families; the examples |
| `YMLadder.lean` | the Wilson theory: box number, base case, final theorems, SU(2) |
| `Planted.lean` | two false variants that must be rejected |
| `check.sh`, `check.log` | the check and its last output |
