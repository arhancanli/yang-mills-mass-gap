# One box with P(L) at most 0.058, in Lean 4

This folder proves in Lean 4 that one inequality between two partition functions of Wilson's lattice gauge theory gives a gap in the weights of the transfer matrix on every larger periodic box. The threshold is 0.058; our older files had 1/46 = 0.0217.

**It does not prove the mass gap.** The inequality is a hypothesis at the coupling in question. Nothing here shows that it holds at weak coupling, and nothing concerns the continuum limit.

Notation: Z(n;w) is the partition function of the periodic box with time side n and transverse sides w = (w0,w1,w2), and

    P(L) = 2 log Z(L;2L,2L,2L) - log Z(2L;2L,2L,2L).

The weights x0 >= x1 >= ... >= 0 are defined by Z(n;w) = sum of x_i^n for every n >= 1; they exist and are unique (`YMFinal.lean`).

## What is proved

For every compact second countable group G, every continuous unitary representation, every beta >= 0, and one integer L (`Wilson58.lean`):

| Theorem | Size | Hypothesis | Conclusion, for all i >= 1 |
|---|---|---|---|
| `gap_of_one_box_058` | L >= 20 | P(L) <= 0.058 | x_i <= exp(-0.01/L) x_0 |
| `gap_of_one_box_058_17` | L >= 17 | P(L) <= 0.058 | x_i <= exp(-0.001/L) x_0 |
| `gap_of_one_box_055` | L >= 64 | P(L) <= 0.055 | x_i <= exp(-0.03/L) x_0 |
| `gap_of_one_box_052` | L >= 4 | P(L) <= 0.052 | x_i <= exp(-0.01/L) x_0 |
| `gap_of_one_box_049` | L >= 3 | P(L) <= 0.049 | x_i <= exp(-0.0075/L) x_0 |
| `gap_of_box_two` | L = 2 | P(2) <= 0.04445 | x_i <= exp(-0.005) x_0 |
| `gap_of_one_box_030` | L >= 1 | P(L) <= 0.030 | x_i <= exp(-0.03/L) x_0 |

- **Shapes.** The conclusion holds on **every** box with transverse sides at least 2L. The older theorem needed sides within a factor two of each other.
- **All higher weights together.** `tail_of_one_box_058`: for L >= 256, T >= L and transverse sides between 2L and 2T, the sum over i >= 1 of (x_i/x_0)^T is at most exp(-0.01 T/L)/30.
- **Doubling.** `test_double_058`: for L >= 256, P(L) <= 0.058 implies P(2L) <= 0.058.
- **SU(N) and SU(2)** with Haar measure and the usual Wilson action: `gap_SU_058`, `gap_SU2_058`, `gap_SU2_box_two`, `gap_SU2_030`.
- **Ladder** (`Ladder58.lean`): `gap_of_transport_058` is the conditional theorem of `../ladder` with 0.058 in place of 1/46, from a starting size T0 >= 256. Its hypothesis `RangeTransport058` is open.

The rates are not the best that the method gives. The abstract statements, for any family of positive partition functions with the four symmetric sides and the trace formula, are in `OneBox.lean`.

## The proof

The method is SYLforge's (see Credit). Let r be the ratio of a two-level system with the same P, that is P = phi(r) with phi(r) = 2 log(1+r) - log(1+r^2). Then the sum of all higher ratios is at most r (`tail_le`).

1. **One more unit of time** (`time_step`): r becomes r^((s+1)/s).
2. **One longer side** (`grow`): at time s a side 2s becomes 2s+1 or 2s+2, and r becomes any R with (1+1/s) phi(r) + r^2 (1/s + 1 - r^(2/s)) <= phi(R). Only one section enters: the same box, read in the direction of the side that grows.
3. **From s to s+1** (`inv_succ`): three longer sides, then one unit of time.
4. **Large s** (`closed`): r <= exp(-(m s + 3C(1 + 1/s))) is kept for ever, with 3C = 3.4855 for the threshold 0.058.
5. **Small s** (`Rows.lean`, `RowsData.lean`): the recursion is run with exact rational upper bounds, 817 rows in all. Lean checks each row in its kernel (`decide +kernel`; no compiled code is trusted). `gen_rows.py` writes the table and is not trusted.

Two places differ from the text we followed. Step 1 there takes a derivative in the time and uses convexity. Here it is one line of algebra: if b_i <= t a_i for all i, then the sum of b_i b_j over i != j is at most t^2 times that of a_i a_j. The loss in step 2 is bounded by r^2 (1/s + 1 - r^(2/s)) in place of the exact two-level value; the difference has order r^4.

## Limits and planted variants

- **L = 17 is the last size for 0.058.** The internal referee of the text found by computation that the recursion does not close at L = 16.
- `Planted.lean` must fail in three places, and does. (1) The proof repeated with threshold 0.07 stops at the inequality 0.07 <= 4r/(r+2) - r^2 with r = 0.0299; the right side is the lower bound for phi(r) used in the proof. (2) The proof repeated with 0.058 at every L >= 1 stops at the starting condition of the closed form. (3) One entry of a table lowered by one unit of 10^-8 is rejected, and the same file proves that this entry is false.
- (1) and (2) show where this proof stops. **They do not show that these statements are false.** `start_070_false` and `start_one_false` prove that the starting inequality of the closed form fails there.

## How to check

    LEAN_PROJECT=folder ./check.sh

`folder` is a Lake project with Lean 4.33.1 and Mathlib v4.33.1 already built. The script compiles all files, checks that every final theorem rests on `propext`, `Classical.choice` and `Quot.sound` only, and checks that the planted variants are rejected. The output is in `check.log`.

**The complete run is `check-from-scratch.log`** (23 December, 02:03 to 03:41): all 21 files compiled on a copy with an empty output folder, nothing reused, `RESULT OK`, with the same checksums as below. The two older logs are kept for the record. In the first of them, `check.log`, the older files marked "reused" were not compiled again. For `YMBox`, `Trace`, `Fock`, `YMThreshold` and `SUN` the compiled form comes from a run that recorded the same checksum. For `Lattice`, `Wilson`, `YMWeakBox`, `Reorder` and `Shapes` it comes from a development build of the same day that recorded no checksum; we know only that it is newer than the source file. All ten sources compile, with these checksums, in `../final/check_all.log`. Without the variable `REUSE` the script compiles everything.

The third planted variant was replaced after that run, and `check.sh` got the options `REUSEALL` and `LOGNAME`. `check-planted.log` is a second run with the new `Planted.lean`; there all other files are reused from the first run, with the checksums of `check.log`.

## Credit

- **The theorem and the method**: SYLforge, "An information test on one Wilson torus", draft of 13 December 2026, repository SYLforge/yang-mills-spectral-tests. The one-box test itself is older; it goes back to OpenAI's manuscript on the Haldane gap (September 2026).
- **An earlier Lean proof** of the purity theorem, inside a larger reduction of the continuum problem: J. C. da Silva Junior, "Yang-Mills mass gap: a Lean 4 reduction to one finite-volume inequality", Zenodo 25508176, 16 to 22 December 2026. We read its description and statements, not its proofs, and copied nothing.
- These files were written by an AI agent. No human has checked them.
