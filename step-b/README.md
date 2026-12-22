# From the lattice test to a mass gap of the continuum theory, in Lean 4

`../step-a` contains a Lean proof about finite boxes: one numerical test on one box bounds the transfer matrix on all larger boxes. This folder contains the next step, the passage to the continuum limit, as an abstract theorem. The facts about the construction of the continuum theory that are used are the fields of one structure.

**The mass gap is not proved here.** The result is an implication: the box test implies the gap. The test is an open hypothesis at the couplings that matter.

The paper proof is Theorem 1 of the note "From one box test on the lattice to a mass gap in the continuum" (22 December 2026; below: the note).

## What is proved

| File | Statement |
|---|---|
| `Torus.lean` | **Lemmas A and B** for one box, in diagonal form. `lemmaA`: with `1 + κ = Tr T^M`, the state of the box differs from the vacuum value by at most the square root of `κ (ω(X*X) - abs(ω(X))^2)`, if `M ≥ 2w+1`. `lemmaB`: if all eigenvalues except the top one are at most `ρ` times the top one, vacuum correlations decay like `ρ^(s-s1)`, with the correlations at distance `s1` as constants. |
| `Limit.lean` | **The limit theorem** `decay_of_torus_bounds`. Lattice states converge to `S`, first in the cutoff, then in the period. On each good box Lemmas A and B hold with rate `m` and excited weight `κ_j -> 0`. Then `abs(S(F^θ τ_t H) - conj(S F) S(H)) ≤ exp(-m t) sqrt(var F) sqrt(var H)` for all `t ≥ 0`. |
| `Hilbert.lean` | **The Hilbert space.** From a reflection positive state: the completion `Hil`, the vacuum `Ω`, and `E t = exp(-t H)`, a strongly continuous semigroup of self-adjoint contractions. With the decay above and `m > 0`: `gap` (norm at most `exp(-m t)` on the complement of `Ω`), `vacuum_unique`, `spectrum_E` (the spectrum of `E t` lies in `{1}` and the disc of radius `exp(-m t)`), `energy_ge` (`⟨v, H v⟩ ≥ m ‖v‖^2` for `v ⟂ Ω` in the domain of `H`). |
| `Box.lean` | The Wilson box of step-a with time slabs, time reflection and the Wilson expectation. Translation invariance of the expectation is proved. The box test of step-a is turned into the two inputs of Lemmas A and B. |
| `Join.lean` | **`mass_gap_of_test`**: the assumptions below and the test `2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) ≤ 1/46` at `L = R0/a_N`, at the coupling of the period `R_j`, for infinitely many cutoffs `N` for each large `j`, give all statements of `Hilbert.lean` for the continuum theory with `m = 0.0109/R0`. |
| `Model.lean` | A model with one excited level satisfies every hypothesis of the limit theorem, with states different from their limit and `κ_j > 0` (`model_decay`). In it the rate `2m` is false (`model_sharp`). A mixture of two phases satisfies every hypothesis except `κ_j -> 0`, and the conclusion is false (`two_phases`). |
| `Trivial.lean` | All hypotheses of `mass_gap_of_test` hold together for the trivial group. This only shows that they do not contradict each other: that example has the vacuum and nothing else. |
| `Planted.lean` | Two false variants of the limit theorem (without `κ_j -> 0`; with rate `2m`). Lean must reject both. |

In words, the last theorem says: `H` has no spectrum between 0 and `0.0109/R0`, and the vacuum is unique. In Lean this is stated for the bounded operators `E t`, and as a lower bound for the energy. The self-adjoint generator `H` is not constructed as an object; the step from the spectrum of `E t` to the spectrum of `H` is the spectral theorem, on paper.

## What is assumed

Nothing in this list is proved in Lean here. Page numbers [p.N] refer to OpenAI, "Continuum Yang-Mills theory", 15 November 2026.

1. **The test** (`BoxTest`), at the couplings of the later periods. Open.
2. **The slab formula** (`SlabFormula`). It is a statement about finite integrals: on every periodic cube the expectation of a function of a time slab is `Tr(X_F T^(M-k)) / Z`, the operator of `F^θ τ_s H` is `X_F* T^s X_H`, and slab operators are Hilbert-Schmidt. It is proved on paper (section 3.1 of the note) and is standard. It says nothing about the continuum theory.
3. **The construction** (structure `Construction` in `Join.lean`):

| Fields | Fact | Pages |
|---|---|---|
| `n`, `n_pos`, `n_dvd`, `n_large` | the lattice spacings are `1/n_N` with integers `n_N`, each dividing the next one, that tend to infinity | 14 |
| `R`, `R_large`, `β`, `β_nonneg` | integer periods that tend to infinity; the bare coupling is not negative for large `N` | 14; 22, (4.1) |
| `fn`, `fn_cont`, `fn_one`, `fn_slab` | an element of the space `W` has a lattice function; it is continuous, it depends only on the links of a time slab if the times lie in `(0,d)`, and the constant goes to the constant | 16; 18 |
| `fn_move`, `fn_pair` | exact symmetries of the lattice fields: translations, time reflection with complex conjugation | 18; 247-248, Lemma 22.2; 260; 270 |
| `lim_cutoff`, `lim_period` | the correlations at distinct points converge, first `N -> ∞` at a fixed period, then along the periods | 18, (3.6); 22, Theorem 4.2(2) |
| `cont_move`, `cont_pair` | the limit is continuous in the time separation (it has a smooth kernel at distinct points) | 18-19 |

4. **The space of functions** (structure `TimeOrdered` in `Limit.lean`). `W` stands for the finite combinations of field monomials smeared with test functions supported at distinct points, and constants. Lean knows only the operations and rules listed there: positive times, translation, `F^θ H`. That the actual space satisfies the rules is an elementary check, made on paper.

Reflection positivity, hermiticity, normalisation and time invariance of the continuum state are **not** assumed. They are proved from 2 and 3 (`Construction.osState`).

Assumptions 2 and 3 were formulated by us from the paper. Nobody has derived them in Lean from the released code of the construction.

## What is not covered

- The test for any coupling above 1/8832.
- Clustering in all directions of space-time, the joint spectrum, the statement that the construction gives one phase, and that the mass is finite. In the note these use further facts (C3 to C6).
- Theorem 2 of the note (tests with `q` levels).

## How to check it

    LEAN_PROJECT=<folder> ./check.sh

`<folder>` is a Lake project with Lean 4.33.1 and the compiled Mathlib v4.33.1, for example `../step-a/release` after its own check. It is only read. The script compiles the 11 files of step-a, then the seven files here, one at a time, checks the axioms (`propext`, `Classical.choice`, `Quot.sound` only) and checks that `Planted.lean` is rejected. The last line is `RESULT OK` or `RESULT FAIL`. With `STEPA=<folder>` it uses files of step-a that are already compiled; it then checks that the sources agree with the log of step-a.

`check.log` is the output of our last run, on 23 December 2026 on one computer (macOS, Apple silicon). In that run the files of step-a were reused from an earlier compilation of the same sources, whose log is in step-a.

## Prior work

- **J. C. da Silva Junior**, "Yang-Mills mass gap: a Lean 4 reduction to one finite-volume inequality", 22 December 2026 ([Zenodo 25508176](https://zenodo.org/records/25508176), [repository](https://github.com/JoseClaudioSJr/yang-mills-mass-gap-lean)). This came first and proves more. By the statements we read, it is a Lean proof over the November construction itself, for every gauge group in it, that a passing box at the couplings of infinitely many periods gives a gap and one phase for a suitable refinement, with the threshold 0.058 for `L ≥ 256`. In this folder the construction is a list of assumptions, and the threshold is 1/46. We have not built that project and copied no code from it. The use of this folder is that the few facts needed can be read off from one structure.
- D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford, S. Singha Roy, "Proof of the Yang-Mills Mass Gap from a Finite-Volume Bound", preprints.org 202611.1282 v4, 8 December 2026: Lemmas A and B are their Lemmas 14 and 12, and the way to the continuum limit is theirs (Theorems 14 and 15).

We make no claim of novelty.

## Who has checked what

Lean's kernel has checked the proofs. The definitions and the list of assumptions were written by an AI system and compared with the note by the same system. No independent referee and no human expert has read this folder yet.
