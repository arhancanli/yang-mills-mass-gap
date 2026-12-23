# Four-dimensional Yang-Mills: the mass gap

Work in progress, started 22 December 2026.

**Where it stands: the mass gap is NOT proved.** The problem is reduced to one open statement. Start with `paper/SUMMARY.md` (one page), then `paper/PAPER.md`.

Everything about the continuum is relative to the construction in OpenAI, "Continuum Yang-Mills theory" (15 November 2026). The proofs were written with AI systems and read by internal AI referees only. No outside mathematician has checked them. 

**Prior art.** Most of the implication is not new. The one-box test: OpenAI (Haldane gap, September 2026), Grover (arXiv:2611.07400), Bhattacharjee, Bhattacharya, Lockwood, Romanov, Sessford and Singha Roy (preprints.org 202611.1282, v1 12 November 2026), Remondiere (Zenodo 24287758), Maloney (Zenodo 24628312), rStation note 4 and SYLforge, who has the best threshold, 0.058, and a test for several low levels. The passage to the continuum, with one vacuum and one phase: Bhattacharjee et al., and da Silva Junior in Lean over OpenAI's construction (Zenodo 25508176). A conditional form with a gap in every phase: SYLforge. The three-dimensional version of the whole pattern, with one limit for every order of the limits: Sussman and Alpoege (1 November 2026). The implication from zero-free regions to the gap: Bhattacharjee et al. The lattice gap at a fixed twisted torus: T. Misumi, arXiv:2612.00849 (1 December 2026), earlier and stronger. None is peer reviewed, as far as we know. For Yang-Mills theory in three and four dimensions the inequality is open at weak coupling in all of them; in OpenAI's models in one and two dimensions it is part of what is proved. In four dimensions we did not find elsewhere: two periods at one bare coupling, convergence of the box number, independence of the sequence of periods, and the exponent 3/2. "Not found" does not mean new: `prior-art/overlap/OVERLAP.md`, `prior-art/COMPARISON.md`. Version 5 of Bhattacharjee et al., Section 13.3, has not been read by us.

## Status

| Part | Status | Where |
|---|---|---|
| One box passing a test (threshold 1/46; also 0.058, after SYLforge, for L >= 20: `step-a/threshold-058/`) at one side L forces a gap in the transfer-matrix weights, at the same coupling, on every box with sides at least 2L and within a factor two of each other (any shape with the later theorems for 0.058 and 0.030) (lattice, finite boxes) | Proved in Lean for the Wilson action of a compact group, with SU(N) and SU(2) as instances. The full check passed on 22 December; one internal AI referee read the statements and found no error (`step-a/final/referee1/`) | `step-a/final/` |
| A test that allows q near-degenerate low levels, on boxes 2^k times a fixed list. In Lean its constants are very small (about 10^-187 for q = 2), so at the same size it is not weaker than the 1/46 test | Proved in Lean for the Wilson action | `step-a/final/` |
| One transport statement (if a box passes at every coupling in [0,b], the box of twice the size passes up to b + d, with one fixed d > 0) gives a lattice gap with a rate at every coupling | The implication is proved in Lean for the Wilson action. **For SU(2) the transport statement is OPEN** for 0 < d <= 0.2575; for larger d it is false, relative to OpenAI's text (paper proof, not in Lean); for groups such as Z_2 and U(1) it is false for every d > 0 (quoted). For SU(N), N >= 5, it is expected to be false for every d > 0 (simulations, quoted in `step-a/ladder/README.md`) | `step-a/ladder/` |
| For SU(2) in four dimensions the box test holds at every coupling 0 <= b <= 0.515 (b = 4/g^2, side 65536), hence a lattice gap there (strong coupling). **Not the largest known range.** Larger ranges are claimed in unrefereed preprints: the same box test for b <= 0.6246 (J. C. da Silva Junior, Zenodo 25303933, 16 Dec 2026) and, on periodic boxes with even sides of at least 1012, for b <= 0.8123 (H. T. Rajabu, Zenodo 25503120, 21 Dec 2026), a lattice gap in infinite volume for b <= 0.672487 (Y. Yan, Zenodo 24245672, Nov 2026) and, for the state with free boundaries, for b <= 0.81379 (H. T. Rajabu, Zenodo 25434121, Dec 2026) | Paper proof with two programs, refereed (internal AI referee, third program) | `certificate/` |
| The box test on the small box 2 x 4^3 holds for SU(2) at every coupling 0 < b <= 0.91 (threshold 0.0445 at this size; earlier versions: 0.77, 0.85), hence a gap on every periodic slice with all sides >= 4. Method after A. Francescato (three dimensions). The largest ranges for a lattice gap that we found elsewhere are both by H. T. Rajabu and not refereed as far as we know: b <= 0.8123 on large periodic boxes (Zenodo 25503120), and b <= 0.81379 in infinite volume with free boundaries (Zenodo 25434121) | Paper proof with two programs and proved rounding errors; each part refereed by an internal AI referee; the last corrections are applied and everything was run again, but no referee has seen the revised versions | `seeds/`, `seeds/v2/`, `seeds/v3/`, `seeds/v3/interval/` |
| **If** a box passes at one physical size, the gap passes to the continuum theory | Paper proof, refereed. The final version uses only a short list of facts about the construction | `continuum-transfer/final/` |
| **The whole implication in one Lean 4 package**, for SU(2), every SU(N) and every compact second countable group: if, for infinitely many of the periods R, the box of one physical size R_0, **taken at the bare coupling that belongs to R**, passes the test with 0.058 at infinitely many lattice spacings, then the continuum theory has a mass gap of at least 0.07/R_0 and a unique vacuum on the reconstructed Hilbert space | Proved in Lean as an implication (23 December). Assumed: the test, which is open, and a list of facts about the construction. Internal AI referees compared the statements and the list with the sources and found no error in them. One complete check from an empty folder passed (43 files, 121 main theorems, standard axioms). Nothing in Lean says that the space is larger than the vacuum line. J. C. da Silva Junior has an earlier Lean proof over the actual construction, which proves more | `step-b/release/` (working copies: `step-b/`, `step-b/slab/`) |
| Reduction to one inequality for one box size, also with unequal sides | Paper proofs, refereed | `two-periods/` |
| Every compact connected simple group | Reduced to the simply connected case, refereed | `cover-groups/` |
| **If** the original test holds: a unique infinite-volume theory | Paper proof, refereed | `uniqueness/` |
| A lattice gap with a non-sharp rate is enough | Paper proof, refereed with repairs | `two-cutoffs/` |
| A gap in the continuum on R^2 x (small twisted torus), SU(2). This is not R^4 | Paper proof, refereed | `corridor/` |
| **Some box passes, or a lattice gap at weak coupling with that rate** | **OPEN. No known method** | `core/`, `weak-target/`, `gap-flow/`, `variance/`, `zeros/`, `one-observable/`, `tools/`, `leads/`, `two-ends/`, `routes-v2/`, `coarse/`, `coarse-mc/`, `response/`, `truncation-test/`, `vacuum-field/` |

## Reading order

1. `paper/SUMMARY.md`: one page, with the open inequality and three questions. `paper/PAPER.md`: the whole conditional theorem in one place, with one set of hypotheses (version 10, with an appendix and the referee reports on versions 1, 2, 4, 6, 8 and 9; version 10 applies the last report).
2. `EXPERT_SUMMARY.md`, `REDUCTION.md`: older short forms, superseded by the paper.
3. `core/CORE.md`, `weak-target/TARGET.md`: what a proof of the open statement must do.
4. In each folder: the main document, then its "Revision" section at the end, then `referee1/REPORT.md` where there is one; a text without it is not refereed, unless it names a report in `leads/`. Revisions replace earlier text.

## Words used

*Proved*: full proof written. *Refereed*: read by at least one fresh internal AI referee. *Checked*: floating-point test only. *MODEL*: not proved. *Quoted*: taken from a source.

## Lean

**To check the Lean part yourself: `step-b/release/`, one command (`./check.sh`), Lean 4.33.1 with a pinned Mathlib; no local setup is assumed.** It contains the whole implication, 43 files; one complete check from an empty folder passed on 23 December (`logs/full-check-final.log`). `step-a/release/` is the smaller, older package with the lattice part only; its full check from an empty build folder passed on 22 December. What was not tested (Linux, other computers, a fresh download of Mathlib) is listed in each README. The other folders under `step-a/` and `step-b/` are the working copies.

Lean 4.33.1 with Mathlib. The files were compiled inside an existing project with a compiled Mathlib; `step-a/final/check_all.sh` compiles all eleven files of the final theorem from a clean folder and checks the axioms; its log is `check_all.log`. In Lean the test itself is proved only for beta <= 1/8832. Axioms used: `propext`, `Classical.choice`, `Quot.sound`.

## Not included

Clones of other people's repositories, downloaded papers and compiled programs. Sources are named in `sources/FINDINGS.md` and in each document.
