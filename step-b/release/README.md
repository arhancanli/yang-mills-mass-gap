# From one box test on the lattice to a mass gap in the continuum, in Lean 4

This Lean 4 package proves one implication about four-dimensional Yang-Mills theory:

> Suppose that, for infinitely many periods, the lattice box of one fixed physical size R0 passes a numerical test at infinitely many lattice spacings, at the bare coupling of that period. Assume also the facts about the construction of the limit that are listed below. Then the continuum theory, the limit of the lattice theories, has a mass gap of at least 0.07/R0 and a unique vacuum.

**The mass gap is not proved here.** The test is an open hypothesis at the couplings that matter. The facts about the construction of the continuum theory are assumed; they are the fields of one structure, shown in full below.

- **The test at L**, at the coupling beta, is P(L) = 2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) <= 0.058, where Z is Wilson's partition function of the periodic box with the given sides. With L = R0/a the two boxes have the physical sides R0 and 2 R0.
- **All other steps between the test and the gap are proved in Lean**: the bound for the transfer matrix on all boxes with transverse sides at least 2L, the transfer matrix formula for expectations, the passage of the decay to the limit (that the limit exists is assumed), the Hilbert space, the gap and the vacuum.
- `./check.sh` checks all of it with one command.

## The theorem

`Wilson.mass_gap_of_test_058` in `ContinuumGap/Gap58.lean`. `mass_gap_SU_058` and `mass_gap_SU2_058` are the cases of SU(N) and SU(2) with Haar measure and the defining representation.

<!-- ContinuumGap/Gap58.lean BoxTest058 -->
```lean
/-- **The one-box test with the threshold `0.058`** at the integer `L`:
`2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) ≤ 0.058`. -/
def BoxTest058 (ρ : G →* Matrix.unitaryGroup (Fin K) ℂ) (dU : Measure G) (β : ℝ) (L : ℕ) : Prop :=
  2 * Real.log (Z ρ dU β ![L, 2 * L, 2 * L, 2 * L])
    - Real.log (Z ρ dU β ![2 * L, 2 * L, 2 * L, 2 * L]) ≤ 0.058
```
<!-- ContinuumGap/Gap58.lean mass_gap_of_test_058 -->
```lean
/-- **The mass gap of the continuum theory, from the test with the threshold `0.058`.**  `R₀` is a
fixed physical size, `C.n N = 1/a_N` the number of lattice steps in one unit of length.  Suppose
that for each large period `C.R j` of the sequence there are infinitely many cutoffs `N` where the
box `L = R₀/a_N`, at the coupling of that period, passes the test
`2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) ≤ 0.058`.  Then, on the Hilbert space `Hil` that is
reconstructed from the continuum correlations, with vacuum `Ω` and semigroup `E t = exp (-t H)`:
1. `‖E t v‖ ≤ exp (-(0.07/R₀) t) ‖v‖` for `v` orthogonal to `Ω`;
2. a vector fixed by some `E t`, `t > 0`, is a multiple of `Ω`;
3. the spectrum of `E t` lies in `{1} ∪ {|z| ≤ exp (-(0.07/R₀) t)}`;
4. `(0.07/R₀) ‖v‖² ≤ ⟨v, H v⟩` for `v ⟂ Ω` in the domain of `H`. -/
theorem mass_gap_of_test_058 (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ} (hR₀ : 1 ≤ R₀)
    (test : ∀ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.07 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.07 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.07 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re)
```

**Infinitely many periods are enough.** `Wilson.mass_gap_of_frequent_test_058` in `ContinuumGap/Frequent.lean` has the same conclusions, but the test must pass only at infinitely many periods of the sequence, not at all large ones. This is the strongest form in this package, and the theorem above is a special case. `mass_gap_SU_frequent_058` and `mass_gap_SU2_frequent_058` are the cases of SU(N) and SU(2).

<!-- ContinuumGap/Frequent.lean mass_gap_of_frequent_test_058 -->
```lean
/-- **The mass gap of the continuum theory, from the test at infinitely many periods.**  `R₀` is a
fixed physical size, `C.n N = 1/a_N` the number of lattice steps in one unit of length.  Suppose
that for infinitely many periods `C.R j` of the sequence there are infinitely many cutoffs `N` where
the box `L = R₀/a_N`, at the coupling of that period, passes the test
`2 log Z(L,2L,2L,2L) - log Z(2L,2L,2L,2L) ≤ 0.058`.  Then, on the Hilbert space `Hil` that is
reconstructed from the continuum correlations, with vacuum `Ω` and semigroup `E t = exp (-t H)`:
1. `‖E t v‖ ≤ exp (-(0.07/R₀) t) ‖v‖` for `v` orthogonal to `Ω`;
2. a vector fixed by some `E t`, `t > 0`, is a multiple of `Ω`;
3. the spectrum of `E t` lies in `{1} ∪ {|z| ≤ exp (-(0.07/R₀) t)}`;
4. `(0.07/R₀) ‖v‖² ≤ ⟨v, H v⟩` for `v ⟂ Ω` in the domain of `H`. -/
theorem mass_gap_of_frequent_test_058 (C : Construction ρ dU T) (hρ : Continuous ρ) {R₀ : ℕ}
    (hR₀ : 1 ≤ R₀)
    (test : ∃ᶠ j in atTop, ∃ᶠ N in atTop, BoxTest058 ρ dU (C.β N (C.R j)) (R₀ * C.n N)) :
    ∃ hS : TimeOrdered.OSContr T C.S,
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        ‖TimeOrdered.E hS t v‖ ≤ Real.exp (-(0.07 / R₀ * t)) * ‖v‖) ∧
      (∀ (t : ℝ≥0) (v : TimeOrdered.Hil hS), 0 < t → TimeOrdered.E hS t v = v →
        v = ⟪TimeOrdered.Ω hS, v⟫_ℂ • TimeOrdered.Ω hS) ∧
      (∀ t : ℝ≥0, spectrum ℂ (TimeOrdered.E hS t) ⊆
        insert 1 (Metric.closedBall 0 (Real.exp (-(0.07 / R₀ * t))))) ∧
      (∀ v h : TimeOrdered.Hil hS, ⟪TimeOrdered.Ω hS, v⟫_ℂ = 0 →
        Tendsto (fun t : ℝ≥0 => (((t : ℝ)⁻¹ : ℝ) : ℂ) • (v - TimeOrdered.E hS t v)) (𝓝[>] 0)
          (𝓝 h) → 0.07 / R₀ * ‖v‖ ^ 2 ≤ (⟪v, h⟫_ℂ).re)
```

Here `G` is a compact second countable topological group, `dU` its Haar probability measure, and `ρ : G → U(K)` a continuous homomorphism. `C : Construction ρ dU T` is the assumed structure. `∀ᶠ j in atTop` means "for all large j", `∃ᶠ N in atTop` means "for infinitely many N".

- **What must be tested.** One physical size R0, an integer number of units of length. At infinitely many periods R_j of the sequence, infinitely many cutoffs N are enough. The coupling is the one of the period R_j, not of the box R0.
- **The unit of length** is that of the periods R_j and of n N = 1/a_N. In the construction it is a_0 = 1, the coarsest lattice spacing.
- **The size of the box.** The integer L = R0/a_N tends to infinity with N, so nothing about small L is needed. The proof uses the test only where L >= 10^6 and R_j >= 25 R0.
- **The conclusion in words.** exp(-tH) has norm at most exp(-(0.07/R0) t) on the complement of the vacuum, and only multiples of the vacuum are invariant. By the spectral theorem the spectrum of H is contained in the union of {0} and [0.07/R0, oo). Lean states this for the bounded operators E t = exp(-tH), and as a lower bound for the energy. H itself is not constructed as an object.
- **The older threshold.** `Wilson.mass_gap_of_test`, `mass_gap_SU` and `mass_gap_SU2` in `SlabGap.lean` have the threshold 1/46 and the rate 0.0109/R0. They follow a different proof of the lattice part. The test with 1/46 implies the one with 0.058 (`BoxTest.to_058`). So the older theorem is now a corollary: its hypothesis is stronger and its rate smaller. It is kept because its proof is different.
- **A general form.** `Construction.mass_gap_of_gapAt` does not mention a test. Suppose that at each large period R_j there are infinitely many cutoffs where the transfer matrix on the box with period R_j has a gap μ in physical units, and where the sum of (x_i/x_1)^(R_j/a_N) over i >= 2 is at most w_j, with one μ > 0 and with w_j -> 0. Then the continuum theory has the mass gap μ. (It takes the slab formula as a hypothesis; `Slab.slabFormula_wilson` proves it.)

## What is assumed

1. **The test**, as above. It is open.
2. **The construction.** The structure `Construction` in `ContinuumGap/Join.lean`. Page numbers [p.N] refer to OpenAI, "Continuum Yang-Mills theory", 15 November 2026 (not peer reviewed, as far as we know). The labels are ours: C0 = spacings, periods and couplings; C1 = existence and smoothness of the limits; C2 = the lattice fields. This is the text of the file, letter for letter; `check.sh` compares the two.

<!-- ContinuumGap/Join.lean Construction -->
```lean
/-- **What is assumed about the construction.**  `W` is the space of finite combinations of field
monomials with labels `v_1, …, v_n`, smeared with smooth test functions of compact support in
configurations of distinct points, and of constants; `T.pos` are those at positive times.  The
lattice theory with cutoff `N` and period `R j` lives on the box with `R j * n N` sites in each
direction. -/
structure Construction where
  /-- C0 [p.14]: `n N = 1 / a_N`, the number of lattice steps in one unit of length; the lattice
  spacings are `a_0 = 1`, `a_m = a_(m-1) / L_m` with integers `L_m`. -/
  n : ℕ → ℕ
  n_pos : ∀ N, 0 < n N
  n_dvd : ∀ N, n N ∣ n (N + 1)
  n_large : Tendsto n atTop atTop
  /-- C0 [p.14; p.22, Theorem 4.2(2)]: the integer periods along which the limit exists -/
  R : ℕ → ℕ
  R_large : Tendsto R atTop atTop
  /-- C0 [p.14, (3.1)]: `β N R` is the bare coupling at cutoff `N` and period `R` -/
  β : ℕ → ℕ → ℝ
  /-- C0 [p.22, (4.1)]: the bare coupling is positive for large `N` -/
  β_nonneg : ∀ᶠ j in atTop, ∀ᶠ N in atTop, 0 ≤ β N (R j)
  /-- [p.16, p.18]: the lattice function of an element of `W`, a finite Riemann sum
  `a_N^(4n) ∑_x φ(x) ∏_i O_N(v_i; x_i)` of products of lattice fields -/
  fn : (N j : ℕ) → W → Links G (cube (R j * n N)) → ℂ
  /-- C2 [p.36, p.224-225]: lattice fields are continuous functions of the links -/
  fn_cont : ∀ N j A, Continuous (fn N j A)
  /-- the constant function -/
  fn_one : ∀ N j U, fn N j T.one U = 1
  /-- C2 [p.16, p.18]: a lattice field at `x` depends on the links in a fixed finite stencil at
  `x`.  So a function at times in `(0, d)` depends, for large `N`, only on the links in the slab
  between the times `0` and `d`. -/
  fn_slab : ∀ F ∈ T.pos, ∃ d₀ : ℕ, ∀ d, d₀ ≤ d → ∀ᶠ j in atTop, ∀ᶠ N in atTop,
    InSlab (d * n N) (fn N j F)
  /-- C2 [p.247-248, Lemma 22.2]: lattice fields at different points are translates of one
  function of the links.  So translation by the time `i / n m` is, for large `N`, translation by
  `i (n N / n m)` lattice steps. -/
  fn_move : ∀ A, ∀ m i : ℕ, ∀ᶠ j in atTop, ∀ᶠ N in atTop, ∀ U,
    fn N j (T.τ ((i : ℝ) / n m) A) U = fn N j A (moveLinks (i * (n N / n m)) U)
  /-- C2 [p.18; p.247-248, Lemma 22.2; p.260; p.270]: the lattice function of `F^θ` is the
  complex conjugate of the time reflection of the lattice function of `F` -/
  fn_pair : ∀ F ∈ T.pos, ∀ H ∈ T.pos, ∀ m i : ℕ, ∀ᶠ j in atTop, ∀ᶠ N in atTop, ∀ U,
    fn N j (T.prod F (T.τ ((i : ℝ) / n m) H)) U
      = osPair (fn N j F) (i * (n N / n m)) (fn N j H) U
  /-- the correlations at finite period -/
  Sper : ℕ → W → ℂ
  /-- the continuum correlations -/
  S : W →ₗ[ℂ] ℂ
  /-- C1 [p.18, (3.6); p.22, Theorem 4.2(2)]: at each large period of the sequence the limit
  `N → ∞` exists, for each function at distinct points -/
  lim_cutoff : ∀ A, ∀ᶠ j in atTop,
    Tendsto (fun N => expect ρ dU (β N (R j)) (fn N j A)) atTop (𝓝 (Sper j A))
  /-- C1: then the limit along the periods `R j` exists -/
  lim_period : ∀ A, Tendsto (fun j => Sper j A) atTop (𝓝 (S A))
  /-- C1 [p.18-19]: `S` is given by a smooth kernel at distinct points.  Used only through
  continuity in time. -/
  cont_move : ∀ A, Continuous fun t : ℝ => S (T.τ t A)
  /-- C1 [p.18-19], as `cont_move` -/
  cont_pair : ∀ F ∈ T.pos, ∀ H ∈ T.pos,
    ContinuousOn (fun t : ℝ => S (T.prod F (T.τ t H))) (Set.Ici 0)
```

3. **The space of functions.** The structure `TimeOrdered` in `ContinuumGap/Limit.lean`, again letter for letter:

<!-- ContinuumGap/Limit.lean TimeOrdered -->
```lean
/-- Functions of fields at distinct points, with the operations that the argument uses.
In the construction `W` consists of the finite combinations of field monomials smeared with test
functions that are supported in configurations of distinct points, and of constants. -/
structure TimeOrdered (W : Type*) [AddCommGroup W] [Module ℂ W] where
  /-- functions at positive times (and constants): the "positive combinations" -/
  pos : Submodule ℂ W
  /-- the constant function `1` -/
  one : W
  /-- translation in time by `t` -/
  τ : ℝ → W →ₗ[ℂ] W
  /-- `prod F H` is `F^θ H`: the conjugate of the time reflection of `F`, times `H`.  Its values
  are used only for `F` and `H` in `pos`; then the two factors live at different times. -/
  prod : W →ₗ⋆[ℂ] W →ₗ[ℂ] W
  one_mem : one ∈ pos
  τ_zero : ∀ A, τ 0 A = A
  τ_add : ∀ s t A, τ (s + t) A = τ s (τ t A)
  τ_one : ∀ t, τ t one = one
  τ_mem : ∀ {t : ℝ} {F : W}, 0 ≤ t → F ∈ pos → τ t F ∈ pos
  one_prod : ∀ H ∈ pos, prod one H = H
  /-- moving `F` up by `t` before the reflection is the same as moving `F^θ` down by `t` -/
  prod_τ : ∀ {t : ℝ} {F H : W}, 0 ≤ t → F ∈ pos → H ∈ pos →
    prod (τ t F) H = τ (-t) (prod F (τ t H))
  /-- `F` lives at bounded times: moved up far enough, `F^θ H` is a function at positive times -/
  dur : ∀ F ∈ pos, ∃ d₀ : ℝ, ∀ d, d₀ ≤ d → ∀ H ∈ pos, τ d (prod F H) ∈ pos
```

Remarks on these assumptions:

- **Which periods.** The limit is taken along one sequence R_j, and the test must pass at infinitely many R_j of this sequence. The source shows that every unbounded set of admitted periods contains a sequence along which the limit exists (Theorem 4.2(2)). So a test that passes on an unbounded set of admitted periods is enough for at least one limit. Different sequences may give different limits; the theorem holds for each limit whose sequence has infinitely many passing periods.
- **Small N.** Where the paper does not define the fields, `fn` may be any constant, 1 for the constant function 1. The conditions speak about large N.
- **`W`** stands for the formal finite combinations of field monomials, with labels in the reference spaces of the paper, smeared with test functions supported at distinct points, and of constants. `pos` consists of the constants and of those at times > 0. The product F^θ H has distinct points if F and H are in `pos`. Elsewhere `prod` is extended by a linear projection onto `pos`, and no rule uses these values. That this space satisfies the rules is an elementary check on paper.
- **Not assumed:** reflection positivity, hermiticity, normalisation and time invariance of the continuum state (proved, `Wilson.osState`), and the transfer matrix formula for time slabs (proved, `Slab.slabFormula_wilson`).
- **We wrote these assumptions down from the paper.** We have not derived them in Lean from the released code of the construction. The project of da Silva Junior (see Credit) works with that code directly.

## What is not proved

- **The test** at the couplings that matter, which grow without bound with the cutoff. In this package it is proved only for tiny couplings, with the threshold 1/46: at every L for couplings from 0 to 1/(8832 L^4) (`boxNumber_small`), and by doubling (`boxNumber_double`) at L = 1, 2, 4, 8, ... for couplings from 0 to 1/8832.
- **The construction.** Every field of `Construction` is assumed, first of all that the limits exist. Lean does not know which fields or which couplings are meant: `β` may be any table that is nonnegative for large N.
- **That there is anything besides the vacuum.** The theorem also holds if the Hilbert space is one-dimensional, and then it says nothing. That `W` contains the gauge fields is an identification made in words. For every compact group the constant functions alone satisfy all fields of `Construction`, and then there is only the vacuum (`AnyGroup.lean`).
- **Clustering in all directions** of space-time, the joint spectrum of energy and momentum, Lorentz covariance.
- **One phase:** that different sequences of periods, or other boundary conditions, give the same theory.
- **That the mass is finite.** The theorem is a lower bound.
- **States that the fields do not generate** from the vacuum.
- **That the test is necessary** for a gap.
- **The operator H** is not constructed in Lean, and no value of R0 is known for which the test holds.

## How to check it

Install [elan](https://github.com/leanprover/elan), then run in this folder:

    ./check.sh

| Step | What it does |
|---|---|
| words | the source files contain no `sorry`, `axiom`, `native_decide` or metaprogramming words |
| readme | the Lean code shown in this file is the code of the source files, letter for letter |
| cache | `lake exe cache get` downloads the compiled Mathlib for the pinned revision |
| build | `lake build` compiles all files; an unfinished proof is an error |
| axioms | `scripts/CheckAxioms.lean` reads the compiled files. Each of the 121 main theorems must be there, and every declaration must rest on `propext`, `Classical.choice` and `Quot.sound` only |
| kernel | `leanchecker`, which is part of Lean, sends every declaration of this package through the kernel again, file by file |
| planted | Lean must reject each of the 12 planted variants in `test/Planted*.lean`, because the proof fails and not because of a misspelt name or a syntax error, and must accept the controls beside them |

The last line is `RESULT OK` or `RESULT FAIL`, and the exit code is 0 only for OK. The full output is in `check.log`.

- **Versions.** Lean 4.33.1 and Mathlib v4.33.1. `lake-manifest.json` pins the revision of every dependency.
- **Disk.** About 8 GB for Mathlib and its cache, and 2.7 GB for Lean itself.
- **Time.** 1 h 24 min without the download, with two threads at low priority on a computer busy with other work (final run; the earlier runs took up to 2 h 48 min). We have not timed it on an idle one.
- **Memory.** One Lean process can show up to 4.5 GB, most of it Mathlib files mapped from disk. If memory is short, set `LEAN_NUM_THREADS=2`; at most two files are then compiled at once. On macOS, `WAITMEM=20 ./check.sh` also waits before each compilation until 20 per cent of the memory is free.
- `./check.sh --no-cache` skips the download if the compiled Mathlib is already in `.lake/packages`.
- `test/test_check.sh` tests the check itself. It plants one defect at a time in a tiny project (a `sorry` in several disguises, a new axiom, a lost theorem, an assumption that this file does not show, a planted variant that Lean accepts, and others) and runs the same script. It needs only Lean.

**What the check cannot tell you.** `leanchecker` uses Lean's own kernel, so it is not an independent implementation. No program can check that the definitions mean what the text says, or that the assumptions are true of the construction. For that, read the assumptions above and the definitions below.

### What we tested

On one computer (macOS, Apple silicon), 23 December 2026. The compiled Mathlib of the pinned revision was already unpacked; the cache tool found it up to date.

**The complete run of the present text: `RESULT OK`, in one run from an empty build folder** (`logs/full-check-final.log`). 08:24 to 09:47: build 49 minutes, axioms 5, kernel 25, planted variants 5. 43 files, 121 main theorems, 2080 declarations. After this run only this section, the line on time above, the first paragraph of the introduction, the section "Who has checked what" and the logs were changed.

Runs 1 and 2 are runs of the previous text. Since then the following was added: `Frequent.lean`, the theorems `any_group_058` and `constants_vacuum_only` in `AnyGroup.lean`, one planted variant, and the lines of the check that belong to them. The namespace of `AnyGroup.lean` has a new name. Comments in the Lean files and this README were corrected. No other definition, statement or proof was changed.

- **Run 1, from an empty build folder: `RESULT FAIL`, at the last step** (`logs/full-check-run1.log`). The steps words, readme, cache, build, axioms and kernel passed. Then `check.sh` stopped at `PlantedLimit.lean`. Lean had rejected both planted variants there for the intended reason, but with the words "Application type mismatch", and the script accepted only "Type mismatch".
- **Run 2, after adding these words to `check.sh`: `RESULT OK`** (`logs/full-check-run2.log`). All steps ran again. The Lean sources were the same as in run 1, so `lake build` found the compiled files of run 1 up to date and compiled nothing again.
- **The planted defects: 50 runs of the present script, all as expected** (`logs/planted-defects.log`).

So for the previous text every step has passed, but not in one run from an empty folder with the final script.

Not tested: a download of Mathlib for this package, a fresh clone, Linux, Windows, and any other computer.

## Definitions to read

The theorem rests on these definitions and on nothing else that needs to be read.

| Name | File | Meaning |
|---|---|---|
| `Site`, `next`, `Links` | `LatticeGap/YMFinal.lean` | sites of the periodic box with sides n0, ..., n3; the neighbour in direction mu, modulo the side; one group element for each site and direction |
| `plaquette`, `wilsonAction` | same | U(x,mu) U(x+mu,nu) U(x+nu,mu)^-1 U(x,nu)^-1; beta times the sum over all sites and all pairs mu < nu of 1 - Re tr rho(U_p)/K |
| `Z` | same | the integral of exp(-action) over all links, with the product of the measure dU |
| `SU`, `SU.incl`, `SU.haar` | `LatticeGap/SUN.lean` | SU(N), its inclusion in U(N), its Haar measure with total mass 1 |
| `cube`, `expect` | `ContinuumGap/Box.lean` | the box with four equal sides; the expectation in the Wilson measure |
| `later`, `flip`, `InSlab`, `moveLinks`, `flipLinks`, `osPair` | same | a site moved up in time; a site reflected in time; dependence on the links of a time slab only; translation in time; time reflection, with the inverse on time links; F^θ τ_s H on the lattice |
| `BoxTest058` | `ContinuumGap/Gap58.lean` | the test, shown above |
| `TimeOrdered`, `Construction` | `Limit.lean`, `Join.lean` | the assumptions, shown above |
| `OSState`, `OSContr` | `Limit.lean`, `Hilbert.lean` | a normalised, hermitian, reflection positive, time-invariant state with continuous correlations; the same, with translation in time a contraction |
| `Pre`, `Hil`, `vec`, `Ω` | `Hilbert.lean` | the functions at positive times with the inner product S(F^θ H); its completion (null vectors are divided out); the vector of a function; the vector of the constant 1 |
| `shift`, `E` | `Hilbert.lean` | translation in time; its extension to `Hil`, which is exp(-tH) |

With the defining representation of SU(2) the normalisation gives beta = 4/g^2. Direction 0 is time.

## How the proof goes

1. **From one box to all larger boxes** (`Purity.lean`, `Growth.lean`, `LargeBox.lean`). The transfer matrix on a box with transverse sides w has weights x_1 >= x_2 >= ...; Z(T;w) is the sum of x_i^T. In Lean this formula defines the x_i (`IsTransferWeights`). If P(L) <= 0.058 and L >= 10^6, then on every box with transverse sides at least 2L, x_i <= exp(-0.07/L) x_1 for i >= 2. For T >= 25 L and sides between 2L and 2T, the sum over i >= 2 of (x_i/x_1)^T is at most exp(-0.07 T/L). The method is SYLforge's. Its last step is used seven times here, at the sizes L, 2L, 3L, 5L, 8L, 14L, 25L; used once, it gives 0.03/L on such large boxes. The rate 0.01/L from L = 20 on (`OneBox.lean`) has constants for L >= 256, and tables of exact steps for 20 <= L < 256.
2. **The transfer matrix** (`Slab*.lean`). For a continuous function F of the links between the times 0 and k, 1 <= k <= M-1, the expectation is a trace: Z times the expectation of F is Tr(X_F T^(M-k)). The operator of F^θ τ_s H, moved up by k so that it lives between the times 0 and 2k+s <= M-1, is X_F* T^s X_H. This holds on every periodic cube with side M, for every beta >= 0, also for functions that are not gauge invariant.
3. **Two bounds on one box** (`Torus.lean`). With 1 + kappa = Tr T^M for the normalised T, the state of the box differs from the vacuum value of F by at most the square root of (kappa times the expectation of F^θ F). Vacuum correlations decay with the ratio of the two largest eigenvalues.
4. **The limit** (`Limit.lean`, `Join.lean`, `Gap58.lean`). In physical units the rate is 0.07/R0, and kappa is at most exp(-0.07 R_j/R0) at the period R_j, uniformly in the cutoff. So the error vanishes in the limit and the decay stays. For the test at infinitely many periods only (`Frequent.lean`) one keeps these periods and drops the others; the limit S is the same.
5. **The Hilbert space** (`Hilbert.lean`). Decay of all correlations with one rate gives the gap, the unique vacuum and the spectrum.

**Is the statement empty?** No example with a state besides the vacuum is known to satisfy all hypotheses. (With all couplings zero they hold also for true gauge fields, by an argument on paper, but the limit is trivial.) That the test holds at the couplings of the construction is the open problem. In Lean:
- `Trivial.lean`: for the trivial group all hypotheses hold together (with the threshold 1/46, hence with 0.058). `AnyGroup.lean`: for every compact group the constant functions form a `Construction`, and at coupling 0 the test holds at every size, so all hypotheses hold together (`any_group_058`). Both examples contain the vacuum and nothing else (proved for the second, `constants_vacuum_only`).
- `Model.lean`: a model with one excited level satisfies every hypothesis of the limit theorem, with states different from their limit. In it the rate 2m is false (`model_sharp`). A mixture of two phases satisfies every hypothesis except kappa_j -> 0, and there the conclusion is false (`two_phases`).

## Files

| File in `ContinuumGap/` | Content |
|---|---|
| `Frequent.lean` | the final theorems with the threshold 0.058 and the test at infinitely many periods; the strongest form |
| `Gap58.lean` | the same with the test at all large periods; the general form `mass_gap_of_gapAt` |
| `SlabGap.lean`, `Join.lean` | the final theorems with 1/46; the structure `Construction` |
| `Torus.lean`, `Limit.lean`, `Hilbert.lean` | steps 3, 4 and 5 |
| `Box.lean` | time slabs, time reflection, expectations; what the lattice bounds give for the transfer matrix |
| `SlabOp.lean`, `SlabSpec.lean`, `SlabGeom.lean`, `SlabFeature.lean`, `SlabKer.lean`, `SlabWilson.lean` | step 2: integral operators, the spectral theorem used, slices of the box, the transfer kernel, kernels of slab functions, the formula |
| `Model.lean`, `Trivial.lean`, `AnyGroup.lean` | examples |

| File in `LatticeGap/` | Content |
|---|---|
| `YMFinal.lean`, `SUN.lean` | the Wilson theory: definitions, weights, one-box theorems with 1/46; SU(N) |
| `Purity.lean`, `Growth.lean`, `Rows.lean`, `RowsData.lean`, `OneBox.lean`, `Wilson58.lean` | the threshold 0.058 for L >= 20 with the rate 0.01/L, 0.030 for every L >= 1, 0.04445 at L = 2, and others |
| `LargeBox.lean` | the threshold 0.058 for L >= 10^6 with the rate 0.07/L |
| `Trace.lean`, `Fock.lean`, `Lattice.lean`, `Wilson.lean`, `Reorder.lean` | the trace formula for the Wilson action |
| `YMThreshold.lean`, `YMWeakBox.lean`, `Shapes.lean`, `YMBox.lean`, `Consequences.lean` | the proof with 1/46, a test with several levels, box shapes, an earlier version, consequences |
| `Ladder.lean`, `LadderBox.lean`, `YMLadder.lean`, `LadderRemarks.lean`, `Ladder58.lean` | conditional theorems on the lattice: if each doubling of the box extends the range of couplings where the test passes by at least one fixed amount, there is a gap at every coupling. The final theorems do not use them |

`scripts/CheckAxioms.lean` and `test/` belong to the check, `logs/` holds the output of our runs. `scripts/gen_rows.py` wrote the tables in `RowsData.lean`; Lean checks every row, so the script need not be trusted. `Planted.lean` belongs to the ladder, `Planted058.lean` to the threshold 0.058, `PlantedLimit.lean` to the limit theorem, `PlantedSlab.lean` to the transfer matrix, `PlantedGap58.lean` and `PlantedFrequent.lean` to the final theorems. The header of each file says whether the planted statements are false or only out of reach of the proof.

## Credit

**Most of this implication is not new, and we make no claim of novelty.**

- **The one-box test** goes back to OpenAI's work on the Haldane gap (September 2026). T. Grover extended it to quantum lattice systems in every dimension (arXiv:2611.07400, 5 November 2026). For gauge theories it is in E. Sussman and L. Alpoege, in three dimensions, with the passage to the continuum (manuscript YM3_II, 1 November 2026). On our pair of boxes in four dimensions it is in D. Bhattacharjee, U. Bhattacharya, J. M. Lockwood, T. Romanov, I. J. Sessford, S. Singha Roy, "Proof of the Yang-Mills Mass Gap from a Finite-Volume Bound" (preprints.org 202611.1282; first version 12 November 2026; we read version 4 of 8 December, where the threshold is 1/4097), and in M. Maloney (Zenodo 24628312, 28 November 2026), who has 1 - exp(-P) <= 1/48 for SU(3), nearly the same as our older threshold 1/46. K. Remondiere (Zenodo 24287758, 16 November; its abstract also names Lean files) and rStation, note 4 (2 December), have the test on cubes. We have read only the web pages of the last three.
- **The way to the continuum limit** is that of Bhattacharjee et al., version 4 (8 December 2026): step 3 is their Lemmas 14 and 12, step 4 their Theorems 14 and 15.
- **The threshold 0.058 and its proof** are due to SYLforge, "An information test on one Wilson torus", draft of 13 December 2026 (repository SYLforge/yang-mills-spectral-tests).
- **The same implication on paper.** SYLforge, "Exterior powers and gaps above a finite band" (13 December 2026), Section 10, and Section 6 of the draft above: a box of bounded physical size that passes at arbitrarily large periods and arbitrarily fine lattices gives a gap in every phase, under a list of assumptions on the limit. Our theorem, in the form with infinitely many periods, has the same order of limits and the same quantifiers.
- **An earlier Lean proof.** J. C. da Silva Junior, "Yang-Mills mass gap: a Lean 4 reduction to one finite-volume inequality" ([Zenodo 25508176](https://zenodo.org/records/25508176), 16 to 22 December 2026, [repository](https://github.com/JoseClaudioSJr/yang-mills-mass-gap-lean)). By the statements we read, it is a Lean proof over the November construction itself, for every gauge group in it: a passing box of bounded physical size, at the couplings of infinitely many periods and at all large cutoffs, gives a gap and one phase for a suitable refinement, with the threshold 0.058 for L >= 256. That is much more than this package, where the construction is a list of assumptions. The form with infinitely many periods is in that project; here it is `Frequent.lean`. Infinitely many cutoffs at each of these periods are enough, as in SYLforge's draft. We have not built that project and copied no code from it. The use of this package is that the few facts needed can be read off from one structure.
- The transfer matrix of the Wilson theory and its formula for time slabs are standard.

None of the works named here is peer reviewed, as far as we know.

## Who has checked what

- Lean's kernel has checked every proof.
- One internal AI referee compared the assumptions and the statements of `Join.lean`, `Limit.lean`, `Hilbert.lean` and `Box.lean` with the paper and found no false assumption. AI referees also compared the definitions and statements of `YMFinal.lean`, `SUN.lean` and the ladder files with their description. Their corrections to the wording are included.
- A second internal AI referee read `Slab*.lean`, `Gap58.lean`, `AnyGroup.lean` and this README, and checked the slab formula by exact sums over small finite groups. A third read the files on the threshold 0.058, with `LargeBox.lean`, and redid the recursion with his own program; it gives 0.0955/L where Lean has 0.07/L. Neither found an error in the Lean statements. Their corrections to this text and to the comments in the Lean files are included.
- The theorem with infinitely many periods was proposed by the second referee. It has compiled a proof of the same form for exponential decay, from which the four conclusions follow. The final text of `Frequent.lean` and `AnyGroup.lean` was read later by a fourth internal AI referee (paper/referee6 in the main folder), who found the statements right. The corrected comments in the other files have not been read again.
- The files were written by AI systems. No human expert has read them yet.
