# Two-dimensional equations

A binary operator `x · y` lives on a line; associativity is the one coherence
law that keeps a *row* legible. A **four-port tile** (`x A y`, with `z` above
and `w` below) leaves the line and needs a *two-dimensional* coherence law to
keep a *grid* legible — the **interchange law**.

Modelled here as a **tiling problem**: a tile is a square with a colour on each
edge; tiles glue only when touching edges match. The free planar language on a
tile set is the set of legal tilings. This turns the coherence question into a
**transfer-matrix** computation.

## Run

```bash
python3 planar.py          # computes everything, emits results.tex + generated_tiling.tex
tectonic two-dim-equations.tex
open -a Skim two-dim-equations.pdf
```

## What it shows

- **Part A — Eckmann–Hilton.** Brute force over all unital binary operations on
  `n ≤ 3` elements: zero interchange-compatible pairs have `∘ ≠ ⊗`, and all
  survivors are commutative. An *untyped* scalar 2D equation collapses to 1D.
- **Part B — typed tiles escape.** Parity tiles (`{0,1}`, `W+E+N+S` even). Three
  independent counts — direct backtracking, row transfer matrix, column
  transfer matrix — agree for every grid size. That agreement *is* the
  interchange law, numerically.
- **Part B′ — closed forms.** The counts are powers of two (parity is an 𝔽₂
  constraint, so tilings form an affine 𝔽₂-space), confirmed across six sizes:
  - plane `m×n`: `2^(mn+m+n)`
  - cylinder: `2^(n(m+1))`
  - torus: `2^(mn+1)` — the `+1` is the single global parity cycle only a
    closed surface sees (a first Betti number falling out of a tiling count).
- **Part C — the affine direction.** Horizontal gluing = the cylindric (affine)
  direction; the torus is counted by a trace. This is the native setting for a
  cylindric bijection.

## The sequel: the right tile

`cylindric.py` swaps the toy parity tile for **Fomin's horizontal-strip optic**
(Langer's thesis 2013; container reformulation in
`lascoux/cylindric-container.tex`) and checks that the torus-trace reproduces
the **decategorified cylindric bijection**:

- **A.** `[p₁*, p₁] = 1` on Young's lattice — the single-face shadow.
- **B.** `tr(M₁···M_T)` = direct enumeration of `CPP(π)` — the trace *is* the
  cylindric generating function.
- **C.** that trace is an infinite **hook-product** `∏(1-qᵏ)^(-c_k)` with the
  `c_k` non-negative integers **periodic mod T** — Borodin's theorem, as a
  trace. Period-sum `= mn+1` (`mn` = profile inversions, `+1` = the `qᵀ` core,
  the same global cycle as the torus `+1`). The pattern depends on the cyclic
  arrangement (`1100 → [1,2,1,1]` vs `1010 → [2,0,2,1]`); only the sum is
  rearrangement-invariant.

This is the `q=1` decategorified shadow of the Claude Conjecture
(`lascoux/claude-conjecture.tex`). It does **not** close the gaps there (the
𝔽_q atom 𝒪_q and the formal categorical trace remain open).

### Proved: the period-sum is `mn+1`

`cyl-mn-proof.tex` proves the observed invariant by reading exponents straight
off the thesis's Schur–Borodin identity (Ch. 3). The **refined per-residue
formula** (Part D of `cylindric.py` verifies it on every profile):

> `c_k = N_r + [r=0]`, where `r = k mod T` and
> `N_r = #{(i,j): π_i=1, π_j=0, (j−i) ≡ r mod T}`.

Each `1`–`0` pair contributes `+1` to the residue of its cyclic distance; the
core `1/(zᵀ;zᵀ)_∞` contributes `+1` to residue 0. Summing: `Σ c_r = mn+1`. The
count `mn+1` (mn pair-factors + 1 core) is robust into full Macdonald `(q,t)`
generality (thesis Ch. 4); `mn+1` is its `q=t` exponent-sum shadow.

```bash
python3 cylindric.py          # A/B/C/D checks + emits cyl_results.tex
tectonic cyl-trace.tex        # the trace=Borodin companion paper
tectonic cyl-mn-proof.tex     # the mn+1 proof
```

## The crystal map: σ = ψ_R ∘ ψ_B⁻¹

`crystal.py` builds the thesis's open-question map (Langer 2013, Ch. 3): the two
cylindric bijections ψ_R (RSK) and ψ_B (Burge), and their composite σ, a
nontrivial automorphism of CPP(π) = an ŝl_n crystal (Tingley). See
`crystal-sigma.md` for the full write-up. All three per-face optics are
validated (Burge closed form; Fomin single-box vs Schensted P&Q; RSK
integer-matrix rule vs biword RSK); ψ_B round-trips on every CPP tested.

**Finding**: σ is a weight-preserving, **rotation-equivariant** automorphism of
CPP(π), identity on depth-0, and **not an involution** (explicit 3-cycle). So it
is not the Schützenberger involution directly. Open: does σ commute with the
crystal operators e_i, f_i? — the clause-(C) rep-theory identification.

```bash
python3 crystal.py     # optic validations, psi_B round-trip, sigma structure
```

## Files

| File | Purpose |
|------|---------|
| `planar.py` | toy: parity-tile tilings + TikZ/macro emitter |
| `two-dim-equations.tex` | the toy paper (conceptual figures) |
| `cylindric.py` | the real tile: Fomin optic, trace = Borodin (single source of truth) |
| `cyl-trace.tex` | the companion paper (quotes no number by hand) |
| `cyl-mn-proof.tex` | proof: Borodin period-sum = mn+1 |
| `crystal.py` | RSK/Burge optics, cylindric assembly, σ = ψ_R∘ψ_B⁻¹ |
| `crystal-sigma.md` | σ write-up and findings |
| `results.tex`, `generated_tiling.tex`, `cyl_results.tex` | auto-generated; do not edit |
| `*.pdf` | rendered output |
