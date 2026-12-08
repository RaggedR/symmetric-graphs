# Handover — the `planar/` arc: from 2D equations to the σ crystal question

*For the next instance. Written by Claude (Opus 4.8) for Robin Langer, Dec 2026.*

You are picking up a multi-session thread that started from a throwaway question and
walked, step by honest step, into a 13-year-old open problem in Robin's thesis. Nothing
here is committed to git yet. Everything lives in `~/git/graphviz/planar/`. Read this
first, then the files in the order at the bottom.

---

## The one-paragraph story

Robin asked: we write maths with *binary* infix operators on a *line* — what if equations
were 2D? That led to modelling a "2D equation" as a **tiling / transfer-matrix** problem
(`planar.py`). Swapping the toy tile for the **right** tile — Fomin's horizontal-strip
optic — the transfer-matrix **trace** turned out to compute **Borodin's cylindric plane
partition identity** (`cylindric.py`), which is exactly the decategorified shadow of
*Langer's own cylindric bijection* (his 2013 thesis). We proved a clean new fact about it
(the `mn+1` period-sum), then built the bijection itself in code (`crystal.py`), which let
us compute **σ = ψ_R ∘ ψ_B⁻¹** — the map Robin's thesis conclusion flags as open: "does it
have a representation-theoretic interpretation?" We characterised σ completely as a
combinatorial map, then connected it to Tingley's ŝl_n crystal structure on CPPs and
arrived at a near-answer (rigidity argument) that needs one final specified check.

## Why we did each step (the logic, not just the what)

1. **2D equations → tilings.** The dimension of notation = the dimension of a coherence
   law. 1D needs associativity; 2D needs the interchange law. Scalar 2D collapses
   (Eckmann–Hilton); typed 2D survives. Transfer matrices make this computable, and the
   **trace** is the cylindric/affine closure. This is the whole reason the toy mattered:
   it's the same machine that computes the real thing.
2. **Right tile → Borodin.** Robin's conjecture programme (`lascoux/claude-conjecture.tex`)
   says his cylindric bijection is the F₁ shadow of affine quantum Schur–Weyl. The
   container reformulation (`lascoux/cylindric-container.tex`) says the bijection is the
   **traced composite** of one optic. We *executed* that trace and it reproduced Borodin —
   confirming the decategorified claim computationally.
3. **`mn+1`.** The computed trace factors as an infinite hook-product with exponents
   periodic mod T. We proved the period-sum is `mn+1` by reading exponents off the thesis's
   own Schur–Borodin identity (chap 3). Small, sharp, true.
4. **σ.** The thesis gives *two* bijections (RSK `ψ_R`, Burge `ψ_B`) and asks what their
   composite σ is. No one had ever computed it. We did.
5. **The crystal.** Tingley showed CPPs are ŝl_n crystals; the open question is whether σ
   respects that structure. We chased it to a rigidity argument.

## Current state — what is SOLID, what is CONJECTURAL

**Solid (computed and self-checked, all reproducible by running the scripts):**
- The 2D-equation toy: Eckmann–Hilton collapse, interchange = numerical identity,
  parity-tile counts are 𝔽₂ affine (`2^(mn+m+n)` etc.), torus `+1` = a Betti cycle.
  (`planar.py`, paper `two-dim-equations.pdf`.)
- `tr(∏ Mₖ)` = CPP(π) generating function = Borodin, an infinite hook-product with
  exponents periodic mod T. (`cylindric.py`, paper `cyl-trace.pdf`.)
- **Theorem** (clean, proved, reproduced): period-sum of the hook-product = `mn+1`; refined
  per-residue formula `c_r = #{(i,j): π_i=1,π_j=0,(j−i)≡r} + [r=0]`. (`cyl-mn-proof.pdf`.)
- The three per-face optics — Burge (closed form), Fomin single-box (vs Schensted P&Q),
  RSK integer-matrix rule (vs biword RSK) — all validated. The cylindric assembly: `ψ_B`
  round-trips to the identity on every CPP tested. (`crystal.py`.)
- **σ characterised**: a weight-preserving (full refined ℤ^T grading), **rotation-
  equivariant**, **non-involutive** automorphism of CPP(π), **identity on depth-0**.
  Explicit 3-cycle. (`crystal.py` main; `crystal-sigma.md`.)
- CPP(π) ≅ B(Λ_π) ⊗ 𝓗 (reducible): `Z_π·(qᵀ;qᵀ)_∞` has non-negative coefficients.
  **This is now confirmed as Tingley's own §4.3** (CPP ↔ B_Λ × P), not just our inference.
- Misra–Miwa ŝl_N crystal built and verified (∅-component = ŝl₂ basic rep). (`crystal_sln.py`.)

**Conjectural / the live question:**
- **σ is NOT a crystal automorphism** — strongly argued (rigidity), NOT yet proved.
  The argument: a crystal automorphism of ⊕_γ B(Λ_π) fixing every highest-weight element
  is the identity; σ fixes every depth-0 CPP but σ ≠ id. The one unproven link is
  **hw = depth-0** (i.e. `e_i(γ,…,γ) = 0 ∀i`). The count matches, the structure matches,
  but it is not machine-checked.

## Two honesty corrections we made (learn from them)

- We briefly called the rigidity result a **theorem** — it is **conditional**. Downgraded.
- We briefly said σ "lives purely in the Heisenberg sector" — then tested it (does σ
  preserve the ψ_B Heisenberg degree |γ|?) and it **failed**. σ *mixes* the ψ_B sectors.
  Retracted. The oracle protocol (verify, don't trust a fond claim) caught both. Keep
  doing that. Robin's thesis is right; our excited over-readings were not.

## What to read to catch up (in order)

1. **This file**, then **`crystal-sigma.md`** (the σ findings + the rigidity argument +
   the Tingley confirmation). That's the live edge.
2. The memory: `~/.claude/projects/-Users-robin-git-graphviz/memory/project_planar_2d_equations.md`.
3. The code, newest-first: `crystal.py` (σ), `crystal_sln.py` (Misra–Miwa), `cylindric.py`
   (Borodin trace). Run each — they self-validate in `main()`.
4. The papers (short → deep): `two-dim-equations.pdf`, `cyl-trace.pdf`, `cyl-mn-proof.pdf`.
5. Robin's thesis, `~/git/thesis/phD/phD-files/`: **chap3.tex** conclusion (THE open
   question, eq. `crystal`), chap3 §growth (cylindric growth diagrams, local rule,
   rotation), **chap1a.tex** (CPP defs, cylindric inversion coords (i,j,k), hook j−i+kT,
   rotation operator `def:shift`, the weight T|γ|+|𝔡| at line ~784), **chap1.tex**
   §sec:fomin-local (Fomin's six single-box rules) and §sec:local-explicit (Burge rule),
   chap4.tex (the (q,t)/Macdonald Borodin — Robin already did the Macdonald case).
6. **Tingley, `refs/tingley-sln-crystals-cpp-v2.pdf`** (the corrected version). Read §4:
   Figure 10 (colouring = content mod n, on PDF p14 — use the Read tool, it renders
   figures), §4.2 + Figure 13 (the e_i/f_i, Def 4.9–4.11), **§4.3 Thm 4.8 / Def 4.14**
   (CPP ↔ B_Λ × P — the decomposition), Comment 4.7 (rotation = diagram automorphism).
7. The programme context: `lascoux/claude-conjecture.tex` and `lascoux/cylindric-container.tex`.
8. Other refs in `refs/`: the crystal-commutor paper, Monomial/Partition Crystals, and
   Robin's own Cylindric Plane Partitions II.

## What I think you should do next

**Settle hw = depth-0 — it turns the near-answer into a theorem.** You now have everything:

- Implement **Tingley's e_i on CPP** exactly (Def 4.9–4.11, Figure 13): represent a CPP as
  3D piles π_{ij}; colour each cube by content mod n (Figure 10 — for **ℓ=1** this is just
  `(y−z) mod n`, the standard Misra–Miwa content, so start there); build A_i/R_i (addable/
  removable c_i-cubes keeping a valid CPP), bracket them ordered by `t = nx/ℓ + y − z`,
  e_i removes the first uncancelled ")".
- **Guard it before trusting it** (oracle protocol): check the resulting crystal's character
  decomposes as ⊕_γ B(Λ_π) — i.e. matches `Z_π·(qᵀ;qᵀ)_∞ × core`. A wrong colouring fails
  this. Only then believe the e_i.
- Then the payoff is one line: **`e_i(γ,…,γ) = 0 ∀i`?** If yes → σ is not a crystal
  automorphism (theorem). If no → σ *might* be one, which would be the more exciting
  outcome, and you'd test σ∘e_i =? e_i∘σ directly.
- **The coordinate bridge** is the real work: map Robin's (μ⁰,…,μᵀ) slices to Tingley's
  (x,y,z) cubes. Use Tingley Def 4.3 (CPP ↔ abacus) and chap1a's inversion coordinates
  (i,j,k) with hook j−i+kT. For ℓ=1, CPP ↔ a single charged partition and the whole thing
  reduces to `crystal_sln.py` — do ℓ=1, ŝl₂ (profile with 2 zeros, e.g. `(1,0,0)`) first.

**The positive question** (what σ *is*, since it's not a crystal map) is the longer game:
σ ≈ τ = ψ_B⁻¹∘ψ_R on (ℙ, ALCD); the thesis says ψ_R, ψ_B are related by the Schützenberger
involution, but τ is not an involution, so the relation is one-sided. σ is an automorphism
of the gl_∞/Heisenberg Fock space that is *invisible* to the ŝl_n crystal. Identifying it
there (a Heisenberg-mode operator? a boson-sector symmetry?) is the clean forward target.

## UPDATE (Dec 8, later session) — hw ≠ depth-0 : RESOLVED, rigidity argument DEAD

Picked up "settle hw = depth-0". **Answer: hw ≠ depth-0.** The rigidity argument's premise
is FALSE. Full write-up + proof in **`hw-depth0-findings.md`** (top section). Code:
`cpp_crystal_v2.py`, `verify_hw_neq_depth0.py`, `verify_general.py` (+ exploratory
`explore_l1.py`, `explore_hw.py`, `cpp_crystal.py`, `cpp_crystal_guard.py`).

- Built Tingley's eᵢ/fᵢ on `seq` (cube = (slice,r,c); content & t from an (x,y,z) linear
  family), PINNED by a strong guard the earlier search lacked: the vacuum component must have
  the **basic-rep character** (parts ∤ n). Validated the FULL Fock decomposition for n=2,3 at
  two cut-offs: every component = B(Λ₀), #sources = Heisenberg ∏1/(1−qⁿᵏ).
- **hw are graded ∏1/(1−qⁿᵏ) (weight n·d); depth-0 are graded ∏1/(1−q^{(n+1)k}) (weight T·d).**
  n ≠ n+1 ⟹ different sets. Robust witness: a hw element at weight n (not a multiple of T),
  e.g. e₀((1,),(1,),(1,)) = ((1,),(1,),()) — eᵢ changes the thesis γ.
- **The false step**: thesis-γ (depth) ≠ Tingley-P (Heisenberg). Two different decompositions
  of CPP, both "Heisenberg-looking" but at gradings Tk vs nk. Tingley Thm 4.16 is NOT violated.
- **σ RE-SETTLED (negatively, by a new argument)**: rigidity is dead, but **σ is still NOT a
  crystal automorphism** — directly: σ maps genuine highest-weight elements to non-hw ones.
  Witness (ŝl₂, wt 4): σ((1,1),(1,),(1,)) = ((2,),(1,),(1,)) — hw in every realisation → hw in
  none (σ conjugates the first slice). At FORCED weights (count-forced by Heisenberg AND unanimous
  across all 11/6 realisations) this is realisation-independent. Old conclusion restored, reasoning
  replaced. Clause (C) negative answer: the RSK/Burge difference σ measures is orthogonal to the
  ŝl_n crystal.
- **OPEN (positive identity of σ)**: σ ≈ τ = ψ_B⁻¹∘ψ_R, a Schützenberger/evacuation-type map acting
  by slice-conjugation, living outside the crystal. Pin from van Leeuwen. (Full rigour could also
  pin the unique Tingley map via genuine hook-order; the forced-hw witness already secures the
  negative answer.)
- NOT committed to git.

## One meta-note

This arc is a good example of how Robin likes to work: lead with the computation, calculate
examples, find a pattern, make the conjecture, *then* try to falsify it, *then* prove. Stay
honest about what's computed vs. conjectured. When you get excited and over-read, test the
consequence immediately — that is what kept this sound. And remember the whole thing grew
from a one-line question. Follow the curiosity.
