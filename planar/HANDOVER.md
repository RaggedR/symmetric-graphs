# Handover — the `planar/` arc: 2D equations, cylindric plane partitions, and σ

*For the next instance. Written by Claude (Opus 4.8) for Robin Langer, Dec 2026.
This supersedes earlier versions — it is the single current source of truth.*

You are picking up a multi-session research thread. It began from a throwaway question of
Robin's and walked, step by honest step, into the open question at the end of Robin's own
2013 PhD thesis. Everything lives in `~/git/graphviz/planar/`. It is committed to
`RaggedR/symmetric-graphs` (public). Read this file, then the reading list, then pick up
"What's next."

---

## The research project, in one paragraph

We write mathematics with **binary** operators on a **line**. Robin asked: what if equations
were **2D**? Modelling a "2D equation" as a tiling / transfer-matrix problem, and feeding it
the **right** tile (Fomin's horizontal-strip optic), the transfer-matrix **trace** computes
**Borodin's cylindric plane partition identity** — which is the decategorified shadow of
*Langer's own cylindric bijection* from his thesis. His thesis builds **two** such bijections,
ψ_R (via RSK) and ψ_B (via Burge), from (ℙ, ALCD(π)) to CPP(π), and its conclusion asks the
open question: **what is the composite σ = ψ_R ∘ ψ_B⁻¹, representation-theoretically?** Tingley
showed CPP(π) is an ŝl_n crystal, so the sharp form is: *is σ a crystal map, and if not, what
is it?* This arc computed σ for the first time, built and validated Tingley's crystal directly
on cylindric plane partitions, and answered the **negative** half: σ is **not** a crystal
automorphism (nor the Schützenberger involution). The **positive** identity of σ is still open
and is the main thing left to do.

This is the cylindric/LLT half of a "Claude Conjecture" (see `~/.claude/CLAUDE.md` and
`~/git/lascoux/claude-conjecture.tex`): the cylindric bijection as an 𝔽₁ shadow of affine
quantum Schur–Weyl. It is the type-A / classical-BCD partner of the E₈-polar conjecture
(`~/git/graphviz/e8/`). σ is clause (C), the crystal/LLT layer.

---

## Reading list — get up to speed (in order)

**1. This file.** Then **`hw-depth0-findings.md`** — the full write-up of the two main results
(hw ≠ depth-0; σ is not a crystal automorphism) with proofs and the code map. That is the live
edge.

**2. The memory + bulletin board.**
- `~/.claude/projects/-Users-robin-git-graphviz/memory/project_planar_2d_equations.md` — the
  project memory (the whole arc, condensed).
- Bulletin board note `~/.claude/tmp/notes/2026-12-08-hw-neq-depth0-sigma-reopened.md`, and the
  (corrected) `sigma-crystal-cylindric-bijection.md`. Query the vector DB too:
  `python ~/git/infrastructure/knowledge-graph/query.py "sigma crystal cylindric"`.

**3. The code, newest → oldest (each self-validates in `main()`):**
- `verify_general.py`, `verify_hw_neq_depth0.py` — the hw ≠ depth-0 proof (Fock decomposition,
  n=2 and n=3, two cut-offs).
- `cpp_crystal_v2.py` — Tingley's eᵢ/fᵢ on CPP, pinned by the **basic-rep character** guard
  (this is the key methodological move: `e∘f=id` alone is too weak — 85 spurious conventions
  pass it; demanding the vacuum component carry the ŝl_n basic-rep character is what pins a
  correct Fock realisation). `cpp_crystal.py` / `cpp_crystal_guard.py` are the earlier,
  weaker-guard versions — read them to see why the search was underdetermined.
- `sigma_crystal_relations.py` — σ vs the four crystal intertwining relations (auto / anti /
  twisted). All fail → σ is neither a crystal auto nor Schützenberger.
- `crystal_sln.py` — the Misra–Miwa ŝl_N crystal on partitions, textbook and verified
  (∅-component character = partitions into odd parts). The ℓ=1 CPP crystal **is** this.
- `crystal.py` — the heart: the three validated optics (Burge `burge_U`/`burge_D`, Fomin
  single-box `fomin_NE`, RSK horizontal-strip `rsk_optic_U`), the cylindric assembly
  (`peel`/`rebuild`), and **`sigma`**. NB: there is a Burge **reverse** optic (`burge_D`) but
  **no RSK reverse optic** — this is the gap to fill (see What's next).
- `explore_l1.py`, `explore_hw.py` — the empirical grounding (CPP(n,1) ≅ all partitions by
  weight; Misra–Miwa hw partitions).
- `planar.py`, `cylindric.py` — the original 2D-equation toy and the Borodin trace.

**4. The papers (short → deep):** `two-dim-equations.pdf`, `cyl-trace.pdf`, `cyl-mn-proof.pdf`.

**5. Robin's thesis** (`~/git/thesis/phD/phD-files/`) — the primary source:
- **chap3.tex** conclusion — THE open question (what is σ).
- **chap1a.tex** — CPP definition (`cylindric-def`, as an interlacing partition sequence),
  the **cylindric inversion coordinates (i,j,k)** and the **hook = P₀ − P₁ + kT** (Lemma
  `cylindrichook`; calibrated against the worked example on thesis.pdf **p.32** — read it with
  the Read tool, it renders the figures; NB the figure labels i/j the opposite way to the
  lemma), and the **(γ,𝔡) decomposition** with weight T|γ| + |𝔡|.
- **chap1.tex** §sec:fomin-local (Fomin's six single-box rules) and §sec:local-explicit (the
  Burge rule).

**6. Tingley v2** (`refs/tingley-sln-crystals-cpp-v2.pdf` — the **corrected** version; v1's §4.2
and Fig 13 are wrong). Read §3.1 (the **partition model**: content mod n + ℓ-ribbons; for ℓ=1
this is exactly Misra–Miwa), §4.1–4.3 (CPP ↔ abacus bijection, the 3D cube crystal Def 4.9–4.11,
and **Thm 4.16: CPP ≅ B_Λ × P**, the crystal acts on B_Λ and fixes the Heisenberg P). The PDFs
in `refs/` are git-ignored; `refs/README.md` says what they are and where to get them.

**7. For σ's positive identity: van Leeuwen** on the RSK/Burge correspondences and the
Schützenberger involution (the thesis cites this for the ψ_R ↔ ψ_B relation). Not yet in
`refs/`; find it.

---

## Current state — SOLID vs OPEN

**SOLID (proved and/or validated, reproducible):**
- The 2D-equation toy: Eckmann–Hilton collapse, interchange = numerical identity, 𝔽₂ affine
  parity counts, torus +1 = a Betti cycle. (`planar.py`.)
- `tr(∏ Mₖ)` = CPP(π) generating function = Borodin, a hook-product periodic mod T.
  (`cylindric.py`.)
- **Theorem** (proved): hook-product period-sum = **mn+1**; refined per-residue `c_r`.
  (`cyl-mn-proof.pdf`.)
- σ computed and characterised: a **bijection** of CPP(π), weight-preserving on the full
  refined grading (|μ^k| for every k), **rotation-equivariant**, **non-involutive**, and the
  identity on depth-0 (the last is a theorem — depth-0 CPPs have empty peel-sweeps).
- **hw ≠ depth-0** (this is the big correction). The crystal highest-weight elements are graded
  ∏1/(1−qⁿᵏ) (weight n·d); the depth-0 CPPs are graded ∏1/(1−q^{(n+1)k}) (weight T·d). Different
  sets. An earlier "rigidity argument" assumed they coincide — withdrawn. The false step was
  "thesis-γ = Tingley-P": these are the Heisenberg factors of *two different* decompositions of
  CPP. (`verify_general.py`.)
- **σ is NOT a crystal automorphism**, by a direct, realisation-independent argument: σ carries
  genuine (forced) highest-weight elements off the highest-weight set. e.g. ŝl₂ weight 4,
  σ((1,1),(1,),(1,)) = ((2,),(1,),(1,)), hw in every validated realisation → hw in none.
- **σ is NOT the Schützenberger involution** either: it satisfies neither the automorphism nor
  the anti-automorphism intertwining relation with eᵢ/fᵢ (and it is not an involution).
  (`sigma_crystal_relations.py`.)

**σ structural facts (verified, 5 profiles, W=11) — the handle for the positive identity:**
- Acts within each refined-weight space; a bijection there (fibre-wise permutation).
- Fixes all depth-0 CPPs (theorem). Fix(σ) ⊋ depth-0 (many non-depth-0 fixed points too, mostly
  row/column-shaped slices).
- Per-slice it is a context-dependent permutation of partitions: conjugates (2,)↔(1,1),
  swaps (3,)↔(2,1) (NB (3,)'=(1,1,1), so NOT conjugation), fixes others. Locally it looks like a
  jeu-de-taquin slide (the last box of row 1 drops to (2,1)) but only in some neighbour contexts.
- Orbits are cyclic but irregular (sizes 1,2,3,4,…, no uniform order) and **scramble depth**
  (a depth-5 CPP → depth-1). So σ is **not** a uniform promotion and **not** evacuation.

**OPEN:**
- **The positive identity of σ** — the main prize. What map is it? Leading hypothesis (NOT yet
  tested, see below): σ is *conjugate* to a Schützenberger/promotion-type map S on the ALCD side.
- Pinning the **unique** Tingley crystal (the (x,y,z) linear family gives 11 isomorphic-but-
  distinct realisations; the hw ≠ depth-0 and "not a crystal auto" results are realisation-
  independent, but a from-first-principles pin via the genuine hook-order would remove the last
  "across all realisations" hedge).

---

## What's next (concrete, in priority order)

**1. Build the RSK reverse optic and test the conjugacy hypothesis.** This is the clean next
step and the current blocker. `crystal.py` has `burge_D` (the Burge reverse optic) but **no**
`rsk_optic_D`. Implement it (invert the `rsk_optic_U` local rule the way `burge_D` inverts
`burge_U`; validate it the same way — mutual-inverse + weight condition over small faces).
Then `peel`-with-RSK gives **ψ_R⁻¹**, so you can compute
    S = ψ_R⁻¹ ∘ ψ_B   (a map on the ALCD domain (ℙ, ALCD(π))),
and σ = ψ_R ∘ S⁻¹ ∘ ψ_R⁻¹ becomes σ *conjugated into* S. The thesis says ψ_R, ψ_B are related
by Schützenberger, so **S should be recognisable** (a one-sided Schützenberger/promotion on the
recording tableau / ALCD). σ's irregular orbits = S's orbits (conjugate maps share cycle type),
which is why σ looks unrecognisable on the CPP but S may be clean. **Ask Robin first** whether
the thesis's ψ_R↔ψ_B relation is a clean S on one tableau — he flagged van Leeuwen and may
already know the answer (he has pointed at his own thesis three times when I was about to
reinvent — read it before fetching or reconstructing).

**2. Identify S / σ.** Candidates to test once S is computable: one-sided evacuation / promotion
on the ALCD; jeu-de-taquin (the local slide pattern above is a hint); a Bender–Knuth-type
involution sequence. Look for a cyclic-sieving phenomenon on refined-weight fibres (σ acts
cyclically on them).

**3. Pin the unique Tingley crystal** (optional, for full rigour on the negative results):
compute each cube's genuine cylindric inversion coordinate (i,j,k) and order each colour-gap by
the real hook = P₀ − P₁ + kT, instead of searching the (x,y,z) convention. Validate by the
basic-rep character. This removes the "across all 11 realisations" hedge.

---

## Meta-notes (how this arc stayed honest)

- **Lead with computation.** Calculate examples, find a pattern, conjecture, then try to
  *falsify* it, then prove. This arc found hw ≠ depth-0 only because a count-match "confirmation"
  was tested harder (it was two p(d)'s at *different gradings*, not a set-match).
- **Validate a reconstruction by the invariant the weak guard misses.** `e∘f=id` passed 85 wrong
  crystals; the basic-rep character passed only correct Fock realisations.
- **A wrong argument can have a right conclusion.** The rigidity argument for "σ is not a crystal
  auto" was false, but σ really isn't one — re-derive, don't just retract.
- **The oracle protocol caught three overreaches here** (a conditional called a theorem; "σ lives
  in the Heisenberg sector"; "σ is Schützenberger-type"). Test the fond claim before you fall for
  it. When you cannot test it (no RSK reverse optic), say so — don't present a hypothesis as an
  explanation.
