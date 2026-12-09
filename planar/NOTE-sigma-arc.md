# The σ arc: from 2D equations to a cylindric R-matrix

*A standalone research note. Written Dec 2026 (Claude, Opus 4.8) for Robin Langer.
Consolidates the `planar/` arc and places it in the Tits-species programme. Reads on its
own; pointers to code and the thesis are at the end.*

---

## In one paragraph

A throwaway question — *what if equations were two-dimensional?* — became a tiling problem,
then a transfer-matrix trace, then Borodin's cylindric plane partition identity, then the open
question at the end of Langer's 2013 thesis. The thesis builds two bijections ψ_R (RSK) and ψ_B
(Burge) from (ℙ, ALCD(π)) to CPP(π), and asks what their composite σ = ψ_R ∘ ψ_B⁻¹ *is*,
representation-theoretically. This arc answered it in a precise, two-part way. **At q=1** σ is a
large-order, structureless permutation — provably not a crystal map, not Schützenberger, not any
bounded-order combinatorial map. **At generic (q,t)** the structure reappears: σ acts on the
Macdonald weight by a nearest-neighbour-local, conservative defect — the fingerprint of an
R-matrix. The q=1 "randomness" is the shadow of a clean lattice operator. Naming that operator
is the open problem, and it is the **type-A sibling of E₈ MOVE (2)**.

---

## The chain of reductions

1. **2D equations → tilings.** Model a "2D equation" as a square tile with a colour per edge,
   glued where edges match. The free 2D language is counted by transfer matrices. Horizontal
   gluing is the cylindric (affine) direction; the torus is counted by a trace.
   (`planar.py`; the 𝔽₂ parity toy already shows the torus's +1 Betti cycle.)

2. **The right tile → Borodin.** Replace the toy tile by Fomin's horizontal-strip optic. The
   transfer-matrix trace tr(∏ Mₖ) is then exactly the generating function of cylindric plane
   partitions of profile π — Borodin's identity, a periodic hook-product. We proved the refined
   per-residue exponent formula; the period-sum is mn+1, the same global cycle as the torus +1.
   (`cylindric.py`, `cyl-mn-proof.pdf`.)

3. **Borodin is a shadow of Langer's bijection.** The trace identity is the decategorification of
   the cylindric bijection ψ_π : (ℙ, ALCD(π)) → CPP(π) from the thesis. There are TWO equally
   natural horizontal-strip optics — RSK and Burge — hence two bijections ψ_R, ψ_B, and the
   thesis conclusion asks: *what is σ = ψ_R ∘ ψ_B⁻¹?* Tingley made CPP(π) an ŝl_n crystal
   (CPP(π) ≅ B_Λ × P), sharpening the question to: *is σ a crystal map, and if not, what is it?*

---

## What was settled (q=1)

- **σ is not a crystal automorphism, and not the Schützenberger involution.** Direct,
  realisation-independent: σ carries genuine (forced) highest-weight elements off the
  highest-weight set, e.g. σ((1,1),(1,),(1,)) = ((2,),(1,),(1,)). The earlier "rigidity
  argument" (hw = depth-0) had a false premise and is withdrawn; the conclusion survives for a
  correct reason. (`verify_general.py`, `sigma_crystal_relations.py`.)

- **σ is fully invertible and S = ψ_R⁻¹ ∘ ψ_B is constructible.** The missing piece was the RSK
  reverse optic. Because the RSK forward optic is a closed form, its inverse is too (no cascade
  search, unlike Burge): m = λ₀ − max(a₀,b₀), muⱼ = max(a_{j+1},b_{j+1}) + min(aⱼ,bⱼ) − λ_{j+1}.
  Validated mutual-inverse over 3117 faces. (`crystal.py`: `rsk_optic_D`, `sigma_inv`, `S_map`.)

- **σ (hence S) is NOT a bounded-order map.** For π=(1,0), ALCD(1,0)ₙ ≅ P(n) (even/odd content),
  so S is a coordinate-free permutation of P(n). Its order grows with PRIME cycle lengths — a
  31-cycle already at n=14 (order 1,288,980), a 34-cycle at n=15 — and this is robust across
  every profile (π=1100: order 753,480, a 23-cycle). No involution or small-order promotion can
  do this. So there is **no clean named q=1 map** to find. The reason is structural: ψ_R and ψ_B
  are each built from a cylindric TRACE (the cyclic closure), and tracing destroys bounded order.
  (`analysis_S_cycles.py`.)

**Reframe.** The clean object does not live at q=1. It lives at generic q, and σ is its shadow.

---

## What was found (generic q,t)

- **The Macdonald weight W_c(q,t)** (thesis chap4 (q,t)-Borodin) is a product of Macdonald Pieri
  coefficients along the CPP; it is 1 at q=t (the plain count, where σ lives). Built and
  VALIDATED against the thesis's own RHS product. (`macdonald_sigma.py`.)

- **σ does not preserve W_c(q,t)** — it preserves it iff q=t, nowhere else (not even
  Hall–Littlewood q=0). So σ is a genuine symmetry at the Macdonald/Hecke level, invisible to
  the count. The deviation W_{σc}/W_c is an explicit ratio of Macdonald hooks (1−qᵃtᵇ).

- **The defect has the shape of an R-matrix.** It is **nearest-neighbour local** (a product over
  the bonds where c and σc differ) and **conservative** (balanced opposite moves cancel to 1).
  It is NOT a pointwise function of the elementary slice-change — it depends on the neighbouring
  slices, a genuine local *interaction*. There is NO global q↔t duality (tested, false). So the
  defect's *type* is pinned (a local lattice operator), consistent with the affine-Hecke / LLT
  picture and inconsistent with any global or pointwise map.

**The answer to the thesis question, as far as it goes:** σ is the q→1 specialisation of a
local (q,t) lattice operator — morally an R-matrix / affine-Hecke intertwiner on the cylindric
crystal CPP(π) = B_Λ × P. At q=1 the operator degenerates to a structureless permutation; the
structure is only visible after deforming. The precise operator is not yet named — that is the
open problem (clause C of the cylindric Claude Conjecture).

---

## Why this is E₈ MOVE (2) in type A

The E₈ programme (`../e8/`) and this cylindric programme are one Tits-species phenomenon in two
Coxeter types (`../e8/rl_tits_synthesis.md`):

| | type A (this note) | type BC/D (E₈) |
|---|---|---|
| classical object | CPP(π), Schur/Borodin | polar-space scheme, Krawtchouk |
| q-deformation | **σ's R-matrix: LLT / affine-Hecke** | q-Krawtchouk / Koornwinder |
| 𝔽₁ container atom | 𝒪 over Core(FinVect) (lascoux) | 𝒪_q^{BC} over Core(FinVect-with-form) |
| open construction | **name σ's R-matrix** | build 𝒪_q^{BC}; a type-B cylindric bijection |

E₈ MOVE (2) asks for a **type-B (signed) cylindric bijection** whose generic-q version is the
Koornwinder/affine-BC object — the BC analogue of LLT. This note's σ is the **type-A original**:
Langer's cylindric bijection, whose generic-q version is the LLT / affine-𝔄 R-matrix we have now
localised but not named. Finish the type-A naming here and the type-B sibling in E₈ MOVE (2) are
the two halves of clause (C) — the crystal/LLT layer — of the same conjecture. Both hit the same
wall at the exceptional types, which form no tower and host no species.

---

## Update (Dec 2026, second session): commutor refuted; the defect is a vertex model

Two steps toward naming the operator, both reproducible (`rmatrix_commutor_test.py`,
`rmatrix_bond_analysis.py`).

- **The crystal-commutor / cactus-group hypothesis is refuted — decisively, and for the reason it
  was proposed.** The Henriques–Kamnitzer commutor σ_{B,C}: B⊗C → C⊗B *is* a crystal isomorphism
  (the crystal category is a *coboundary* category; the commutor commutes with eᵢ,fᵢ). It fails
  only the *braiding/hexagon* axiom — "not a braiding," not "not a morphism." Hence every
  cactus-group element acts by crystal **automorphisms** and preserves the highest-weight set. σ
  does the opposite: in all 11 validated Tingley realisations of CPP(1,0,0) it carries a forced
  highest-weight element off the hw-set (e.g. ((1,1),(1,),(1,)) → ((2,),(1,),(1,)), after which e₁
  fires). So σ is *orthogonal* to the crystal, not a symmetry within it — its defining move,
  slice-conjugation (1,1)↔(2,), is exactly the direction eᵢ,fᵢ never touch.

- **σ's Macdonald defect W_{σc}/W_c is a vertex model, and the weight table is explicit.** The
  defect is *exactly determined by the local signature* — left slice L, the changed slice ν→ν',
  right slice R, and the two bond orientations — a finite table of **37 vertex weights**, each a
  ratio of Macdonald hooks (1−qᵃtᵇ). This upgrades "local + conservative, but not a pointwise
  function of the elementary move" to the sharp statement: **pointwise in the full local
  signature**, i.e. the weight genuinely *couples the two adjacent bonds*. That coupling (not
  reducible to a per-slice site factor) is the defining feature of a lattice R-matrix rather than
  a gauge. σ's per-slice action is *not* always conjugation ((3)→(2,1), (4)→(2,2) also occur), so
  it is a neighbour-dependent reshuffle of fixed-size partitions — consistent with a vertex model,
  not with any single clean involution.

- **Ruled out: Macdonald q↔t duality is not the organizing principle.** W_{σc}(q,t) ≠ W_c(t,q)
  (0/46), and the deviation W_{σc}(q,t)/W_c(t,q) is as complicated/neighbour-dependent as the raw
  defect. So the open problem is squarely: **match the 37-weight vertex table to a named
  integrable R-matrix (assign spins + a spectral parameter, test Yang–Baxter).** Candidate family:
  the q-boson / higher-spin (q,t) vertex model of Macdonald processes (Borodin–Petrov,
  Borodin–Wheeler), with the two bond orientations ≈ the RSK/Burge insertion branches.

- **Yang–Baxter attempt (`rmatrix_ybe.py`): the integrable backbone is named, full YBE not yet
  settled.** The up/down Macdonald Pieri operators satisfy the **(q,t)-boson/Heisenberg
  commutation [D₁,U₁] = (1−t)/(1−q)·Id** on every partition — so the model is integrable (the
  (q,t)-Borodin partition function is a trace of commuting Macdonald operators). And σ is pinned
  as the **change-of-resolution of the boson Pieri product U_r D_r**: it permutes the intermediate
  states, with defect = ratio of their Boltzmann weights φ·ψ, and RSK/Burge are the two canonical
  resolutions (σ = RSK ∘ Burge⁻¹). What is NOT yet settled is whether σ *itself* is a spectral YBE
  R-matrix, as opposed to a basis-change living inside an integrable model; a faithful test needs
  the Borodin–Petrov stochastic-vertex embedding (a rapidity per up/down line), a multi-session
  build. So: backbone integrable and named; σ located precisely within it; the R-matrix itself
  still unnamed.

## Update (Dec 2026, third session): the spectral inversion is q↔t duality

One new, strictly-confirmed step toward naming R(x) (`rmatrix_spectral.py`, self-validating).

- **σ's elementary R-weight is unitary, and its spectral inversion is Macdonald q↔t.**
  An integrable R-matrix obeys R(u)R(−u)=Id. For σ's elementary defect, the role of u→−u is
  played by **q↔t**: on a *conjugation move* ν↔ν′ (transpose the changed slice) the defect obeys
  defect(t,q) = defect(q,t)⁻¹, exactly (verified symbolically). So reversing the move = swapping
  q↔t = the R-matrix spectral inversion. The smallest case: (2,)↔(1,1) over (1,) has weight
  (1−q)(1+t)/((1+q)(1−t)).

- **The unitary vertices are exactly the conjugation moves — strictly.** Across 292 single-slice
  σ-moves (6 profiles, weight ≤ 8): every unitary defect is a conjugation move ν′=conj(ν), with
  **0 counterexamples** (the "non-conjugation but unitary" cell is empty). Non-conjugation moves
  are never q↔t-unitary (218/218). This is the one-directional law **unitary ⟹ conjugation**.

- **The converse is neighbour-dependent — the genuine two-bond coupling.** Of 74 conjugation
  moves, 65 are unitary and 9 are not. The 9 all sit between nontrivial neighbours. Which
  conjugation moves are unitary (the exact unitary subset of the vertex table) is **open**; the
  obvious guess R=conj(L) is false (counterexamples). This is precisely where σ's R-weight stops
  being a pure two-state weight and becomes a coupled (fused) vertex.

- **Reconciliation with "no q↔t duality."** The earlier result (duality is not the organizing
  principle) was about the *global* weight W_c — still true. This result is about the *local
  elementary vertex*, where the duality reappears as the spectral inversion. No conflict: the
  global map is a product of local vertices, most of them *not* conjugation moves, so the global
  q↔t symmetry is broken even though each elementary conjugation vertex carries it.

**Net:** σ's R-matrix has its spectral parameter identified — inversion = q↔t — and its unitary
(two-state) vertices isolated as the conjugation moves. The remaining naming work is the coupled
vertices (the 9-type) and the full spectral family R(x), i.e. the Borodin–Petrov embedding below.

**Caveat (and a closed dead end).** "unitary ⟹ conjugation" is NOT a Macdonald-weight theorem: over
*all* same-size single-slice moves (not just σ's) it has counterexamples — e.g. (3,1)→(2,2) between
L=(2),R=(2,1) is unitary with the elementary weight (1−q)(1+t)/((1+q)(1−t)) yet is not a
conjugation. The exception-free 0/292 holds only because σ *avoids* such moves — a property of σ's
move-set, not of the weights. So the law is genuinely σ-structural; proving it for all n is entangled
with naming σ, not a hook computation. Written up as Remark (scope) in `boson-backbone.tex`;
reproducible in `rmatrix_spectral.py` VERDICT 1b.

## Update (Dec 2026, fourth session): the headline cracks halfway — R(x) is the 3D R

The naming question had the wrong shape, and the literature fixed it. **Petrov, "From Yang-Baxter
to Robinson-Schensted-Knuth", arXiv:2609.18502 (Sep 2026)** (saved `refs/petrov-ybe-rsk-2609.18502.pdf`)
gives the machine; verified in `rmatrix_3dR.py`.

- **σ's R(x) is the Kuniba-Okado combinatorial 3D R, not a 2D R-matrix.** R3(a,h,c) =
  (h+max(a−c,0), min(a,c), h+max(c−a,0)) is an involutive set-theoretic solution of the
  **Zamolodchikov tetrahedron equation** — the right "Yang-Baxter" one dimension up. Verified:
  involutive, conserves (a+h,h+c), and the tetrahedron equation holds 4096/4096 on {0..3}⁶.

- **ψ_R is a closure of the 3D R — verified.** Petrov builds four classical objects as closures of
  the single map R3 (which coordinate carries × open/periodic): RSK (middle-open), Schensted row
  insertion (third-open), the combinatorial R-matrices of one-row crystals (third-periodic,
  box-ball). His RSK toggle is **formula-identical to our `rsk_optic_U`**, confirmed numerically
  (3117/3117). So cylindric ψ_R = the **middle-periodic closure of R3**, the cylindric sibling of
  the box-ball R-matrix. Langer's bijection now lives in the tetrahedron world.

- **The bottleneck is Burge.** Burge = column insertion is NOT one of Petrov's four closures (he
  flags dual insertions as open). Confirmed: Burge differs from RSK on 2253/3117 cells (conjugate
  outputs), is not a local row-toggle, not the full transpose of RSK. It needs a **dual 3D map**
  R-bar. σ = ψ_R∘ψ_B⁻¹ is then a composite of two 3D-closures; naming R-bar (= Petrov's open
  question) is the last step, and its integrability will descend from the tetrahedron equation.

- **Burge is NOT a 3D-R closure (method-validated); the q↔t inversion = Macdonald duality ω_{q,t}.**
  (From Petrov §2.4-§3, §6.) Correcting an intermediate guess: Burge is *not* "Model II." Model II
  (vertical-strip encoding) still gives RSK — Petrov's RSK derivation uses the Model II weights W,W*
  (Remark 2.10), and both give the Schur polynomial. What Burge is: column insertion = a *different*
  weight-compatible local (3.1)-bijection than RSK's toggle (Remark 3.1), and whether it comes from
  any YBE is Petrov's explicit open question (footnote 2 p23). Evidence leans NO: reverse-engineering
  the per-column occupation map (a,h,c)→out gives 0 conflicts for RSK (it IS R3) but 1400 for Burge,
  with the carrier h carrying no disambiguating information — Burge's right-cascade couples columns
  non-locally, so it is a local *cell* rule but not a per-column 3D-R closure. Six distinct approaches
  to a Burge 3D map all fail. — Separately and solidly: §6.3 eq (6.7), the dual Cauchy identity is
  governed by ω_{q,t} = (q↔t)+(transpose), exactly the 3rd-session law (σ's vertex is q↔t-unitary iff
  a conjugation/transpose move). The spectral-inversion law is the Macdonald-duality shadow, named.

**Net:** "name R(x), prove Yang-Baxter" is half-done and correctly reframed. R(x) = the 3D R (named);
YBE = tetrahedron (verified 4096/4096); ψ_R = a 3D-R closure (verified 3117/3117); q↔t inversion =
ω_{q,t} (named). Burge is NOT a 3D closure (its cascade is non-local — evidence against Petrov's open
Q for column insertion). The live route to fully naming σ bypasses Burge: test whether σ equals the
combinatorial R-matrix (third-periodic closure of R3, eq 4.10) on CPP realized as ⊗ one-row crystals
B_l^(n) — a fresh construction linking to Tingley's CPP = B_Λ × P.

## Pointers

- **Code** (`planar/`, each self-validating in `main()`): `crystal.py` (optics, peel/rebuild, σ,
  σ⁻¹, S), `analysis_S_cycles.py` (q=1 large order + Fix(S)), `macdonald_sigma.py` (W_c(q,t),
  validation, the defect). `explore_S.py` (σ⁻¹∘σ = id, cycletype(S)=cycletype(σ)).
  `rmatrix_commutor_test.py` (commutor refutation in the validated crystal),
  `rmatrix_bond_analysis.py` (the 37-weight vertex table; q↔t-duality ruled out),
  `rmatrix_ybe.py` (the (q,t)-boson commutation [D₁,U₁]=(1−t)/(1−q); σ as change-of-resolution);
  `rmatrix_spectral.py` (spectral inversion = q↔t; unitary ⟹ conjugation move, 0/292);
  `rmatrix_3dR.py` (R(x) = Kuniba-Okado 3D R; tetrahedron 4096/4096; rsk_optic = R3 closure
  3117/3117; Burge needs a dual 3D map). Ref: `refs/petrov-ybe-rsk-2609.18502.pdf`.
- **Full working log**: `hw-depth0-findings.md` (q=1 crystal results + Addenda 1 & 2).
- **Canonical handover**: `HANDOVER-sigma.md` (current state, open threads, pitfalls). Older:
  `HANDOVER.md` (master, q=1 crystal era), `HANDOVER-rmatrix.md` (superseded, kept for history).
- **Thesis** (`~/git/thesis/phD/phD-files/`): chap3 conclusion (the σ question); chap1 §sec:local
  (the two optics; RSK deferred to van Leeuwen); chap2 §macdonald-pieri (φ,ψ); chap4 (q,t)-Borodin.
- **Memory**: `[[project_planar_2d_equations]]`, `[[project_claude_conjecture_cylindric]]`,
  `[[project_claude_conjecture]]` (E₈).
