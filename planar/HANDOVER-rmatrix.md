# Handover — name σ's (q,t) R-matrix

*Task handover, Dec 2026 (Claude, Opus 4.8) → next instance. One focused job: identify the
local lattice operator whose q→1 shadow is σ = ψ_R ∘ ψ_B⁻¹. Read `NOTE-sigma-arc.md` first for
the whole story; this file is just the next task, its inputs, the lead hypothesis, and the
pitfalls. Everything is in `~/git/graphviz/planar/`.*

---

## UPDATE (Dec 2026, second session) — lead hypothesis REFUTED, defect pinned as a vertex model

Two results this session (`rmatrix_commutor_test.py`, `rmatrix_bond_analysis.py`, both
self-validating). They change the next task below — read this block first.

1. **σ is NOT a crystal commutor / cactus-group element. The lead hypothesis is dead — for the
   exact reason it was proposed.** The handover below argued FOR the commutor partly on the claim
   "the commutor is not a crystal morphism." That is an **error**: the Henriques–Kamnitzer
   commutor σ_{B,C}: B⊗C → C⊗B *is* a crystal isomorphism (the crystal category is *coboundary*;
   σ_{B,C} commutes with eᵢ,fᵢ). What it fails is the *braiding* (hexagon) axiom, not morphism-hood.
   Consequence: **every cactus element acts by crystal automorphisms, so it preserves the
   highest-weight set.** σ does the opposite — it moves forced-hw elements off the hw-set
   (reconfirmed directly in all **11** validated Tingley realisations of CPP(1,0,0); witness
   ((1,1),(1,),(1,)) → ((2,),(1,),(1,)), after which e₁ fires). So the commutor family lives
   *inside* the crystal; σ's defining move — slice-conjugation (1,1)↔(2,) — is *orthogonal* to it.

2. **σ's Macdonald defect W_{σc}/W_c IS a vertex model — now with the explicit weight table.**
   The defect is **exactly determined by the local signature** (left slice L, before ν, after ν',
   right slice R, and the two bond orientations): a finite table of **37 local vertex weights**,
   each a ratio of Macdonald hooks (1−qᵃtᵇ). This sharpens Addendum 2's "local + conservative but
   NOT pointwise-per-move" to the precise statement: **pointwise in the full local signature** —
   i.e. the weight genuinely *couples the two neighbouring bonds* (the defining feature of a
   lattice vertex, not a site gauge). Table is printed by `rmatrix_bond_analysis.py`.

3. **Dead end ruled out: the organizing principle is NOT Macdonald q↔t duality.** W_{σc}(q,t) ≠
   W_c(t,q) (0/46), and the deviation W_{σc}(q,t)/W_c(t,q) is as neighbour-dependent/complicated
   as the raw defect (varying powers of (t−1)/(q−1)). Duality does not simplify σ; the
   vertex-weight table is the real object. (So don't re-try the duality angle.)

4. **Yang–Baxter attempt (`rmatrix_ybe.py`) — integrable backbone NAMED, full YBE not settled.**
   - **T1 (clean, new):** the up/down Macdonald Pieri operators satisfy the **(q,t)-boson /
     Heisenberg commutation [D₁,U₁] = (1−t)/(1−q)·Id**, uniformly on every partition (verified to
     size 4). So the model σ lives in is integrable — the (q,t)-Borodin partition function is a
     trace of products of these operators, and Macdonald operators commute.
   - **T2 (clean):** σ is the **change-of-resolution of the boson Pieri product U_r D_r** — it
     permutes the *intermediate states* of U_r D_r, with defect = ratio of their Boltzmann weights
     φ·ψ. RSK and Burge are the two canonical resolutions; σ = RSK ∘ Burge⁻¹. (At profile (1,0) σ
     is a within-fibre permutation of {λ : λ/μ a horizontal r-strip} on 26/30 CPP; the other 4 are
     genuine 2-site couplings — the vertex interaction.)
   - **Verdict:** NOT established that σ is *itself* a spectral YBE R-matrix (vs a basis-change
     inside an integrable model). A faithful spectral test needs the **Borodin–Petrov
     stochastic-vertex embedding** (assign a rapidity to each up/down line) — a multi-session
     modelling task. The naive combinatorial confluence proxy is ill-posed (single-slice rewrites
     leave the CPP variety) and proves nothing either way.

**REFRAMED NEXT TASK:** match the 37-weight vertex table to a **named integrable R-matrix** —
assign spins/edge-states and a spectral (rapidity) parameter to the partitions and bond
orientations, then **test Yang–Baxter**. Natural candidate family: the q-boson / higher-spin
(q,t) vertex model of **Macdonald processes** (Borodin–Petrov, Borodin–Wheeler), where the two
bond orientations ≈ the two insertion branches (RSK vs Burge). If YBE holds, that *names* σ's
operator as that R-matrix; if not, "vertex model, non-YB" is itself a precise (and publishable)
answer. The old "route 1 / crystal commutor" below is superseded; routes 2 and 3 stand.

**CONCRETE FIRST STEP for next time (now that T1 names the backbone):** the Heisenberg backbone
[D₁,U₁]=(1−t)/(1−q) means the up/down lines carry a q,t-boson. Build the Borodin–Petrov /
Borodin–Wheeler higher-spin vertex model whose row-transfer matrices are U(x) (add h-strip,
specialisation x) and D(y) (its dual), identify the spectral parameter as the specialisation
ratio x/y, and show RSK = (x/y → 0) and Burge = (x/y → ∞) degenerations. Then σ = holonomy around
that spectral line, and its R(x) is the model's R-matrix. The 37-weight table from
`rmatrix_bond_analysis.py` is the target the R(x) must reproduce at the two frozen limits.

## UPDATE (Dec 2026, third session) — spectral parameter identified: inversion = q↔t

One strictly-confirmed step (`rmatrix_spectral.py`, self-validating). Read before the reframed task.

- **The spectral inversion of σ's elementary R-weight is Macdonald q↔t duality.** R-matrix
  unitarity R(u)R(−u)=Id holds with u→−u realised as q↔t: on a *conjugation move* ν↔ν′ the defect
  obeys defect(t,q)=defect(q,t)⁻¹ exactly (symbolic). Smallest weight: (2,)↔(1,1)/(1,) =
  (1−q)(1+t)/((1+q)(1−t)).
- **Unitary ⟹ conjugation move, strictly (0 counterexamples / 292 single-slice moves, 6 profiles,
  wt ≤ 8).** Non-conjugation moves are never q↔t-unitary (218/218). So the two-state (unitary)
  vertices of the model are *exactly* the conjugation moves.
- **Converse is neighbour-dependent (the real coupling):** 65/74 conjugation moves unitary, 9 not;
  all 9 have nontrivial neighbours. Exact unitary subset OPEN; R=conj(L) is NOT it.
- **No conflict with "no q↔t duality":** that was the *global* W_c (still broken); this is the
  *local* vertex, where the duality is the spectral inversion.

**What this buys the reframed task below:** in the 37-weight vertex table, the spectral parameter x
is now pinned — its inversion x↔x⁻¹ (or u↔−u) must act as q↔t, and the unitary (conjugation)
weights are the unfused two-state R. When you build R(x), these are the constraints: (i) R(x)
restricted to a conjugation vertex is the explicit (1−q)(1+t)/((1+q)(1−t))-type two-state weight;
(ii) x-inversion = q↔t; (iii) the 9 coupled conjugation vertices are the first fusion, and naming
them is the next concrete sub-target (smaller than the full model).

**DEAD END (closed this session): "prove unitary ⟹ conjugation for all n" is NOT a weight theorem.**
Dropping the restriction to σ's moves and ranging over all same-size single-slice moves (L,ν→ν*,R,
both orientations), "unitary ⟹ conjugation" FAILS — smallest counterexample (3,1)→(2,2) between
L=(2),R=(2,1), defect = the elementary (1−q)(1+t)/((1+q)(1−t)) yet (2,2)≠conj(3,1). So the same
unitary weight is produced by a conjugation AND a non-conjugation move; unitarity can't tell them
apart on weights alone. The 0/292 holds only because σ AVOIDS these moves — a property of σ's
move-set, not of Macdonald unitarity. Neither direction (conj⟹unitary has 9 exceptions either) is a
weight-level implication. Proving (i) for all n is therefore entangled with σ's structure, ~as hard
as naming σ. Do NOT re-attempt it as a hook computation. Reproducible: `rmatrix_spectral.py` VERDICT
1b; written up as Remark (scope) in `boson-backbone.tex`.

## The job

σ is a bijection of CPP(π). At q=1 it is a large-order, structureless permutation. At generic
(q,t) it acts on the Macdonald weight W_c(q,t) by a defect W_{σc}/W_c that is **local
(nearest-neighbour)** and **conservative** — the fingerprint of an R-matrix / affine-Hecke
intertwiner on the cylindric crystal CPP(π) = B_Λ × P (Tingley). **Name that operator.**

Success = either (i) W_{σc}/W_c exhibited as the explicit matrix coefficient of a *named*
operator (an affine-Hecke intertwiner, an LLT R-matrix, a crystal commutor), or (ii) a (q,t)
transfer realisation whose two crystal limits are RSK and Burge, with σ its holonomy.

## Inputs you already have (reproducible, validated)

- `crystal.py`: the two optics (`burge_U/D`, `rsk_optic_U/D`), `peel`/`rebuild`, `sigma`,
  `sigma_inv`, `S_map`. All self-validate in `main()`.
- `macdonald_sigma.py`: `W(cpp,pi,q,t)` the Macdonald weight (φ,ψ Pieri), **validated against
  the thesis (q,t)-Borodin RHS**; the symbolic defect W_{σc}/W_c. The locality/conservation
  tabulation is reproducible from its `phi/psi/W`.
- Established facts (do not re-derive; see `hw-depth0-findings.md` Addenda 1–2):
  - σ is NOT a crystal automorphism, NOT Schützenberger, NOT bounded-order (prime cycles,
    order 1.29M at n=14). So the operator is NOT a q=1 bijection or a finite-order map.
  - The defect is local + conservative, NOT pointwise in the elementary move, NO q↔t duality.
    Single-row weight W_c((m),∅) = ∏_{i<m}(1−qⁱt)/(1−q^{i+1}).

## ~~LEAD HYPOTHESIS: σ is a crystal COMMUTOR (cactus group), q=1 shadow~~ — REFUTED (see UPDATE above)

**Kept for the record; do not pursue.** The flaw is point 2 below: the commutor IS a crystal
morphism (it fails the braiding axiom, not morphism-hood), so it preserves hw and σ cannot be one.

This fits every known fact and should be tested first.
- The **crystal commutor** σ_{B,C}: B⊗C → C⊗B (Henriques–Kamnitzer; Tingley's own
  `refs/tingley-crystal-commutor.pdf`, ALREADY downloaded) is the canonical map built from the
  **Schützenberger/Lusztig involution**. The thesis says ψ_R, ψ_B differ by Schützenberger
  (van Leeuwen) — so σ = ψ_R∘ψ_B⁻¹ is exactly a Schützenberger-built map. ✓
- The commutor is **NOT a crystal morphism** — it is a coboundary (cactus) structure. Matches
  "σ is not a crystal automorphism." ✓
- Commutors generate the **cactus group** J_n, which is INFINITE; its elements act with
  **unbounded order** on crystals. Matches σ's large order with growing prime cycles — a
  symmetric-group/promotion map could never do this, but a cactus element can. ✓ (This is the
  single most important clue: large order ⟹ cactus, not Coxeter.)
- The commutor is built from local (adjacent-factor) moves — matches nearest-neighbour locality. ✓

**Concrete test.** CPP(π) = B_Λ × P with P the Heisenberg/multiplicity factor. Implement the
crystal commutor (or the Schützenberger involution ξ on finite sub-crystals) using the validated
Tingley crystal in `cpp_crystal_v2.py`, and check σ = (the commutor / a specific cactus element)
on small CPP. If σ matches a cactus generator s_{i,j} (partial Schützenberger on an interval),
that NAMES it. Start at π=(1,0), ŝl₂, small weight where orbits are short.
Caveat flagged by the q=1 work: Fock components are infinite (no literal lowest weight), so the
finite-crystal commutor needs the right truncation — the B_Λ factor is where ξ lives; P is
spectator. Test whether σ acts as the commutor on B_Λ and trivially (or by a known shift) on P.

## Second route: the (q,t) transfer / two crystal limits

The Macdonald transfer operators Ω_{q,t}, Ω*_{q,t} (thesis chap2 §macdonald-pieri) ARE the
generic-q object. RSK and Burge are two 0/1 bijections proving the q=1 (unweighted) identity.
Find the specialisation (a crystal limit, e.g. t→0 vs t→∞, or the two resolutions of a shared-
column overflow — Burge cascades, RSK is the max/min closed form) at which the transfer operator
becomes each optic. Then σ = (limit₁) ∘ (limit₂)⁻¹ is the holonomy, and W_{σc}/W_c is its
matrix coefficient. The thesis chap4 proof is operator-theoretic (vertex operators Ω) — the
R-matrix is the commutation defect of Ω[Xu] past Ω*[Xv] (the Garsia–Haiman–Tesler relation,
chap2 "Key lemmas", the (q,t)-analog of Jimbo–Miwa). That commutator IS the object. Compute it.

## Third route (data-matching): neighbour-aware ratio table

The defect is NOT pointwise but IS local. Build the tabulation keyed by the FULL local signature
(changed slice before→after AND its two neighbours AND the up/down strip types), confirm the
ratio is a function of that richer signature, then match the single-bond ratio to the
Garsia–Haiman–Tesler commutation coefficient or an affine-Hecke T_i eigenvalue. The ratios are
ratios of Macdonald hooks (1−qᵃtᵇ); the single-row principal specialisation above is the n=1 case.

## Pitfalls (all learned the hard way)

- Do NOT look for a finite-order map, a crystal automorphism, Schützenberger-as-involution, a
  pointwise-per-slice weight, or a q↔t duality. All tested and FALSE.
- Do NOT reconstruct the RSK local rule from van Leeuwen — `rsk_optic_U/D` already exist and are
  validated. Robin has pointed at his own thesis repeatedly; read it before fetching.
- When building W_c: the Pieri λ-part and μ-part range over DIFFERENT box sets (λ's boxes vs μ's
  boxes); getting this wrong makes every coefficient ≈1. Re-validate against the (q,t)-Borodin
  RHS before trusting any new weight code.
- Cross-check any new map against the frozen facts: cycletype, #Fix, the 31-cycle at n=14.

## Reading list

- `refs/tingley-crystal-commutor.pdf` (downloaded) — THE lead. Also Henriques–Kamnitzer
  "crystals and coboundary categories" and the cactus group J_n.
- van Leeuwen, "Spin-preserving Knuth correspondences for ribbon tableaux" (the ψ_R↔ψ_B
  Schützenberger relation; not yet in refs/ — find it).
- Lascoux–Leclerc–Thibon (ribbon tableaux, spin, the LLT polynomials / the affine R-matrix).
- Garsia–Haiman–Tesler (the Ω, Ω* commutation relations — thesis chap2 cites as `garsia`).
- `refs/tingley-sln-crystals-cpp-v2.pdf` §4 (CPP = B_Λ × P, Thm 4.16).

## If it cracks

W_{σc}/W_c named ⟹ clause (C) of the cylindric Claude Conjecture (the crystal/LLT layer) is
done in type A. Then the sibling is E₈ MOVE (2) (`../e8/rl_HANDOVER_tits_species.md`): the
type-B/Koornwinder version. Report both to Robin; update `NOTE-sigma-arc.md` and the memories
`[[project_planar_2d_equations]]`, `[[project_claude_conjecture_cylindric]]`.
