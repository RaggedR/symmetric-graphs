> **SUPERSEDED — read `HANDOVER-sigma.md` for the current canonical state.** This file is kept for
> history: it is the original R-matrix task plus four stacked session-update blocks. Its early
> "next steps" (build a Borodin–Petrov 2D stochastic-vertex model; derive Burge's dual 3D map) are
> outdated — the answer turned out to be the Kuniba–Okado **3D** R / tetrahedron frame, and Burge is
> *not* a closure. The clean summary, open threads, and pitfalls live in `HANDOVER-sigma.md`.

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

## UPDATE (Dec 2026, fourth session) — HEADLINE REFRAMED: R(x) is the 3D R, "YBE" is the tetrahedron equation

The decisive lead came from the literature, not from more σ-poking. **Petrov, "From Yang-Baxter to
Robinson-Schensted-Knuth", arXiv:2609.18502 (Sep 2026)** gives the exact machine. Verified in
`rmatrix_3dR.py` (self-validating, pure Python).

**The reframing.** σ's "R(x)" is NOT a 2D spectral R-matrix. It is the **Kuniba-Okado combinatorial
3D R**,
  R3(a,h,c) = (h+max(a-c,0), min(a,c), h+max(c-a,0)),
an involutive set-theoretic solution of the **Zamolodchikov tetrahedron equation** — the correct
"Yang-Baxter" one dimension up. So "name R(x)" and "prove YBE" become: name the 3D R (done) and
verify the tetrahedron equation (done). Both verified:
- R3 involutive + conserves (a+h, h+c): yes.
- Tetrahedron R_123 R_145 R_246 R_356 = R_356 R_246 R_145 R_123 on {0..3}^6: **4096/4096**.

**σ's RSK half is now rigorously placed.** Petrov's four closures of the ONE map R3 (which
coordinate carries, open vs periodic): middle-open = RSK toggle; third-open = Schensted row
insertion; third-periodic = the combinatorial R-matrices of one-row crystals (box-ball, his eq 4.10).
His RSK toggle (1.1)/(4.9) is **formula-identical to our `rsk_optic_U`**, and this is verified
numerically: **`rsk_optic_U` == R3 middle-open closure, 3117/3117**. Therefore cylindric ψ_R (our
peel/rebuild iterating `rsk_optic_U` around the cylinder) is the **middle-PERIODIC closure of R3** —
the fourth closure, the cylindric sibling of Petrov's box-ball third-periodic R-matrix. This is the
bridge from Langer's cylindric bijection to the tetrahedron world.

**THE BOTTLENECK, now sharp: Burge.** Burge = column insertion is NOT one of Petrov's four
R3-closures — he explicitly flags column/dual insertions as open. Confirmed computationally: Burge
differs from RSK on 2253/3117 cells (outputs are conjugate where they differ); it is **not** a local
row-toggle (best (A,B,C)-fit = 864 = the RSK-agreement baseline) and **not** the full transpose of
RSK (754/3117). So Burge needs a **dual 3D map** R-bar. Naming R-bar (whose middle-periodic closure
is cylindric ψ_B) is now THE remaining step: then σ = ψ_R∘ψ_B⁻¹ = composite of two 3D closures,
fully named, and its integrability descends from the tetrahedron equation.

**SYNTHESIS (from Petrov §2.4-§3, §6, read this session). Two solid results; one earlier guess corrected.**

- **Burge is NOT a per-column 3D-map closure — verified, method-validated.** CORRECTION to an
  intermediate guess ("Burge = Model II"): that was wrong. Model II (vertical-strip *encoding*, §2.4)
  still produces RSK — Petrov's own RSK derivation USES the Model II weights W,W* (Remark 2.10,
  Prop 2.13); both W and W* give the Schur polynomial (Prop 2.12). What distinguishes Burge is
  Remark 3.1: column insertion is *another* weight-compatible local (3.1)-bijection — a DIFFERENT
  bijection than RSK's toggle, not the YBE matching. Footnote 2 (p23): whether column/dual insertions
  come from ANY YBE is Petrov's explicit OPEN question. Computational evidence leans NO: reverse-
  engineering Burge's cell map as a per-column carrier recursion (the control, RSK, gives 0 conflicts
  = exactly R3) gives **1400 conflicts for Burge, and the carrier h carries no disambiguating
  information** (same conflicts with h ignored). So Burge's output is genuinely not a function of the
  local per-column occupations — its right-cascade couples columns non-locally. Six distinct
  approaches (transpose, (A,B,C)-toggle family, dual-R candidates, same-skeleton + carrier-search
  reverse-engineering, column-space) all fail. Burge is a local *cell* rule (depends on λ,μ,ϰ,k) but
  does NOT factorize as a tetrahedron closure in the RSK sense.
- **The 3rd-session q↔t spectral inversion IS Macdonald duality ω_{q,t}. (Solid, independent.)**
  Petrov §6.3 eq (6.7): the dual Cauchy identity is governed by ω_{q,t}, "which interchanges q and t
  AND transposes the partitions." Exactly the 3rd-session law: σ's elementary vertex is q↔t-unitary
  exactly on conjugation (transpose) moves. Spectral inversion (q↔t) + transpose = ω_{q,t}. (σ itself
  is NOT ω_{q,t} — ω is an involution, σ has large order.)

**NEXT (task #4), reframed by the negative finding:** Burge is NOT a 3D closure, so "derive R-bar"
is likely a dead end (evidence against Petrov's open Q for column insertion). The live route to
naming σ BYPASSES Burge's 3D form: **test whether σ equals the combinatorial R-matrix** (Petrov's
third-periodic closure of R3, eq 4.10: a_t=v_t+max(u_t−c_t,0), b_t=min(u_t,c_t), c_{t−1}=v_t+max(c_t−u_t,0),
closed c_0=c_n) acting on CPP realized as a tensor product of one-row crystals B_l^(n). If σ matches,
it is NAMED as the affine crystal R-matrix (box-ball scattering) even though Burge itself is not a
closure. This needs the CPP ↔ ⊗B_l^(n) realization (a fresh construction; link to Tingley's
CPP=B_Λ×P). The (q,t) layer: Petrov §6 (Hall-Littlewood 6.1, q-Whittaker 6.2, fusion); generic (q,t)
→ bijectivization (random), of which W_σ/W_c is the shadow. Code: `rmatrix_3dR.py`. Ref:
`refs/petrov-ybe-rsk-2609.18502.pdf`.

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
