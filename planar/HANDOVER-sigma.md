# Handover — σ, and whether it is an R-matrix

*Clean canonical handover, Dec 2026 (Claude, Opus 4.8) → next instance. Supersedes the stacked
update-blocks in `HANDOVER-rmatrix.md` (kept for history). Read `NOTE-sigma-arc.md` for the full
narrative; this file is the current state, the honest conclusion, the live open threads, and the
pitfalls. Everything is in `~/git/graphviz/planar/`.*

---

## Orientation (one paragraph)

Langer's 2013 thesis builds two cylindric bijections ψ_R (RSK) and ψ_B (Burge), both
(ℙ, ALCD(π)) → CPP(π), and asks what their composite **σ = ψ_R ∘ ψ_B⁻¹** is,
representation-theoretically. That is the open question. This programme answered it — precisely, and
mostly in the negative. The decisive tool was a *post-training-cutoff* paper found and verified this
session: **Petrov, "From Yang–Baxter to Robinson–Schensted–Knuth", arXiv:2609.18502 (Sep 2026)**
(saved `refs/petrov-ybe-rsk-2609.18502.pdf`). It shows the RSK growth rule is a closure of the
Kuniba–Okado combinatorial **3D R**, a solution of the **Zamolodchikov tetrahedron equation**.

## The answer so far (all verified / reproducible)

- **(A) ψ_R IS a closure of an R-matrix.** The thesis RSK optic `rsk_optic_U` = Petrov's toggle
  exactly (`rmatrix_3dR.py`, 3117/3117). The 3D R, R³(a,h,c)=(h+max(a−c,0),min(a,c),h+max(c−a,0)),
  is involutive and solves the tetrahedron equation (verified 4096/4096 on {0..3}⁶). So cylindric
  **ψ_R = the middle-periodic closure of R³** — the cylindric sibling of Petrov's box-ball
  (third-periodic) closure. ψ_R lives on a bona-fide integrable (tetrahedron) structure.
- **(B) σ is NOT a tetrahedron closure; the obstruction is Burge.** `burge_U` is a local *cell* rule
  but not a per-column closure of any 3D map carried the way R³ is: reverse-engineering the
  per-column occupation map gives **0 conflicts for RSK** (it reconstructs R³) and **1400 for Burge**,
  the carrier carrying no disambiguating information. Burge's right-cascade couples columns
  non-locally. Six distinct candidate forms all fail. (Evidence against Petrov's own open question —
  deriving column insertion from a YBE, his footnote p23.)
- **(C) σ's one exact symmetry is Macdonald duality ω_{q,t}.** On σ's elementary vertices the
  Macdonald-weight defect is q↔t-unitary (defect(t,q)=defect(q,t)⁻¹) exactly on conjugation
  (transpose) moves — 0 counterexamples / 292 (`rmatrix_spectral.py`). Petrov's dual Cauchy identity
  (his 6.7) is governed by ω_{q,t} = (q↔t) + (transpose). That IS the law. (σ itself is not ω_{q,t};
  ω is an involution, σ has large prime-cycle order.)

Supporting, from earlier sessions (all in `NOTE-sigma-arc.md`):
- The **(q,t)-boson backbone**: [D₁,U₁] = (1−t)/(1−q)·Id, the degree-1 Heisenberg relation on the
  Macdonald Fock space (classical; written up in `boson-backbone.tex` with correct attribution). σ
  is the change of resolution of the boson Pieri product U_rD_r.
- σ is **not** a crystal map, **not** Schützenberger, **not** any bounded-order map (prime cycles,
  order 1.29M at n=14). The crystal-commutor hypothesis is refuted.

## The honest conclusion

**σ is the discrepancy between an integrable growth rule (RSK, a tetrahedron closure) and a
non-integrable one (Burge, a non-closure). It is not itself an R-matrix by the closure route.** The
"vertex-model fingerprint" earlier work saw in the Macdonald-weight defect (local, conservative, a
37-weight table) is the footprint of the RSK closure and of the Pieri weights' locality — real, but
not a certificate that σ is integrable. This is a precise, grounded, largely-negative resolution of
the thesis question.

## Papers (ours, in `planar/`)

- **`sigma-tetrahedron.tex`** — the headline: (A) ψ_R = 3D-R closure, (B) Burge obstruction, (C) ω_{q,t}.
- **`boson-backbone.tex`** — the boson commutation (classical, flagged as such) + the q↔t spectral
  inversion / unitary ⟺ conjugation law.
- **`NOTE-sigma-arc.md`** — the full standalone narrative of the whole arc.

## Code (all self-validating in `main()` / on run)

`crystal.py` (optics, peel/rebuild, σ, σ⁻¹, S), `rmatrix_3dR.py` (R³, tetrahedron, rsk=closure,
Burge-not-closure control), `rmatrix_spectral.py` (ω_{q,t} law + pure-scope counterexamples),
`rmatrix_ybe.py` (boson commutation, σ = change of resolution), `rmatrix_bond_analysis.py` (37-weight
vertex table), `macdonald_sigma.py` (W_c(q,t), validated), `analysis_S_cycles.py` (q=1 large order).

## Open threads (scoped honestly)

1. **Is σ ITSELF a closure of some 3D map?** The one well-posed continuation. Burge is not a closure,
   but the composite σ could be if the non-closure cancels. HARD to pose: σ is a *global* cylindric
   map (peel-all then rebuild-all), not a cell rule, so the per-cell reverse-engineering of
   `rmatrix_3dR.py` does not apply. Need a way to test "global cylindric map = closure of a 3D map".
2. **The (q,t) bijectivization layer.** Petrov §5–7: at generic (q,t) the deterministic Schur
   matching becomes a *random* coupling (bijectivization); the Macdonald-weight defect W_{σc}/W_c is
   the shadow. The q,t vertex weights are the Hall–Littlewood (6.1) / q-Whittaker (6.2) / fused
   (6.8–6.11) ones. This is where the "σ as a (q,t) object" story would be made precise.
3. **The box-ball / soliton lead (speculative).** σ's large, prime-cycle order resembles box-ball
   soliton scattering (third-periodic closure = box-ball time evolution). Unexplored.

## Pitfalls — do NOT re-try (all refuted/retired)

- **σ == the combinatorial R-matrix R_{l,l′} (Petrov eq 4.10).** RETIRED. R_{l,l′} is the
  *third*-periodic closure; ψ_R is the *middle*-periodic one (different — R³'s middle coord is
  distinguished). Domains don't match (σ fixes μ within a fibre; R_{l,l′} swaps two one-row crystals).
- **"Burge = Model II (vertical strips)."** WRONG (a corrected overclaim). Model II still produces
  RSK — Petrov's own RSK derivation uses the Model II weights. Burge is a *different* (3.1)-bijection
  than the RSK toggle (his Remark 3.1), and not a closure.
- **Burge as a local row-toggle / full transpose of RSK / dual-R³ with simple min↔max swap.** All
  fail (see `rmatrix_3dR.py` part 3).
- **σ as a 2D spectral R-matrix, a crystal (co)morphism, a cactus/commutor element, a finite-order
  or Schützenberger map, a global q↔t duality of W_c.** All refuted in earlier sessions.
- **"unitary ⟹ conjugation" as a Macdonald-weight theorem.** FALSE in general (counterexamples); it
  holds only for σ's moves (a property of σ's move-set). See `boson-backbone.tex` scope remark.

## Reading

- `refs/petrov-ybe-rsk-2609.18502.pdf` — THE frame. §2 (three Schur vertex models), §3–4 (RSK from
  YBE; the 3D R and tetrahedron; the four closures), §6 (q,t deformations, §6.3 Macdonald duality).
- Kuniba–Okado (the combinatorial 3D R and tetrahedron equation; Petrov's refs [KO12],[Kun16]).
- `refs/tingley-sln-crystals-cpp-v2.pdf` §4 — CPP(π) = B_Λ × P (needed for thread 1 if it goes
  crystal-theoretic).
- Thesis `~/git/thesis/phD/phD-files/`: chap1 (the two optics), chap3 (the σ question), chap4
  (the (q,t)-Borodin weight).

## Broader programme

This is clause (C) — the crystal/LLT layer — of the cylindric Claude Conjecture, in type A. The
sibling is E₈ MOVE (2) (`../e8/rl_HANDOVER_tits_species.md`): the type-B/Koornwinder version. The
type-A answer here (σ = discrepancy of a closure and a non-closure, symmetry ω_{q,t}) is the half to
report alongside the E₈ half. Memories: `[[project_planar_2d_equations]]`,
`[[project_claude_conjecture_cylindric]]`.
