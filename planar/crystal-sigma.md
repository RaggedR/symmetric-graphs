> **⚠ CORRECTION (Dec 8 2026). The CONCLUSION below ("σ is NOT a crystal automorphism") is
> CORRECT, but its ARGUMENT (the rigidity argument) is WRONG — replaced.** Machine check (see
> `hw-depth0-findings.md`, `verify_general.py`): **hw ≠ depth-0**, so the rigidity argument's
> premise is false. The identification "thesis-γ = Tingley-P" assumed below is wrong — they are
> the Heisenberg factors of two *different* decompositions of CPP (gradings Tk vs nk; hw graded
> ∏1/(1−qⁿᵏ) at weight n·d, depth-0 graded ∏1/(1−q^{(n+1)k}) at weight T·d).
> **New, direct proof that σ is still not a crystal automorphism:** on a validated ŝl_n crystal,
> σ maps genuine highest-weight elements to non-highest-weight ones — e.g. (ŝl₂, weight 4)
> σ((1,1),(1,),(1,)) = ((2,),(1,),(1,)), the first hw in every realisation, the second in none.
> At forced weights (count- and realisation-forced) this is realisation-independent. So: same
> conclusion, corrected reasoning. Open: σ's positive identity (Schützenberger/conjugation type).

# σ = ψ_R ∘ ψ_B⁻¹ — the thesis's open question, made computable

**The question** (Langer thesis 2013, Ch. 3 conclusion). There are two cylindric
bijections, ψ_R (RSK) and ψ_B (Burge), both (ℙ, ALCD(π)) → CPP(π). Their composite

> σ = ψ_R ∘ ψ_B⁻¹ : CPP(π) → CPP(π)

is a nontrivial automorphism of CPP(π). Tingley showed CPP(π) is an ŝl_n crystal.
*"Does σ have an interpretation at the level of representation theory?"* — the
crystal/LLT layer of the Claude Conjecture's clause (C).

Everything below is in `crystal.py`.

## The build (all validated)

Three per-face optics, each validated independently:

- **Burge optic** `burge_U`/`burge_D` (thesis Ch. 1, closed form): reproduces the
  thesis's boxed example both ways; mutually inverse + weight condition on 3117 faces.
- **Fomin single-box rule** `fomin_NE` (thesis Ch. 1, six cases): growth-diagram RSK
  = Schensted insertion — full P *and* Q — on every permutation of n ≤ 6.
- **RSK horizontal-strip optic** `rsk_optic_U` (integer-matrix local rule): matches
  biword RSK on 20000 random matrices; a weight-preserving injective optic; differs
  from Burge on 2253 faces.

**Cylindric assembly** (`peel` / `rebuild`). A CPP is a cyclic partition sequence.
ψ⁻¹ *peels* the sequence to its constant floor by applying the reverse optic at each
peak (a `…10…` local max), flipping it to a valley and recording the face label — one
sweep per depth layer, total weight strictly decreasing. ψ *rebuilds* by replaying the
sweeps bottom-up with the forward optic. No rotation needed for the direct fill (thesis
Ch. 3): the rotation operator σ(π)_i = π_{(i+1) mod T} (Ch. 1a) is for the recursive
*proof*, not the computation.

**Validation**: ψ_B = (peel with 𝔇^B) then (rebuild with 𝔘^B) is the identity on every
CPP of every tested profile — the first executable check of the 2013 bijection.

## σ, and what it is

σ = (peel with Burge 𝔇^B) then (rebuild with RSK 𝔘^R). Measured on CPP(π), weight ≤ 8,
for π ∈ {10, 1100, 1010, 110, 111000}:

| property | result |
|---|---|
| maps CPP(π) → CPP(π) | ✔ (into-CPP, injective — a permutation of each weight space) |
| **preserves the full refined grading** (\|μ^0\|,…,\|μ^{T-1}\|) | ✔ on every profile |
| **commutes with the rotation operator** | ✔ on every profile |
| identity on depth-0 CPPs | ✔ (the 𝔡 = ∅ case; both ψ send (γ,∅) ↦ (γ,…,γ)) |
| an involution | ✘ |

The refined-grading preservation is strong: σ permutes each refined-weight space
CPP(π)_{(a_0,…,a_{T-1})} = {𝔠 : |μ^k| = a_k} individually — exactly the ℤ^T-graded
pieces of the refined Borodin identity. Any ŝl_n-crystal automorphism must preserve
the crystal weight; σ clears a *finer* bar than that.

σ is **not** an involution. An explicit 3-cycle (π = 1100, all weight 7):

```
((1),(3),(2),(1)) → ((1),(2,1),(2),(1)) → ((1),(2,1),(1,1),(1)) → back
```

σ³ = id, σ² ≠ id on it. Cycle structure is profile-dependent (e.g. π=10 at weight ≤ 8
has cycles of length 1,2,3,4,5; π=1100 has 1,2,3), so σ has no uniform finite order.

## Reading

The cleanest positive structure is **rotation-equivariance**: σ commutes with the
affine cyclic shift, so it is a morphism of the cyclic (affine) structure, not just a
set bijection. Combined with "identity on depth 0" and the non-involution, σ looks like
a genuine affine-crystal endomorphism that first acts nontrivially where RSK and Burge
diverge (depth ≥ 1). It is **not** simply the Schützenberger involution (which is an
involution); the thesis's "ψ_R and ψ_B are related by Schützenberger" must act on the
two sides asymmetrically.

## Open (the actual rep-theory identification)

Does σ commute with Tingley's crystal operators e_i, f_i on CPP(π)? If yes, σ is a
crystal automorphism — an element of the commutor — and its rotation-equivariance plus
refined-weight preservation make it a candidate for a combinatorial-R / affine-crystal
map. The structure is known (Tingley, arXiv:math/0702062, §4): a CPP of profile π is of
type (n,ℓ) with **n = #down-steps (0s)** and **ℓ = #up-steps (1s)**; the acting algebra
is ŝl_n at level ℓ; boxes are coloured by content mod n; e_i/f_i follow the i-signature
(bracketing) rule, candidates ordered by t(x,y,z) = nx/ℓ + y − z (Def. 4.10).

Implementing this faithfully (the per-slice colour shift, abacus charges, 3D box
coordinates) requires a careful read of Tingley §4 — and §4.2 (the CPP crystal) carries
a **published v2 erratum** (the crystal structure and Figure 13 were wrong in v1), so the
clean construction is not safely extractable from secondary sources. The two rigorous
necessary conditions — refined-weight preservation and rotation-equivariance — both pass.

## The rigidity argument, and why σ can be a crystal map at all

Irreducible highest-weight crystals B(Λ) are **rigid**: their only automorphism is the
identity. So if CPP(π) were a single B(Λ_π), σ (which has 3-cycles) could not be a crystal
automorphism — the open question would answer itself, *no*. But **CPP(π) is reducible**:

- Borodin's generating function carries the core factor 1/(qᵀ;qᵀ)_∞ — a Heisenberg
  (boson) multiplicity factor. So CPP(π) ≅ B(Λ_π) ⊗ 𝓗 (Fock = basic rep ⊗ bosons,
  Frenkel–Kac).
- **Verified** (`cylindric.py` + a short script): Z_π(q)·(qᵀ;qᵀ)_∞ has non-negative
  coefficients for π ∈ {10, 100, 1100, 111000} — the "irreducible part" is a genuine
  character.

This reducibility is exactly what *lets* σ be a nontrivial crystal automorphism: on the
rigid B(Λ_π) factor it must act as identity, so it can only move things along the
**Heisenberg / imaginary-root (depth) directions** — consistent with σ fixing depth-0
and acting only at depth ≥ 1. The Misra–Miwa ŝl_N crystal is built and verified in
`crystal_sln.py` (∅-component character = partitions into odd parts = ŝl₂ B(Λ₀)).

## The answer: σ is NOT a crystal automorphism

The thesis's own bijection pins the decomposition. Langer Ch. 1a: the weight of a pair
(γ, 𝔡) is **T|γ| + |𝔡|**, boxes carry cylindric inversion coordinates (i,j,k) with hook
**j−i+kT**. So the refined Borodin identity reads off as

- core ∏ 1/(1−z^{(n+1)T}) = Σ_γ z^{T|γ|}  — the partition **γ = the Heisenberg 𝓗**;
- pair factors ∏ 1/(1−z^{j−i+kT}) = Σ_𝔡 z^{|𝔡|}  — the ALCD **𝔡 = B(Λ_π)**.

The Chevalley operators act on 𝔡; γ is the component/Heisenberg label. The crystal
highest-weight elements are exactly the **depth-0 CPPs** {(γ,…,γ)} (their volume-count is
Σ_γ z^{T|γ|} = the core — verified), one per component.

> **Conditional argument (NOT yet a theorem).** *If* the crystal highest-weight elements
> are exactly the depth-0 CPPs, then σ is not a crystal automorphism: a crystal
> automorphism of ⊕_γ B(Λ_π) fixing every highest-weight element is the identity (each
> B(Λ_π) is connected, generated from its hw by the f_i, and the automorphism commutes
> with f_i); σ fixes every depth-0 CPP (verified) but σ ≠ id (explicit 3-cycle).

**The structure is now confirmed from Tingley (read directly, corrected v2 in
`refs/`).** §4.3 (Thm 4.8, Def 4.14): CPP(π) ↔ **B_Λ × P**, B_Λ the irreducible ŝl_n
crystal, **P the set of all partitions** = the gl_∞/Heisenberg multiplicity. §4 intro:
"the crystal … is reducible, and carries an action of **gl_∞ which commutes with e_i and
f_i**." Comment 4.7: Λ(π) is defined only up to cyclically relabelling the Λ_i — "this
corresponds to **the diagram automorphism of ŝl_n**," i.e. our rotation operator. Colour =
**content mod n** (Figure 10; e_i/f_i by the t-ordered bracket, Def 4.9–4.11). So the
B(Λ) ⊗ 𝓗 decomposition, the gl_∞ = Heisenberg = P = the thesis's γ, the rotation =
diagram automorphism — all are Tingley's own statements, not inferences.

**What's still not machine-checked: hw = depth-0.** The crystal highest-weight elements
are {hw(B_Λ)} × P — indexed by partitions. The depth-0 CPPs {(γ,…,γ)} are also indexed by
partitions, with the same volume-count (the core). Both are the "crystal-trivial,
Heisenberg-free" configurations. The identification is strongly grounded (same indexing
set, same graded count, same role) but not yet verified cube-by-cube. The final check is
now fully specified: implement Tingley's e_i (Def 4.9–4.11, Figure 13) on CPP and confirm
e_i(γ,…,γ) = 0 ∀i.

**Two overclaims from an earlier pass, corrected here.** (1) This was stated as a theorem;
it is conditional. (2) σ was described as living "purely in the Heisenberg sector" —
**false**: σ does *not* preserve the ψ_B Heisenberg degree |γ| (it changes γ on most
CPPs), so it mixes the (γ, 𝔡) split rather than acting on one factor. σ is a
weight-preserving, rotation-equivariant, non-involutive automorphism whose positive
identity is open.

## What remains

Two concrete, honest next steps:
- **Settle hw = depth-0.** Build Tingley's crystal on CPP for the smallest ŝl₂ case
  (ℓ=1, where CPP ↔ a single partition and the crystal is the verified Misra–Miwa one in
  `crystal_sln.py`) and check directly whether e_i(γ,…,γ) = 0. This either proves the
  rigidity argument or refutes it (and then σ *might* be a crystal automorphism). Needs
  one datum: the box colouring, from the corrected §4 or Robin.
- **Identify σ positively.** σ ≈ τ = ψ_B⁻¹∘ψ_R on (ℙ, ALCD); the thesis says ψ_R, ψ_B are
  related by the Schützenberger involution. τ is *not* an involution (conjugate to σ), so
  the relation is one-sided — worth pinning from van Leeuwen.

## Run

```bash
python3 crystal.py     # optic validations, psi_B round-trip, sigma structure
```
