# hw ≠ depth-0 : RESOLVED (the rigidity argument's premise is FALSE)

*Session Dec 8 2026 (Opus 4.8), continuing the `planar/` HANDOVER's recommended next
step. Goal: settle whether the depth-0 CPPs (γ,…,γ) are exactly the ŝl_n-crystal
highest-weight elements of CPP(π) — the one unproven link in the rigidity argument
that σ = ψ_R∘ψ_B⁻¹ is not a crystal automorphism.*

## RESULT: hw ≠ depth-0 (so the rigidity argument gives NOTHING; σ's status reopens)

For ℓ=1 profiles (1,0ⁿ), T = n+1:
- **Crystal highest-weight elements are graded by the Heisenberg factor ∏ 1/(1−qⁿᵏ)**
  = p(d) at weight **n·d**. (Tingley Thm 4.16: CPP(n,1) ≅ B(Λ₀)⊗Heisenberg; and the clean
  identity p(w) = [parts ∤ n]·∏1/(1−qⁿᵏ). Confirmed EXACTLY for n=2,3 by a validated crystal
  built on `seq`: every component has the basic-rep character, #sources = ∏1/(1−qⁿᵏ), at
  W=9 and W=11.)
- **Depth-0 CPPs (γ,…,γ) are graded by the thesis's Borodin CORE factor ∏ 1/(1−q^{(n+1)k})**
  = p(d) at weight **T·d**. They occur ONLY at weights that are multiples of T.
- **n ≠ n+1 ⟹ the two sets differ.** Cleanest witness (robust across every validated
  convention, n=2 and n=3): there is a crystal **hw element at weight n**, which is NOT a
  multiple of T, so it cannot be a depth-0 CPP. Explicit (n=2, convention (1,1,1,1)):
  **e₀((1,),(1,),(1,)) = ((1,),(1,),())** — the crystal maps the depth-0 CPP (γ=(1)) to a
  non-depth-0 one (γ=()), so eᵢ does NOT preserve the thesis γ.

**What was wrong before.** crystal-sigma.md's "strongly grounded but not machine-checked"
step — that the thesis γ (peel-floor/depth) equals Tingley's Heisenberg P — is FALSE. They
are the Heisenberg factors of TWO DIFFERENT decompositions of CPP(π):
  - thesis Borodin: core ∏1/(1−q^{Tk}) [= γ, = depth-0] × pairs ∏1/(1−q^{hook}) [= 𝔡];
  - Tingley/Fock:  B(Λ₀) [parts ∤ n] × Heisenberg ∏1/(1−qⁿᵏ) [= P, = hw].
The crystal fixes Tingley's P (Thm 4.16, not violated) but does NOT fix the thesis γ.

**Consequences.** (1) The rigidity argument ("hw=depth-0 ⟹ σ not a crystal auto") has a
false premise → dead.

## FOLLOW-UP RESULT: σ is NOT a crystal automorphism (direct, realisation-independent)

The old conclusion survives — but for a completely different, correct reason. σ maps genuine
highest-weight elements to non-highest-weight elements:
- At weights where the hw-set is FORCED — count-forced by the Heisenberg character AND unanimous
  across all 11 (n=2) / 6 (n=3) structurally-distinct validated realisations: weights 0,2,4
  (ŝl₂), 0,3,6,9,12 (ŝl₃) — σ moves a forced-hw CPP to a forced-non-hw one.
- **Witness (ŝl₂, weight 4):** `((1,1),(1,),(1,))` is highest-weight in EVERY realisation;
  `σ((1,1),(1,),(1,)) = ((2,),(1,),(1,))`, which is highest-weight in NONE. (Note σ acts by
  conjugating the first slice (1,1)↔(2,).) ŝl₃: `((1,1),(1,1),(1,),(1,)) → ((2,),(2,),(1,),(1,))`
  at weight 6, and more.
- A crystal automorphism maps hw → hw. σ does not. Since the witness is at a FORCED weight, this
  holds for the true Tingley crystal whichever realisation it is. **⟹ σ is not a crystal auto.**

So the clause-(C) answer (negative part): **σ is incompatible with the ŝl_n crystal — the
RSK/Burge difference it measures is orthogonal to the crystal structure.** σ fixes the vacuum,
all depth-0 CPPs, and the canonical weight-n hw element, but MOVES other hw elements by
slice-conjugation.

**σ is NOT the Schützenberger involution either (tested, robust across all 11 realisations).**
σ fails ALL standard crystal intertwining relations: automorphism σeᵢ=eᵢσ (min 91/194 fail),
twisted-auto σeᵢ=e_{1−i}σ (132), anti-automorphism σeᵢ=fᵢσ (163), and the genuine
Schützenberger/Lusztig relation σeᵢ=f_{1−i}σ (147) + its signature-reversal εᵢ(σb)=φ_{1−i}(b)
(126). It fails the ANTI relation HARDER than the auto one (σ commutes with eᵢ on ~53% of cases).
And σ is not an involution (3-cycles). So σ is neither of the two standard crystal symmetries.
Caveats: Fock components are infinite (no literal lowest-weight, so the finite-crystal
Schützenberger picture doesn't transfer directly); the true Tingley map isn't pinned (11 iso
realisations) but the failures are robust across all of them.

OPEN (positive identity): the thesis relates ψ_R, ψ_B by Schützenberger, so Schützenberger lives
in the LOCAL (growth-diagram) relation between the two bijections — but σ = ψ_R∘ψ_B⁻¹ GLOBALLY is
neither a crystal auto nor the Schützenberger anti-auto. Identifying σ (a slice-conjugation map
outside the crystal; τ = ψ_B⁻¹∘ψ_R is conjugate and also non-involutive) is the forward target —
pin from van Leeuwen. Code: `verify_general.py` + the canonical-source witness; the auto-vs-anti
battery is in the session log.

**Earlier intermediate claim now resolved:** "σ∘eᵢ fails for all 11 but not conclusive" — it IS
conclusive via the forced-hw witness above (σ need not even be tested against eᵢ directly; it
fails the hw→hw necessary condition at a forced weight).

Code: `cpp_crystal_v2.py` (convention search, guarded by basic-rep character),
`verify_hw_neq_depth0.py`, `verify_general.py` (n=2,3 full-decomposition checks).

---

## (Superseded) earlier framing: "progress, the crux, and where I'm stuck"

## What is now SOLID

1. **The ℓ=1 crystal IS Misra–Miwa.** Tingley v2 §3.1 (partition model): color box at
   horizontal position k by c_s, s≡⌊k/ℓ⌋ mod n; f_i adds an ℓ-ribbon. For ℓ=1 this is
   content mod n + single boxes = exactly `crystal_sln.py` (independently verified:
   e∘f=id, character = partitions into odd parts = ŝl₂ basic rep).

2. **CPP(n,1) ≅ {all partitions}, weight-preservingly.** For every ℓ=1 profile tested
   ((1,0),(1,0,0),(1,0,0,0)) the CPP generating function by Robin-weight ∑_k|seq[k]| is
   **p(w) = [1,1,2,3,5,7,11,15,22,30,…]** = ∏1/(1−zᵏ). (`explore_l1.py`.) This is
   Tingley's "CPP(n,1) = level-1 Fock space" made concrete.

3. **The count-match (necessary condition) PASSES.** Depth-0 CPPs of profile (1,0ⁿ) are
   {(γ,…,γ)}, count p(d) at Robin-weight (n+1)·d. Misra–Miwa Fock **highest-weight**
   partitions (e_i=0 ∀i) are the "n-fold" partitions (each part mult n), count p(d) at
   size n·d (`explore_hw.py`). **Both p(d), one per partition γ of d.** So at the coarsest
   level hw and depth-0 are both indexed by all partitions γ — consistent with hw=depth-0
   being TRUE. (The two gradings differ, n·d vs (n+1)·d, because Robin-weight and the
   Heisenberg degree scale differently; this is NOT a mismatch.)

4. **The move-set is correct.** A cube = (slice k, cell (r,c)). Addable/removable =
   single-box change of one slice keeping a valid CPP. Verified sane on small cases.
   (`cpp_crystal.py`.)

## The CRUX (why I'm stuck)

Building Tingley's e_i on CPP needs each cube's **color** (= content mod n) AND its
**t-order** t = nx/ℓ + y − z (Def 4.10). The color I can get (content mod n); the
**t-ordering I cannot pin without the genuine cylindric embedding (x,y,z).**

Concretely (`cpp_crystal.py` diagnosis): at CPP `((2,),(),())`, color 1 has a **removable**
cube (slice 0: (2,)→(1,)) and an **addable** cube (slice 1: ∅→(1,)). Whether `((2,),(),())`
is a crystal SOURCE depends entirely on which comes first in t:
  - A before R → they cancel → ε₁=φ₁=0 → it looks like a source.
  - R before A → e₁ fires → it is NOT a source.

I searched the content-offset convention and a tie-break key, guarding by **e∘f=id**,
then **also** by the crystal **weight axiom** φ_i−ε_i=⟨h_i,wt⟩. **85 conventions pass both
guards**, and they split into two families giving **12 vs 16 sources** (never the 4 that
depth-0 has). So the guards are too weak to determine Tingley's actual crystal — two
non-isomorphic "crystals" both survive. I have NOT determined the answer.

**Robust-but-untrusted signal:** every surviving convention gives 12–16 sources ≫ 4
depth-0, with extra "sources" at Robin-weights NOT divisible by T (e.g. `((2,),(),())`
at weight 2). IF my color/move model realises Tingley's crystal, this says **hw ≠ depth-0**
(the exciting refutation — σ *might* be a crystal automorphism). But the model is
unvalidated; the extra sources are equally explained by a wrong t-ordering. **Do not
rely on this yet.**

## The one thing needed to finish

The genuine **t-ordering of same-color addable-vs-removable cubes across different slices.**
This requires the faithful 3D embedding: compute each cube's cylindric inversion coordinate
(i,j,k) [πᵢ=1, πⱼ=0, k periods] and hook j−i+kT (thesis chap1a §cylindric-inversion), and
order along each color-gap by the real t (plausibly monotonic in the hook length). That is
the "coordinate bridge" the HANDOVER flagged as *the real work* — a principled computation,
not a search. Two viable routes:
  - (A) Map (slice k, cell (r,c)) → cylindric inversion coord → hook; order by hook within
    color. Decisive if the embedding is done right.
  - (B) Build Tingley's abacus bijection CPP(n,1) ↔ charged partition (Def 4.3, ℓ=1 = single
    Maya row) and reuse the verified Misra–Miwa e_i. Then source ⟺ MM-hw, checked directly.

## Further results this session (after the search stalled)

5. **The cylindric hook formula, calibrated.** From the thesis worked example (profile
   10100, T=5, thesis.pdf p.32, read visually): **hook = P₀ − P₁ + k·T**, P₀ = profile
   position of the inversion's 0, P₁ = of the 1, k = winding. Verified on every cell. NB
   the thesis *figure* labels the i/j arrays opposite to Lemma `cylindrichook`'s statement.

6. **The γ-preservation shortcut FAILS.** Hoped: if *every* valid single-cube move preserves
   the peel-floor γ, then Tingley's e_i/f_i (a subset) do too, and source = weight-min-per-γ
   = depth-0, closing it with no geometry. But only 202/240, 220/240, 146/240 single-cube
   moves preserve γ (profiles (1,0,0),(1,0,0,0),(1,0)). So γ-preservation is SPECIAL to
   Tingley's bracketing — the exact color+t IS needed. (`cpp_crystal.py` + a one-off check.)

7. **Robin's slicing ≠ Tingley's slicing (the real reason the bijection is hard).** Tingley's
   slice index has period ℓ (π_{i+ℓ}=π_i shifted by n); for ℓ=1 that is ONE independent slice
   = the single Maya row. Robin's `seq` has T=n+1 slices per turn. So the bijection must
   COMBINE all n+1 Robin-slices into one charged partition (n-quotient-style interleave), not
   read a single slice. This is why naive single-slice Maya reads fought the wrap.

8. **The cleanest theoretical reduction (strong, not yet a theorem).** Crystal source =
   weight-minimum of its component (f_i raises weight). Thesis: CPP ↔ (γ,𝔡), weight T|γ|+|𝔡|.
   Tingley Thm 4.16(i): e_i,f_i act on the B_Λ factor and FIX the Heisenberg factor. If
   thesis-γ = Tingley's-Heisenberg-P, then every component has fixed γ, its min is 𝔡=∅ =
   depth-0, so **hw = depth-0 is a theorem**. The only gap is the identification thesis-γ =
   Tingley-P — same gen fn ∑z^{T|γ|}, same role, "strongly grounded, not machine-checked"
   (crystal-sigma.md). Combined with the count-match (§3), this makes hw=depth-0 the LIKELY
   answer. The untrusted search signal (sources ≫ depth-0) is almost certainly a wrong-t
   artifact, NOT a refutation — do not trust it over the theory.

## Two concrete routes to finish (either settles it)

- **(A) 3D cube color+t.** Map cube (base-cell, height h) → Tingley (x,y,z): base (i,j) ↔
  (x,y), z=h; color = (y−z) mod n; t = nx/ℓ + y − z (Def 4.10). VALIDATE hard: the full
  crystal on CPP(1,0,0) must be colored-graph-ISO to Misra–Miwa Fock (crystal_sln), not just
  pass e∘f=id. Pitfalls: slice=Tingley-row vs Robin-diagonal; period ℓ vs T; the (i,j)→(x,y)
  assignment. A wrong embedding passes weak guards but gives a confidently-wrong source set.
- **(B) Abacus bijection.** Build CPP(n,1) → single charged partition by COMBINING Robin's
  n+1 slices (Tingley Def 4.3, ℓ=1 = one Maya row; the n-quotient interleave). Then source ⟺
  Misra–Miwa-hw (trusted). Verify the bijection is weight-correct + rotation ↔ color-shift.
  Likely the lower-risk route since MM is already verified.

RECOMMENDED NEXT: route (B). Nail the n+1-slices → one-Maya-row combine, check bijectivity
against p(w), then map depth-0 CPPs through and test e_i^MM = 0.

## Files
- `explore_l1.py` — CPP(n,1) gen-fn = p(w); depth-0 structure.
- `explore_hw.py` — Misra–Miwa Fock hw partitions = n-fold partitions, count p(d).
- `cpp_crystal.py` — Tingley e_i/f_i on seq; convention search; the crux diagnosis.
- `cpp_crystal_guard.py` — adds the weight-axiom guard (still underdetermined: 85 pass).
