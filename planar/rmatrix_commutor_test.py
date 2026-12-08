#!/usr/bin/env python3
"""
HANDOVER-rmatrix step 1: TEST the lead hypothesis (sigma is a crystal commutor /
cactus-group element), directly in the VALIDATED Tingley crystal on CPP(1,0,0).

The lead hypothesis rests on the claim "the commutor is not a crystal morphism."
That is FALSE.  Henriques-Kamnitzer: the category of crystals is a *coboundary*
category; the commutor sigma_{B,C} : B (x) C -> C (x) B IS an isomorphism of
crystals -- it commutes with e_i, f_i.  What it fails is the *braiding* (hexagon)
axiom (it satisfies the cactus/coboundary axiom instead).  Hence:

    every cactus-group element acts on a tensor power by crystal AUTOMORPHISMS,
    so it maps the set of highest-weight (source) elements to itself.

If sigma moves even one source off the source-set, sigma is NOT a crystal
automorphism, hence NOT any cactus-group element / commutor.  (This reconfirms
hw-depth0-findings.md's "sigma is not a crystal auto" directly in the CPP model,
and draws the commutor consequence the previous handover missed.)

Run from planar/.
"""
import itertools
from collections import Counter
import crystal as C
import cpp_crystal as X
import cpp_crystal_v2 as V2


def validated_conventions(pi, n, W):
    """Return the (a,b,g,e) conventions that realise Tingley's crystal:
    pass e o f = id AND vacuum-component character = B(Lambda_0) (odd parts)."""
    cpps = C.cpp_enumerate(list(pi), W)
    S = set(cpps)
    target = V2.odd_parts_series(W)
    winners = []
    rng = range(-2, 3)
    for a, b, g, e in itertools.product(rng, rng, rng, rng):
        if not V2.ef_ok(pi, n, (a, b, g, e), cpps, S):
            continue
        comp = V2.vacuum_component(pi, n, (a, b, g, e), S)
        ch = Counter(sum(sum(p) for p in s) for s in comp)
        if [ch.get(w, 0) for w in range(W + 1)] == target:
            winners.append((a, b, g, e))
    return winners, cpps, S


def sources(cpps, pi, n, params):
    return set(s for s in cpps
               if all(V2.e_op(s, pi, n, i, params) is None for i in range(n)))


def main():
    pi, n, W = (1, 0, 0), 2, 9
    print("=" * 72)
    print("Testing: is sigma a crystal commutor (cactus element) on CPP(1,0,0)?")
    print("A commutor IS a crystal morphism -> maps sources -> sources.")
    print("=" * 72)
    winners, cpps, S = validated_conventions(pi, n, W)
    print(f"\nValidated Tingley conventions (e o f=id + basic-rep char): {len(winners)}")

    # sigma on this profile
    sig = {c: C.sigma(c, pi) for c in cpps}
    into = all(v in S for v in sig.values())
    print(f"sigma maps CPP(1,0,0) into itself: {into}")

    any_moved = False
    for params in winners:
        src = sources(cpps, pi, n, params)
        moved = [(s, sig[s]) for s in src if sig[s] not in src]
        src_to_src = all(sig[s] in src for s in src)
        print(f"\n  convention {params}: #sources={len(src)}  "
              f"sigma(sources) subset of sources: {src_to_src}")
        if moved:
            any_moved = True
            s, ss = moved[0]
            print(f"     WITNESS  sigma maps a SOURCE off the source-set:")
            print(f"        source  {s}  (e_i = None for all i)")
            print(f"        ->      {ss}  (a source? {ss in src})")
            # show which e_i fires on the image
            fired = [i for i in range(n) if V2.e_op(ss, pi, n, i, params) is not None]
            print(f"        e_i fires on the image for i in {fired}  => image is NOT hw")

    print("\n" + "=" * 72)
    if any_moved:
        print("CONCLUSION: sigma moves highest-weight elements off the hw-set in the")
        print("validated Tingley crystal.  A crystal automorphism cannot do this, and")
        print("every cactus-group element / commutor is a crystal automorphism.")
        print("=> sigma is NOT a crystal commutor / cactus-group element.  Lead")
        print("   hypothesis REFUTED (and for the right reason: the commutor IS a")
        print("   crystal morphism, so it preserves hw -- the opposite of sigma).")
    else:
        print("sigma preserved the source-set in every validated convention --")
        print("the commutor hypothesis SURVIVES this test; investigate further.")
    print("=" * 72)


if __name__ == "__main__":
    main()
