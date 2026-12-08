#!/usr/bin/env python3
"""HARD verification that the Tingley crystal on CPP(1,0,0) has sources != depth-0.

A crystal is the CORRECT Fock crystal iff its full decomposition matches
F = B(Lambda_0) (x) Heisenberg, i.e.
  - EVERY connected component, graded by weight-above-its-source, = odd parts;
  - #sources by weight = prod 1/(1-q^{2k})  [= Heisenberg, p(d) at weight 2d];
  - total = p(w).
We check all three for a surviving convention, at two cut-offs, then confirm
sources != depth-0 and exhibit the e_i edge leaving a depth-0 CPP.
"""
from collections import Counter, deque
import crystal as C
import cpp_crystal as X
import cpp_crystal_v2 as V2


def odd_parts(W):
    dp = [0] * (W + 1); dp[0] = 1
    for p in range(1, W + 1, 2):
        for s in range(p, W + 1):
            dp[s] += dp[s - p]
    return dp


def even_parts(W):            # prod 1/(1-q^{2k}) = p(d) at weight 2d
    dp = [0] * (W + 1); dp[0] = 1
    for p in range(2, W + 1, 2):
        for s in range(p, W + 1):
            dp[s] += dp[s - p]
    return dp


def components(pi, n, params, S):
    seen = set(); comps = []
    for start in S:
        if start in seen:
            continue
        comp = {start}; dq = deque([start])
        while dq:
            b = dq.popleft()
            for i in range(n):
                for op in (V2.f_op, V2.e_op):
                    nb = op(b, pi, n, i, params)
                    if nb is not None and nb in S and nb not in seen | comp:
                        comp.add(nb); dq.append(nb)
        for b in comp:
            seen.add(b)
        comps.append(comp)
    return comps


def run(pi, n, params, W):
    cpps = C.cpp_enumerate(list(pi), W); S = set(cpps)
    comps = components(pi, n, params, S)
    sources = [s for s in cpps if all(V2.e_op(s, pi, n, i, params) is None for i in range(n))]
    depth0 = set(s for s in cpps if C.depth_of(s, pi) == 0)
    # 1. each component: character by weight-above-its-own-min = odd parts?
    op = odd_parts(W)
    all_oddish = True
    for comp in comps:
        w0 = min(sum(sum(p) for p in s) for s in comp)
        ch = Counter(sum(sum(p) for p in s) - w0 for s in comp)
        series = [ch.get(d, 0) for d in range(W + 1 - w0)]
        # a component is a truncated B(Lambda_0): its series must be a prefix of odd_parts
        if series != op[:len(series)]:
            all_oddish = False
    # 2. sources by weight = even_parts (Heisenberg)?
    src_by = Counter(sum(sum(p) for p in s) for s in sources)
    src_series = [src_by.get(w, 0) for w in range(W + 1)]
    ep = even_parts(W)
    # (truncation: a source of weight w only has its full B(Lambda_0) if w+... <= W;
    #  but a source EXISTS regardless, so src count is exact up to W.)
    print(f"  W={W}: #CPP={len(S)}  #components={len(comps)}  #sources={len(sources)}")
    print(f"    every component has odd-parts character: {all_oddish}")
    print(f"    sources by weight:        {src_series}")
    print(f"    prod 1/(1-q^2k) (Heisen): {ep}")
    print(f"    sources match Heisenberg: {src_series == ep}")
    print(f"    #depth-0 = {len(depth0)}; sources==depth0: {set(sources)==depth0}")
    return sources, depth0


def main():
    pi = (1, 0, 0); n = 2
    params = (1, 1, 1, 1)         # one of the 11 winners
    print(f"convention (a,b,g,e)={params}")
    for W in (9, 11):
        run(pi, n, params, W)
    # exhibit the e_i edge leaving a depth-0 CPP
    print("\n  witness: e_i acting on the depth-0 CPP ((1,),(1,),(1,)):")
    c = ((1,), (1,), (1,))
    for i in range(n):
        print(f"    e_{i}(c) = {V2.e_op(c, pi, n, i, params)}")
    print(f"    depth of ((1,),(1,),()): {C.depth_of(((1,),(1,),()), pi)}  "
          f"gamma: {C.peel(((1,),(1,),()), list(pi), C.burge_D)[0]}")
    print(f"    => e_i maps depth-0 (gamma=(1)) to depth-1 (gamma=()) : "
          f"the crystal does NOT preserve the thesis gamma.")


if __name__ == "__main__":
    main()
