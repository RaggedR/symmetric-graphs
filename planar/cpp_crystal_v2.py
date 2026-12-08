#!/usr/bin/env python3
"""Pin Tingley's crystal on CPP(1,0,0) by the BASIC-REP CHARACTER, not e o f=id.

Cube (k, r, c): slice k, Young-cell (r,c) of mu^k.  In the 3D pile this is the
box at base-cell (diagonal k, position r) and HEIGHT z = c.  Tingley:
  color = (y - z) mod n ,   t = n x / ell + y - z   (ell = 1 here).
We let (x, y) be unknown integer-linear functions of the base coords (k, r):
  y = a*k + b*r ,   x = g*k + e*r ,   z = c.
For each (a,b,g,e): build e_i/f_i (Def 4.11 bracket, ordered by t), require
e o f = id, then DEMAND the connected component of the vacuum ((),(),()) has
character = partitions into ODD parts (the sl_2-hat basic rep B(Lambda_0)).
Only the genuine crystal passes.  Then read off whether sources == depth-0.
"""
import itertools
from collections import Counter, deque
import crystal as C
import cpp_crystal as X


def odd_parts_series(W):
    dp = [0] * (W + 1); dp[0] = 1
    for part in range(1, W + 1, 2):
        for s in range(part, W + 1):
            dp[s] += dp[s - part]
    return dp


def content_t(cube, a, b, g, e, n):
    k, r, c = cube
    y = a * k + b * r
    x = g * k + e * r
    z = c
    content = y - z
    t = n * x + y - z                 # ell = 1
    return content, t


def brackets(seq, pi, n, i, params):
    a, b, g, e = params
    items = []
    for cube in X.addable_cubes(seq, pi):
        ct, t = content_t(cube, a, b, g, e, n)
        if ct % n == i:
            items.append((t, 'A', cube))
    for cube in X.removable_cubes(seq, pi):
        ct, t = content_t(cube, a, b, g, e, n)
        if ct % n == i:
            items.append((t, 'R', cube))
    items.sort(key=lambda z: z[0])
    return items


def reduce_br(items):
    st = []
    for it in items:
        if it[1] == 'R' and st and st[-1][1] == 'A':
            st.pop()
        else:
            st.append(it)
    return st


def f_op(seq, pi, n, i, params):
    red = reduce_br(brackets(seq, pi, n, i, params))
    adds = [it for it in red if it[1] == 'A']
    return X.apply_box(seq, adds[0][2], +1) if adds else None


def e_op(seq, pi, n, i, params):
    red = reduce_br(brackets(seq, pi, n, i, params))
    rems = [it for it in red if it[1] == 'R']
    return X.apply_box(seq, rems[-1][2], -1) if rems else None


def ef_ok(pi, n, params, cpps, S):
    for seq in cpps:
        for i in range(n):
            ff = f_op(seq, pi, n, i, params)
            if ff is not None and ff in S and e_op(ff, pi, n, i, params) != seq:
                return False
            ee = e_op(seq, pi, n, i, params)
            if ee is not None and ee in S and f_op(ee, pi, n, i, params) != seq:
                return False
    return True


def vacuum_component(pi, n, params, S):
    vac = ((), ) * len(pi)
    seen = {vac}
    dq = deque([vac])
    while dq:
        b = dq.popleft()
        for i in range(n):
            for op in (f_op, e_op):
                nb = op(b, pi, n, i, params)
                if nb is not None and nb in S and nb not in seen:
                    seen.add(nb); dq.append(nb)
    return seen


def main():
    pi = (1, 0, 0); n = 2; W = 9
    cpps = C.cpp_enumerate(list(pi), W); S = set(cpps)
    target = odd_parts_series(W)
    depth0 = set(s for s in cpps if C.depth_of(s, pi) == 0)
    print(f"target B(Lambda_0) char (odd parts) <= {W}: {target}")
    winners = []
    rng = range(-2, 3)
    for a, b, g, e in itertools.product(rng, rng, rng, rng):
        if not ef_ok(pi, n, (a, b, g, e), cpps, S):
            continue
        comp = vacuum_component(pi, n, (a, b, g, e), S)
        ch = Counter(sum(sum(p) for p in s) for s in comp)
        series = [ch.get(w, 0) for w in range(W + 1)]
        if series == target:
            winners.append((a, b, g, e, comp))
    print(f"\nconventions passing e o f=id AND vacuum-char = odd parts: {len(winners)}")
    for (a, b, g, e, comp) in winners:
        sources = set(s for s in cpps
                      if all(e_op(s, pi, n, i, (a, b, g, e)) is None for i in range(n)))
        print(f"  (a,b,g,e)=({a:+d},{b:+d},{g:+d},{e:+d})  |vac comp|={len(comp)}  "
              f"#sources={len(sources)}  sources==depth0: {sources==depth0}")
        if sources != depth0:
            extra = sorted(sources - depth0)[:4]
            miss = sorted(depth0 - sources)[:4]
            print(f"      extra sources: {extra}")
            print(f"      depth0 not source: {miss}")
    if not winners:
        print("  NONE -- this (x,y,z) family does not realise Tingley's crystal.")


if __name__ == "__main__":
    main()
