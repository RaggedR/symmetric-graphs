#!/usr/bin/env python3
"""Confirm hw != depth-0 is robust across l=1 profiles, not special to (1,0,0).

For profile (1,0^n): acting algebra sl_n-hat, level 1.  Fock = B(Lambda_0) (x) H:
  B(Lambda_0) char = prod_{n does not divide k} 1/(1-q^k)
  Heisenberg char  = prod 1/(1-q^{nk})
Search the cube (x,y,z) convention; keep those with e o f=id AND vacuum
component = B(Lambda_0) char; verify full decomposition + sources vs depth-0.
"""
import itertools
from collections import Counter, deque
import crystal as C
import cpp_crystal as X
import cpp_crystal_v2 as V2


def basic_char(n, W):
    dp = [0] * (W + 1); dp[0] = 1
    for k in range(1, W + 1):
        if k % n == 0:
            continue
        for s in range(k, W + 1):
            dp[s] += dp[s - k]
    return dp


def heisenberg(n, W):
    dp = [0] * (W + 1); dp[0] = 1
    for k in range(n, W + 1, n):
        for s in range(k, W + 1):
            dp[s] += dp[s - k]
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
        seen |= comp
        comps.append(comp)
    return comps


def analyse(pi, W):
    n = sum(1 for b in pi if b == 0)
    cpps = C.cpp_enumerate(list(pi), W); S = set(cpps)
    bc = basic_char(n, W)
    depth0 = set(s for s in cpps if C.depth_of(s, pi) == 0)
    # find a validated convention
    rng = range(-2, 3)
    chosen = None
    for a, b, g, e in itertools.product(rng, rng, rng, rng):
        params = (a, b, g, e)
        if not V2.ef_ok(pi, n, params, cpps, S):
            continue
        comp = V2.vacuum_component(pi, n, params, S)
        ch = Counter(sum(sum(p) for p in s) for s in comp)
        if [ch.get(w, 0) for w in range(W + 1)] == bc:
            chosen = params; break
    print(f"profile {pi}  (n={n}, sl_{n}-hat)  W={W}")
    if chosen is None:
        print("  no validated convention found in family"); return
    params = chosen
    comps = components(pi, n, params, S)
    sources = [s for s in cpps if all(V2.e_op(s, pi, n, i, params) is None for i in range(n))]
    # every component ~ B(Lambda_0)?
    ok_all = True
    for comp in comps:
        w0 = min(sum(sum(p) for p in s) for s in comp)
        ch = Counter(sum(sum(p) for p in s) - w0 for s in comp)
        series = [ch.get(d, 0) for d in range(W + 1 - w0)]
        if series != bc[:len(series)]:
            ok_all = False
    src_by = Counter(sum(sum(p) for p in s) for s in sources)
    src_series = [src_by.get(w, 0) for w in range(W + 1)]
    heis = heisenberg(n, W)
    print(f"  convention {params};  #components={len(comps)}  #sources={len(sources)}")
    print(f"    every component = B(Lambda_0) char:   {ok_all}")
    print(f"    sources by weight:                     {src_series}")
    print(f"    Heisenberg prod 1/(1-q^(nk)):          {heis}")
    print(f"    sources == Heisenberg:                 {src_series == heis}")
    print(f"    sources == depth-0:                    {set(sources) == depth0}")
    print(f"    (#depth-0 = {len(depth0)}, at weights multiples of T={len(pi)})")


def main():
    analyse((1, 0, 0), 11)
    print()
    analyse((1, 0, 0, 0), 12)


if __name__ == "__main__":
    main()
