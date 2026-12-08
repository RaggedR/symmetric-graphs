#!/usr/bin/env python3
"""Empirical grounding for the hw = depth-0 check, l=1 case.

Enumerate CPP(pi) for pi with a single up-step (l=1), look at:
  - generating function by Robin's weight sum_k |seq[k]|
  - the depth-0 CPPs (gamma,...,gamma) and their gamma
  - the diagonal-slice structure, toward the CPP <-> charged-partition bijection
"""
from collections import Counter
import crystal as C


def gf(pi, W):
    cpps = C.cpp_enumerate(list(pi), W)
    by = Counter(sum(sum(p) for p in c) for c in cpps)
    return cpps, [by.get(w, 0) for w in range(W + 1)]


def main():
    for pi in [(1, 0, 0), (1, 0), (1, 0, 0, 0)]:
        W = 9
        cpps, series = gf(pi, W)
        n = sum(1 for b in pi if b == 0)
        ell = sum(1 for b in pi if b == 1)
        print("=" * 70)
        print(f"pi={pi}  T={len(pi)}  n(#0,down)={n}  ell(#1,up)={ell}  |CPP|<= {W} = {len(cpps)}")
        print(f"  gen fn by weight sum_k|seq[k]|: {series}")
        # depth-0 CPPs
        d0 = [c for c in cpps if C.depth_of(c, pi) == 0]
        print(f"  depth-0 count (<=wt {W}): {len(d0)}")
        # they should all be constant (gamma,...,gamma)
        allconst = all(len(set(c)) == 1 for c in d0)
        print(f"  all depth-0 are constant (gamma,..,gamma): {allconst}")
        gammas = sorted(set(c[0] for c in d0), key=lambda g: (sum(g), g))
        print(f"  gammas (<=wt {W} => |gamma|<= {W//len(pi)}): {gammas}")
        d0_by = Counter(sum(sum(p) for p in c) for c in d0)
        print(f"  depth-0 gen fn by weight: {[d0_by.get(w,0) for w in range(W+1)]}")


if __name__ == "__main__":
    main()
