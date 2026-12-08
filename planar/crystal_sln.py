#!/usr/bin/env python3
"""
Misra-Miwa crystal on partitions for affine sl_N (the level-1 Fock space crystal).
Textbook, erratum-free -- the clean foundation for testing whether sigma
(crystal.py) is an sl_N-hat crystal automorphism, sidestepping Tingley's
errata'd Section 4.2.

Everything here is VERIFIED before use:
  - the signature convention (sort direction / which end f_i picks) is chosen by
    brute force so that e_i o f_i = id wherever defined;
  - the connected component of the empty partition is checked to have the known
    sl_2 basic-representation character (partitions into distinct... odd parts).
"""

from itertools import product as iprod


def residue(r, c, N):
    return (c - r) % N


def addable_cells(lam):
    """1-indexed (r,c) where a box may be added to partition lam."""
    lam = list(lam)
    cells = []
    for r in range(1, len(lam) + 2):
        cur = lam[r - 1] if r - 1 < len(lam) else 0
        above = lam[r - 2] if r >= 2 else None
        if above is None or above > cur:
            cells.append((r, cur + 1))
    return cells


def removable_cells(lam):
    lam = list(lam)
    cells = []
    for r in range(1, len(lam) + 1):
        cur = lam[r - 1]
        below = lam[r] if r < len(lam) else 0
        if cur > below:
            cells.append((r, cur))
    return cells


def add_box(lam, r, c):
    lam = list(lam)
    if r - 1 == len(lam):
        lam.append(1)
    else:
        lam[r - 1] += 1
    return tuple(lam)


def rem_box(lam, r, c):
    lam = list(lam)
    lam[r - 1] -= 1
    while lam and lam[-1] == 0:
        lam.pop()
    return tuple(lam)


def _signature(lam, N, i, descending):
    """Return the i-cells as (content, kind, r, c), sorted; kind 'A'/'R'."""
    cells = []
    for (r, c) in addable_cells(lam):
        if residue(r, c, N) == i:
            cells.append((c - r, 'A', r, c))
    for (r, c) in removable_cells(lam):
        if residue(r, c, N) == i:
            cells.append((c - r, 'R', r, c))
    cells.sort(key=lambda t: t[0], reverse=descending)
    return cells


def _reduce(cells):
    """Cancel matched A-before-R pairs (bracket matching); return reduced list."""
    stack = []
    for cell in cells:
        if cell[1] == 'R' and stack and stack[-1][1] == 'A':
            stack.pop()
        else:
            stack.append(cell)
    return stack


def f_crystal(lam, N, i, descending):
    red = _reduce(_signature(lam, N, i, descending))
    adds = [c for c in red if c[1] == 'A']
    if not adds:
        return None
    _, _, r, c = adds[0]                 # first remaining A
    return add_box(lam, r, c)


def e_crystal(lam, N, i, descending):
    red = _reduce(_signature(lam, N, i, descending))
    rems = [c for c in red if c[1] == 'R']
    if not rems:
        return None
    _, _, r, c = rems[-1]                 # last remaining R
    return rem_box(lam, r, c)


def all_partitions(maxn):
    out = [()]
    def gen(n, mx, cur):
        for p in range(min(n, mx), 0, -1):
            cur.append(p)
            out.append(tuple(cur))
            gen(n - p, p, cur)
            cur.pop()
    gen(maxn, maxn, [])
    # dedup + keep size<=maxn
    return sorted(set(t for t in out if sum(t) <= maxn), key=lambda t: (sum(t), t))


def component_of_empty(N, maxn, descending):
    """BFS the connected component of () under e_i, f_i (i in 0..N-1)."""
    seen = {()}
    frontier = [()]
    while frontier:
        nxt = []
        for b in frontier:
            for i in range(N):
                for op in (f_crystal, e_crystal):
                    nb = op(b, N, i, descending)
                    if nb is not None and sum(nb) <= maxn and nb not in seen:
                        seen.add(nb); nxt.append(nb)
        frontier = nxt
    return seen


def verify_convention(N, maxn):
    """Find the (descending) convention making e,f mutually inverse; return it."""
    good = []
    for descending in (True, False):
        ok = True
        for lam in all_partitions(maxn):
            for i in range(N):
                lf = f_crystal(lam, N, i, descending)
                if lf is not None and sum(lf) <= maxn:
                    if e_crystal(lf, N, i, descending) != lam:
                        ok = False
                le = e_crystal(lam, N, i, descending)
                if le is not None:
                    if f_crystal(le, N, i, descending) != lam:
                        ok = False
        if ok:
            good.append(descending)
    return good


def main():
    print("=" * 66)
    print("Misra-Miwa sl_N crystal: pin the convention, verify the character")
    print("=" * 66)
    for N in (2, 3):
        good = verify_convention(N, 9)
        print(f"  N={N}: conventions with e o f = id (desc flags): {good}")

    # sl_2 character check: component of () vs partitions into odd parts
    import sys

    def p_odd(n):
        # partitions of n into odd parts
        dp = [0] * (n + 1); dp[0] = 1
        for part in range(1, n + 1, 2):
            for s in range(part, n + 1):
                dp[s] += dp[s - part]
        return dp

    desc = verify_convention(2, 11)[0]
    comp = component_of_empty(2, 11, desc)
    from collections import Counter
    bydeg = Counter(sum(b) for b in comp)
    odd = p_odd(11)
    series_comp = [bydeg.get(d, 0) for d in range(12)]
    print(f"\n  sl_2, component of () by degree: {series_comp}")
    print(f"  partitions into odd parts:       {odd}")
    print(f"  MATCH (basic rep B(Lambda_0) character): {series_comp == odd}")


if __name__ == "__main__":
    main()
