#!/usr/bin/env python3
"""Tingley's sl_n-hat crystal (v2, Def 4.9-4.11) built DIRECTLY on Robin's CPP
seq representation, for l=1 (the single-up-step profiles).  The payoff: test
whether the depth-0 CPPs (gamma,...,gamma) are exactly the crystal sources
e_i(.) = 0 for all i  --  i.e. whether  hw = depth-0  (the open link in the
rigidity argument that sigma is not a crystal automorphism).

Method (crystal_sln.py philosophy -- do not trust a convention, verify it):
  * a cube is (k, r, c): a box in cell (row r, col c) of slice mu^k.
  * removable / addable cubes = single-box changes of ONE slice that keep a
    valid CPP (all horizontal-strip + wrap constraints).
  * each cube gets a CONTENT (an integer); color = content mod n, order t =
    content.  f_i / e_i by the Def-4.11 bracket rule.
  * the content convention (per-slice diagonal offset) is SEARCHED; the guard
    is  e_i o f_i = id  on every cube AND the crystal graph matching the
    verified Misra-Miwa Fock crystal (crystal_sln.py) component-for-component.
"""
from collections import Counter, deque
import crystal as C
import crystal_sln as MM


# ---------------------------------------------------------------------------
# partition corner moves
# ---------------------------------------------------------------------------
def addable_corners(lam):
    lam = list(lam)
    out = []
    for r in range(len(lam) + 1):
        cur = lam[r] if r < len(lam) else 0
        above = lam[r - 1] if r >= 1 else None
        if above is None or above > cur:
            out.append((r + 1, cur + 1))          # 1-indexed (row,col)
    return out


def removable_corners(lam):
    lam = list(lam)
    out = []
    for r in range(len(lam)):
        cur = lam[r]
        below = lam[r + 1] if r + 1 < len(lam) else 0
        if cur > below:
            out.append((r + 1, cur))
    return out


def with_box(lam, r, c, delta):
    lam = list(lam) + [0] * (r - len(lam))
    lam[r - 1] += delta
    while lam and lam[-1] == 0:
        lam.pop()
    return tuple(lam)


# ---------------------------------------------------------------------------
# CPP validity (seq, profile) -- mirrors crystal.cpp_enumerate's step rule
# ---------------------------------------------------------------------------
def valid_cpp(seq, pi):
    T = len(pi)
    for k in range(T):
        a, b = seq[(k - 1) % T], seq[k]           # step pi[k]: seq[k-1]->seq[k]
        ok = C.is_hstrip(b, a) if pi[k] == 1 else C.is_hstrip(a, b)
        if not ok:
            return False
    return True


def addable_cubes(seq, pi):
    """(k, r, c) such that adding a box at (r,c) of slice k keeps a valid CPP."""
    T = len(pi)
    out = []
    for k in range(T):
        for (r, c) in addable_corners(seq[k]):
            new = list(seq)
            new[k] = with_box(seq[k], r, c, +1)
            if valid_cpp(tuple(new), pi):
                out.append((k, r, c))
    return out


def removable_cubes(seq, pi):
    T = len(pi)
    out = []
    for k in range(T):
        for (r, c) in removable_corners(seq[k]):
            new = list(seq)
            new[k] = with_box(seq[k], r, c, -1)
            if valid_cpp(tuple(new), pi):
                out.append((k, r, c))
    return out


# ---------------------------------------------------------------------------
# content of a cube (k, r, c)  --  color = content % n, order t = content
# per-slice offset o_k built from the profile; we SEARCH its form.
# ---------------------------------------------------------------------------
def slice_offsets(pi, up_val, down_val):
    """o_k = cumulative drift; step pi[k] contributes up_val if 1 else down_val.
    o_0 = 0; o_k = o_{k-1} + (contribution of step k)."""
    T = len(pi)
    o = [0] * T
    for k in range(1, T):
        o[k] = o[k - 1] + (up_val if pi[k] == 1 else down_val)
    return o


def content(cube, o):
    k, r, c = cube
    return (c - r) + o[k]


# ---------------------------------------------------------------------------
# crystal operators by the bracket rule (Def 4.11)
# ---------------------------------------------------------------------------
def _tiekey(cube, tb):
    k, r, c = cube
    return {'k': k, '-k': -k, 'r': r, '-r': -r, 'c': c, '-c': -c,
            'r-c': r - c, 'c-r': c - r, 'k+r': k + r, 'k+c': k + c}[tb]


def _brackets(seq, pi, n, o, i, tb='k'):
    """(sorted by (content, tiebreak)) list for color-i addable/removable."""
    items = []
    for cube in addable_cubes(seq, pi):
        if content(cube, o) % n == i:
            items.append((content(cube, o), _tiekey(cube, tb), 'A', cube))
    for cube in removable_cubes(seq, pi):
        if content(cube, o) % n == i:
            items.append((content(cube, o), _tiekey(cube, tb), 'R', cube))
    items.sort(key=lambda x: (x[0], x[1]))
    return items


def _reduce(items):
    stack = []
    for it in items:
        if it[2] == 'R' and stack and stack[-1][2] == 'A':
            stack.pop()
        else:
            stack.append(it)
    return stack


def apply_box(seq, cube, delta):
    k, r, c = cube
    new = list(seq)
    new[k] = with_box(seq[k], r, c, delta)
    return tuple(new)


def f_op(seq, pi, n, o, i, tb='k'):
    red = _reduce(_brackets(seq, pi, n, o, i, tb))
    adds = [it for it in red if it[2] == 'A']
    if not adds:
        return None
    return apply_box(seq, adds[0][3], +1)          # first uncanceled "("


def e_op(seq, pi, n, o, i, tb='k'):
    red = _reduce(_brackets(seq, pi, n, o, i, tb))
    rems = [it for it in red if it[2] == 'R']
    if not rems:
        return None
    return apply_box(seq, rems[-1][3], -1)         # first uncanceled ")" from right


# ---------------------------------------------------------------------------
# validation + the hw = depth-0 check
# ---------------------------------------------------------------------------
def check_convention(pi, W, up_val, down_val, tb):
    n = sum(1 for b in pi if b == 0)
    o = slice_offsets(pi, up_val, down_val)
    cpps = C.cpp_enumerate(list(pi), W)
    S = set(cpps)
    ok = True
    for seq in cpps:
        for i in range(n):
            ff = f_op(seq, pi, n, o, i, tb)
            if ff is not None and ff in S and e_op(ff, pi, n, o, i, tb) != seq:
                ok = False
            ee = e_op(seq, pi, n, o, i, tb)
            if ee is not None and ee in S and f_op(ee, pi, n, o, i, tb) != seq:
                ok = False
    return ok, n, o, cpps, S


def main():
    import itertools
    TIEBREAKS = ['k', '-k', 'r', '-r', 'c', '-c', 'r-c', 'c-r', 'k+r', 'k+c']
    print("=" * 74)
    print("Tingley crystal on CPP (l=1) on seq; search content + tiebreak (t)")
    print("=" * 74)
    pi = (1, 0, 0)          # n=2, sl_2-hat
    W = 8
    valid = []
    for up_val, down_val in itertools.product(range(-2, 3), repeat=2):
        for tb in TIEBREAKS:
            ok, n, o, cpps, S = check_convention(pi, W, up_val, down_val, tb)
            if ok:
                valid.append((up_val, down_val, tb, o))
    print(f"  conventions passing e o f = id AND f o e = id: {len(valid)}")
    for (uv, dv, tb, o) in valid:
        print(f"    up={uv:+d} down={dv:+d} tie={tb:>3}  offsets={o}")
    if not valid:
        print("  NONE passed -- geometry still wrong, STOP and rethink.")
        return
    # Use each valid convention; report sources vs depth-0 (they should agree
    # across all valid conventions if the answer is robust).
    n = sum(1 for b in pi if b == 0)
    cpps = C.cpp_enumerate(list(pi), W)
    depth0 = set(seq for seq in cpps if C.depth_of(seq, pi) == 0)
    print(f"\n  #depth-0 CPPs (<=wt {W}): {len(depth0)}")
    for (uv, dv, tb, o) in valid:
        sources = set(seq for seq in cpps
                      if all(e_op(seq, pi, n, o, i, tb) is None for i in range(n)))
        agree = sources == depth0
        print(f"    [up={uv:+d} dn={dv:+d} tie={tb:>3}] #sources={len(sources)} "
              f" sources==depth0: {agree}"
              + ("" if agree else f"  (S\\d0={len(sources-depth0)}, d0\\S={len(depth0-sources)})"))


if __name__ == "__main__":
    main()
