#!/usr/bin/env python3
"""
2D equations: the free planar language on a four-port tile.

A binary operator  x · y  lives on a line: one coherence law (associativity)
keeps a *row* a·b·c legible.  A four-port tile

        z                       N
    x [ A ] y     i.e.      W [ A ] E
        w                       S

lives on the plane and needs a *two-dimensional* coherence law to keep a
*grid* of tiles legible.  That law is the interchange law.

This script leads with computation.

  Part A  Eckmann-Hilton witness.  Brute-force confirm that two UNTYPED
          unital binary operations satisfying interchange must COINCIDE and
          be commutative.  => an untyped scalar 2D equation collapses to 1D.

  Part B  Typed four-port tiles escape the collapse.  Build the horizontal
          and vertical transfer matrices, verify interchange NUMERICALLY
          (row-first count == column-first count == direct enumeration), and
          measure how fast the planar language grows.

  Part C  Cylindric / toric gluings via trace.  The horizontal gluing is the
          'affine' (cylindric) direction -- the native home of Langer's
          cylindric bijection.

  Part D  Emit TikZ + LaTeX macros so the renderer draws a *real* tiling
          found here, and the PDF quotes numbers this script computed.
"""

from itertools import product
from collections import Counter
import os

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# Part A.  Eckmann-Hilton: untyped 2D collapses.
# ---------------------------------------------------------------------------

def unital_ops(n):
    """All binary ops on range(n) possessing a two-sided unit.

    Yields (unit, op) where op is a dict (a,b) -> c.  The row and column of
    the unit are forced; the (n-1)^2 remaining cells are free.
    """
    elems = range(n)
    for e in elems:
        free = [(a, b) for a in elems for b in elems if a != e and b != e]
        for vals in product(elems, repeat=len(free)):
            op = {}
            for a in elems:
                op[(e, a)] = a
                op[(a, e)] = a
            for cell, v in zip(free, vals):
                op[cell] = v
            yield e, op


def satisfies_interchange(oc, ot, n):
    """(a ot b) oc (c ot d) == (a oc c) ot (b oc d)  for all a,b,c,d."""
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    if oc[(ot[(a, b)], ot[(c, d)])] != ot[(oc[(a, c)], oc[(b, d)])]:
                        return False
    return True


def is_commutative(op, n):
    return all(op[(a, b)] == op[(b, a)] for a in range(n) for b in range(n))


def eckmann_hilton_search(n):
    """Full search over pairs of unital ops; report how many interchange-pairs
    are *distinct* (op_c != op_t).  EH predicts: zero, and all survivors are
    commutative."""
    ops = list(unital_ops(n))
    pairs = distinct = noncommutative = 0
    for _, oc in ops:
        for _, ot in ops:
            if satisfies_interchange(oc, ot, n):
                pairs += 1
                if oc != ot:
                    distinct += 1
                if not is_commutative(oc, n):
                    noncommutative += 1
    return dict(ops=len(ops), interchange_pairs=pairs,
                distinct_pairs=distinct, noncommutative_survivors=noncommutative)


# ---------------------------------------------------------------------------
# Part B.  Typed four-port tiles.  A tile is (W, E, N, S) in colors^4.
# ---------------------------------------------------------------------------

def make_tiles(colors, valid):
    return [(w, e, nc, s)
            for w in colors for e in colors for nc in colors for s in colors
            if valid(w, e, nc, s)]


def valid_rows(tiles, width, cyclic=False):
    """Count horizontal strips of `width` tiles glued east-to-west.

    Returns Counter keyed by (top_word, bottom_word), both tuples of length
    `width`.  cyclic=True also glues the east end of the strip to its west end
    (a strip around a cylinder of circumference `width`).
    """
    rows = Counter()

    def rec(j, first_w, last_e, top, bot):
        if j == width:
            if (not cyclic) or last_e == first_w:
                rows[(top, bot)] += 1
            return
        for (w, e, nc, s) in tiles:
            if j > 0 and w != last_e:
                continue
            rec(j + 1, w if j == 0 else first_w, e, top + (nc,), bot + (s,))

    rec(0, None, None, (), ())
    return rows


def transfer_matrix(rows, colors, width):
    """Square matrix on profiles = colors^width.  M[top][bot] = #rows."""
    profiles = list(product(colors, repeat=width))
    idx = {p: i for i, p in enumerate(profiles)}
    M = [[0] * len(profiles) for _ in profiles]
    for (top, bot), c in rows.items():
        M[idx[top]][idx[bot]] += c
    return M, profiles


def matmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = [[0] * m for _ in range(n)]
    for i in range(n):
        Ai, Ci = A[i], C[i]
        for t in range(k):
            a = Ai[t]
            if a:
                Bt = B[t]
                for j in range(m):
                    Ci[j] += a * Bt[j]
    return C


def matpow(A, p):
    n = len(A)
    R = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    while p:
        if p & 1:
            R = matmul(R, A)
        A = matmul(A, A)
        p >>= 1
    return R


def sumall(A):
    return sum(sum(row) for row in A)


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def transpose_tiles(tiles):
    """Swap the two axes: (W,E,N,S) -> (N,S,W,E).  Columns of the original
    become rows of the transposed tile set -- lets us reuse valid_rows for the
    vertical transfer matrix."""
    return [(nc, s, w, e) for (w, e, nc, s) in tiles]


def count_direct(tiles, m, n):
    """Independent brute force: fill an m x n grid cell by cell."""
    grid = [[None] * n for _ in range(m)]
    cnt = 0

    def ok(i, j, t):
        w, e, nc, s = t
        if j > 0 and grid[i][j - 1][1] != w:
            return False
        if i > 0 and grid[i - 1][j][3] != nc:
            return False
        return True

    def rec(idx):
        nonlocal cnt
        if idx == m * n:
            cnt += 1
            return
        i, j = divmod(idx, n)
        for t in tiles:
            if ok(i, j, t):
                grid[i][j] = t
                rec(idx + 1)
                grid[i][j] = None

    rec(0)
    return cnt


def count_free(tiles, colors, m, n):
    """m x n tilings, open boundary, via horizontal (row) transfer matrix."""
    V, _ = transfer_matrix(valid_rows(tiles, n), colors, n)
    return sumall(matpow(V, m))


def count_free_columns(tiles, colors, m, n):
    """Same count built the other way: vertical (column) transfer matrix.
    Equality with count_free IS the interchange law, numerically."""
    H, _ = transfer_matrix(valid_rows(transpose_tiles(tiles), m), colors, m)
    return sumall(matpow(H, n))


def count_cylinder(tiles, colors, m, n):
    """Horizontal glued (cylinder of circumference n), height m, open top/bottom."""
    Vc, _ = transfer_matrix(valid_rows(tiles, n, cyclic=True), colors, n)
    return sumall(matpow(Vc, m))


def count_torus(tiles, colors, m, n):
    """Both directions glued: trace of the cyclic row transfer matrix."""
    Vc, _ = transfer_matrix(valid_rows(tiles, n, cyclic=True), colors, n)
    return trace(matpow(Vc, m))


def find_tiling(tiles, m, n, seed=12):
    import random
    tiles = list(tiles)
    random.Random(seed).shuffle(tiles)   # deterministic, but avoids the dull fixed point
    grid = [[None] * n for _ in range(m)]

    def ok(i, j, t):
        w, e, nc, s = t
        if j > 0 and grid[i][j - 1][1] != w:
            return False
        if i > 0 and grid[i - 1][j][3] != nc:
            return False
        return True

    def rec(idx):
        if idx == m * n:
            return True
        i, j = divmod(idx, n)
        for t in tiles:
            if ok(i, j, t):
                grid[i][j] = t
                if rec(idx + 1):
                    return True
                grid[i][j] = None
        return False

    return grid if rec(0) else None


# ---------------------------------------------------------------------------
# Part D.  Emit a TikZ fragment for a found tiling + LaTeX result macros.
# ---------------------------------------------------------------------------

def emit_tikz_tiling(grid, path):
    """Draw the grid.  Color 0 = thin grey edge, color 1 = thick accent edge."""
    m, n = len(grid), len(grid[0])
    style = {0: "draw=black!35, line width=0.6pt",
             1: "draw=accent, line width=2.2pt"}
    out = []
    out.append("% auto-generated by planar.py -- do not edit")
    out.append("\\begin{tikzpicture}[scale=1.25]")
    for i in range(m):
        for j in range(n):
            w, e, nc, s = grid[i][j]
            x, y = j, -i
            # four edges of the unit cell (x,y)-(x+1,y-1)
            out.append(f"  \\draw[{style[nc]}] ({x},{y}) -- ({x+1},{y});")      # N
            out.append(f"  \\draw[{style[s]}] ({x},{y-1}) -- ({x+1},{y-1});")    # S
            out.append(f"  \\draw[{style[w]}] ({x},{y}) -- ({x},{y-1});")        # W
            out.append(f"  \\draw[{style[e]}] ({x+1},{y}) -- ({x+1},{y-1});")    # E
            out.append(f"  \\node[circle, fill=black, inner sep=1.1pt] at ({x+0.5},{y-0.5}) {{}};")
    out.append("\\end{tikzpicture}")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def emit_macros(data, path):
    with open(path, "w") as f:
        f.write("% auto-generated by planar.py -- do not edit\n")
        for k, v in data.items():
            f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")


# ---------------------------------------------------------------------------
# Main.
# ---------------------------------------------------------------------------

def main():
    print("=" * 72)
    print("PART A -- Eckmann-Hilton: can an UNTYPED 2D equation stay 2D?")
    print("=" * 72)
    eh = {}
    for n in (1, 2, 3):
        r = eckmann_hilton_search(n)
        eh[n] = r
        print(f"  n={n}: {r['ops']:>4} unital ops | "
              f"{r['interchange_pairs']:>6} interchange-pairs | "
              f"distinct(op_c != op_t): {r['distinct_pairs']} | "
              f"non-commutative survivors: {r['noncommutative_survivors']}")
    verdict = all(eh[n]['distinct_pairs'] == 0 and eh[n]['noncommutative_survivors'] == 0
                  for n in eh)
    print(f"  => every interchange-pair has op_c == op_t and is commutative: {verdict}")
    print("  => untyped scalar 2D collapses to 1D.  Must TYPE the directions.\n")

    print("=" * 72)
    print("PART B -- Typed tiles escape.  Parity tiles: colors {0,1}, W+E+N+S even.")
    print("=" * 72)
    colors = (0, 1)
    parity = make_tiles(colors, lambda w, e, nc, s: (w + e + nc + s) % 2 == 0)
    trivial = make_tiles((0,), lambda *a: True)   # one color = untyped control
    print(f"  parity tile set: {len(parity)} tiles   (untyped control: {len(trivial)} tile)\n")

    print("  m x n   direct    row-TM    col-TM    agree?   (control: untyped)")
    rows_table = []
    checks_ok = True
    for (m, n) in [(2, 2), (2, 3), (3, 2), (3, 3), (2, 4)]:
        d = count_direct(parity, m, n)
        r = count_free(parity, colors, m, n)
        c = count_free_columns(parity, colors, m, n)
        t_ctrl = count_free(trivial, (0,), m, n)
        agree = (d == r == c)
        checks_ok &= agree
        print(f"  {m}x{n}   {d:>7}   {r:>7}   {c:>7}    {str(agree):>5}    {t_ctrl}")
        rows_table.append((m, n, d))
    print(f"\n  interchange holds numerically (row-first == column-first): {checks_ok}")
    print("  untyped control is always 1: the collapse, seen in the tiling language.\n")

    print("=" * 72)
    print("PART B' -- the counts are powers of two.  Predict the exponent.")
    print("=" * 72)
    print("  Parity is a GF(2) constraint, so tilings form an affine 𝔽₂-space;")
    print("  the count is 2^dim.  Conjectured exponents (edges - constraints):")
    print("    plane    m x n : mn + m + n")
    print("    cylinder m x n : n(m+1)          (horizontal glued)")
    print("    torus    m x n : mn + 1          (+1 = one global parity cycle)")
    print()
    print("  shape       size   predicted   actual   match?")
    allmatch = True
    for (m, n) in [(2, 2), (2, 3), (3, 3), (3, 4), (4, 3), (4, 4)]:
        import math
        pl_pred, pl = 2 ** (m * n + m + n), count_free(parity, colors, m, n)
        cy_pred, cy = 2 ** (n * (m + 1)), count_cylinder(parity, colors, m, n)
        to_pred, to = 2 ** (m * n + 1), count_torus(parity, colors, m, n)
        for name, pred, act in [("plane", pl_pred, pl),
                                ("cylinder", cy_pred, cy),
                                ("torus", to_pred, to)]:
            ok = pred == act
            allmatch &= ok
            print(f"  {name:<9} {m}x{n}   2^{act.bit_length()-1:<3}      "
                  f"{act:<8} {str(ok)}")
    print(f"\n  all closed forms confirmed: {allmatch}")
    print("  the torus '+1' is the 1-cycle a plane/cylinder cannot see:")
    print("  Betti-number bookkeeping falling out of a tiling count.\n")

    print("=" * 72)
    print("PART C -- Cylindric (affine) and toric gluings.")
    print("=" * 72)
    print("  width n   open(3 tall)   cylinder(3 tall)   torus(3 tall)")
    cyl_table = []
    for n in (2, 3, 4):
        op = count_free(parity, colors, 3, n)
        cy = count_cylinder(parity, colors, 3, n)
        to = count_torus(parity, colors, 3, n)
        print(f"  n={n}       {op:>8}       {cy:>10}       {to:>8}")
        cyl_table.append((n, op, cy, to))
    print("  horizontal gluing = the cylindric / affine direction.\n")

    print("=" * 72)
    print("PART D -- emit a real tiling + result macros for the renderer")
    print("=" * 72)
    grid = find_tiling(parity, 3, 4)
    emit_tikz_tiling(grid, os.path.join(HERE, "generated_tiling.tex"))
    macros = {
        "ehThreeOps": eh[3]['ops'],
        "ehThreePairs": eh[3]['interchange_pairs'],
        "ehThreeDistinct": eh[3]['distinct_pairs'],
        "ehVerdict": "true" if verdict else "false",
        "parityTiles": len(parity),
        "tilingThreeFour": count_free(parity, colors, 3, 4),
        "cylThree": cyl_table[1][2],
        "torusThree": cyl_table[1][3],
    }
    emit_macros(macros, os.path.join(HERE, "results.tex"))
    print(f"  wrote generated_tiling.tex (a 3x4 parity tiling)")
    print(f"  wrote results.tex ({len(macros)} macros)")
    print("  done.")


if __name__ == "__main__":
    main()
