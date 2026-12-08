#!/usr/bin/env python3
"""Pin Tingley's crystal on CPP(1,0,0) with the CRYSTAL WEIGHT AXIOM, not just
e o f = id.  For an sl_n-hat crystal,  phi_i(b) - eps_i(b) = <h_i, wt(b)>, with
wt(b) = Lambda - sum_j m_j(b) alpha_j  and  m_j(b) = #cubes of color j.  Via the
affine Cartan matrix this forces, for each i,

    phi_i(b) - eps_i(b) + sum_j A_ij m_j(b)  =  <h_i, Lambda>   (CONSTANT in b).

Any convention whose t-ordering is wrong breaks this constant.  Among the
conventions that DO satisfy it, read off the sources and compare to depth-0.
"""
import itertools
from collections import Counter
import crystal as C
import cpp_crystal as X


def cartan_affine(n):
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][i] = 2
        A[i][(i - 1) % n] -= 1
        A[i][(i + 1) % n] -= 1
    return A                     # for n=2: [[2,-2],[-2,2]]


def color_counts(seq, o, n):
    m = [0] * n
    for k, mu in enumerate(seq):
        for r in range(1, len(mu) + 1):
            for c in range(1, mu[r - 1] + 1):
                m[X.content((k, r, c), o) % n] += 1
    return m


def eps_phi(seq, pi, n, o, tb, i):
    """eps_i = max k: e_i^k != 0 ; phi_i = max k: f_i^k != 0."""
    eps = 0
    b = seq
    while True:
        nb = X.e_op(b, pi, n, o, i, tb)
        if nb is None:
            break
        eps += 1; b = nb
    phi = 0
    b = seq
    while True:
        nb = X.f_op(b, pi, n, o, i, tb)
        if nb is None:
            break
        phi += 1; b = nb
    return eps, phi


def weight_axiom_ok(pi, n, o, tb, cpps):
    A = cartan_affine(n)
    for i in range(n):
        vals = set()
        for seq in cpps:
            eps, phi = eps_phi_inline(seq, pi, n, o, tb, i)
            m = color_counts(seq, o, n)
            lam_hi = (phi - eps) + sum(A[i][j] * m[j] for j in range(n))
            vals.add(lam_hi)
            if len(vals) > 1:
                return False
    return True


def eps_phi_inline(seq, pi, n, o, tb, i):
    eps = 0; b = seq
    while True:
        nb = X.e_op(b, pi, n, o, i, tb)
        if nb is None:
            break
        eps += 1; b = nb
    phi = 0; b = seq
    while True:
        nb = X.f_op(b, pi, n, o, i, tb)
        if nb is None:
            break
        phi += 1; b = nb
    return eps, phi


def main():
    TIEBREAKS = ['k', '-k', 'r', '-r', 'c', '-c', 'r-c', 'c-r', 'k+r', 'k+c']
    pi = (1, 0, 0); n = 2; W = 8
    cpps = C.cpp_enumerate(list(pi), W)
    depth0 = set(s for s in cpps if C.depth_of(s, pi) == 0)
    print("conventions passing e o f=id AND the crystal WEIGHT AXIOM:")
    survivors = []
    for up_val, down_val in itertools.product(range(-2, 3), repeat=2):
        for tb in TIEBREAKS:
            ok, _, o, _, S = X.check_convention(pi, W, up_val, down_val, tb)
            if not ok:
                continue
            if weight_axiom_ok(pi, n, o, tb, cpps):
                survivors.append((up_val, down_val, tb, o))
    for (uv, dv, tb, o) in survivors:
        sources = set(s for s in cpps
                      if all(X.e_op(s, pi, n, o, i, tb) is None for i in range(n)))
        print(f"  up={uv:+d} dn={dv:+d} tie={tb:>3} offs={o}  "
              f"#sources={len(sources)}  sources==depth0: {sources==depth0}")
    print(f"\n  #depth-0 = {len(depth0)}; total survivors = {len(survivors)}")
    if not survivors:
        print("  NONE -- my color/move model does not realise Tingley's crystal.")


if __name__ == "__main__":
    main()
