"""
analysis_S_cycles.py -- identify S = psi_R^{-1} o psi_B for profile pi=(1,0).

For pi=(1,0) the ALCD domain is maximally clean: a single profile inversion
(i,j)=(1,2), so an ALCD element is (gamma; m_0, m_1, m_2, ...) -- a floor
partition plus one label per depth k (hook length 2k+1).  Its CANONICAL CONTENT
PARTITION is
    even parts {2*gamma_i}   U   odd parts { (2k+1) with multiplicity m_k }.
content : ALCD(1,0)_n  ->  P(n)  is a BIJECTION (even parts <-> gamma by halving,
odd parts <-> the labels), and |ALCD(1,0)_n| = p(n) = |P(n)|.  So S induces a
genuine permutation of P(n), and its cycle type is coordinate-independent.

RESULT (the point of this file):  S is NOT a bounded-order map.  Its order on the
weight-n fibre grows rapidly (n=5:4, 7:30, 10:168, 14:1288980) with prime cycle
lengths (a 31-cycle already at n=14).  No involution (evacuation, Schuetzenberger)
and no promotion on a single <=n-box tableau can produce a prime 31-orbit on
weight-14 elements.  This FALSIFIES the handover's leading hypothesis that S is a
one-sided Schuetzenberger/promotion map, and strengthens "sigma is not the
Schuetzenberger involution" to "sigma is not any bounded-order combinatorial map."

Run from planar/:  python analysis_S_cycles.py
"""
import math
from collections import Counter, defaultdict
from crystal import cpp_enumerate, peel, burge_D, rsk_optic_D, canon_alcd

PI = [1, 0]


def content(sweeps, gamma):
    parts = [2 * g for g in gamma]
    for k, layer in enumerate(sweeps):
        m = layer[0][1] if layer else 0
        parts += [2 * k + 1] * m
    return tuple(sorted(parts, reverse=True))


def build_S(maxwt):
    cpps = cpp_enumerate(PI, maxwt)
    S = {}
    for c in cpps:
        gB, sB = peel(c, PI, burge_D)
        gR, sR = peel(c, PI, rsk_optic_D)
        S[content(sB, gB)] = content(sR, gR)
    byn = defaultdict(dict)
    for d, im in S.items():
        byn[sum(d)][d] = im
    return byn


def cycle_type(perm):
    seen, cyc = set(), []
    for p in perm:
        if p in seen:
            continue
        L, x = 0, p
        while x not in seen:
            seen.add(x)
            x = perm[x]
            L += 1
        cyc.append(L)
    return Counter(cyc)


def order_of(ct):
    o = 1
    for L in ct:
        o = o * L // math.gcd(o, L)
    return o


def S_fibers_general(pi, W):
    """S on a general profile, grouped by CPP weight (no content bijection needed:
    cycle type is intrinsic to the permutation of the ALCD set)."""
    cpps = cpp_enumerate(list(pi), W)
    S, wt = {}, {}
    for c in cpps:
        d = canon_alcd(*peel(c, list(pi), burge_D))
        Sd = canon_alcd(*peel(c, list(pi), rsk_optic_D))
        S[d] = Sd
        wt[d] = sum(sum(p) for p in c)
    byn = defaultdict(dict)
    for d in S:
        byn[wt[d]][d] = S[d]
    return byn


if __name__ == "__main__":
    MAX = 24
    byn = build_S(MAX)
    print("pi=(1,0):  S as a permutation of P(n) (via even/odd content)\n")
    print(" n  |P(n)|  order        #fixed  cycle-type")
    print(" -  -----   -----        ------  ----------")
    for n in range(1, 16):
        perm = byn[n]
        ct = cycle_type(perm)
        print(f"{n:2d}  {len(perm):5d}   {order_of(ct):>10}    {ct.get(1,0):4d}   "
              f"{dict(sorted(ct.items()))}")

    print("\n  Fix(S) on P(2k): two provable infinite families + irregular sporadics")
    print("  (even-part partitions = depth-0; {1^n}; 5.2.1^a) :")
    for n in range(8, 25, 2):
        fx = [p for p in byn.get(n, {}) if byn[n][p] == p]
        spor = sorted((p for p in fx if any(x % 2 for x in p) and p != (1,) * n),
                      reverse=True)
        print(f"   n={n:2d} #fix={len(fx):3d}  sporadic(non-1^n): "
              + "  ".join(".".join(map(str, p)) for p in spor))
    print("   [the conjecture #fix=p(k)+ceil(k/3) matched k<=9 but is FALSE from k=10]")

    print("\n  Unbounded order is NOT special to pi=(1,0) -- other profiles:")
    for pi, W in [((1, 1, 0, 0), 16), ((1, 0, 1, 0), 16), ((1, 1, 1, 0, 0, 0), 16)]:
        fib = S_fibers_general(pi, W)
        hi = max(fib)
        ct = cycle_type(fib[hi])
        tag = "".join(map(str, pi))
        print(f"   pi={tag:<7} wt={hi}: |fiber|={len(fib[hi]):4d} "
              f"order={order_of(ct):>10} maxcyc={max(ct)}")

    print("\n  => S has UNBOUNDED order (prime cycle lengths appear), for every")
    print("     profile: not an involution, not evacuation, not a small-order")
    print("     promotion.  The q=1 shadow is large-order; the clean map (if any)")
    print("     lives at generic q (the affine-Hecke / LLT level).")
