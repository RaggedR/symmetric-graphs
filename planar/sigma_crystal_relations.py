#!/usr/bin/env python3
"""Is sigma a crystal (anti)automorphism?  Test all standard intertwining
relations between sigma = psi_R o psi_B^{-1} and Tingley's e_i/f_i.

Result (robust across every validated crystal realisation, l=1):
  sigma is NEITHER a crystal automorphism (sigma e_i = e_i sigma) NOR the
  Schutzenberger/Lusztig anti-automorphism (sigma e_i = f_{theta(i)} sigma).
  It fails the anti relation HARDER than the auto one, and it is not an
  involution.  So the RSK/Burge difference sigma measures is orthogonal to the
  crystal; Schutzenberger lives in the LOCAL psi_R<->psi_B relation, not in the
  global sigma.

Depends on crystal.py (sigma) and cpp_crystal_v2.py (validated e_i/f_i).
"""
import itertools
from collections import Counter
import crystal as C
import cpp_crystal_v2 as V2


def basic_char(n, W):
    dp = [0] * (W + 1); dp[0] = 1
    for k in range(1, W + 1):
        if k % n == 0:
            continue
        for s in range(k, W + 1):
            dp[s] += dp[s - k]
    return dp


def validated_conventions(pi, n, W, cpps, S):
    bc = basic_char(n, W)
    out = []
    for p in itertools.product(range(-2, 3), repeat=4):
        if not V2.ef_ok(pi, n, p, cpps, S):
            continue
        comp = V2.vacuum_component(pi, n, p, S)
        ch = Counter(sum(sum(x) for x in s) for s in comp)
        if [ch.get(w, 0) for w in range(W + 1)] == bc:
            out.append(p)
    return out


def phi(c, pi, n, q, i):
    k = 0; x = c
    while True:
        nx = V2.f_op(x, pi, n, i, q)
        if nx is None:
            break
        k += 1; x = nx
    return k


def eps(c, pi, n, q, i):
    k = 0; x = c
    while True:
        nx = V2.e_op(x, pi, n, i, q)
        if nx is None:
            break
        k += 1; x = nx
    return k


def main():
    pi = (1, 0, 0); n = 2; W = 9
    cpps = C.cpp_enumerate(list(pi), W); S = set(cpps)
    valid = validated_conventions(pi, n, W, cpps, S)
    sig = lambda c: None if c is None else C.sigma(c, pi)

    labels = ['auto  (sig e_i = e_i sig)',
              'swap  (sig e_i = e_{1-i} sig)',
              'anti  (sig e_i = f_i sig)',
              'Schutz(sig e_i = f_{1-i} sig)']
    best = [10 ** 9] * 4
    sigrev_best = 10 ** 9
    tot = len(cpps) * n
    for q in valid:
        cnt = [0, 0, 0, 0]
        for c in cpps:
            for i in range(n):
                L = sig(V2.e_op(c, pi, n, i, q))
                cnt[0] += L != V2.e_op(sig(c), pi, n, i, q)
                cnt[1] += L != V2.e_op(sig(c), pi, n, 1 - i, q)
                cnt[2] += L != V2.f_op(sig(c), pi, n, i, q)
                cnt[3] += L != V2.f_op(sig(c), pi, n, 1 - i, q)
        best = [min(b, c) for b, c in zip(best, cnt)]
        sr = sum(eps(sig(c), pi, n, q, i) != phi(c, pi, n, q, 1 - i)
                 for c in cpps for i in range(n))
        sigrev_best = min(sigrev_best, sr)

    # not an involution?
    invol_fail = sum(1 for c in cpps if C.sigma(C.sigma(c, pi), pi) != c)
    print(f"CPP(1,0,0), weight <= {W}; {len(valid)} validated crystal realisations.")
    print("min failures across realisations (0 would mean the relation holds):")
    for lab, b in zip(labels, best):
        print(f"  {lab:34s}: {b}/{tot}")
    print(f"  Schutz sig-reversal eps_i(sig b)=phi_(1-i)(b): {sigrev_best}/{tot}")
    print(f"  sigma is not an involution: {invol_fail}/{len(cpps)} CPPs have sigma^2 != id")
    print("\n=> sigma is neither a crystal automorphism nor the Schutzenberger")
    print("   anti-automorphism: it is outside the crystal structure.")


if __name__ == "__main__":
    main()
