#!/usr/bin/env python3
"""Misra-Miwa Fock-space highest-weight partitions, graded by size.

A partition mu is a highest-weight element of the sl_N-hat Fock crystal iff
e_i(mu) = None for all i in 0..N-1.  Count them by |mu| and compare to the
depth-0 CPP counts (which sit at weight T*d with count p(d)).
"""
from collections import Counter
import crystal_sln as MM


def hw_partitions(N, maxn, desc):
    hw = []
    for mu in MM.all_partitions(maxn):
        if all(MM.e_crystal(mu, N, i, desc) is None for i in range(N)):
            hw.append(mu)
    return hw


def p(n):
    dp = [0] * (n + 1); dp[0] = 1
    for part in range(1, n + 1):
        for s in range(part, n + 1):
            dp[s] += dp[s - part]
    return dp


def main():
    maxn = 15
    for N in (2, 3, 4):
        desc = MM.verify_convention(N, min(maxn, 10))[0]
        hw = hw_partitions(N, maxn, desc)
        by = Counter(sum(mu) for mu in hw)
        series = [by.get(w, 0) for w in range(maxn + 1)]
        print(f"N={N}: hw-partition count by size: {series}")
        # compare to p(d) placed at multiples of N+1 (=T for the single-up profile)
        T = N + 1
        pd = p(maxn // T + 1)
        pred = [pd[w // T] if w % T == 0 else 0 for w in range(maxn + 1)]
        print(f"      p(d) at multiples of T={T}:    {pred}")
        print(f"      MATCH: {series == pred}")
        print(f"      hw partitions (size<=9): {[m for m in hw if sum(m)<=9]}")


if __name__ == "__main__":
    main()
