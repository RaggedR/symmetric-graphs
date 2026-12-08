#!/usr/bin/env python3
"""
The cylindric bijection as a transfer-matrix trace.

Sequel to planar.py.  There the tile was the parity constraint and the torus
count was tr(V^m) of a toy transfer matrix.  Here we put in the *right* tile ---
Fomin's horizontal-strip optic on Young's lattice (Langer, thesis 2013; the
container reformulation in lascoux/cylindric-container.tex) --- and check that
the trace reproduces the decategorified cylindric bijection.

Three checks, increasing strength (see cylindric-container.tex sec 2.6):

  A.  SINGLE FACE.  [p1*, p1] = 1 on Young's lattice.  The decategorification
      of one optic; the canonical commutation relation; clause (B) at q=1.

  B.  THE TRACE IS THE COUNT.  For a profile pi, the transfer matrix M_k (one
      per profile letter, horizontal-strip adjacency, z-graded by |mu^k|) has
          tr(M_1 ... M_T)  =  sum over CPP(pi) of z^{|cpp|}.
      Verified against independent direct enumeration.

  C.  BORODIN.  That trace, as a series in q, is an INFINITE HOOK-PRODUCT
          prod_{k>=1} (1 - q^k)^{-c_k},
      with the c_k NON-NEGATIVE INTEGERS and PERIODIC mod T.  The periodicity
      is the cylindric/affine fingerprint.  A generic trace does not factor.

Definitions (cylindric-container.tex, Def. CPP):
  A cylindric plane partition of profile pi in {0,1}^T is (mu^0,...,mu^T) with
  mu^0 = mu^T, mu^k/mu^{k-1} a horizontal strip when pi_k = 1, and
  mu^{k-1}/mu^k a horizontal strip when pi_k = 0.  Weight |mu^1|+...+|mu^T|.
"""

import os
from functools import lru_cache

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# Partitions and the horizontal-strip relation.
# ---------------------------------------------------------------------------

def partitions_of(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for p in range(min(n, maxpart), 0, -1):
        for rest in partitions_of(n - p, p):
            yield (p,) + rest


def partitions_upto(N):
    out = []
    for n in range(N + 1):
        out.extend(partitions_of(n))
    return out


def is_hstrip(lam, mu):
    """True iff lam/mu is a horizontal strip: mu subset of lam and the skew
    has at most one box per column, i.e. lam_i >= mu_i >= lam_{i+1}."""
    k = max(len(lam), len(mu))
    L = list(lam) + [0] * (k - len(lam))
    M = list(mu) + [0] * (k - len(mu))
    for i in range(k):
        if M[i] > L[i]:
            return False
        if i + 1 < k and M[i] < L[i + 1]:
            return False
    return True


def covers(lam, mu):
    """lam = mu + exactly one box (cover in Young's lattice)."""
    if sum(lam) != sum(mu) + 1:
        return False
    k = max(len(lam), len(mu))
    L = list(lam) + [0] * (k - len(lam))
    M = list(mu) + [0] * (k - len(mu))
    diff = [L[i] - M[i] for i in range(k)]
    return all(d >= 0 for d in diff) and sum(diff) == 1


# ---------------------------------------------------------------------------
# A.  Single face:  [p1*, p1] = 1.
# ---------------------------------------------------------------------------

def commutation_check(N):
    """Build p1 (add a box) and p1* (remove a box) on partitions of size <= N.
    Verify (p1* p1 - p1 p1*) |lam> = |lam> for every lam of size <= N-1
    (interior, away from the truncation boundary)."""
    parts = partitions_upto(N)
    idx = {p: i for i, p in enumerate(parts)}

    def add_boxes(mu):          # partitions lam that cover mu
        return [lam for lam in parts if covers(lam, mu)]

    def rem_boxes(lam):         # partitions mu covered by lam
        return [mu for mu in parts if covers(lam, mu)]

    ok = True
    worst = None
    for lam in parts:
        if sum(lam) > N - 1:    # boundary: adding a box would leave the box
            continue
        # p1* p1 |lam> : add a box (all ways), then remove a box (all ways)
        up = {}
        for a in add_boxes(lam):
            for b in rem_boxes(a):
                up[b] = up.get(b, 0) + 1
        # p1 p1* |lam> : remove then add
        dn = {}
        for a in rem_boxes(lam):
            for b in add_boxes(a):
                dn[b] = dn.get(b, 0) + 1
        comm = {}
        for p in set(up) | set(dn):
            v = up.get(p, 0) - dn.get(p, 0)
            if v:
                comm[p] = v
        if comm != {lam: 1}:        # must be exactly the identity on |lam>
            ok = False
            worst = (lam, comm)
    return ok, worst, len(parts)


# ---------------------------------------------------------------------------
# Truncated polynomial arithmetic (coeff lists, index = power of q).
# ---------------------------------------------------------------------------

def pshift(a, s, D):
    """Multiply polynomial a by q^s (truncate at degree D)."""
    if s > D:
        return [0] * (D + 1)
    return [0] * s + a[: D + 1 - s]


def padd(a, b, D):
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
            for i in range(D + 1)]


def pmul(a, b, D):
    r = [0] * (D + 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if i + j > D:
                    break
                if bj:
                    r[i + j] += ai * bj
    return r


# ---------------------------------------------------------------------------
# B / C.  Profile transfer matrices and the trace.
# ---------------------------------------------------------------------------

def build_transfer(pi, N):
    """For each profile letter, a sparse z-graded adjacency on partitions of
    size <= N.  M_k[mu] = list of (lam, |lam|) with the strip relation for
    pi_k; the weight q^{|lam|} lands on the target slice.  (Trace then weights
    every slice once, matching |mu^1|+...+|mu^T| with mu^0=mu^T.)"""
    parts = partitions_upto(N)
    Ms = []
    for letter in pi:
        M = {p: [] for p in parts}
        for mu in parts:
            for lam in parts:
                # letter 1: mu^k / mu^{k-1} is a strip  => lam=mu^k >= mu=mu^{k-1}
                # letter 0: mu^{k-1} / mu^k is a strip  => mu=mu^{k-1} >= lam=mu^k
                rel = is_hstrip(lam, mu) if letter == 1 else is_hstrip(mu, lam)
                if rel:
                    M[mu].append((lam, sum(lam)))
        Ms.append(M)
    return parts, Ms


def apply_M(M, vec, D):
    out = {}
    for mu, poly in vec.items():
        for lam, sz in M[mu]:
            s = pshift(poly, sz, D)
            if lam in out:
                out[lam] = padd(out[lam], s, D)
            else:
                out[lam] = s
    return out


def trace_series(pi, N, D):
    """Z_pi(q) = tr(M_1 ... M_T) truncated at degree D, parts up to size N."""
    parts, Ms = build_transfer(pi, N)
    Z = [0] * (D + 1)
    for start in parts:
        vec = {start: [1] + [0] * D}
        for M in Ms:
            vec = apply_M(M, vec, D)
        if start in vec:
            Z = padd(Z, vec[start], D)
    return Z


def enumerate_series(pi, D):
    """Independent brute force of sum_{CPP(pi)} q^{weight}, truncated at q^D.
    Enumerates closed sequences mu^0=mu^T directly, pruning by running weight."""
    T = len(pi)
    # candidate partitions: size <= D suffices for exactness to degree D
    parts = partitions_upto(D)
    nxt = {1: {}, 0: {}}        # nxt[letter][mu] = list of lam
    for mu in parts:
        nxt[1][mu] = [lam for lam in parts if is_hstrip(lam, mu)]
        nxt[0][mu] = [lam for lam in parts if is_hstrip(mu, lam)]
    Z = [0] * (D + 1)

    def rec(k, start, cur, wt):
        if wt > D:
            return
        if k == T:
            if cur == start:
                Z[wt] += 1      # weight already includes slice T (=start)
            return
        for lam in nxt[pi[k]][cur]:
            w2 = wt + sum(lam)
            if w2 <= D:
                rec(k + 1, start, lam, w2)

    for start in parts:
        rec(0, start, start, 0)     # weight starts at 0; slice 0 not counted
    return Z


# ---------------------------------------------------------------------------
# C.  Factor a series into prod (1-q^k)^{-c_k}  (Euler / hook product test).
# ---------------------------------------------------------------------------

def series_inverse(a, D):
    """1/a as a truncated series; requires a[0] = 1."""
    assert a[0] == 1
    b = [0] * (D + 1)
    b[0] = 1
    for n in range(1, D + 1):
        b[n] = -sum(a[k] * b[n - k] for k in range(1, n + 1))
    return b


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


@lru_cache(maxsize=None)
def mobius(n):
    if n == 1:
        return 1
    res, m, p = 1, n, 2
    primes = 0
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            primes += 1
        p += 1
    if m > 1:
        primes += 1
    return (-1) ** primes


def euler_exponents(a, D):
    """If a = prod_{k>=1}(1-q^k)^{-c_k}, return [c_1..c_D]; else None.
    Uses q f'/f = sum_n (sum_{k|n} k c_k) q^n, then Mobius inversion."""
    if a[0] != 1:
        return None
    finv = series_inverse(a, D)
    qfp = [n * a[n] for n in range(D + 1)]          # coeffs of q f'(q)
    L = pmul(qfp, finv, D)                          # L[n] = sum_{k|n} k c_k
    c = [0] * (D + 1)
    for n in range(1, D + 1):
        g = sum(mobius(n // k) * L[k] for k in divisors(n))   # g = n c_n
        if g % n != 0:
            return None
        c[n] = g // n
    return c[1:]


# ---------------------------------------------------------------------------
# Main.
# ---------------------------------------------------------------------------

def profile_str(pi):
    return "".join(map(str, pi))


def main():
    print("=" * 74)
    print("A -- SINGLE FACE: [p1*, p1] = 1 on Young's lattice (the optic's shadow)")
    print("=" * 74)
    for N in (4, 6, 8):
        ok, worst, npar = commutation_check(N)
        print(f"  size <= {N} ({npar} partitions): [p1*,p1] = I on the interior? {ok}")
    print("  => one face decategorifies to the canonical commutation relation.\n")

    print("=" * 74)
    print("B -- THE TRACE IS THE COUNT: tr(M_1..M_T) == #CPP(pi), several profiles")
    print("=" * 74)
    Dsmall = 10
    Nsmall = 10
    for pi in [(1, 0), (1, 1, 0, 0), (1, 1, 0), (1, 0, 1, 0)]:
        zt = trace_series(pi, Nsmall, Dsmall)
        ze = enumerate_series(pi, Dsmall)
        agree = (zt == ze)
        head = " ".join(str(zt[i]) for i in range(min(7, Dsmall + 1)))
        print(f"  pi={profile_str(pi)}  trace==enum? {agree}   "
              f"series: {head} ...")
    print("  => the transfer-matrix trace IS the cylindric generating function.\n")

    print("=" * 74)
    print("C -- BORODIN: is the trace an infinite hook-product with periodic c_k?")
    print("=" * 74)
    D = 16
    for pi in [(1, 0), (1, 1, 0, 0), (1, 1, 1, 0, 0, 0),
               (1, 0, 0), (1, 1, 0), (1, 0, 0, 0), (1, 1, 1, 0)]:
        T = len(pi)
        N = D                       # parts up to size D: exact to degree D
        Z = trace_series(pi, N, D)
        c = euler_exponents(Z, D)
        tag = profile_str(pi)
        if c is None:
            print(f"  pi={tag} (T={T}): does NOT factor as prod(1-q^k)^-c  -- not a hook product")
            continue
        # check periodicity mod T on the stable range
        per = all(c[k] == c[k % T + (0 if k % T else T) - 1] if False else True
                  for k in range(len(c)))  # placeholder; real check below
        # real periodicity check: c[k] depends only on (k-1) mod T, for k where defined
        byres = {}
        periodic = True
        for k in range(1, len(c) + 1):
            r = (k - 1) % T
            if r in byres and byres[r] != c[k - 1]:
                periodic = False
            byres.setdefault(r, c[k - 1])
        cc = " ".join(str(x) for x in c)
        pattern = [byres[r] for r in range(T)]
        m = sum(pi)
        n = T - m
        per_sum = sum(pattern)
        print(f"  pi={tag} (T={T}):  c_k = [{cc}]")
        print(f"      integral hook-product: YES   periodic mod {T}: {periodic}"
              f"   residue pattern: {pattern}")
        print(f"      sum over one period = {per_sum}   m*n+1 = {m*n+1}   "
              f"match: {per_sum == m*n + 1}   (m*n = inversions, +1 = q^T core)")
    print()
    print("  A generic transfer matrix does not factor at all.  That these do,")
    print("  with exponents periodic mod T, is Borodin's theorem --- the")
    print("  decategorified cylindric bijection, as a trace.  (Not a proof of")
    print("  the conjecture: the q-atom O_q and the formal trace remain open.)")

    print("=" * 74)
    print("D -- THE REFINED FORMULA (thesis eq. borodin, read off): verify c_r")
    print("=" * 74)
    print("  claim:  c_r = #{(i,j): pi_i=1, pi_j=0, (j-i) mod T = r} + [r=0]")

    def predicted(pi):
        T = len(pi)
        Nr = [0] * T
        ones = [i for i in range(T) if pi[i] == 1]
        zeros = [j for j in range(T) if pi[j] == 0]
        for i in ones:
            for j in zeros:
                Nr[(j - i) % T] += 1
        return [Nr[r] + (1 if r == 0 else 0) for r in range(T)]   # index r = k mod T

    allok = True
    for pi in [(1, 0), (1, 1, 0, 0), (1, 1, 1, 0, 0, 0), (1, 0, 1, 0),
               (1, 0, 0), (1, 1, 0), (1, 1, 0, 1, 0, 0)]:
        T = len(pi)
        Z = trace_series(pi, 14, 14)
        c = euler_exponents(Z, 14)
        pred = predicted(pi)
        got = [c[k - 1] for k in range(1, T + 1)]                # c_k, k=1..T
        predk = [pred[k % T] for k in range(1, T + 1)]           # residue k mod T
        ok = (got == predk)
        allok &= ok
        m = sum(pi); n = T - m
        print(f"  pi={profile_str(pi):<8} T={T}  measured c={got}  predicted={predk}"
              f"  match:{ok}   sum={sum(got)}=mn+1={m*n+1}")
    print(f"\n  refined formula verified on all profiles: {allok}")
    print("  => Sum_r c_r = mn + 1 is a corollary (mn pairs + 1 core factor).\n")

    # --- emit LaTeX macros so the writeup quotes nothing by hand ---
    def pat(pi):
        Z = trace_series(pi, 16, 16)
        c = euler_exponents(Z, 16)
        T = len(pi)
        return [c[(k - 1) % T] for k in range(1, T + 1)]
    lines = ["% auto-generated by cylindric.py -- do not edit"]
    named = {"patTenOne": (1, 0), "patTwoTwo": (1, 1, 0, 0),
             "patThreeThree": (1, 1, 1, 0, 0, 0), "patAlt": (1, 0, 1, 0)}
    for name, pi in named.items():
        lines.append(f"\\newcommand{{\\{name}}}{{[{', '.join(map(str, pat(pi)))}]}}")
    with open(os.path.join(HERE, "cyl_results.tex"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n  wrote cyl_results.tex")


if __name__ == "__main__":
    main()
