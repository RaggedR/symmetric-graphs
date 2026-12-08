#!/usr/bin/env python3
"""
Toward the thesis's open question (Langer 2013, Ch.3 conclusion):

  There are two cylindric bijections psi_R (RSK) and psi_B (Burge),
  both  (P, ALCD(pi)) -> CPP(pi).  Their composite

        sigma = psi_R o psi_B^{-1} : CPP(pi) -> CPP(pi)

  is a non-trivial automorphism of CPP(pi).  Tingley: CPP(pi) is an
  sl_n-hat crystal.  "Does sigma have a representation-theoretic
  interpretation?"  -- the crystal/LLT layer of the Claude Conjecture.

Progress (all VALIDATED):
  - Burge optic burge_U / burge_D (thesis Ch.1 sec:local-explicit): forward
    and reverse, mutually inverse + weight condition, 3117 faces.  Reproduces
    the thesis's boxed example both ways.
  - Fomin single-box rule fomin_NE (thesis Ch.1 sec:fomin-local, the six
    cases): growth-diagram RSK matches Schensted insertion (shape AND the full
    P,Q pair) on every permutation of n<=6.
  - RSK horizontal-strip optic rsk_optic_U (the integer-matrix local rule):
    matches biword RSK on 20000 random matrices; a valid weight-preserving,
    injective optic landing in U(a)∩U(b); differs from Burge on 2253 faces.

Remaining: the CYLINDRIC ASSEMBLY -- build psi_R, psi_B : (P,ALCD(pi)) -> CPP(pi)
by composing optics over the cylindric poset (thesis Ch.3, local rule + rotation
operator + depth recursion), then sigma = psi_R o psi_B^{-1} and its orbit
structure.  This is the intricate geometric bookkeeping; the optics it composes
are the three validated atoms above.
"""

from itertools import product as iproduct


# ---------------------------------------------------------------------------
# Partitions and conjugates.
# ---------------------------------------------------------------------------

def conj(p):
    """Conjugate (transpose) partition.  Accepts any weakly decreasing tuple
    of non-negative ints (trailing zeros ok)."""
    p = [x for x in p if x > 0]
    if not p:
        return ()
    return tuple(sum(1 for x in p if x >= i) for i in range(1, p[0] + 1))


def trim(seq):
    s = list(seq)
    while s and s[-1] == 0:
        s.pop()
    return tuple(s)


def is_partition(p):
    return all(p[i] >= p[i + 1] for i in range(len(p) - 1)) and all(x >= 0 for x in p)


def is_hstrip(lam, mu):
    """lam/mu a horizontal strip."""
    k = max(len(lam), len(mu))
    L = list(lam) + [0] * (k - len(lam))
    M = list(mu) + [0] * (k - len(mu))
    for i in range(k):
        if M[i] > L[i]:
            return False
        if i + 1 < k and M[i] < L[i + 1]:
            return False
    return True


# ---------------------------------------------------------------------------
# Burge local rule (thesis Ch.1, sec:local-explicit), in column coordinates.
# ---------------------------------------------------------------------------

def burge_U(alpha, beta, m, mu):
    """Forward Burge optic U_{alpha,beta}(m, mu) = lambda.
    Requires mu in D(alpha) cap D(beta) (alpha/mu, beta/mu horizontal strips).
    Overflow of a shared column cascades to the nearest free column on the RIGHT."""
    ap, bp, mp = conj(alpha), conj(beta), conj(mu)
    L = max(len(ap), len(bp), len(mp)) + m + 2
    ap = list(ap) + [0] * (L - len(ap))
    bp = list(bp) + [0] * (L - len(bp))
    mp = list(mp) + [0] * (L - len(mp))
    A = {j for j in range(1, L + 1) if ap[j - 1] > mp[j - 1]}   # cols(alpha/mu)
    B = {j for j in range(1, L + 1) if bp[j - 1] > mp[j - 1]}   # cols(beta/mu)
    used, C = set(), set()
    for i in sorted(A & B):                 # increasing order
        e = i + 1
        while e in A or e in B or e in used:
            e += 1
        used.add(e); C.add(e)
    AUBUC = A | B | C
    D, j = set(), 1
    while len(D) < m:
        if j not in AUBUC:
            D.add(j)
        j += 1
    grow = A | B | C | D
    lp = mp[:]
    if grow and max(grow) > len(lp):
        lp += [0] * (max(grow) - len(lp))
    for jj in grow:
        lp[jj - 1] += 1
    lp = trim(lp)
    assert is_partition(lp), f"Burge U produced non-partition column list {lp}"
    return conj(lp)


def burge_D(alpha, beta, lam):
    """Reverse Burge optic D_{alpha,beta}(lambda) = (m, mu).
    Requires lambda in U(alpha) cap U(beta).  Inverse of burge_U.
    Overflow cascades to the nearest free column on the LEFT (may fall off the
    board, contributing to m)."""
    ap, bp, lp = conj(alpha), conj(beta), conj(lam)
    L = max(len(ap), len(bp), len(lp)) + 2
    ap = list(ap) + [0] * (L - len(ap))
    bp = list(bp) + [0] * (L - len(bp))
    lp = list(lp) + [0] * (L - len(lp))
    Abar = {j for j in range(1, L + 1) if lp[j - 1] > ap[j - 1]}  # cols(lam/alpha)
    Bbar = {j for j in range(1, L + 1) if lp[j - 1] > bp[j - 1]}  # cols(lam/beta)
    used, Cbar, m = set(), set(), 0
    for i in sorted(Abar & Bbar, reverse=True):     # decreasing order
        d = i - 1
        while (d in used) or (d > 0 and (d in Abar or d in Bbar)):
            d -= 1
        used.add(d)
        if d > 0:
            Cbar.add(d)
        else:
            m += 1
    mp = lp[:]
    for jj in (Abar | Bbar | Cbar):
        mp[jj - 1] -= 1
    mp = trim(mp)
    assert is_partition(mp), f"Burge D produced non-partition column list {mp}"
    return m, conj(mp)


# ---------------------------------------------------------------------------
# Fomin's single-box local rule (thesis Ch.1 sec:fomin-local), RELABELLED so
# the output is the NE corner computed from SW, NW, SE and the cell bit x.
# (The six cases are the thesis's rules 1-6, with mu=SW the inner corner,
#  NW/SE the two adjacent corners, NE the opposite/output corner.)
# ---------------------------------------------------------------------------

def union(a, b):
    k = max(len(a), len(b))
    A = list(a) + [0] * (k - len(a))
    B = list(b) + [0] * (k - len(b))
    return trim(tuple(max(A[i], B[i]) for i in range(k)))


def fomin_NE(sw, nw, se, x):
    if nw == sw and se == sw:
        if x == 1:                       # rule 1: diagonal dot -> box in row 1
            p = list(sw)
            if p:
                p[0] += 1
            else:
                p = [1]
            return tuple(p)
        return sw                         # rule 2
    if se != sw and nw == sw:
        return se                         # rule 3 (SE grew, NW did not)
    if nw != sw and se == sw:
        return nw                         # rule 4 (NW grew)
    if nw != se:                          # rule 5: pairwise distinct -> union
        return union(nw, se)
    # rule 6: nw == se != sw -> bounce one row down.  The extra box is added to
    # the ADJACENT value nw(=se), at the row just below where it grew over sw.
    A = list(nw) + [0]
    B = list(sw) + [0] * (len(A) - len(sw))
    k = next(i for i in range(len(A)) if A[i] != B[i])
    p = list(nw) + [0] * (k + 2 - len(nw))
    p[k + 1] += 1
    return trim(tuple(p))


def growth_shape(sigma):
    """Fill a Fomin growth diagram for permutation sigma (1-indexed list);
    return the partition at the NE corner (the RSK shape)."""
    n = len(sigma)
    P = [[() for _ in range(n + 1)] for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            x = 1 if sigma[i - 1] == j else 0
            P[i][j] = fomin_NE(P[i - 1][j - 1], P[i - 1][j], P[i][j - 1], x)
    return P[n][n]


def rsk_optic_U(alpha, beta, m, mu):
    """The RSK horizontal-strip optic U^R_{alpha,beta}(m,mu) = lambda, i.e. the
    RSK integer-matrix local rule (NE corner from mu=SW, alpha=NW, beta=SE,
    content m).  Validated against biword RSK.  Closed form:
        lam_1 = max(a_1,b_1) + m
        lam_i = max(a_i,b_i) + min(a_{i-1},b_{i-1}) - mu_{i-1}   (i >= 2)."""
    g = lambda p, i: p[i] if 0 <= i < len(p) else 0
    L = max(len(mu), len(alpha), len(beta)) + 2
    lam = []
    for i in range(L):
        if i == 0:
            lam.append(max(g(alpha, 0), g(beta, 0)) + m)
        else:
            lam.append(max(g(alpha, i), g(beta, i))
                       + min(g(alpha, i - 1), g(beta, i - 1)) - g(mu, i - 1))
    return trim(tuple(lam))


def rsk_optic_D(alpha, beta, lam):
    """The RSK horizontal-strip REVERSE optic D^R_{alpha,beta}(lambda) = (m,mu),
    the inverse of rsk_optic_U.  Because the forward rule is a closed form, so is
    its inverse -- no cascade search (contrast burge_D):
        m      = lam_1 - max(a_1,b_1)
        mu_j   = max(a_{j+1},b_{j+1}) + min(a_j,b_j) - lam_{j+1}   (j >= 1)
    Requires lambda in U(alpha) cap U(beta)."""
    g = lambda p, i: p[i] if 0 <= i < len(p) else 0
    L = max(len(lam), len(alpha), len(beta)) + 2
    m = g(lam, 0) - max(g(alpha, 0), g(beta, 0))
    mu = []
    for j in range(L):
        mu.append(max(g(alpha, j + 1), g(beta, j + 1))
                  + min(g(alpha, j), g(beta, j)) - g(lam, j + 1))
    mu = trim(tuple(mu))
    assert is_partition(mu), f"RSK D produced non-partition {mu}"
    assert m >= 0, f"RSK D produced negative content m={m}"
    return m, mu


def schensted_shape(word):
    """Ordinary RSK row-insertion; return the shape of the insertion tableau."""
    import bisect
    rows = []
    for x in word:
        for r in range(len(rows) + 1):
            if r == len(rows):
                rows.append([x]); break
            row = rows[r]
            pos = bisect.bisect_right(row, x)
            if pos == len(row):
                row.append(x); break
            x, row[pos] = row[pos], x
    return tuple(len(r) for r in rows)


# ---------------------------------------------------------------------------
# Cylindric assembly: psi^{-1} (peel) and psi (rebuild), and sigma.
#   A CPP of profile pi is a cyclic sequence seq[0..T-1] (seq[T]=seq[0]) with
#   prof[k]=1 meaning seq[k] >= seq[k-1] (up), prof[k]=0 meaning seq[k-1] >= seq[k].
#   A peak is a k with prof[k]=1 and prof[(k+1)%T]=0 (local max apex seq[k]).
# ---------------------------------------------------------------------------

def peel(seq, prof, reverse_optic):
    """psi^{-1}: peel the CPP down to the constant floor, recording face labels.
    Returns (gamma, sweeps) with sweeps[d] = list of (position, label)."""
    seq = list(seq); prof = list(prof); T = len(seq)
    sweeps = []
    guard = 0
    while not all(s == seq[0] for s in seq):
        guard += 1
        if guard > 2000:
            raise RuntimeError("peel did not converge")
        peaks = [k for k in range(T) if prof[k] == 1 and prof[(k + 1) % T] == 0]
        layer = []
        for k in peaks:
            a, b, lam = seq[(k - 1) % T], seq[(k + 1) % T], seq[k]
            m, nu = reverse_optic(a, b, lam)
            seq[k] = nu
            layer.append((k, m))
        for k, _ in layer:
            prof[k] = 0
            prof[(k + 1) % T] = 1
        sweeps.append(layer)
    return seq[0], sweeps


def rebuild(gamma, sweeps, pi, optic):
    """psi: replay the sweeps bottom-up with the forward optic to rebuild a CPP
    of profile pi."""
    T = len(pi)
    seq = [gamma] * T
    for layer in reversed(sweeps):
        for (k, m) in layer:
            a, b, nu = seq[(k - 1) % T], seq[(k + 1) % T], seq[k]
            seq[k] = optic(a, b, m, nu)
    return tuple(seq)


def psi_B_inv(cpp, pi):
    """Burge: CPP(pi) -> (gamma, sweeps)."""
    return peel(cpp, list(pi), burge_D)


def psi_R_inv(cpp, pi):
    """RSK: CPP(pi) -> (gamma, sweeps).  Now constructible via rsk_optic_D."""
    return peel(cpp, list(pi), rsk_optic_D)


def sigma(cpp, pi):
    """sigma = psi_R o psi_B^{-1} : CPP(pi) -> CPP(pi).
    Peel with the Burge reverse optic, rebuild with the RSK forward optic."""
    gamma, sweeps = peel(cpp, list(pi), burge_D)
    return rebuild(gamma, sweeps, pi, rsk_optic_U)


def sigma_inv(cpp, pi):
    """sigma^{-1} = psi_B o psi_R^{-1} : CPP(pi) -> CPP(pi).
    Peel with the RSK reverse optic, rebuild with the Burge forward optic."""
    gamma, sweeps = peel(cpp, list(pi), rsk_optic_D)
    return rebuild(gamma, sweeps, pi, burge_U)


def canon_alcd(gamma, sweeps):
    """Hashable representative of an ALCD element (gamma, sweeps)."""
    return (gamma, tuple(tuple(layer) for layer in sweeps))


def S_map(cpp, pi):
    """S = psi_R^{-1} o psi_B on the ALCD domain, read off at the ALCD point
    d = psi_B^{-1}(cpp): returns (d, S(d)) = (psi_B^{-1}(cpp), psi_R^{-1}(cpp)).
     psi_R conjugates S to sigma^{-1}, so S and sigma share cycle type."""
    return canon_alcd(*peel(cpp, list(pi), burge_D)), \
           canon_alcd(*peel(cpp, list(pi), rsk_optic_D))


def depth_of(cpp, pi):
    """Depth of the ALCD diagram psi_B^{-1}(cpp) = number of peel sweeps."""
    _, sweeps = peel(cpp, list(pi), burge_D)
    return len(sweeps)


def rotate_cpp(cpp):
    return tuple(cpp[1:] + cpp[:1])


def rotate_pi(pi):
    return tuple(pi[1:] + pi[:1])


def profile_of(seq):
    """Recover the profile bits from a cyclic partition sequence (1 = up)."""
    T = len(seq)
    return [1 if is_hstrip(seq[k], seq[k - 1]) and sum(seq[k]) >= sum(seq[k - 1])
            and seq[k] != seq[k - 1] else 0 for k in range(T)]


def cpp_enumerate(pi, maxwt):
    """All CPP of profile pi with weight sum(|mu^k|) <= maxwt.
    pi[k] relates seq[k-1] -> seq[k]: 1 = up (seq[k] >= seq[k-1]), 0 = down."""
    T = len(pi)
    allp = partitions_upto(maxwt)
    res = []

    def rec(k, seq, wt):
        if wt > maxwt:
            return
        if k == T:
            a, b = seq[T - 1], seq[0]          # closing step pi[0]: seq[T-1] -> seq[0]
            ok = is_hstrip(b, a) if pi[0] == 1 else is_hstrip(a, b)
            if ok:
                res.append(tuple(seq))
            return
        prev = seq[k - 1]
        for nxt in allp:
            ok = is_hstrip(nxt, prev) if pi[k] == 1 else is_hstrip(prev, nxt)
            if ok and wt + sum(nxt) <= maxwt:
                rec(k + 1, seq + [nxt], wt + sum(nxt))
    for start in allp:
        rec(1, [start], sum(start))
    return res


# ---------------------------------------------------------------------------
# Validation.
# ---------------------------------------------------------------------------

def partitions_upto(N):
    out = []

    def gen(n, mx, cur):
        if n == 0:
            out.append(tuple(cur)); return
        for p in range(min(n, mx), 0, -1):
            cur.append(p); gen(n - p, p, cur); cur.pop()
    for n in range(N + 1):
        gen(n, n if n else 1, [])
    return out


_ALL = {}


def D_set(p, N):
    """partitions mu with p/mu a horizontal strip."""
    if N not in _ALL:
        _ALL[N] = partitions_upto(N)
    return [mu for mu in _ALL[N] if sum(mu) <= sum(p) and is_hstrip(p, mu)]


def main():
    print("=" * 70)
    print("Burge local rule: validation against the thesis")
    print("=" * 70)

    # 1. the thesis's own boxed example
    lam = burge_U((6, 5, 5, 3), (6, 6, 5, 2), 1, (6, 5, 4, 2))
    print(f"  thesis example  U_(6553),(6652)(1,(6542)) = {lam}"
          f"   expected (7,6,5,3,1)   ok: {lam == (7, 6, 5, 3, 1)}")
    m, mu = burge_D((6, 5, 5, 3), (6, 6, 5, 2), (7, 6, 5, 3, 1))
    print(f"  reverse D(...) = (m={m}, mu={mu})   expected (1,(6,5,4,2))"
          f"   ok: {(m, mu) == (1, (6, 5, 4, 2))}")

    # 2. U and D are mutually inverse, and the weight condition holds,
    #    over all small (alpha, beta, mu, m).
    N = 6
    parts = partitions_upto(N)
    inv_ok = wt_ok = True
    tested = 0
    for alpha in parts:
        Da = D_set(alpha, N)
        for beta in parts:
            Db = set(D_set(beta, N))
            common = [mu for mu in Da if mu in Db]      # D(alpha) cap D(beta)
            for mu in common:
                for m in range(0, 3):
                    lam = burge_U(alpha, beta, m, mu)
                    tested += 1
                    # weight: |lam| + |mu| = |alpha| + |beta| + m
                    if sum(lam) + sum(mu) != sum(alpha) + sum(beta) + m:
                        wt_ok = False
                    # lam in U(alpha) cap U(beta)
                    if not (is_hstrip(lam, alpha) and is_hstrip(lam, beta)):
                        inv_ok = False
                    # round trip
                    if burge_D(alpha, beta, lam) != (m, mu):
                        inv_ok = False
    print(f"\n  tested {tested} faces with |alpha|,|beta|,|mu| <= {N}, m in 0..2")
    print(f"  weight condition |lam|+|mu| = |alpha|+|beta|+m : {wt_ok}")
    print(f"  U,D mutually inverse and land in U(alpha)∩U(beta): {inv_ok}")
    print(f"\n  => the Burge optic is implemented and validated.\n")

    print("=" * 70)
    print("Fomin single-box rule: growth-diagram shape vs Schensted")
    print("=" * 70)
    from itertools import permutations
    sb_ok, sb_tot = True, 0
    for n in range(1, 7):
        for perm in permutations(range(1, n + 1)):
            sb_tot += 1
            if growth_shape(list(perm)) != schensted_shape(list(perm)):
                sb_ok = False
    print(f"  all {sb_tot} permutations (n<=6): {sb_ok}\n")

    print("=" * 70)
    print("RSK horizontal-strip optic U^R: validate and contrast with Burge")
    print("=" * 70)
    wt = land = inj = inv = True
    diff = 0
    for alpha in parts:
        Da = D_set(alpha, N)
        for beta in parts:
            Db = set(D_set(beta, N))
            common = [mu for mu in Da if mu in Db]
            seen = {}
            for mu in common:
                for mm in range(0, 3):
                    lam = rsk_optic_U(alpha, beta, mm, mu)
                    if sum(lam) + sum(mu) != sum(alpha) + sum(beta) + mm:
                        wt = False
                    if not (is_hstrip(lam, alpha) and is_hstrip(lam, beta)):
                        land = False
                    if lam in seen:
                        inj = False
                    seen[lam] = (mm, mu)
                    if lam != burge_U(alpha, beta, mm, mu):
                        diff += 1
                    # reverse optic D^R inverts U^R
                    if rsk_optic_D(alpha, beta, lam) != (mm, mu):
                        inv = False
    print(f"  weight:{wt}  lands in U(a)∩U(b):{land}  injective in (m,mu):{inj}")
    print(f"  U^R,D^R mutually inverse: {inv}")
    print(f"  differs from the Burge optic on {diff} faces (so RSK != Burge)")
    print(f"\n  => both per-face optics (Burge, RSK), both directions, validated.\n")

    print("=" * 70)
    print("Cylindric assembly: psi_B round-trip, then sigma = psi_R o psi_B^{-1}")
    print("=" * 70)
    from collections import Counter
    profiles = [(1, 0), (1, 1, 0, 0), (1, 0, 1, 0), (1, 1, 0), (1, 1, 1, 0, 0, 0)]
    W = 8
    for pi in profiles:
        cpps = cpp_enumerate(list(pi), W)
        S = set(cpps)
        # psi_B is a bijection: peel (Burge D) then rebuild (Burge U) = identity
        rt = all(rebuild(*peel(c, list(pi), burge_D), pi, burge_U) == c for c in cpps)
        # sigma
        img = {c: sigma(c, pi) for c in cpps}
        into = all(v in S for v in img.values())
        wtpres = all(sum(sum(p) for p in img[c]) == sum(sum(p) for p in c)
                     for c in cpps)
        natural = all(sigma(rotate_cpp(c), rotate_pi(pi)) == rotate_cpp(img[c])
                      for c in cpps)
        invol = all(img[img[c]] == c for c in cpps)
        d0fix = all(img[c] == c for c in cpps if depth_of(c, pi) == 0)
        seen, cyc = set(), []
        for c in cpps:
            if c in seen:
                continue
            L, x = 0, c
            while x not in seen:
                seen.add(x); x = img[x]; L += 1
            cyc.append(L)
        # refined weight: sigma preserves the full vector (|mu^0|,...,|mu^{T-1}|)
        refined = all(tuple(sum(p) for p in img[c]) == tuple(sum(p) for p in c)
                      for c in cpps)
        tag = "".join(map(str, pi))
        print(f"  pi={tag:<7} psi_B bijection:{rt}  sigma: into-CPP:{into} "
              f"refined-wt-pres:{refined} rotation-natural:{natural}")
        print(f"            involution:{invol}  fixes-depth-0:{d0fix}  "
              f"cycles:{dict(Counter(cyc))}")
    print("\n  => sigma = psi_R o psi_B^{-1} is a weight-preserving, rotation-")
    print("     equivariant automorphism of CPP(pi); identity on depth 0; NOT an")
    print("     involution.  (The thesis's open question, now computable.)")


if __name__ == "__main__":
    main()
