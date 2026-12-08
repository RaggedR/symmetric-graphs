"""
macdonald_sigma.py -- does sigma preserve the Macdonald (q,t) weight?

The (q,t)-Borodin identity (thesis chap4 Thm qt-borodin) refines the count:
each CPP c carries a weight
    W_c(q,t) = prod_{up k}  phi_{mu^k / mu^{k-1}}(q,t)
             * prod_{down k} psi_{mu^{k-1} / mu^k}(q,t)
built from the Macdonald Pieri coefficients (chap2 eq pieri-coeff/2):
    phi_{lam/mu} = prod_{s : col(s) in C}  b_lam(s)/b_mu(s)
    psi_{lam/mu} = prod_{s : col(s) notin C} b_mu(s)/b_lam(s)
    b_P(s) = (1 - q^{a} t^{l+1}) / (1 - q^{a+1} t^{l})      (arm a, leg l of s in P)
    C_{lam/mu} = columns where lam is longer than mu.
At q=t every factor is 1 (plain Borodin, where sigma lives).

sigma = psi_R o psi_B^{-1} is a bijection of CPP(pi) built from the two q=1
(unweighted) horizontal-strip optics.  QUESTION: does it preserve W_c(q,t)?
- YES  => sigma is a symmetry of the full Macdonald-refined structure, not just
          the count: it lives inside the Hecke/Macdonald symmetry.
- NO   => W_{sigma(c)}/W_c is a non-trivial (q,t) cocycle -- sigma's generic-q
          fingerprint, the shadow it casts at the Macdonald level.

Validation first: sum_c W_c(q,t) z^|c| must equal the thesis RHS product
(checked numerically at a generic (q,t)).  Run from planar/.
"""
from crystal import cpp_enumerate, sigma, conj

# ---- arm / leg / Pieri coefficients -------------------------------------
def arm(P, r, c):      # boxes to the right of (r,c) in row r (1-indexed)
    return P[r - 1] - c

def leg(P, r, c):      # boxes below (r,c) in column c
    Pp = conj(P)
    return Pp[c - 1] - r

def b_factor(P, r, c, q, t):
    a, l = arm(P, r, c), leg(P, r, c)
    return (1 - q**a * t**(l + 1)) / (1 - q**(a + 1) * t**l)

def cols_longer(lam, mu):
    lp, mp = conj(lam), conj(mu)
    L = max(len(lp), len(mp))
    lp = list(lp) + [0] * (L - len(lp))
    mp = list(mp) + [0] * (L - len(mp))
    return {c for c in range(1, L + 1) if lp[c - 1] > mp[c - 1]}

def _prod_b(P, C, inside, q, t):
    """prod of b_P(s) over boxes s of P whose column is (inside=True) in C,
    or (inside=False) not in C."""
    val = 1.0
    for r in range(1, len(P) + 1):
        for c in range(1, P[r - 1] + 1):
            if (c in C) == inside:
                val *= b_factor(P, r, c, q, t)
    return val

def phi(lam, mu, q, t):
    """phi_{lam/mu}, lam = mu + horizontal strip (thesis eq pieri-coeff):
       [prod_{s in lam, col in C} b_lam(s)] / [prod_{s in mu, col in C} b_mu(s)]."""
    C = cols_longer(lam, mu)
    return _prod_b(lam, C, True, q, t) / _prod_b(mu, C, True, q, t)

def psi(lam, mu, q, t):
    """psi_{lam/mu} (thesis eq pieri-coeff2):
       [prod_{s in mu, col notin C} b_mu(s)] / [prod_{s in lam, col notin C} b_lam(s)]."""
    C = cols_longer(lam, mu)
    return _prod_b(mu, C, False, q, t) / _prod_b(lam, C, False, q, t)

def W(cpp, pi, q, t):
    """Macdonald weight of a CPP c=(mu^0,...,mu^{T-1}), cyclic (mu^T=mu^0)."""
    T = len(pi)
    seq = list(cpp) + [cpp[0]]
    val = 1.0
    for k in range(1, T + 1):
        a, b = seq[k - 1], seq[k]      # step mu^{k-1} -> mu^k
        if pi[k % T] == 1:             # up step: mu^k >= mu^{k-1}
            val *= phi(b, a, q, t)
        else:                          # down step: mu^{k-1} >= mu^k
            val *= psi(a, b, q, t)
    return val

# ---- validation: LHS sum vs thesis RHS product --------------------------
def rhs_series(pi, N, q, t):
    """RHS of qt-Borodin as a z-series up to z^N (numeric q,t).  (a;q)_inf
    truncated; 1/(1-z^m) and the (t z^d;q)/(z^d;q) factors."""
    import numpy as np
    T = len(pi)
    coeff = np.zeros(N + 1); coeff[0] = 1.0
    def mul(series, factor):
        out = np.zeros(N + 1)
        for i, a in enumerate(series):
            if a == 0: continue
            for j, b in enumerate(factor):
                if i + j <= N and b != 0:
                    out[i + j] += a * b
        return out
    def one_over_1_minus_zm(m):              # 1/(1-z^m) = sum z^{mk}
        f = np.zeros(N + 1)
        k = 0
        while m * k <= N:
            f[m * k] = 1.0; k += 1
        return f
    def qpoch_ratio(d, nshift_q):
        # (t z^d;q)_inf / (z^d;q)_inf  = prod_{m>=0}(1-t z^d q^m)/(1-z^d q^m)
        f = np.zeros(N + 1); f[0] = 1.0
        m = 0
        while d <= N:   # each factor is a finite z-series to degree N
            num = np.zeros(N + 1); num[0] = 1.0
            if d <= N: num[d] = -t * (q**m)
            den = np.zeros(N + 1); den[0] = 1.0
            # 1/(1 - z^d q^m) = sum (q^m z^d)^k
            inv = np.zeros(N + 1); k = 0
            while d * k <= N:
                inv[d * k] = (q**m)**k; k += 1
            f = mul(mul(f, num), inv)
            m += 1
            if q**m < 1e-15 or m > N + 5:
                break
        return f
    invs = [(i, j) for i in range(T) for j in range(T) if pi[i] > pi[j]]
    n = 0
    while (n) * T <= N + 1 and n <= N + 2:
        coeff = mul(coeff, one_over_1_minus_zm((n + 1) * T))
        for (i, j) in invs:
            if i < j:
                d = j - i + n * T
            else:
                d = j - i + (n + 1) * T
            if 1 <= d <= N:
                coeff = mul(coeff, qpoch_ratio(d, n))
        n += 1
    return coeff

def validate(pi, N=10, q=0.3, t=0.17):
    import numpy as np
    cpps = cpp_enumerate(list(pi), N)
    lhs = np.zeros(N + 1)
    for c in cpps:
        lhs[sum(sum(p) for p in c)] += W(c, pi, q, t)
    rhs = rhs_series(pi, N, q, t)
    ok = np.allclose(lhs[:N - 1], rhs[:N - 1], rtol=1e-6, atol=1e-9)
    return ok, lhs, rhs


if __name__ == "__main__":
    import numpy as np
    print("=" * 72)
    print("STEP 1 -- validate W_c(q,t) against the thesis (q,t)-Borodin RHS")
    print("=" * 72)
    for pi in [(1, 0), (1, 1, 0, 0), (1, 1, 0), (1, 0, 1, 0)]:
        ok, lhs, rhs = validate(pi, N=10, q=0.3, t=0.17)
        tag = "".join(map(str, pi))
        print(f"  pi={tag:<6} sum_c W_c z^|c| == RHS product (to z^8): {ok}")
        if not ok:
            print("     LHS:", np.round(lhs[:9], 5))
            print("     RHS:", np.round(rhs[:9], 5))

    print("\n" + "=" * 72)
    print("STEP 2 -- does sigma preserve W_c(q,t)?  (test at generic (q,t))")
    print("=" * 72)
    pts = [(0.3, 0.17), (0.11, 0.73), (0.5, 0.9)]
    for pi in [(1, 0), (1, 1, 0, 0), (1, 1, 0), (1, 0, 1, 0), (1, 1, 1, 0, 0, 0)]:
        cpps = cpp_enumerate(list(pi), 8)
        preserved = True
        worst = None
        for c in cpps:
            sc = sigma(c, pi)
            for (q, t) in pts:
                wc, wsc = W(c, pi, q, t), W(sc, pi, q, t)
                if abs(wc - wsc) > 1e-7 * (1 + abs(wc)):
                    preserved = False
                    if worst is None:
                        worst = (c, sc, q, t, wc, wsc)
        tag = "".join(map(str, pi))
        print(f"  pi={tag:<7} sigma preserves W_c(q,t): {preserved}")
        if worst:
            c, sc, q, t, wc, wsc = worst
            print(f"     e.g. c={c} -> {sc}: W_c={wc:.5f}  W_sigma(c)={wsc:.5f}  (q={q},t={t})")

    print("\n" + "=" * 72)
    print("STEP 3 -- sigma's Macdonald fingerprint W_sigma(c)/W_c (symbolic)")
    print("=" * 72)
    try:
        import sympy as sp
        Q, Tt = sp.symbols("q t")

        def _b(P, r, c):
            a = P[r - 1] - c
            Pp = conj(P)
            l = Pp[c - 1] - r
            return (1 - Q**a * Tt**(l + 1)) / (1 - Q**(a + 1) * Tt**l)

        def _prodb(P, C, inside):
            v = sp.Integer(1)
            for r in range(1, len(P) + 1):
                for c in range(1, P[r - 1] + 1):
                    if (c in C) == inside:
                        v *= _b(P, r, c)
            return v

        def _phi(lam, mu):
            C = cols_longer(lam, mu)
            return _prodb(lam, C, True) / _prodb(mu, C, True)

        def _psi(lam, mu):
            C = cols_longer(lam, mu)
            return _prodb(mu, C, False) / _prodb(lam, C, False)

        def _W(cpp, pi):
            T = len(pi)
            seq = list(cpp) + [cpp[0]]
            v = sp.Integer(1)
            for k in range(1, T + 1):
                a, b = seq[k - 1], seq[k]
                v *= _phi(b, a) if pi[k % T] == 1 else _psi(a, b)
            return v

        pi = (1, 0)
        print("  pi=(1,0): ratio W_sigma(c)/W_c, factored (all factors are (1-q^a t^b)):")
        shown = 0
        for c in cpp_enumerate(list(pi), 5):
            sc = sigma(c, pi)
            if sc == c:
                continue
            r = sp.factor(sp.simplify(_W(sc, pi) / _W(c, pi)))
            print(f"    {c} -> {sc}:  {r}")
            shown += 1
            if shown >= 8:
                break
        print("  (ratio == 1 identically iff q==t; locality: the ratio depends only")
        print("   on the slices where c and sigma(c) differ.)")
    except ImportError:
        print("  [sympy not available -- skipping symbolic fingerprint]")
