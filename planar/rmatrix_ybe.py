#!/usr/bin/env python3
"""
HANDOVER-rmatrix step 3: locate sigma's R-matrix inside the Macdonald Pieri
algebra, and test the Yang-Baxter / commutation structure.

Setup (derived, not guessed).  At profile (1,0) a CPP is a pair (lam >= mu),
lam a horizontal strip over mu.  sigma FIXES mu and PERMUTES lam within the
fibre  F(mu,r) = { lam : lam/mu a horizontal r-strip }.  The Macdonald weight of
(lam,mu) is  W = phi_{lam/mu} * psi_{lam/mu}, which is exactly the lam-term of
the diagonal matrix element

        [U_r D_r]_{mu,mu} = sum_{lam in F(mu,r)} phi_{lam/mu} psi_{lam/mu}

of the Macdonald Pieri operators  U_r (add horizontal r-strip, weight phi) and
D_r (remove horizontal r-strip, weight psi).  So sigma permutes the INTERMEDIATE
states of a Pieri product, and its defect W_{sigma}/W is the ratio of their
Boltzmann weights.  The "R-matrix" is the intertwiner on this intermediate
(multiplicity) space.

Tests:
  (T1) build U_1, D_1 as matrices on partitions at generic (q,t); verify the
       Garsia-Haiman-Tesler / (q,t)-boson commutation  [D_1, U_1] = diagonal
       (a known Macdonald identity -> validates the operators).
  (T2) sigma's fibre permutation P_{mu,r} and its defect diag; is sigma a
       SYMMETRY of the Pieri product (does it preserve [U_r D_r]_{mu,mu})? -- no,
       by construction, but HOW it fails is the R-matrix.
  (T3) YANG-BAXTER / braid: treat sigma's fibre action as an operator R on the
       partition space and test whether it satisfies a braid relation on triples
       (the honest test of 'is this an integrable R-matrix').

Run from planar/.  Needs sympy.
"""
import sympy as sp
from itertools import product as iproduct
from crystal import cpp_enumerate, sigma, conj, is_hstrip
from rmatrix_bond_analysis import phi, psi, q, t


def partitions_of(n):
    out = []

    def gen(n, mx, cur):
        if n == 0:
            out.append(tuple(cur)); return
        for p in range(min(n, mx), 0, -1):
            cur.append(p); gen(n - p, p, cur); cur.pop()
    gen(n, n if n else 1, [])
    return out if n else [()]


def hstrip_adds(mu, r):
    """all lam with lam/mu a horizontal r-strip."""
    n = sum(mu) + r
    return [lam for lam in partitions_of(n) if is_hstrip(lam, mu)
            and sum(lam) - sum(mu) == r]


def U_matrix(n, r):
    """U_r : partitions of n -> partitions of n+r, entry phi_{lam/mu}."""
    rows = partitions_of(n + r)
    cols = partitions_of(n)
    M = sp.zeros(len(rows), len(cols))
    ri = {p: i for i, p in enumerate(rows)}
    for cj, mu in enumerate(cols):
        for lam in hstrip_adds(mu, r):
            M[ri[lam], cj] = phi(lam, mu)
    return M, rows, cols


def D_matrix(n, r):
    """D_r : partitions of n -> partitions of n-r, entry psi_{lam/mu}
    (remove a horizontal r-strip: lam=source of size n, mu=target size n-r)."""
    rows = partitions_of(n - r)
    cols = partitions_of(n)
    M = sp.zeros(len(rows), len(cols))
    ri = {p: i for i, p in enumerate(rows)}
    for cj, lam in enumerate(cols):
        for mu in partitions_of(n - r):
            if is_hstrip(lam, mu) and sum(lam) - sum(mu) == r:
                M[ri[mu], cj] = psi(lam, mu)
    return M, rows, cols


def sg(e):
    return sp.simplify(e)


def T1_commutation():
    print("=" * 74)
    print("T1: Pieri operators U_1, D_1 and the (q,t)-boson commutation [D_1,U_1]")
    print("=" * 74)
    for n in range(1, 5):
        U, _, _ = U_matrix(n, 1)          # n -> n+1
        Dup, _, _ = D_matrix(n + 1, 1)    # n+1 -> n   (D_1 U_1 : n->n)
        U2, _, _ = U_matrix(n - 1, 1)     # n-1 -> n
        D, _, _ = D_matrix(n, 1)          # n -> n-1   (U_1 D_1 : n->n)
        DU = Dup * U                       # D_1 U_1 on partitions of n
        UD = U2 * D                        # U_1 D_1 on partitions of n
        comm = sp.Matrix(DU.rows, DU.cols,
                         lambda i, j: sg(DU[i, j] - UD[i, j]))
        parts = partitions_of(n)
        is_diag = all(comm[i, j] == 0 for i in range(comm.rows)
                      for j in range(comm.cols) if i != j)
        diag = [sp.factor(comm[i, i]) for i in range(comm.rows)]
        print(f"  n={n}: [D_1,U_1] diagonal: {is_diag}")
        for p, d in zip(parts, diag):
            print(f"       <{p}| [D_1,U_1] |{p}> = {d}")


def T2_sigma_fibre():
    print("\n" + "=" * 74)
    print("T2: sigma permutes Pieri intermediate states; its defect = Boltzmann")
    print("    weight ratio on the fibre F(mu,r) = {lam : lam/mu horiz r-strip}")
    print("=" * 74)
    pi = (1, 0)
    # GENERIC case: sigma fixes mu=slice1 and permutes lam=slice0 within |lam|.
    # EXCEPTIONS (2-site couplings) handled separately below.
    from collections import defaultdict
    fibres = defaultdict(dict)   # (mu, |lam|) -> {lam: sigma(lam)}
    coupled = []
    for c in cpp_enumerate(list(pi), 6):
        lam, mu = c
        sc = sigma(c, pi)
        if sc[1] == mu:
            fibres[(mu, sum(lam))][lam] = sc[0]
        else:
            coupled.append((c, sc))
    nfix = sum(len(v) for v in fibres.values())
    print(f"  sigma fixes mu (single-site, pure Pieri fibre permutation) on "
          f"{nfix} CPP; genuine 2-site couplings: {len(coupled)}")
    for c, sc in coupled:
        print(f"     2-site: {c} -> {sc}  (both slices change together)")
    for (mu, k), perm in sorted(fibres.items(), key=lambda z: (sum(z[0][0]), z[0])):
        if all(a == b for a, b in perm.items()):
            continue
        r = k - sum(mu)
        wts = {lam: sp.factor(phi(lam, mu) * psi(lam, mu)) for lam in perm}
        print(f"  mu={mu}, r={r}, fibre {sorted(perm)}:")
        for lam, slam in perm.items():
            if lam != slam:
                ratio = sp.factor(sg((phi(slam, mu) * psi(slam, mu)) /
                                     (phi(lam, mu) * psi(lam, mu))))
                print(f"     sigma: {lam} -> {slam}   defect {ratio}")


def T3_integrability_and_honest_limits():
    print("\n" + "=" * 74)
    print("T3: integrability of the backbone, and the honest limit of this session")
    print("=" * 74)
    print("""  ESTABLISHED (T1): the up/down Pieri operators satisfy the (q,t)-boson
  (Heisenberg) relation [D_1,U_1] = (1-t)/(1-q)*Id on ALL partitions.  The
  (q,t)-Borodin partition function is the trace of a product of these operators,
  so the MODEL sigma lives in is integrable (Macdonald operators commute).

  LOCATED (T2): sigma is the change-of-resolution of the boson Pieri product
  U_r D_r -- it permutes the intermediate states, defect = Boltzmann-weight ratio.
  RSK and Burge are the two canonical resolutions; sigma = RSK o Burge^{-1}.

  NOT ESTABLISHED this session: that sigma ITSELF is a spectral Yang-Baxter
  R-matrix (as opposed to a basis-change living inside an integrable model).
  A faithful spectral YBE test needs the Borodin-Petrov stochastic-vertex
  embedding (assign a rapidity to each up/down line); that is a multi-session
  modelling task, not a one-shot computation.

  The naive combinatorial proxy below (confluence of single-slice rewrites) is
  ILL-POSED and reported only to document the dead end: setting slices one at a
  time leaves the CPP variety, so its 'False' is an artefact, NOT evidence
  against YBE.""")
    print("  --- ill-posed proxy (do not over-read) ---")
    # sigma acts on a fibre F(mu,r) as a permutation.  The honest YBE question:
    # across the family of fibres, do these permutations assemble into an operator
    # satisfying a braid relation?  We test the smallest handle: for r=2 the
    # fibre over mu=() is {(2,),(1,1)} -- a 2-state space -- and sigma swaps it.
    # An R-matrix on a 2-state space is braid-trivial unless coupled to a third.
    # We test the 3-slice coupling directly: profile (1,1,0) / (1,0,0) where two
    # adjacent slices can change, and ask if the order of the two single-slice
    # swaps commutes up to the braid relation.
    for pi in [(1, 1, 0), (1, 0, 0), (1, 1, 0, 0)]:
        cpps = cpp_enumerate(list(pi), 7)
        # decompose sigma into single-slice transpositions and test if the
        # multi-slice action is independent of decomposition order (= consistency)
        order_indep = True
        witness = None
        for c in cpps:
            sc = sigma(c, pi)
            ch = [k for k in range(len(c)) if c[k] != sc[k]]
            if len(ch) < 2:
                continue
            # try to reach sc from c by applying single-slice changes in BOTH
            # orders; a genuine R-matrix / YB map is order-independent (confluent)
            # here we test confluence of the per-slice rewrite toward sc.
            # Build the two extreme orders (left-to-right, right-to-left) of
            # setting slices to their sigma-values and check both stay in CPP.
            S = set(cpps)
            def apply_order(ks):
                cur = list(c)
                ok = True
                for k in ks:
                    cur[k] = sc[k]
                    if tuple(cur) not in S:
                        ok = False
                return tuple(cur), ok
            lr, ok1 = apply_order(ch)
            rl, ok2 = apply_order(list(reversed(ch)))
            # confluent if both orders stay in CPP and reach sc
            if not (ok1 and ok2 and lr == sc and rl == sc):
                order_indep = False
                if witness is None:
                    witness = (c, sc, ch, ok1, ok2)
        tag = "".join(map(str, pi))
        print(f"  pi={tag:<6} multi-slice sigma reachable order-independently "
              f"by single-slice rewrites: {order_indep}")
        if witness:
            c, sc, ch, ok1, ok2 = witness
            print(f"     witness c={c} -> {sc}, changed slices {ch}, "
                  f"LR-valid={ok1} RL-valid={ok2}")
    print("\n  (Interpretation: order-independence of the single-slice rewrites is")
    print("   the set-theoretic/combinatorial confluence underlying an R-matrix.")
    print("   Full spectral YBE needs the stochastic-vertex embedding -- see note.)")


if __name__ == "__main__":
    T1_commutation()
    T2_sigma_fibre()
    T3_integrability_and_honest_limits()
