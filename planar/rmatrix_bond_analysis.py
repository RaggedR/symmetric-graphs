#!/usr/bin/env python3
"""
HANDOVER-rmatrix step 2: localise and NAME sigma's (q,t) defect.

sigma changes a CPP c -> sigma(c) by altering certain SLICES.  The Macdonald
weight defect W_{sigma c}/W_c factorises over the BONDS (steps) touching a
changed slice.  Goal: express the elementary single-slice defect in closed form
and match it to a named (q,t) quantity.

Elementary datum: a slice nu with left neighbour alpha and right neighbour beta
(the two adjacent slices), changed by sigma to nu'.  The local defect is

   R(alpha, nu->nu', beta ; up-type of each bond) =
       [Pieri(bond_left, new) * Pieri(bond_right, new)]
     / [Pieri(bond_left, old) * Pieri(bond_right, old)]

We tabulate R keyed by the FULL local signature and test:
  (Q1) does sigma only ever CONJUGATE single slices (nu' = nu transpose)?
  (Q2) is R a function of (alpha, nu, beta) alone (pointwise per slice), or does
       it genuinely couple the two bonds?
  (Q3) closed form of the elementary conjugation defect, and its q<->t behaviour.

Run from planar/.  Needs sympy.
"""
import sympy as sp
from crystal import cpp_enumerate, sigma, conj

q, t = sp.symbols("q t")


# ---- symbolic Macdonald Pieri (mirrors macdonald_sigma.py) ----------------
def _b(P, r, c):
    a = P[r - 1] - c
    Pp = conj(P)
    l = Pp[c - 1] - r
    return (1 - q**a * t**(l + 1)) / (1 - q**(a + 1) * t**l)


def cols_longer(lam, mu):
    lp, mp = conj(lam), conj(mu)
    L = max(len(lp), len(mp))
    lp = list(lp) + [0] * (L - len(lp))
    mp = list(mp) + [0] * (L - len(mp))
    return {c for c in range(1, L + 1) if lp[c - 1] > mp[c - 1]}


def _prodb(P, Cset, inside):
    v = sp.Integer(1)
    for r in range(1, len(P) + 1):
        for c in range(1, P[r - 1] + 1):
            if (c in Cset) == inside:
                v *= _b(P, r, c)
    return v


def phi(lam, mu):
    Cset = cols_longer(lam, mu)
    return _prodb(lam, Cset, True) / _prodb(mu, Cset, True)


def psi(lam, mu):
    Cset = cols_longer(lam, mu)
    return _prodb(mu, Cset, False) / _prodb(lam, Cset, False)


def bond_coeff(a, b, up):
    """Pieri coeff for the step a->b.  up=True: b >= a (phi_{b/a});
    up=False: a >= b (psi_{a/b})."""
    return phi(b, a) if up else psi(a, b)


def W_symbolic(cpp, pi):
    T = len(pi)
    seq = list(cpp) + [cpp[0]]
    v = sp.Integer(1)
    for k in range(1, T + 1):
        a, b = seq[k - 1], seq[k]
        v *= bond_coeff(a, b, pi[k % T] == 1)
    return v


def changed_slices(c, sc):
    return [k for k in range(len(c)) if c[k] != sc[k]]


def local_defect(c, sc, pi, k):
    """Defect contributed by the two bonds around slice k (bond into k from k-1,
    and bond out of k to k+1).  = (new bonds)/(old bonds)."""
    T = len(pi)
    L, R = c[(k - 1) % T], c[(k + 1) % T]   # neighbours (unchanged if not in changed set)
    oldv = c[k]
    newv = sc[k]
    # bond (k-1 -> k): up iff pi[k]==1 ;  bond (k -> k+1): up iff pi[(k+1)%T]==1
    up_in = (pi[k] == 1)
    up_out = (pi[(k + 1) % T] == 1)
    old = bond_coeff(L, oldv, up_in) * bond_coeff(oldv, R, up_out)
    new = bond_coeff(L, newv, up_in) * bond_coeff(newv, R, up_out)
    return sp.factor(sp.simplify(new / old)), (L, oldv, newv, R, up_in, up_out)


def main():
    print("=" * 74)
    print("Q1: does sigma only CONJUGATE single slices?  (nu' = transpose(nu))")
    print("=" * 74)
    all_conj = True
    examples = []
    for pi in [(1, 0), (1, 1, 0), (1, 1, 0, 0), (1, 0, 1, 0)]:
        for c in cpp_enumerate(list(pi), 7):
            sc = sigma(c, pi)
            if sc == c:
                continue
            ch = changed_slices(c, sc)
            for k in ch:
                if sc[k] != conj(c[k]):
                    all_conj = False
                    examples.append((pi, c, sc, k, c[k], sc[k]))
    print(f"  every changed slice is a conjugate of the original: {all_conj}")
    if examples:
        print(f"  NON-conjugation examples ({len(examples)}); first few:")
        for pi, c, sc, k, old, new in examples[:6]:
            print(f"    pi={pi} {c}->{sc}  slice {k}: {old} -> {new} (conj={conj(old)})")

    print("\n" + "=" * 74)
    print("Q2/Q3: elementary single-slice defect, keyed by (L, nu->nu', R)")
    print("=" * 74)
    # collect, for profile (1,0) and (1,1,0), single-slice changes with their
    # local signature and symbolic defect
    table = {}   # signature -> set of symbolic defects (to test pointwise-ness)
    for pi in [(1, 0), (1, 1, 0), (1, 1, 0, 0), (1, 0, 1, 0), (1, 1, 1, 0, 0, 0)]:
        for c in cpp_enumerate(list(pi), 7):
            sc = sigma(c, pi)
            ch = changed_slices(c, sc)
            if len(ch) != 1:
                continue                 # isolate genuinely single-slice moves
            k = ch[0]
            r, sig = local_defect(c, sc, pi, k)
            # signature: neighbours + the move + bond directions
            L, old, new, R, ui, uo = sig
            key = (L, old, new, R, ui, uo)
            table.setdefault(key, set()).add(sp.srepr(r))

    # Is the defect a function of the local signature alone?
    pointwise = all(len(v) == 1 for v in table.values())
    print(f"  defect determined by local signature (L,nu,nu',R,dirs): {pointwise}")
    print(f"  distinct local signatures seen: {len(table)}\n")

    # print the elementary conjugation defects for the smallest moves
    print("  Elementary conjugation defects R(L, nu->nu', R):")
    seen = set()
    rows = []
    for (L, old, new, R, ui, uo), rr in table.items():
        rexpr = sp.sympify(list(rr)[0])
        rows.append(((L, old, new, R, ui, uo), rexpr))
    # sort by size of nu then neighbours
    rows.sort(key=lambda z: (sum(z[0][1]), z[0][1], z[0][0], z[0][3]))
    for (L, old, new, R, ui, uo), rexpr in rows[:24]:
        d = "^" if ui else "v"
        d2 = "^" if uo else "v"
        print(f"    L={str(L):8} {str(old):8}->{str(new):8} R={str(R):8} "
              f"[{d}{d2}]:  {rexpr}")

    print("\n" + "=" * 74)
    print("Q3b: the elementary (2)<->(1,1) conjugation, neighbour dependence")
    print("=" * 74)
    # Focus on nu=(2) -> (1,1) and nu=(1,1)->(2) with varying neighbours; show how
    # R depends on the neighbour (the genuine 2-bond coupling).
    for (L, old, new, R, ui, uo), rexpr in rows:
        if {old, new} == {(2,), (1, 1)}:
            d = "^" if ui else "v"; d2 = "^" if uo else "v"
            print(f"    L={str(L):8} {str(old):8}->{str(new):8} R={str(R):8}"
                  f" [{d}{d2}]:  {rexpr}")


if __name__ == "__main__":
    main()
