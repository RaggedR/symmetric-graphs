"""
explore_S.py -- the payoff of the RSK reverse optic (rsk_optic_D).

Two things, both impossible before rsk_optic_D existed:

  (1) sigma^{-1} = psi_B o psi_R^{-1} can now be computed, so we can check it
      really inverts sigma = psi_R o psi_B^{-1}.  (Previously sigma was only
      invertible by brute-force table inversion.)

  (2) S = psi_R^{-1} o psi_B, a map on the ALCD domain (IP, ALCD(pi)).  The
      thesis relates psi_R and psi_B by the Schuetzenberger involution
      (van Leeuwen), so S is the candidate "recognisable" map; sigma is S
      conjugated onto CPP by psi_R.  Conjugate maps share cycle type, so the
      first falsifiable check is:  cycletype(S) == cycletype(sigma).

Run from planar/:  python explore_S.py
"""
from collections import Counter
from crystal import (cpp_enumerate, sigma, sigma_inv, S_map, peel, burge_D,
                     rsk_optic_D, canon_alcd)


def cycle_type(perm_dict):
    """Cycle-length multiset of a permutation given as a dict x -> perm(x)."""
    seen, cyc = set(), []
    for x in perm_dict:
        if x in seen:
            continue
        L, y = 0, x
        while y not in seen:
            seen.add(y)
            y = perm_dict[y]
            L += 1
        cyc.append(L)
    return Counter(cyc)


PROFILES = [(1, 0), (1, 1, 0, 0), (1, 0, 1, 0), (1, 1, 0), (1, 1, 1, 0, 0, 0)]
W = 8

print("=" * 72)
print("rsk_optic_D payoff: sigma^{-1} inverts sigma, and S = psi_R^{-1} o psi_B")
print("=" * 72)
all_inv_ok = all_cyc_ok = True
for pi in PROFILES:
    cpps = cpp_enumerate(list(pi), W)

    # (1) sigma_inv really inverts sigma
    inv_ok = all(sigma_inv(sigma(c, pi), pi) == c for c in cpps) and \
             all(sigma(sigma_inv(c, pi), pi) == c for c in cpps)

    # sigma as a permutation of CPP, for its cycle type
    sig = {c: sigma(c, pi) for c in cpps}
    sig_ct = cycle_type(sig)

    # (2) S as a permutation of the ALCD set.
    #   d_B(c) = psi_B^{-1}(c);  S(d_B(c)) = psi_R^{-1}(c).
    S = {}
    for c in cpps:
        d, Sd = S_map(c, pi)
        S[d] = Sd
    # sanity: S is a permutation of the ALCD set (image == domain, bijective)
    S_is_perm = (set(S.keys()) == set(S.values())) and len(set(S.values())) == len(S)
    S_ct = cycle_type(S)

    cyc_ok = (S_ct == sig_ct)
    all_inv_ok &= inv_ok
    all_cyc_ok &= cyc_ok
    tag = "".join(map(str, pi))
    print(f"\n  pi={tag}")
    print(f"    sigma_inv inverts sigma (both sides): {inv_ok}")
    print(f"    S is a permutation of ALCD(pi):       {S_is_perm}  (|ALCD|={len(S)})")
    print(f"    cycletype(sigma) = {dict(sorted(sig_ct.items()))}")
    print(f"    cycletype(S)     = {dict(sorted(S_ct.items()))}")
    print(f"    conjugacy prediction cycletype(S)==cycletype(sigma): {cyc_ok}")

print("\n" + "=" * 72)
print(f"  ALL sigma_inv checks: {all_inv_ok}")
print(f"  ALL conjugacy cycle-type matches: {all_cyc_ok}")
print("=" * 72)
