"""Shortest key, and highest tolerable noise, for a pair of targets (honest >= h, attack <= a)."""
import numpy as np

from . import formulas as F

# Attack models: (token, description, chance that BOTH signatures are valid, as a function of n and p)
ATTACKS = {
    "coset_guess_noisy": ("coset", "measure honestly, then guess; attacker has the same noise",
                          lambda n, p: F.coset_attack(n, p)),
    "coset_guess_noiseless": ("coset", "measure honestly, then guess; attacker noiseless",
                              lambda n, p: F.coset_attack(n, 0.0)),
    "coset_optimal": ("coset", "best possible attack (Stage 3, exact)", lambda n, p: F.coset_optimal_attack(n)),
    "subspace_guess_noisy": ("subspace", "measure honestly, then orthogonal guess; same noise",
                             lambda n, p: F.informed_attack(n, p)),
    "subspace_guess_noiseless": ("subspace", "measure honestly, then orthogonal guess; noiseless",
                                 lambda n, p: F.informed_attack(n, 0.0)),
}
HONEST = {"coset": F.honest_coset, "subspace": F.honest}


def p_max(n, h, token, lucky=True):
    """Largest p with honest(n, p) >= h. Exact: the honest formulas can be solved for q = (1-p)^n.

    honest_coset = 1 - (1-q) c with c = 2^k/(2^k+1); the subspace one has an extra (1 - 2^-k).
    lucky=False drops the lucky-error term, i.e. uses c = 1. Returns None if impossible.
    """
    k = n // 2
    c = 2**k / (2**k + 1) if lucky else 1.0
    target = h / (1 - 2.0**-k) if token == "subspace" else h
    if target > 1:
        return None
    q_min = 1 - (1 - target) / c
    return 1.0 if q_min <= 0 else 1 - q_min ** (1 / n)


def shortest(h, a, model, lengths=range(2, 130, 2)):
    """Shortest n that meets both targets for SOME noise level, and the highest such noise.

    Honest success falls with n, so the shortest workable n also allows the most noise.
    A noisy attacker gets weaker as p grows, so checking the attack at p_max is enough.
    """
    token, _, attack = ATTACKS[model]
    for n in lengths:
        p = p_max(n, h, token)
        if p is not None and attack(n, p) <= a:
            return n, p, p_max(n, h, token, lucky=False)
    return None, None, None


def every_lower_p_works(h, a, model, p_top, points=400):
    """Check that below the threshold, some tested length always meets both targets."""
    token, _, attack = ATTACKS[model]
    hon = HONEST[token]
    for p in np.linspace(0, p_top, points):
        # tolerance 1e-12: at p = p_top itself honest equals h up to rounding
        if not any(hon(n, p) >= h - 1e-12 and attack(n, p) <= a for n in range(2, 130, 2)):
            return False
    return True
