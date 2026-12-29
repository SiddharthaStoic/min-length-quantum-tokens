"""Stage 5: shortest (n, t) meeting honest >= h and forgery <= a, using PROVED bounds only.

honest lower bound : P(at most t of the n bits flip)            (Stage 4, exact binomial)
forgery upper bound: tolerant.forgery_upper(n, t)                (Stage 4 proof; any attack)
The forgery bound does not depend on p, and grows with t, so for each n there is a largest
allowed tolerance t_max(n). A design (n, t) works at p iff t <= t_max(n) and the honest bound holds.
"""
from math import comb

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

from . import tolerant as T


def bounds_for_n(n, a_max):
    """Forgery upper bounds for t = 0, 1, ... until the bound exceeds a_max (or V >= 2^k)."""
    out, t = [], 0
    while t <= n and T.volume(n, t) < 2 ** (n // 2):
        b = T.forgery_upper(n, t)[0]
        out.append(b)
        if b > a_max:
            break
        t += 1
    return out


def t_max(bounds, a):
    """Largest t whose forgery bound is <= a, or -1 if even t = 0 fails."""
    ok = [t for t, b in enumerate(bounds) if b <= a]
    return max(ok) if ok else -1


def honest_lower(n, t, p):
    return binom.cdf(t, n, p)


def p_limit(n, t, h):
    """Largest p with P(at most t flips) >= h (the honest lower bound is decreasing in p)."""
    if t < 0:
        return 0.0
    if honest_lower(n, t, 0.5) >= h:
        return 0.5
    return brentq(lambda p: honest_lower(n, t, p) - h, 1e-12, 0.5, xtol=1e-14)


def shortest(p, h, a, table):
    """table: {n: forgery bounds list}. Returns the shortest n, its smallest workable t, and t_max."""
    for n in sorted(table):
        tm = t_max(table[n], a)
        for t in range(0, tm + 1):
            if honest_lower(n, t, p) >= h:
                return n, t, tm
    return None, None, None


def asymptotic_noise_limit():
    """Rough long-key limit of this design rule. The bound is about 2V/2^k, with V ~ 2^(n H(t/n)),
    so forgery stays small only if H(t/n) < 1/2, i.e. t/n < tau with H(tau) = 1/2. For large n
    the flips concentrate near p n, so honest success needs p < t/n. Hence p must be below tau.
    An estimate of where the trend goes, not a proved threshold."""
    H = lambda x: -x * np.log2(x) - (1 - x) * np.log2(1 - x)
    return brentq(lambda x: H(x) - 0.5, 1e-6, 0.5)


def binary_entropy(x):
    return float(-x * np.log2(x) - (1 - x) * np.log2(1 - x))


def simple_attack_t_limit(n, a):
    """Smallest t at which even measure-then-guess PROVABLY forges with probability > a, minus one.

    Uses the lower bound of tolerant.guess_bounds, V/2^k - C(V,2)/(2^k (2^k+1)), in exact integer
    arithmetic (V gets too big for floats). Any design with t above this value fails for every
    proof technique, because a concrete attack already beats the target."""
    from fractions import Fraction
    k, a, t = n // 2, Fraction(a).limit_denominator(10**9), 0
    while t <= n:
        V = sum(comb(n, i) for i in range(t + 1))
        if Fraction(V * (2**k + 1) - comb(V, 2), 2**k * (2**k + 1)) > a:
            return t - 1
        t += 1
    return n
