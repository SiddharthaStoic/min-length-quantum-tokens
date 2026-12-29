"""Monte Carlo: play the signing game many times, with a fresh random A every time."""
import numpy as np
from scipy.stats import binomtest

from . import f2, formulas


def noise(rng, N, n, p):
    e = np.zeros(N, dtype=np.uint64)
    for i in range(n):
        e |= (rng.random(N) < p).astype(np.uint64) << np.uint64(i)
    return e


def guess_orthogonal(rng, a, n):
    """Uniform nonzero string orthogonal to a (any nonzero string if a = 0)."""
    out = np.zeros_like(a)
    todo = np.arange(len(a))
    while todo.size:
        b = rng.integers(1, 2**n, size=todo.size, dtype=np.uint64)
        ok = ~f2.parity(a[todo] & b)
        out[todo[ok]] = b[ok]
        todo = todo[~ok]
    return out


def draw(n, p, trials, seed):
    """All random choices of one Stage 1 run, in the order they are drawn from ONE stream."""
    rng = np.random.default_rng(seed)
    R = f2.random_subspaces(rng, trials, n, n // 2)
    s0 = f2.sample_span(rng, R) ^ noise(rng, trials, n, p)
    s1 = f2.sample_perp(rng, R, n) ^ noise(rng, trials, n, p)
    blind = rng.integers(1, 2**n, size=trials, dtype=np.uint64)
    informed = guess_orthogonal(rng, s0, n)
    return R, s0, s1, blind, informed


def simulate(n, p, trials, seed):
    """Subspace token. Return {quantity: (successes, exact prediction)}. seed: a list of ints."""
    R, s0, s1, blind_guess, informed_guess = draw(n, p, trials, seed)
    ok0 = f2.in_span(R, s0) & (s0 != 0)
    ok1 = f2.in_perp(R, s1) & (s1 != 0)
    # The attacker sees only s0 (the noisy signature), never R.
    blind = f2.in_perp(R, blind_guess)
    informed = f2.in_perp(R, informed_guess)
    return {
        "honest_message0": (int(ok0.sum()), formulas.honest(n, p)),
        "honest_message1": (int(ok1.sum()), formulas.honest(n, p)),
        "blind_guess_valid": (int(blind.sum()), formulas.chance_valid_blind(n)),
        "blind_attack_both_valid": (int((ok0 & blind).sum()), formulas.blind_attack(n, p)),
        "informed_attack_both_valid": (int((ok0 & informed).sum()), formulas.informed_attack(n, p)),
    }


def simulate_coset(n, p, trials, seed):
    """Coset token, secret shifts s and s'. Three separate random streams:
    the key (A, s, s'), the honest device (measurement and noise), the attacker."""
    key, dev, att = [np.random.default_rng(c) for c in np.random.SeedSequence(seed).spawn(3)]
    R = f2.random_subspaces(key, trials, n, n // 2)
    s = key.integers(0, 2**n, size=trials, dtype=np.uint64)
    s2 = key.integers(0, 2**n, size=trials, dtype=np.uint64)

    x = f2.sample_span(dev, R) ^ s ^ noise(dev, trials, n, p)  # sign 0
    ok0 = f2.in_span(R, x ^ s)
    y = f2.sample_perp(dev, R, n) ^ s2 ^ noise(dev, trials, n, p)  # sign 1
    ok1 = f2.in_perp(R, y ^ s2)

    blind = f2.in_perp(R, att.integers(0, 2**n, size=trials, dtype=np.uint64) ^ s2)
    informed = f2.in_perp(R, guess_orthogonal(att, x, n) ^ s2)
    h, hz = formulas.honest_coset(n, p), formulas.honest_coset(n, p, reject_zero=True)
    g = formulas.coset_guess_valid(n)
    return {
        "honest_message0": (int(ok0.sum()), h),
        "honest_message1": (int(ok1.sum()), h),
        "honest_message0_zero_rejected": (int((ok0 & (x != 0)).sum()), hz),
        "blind_guess_valid": (int(blind.sum()), g),
        "informed_guess_valid": (int(informed.sum()), g),
        "blind_attack_both_valid": (int((ok0 & blind).sum()), h * g),
        "informed_attack_both_valid": (int((ok0 & informed).sum()), h * g),
    }


def summarise(successes, trials, exact):
    """Estimate, 95% Wilson interval, and exact binomial p-value against the formula."""
    t = binomtest(successes, trials, exact)
    ci = t.proportion_ci(0.95, method="wilson")
    return successes / trials, ci.low, ci.high, t.pvalue
