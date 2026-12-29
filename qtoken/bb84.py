"""BB84 comparison token (in the style of the BB84-based tokens of arXiv 2105.05016; our own model).

Key: for each of n qubits a bit x_i and a basis theta_i, both uniform. Qubit i is |x_i> (theta=0)
or H|x_i> (theta=1). Sign b: measure every qubit in basis b (H first if b = 1). The verifier checks
only the positions with theta_i = b, and accepts if at most t of them are wrong.

Honest, independent flips at rate p: each qubit is checked AND flipped with probability p/2, so
    honest = P(Binomial(n, p/2) <= t)                      (exact)

Forgery (noiseless attacker, one token, outputs strings a for sign 0 and c for sign 1):
* The accept operator for outputs (a, c) is Q_ac = X^a Z^c Q_00 Z^c X^a, so the optimum is EXACTLY
  2^n lambda_max(Q_00), reached by the POVM 2^-n |psi_ac><psi_ac| (Pauli-covariant).
* Per qubit, "correct" is G = (|0><0| + |+><+|)/4 and "wrong" is I/2 - G. G has eigenvalues
  cos^2(pi/8)/2 and sin^2(pi/8)/2 in ONE basis, so for the relaxed rule "at most 2t wrong in total"
  everything is diagonal in that basis and lambda_max gives exactly
    P(Binomial(n, sin^2(pi/8)) <= 2t)                       (exact for the relaxed rule)
  which is a PROVED UPPER BOUND for the real rule (at most t per sign implies at most 2t in total).
* Strict (t = 0): cos^2(pi/8)^n, exact. Measure-then-guess (measure in Z, send it for both): (3/4)^n.
* Best found: the Breidbart attack (measure every qubit at angle pi/8, send the result for both).
"""
from functools import lru_cache
from math import comb, cos, pi, sin

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

C = cos(pi / 8) ** 2  # 0.8536: per-qubit optimum
S = sin(pi / 8) ** 2  # 0.1464


def strict_optimum(n):
    return C**n


def measure_then_guess(n):
    return 0.75**n


def honest(n, t, p):
    return float(binom.cdf(t, n, p / 2))


def forgery_upper(n, t):
    return float(binom.cdf(2 * t, n, S))


def breidbart(n, t):
    """Exact success of the Breidbart product attack: each qubit is wrong with probability S,
    independently of theta; wrong positions must number <= t among theta=0 AND among theta=1."""
    tot = 0.0
    for i in range(t + 1):
        for j in range(t + 1):
            if i + j <= n:
                tot += comb(n, i) * comb(n - i, j) * (S / 2) ** (i + j) * C ** (n - i - j)
    return tot


def _ops():
    k0 = np.array([[1.0, 0], [0, 0]])
    k1 = np.array([[0, 0], [0, 1.0]])
    p = np.full((2, 2), 0.5)
    m = np.array([[0.5, -0.5], [-0.5, 0.5]])
    return (k0 + p) / 4, k1 / 4, m / 4  # G (correct, either basis), B0 (wrong, theta=0), B1 (wrong, theta=1)


@lru_cache(maxsize=None)
def exact_optimum(n, t):
    """2^n lambda_max(Q_00) for the real rule (<= t wrong per sign), by building Q_00 (n <= 10)."""
    G, B0, B1 = _ops()
    T = {(0, 0): np.ones((1, 1))}
    for _ in range(n):
        new = {}
        for (i, j), M in T.items():
            for (di, dj), A in (((0, 0), G), ((1, 0), B0), ((0, 1), B1)):
                key = (i + di, j + dj)
                if key[0] <= t and key[1] <= t:
                    new[key] = new.get(key, 0) + np.kron(M, A)
        T = new
    Q = sum(T.values())
    return float(2**n * np.linalg.eigvalsh(Q).max())


def relaxed_exact(n, t):
    """Same construction for the relaxed rule (<= 2t wrong in total); should equal forgery_upper."""
    G, B0, B1 = _ops()
    B = B0 + B1
    T = {0: np.ones((1, 1))}
    for _ in range(n):
        new = {}
        for w, M in T.items():
            for dw, A in ((0, G), (1, B)):
                if w + dw <= 2 * t:
                    new[w + dw] = new.get(w + dw, 0) + np.kron(M, A)
        T = new
    return float(2**n * np.linalg.eigvalsh(sum(T.values())).max())


def t_max(n, a):
    """Largest t whose proved forgery bound is <= a (-1 if none)."""
    t = -1
    while 2 * (t + 1) <= n and forgery_upper(n, t + 1) <= a:
        t += 1
    return t


def p_limit(n, t, h):
    """Largest p with honest >= h."""
    if t < 0:
        return 0.0
    if honest(n, t, 1.0) >= h:
        return 1.0
    return brentq(lambda p: honest(n, t, p) - h, 1e-12, 1.0, xtol=1e-14)


def asymptotic_noise_limit():
    """Long-key limit of this rule with this bound: forgery small needs 2t/n < S, honest needs
    t/n > p/2, so p < S = sin^2(pi/8) = 14.6%. An estimate of the trend, not a finite-n result."""
    return S
