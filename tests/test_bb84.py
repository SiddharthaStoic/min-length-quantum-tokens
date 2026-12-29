"""BB84 comparison: formulas, the exact optimum, and the device circuits."""
import itertools
import warnings
from math import cos, pi

import numpy as np
import pytest

from qtoken import bb84 as B

warnings.filterwarnings("ignore")


def states(n):
    """All 4^n keys (x, theta) and their n-qubit states."""
    one = {(0, 0): np.array([1.0, 0]), (1, 0): np.array([0, 1.0]),
           (0, 1): np.array([1, 1]) / np.sqrt(2), (1, 1): np.array([1, -1]) / np.sqrt(2)}
    out = []
    for key in itertools.product([(0, 0), (1, 0), (0, 1), (1, 1)], repeat=n):
        v = np.ones(1)
        for q in reversed(key):  # qubit 0 = least significant
            v = np.kron(v, one[q])
        out.append((key, v))
    return out


def accepted(key, a, c, t):
    w0 = sum(1 for i, (x, th) in enumerate(key) if th == 0 and ((a >> i) & 1) != x)
    w1 = sum(1 for i, (x, th) in enumerate(key) if th == 1 and ((c >> i) & 1) != x)
    return w0 <= t and w1 <= t


def test_constants():
    assert np.isclose(B.C, (1 + 1 / np.sqrt(2)) / 2) and np.isclose(B.C, cos(pi / 8) ** 2)


@pytest.mark.parametrize("n,t", [(n, t) for n in range(1, 8) for t in range(3) if 2 * t <= n])
def test_relaxed_rule_closed_form(n, t):
    assert np.isclose(B.relaxed_exact(n, t), B.forgery_upper(n, t), atol=1e-12)


@pytest.mark.parametrize("n,t", [(n, t) for n in range(1, 9) for t in range(3) if 2 * t <= n])
def test_order_best_found_exact_bound(n, t):
    assert B.breidbart(n, t) <= B.exact_optimum(n, t) + 1e-12 <= B.forgery_upper(n, t) + 2e-12
    if t == 0:
        assert np.isclose(B.exact_optimum(n, 0), B.C**n)


@pytest.mark.parametrize("n,t", [(2, 0), (3, 1), (4, 1)])
def test_covariant_measurement_achieves_the_optimum(n, t):
    """Build the claimed optimal POVM and score it directly against the token rule."""
    G, B0, B1 = B._ops()
    T = {(0, 0): np.ones((1, 1))}
    for _ in range(n):
        new = {}
        for (i, j), M in T.items():
            for (di, dj), A in (((0, 0), G), ((1, 0), B0), ((0, 1), B1)):
                if i + di <= t and j + dj <= t:
                    new[(i + di, j + dj)] = new.get((i + di, j + dj), 0) + np.kron(A, M)  # qubit 0 = least significant
        T = new
    vals, vecs = np.linalg.eigh(sum(T.values()))
    psi = vecs[:, -1]
    X, Z = np.array([[0, 1], [1, 0.0]]), np.diag([1, -1.0])

    def pauli(a, c):
        P = np.ones((1, 1))
        for i in reversed(range(n)):
            P = np.kron(P, np.linalg.matrix_power(X, (a >> i) & 1) @ np.linalg.matrix_power(Z, (c >> i) & 1))
        return P

    vec = {(a, c): pauli(a, c) @ psi for a in range(2**n) for c in range(2**n)}
    total = sum(np.outer(v, v) for v in vec.values()) / 2**n
    assert np.allclose(total, np.eye(2**n))  # it is a measurement
    keys = states(n)
    win = sum(abs(v @ s) ** 2 / 2**n for (a, c), v in vec.items() for key, s in keys if accepted(key, a, c, t))
    assert np.isclose(win / 4**n, B.exact_optimum(n, t))


def test_honest_formula_by_simulation():
    rng = np.random.default_rng(1)
    n, t, p, m = 30, 1, 0.04, 200000
    checked = rng.random((m, n)) < 0.5
    flips = rng.random((m, n)) < p
    est = np.mean((checked & flips).sum(1) <= t)
    exact = B.honest(n, t, p)
    assert abs(est - exact) < 5 * np.sqrt(exact * (1 - exact) / m)


def test_shortest_design_at_2pct_is_76_2():
    def works(n, t):
        return B.honest(n, t, 0.02) >= 0.9 and B.forgery_upper(n, t) <= 0.01
    assert works(76, 2)
    assert not any(works(n, t) for n in range(1, 76) for t in range(n // 2 + 1))


def test_noiseless_bb84_circuit():
    from qtoken import circuits as C
    from qtoken import device as D
    from stages.stage6_bb84 import big_ideal, bb84_circuit, frame_errors
    cal = D.calibration("torino")
    rng = np.random.default_rng(2)
    n = 10
    x, th = 0b1011001110, 0b0110101001
    for b in (0, 1):
        comp = C.Compiled(cal, bb84_circuit(x, th, n, b), "device", seed=1).without(("1q", "2q", "idle", "readout"))
        res = C.AerSimulator(method="stabilizer").run(C.aer_circuit(comp, 0.0), shots=200, seed_simulator=1,
                                                      memory=True).result()
        obs = np.array([[ch == "1" for ch in s[::-1]] for s in res.get_memory()])
        chk = np.array([((th >> i) & 1) == b for i in range(n)])
        xb = np.array([(x >> i) & 1 for i in range(n)], bool)
        assert np.all(obs[:, chk] == xb[chk])
        ideal, _ = big_ideal(rng, x, th, n, b, 100)
        assert not frame_errors(comp, [0.0], 100, rng, ideal)[0.0].any()
