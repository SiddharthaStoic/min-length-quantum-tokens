"""The forgery bound proof (LEARN.md appendix), step by step, at small n."""
import numpy as np
import pytest

from qtoken import optimal as O, tolerant as T
from stages.proof_checks import W, shifted_sum


def test_step1_covariance_and_step3_covering_n4():
    n, t = 4, 1
    Q = O.reward_operators(n, "coset", t)
    for x in range(16):
        for y in range(16):
            assert np.allclose(Q[x, y], W(x, y, n) @ Q[0, 0] @ W(x, y, n).T, atol=1e-15)
    assert np.linalg.eigvalsh(2.0**-n * shifted_sum(n, t) - Q[0, 0]).min() > -1e-12


@pytest.mark.parametrize("n,t", [(4, 1), (6, 1), (6, 2), (8, 1)])
def test_chain(n, t):
    k, V = n // 2, T.volume(n, t)
    _, _, r, u = O._parts(n)
    dd = (2**k - 1) / (2**k + 1)
    lam = np.linalg.eigvalsh(shifted_sum(n, t)).max()
    exact = T.exact_tables(n, [t], [0.02])[0]["coset_optimal"]
    step5 = 2.0**-k * ((1 + dd) * T.gram_top(n, t)[0] + V * V * (r - u))
    step6 = 2 * V * 2**k * (1 + V * 2.0**-k) / (2**k + 1) ** 2 + 2.0**-k * V * V * (r - u)
    assert exact <= lam + 1e-12 <= step5 + 2e-12 <= step6 + 3e-12


def test_step6_algebra():
    for k in range(1, 20):
        d, a2 = (2**k - 1) / (2**k + 1), 1 / (2 + 2.0 ** (1 - k))
        assert (1 + d) * a2 == pytest.approx(2.0 ** (2 * k) / (2**k + 1) ** 2)
