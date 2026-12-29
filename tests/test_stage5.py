from functools import lru_cache

import pytest

from qtoken import design as D, tolerant as T

N_MAX = 40  # enough for every case below (the answers have n <= 34)


@lru_cache(maxsize=None)
def upper(n, t):
    return T.forgery_upper(n, t)[0]


@pytest.fixture(scope="module")
def table():
    return {n: D.bounds_for_n(n, 0.01) for n in range(2, N_MAX + 1, 2)}


def brute(p, h, a):
    for n in range(2, N_MAX + 1, 2):
        for t in range(min(n, 8) + 1):
            if D.honest_lower(n, t, p) >= h and upper(n, t) <= a:
                return n, t
    return None, None


@pytest.mark.parametrize("p", [0.001, 0.005, 0.02, 0.03])
def test_shortest_matches_brute_force(p, table):
    assert D.shortest(p, 0.9, 0.01, table)[:2] == brute(p, 0.9, 0.01)


def test_stage4_answer_reproduced(table):
    assert D.shortest(0.02, 0.9, 0.01, table)[:2] == (26, 1)


def test_p_limit_solves_equation():
    p = D.p_limit(26, 1, 0.9)
    assert D.honest_lower(26, 1, p) == pytest.approx(0.9, abs=1e-10)
    assert D.honest_lower(26, 1, p * 0.999) > 0.9 > D.honest_lower(26, 1, p * 1.001)


def test_bounds_increase_with_t():
    for n in (20, 36, 100):
        b = D.bounds_for_n(n, 0.5)
        assert all(x <= y for x, y in zip(b, b[1:]))


def test_ceiling_is_where_entropy_is_one_half():
    tau = D.asymptotic_noise_limit()
    assert abs(D.binary_entropy(tau) - 0.5) < 1e-12
    assert 0.1100 < tau < 0.1101


def test_proved_bound_never_allows_more_than_a_real_attack(table):
    # the proof cannot permit a tolerance at which the simple attack already forges > 1%
    for n in range(2, N_MAX + 1, 2):
        assert D.t_max(table[n], 0.01) <= D.simple_attack_t_limit(n, 0.01)


def test_simple_attack_limit_matches_float_formula():
    for n in (16, 26, 34, 64):
        t = D.simple_attack_t_limit(n, 0.01)
        assert T.guess_bounds(n, t)[0] <= 0.01 < T.guess_bounds(n, t + 1)[0]
