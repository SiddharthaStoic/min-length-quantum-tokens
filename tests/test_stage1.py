from collections import Counter
from fractions import Fraction

import numpy as np
import pytest

from qtoken import f2, formulas, montecarlo, statevector


@pytest.mark.parametrize("n,percent", [(4, 70.3), (8, 80.6), (16, 72.2), (32, 52.4)])
def test_preliminary_numbers(n, percent):
    assert round(100 * formulas.honest(n, 0.02), 1) == percent


def test_worked_example_in_learn_md():
    q = Fraction(98, 100) ** 4
    by_hand = (q + (1 - q) * Fraction(3, 15)) * Fraction(3, 4)
    assert formulas.honest(4, 0.02) == pytest.approx(float(by_hand), abs=1e-14)


def test_odd_n_rejected():
    with pytest.raises(ValueError):
        formulas.honest(5, 0.1)


@pytest.mark.parametrize("n,count", [(2, 3), (4, 35), (6, 1395)])
def test_all_subspaces_enumerated_once(n, count):
    spaces = {tuple(f2.span(b)) for b in f2.all_subspaces(n, n // 2)}
    assert len(spaces) == count == sum(1 for _ in f2.all_subspaces(n, n // 2))
    assert all(len(s) == 2 ** (n // 2) for s in spaces)


def test_random_subspaces_are_uniform():
    N = 70_000
    R = f2.random_subspaces(np.random.default_rng(1), N, 4, 2)
    counts = Counter(tuple(f2.span([int(x) for x in r])) for r in R)
    assert len(counts) == 35
    chi2 = sum((c - N / 35) ** 2 / (N / 35) for c in counts.values())
    assert chi2 < 65.2  # 99.9% point of chi-square with 34 degrees of freedom


@pytest.mark.parametrize("n", [2, 4, 8, 32])
def test_samplers_and_membership_agree(n):
    rng = np.random.default_rng(2)
    R = f2.random_subspaces(rng, 5000, n, n // 2)
    a, b = f2.sample_span(rng, R), f2.sample_perp(rng, R, n)
    assert f2.in_span(R, a).all() and f2.in_perp(R, b).all()
    assert not f2.parity(a & b).any()  # A and A-perp are orthogonal


def test_membership_matches_brute_force():
    rng = np.random.default_rng(3)
    R = f2.random_subspaces(rng, 200, 6, 3)
    for r in R:
        basis = [int(x) for x in r]
        A, P = set(f2.span(basis)), set(statevector.perp_elements(basis, 6))
        y = np.arange(64, dtype=np.uint64)
        RR = np.repeat(r[None], 64, axis=0)
        assert set(np.flatnonzero(f2.in_span(RR, y))) == A
        assert set(np.flatnonzero(f2.in_perp(RR, y))) == P


@pytest.mark.parametrize("n", [2, 4, 6, 8, 10])
def test_hadamard_turns_A_into_A_perp(n):
    for r in f2.random_subspaces(np.random.default_rng(4), 20, n, n // 2):
        basis = [int(x) for x in r]
        want = np.zeros(2**n)
        want[statevector.perp_elements(basis, n)] = 2 ** (-n / 4)
        assert np.allclose(statevector.hadamard_all(statevector.token_state(basis, n), n), want)


@pytest.mark.parametrize("n", [2, 4])
@pytest.mark.parametrize("p", [0.0, 0.02, 0.3, 0.5])
def test_formula_equals_average_over_every_subspace(n, p):
    v = [statevector.honest_for_subspace(b, n, p) for b in f2.all_subspaces(n, n // 2)]
    assert np.allclose(np.mean(v, axis=0), formulas.honest(n, p), atol=1e-12)


def test_signing_destroys_the_token():
    # After signing 0, H + measure gives a uniformly random string: no better than chance.
    for b in f2.all_subspaces(4, 2):
        assert statevector.reuse_after_signing(b, 4) == pytest.approx(3 / 16)


def test_attacks_by_exact_counting():
    # n=4, noiseless: count over every A, every signature a, every allowed guess b.
    blind = informed = Fraction(0)
    spaces = list(f2.all_subspaces(4, 2))
    for basis in spaces:
        perp = set(statevector.perp_elements(basis, 4)) - {0}
        for a in f2.span(basis):
            if a == 0:
                continue
            ok = [b for b in range(1, 16) if (int(a) & b).bit_count() % 2 == 0]
            blind += Fraction(len(perp), 15) / 4
            informed += Fraction(len(perp & set(ok)), len(ok)) / 4
    assert float(blind / len(spaces)) == pytest.approx(formulas.blind_attack(4, 0.0))
    assert float(informed / len(spaces)) == pytest.approx(formulas.informed_attack(4, 0.0))


def test_monte_carlo_is_reproducible():
    assert montecarlo.simulate(8, 0.02, 2000, [1]) == montecarlo.simulate(8, 0.02, 2000, [1])
