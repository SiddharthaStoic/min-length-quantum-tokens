from collections import Counter
from fractions import Fraction

import numpy as np
import pytest

from qtoken import attacks, f2, formulas as F, independent, montecarlo, statevector

b = lambda s: int(s, 2)


def test_identity_used_in_learn_md():
    for k in range(1, 33):
        assert Fraction(2**k - 1, 2 ** (2 * k) - 1) == Fraction(1, 2**k + 1)


@pytest.mark.parametrize("n", [2, 4, 8, 16, 32])
@pytest.mark.parametrize("p", [0.0, 0.02, 0.1])
def test_zero_rule_is_the_only_honest_difference(n, p):
    assert F.honest(n, p) == pytest.approx(F.honest_coset(n, p) * (1 - 2.0 ** -(n // 2)))
    assert F.honest_coset(n, p) == F.honest_subspace_accept_zero(n, p)


@pytest.mark.parametrize("p", [0.001, 0.02, 0.1, 0.3])
def test_coset_honest_has_no_peak(p):
    h = [F.honest_coset(n, p) for n in range(2, 80, 2)]
    assert all(x > y for x, y in zip(h, h[1:]))


def test_worked_example_in_learn_md():
    A = [b("0000"), b("1100"), b("0110"), b("1010")]
    perp = [y for y in range(16) if all((y & a).bit_count() % 2 == 0 for a in A)]
    assert sorted(perp) == sorted([b("0000"), b("1110"), b("0001"), b("1111")])
    s, s2 = b("0001"), b("1000")
    assert sorted(a ^ s for a in A) == sorted([b("0001"), b("1101"), b("0111"), b("1011")])
    valid1 = [y ^ s2 for y in perp]
    assert sorted(valid1) == sorted([b("1000"), b("0110"), b("1001"), b("0111")])
    x = b("0001")
    assert sum((x & y).bit_count() % 2 == 0 for y in valid1) == 2  # only half are orthogonal to x


@pytest.mark.parametrize("n", [2, 4, 6])
def test_hadamard_maps_coset_to_shifted_perp(n):
    rng = np.random.default_rng(5)
    for r in f2.random_subspaces(rng, 10, n, n // 2):
        basis = [int(x) for x in r]
        s, s2 = (int(v) for v in rng.integers(0, 2**n, 2))
        out = statevector.hadamard_all(statevector.coset_state(basis, n, s, s2), n)
        want = np.zeros(2**n)
        want[statevector.perp_elements(basis, n) ^ s2] = 1
        assert np.allclose(np.abs(out) ** 2, want / want.sum())


@pytest.mark.parametrize("n", [2, 4])
@pytest.mark.parametrize("p", [0.02, 0.3])
def test_coset_formula_equals_average_over_every_key(n, p):
    v = [statevector.honest_for_coset(bs, n, s, t, p) for bs in f2.all_subspaces(n, n // 2)
         for s in range(2**n) for t in range(2**n)]
    m = np.mean(v, axis=0)
    assert np.allclose(m[:2], F.honest_coset(n, p), atol=1e-12)
    assert np.allclose(m[2:], F.honest_coset(n, p, True), atol=1e-12)


def test_best_guess_subspace_is_the_orthogonal_guess():
    for n in (2, 4, 6):
        assert attacks.best_guess_subspace(n) == pytest.approx(F.informed_attack(n, 0.0), abs=1e-13)


def test_best_guess_coset_by_brute_force_n4():
    """No shortcuts: loop over every subspace and every pair of shifts."""
    n, k = 4, 2
    W = np.zeros((16, 16))
    keys = 0
    for bs in f2.all_subspaces(n, k):
        A, P = f2.span(bs), statevector.perp_elements(bs, n)
        for s in range(16):
            for t in range(16):
                u, v = np.zeros(16), np.zeros(16)
                u[A ^ s], v[P ^ t] = 2.0**-k, 1
                W += np.outer(u, v)
                keys += 1
    assert (W / keys).max(axis=1).sum() == pytest.approx(0.25)
    assert attacks.best_guess_coset(4) == pytest.approx(0.25)


def test_independent_sampler_is_uniform_and_full_rank():
    N = 70_000
    V = independent.sample_basis(np.random.Generator(np.random.Philox(9)), N, 4, 2)
    counts = Counter(tuple(f2.span([int(x) for x in r])) for r in V)
    assert len(counts) == 35
    assert sum((c - N / 35) ** 2 / (N / 35) for c in counts.values()) < 65.2
    assert (f2.rref_batch(independent.sample_basis(np.random.Generator(np.random.Philox(3)),
                                                   2000, 32, 16), 32)[1] == 16).all()


def test_independent_membership_agrees():
    rng = np.random.default_rng(6)
    V = independent.sample_basis(rng, 3000, 8, 4)
    g = f2.sample_perp(rng, f2.rref_batch(V, 8)[0], 8)
    assert independent.orthogonal_to_all(V, g).all()


def test_zero_is_valid_for_both_messages_without_the_rule():
    for bs in f2.all_subspaces(4, 2):
        assert 0 in f2.span(bs) and 0 in statevector.perp_elements(bs, 4)


def test_coset_simulation_reproducible():
    assert montecarlo.simulate_coset(8, .02, 2000, [1]) == montecarlo.simulate_coset(8, .02, 2000, [1])
