import numpy as np
import pytest

from qtoken import f2, formulas as F, optimal as O, targets as T


@pytest.mark.parametrize("n", [2, 4, 6])
def test_rho_bar_formula_matches_enumeration(n):
    assert np.allclose(O.rho_bar(n), O.rho_bar_enumerated(n), atol=1e-14)


@pytest.mark.parametrize("n", [2, 4, 6, 8, 10])
def test_optimal_value_and_direction(n):
    w, V = np.linalg.eigh(O.rho_bar(n))
    assert w[-1] == pytest.approx(F.coset_optimal_attack(n), abs=1e-13)
    assert abs(V[:, -1] @ O.optimal_fiducial(n)) == pytest.approx(1, abs=1e-10)  # |0..0> + |+..+>


def test_dual_certificate_brute_force_n4():
    """Every reward operator Q_xy is below (0.4 / 16) * I, so no attack beats 0.4."""
    Q = O.reward_operators(4, "coset")
    tops = [np.linalg.eigvalsh(Q[x, y]).max() for x in range(16) for y in range(16)]
    assert 16 * max(tops) == pytest.approx(0.4, abs=1e-12)
    assert np.ptp(tops) < 1e-12  # all equivalent under Pauli shifts


def test_optimal_attack_circuit():
    keys = [(b, s, t) for b in f2.all_subspaces(2, 1) for s in range(4) for t in range(4)]
    assert np.allclose(O.bell_attack_success(2, keys), 2 / 3)
    keys = [(b, s, t) for b in list(f2.all_subspaces(4, 2))[:4] for s in range(16) for t in range(16)]
    assert np.allclose(O.bell_attack_success(4, keys), 0.4)


@pytest.mark.parametrize("n", [2, 4, 8, 16])
def test_product_attack(n):
    guess = 2.0 ** -(n // 2)
    assert O.product_attack(n, 0.0) == pytest.approx(guess)  # computational basis: same as guessing
    assert O.product_attack(n, np.pi / 4) == pytest.approx(guess)  # Hadamard basis: same
    assert guess <= O.best_product_attack(n)[1] <= F.coset_optimal_attack(n)


def test_product_attack_closed_form_n4():
    c, s = np.cos(0.3), np.sin(0.3)
    w = np.array([c ** (4 - bin(x).count("1")) * s ** bin(x).count("1") for x in range(16)])
    assert O.product_attack(4, 0.3) == pytest.approx(w @ O.rho_bar_enumerated(4) @ w)


def test_pgm_n2_from_definition():
    Q = O.reward_operators(2, "coset")
    assert np.allclose(Q.sum(axis=(0, 1)), np.eye(4))  # so the PGM operators are just Q_xy
    assert sum(np.sum(Q[x, y] * Q[x, y]) for x in range(4) for y in range(4)) == pytest.approx(O.pgm_attack(2))
    assert O.pgm_attack(4) == pytest.approx(np.sum(O.rho_bar_enumerated(4) ** 2))


@pytest.mark.parametrize("token,value", [("coset", 2 / 3), ("subspace", 8 / 9)])
def test_sdp_n2(token, value):
    lo, hi = O.solve_sdp(O.reward_operators(2, token))
    assert lo <= hi + 1e-9 and lo == pytest.approx(value, abs=1e-6) and hi == pytest.approx(value, abs=1e-6)


def test_optimal_between_one_and_two_times_guessing():
    for n in range(2, 64, 2):
        g = F.coset_attack(n, 0.0)
        assert g < F.coset_optimal_attack(n) < 2 * g


def test_user_claim_threshold():
    n, p, p_plain = T.shortest(0.90, 0.01, "coset_guess_noisy")
    assert n == 14 and 0.0075 < p < 0.0076 and p_plain == pytest.approx(1 - 0.9 ** (1 / 14))
    assert F.honest_coset(14, p) == pytest.approx(0.90)
    assert F.honest_coset(12, 0.0) * 2.0**-6 > 0.01  # k = 6 can never reach 1%


@pytest.mark.parametrize("token", ["coset", "subspace"])
def test_p_max_solves_honest_formula(token):
    for n in (8, 14, 16, 20):
        p = T.p_max(n, 0.9, token)
        assert T.HONEST[token](n, p) == pytest.approx(0.9)
