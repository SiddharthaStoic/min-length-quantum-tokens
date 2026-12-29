"""Checks of statements the poster makes about the literature."""
from fractions import Fraction

from qtoken.formulas import coset_optimal_attack


def gaussian_binomial(n, k):
    num = den = 1
    for i in range(k):
        num *= 2 ** (n - i) - 1
        den *= 2 ** (i + 1) - 1
    return num // den


def schleppy_soljanin_swanson(m):
    """Theorem 2 of arXiv 2410.08160: the exact optimum of their two-player coset-guessing game."""
    s = sum(2 ** (k * k) * gaussian_binomial(m, k) ** 2 * Fraction(1, 2 ** k) for k in range(m + 1))
    return s / gaussian_binomial(2 * m, m)


def test_two_player_game_value_equals_single_holder_optimum():
    for m in range(1, 13):
        assert schleppy_soljanin_swanson(m) == Fraction(2, 2 ** m + 1)
        assert abs(float(schleppy_soljanin_swanson(m)) - coset_optimal_attack(2 * m)) < 1e-15
