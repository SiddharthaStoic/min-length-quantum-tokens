import numpy as np
import pytest

from qtoken import f2, formulas as F, optimal as O, statevector, tolerant as T


def test_t0_reproduces_earlier_stages():
    for r in T.exact_tables(4, [0], [0.02]) + T.exact_tables(6, [0], [0.02]):
        n = r["n"]
        assert r["coset_optimal"] == pytest.approx(F.coset_optimal_attack(n))
        assert r["coset_guess"] == pytest.approx(F.coset_attack(n, 0.0))
        assert r["coset_honest_0.02"] == pytest.approx(F.honest_coset(n, 0.02))
        assert r["subspace_honest_0.02"] == pytest.approx(F.honest(n, 0.02))
        assert r["subspace_guess"] == pytest.approx(F.informed_attack(n, 0.0))


def test_exact_optimum_matches_sdp_with_tolerance():
    exact = T.exact_tables(4, [1], [0.02])[0]["coset_optimal"]
    lo, hi = O.solve_sdp(O.reward_operators(4, "coset", 1))
    assert lo == pytest.approx(exact, abs=1e-6) and hi == pytest.approx(exact, abs=1e-6)


@pytest.mark.parametrize("n", [2, 4, 6])
def test_bounds_bracket_exact_values(n):
    for r in T.exact_tables(n, range(0, min(n, 3) + 1), [0.005, 0.05]):
        t = r["t"]
        assert T.forgery_upper(n, t)[0] >= r["coset_optimal"] - 1e-12
        lo, hi = T.guess_bounds(n, t)
        assert lo - 1e-12 <= r["coset_guess"] <= hi + 1e-12
        for p in (0.005, 0.05):
            lo, hi = T.honest_bounds(n, t, p)
            assert lo - 1e-12 <= r[f"coset_honest_{p}"] <= hi + 1e-12
        assert r["coset_guess"] <= r["coset_family"] <= r["coset_optimal"] + 1e-12


def test_grow_is_hamming_distance():
    n = 4
    S = np.zeros((1, 16), bool)
    S[0, [3, 12]] = True
    for t in range(4):
        want = [min(bin(x ^ 3).count("1"), bin(x ^ 12).count("1")) <= t for x in range(16)]
        assert list(T._grow(S, n, t)[0]) == want


def test_per_key_code_matches_enumeration():
    n, t = 4, 1
    B = T.ball(n, t)
    wts = np.bitwise_count(B).astype(int)
    R = f2.rref_batch(f2.all_subspaces_array(n, 2), n)[0]
    s = [T.key_sample(np.random.default_rng(0), n, t, [], 1, B, wts, True, R=r) for r in R]
    ex = T.exact_tables(n, [t], [0.02])[0]
    assert np.mean([x["guess"] for x in s]) == pytest.approx(ex["coset_guess"])
    K = np.mean([x["K"] for x in s], axis=0)
    assert T.best_direction(K, T.family_gram(n, t))[0] == pytest.approx(ex["coset_family"])


def test_family_gram():
    U = T.family_basis(6, 2)
    assert np.allclose(U.T @ U, T.family_gram(6, 2))


def test_perp_basis():
    rng = np.random.default_rng(3)
    for R in f2.random_subspaces(rng, 20, 10, 5):
        P = T.perp_basis(R, 10)
        assert len(P) == 5 and f2.in_perp(np.repeat(R[None], 5, axis=0), P).all()
        assert (f2.rref_batch(P[None], 10)[1] == 5).all()


def test_subspace_rule_rejects_strings_only_near_zero():
    """t = 1: the all-zero string (distance 0 from 0, which is in every A) must be accepted
    only when A has a NONZERO element within distance 1 of it, i.e. of weight 1."""
    n = 4
    inA, _ = T._membership(n)
    Anz = inA.copy()
    Anz[:, 0] = False
    accept = T._grow(Anz, n, 1)
    for row, acc in zip(inA, accept):
        weight1 = any(row[1 << i] for i in range(n))
        assert acc[0] == weight1


def test_krawtchouk():
    n = 6
    for w in range(4):
        for x in range(n + 1):
            e = (1 << x) - 1
            direct = sum((-1) ** bin(f & e).count("1") for f in range(64) if bin(f).count("1") == w)
            assert T.krawtchouk(n, w, x) == direct


def test_worked_example_in_learn_md():
    """A = {0000,1100,0110,1010}, s = 0001, t = 1: 12 of the 16 strings are accepted for message 0."""
    b = lambda s: int(s, 2)
    valid = [b(x) ^ b("0001") for x in ("0000", "1100", "0110", "1010")]
    accepted = {v ^ (1 << i) for v in valid for i in range(4)} | set(valid)
    assert len(accepted) == 12 and b("0000") in accepted
