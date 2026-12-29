"""Small-n check that keeps all 2^n quantum amplitudes and uses no counting formula."""
import numpy as np

from .f2 import span


def token_state(basis, n):
    """|A>: equal superposition over all strings in A."""
    psi = np.zeros(2**n)
    psi[span(basis)] = 1
    return psi / np.linalg.norm(psi)


def hadamard_all(psi, n):
    """Apply H to every qubit."""
    psi = psi.reshape((2,) * n)
    for ax in range(n):
        a, b = np.take(psi, 0, axis=ax), np.take(psi, 1, axis=ax)
        psi = np.stack([a + b, a - b], axis=ax) / np.sqrt(2)
    return psi.reshape(-1)


def flip_bits(prob, n, p):
    """Exact outcome distribution after each measured bit flips with probability p."""
    prob = prob.reshape((2,) * n)
    for ax in range(n):
        prob = (1 - p) * prob + p * np.flip(prob, axis=ax)
    return prob.reshape(-1)


def perp_elements(basis, n):
    """A-perp by brute force: test every string against every basis vector."""
    return np.array([y for y in range(2**n) if all((y & b).bit_count() % 2 == 0 for b in basis)])


def honest_for_subspace(basis, n, p):
    """(message 0, message 1) acceptance probability for one particular A."""
    psi = token_state(basis, n)
    out = []
    for state, valid in ((psi, span(basis)), (hadamard_all(psi, n), perp_elements(basis, n))):
        prob = flip_bits(np.abs(state) ** 2, n, p)
        out.append(prob[valid[valid != 0]].sum())
    return tuple(out)


def reuse_after_signing(basis, n):
    """Noiseless: sign 0, then try to sign 1 with the SAME, now collapsed, token.

    Returns P(second result is a nonzero element of A-perp).
    """
    probs = np.abs(token_state(basis, n)) ** 2
    good = perp_elements(basis, n)[1:]  # drop the zero string
    total = 0.0
    for a in np.flatnonzero(probs):
        collapsed = np.zeros(2**n)
        collapsed[a] = 1
        total += probs[a] * (hadamard_all(collapsed, n)[good] ** 2).sum()
    return total


def coset_state(basis, n, s, s2):
    """|A_{s,s'}> = sum over a in A of (-1)^(a.s') |a+s>, normalised."""
    A = span(basis)
    psi = np.zeros(2**n)
    # bitwise_count returns uint8: cast before 1 - 2x, or -1 wraps round to 255.
    psi[A ^ s] = 1 - 2 * (np.bitwise_count(A & s2) & 1).astype(np.int64)
    return psi / np.linalg.norm(psi)


def honest_for_coset(basis, n, s, s2, p, perp=None):
    """Acceptance for one key (A, s, s'): (msg0, msg1, msg0 zero rejected, msg1 zero rejected)."""
    perp = perp_elements(basis, n) if perp is None else perp
    psi = coset_state(basis, n, s, s2)
    out = []
    for state, valid in ((psi, span(basis) ^ s), (hadamard_all(psi, n), perp ^ s2)):
        prob = flip_bits(np.abs(state) ** 2, n, p)
        out.append((prob[valid].sum(), prob[valid[valid != 0]].sum()))
    return out[0][0], out[1][0], out[0][1], out[1][1]
