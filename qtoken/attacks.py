"""Exact best attack within one class: sign one message honestly (noiseless), then
make the best possible classical guess for the other, knowing the measured string x.

win = sum over x of  max over y of  P(x is a valid signature and y is a valid signature)
"""
import numpy as np

from . import f2


def _indicators(B, n):
    """For each subspace: which strings are in A, and which are in A-perp. (N, 2^n) each."""
    rows = np.arange(len(B))[:, None]
    inA = np.zeros((len(B), 2**n))
    inA[rows, f2.span_batch(B).astype(np.int64)] = 1
    inP = np.stack([f2.in_perp(B, np.full(len(B), y, dtype=np.uint64)) for y in range(2**n)],
                   axis=1).astype(float)
    return inA, inP


def best_guess_subspace(n, chunk=20000):
    """Matrix W[x, y] = P(x valid and y valid), averaged over every subspace."""
    k, B = n // 2, f2.all_subspaces_array(n, n // 2)
    W = np.zeros((2**n, 2**n))
    for i in range(0, len(B), chunk):
        inA, inP = _indicators(B[i:i + chunk], n)
        inA[:, 0] = inP[:, 0] = 0  # the all-zero string is rejected
        W += inA.T @ inP
    W *= 2.0**-k / len(B)  # each x in A is measured with chance 2^-k
    return W.max(axis=1).sum()


def best_guess_coset(n):
    """Same for coset tokens, averaged over every subspace AND every pair of shifts s, s'.

    Uses sum_s sum_s' (u_s outer v_s') = (sum_s u_s) outer (sum_s' v_s').
    """
    k, B = n // 2, f2.all_subspaces_array(n, n // 2)
    inA, inP = _indicators(B, n)
    x = np.arange(2**n)
    W = np.zeros((2**n, 2**n))
    for a, b in zip(inA, inP):
        W += np.outer(sum(a[x ^ s] for s in x), sum(b[x ^ s] for s in x))
    W *= 2.0**-k / (len(B) * 4**n)
    return W.max(axis=1).sum()
