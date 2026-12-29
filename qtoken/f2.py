"""Linear algebra over F_2. A bit string is an unsigned integer; bit i is qubit i."""
from itertools import combinations, product

import numpy as np

ONE = np.uint64(1)


def parity(x):
    return (np.bitwise_count(x) & 1).astype(bool)


def lowest_bit(x):
    return x & (~x + ONE)


def rref_batch(rows, n, chunk=4096):
    """Row-reduce many k x n matrices at once. rows: uint64 array (N, k).

    Returns (reduced rows, rank). In a full-rank result each row's lowest set bit
    is its pivot, and no other row has that bit. Small chunks stay in CPU cache.
    """
    parts = [_rref(rows[i:i + chunk], n) for i in range(0, len(rows), chunk)]
    return np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])


def _rref(rows, n):
    R = rows.copy()
    N, k = R.shape
    rank = np.zeros(N, dtype=np.int64)
    idx = np.arange(k)
    for col in range(n):
        if (rank == k).all():
            break
        bit = ((R >> np.uint64(col)) & ONE).astype(bool)
        cand = bit & (idx >= rank[:, None])
        t = np.flatnonzero(cand.any(axis=1))
        if t.size == 0:
            continue
        piv, r = cand[t].argmax(axis=1), rank[t]
        pivot_row = R[t, piv].copy()
        R[t, piv] = R[t, r]
        R[t, r] = pivot_row
        clear = ((R[t] >> np.uint64(col)) & ONE).astype(bool)
        clear[np.arange(t.size), r] = False
        R[t] ^= np.where(clear, pivot_row[:, None], np.uint64(0))
        rank[t] += 1
    return R, rank


def random_subspaces(rng, N, n, k):
    """N independent uniformly random k-dim subspaces, as reduced bases (N, k).

    Uniform random matrices, redrawn until full rank: every subspace has the same
    number of bases, so every subspace is equally likely.
    """
    out = np.empty((N, k), dtype=np.uint64)
    todo = np.arange(N)
    while todo.size:
        M = rng.integers(0, 2**n, size=(todo.size, k), dtype=np.uint64)
        R, rank = rref_batch(M, n)
        ok = rank == k
        out[todo[ok]] = R[ok]
        todo = todo[~ok]
    return out


def in_span(R, y):
    """Is y[i] in the subspace spanned by the reduced basis R[i]?"""
    y = y.copy()
    for j in range(R.shape[1]):
        row = R[:, j]
        y ^= np.where((y & lowest_bit(row)) != 0, row, np.uint64(0))
    return y == 0


def in_perp(R, y):
    """Is y[i] orthogonal to every basis vector in R[i]?"""
    return ~parity(R & y[:, None]).any(axis=1)


def sample_span(rng, R):
    """Uniform element of each subspace: XOR of a random subset of the basis."""
    pick = rng.integers(0, 2, size=R.shape, dtype=np.uint64)
    return np.bitwise_xor.reduce(R * pick, axis=1)


def sample_perp(rng, R, n):
    """Uniform element of each A-perp: free bits random, pivot bits forced."""
    pivots = lowest_bit(R)
    y = rng.integers(0, 2**n, size=len(R), dtype=np.uint64)
    y &= ~np.bitwise_or.reduce(pivots, axis=1)
    odd = parity(R & y[:, None])
    return y | np.bitwise_or.reduce(np.where(odd, pivots, np.uint64(0)), axis=1)


def all_subspaces(n, k):
    """Yield a basis for every k-dim subspace of F_2^n, exactly once."""
    for piv in combinations(range(n), k):
        free = [(i, c) for i, pc in enumerate(piv) for c in range(pc + 1, n) if c not in piv]
        for bits in product((0, 1), repeat=len(free)):
            rows = [1 << pc for pc in piv]
            for (i, c), b in zip(free, bits):
                rows[i] |= b << c
            yield rows


def span(basis):
    """Every element of a subspace, as a sorted integer array."""
    els = [0]
    for b in basis:
        els += [e ^ b for e in els]
    return np.array(sorted(els), dtype=np.int64)


def all_subspaces_array(n, k):
    return np.array(list(all_subspaces(n, k)), dtype=np.uint64)


def span_batch(R):
    """All 2^k elements of each subspace: (N, k) bases -> (N, 2^k) elements."""
    E = np.zeros((len(R), 1), dtype=np.uint64)
    for j in range(R.shape[1]):
        E = np.concatenate([E, E ^ R[:, j:j + 1]], axis=1)
    return E
