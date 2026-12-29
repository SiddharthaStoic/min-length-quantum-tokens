"""An independent way to sample A, sharing no code with f2.random_subspaces.

Basis vectors are chosen one at a time, each uniformly from the strings NOT already
in the span (rejection), using a highest-bit XOR basis. This gives every ordered
basis the same chance, so every subspace the same chance.
"""
import numpy as np


def sample_basis(rng, N, n, k):
    table = np.zeros((N, n), dtype=np.uint64)  # table[:, b] = basis vector whose top bit is b
    V = np.zeros((N, k), dtype=np.uint64)
    for j in range(k):
        todo = np.arange(N)
        while todo.size:
            v = rng.integers(0, 2**n, size=todo.size, dtype=np.uint64)
            r = v.copy()
            for bit in range(n - 1, -1, -1):
                t = table[todo, bit]
                use = (((r >> np.uint64(bit)) & np.uint64(1)) == 1) & (t != 0)
                r ^= np.where(use, t, np.uint64(0))
            new = r != 0  # v was outside the span
            top = np.frexp(r[new].astype(np.float64))[1] - 1  # exact for n <= 53
            table[todo[new], top] = r[new]
            V[todo[new], j] = v[new]
            todo = todo[~new]
    return V


def orthogonal_to_all(V, g):
    """Is g orthogonal to every basis vector (so g is in A-perp)?"""
    return ((np.bitwise_count(V & g[:, None]) & 1) == 0).all(axis=1)
