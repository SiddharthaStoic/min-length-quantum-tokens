"""Stage 3: attacks on the coset token that go beyond "measure honestly, then guess".

Why one number decides everything
---------------------------------
The attacker gets |A_{s,s'}> = X^s Z^{s'} |A> and outputs (x, y). They win if x is in A+s
and y is in A-perp+s'. Shifting the key by (u, v) shifts the winning answers by (u, v), so
any measurement can be averaged over all 4^n Pauli shifts without changing its success.
The averaged ("covariant") measurement has outcomes M_xy = 2^-n X^x Z^y |phi><phi| Z^y X^x,
and its success is <phi| rho_bar |phi>, where rho_bar = average over A of |A><A|.
So the optimum is the largest eigenvalue of rho_bar. The dual SDP certificate
Y = (that eigenvalue) * 2^-n * I proves nothing can do better.

rho_bar has entries 2^-k P(x in A and y in A), which take only four values, and its
largest eigenvalue is exactly 2^-k * 2^(k+1)/(2^k+1) = 2/(2^k+1), with eigenvector
proportional to |0...0> + |+...+>.
"""
import numpy as np
from scipy.linalg import hadamard

from . import f2, statevector


def _parts(n):
    k, N = n // 2, 2**n - 1
    r = (2**k - 1) / N  # P(x in A), x nonzero
    t = (2**k - 1) * (2**k - 2) / (N * (N - 1))  # P(x and y in A), x != y, both nonzero
    return k, N, r, t


def rho_bar(n):
    """Average of |A><A| over all subspaces, built from the four counting probabilities."""
    k, N, r, t = _parts(n)
    G = np.full((2**n, 2**n), t)
    np.fill_diagonal(G, r)
    G[0, :] = G[:, 0] = r
    G[0, 0] = 1
    return G / 2**k


def rho_bar_enumerated(n, chunk=20000):
    """The same matrix by brute force: add up |A><A| for every subspace A."""
    B = f2.all_subspaces_array(n, n // 2)
    G = np.zeros(4**n)
    for i in range(0, len(B), chunk):
        E = f2.span_batch(B[i:i + chunk]).astype(np.int64)
        G += np.bincount((E[:, :, None] * 2**n + E[:, None, :]).ravel(), minlength=4**n)
    return G.reshape(2**n, 2**n) / (len(B) * 2 ** (n // 2))


def optimal_fiducial(n):
    """The best measurement direction: (|0...0> + |+...+>), normalised."""
    v = np.full(2**n, 2.0 ** (-n / 2))
    v[0] += 1
    return v / np.linalg.norm(v)


def product_attack(n, theta):
    """Measure every qubit in a basis turned by theta from the computational basis,
    then submit the result for BOTH messages. Exact success, averaged over all keys.

    Shifting the outcome z back by X^z Z^z always gives back the same product state w,
    so the success is <w| rho_bar |w>, with w = (cos t |0> + sin t |1>)^n.
    """
    k, N, r, t = _parts(n)
    c, s = np.cos(theta), np.sin(theta)
    w0, S, Q = c**n, (c + s) ** n - c**n, 1 - c ** (2 * n)
    return (w0**2 + 2 * r * w0 * S + (r - t) * Q + t * S**2) / 2**k


def best_product_attack(n):
    th = np.linspace(0, np.pi / 2, 4001)
    vals = product_attack(n, th)
    i = int(np.argmax(vals))
    return th[i], vals[i]


def pgm_attack(n):
    """Pretty-good measurement. Here the PGM operators are M_xy = Q_xy, so success = Tr(rho_bar^2)."""
    k, N, r, t = _parts(n)
    return (1 + 3 * N * r**2 + N * (N - 1) * t**2) / 4**k


# ---------- brute force, no symmetry used ----------


def reward_operators(n, token, t=0):
    """Q[x, y] = average over keys of [x and y both valid] * rho_key. Shape (2^n, 2^n, 2^n, 2^n).

    t > 0: accept anything within Hamming distance t of a valid string (Stage 4). For the
    subspace token "valid" means a NONZERO element of A (or A-perp).
    """
    from .tolerant import ball

    d = 2**n
    off = ball(n, t).astype(np.int64)
    grow = lambda S: np.unique((S[:, None] ^ off[None, :]).ravel())
    Q = np.zeros((d, d, d, d))
    bases = list(f2.all_subspaces(n, n // 2))
    for basis in bases:
        A, P = f2.span(basis), statevector.perp_elements(basis, n)
        if token == "subspace":
            psi = statevector.token_state(basis, n)
            Q[grow(A[A != 0])[:, None], grow(P[P != 0])[None, :]] += np.outer(psi, psi) / len(bases)
            continue
        for s in range(d):
            for s2 in range(d):
                psi = statevector.coset_state(basis, n, s, s2)
                Q[grow(A ^ s)[:, None], grow(P ^ s2)[None, :]] += np.outer(psi, psi) / (len(bases) * d * d)
    return Q


def solve_sdp(Q, eps=1e-10):
    """Optimal attack value by semidefinite programming, with both a lower and an upper bound.

    Solves the dual:  minimise Tr(Y)  subject to  Y >= Q_xy  for every (x, y).
    - Upper bound: any feasible Y proves no measurement beats Tr(Y). Small solver errors
      are removed by adding eps*I, with eps = how far Y - Q_xy dips below zero.
    - Lower bound: the solver's dual variables are a measurement {M_xy}. Clean it (make
      each M_xy PSD, then fix the sum to the identity) and evaluate its success exactly.
    Real matrices are enough: the Q_xy are real, and the real part of a measurement is one.
    """
    import cvxpy as cp

    d = Q.shape[-1]
    pairs = [(x, y) for x in range(Q.shape[0]) for y in range(Q.shape[1]) if np.abs(Q[x, y]).max() > 0]
    Y = cp.Variable((d, d), symmetric=True)
    cons = [Y - Q[x, y] >> 0 for x, y in pairs]
    # SCS: Clarabel gives the same answer but took 80 s on the n=4 subspace problem.
    cp.Problem(cp.Minimize(cp.trace(Y)), cons).solve(solver=cp.SCS, eps=eps, max_iters=200000)
    Yv = (Y.value + Y.value.T) / 2
    dip = min(np.linalg.eigvalsh(Yv - Q[x, y]).min() for x, y in pairs)
    upper = np.trace(Yv) + d * max(0.0, -dip)

    M = []
    for c in cons:
        w, V = np.linalg.eigh((c.dual_value + c.dual_value.T) / 2)
        M.append((V * np.clip(w, 0, None)) @ V.T)
    w, V = np.linalg.eigh(sum(M))
    fix = (V / np.sqrt(w)) @ V.T  # S^(-1/2): makes the operators sum to exactly I
    lower = sum(np.sum((fix @ m @ fix) * Q[x, y]) for m, (x, y) in zip(M, pairs))
    return lower, upper


def bell_attack_success(n, keys):
    """Gate-level simulation of the optimal attack, over the given keys (basis, s, s').

    Add n helper qubits prepared in (|0..0>+|+..+>)/norm. For each pair (token qubit i,
    helper qubit i): CNOT, then H on the token qubit, then measure both. The helper bits
    give x, the token bits give y.
    """
    d = 2**n
    helper = optimal_fiducial(n)
    j = np.arange(d * d)
    Hn = hadamard(d) / np.sqrt(d)  # entry (-1)^(i.j): H on every qubit, same bit order
    y, x = j % d, j // d  # token bits give y, helper bits give x
    wins = []
    for basis, s, s2 in keys:
        state = np.kron(helper, statevector.coset_state(basis, n, s, s2))  # index = token + d*helper
        for i in range(n):
            state = state[j ^ (((j >> i) & 1) << (n + i))]  # CNOT token_i -> helper_i
        prob = (state.reshape(d, d) @ Hn.T).reshape(-1) ** 2  # H on every token qubit, then measure
        inA, inP = np.zeros(d, bool), np.zeros(d, bool)
        inA[f2.span(basis) ^ s] = True
        inP[statevector.perp_elements(basis, n) ^ s2] = True
        wins.append(prob[inA[x] & inP[y]].sum())
    return np.array(wins)
