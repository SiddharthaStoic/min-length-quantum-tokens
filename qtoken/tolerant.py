"""Stage 4: error-tolerant verification. Accept a string within Hamming distance t of the right set.

Coset token:  message 0 accepts x if d(x, A+s) <= t;  message 1 accepts y if d(y, A-perp+s') <= t.
Subspace token (comparison): accept x if d(x, A minus {0}) <= t, i.e. near some NONZERO element.
(Accepting "near A" would let anyone submit a low-weight string: it is near 0, which is in A.)

Optimal forgery (coset), exact for every t: the Pauli-shift argument of Stage 3 still works,
because shifting the key shifts both acceptance regions. The optimum is the largest
eigenvalue of E_A[P_X(A) P_Z(A)], where P_X projects onto strings within t of A and P_Z onto
Hadamard-basis strings within t of A-perp.
"""
from math import comb

import numpy as np
from scipy.linalg import hadamard
from scipy.stats import binom

from . import f2


def best_direction(K, G, tol=1e-10):
    """max over vectors b of (b' K b)/(b' G b), dropping directions with b' G b ~ 0. Returns (value, b)."""
    w, V = np.linalg.eigh(G)
    keep = w > tol * w.max()
    W = V[:, keep] / np.sqrt(w[keep])
    lam, X = np.linalg.eigh(W.T @ K @ W)
    return lam[-1], W @ X[:, -1]


def ball(n, t):
    """All strings of weight <= t, lightest first."""
    out = [0]
    for w in range(1, t + 1):
        from itertools import combinations
        out += [sum(1 << i for i in c) for c in combinations(range(n), w)]
    return np.array(out, dtype=np.uint64)


def volume(n, t):
    return sum(comb(n, i) for i in range(t + 1))


def krawtchouk(n, w, x):
    """sum over strings f of weight w of (-1)^(f.e), for any e of weight x."""
    return sum((-1) ** j * comb(x, j) * comb(n - x, w - j) for j in range(w + 1))


# ---------------- rigorous bounds, any n ----------------


def honest_bounds(n, t, p):
    """Coset token. Lower: no more than t flips. Upper: plus, for heavier error patterns, a union
    bound over the V strings within t of the error: each is in A with chance 1/(2^k+1)."""
    k = n // 2
    low = binom.cdf(t, n, p)
    return low, low + (1 - low) * min(1.0, volume(n, t) / (2**k + 1))


def guess_bounds(n, t):
    """Measure honestly (noiseless), then guess: success = E(#cosets of A-perp within t of 0)/2^k.
    Between V - C(V,2)/(2^k+1) and V cosets (each merge needs a colliding pair)."""
    k, V = n // 2, volume(n, t)
    return max(1.0, V - comb(V, 2) / (2**k + 1)) / 2**k, min(1.0, V / 2**k)


def gram_top(n, t):
    """Largest eigenvalue of the Gram matrix of v = X^e1 Z^e2 (|0..0>+|+..+>), e1, e2 within t of 0.
    Computed numerically if small, otherwise bounded by 2V + 2V^2 2^-k (times the normalisation)."""
    k, V = n // 2, volume(n, t)
    a2 = 1 / (2 * (1 + 2.0**-k))
    if V * V > 4000:
        return a2 * (2 * V + 2 * V * V * 2.0**-k), "analytic"
    B = ball(n, t)
    e1, e2 = np.repeat(B, V), np.tile(B, V)
    sig = 1 - 2 * (np.bitwise_count(e1 & e2) & 1).astype(float)
    par = lambda a, b: 1 - 2 * (np.bitwise_count(a[:, None] & b[None, :]) & 1).astype(float)
    G = (e1[:, None] == e1[None, :]) + np.outer(sig, sig) * (e2[:, None] == e2[None, :])
    G = G + 2.0**-k * (sig[None, :] * par(e1, e2) + sig[:, None] * par(e2, e1))
    return a2 * np.linalg.eigvalsh(G).max(), "numerical"


def forgery_upper(n, t):
    """Rigorous upper bound on ANY attack (coset token, noiseless attacker, one copy).

    1) P_X P_Z <= sum over e1, e2 within t of 0 of the coset states X^e1 Z^e2 |A>.
    2) Averaging over A gives sum of X^e1 Z^e2 rho_bar Z^e2 X^e1 (from Stage 3).
    3) rho_bar <= 2^-k [ (1+d) |psi><psi| + (r - u) I ], psi ~ |0..0>+|+..+> (its exact spectrum).
    So the bound is 2^-k [ (1+d) * gram_top + V^2 (r - u) ].
    """
    k, V, N = n // 2, volume(n, t), 2**n - 1
    r, u = (2**k - 1) / N, (2**k - 1) * (2**k - 2) / (N * (N - 1))
    d = (2**k - 1) / (2**k + 1)
    g, how = gram_top(n, t)
    return min(1.0, 2.0**-k * ((1 + d) * g + V * V * (r - u))), how


# ---------------- exact, by enumerating every subspace (n <= 8) ----------------


def _membership(n):
    B = f2.all_subspaces_array(n, n // 2)
    rows = np.arange(len(B))[:, None]
    inA = np.zeros((len(B), 2**n), bool)
    inA[rows, f2.span_batch(B).astype(np.int64)] = True
    inP = np.stack([f2.in_perp(B, np.full(len(B), y, dtype=np.uint64)) for y in range(2**n)], axis=1)
    return inA, inP


def _grow(ind, n, t):
    """Indicator of 'within distance t of the set': widen by one bit-flip, t times."""
    out = ind
    for _ in range(t):
        out = _grow_once(out, n)
    return out


def _grow_once(ind, n):
    """Add every string one bit-flip away. Flipping bit i = reversing axis i of a 2x2x...x2 view."""
    cube = ind.reshape((len(ind),) + (2,) * n)
    out = cube.copy()
    for ax in range(1, n + 1):
        out |= np.flip(cube, axis=ax)
    return out.reshape(ind.shape)


def family_basis(n, t):
    """Attack directions: for each weight w <= t, the uniform sum of weight-w strings, in the
    computational and in the Hadamard basis. Contains |0..0> and |+..+> (Stage 3) as w = 0."""
    d = 2**n
    wt = np.bitwise_count(np.arange(d, dtype=np.uint64)).astype(int)
    Hn = hadamard(d) / np.sqrt(d)
    U = [(wt == w).astype(float) for w in range(t + 1)]
    return np.array(U + [Hn @ u for u in U]).T


def exact_tables(n, ts, ps, chunk=20000):
    """Every number exact for this n (all subspaces). Returns a list of dict rows.

    Sums over subspaces are done in chunks, so no array is larger than chunk x 2^n floats
    (about 40 MB at n = 8) and several stages can run side by side.
    """
    k, d = n // 2, 2**n
    inA, inP = _membership(n)
    N = len(inA)
    Hn = hadamard(d).astype(float)
    wt = np.bitwise_count(np.arange(d, dtype=np.uint64)).astype(int)
    noise = {p: p**wt * (1 - p) ** (n - wt) for p in ps}
    flip = {p: (1 - 2 * p) ** wt for p in ps}
    x = np.arange(d)
    Anz, Pnz = inA.copy(), inP.copy()
    Anz[:, 0] = Pnz[:, 0] = False
    rows, grown, done = [], [inA, inP, Anz, Pnz], 0
    for t in sorted(ts):
        while done < t:  # grow step by step, reusing the previous radius
            grown = [_grow_once(g, n) for g in grown]
            done += 1
        X, Z, Sx, Sy = grown
        J, meas = np.zeros((d, d)), np.zeros((d, d))
        honest = {p: 0.0 for p in ps}
        sub_honest = {p: 0.0 for p in ps}
        for i in range(0, N, chunk):
            Xc, Zc, Sxc, Syc = (g[i:i + chunk].astype(float) for g in (X, Z, Sx, Sy))
            J += Xc.T @ Zc
            meas += (inA[i:i + chunk] & Sx[i:i + chunk]).astype(float).T @ Syc
            for p in ps:
                honest[p] += (Xc @ noise[p]).sum()
                # subspace token: the measured string is a + e with a uniform in A
                dist = (inP[i:i + chunk] * flip[p]) @ Hn / d
                sub_honest[p] += np.einsum("ij,ij->i", Sxc, dist).sum()
        J /= N
        K = J @ Hn
        M = K[x[:, None], x[:, None] ^ x[None, :]] / d
        M = (M + M.T) / 2
        U = family_basis(n, t)
        row = {"n": n, "t": t, "coset_guess": Z.sum(1).mean() / d,
               "coset_family": best_direction(U.T @ M @ U, U.T @ U)[0],
               "coset_optimal": np.linalg.eigvalsh(M).max(),
               "subspace_guess": float((meas / (N * 2**k)).max(axis=1).sum())}
        for p in ps:
            row[f"coset_honest_{p}"] = honest[p] / N
            row[f"subspace_honest_{p}"] = sub_honest[p] / N
        rows.append(row)
    return rows


# ---------------- Monte Carlo over random keys, larger n ----------------


def perp_basis(rows, n):
    """Basis of A-perp from a reduced basis of A (each row's lowest bit is its pivot)."""
    rows = [int(r) for r in rows]
    piv = [r & -r for r in rows]
    pivmask = sum(piv)
    out = []
    for f in range(n):
        if (pivmask >> f) & 1:
            continue
        y = 1 << f
        for r, pv in zip(rows, piv):
            if (r >> f) & 1:
                y |= pv
        out.append(y)
    return np.array(out, dtype=np.uint64)


def syndrome(x, checks):
    s = np.zeros(len(x), dtype=np.uint64)
    for j, h in enumerate(checks):
        s |= (np.bitwise_count(x & h) & 1).astype(np.uint64) << np.uint64(j)
    return s


def key_sample(rng, n, t, ps, m, B, wts, want_family, R=None):
    """One random key A: exact measure-then-guess, honest acceptance on m noise draws per p,
    and (optionally) the attack-family matrix K_A. R: a reduced basis, or None to draw one."""
    k = n // 2
    R = f2.random_subspaces(rng, 1, n, k)[0] if R is None else R
    P = perp_basis(R, n)
    sx = syndrome(B, P)  # class of each ball string modulo A
    sy = syndrome(B, R)  # class modulo A-perp
    ux, ix, cx = np.unique(sx, return_index=True, return_inverse=True)
    uy, iy, cy = np.unique(sy, return_index=True, return_inverse=True)
    out = {"guess": len(uy) / 2**k}
    for p in ps:
        e = np.zeros(m, dtype=np.uint64)
        for i in range(n):
            e |= (rng.random(m) < p).astype(np.uint64) << np.uint64(i)
        out[p] = np.isin(syndrome(e, P), ux).mean()
    if want_family:
        rep_x, rep_y = B[ix], B[iy]
        par = lambda a, b: 1 - 2 * (np.bitwise_count(a[:, None] & b[None, :]) & 1).astype(float)
        sx_sign = par(B ^ rep_x[cx], rep_y)  # <A_cc'|e> sign, e in class c
        sy_sign = par(B, rep_x)  # <A_cc'|H f> sign, f in class c'
        Xc = _group_sum(sx_sign, cx * (t + 1) + wts, len(ux) * (t + 1)).reshape(len(ux), t + 1, -1)
        Yc = _group_sum(sy_sign, cy * (t + 1) + wts, len(uy) * (t + 1)).reshape(len(uy), t + 1, -1)
        Vv = np.concatenate([Xc.transpose(0, 2, 1), Yc.transpose(2, 0, 1)], axis=2).reshape(-1, 2 * (t + 1))
        out["K"] = Vv.T @ Vv / 2**k
    return out


def _group_sum(rows, group, size):
    """Add up the rows that share a group label (faster than np.add.at)."""
    order = np.argsort(group, kind="stable")
    g = group[order]
    starts = np.flatnonzero(np.r_[True, g[1:] != g[:-1]])
    out = np.zeros((size, rows.shape[1]))
    out[g[starts]] = np.add.reduceat(rows[order], starts, axis=0)
    return out


def family_gram(n, t):
    """Inner products of the attack directions (exact): u_w = sum of weight-w strings, and H u_w."""
    k = n // 2
    D = np.diag([comb(n, w) for w in range(t + 1)]).astype(float)
    C = np.array([[2.0**-k * comb(n, w) * krawtchouk(n, v, w) for v in range(t + 1)] for w in range(t + 1)])
    return np.block([[D, C], [C.T, D]])
