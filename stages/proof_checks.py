"""Numerical check of each step of the Stage 4 forgery bound proof (LEARN.md appendix).
Writes results/proof_checks.csv"""
import csv
from pathlib import Path

import numpy as np

from qtoken import f2, optimal as O, tolerant as T

OUT = Path(__file__).resolve().parents[1] / "results"


def W(u, v, n):
    """X^u Z^v as a matrix."""
    d = 2**n
    x = np.arange(d)
    Z = 1 - 2 * (np.bitwise_count((x & v).astype(np.uint64)) & 1).astype(float)
    M = np.zeros((d, d))
    M[x ^ u, x] = Z
    return M


def shifted_sum(n, t):
    """S = sum over e1, e2 in B_t of W rho_bar W^dagger."""
    d, x = 2**n, np.arange(2**n)
    rb, S = O.rho_bar(n), np.zeros((2**n, 2**n))
    for e1 in T.ball(n, t).astype(int):
        for e2 in T.ball(n, t).astype(int):
            sg = 1 - 2 * (np.bitwise_count((x & e2).astype(np.uint64)) & 1).astype(float)
            S += (rb * np.outer(sg, sg))[np.ix_(x ^ e1, x ^ e1)]
    return S


def main():
    rows = []
    for n, t in ((4, 1), (4, 2)):
        d = 2**n
        Q = O.reward_operators(n, "coset", t)
        step1 = max(np.abs(Q[x, y] - W(x, y, n) @ Q[0, 0] @ W(x, y, n).T).max() for x in range(d) for y in range(d))
        step3 = np.linalg.eigvalsh(4.0**-n * 2**n * shifted_sum(n, t) - Q[0, 0]).min()
        rows += [[n, t, "step1: max |Q_xy - W Q_00 W^dagger|", step1, "should be 0"],
                 [n, t, "step3: smallest eigenvalue of RHS - Q_00", step3, "should be >= 0"]]
    for n in (4, 6, 8):
        k, d = n // 2, 2**n
        _, N, r, u = O._parts(n)
        dd = (2**k - 1) / (2**k + 1)
        psi = O.optimal_fiducial(n)
        z, w = np.eye(d)[0], np.r_[0, np.ones(d - 1)] / np.sqrt(d - 1)
        G = O.rho_bar(n) * 2**k
        err = np.abs(G - ((1 + dd) * np.outer(psi, psi) + (r - u) * (np.eye(d) - np.outer(z, z) - np.outer(w, w)))).max()
        rows.append([n, "", "step4: max error of the spectral decomposition of G", err, "should be 0"])
    for n, t in ((4, 1), (6, 1), (8, 1)):
        k, V, N = n // 2, T.volume(n, t), 2**n - 1
        _, _, r, u = O._parts(n)
        dd = (2**k - 1) / (2**k + 1)
        exact = T.exact_tables(n, [t], [0.02])[0]["coset_optimal"]
        lam = np.linalg.eigvalsh(shifted_sum(n, t)).max()
        g, _ = T.gram_top(n, t)
        step5 = 2.0**-k * ((1 + dd) * g + V * V * (r - u))
        step6 = 2 * V * 2**k * (1 + V * 2.0**-k) / (2**k + 1) ** 2 + 2.0**-k * V * V * (r - u)
        for name, val in (("exact optimum", exact), ("lambda_max(S)", lam), ("step 5 bound", step5),
                          ("step 6 bound", step6)):
            rows.append([n, t, f"chain: {name}", val, "must increase down the chain"])
    OUT.mkdir(exist_ok=True)
    with open(OUT / "proof_checks.csv", "w", newline="") as f:
        csv.writer(f).writerows([["n", "t", "check", "value", "expectation"]] + rows)
    for r in rows:
        print(f"  n={r[0]} t={r[1]!s:2s} {r[2]:55s} {r[3]: .3e}")


if __name__ == "__main__":
    main()
