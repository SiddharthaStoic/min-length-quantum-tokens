"""Stage 3: the best attacks on the coset token. Writes results/stage3_*.csv"""
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from qtoken import f2, formulas as F, optimal as O
from qtoken.parallel import workers

OUT = Path(__file__).resolve().parents[1] / "results"
SEED = 20261228


def write(name, header, rows):
    OUT.mkdir(exist_ok=True)
    with open(OUT / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def check_enumerated(n):
    """Largest eigenvalue of rho_bar, built by adding |A><A| over every subspace."""
    lam = np.linalg.eigvalsh(O.rho_bar_enumerated(n)).max()
    return ["coset", n, "largest eigenvalue, every subspace enumerated", "exact (numerical eigenvalue)",
            lam, F.coset_optimal_attack(n)]


def check_sdp(n, token):
    lo, hi = O.solve_sdp(O.reward_operators(n, token))
    want = F.coset_optimal_attack(n) if token == "coset" else ""
    return [[token, n, "SDP, no symmetry assumed: measurement found", "lower bound (verified)", lo, want],
            [token, n, "SDP, no symmetry assumed: dual certificate", "upper bound (verified)", hi, want]]


def check_bell(n):
    """Gate-level simulation of the optimal attack. Every key for n <= 4; for n = 6, every
    subspace with s = s' = 0 and with three random shift pairs."""
    keys = []
    rng = np.random.default_rng([SEED, 3, n])
    for b in f2.all_subspaces(n, n // 2):
        if n <= 4:
            keys += [(b, s, t) for s in range(2**n) for t in range(2**n)]
        else:
            keys += [(b, 0, 0)] + [(b, *(int(v) for v in rng.integers(0, 2**n, 2))) for _ in range(3)]
    w = O.bell_attack_success(n, keys)
    note = "every key" if n <= 4 else "every subspace, 4 shift pairs each"
    return ["coset", n, f"gate simulation of the optimal attack ({note}); spread over keys {np.ptp(w):.1e}",
            "exact for this attack", w.mean(), F.coset_optimal_attack(n)]


def main():
    rows = []
    for n in range(2, 34, 2):
        th, prod = O.best_product_attack(n)
        guess, best = F.coset_attack(n, 0.0), F.coset_optimal_attack(n)
        rows.append([n, guess, prod, th, O.pgm_attack(n), best, best / guess])
    write("stage3_attacks.csv", ["n", "measure_then_guess_exact", "best_product_basis_found", "product_angle_rad",
                                 "pretty_good_measurement_exact", "optimal_exact", "optimal_over_guess"], rows)

    with ProcessPoolExecutor(max_workers=workers()) as ex:
        jobs = [ex.submit(check_enumerated, 8), ex.submit(check_bell, 6), ex.submit(check_sdp, 4, "subspace"),
                ex.submit(check_sdp, 4, "coset")]
        jobs += [ex.submit(check_enumerated, n) for n in (2, 4, 6)]
        jobs += [ex.submit(check_bell, n) for n in (2, 4)] + [ex.submit(check_sdp, 2, t) for t in ("coset", "subspace")]
        checks = []
        for j in jobs:
            r = j.result()
            checks += r if isinstance(r[0], list) else [r]
    checks.sort(key=lambda r: (r[0], r[1], r[2]))
    for r in checks:
        r.append("" if r[5] == "" else abs(r[4] - r[5]))
    for n in (2, 4):  # the subspace token's simple attack, for comparison
        checks.append(["subspace", n, "measure honestly, then orthogonal guess (Stage 2)", "exact",
                       F.informed_attack(n, 0.0), "", ""])
    write("stage3_checks.csv", ["token", "n", "method", "label", "value", "formula_2_over_2k_plus_1", "gap"], checks)

    print("Coset token, chance of BOTH signatures (attacker noiseless)")
    print("   n   guess (exact)  product basis (found)  PGM (exact)  optimal (exact)  optimal/guess")
    for r in rows:
        if r[0] in (2, 4, 6, 8, 12, 14, 16, 20, 24, 32):
            print(f"  {r[0]:2d}   {r[1]:.6f}       {r[2]:.6f}              {r[4]:.6f}     {r[5]:.6f}        {r[6]:.3f}")
    print("Independent checks of the optimal value 2/(2^k+1):")
    for r in checks:
        gap = "" if r[6] == "" else f"gap {r[6]:.1e}"
        print(f"  {r[0]:8s} n={r[1]}  {r[4]:.9f}  [{r[3]}]  {r[2]}  {gap}")
    bad = [r for r in checks if r[6] != "" and r[6] > 1e-6]
    if bad:
        raise SystemExit(f"Stage 3 FAILED: {bad}")


if __name__ == "__main__":
    main()
