"""Stage 2: subspace vs coset tokens, and what the all-zero rule does. Writes results/stage2_*.csv"""
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from qtoken import attacks, f2, formulas as F, montecarlo, statevector
from qtoken.parallel import workers

OUT = Path(__file__).resolve().parents[1] / "results"
SEED = 20261228
TRIALS, FOLLOWUP = 200_000, 10
NOISE = [0.0, 0.005, 0.01, 0.02, 0.05, 0.1]
MC_LENGTHS, MC_NOISE = [2, 4, 8, 16, 24, 32], [0.0, 0.01, 0.02, 0.05]
SV_NOISE = [0.0, 0.02, 0.1]

# The four tokens: is the key shifted? is the all-zero string rejected?
VARIANTS = {
    "subspace_reject_zero": (F.honest, F.informed_attack, "orthogonal guess (Stage 1 informed)"),
    "subspace_accept_zero": (F.honest_subspace_accept_zero, lambda n, p: F.trivial_zero_attack(),
                             "submit 0...0 twice"),
    "coset": (F.honest_coset, F.coset_attack, "any guess (orthogonal gives no gain)"),
    "coset_reject_zero": (lambda n, p: F.honest_coset(n, p, True), lambda n, p: F.coset_attack(n, p, True),
                          "any nonzero guess"),
}


def write(name, header, rows):
    OUT.mkdir(exist_ok=True)
    with open(OUT / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def mc_job(job):
    n, p, seed = job
    return montecarlo.simulate_coset(n, p, TRIALS, seed)


def sv_job(n, p):
    """Exact state vectors for every subspace and every shift pair (n <= 4).

    For n = 6, pairs (j, j) for all 64 j: message 0 depends only on s and message 1
    only on s', so this still averages each one over every possible value exactly.
    """
    vals, spread = [], 0.0
    for basis in f2.all_subspaces(n, n // 2):
        perp = statevector.perp_elements(basis, n)
        shifts = ([(s, t) for s in range(2**n) for t in range(2**n)] if n <= 4
                  else [(j, j) for j in range(2**n)])
        v = np.array([statevector.honest_for_coset(basis, n, s, t, p, perp) for s, t in shifts])
        spread = max(spread, np.ptp(v[:, :2], axis=0).max())
        vals.append(v)
    v = np.concatenate(vals)
    want = [F.honest_coset(n, p)] * 2 + [F.honest_coset(n, p, True)] * 2
    names = ["message0", "message1", "message0_zero_rejected", "message1_zero_rejected"]
    return [[n, p, nm, len(v), w, v[:, i].mean(), abs(v[:, i].mean() - w), spread]
            for i, (nm, w) in enumerate(zip(names, want))]


def best_guess_job(token, n):
    if token == "subspace":
        return [token, n, attacks.best_guess_subspace(n), F.informed_attack(n, 0.0), F.blind_attack(n, 0.0)]
    return [token, n, attacks.best_guess_coset(n), F.coset_attack(n, 0.0), F.coset_attack(n, 0.0)]


def main():
    exact = [[n, p, v, h(n, p), a(n, p), how] for p in NOISE for n in range(2, 66, 2)
             for v, (h, a, how) in VARIANTS.items()]
    write("stage2_exact.csv", ["n", "p", "token", "honest", "simple_attack", "simple_attack_is"], exact)

    grid = sorted({*NOISE[1:], *np.round(np.arange(0.001, 0.201, 0.001), 3)})
    peaks = []
    for p in grid:
        for v in ("subspace_reject_zero", "coset"):
            h = VARIANTS[v][0]
            best = max(range(2, 202, 2), key=lambda n: h(n, p))
            falls = all(h(n, p) > h(n + 2, p) for n in range(2, 200, 2))
            peaks.append([p, v, best, h(best, p), falls])
    write("stage2_peaks.csv", ["p", "token", "best_n", "honest_at_best_n", "strictly_falls_from_n2"], peaks)

    with ProcessPoolExecutor(max_workers=workers()) as ex:
        bg = [ex.submit(best_guess_job, "subspace", 8)]
        bg += [ex.submit(best_guess_job, t, n) for t in ("subspace", "coset") for n in (4, 6)]
        sv = [ex.submit(sv_job, n, p) for n in (6, 4, 2) for p in SV_NOISE]
        cells = [(n, p, [SEED, 2, n, i]) for n in MC_LENGTHS for i, p in enumerate(MC_NOISE)]
        mc = []
        for (n, p, _), res in zip(cells, ex.map(mc_job, cells)):
            for name, (hits, want) in res.items():
                est, lo, hi, pv = montecarlo.summarise(hits, TRIALS, want)
                mc.append([n, p, name, want, est, lo, hi, lo <= want <= hi, pv, hits, TRIALS])
        follow = []
        for r in [r for r in mc if r[8] < 0.01 / len(mc)]:
            n, p, name, want = r[:4]
            fresh = [(n, p, [SEED, 2, n, MC_NOISE.index(p), 1, j]) for j in range(FOLLOWUP)]
            hits = sum(res[name][0] for res in ex.map(mc_job, fresh))
            est, lo, hi, pv = montecarlo.summarise(hits, FOLLOWUP * TRIALS, want)
            follow.append([n, p, name, want, r[9], TRIALS, r[8], hits, FOLLOWUP * TRIALS, est, lo, hi, pv])
        sv = sorted(r for f in sv for r in f.result())
        bg = sorted(f.result() for f in bg)

    write("stage2_montecarlo_coset.csv", ["n", "p", "quantity", "exact", "estimate", "ci95_low", "ci95_high",
                                          "exact_in_ci", "p_value", "successes", "trials"], mc)
    write("stage2_followup.csv", ["n", "p", "quantity", "exact", "first_successes", "first_trials",
                                  "first_p_value", "new_successes", "new_trials", "new_estimate",
                                  "new_ci95_low", "new_ci95_high", "new_p_value"], follow)
    write("stage2_statevector_coset.csv", ["n", "p", "quantity", "num_keys", "formula", "statevector_mean",
                                           "abs_diff", "largest_change_from_shifts"], sv)
    write("stage2_best_guess.csv", ["token", "n", "best_guess_exact", "orthogonal_guess_formula",
                                    "blind_guess_formula"], bg)

    print("p = 0.02        honest success        simple attack (both valid)")
    for n in (4, 8, 16, 32):
        print(f"  n={n:2d}  subspace {100 * F.honest(n, .02):5.1f}%  coset {100 * F.honest_coset(n, .02):5.1f}%"
              f"   subspace {100 * F.informed_attack(n, .02):7.4f}%  coset {100 * F.coset_attack(n, .02):7.4f}%")
    print("Peak in honest success (p from 0.001 to 0.2):")
    for v in ("subspace_reject_zero", "coset"):
        rs = [r for r in peaks if r[1] == v]
        print(f"  {v}: best n ranges {min(r[2] for r in rs)} to {max(r[2] for r in rs)}; "
              f"falls steadily from n=2 at every p: {all(r[4] for r in rs)}")
    print("Best guess after an honest noiseless measurement (exact):")
    for r in bg:
        print(f"  {r[0]:8s} n={r[1]}: {r[2]:.6f}   orthogonal-guess formula {r[3]:.6f}   gap {r[2] - r[3]:.1e}")
    worst = max(r[6] for r in sv)
    print(f"Coset state vectors: largest gap from formula {worst:.1e}; "
          f"largest change from the shifts {max(r[7] for r in sv):.1e}")
    inside = sum(r[7] for r in mc)
    print(f"Coset Monte Carlo: formula inside 95% interval in {inside}/{len(mc)} ({100 * inside / len(mc):.1f}%)")
    for f in follow:
        print(f"  ALARM {f[2]} n={f[0]} p={f[1]}: p-value {f[6]:.1g}; fresh 10x repeat p-value {f[12]:.2g}")
    bad_bg = any(abs(r[2] - r[3]) > 1e-12 for r in bg)
    if worst > 1e-12 or bad_bg or any(f[12] < 0.01 for f in follow):
        raise SystemExit("Stage 2 FAILED")


if __name__ == "__main__":
    main()
