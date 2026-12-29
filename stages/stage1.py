"""Stage 1: baseline formulas, Monte Carlo check, state-vector check. Writes results/stage1_*.csv"""
import csv
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from qtoken import f2, formulas, montecarlo, statevector
from qtoken.parallel import workers

OUT = Path(os.environ.get("QTOKEN_OUT", Path(__file__).resolve().parents[1] / "results"))
SEED = 20261228
TRIALS = 200_000
FOLLOWUP = 10  # an alarming cell is repeated with this many times more trials
LENGTHS = [2, 4, 6, 8, 10, 12, 16, 20, 24, 32]
NOISE = [0.0, 0.005, 0.01, 0.02, 0.05, 0.1]
CLAIMED = {4: 70.3, 8: 80.6, 16: 72.2, 32: 52.4}  # the poster's preliminary numbers, p = 0.02


def write(name, header, rows):
    OUT.mkdir(exist_ok=True)
    with open(OUT / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def simulate_job(job):
    n, p, seed = job
    return montecarlo.simulate(n, p, TRIALS, seed)


def mc_cell(job):
    n, i, p = job
    # One seed per (n, p) cell, so results do not depend on the number of workers.
    res = simulate_job((n, p, [SEED, n, i]))
    rows = []
    for name, (hits, exact) in res.items():
        est, lo, hi, pval = montecarlo.summarise(hits, TRIALS, exact)
        rows.append([n, p, name, exact, est, lo, hi, lo <= exact <= hi, pval, hits, TRIALS])
    return rows


def follow_up(ex, rows):
    """Repeat any alarming comparison with fresh seeds and 10x the trials.

    With hundreds of comparisons a rare fluke can happen. Never change the seed to
    hide one: keep the original result and report the repeat next to it.
    """
    out = []
    for r in rows:
        n, p, name, exact = r[:4]
        if r[8] >= 0.01 / len(rows):
            continue
        fresh = [(n, p, [SEED, n, NOISE.index(p), 1, j]) for j in range(FOLLOWUP)]
        hits = sum(res[name][0] for res in ex.map(simulate_job, fresh))
        total = FOLLOWUP * TRIALS
        est, lo, hi, pval = montecarlo.summarise(hits, total, exact)
        out.append([n, p, name, exact, r[9], TRIALS, r[8], hits, total, est, lo, hi, pval])
    return out


def sv_cell(n, p):
    """Average the exact state-vector answer over every subspace of this size."""
    subspaces = list(f2.all_subspaces(n, n // 2))
    vals = np.array([statevector.honest_for_subspace(b, n, p) for b in subspaces])
    exact = formulas.honest(n, p)
    return [[n, p, m, len(subspaces), exact, vals[:, m].mean(), abs(vals[:, m].mean() - exact),
             vals[:, m].min(), vals[:, m].max()] for m in (0, 1)]


def main():
    write("stage1_exact.csv",
          ["n", "p", "honest", "blind_guess_valid", "blind_attack", "informed_attack"],
          [[n, p, formulas.honest(n, p), formulas.chance_valid_blind(n),
            formulas.blind_attack(n, p), formulas.informed_attack(n, p)]
           for p in NOISE for n in range(2, 66, 2)])

    print("Preliminary numbers, p = 0.02")
    for n, claim in CLAIMED.items():
        got = 100 * formulas.honest(n, 0.02)
        print(f"  n={n:2d}  formula {got:.2f}%  claimed {claim}%  {'OK' if round(got, 1) == claim else 'DISAGREE'}")

    peaks = []
    for p in NOISE[1:]:
        best = max(range(2, 202, 2), key=lambda n: formulas.honest(n, p))
        peaks.append([p, best, formulas.honest(best, p)])
        print(f"  p={p}: honest success is highest at n={best} ({100 * peaks[-1][2]:.1f}%)")
    write("stage1_peaks.csv", ["p", "best_n", "honest_at_best_n"], peaks)

    pool = ProcessPoolExecutor(max_workers=workers())
    jobs = [(n, i, p) for n in LENGTHS for i, p in enumerate(NOISE)]
    with pool as ex:
        sv_futures = [ex.submit(sv_cell, n, p) for n in (6, 4, 2) for p in NOISE]
        rows = [r for cell in ex.map(mc_cell, jobs) for r in cell]
        followups = follow_up(ex, rows)
        sv = sorted(r for f in sv_futures for r in f.result())

    worst = max(r[6] for r in sv)
    write("stage1_statevector.csv",
          ["n", "p", "message", "num_subspaces", "formula", "statevector_mean", "abs_diff",
           "worst_subspace", "best_subspace"], sv)
    print(f"State vector, every subspace for n=2,4,6: largest gap from formula {worst:.1e}")

    write("stage1_montecarlo.csv",
          ["n", "p", "quantity", "exact", "estimate", "ci95_low", "ci95_high", "exact_in_ci",
           "p_value", "successes", "trials"], rows)
    write("stage1_followup.csv",
          ["n", "p", "quantity", "exact", "first_successes", "first_trials", "first_p_value",
           "new_successes", "new_trials", "new_estimate", "new_ci95_low", "new_ci95_high",
           "new_p_value"], followups)
    inside = sum(r[7] for r in rows)
    print(f"Monte Carlo: formula inside the 95% interval in {inside}/{len(rows)} comparisons "
          f"({100 * inside / len(rows):.1f}%, about 95% expected)")
    for f in followups:
        print(f"  ALARM {f[2]} n={f[0]} p={f[1]}: {f[4]} hits, {f[3] * f[5]:.1f} expected, p-value {f[6]:.1g}")
        print(f"    fresh 10x repeat: {f[7]} hits, {f[3] * f[8]:.1f} expected, p-value {f[12]:.2g}")
    if worst > 1e-12 or any(f[12] < 0.01 for f in followups):
        raise SystemExit("Stage 1 FAILED: simulation and formula disagree")


if __name__ == "__main__":
    main()
