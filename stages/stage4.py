"""Stage 4: error-tolerant verification. Writes results/stage4_*.csv"""
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from qtoken import optimal as O, tolerant as T
from qtoken.parallel import workers

OUT = Path(__file__).resolve().parents[1] / "results"
SEED = 20261228
PS = [0.005, 0.01, 0.02, 0.05]
P_TARGET, HONEST_TARGET, FORGE_TARGET = 0.02, 0.90, 0.01
NS, TS = range(2, 66, 2), range(0, 7)
MC_NS = range(10, 42, 2)
PILOT, EVAL, NOISE_DRAWS, FAMILY_MAX_V = 40, 150, 2000, 600


def write(name, header, rows):
    OUT.mkdir(exist_ok=True)
    with open(OUT / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def ci(vals):
    vals = np.asarray(vals, float)
    h = 1.96 * vals.std(ddof=1) / np.sqrt(len(vals))
    return vals.mean(), vals.mean() - h, vals.mean() + h


def mc_cell(job):
    """Random keys for one (n, t). The attack-family direction is chosen on PILOT keys and then
    measured on EVAL fresh keys, so the estimate is not biased by the choice."""
    n, t = job
    B = T.ball(n, t)
    wts = np.bitwise_count(B).astype(int)
    fam = len(B) <= FAMILY_MAX_V
    pilot_rng, eval_rng = [np.random.default_rng(s) for s in np.random.SeedSequence([SEED, 4, n, t]).spawn(2)]
    b = None
    if fam:
        G = T.family_gram(n, t)
        K = np.mean([T.key_sample(pilot_rng, n, t, [], 1, B, wts, True)["K"] for _ in range(PILOT)], axis=0)
        b = T.best_direction(K, G)[1]
        norm = b @ G @ b
    samples = [T.key_sample(eval_rng, n, t, PS, NOISE_DRAWS, B, wts, fam) for _ in range(EVAL)]
    row = [n, t, len(B), EVAL]
    for p in PS:
        row += list(ci([s[p] for s in samples]))
    row += list(ci([s["guess"] for s in samples]))
    row += list(ci([b @ s["K"] @ b / norm for s in samples])) if fam else ["", "", ""]
    return row


def exact_job(n):
    return T.exact_tables(n, [t for t in TS if t <= min(n, 4)], PS)


def main():
    with ProcessPoolExecutor(max_workers=workers()) as ex:
        sdp = {(n, t, tok): ex.submit(O.solve_sdp, O.reward_operators(n, tok, t), 1e-10 if tok == "coset" else 1e-6)
               for n, t, tok in [(4, 1, "coset"), (2, 1, "coset"), (2, 1, "subspace")]}
        exact = [ex.submit(exact_job, n) for n in (8, 6, 4, 2)]
        # Skip cells where simple guessing already forges more than half the time: nothing to learn.
        cells = [(n, t) for n in MC_NS for t in TS if T.volume(n, t) <= 20000 and T.guess_bounds(n, t)[0] < 0.5]
        mc = list(ex.map(mc_cell, sorted(cells, key=lambda c: -T.volume(*c))))
        exact = sorted((r for f in exact for r in f.result()), key=lambda r: (r["n"], r["t"]))
        sdp = {k: f.result() for k, f in sdp.items()}
    mc.sort()

    keys = list(exact[0].keys())
    write("stage4_exact.csv", keys, [[r[k] for k in keys] for r in exact])
    write("stage4_montecarlo_coset.csv",
          ["n", "t", "ball_size", "keys"] + [f"honest_{p}_{s}" for p in PS for s in ("est", "lo", "hi")]
          + ["guess_est", "guess_lo", "guess_hi", "best_found_est", "best_found_lo", "best_found_hi"], mc)
    write("stage4_sdp.csv", ["token", "n", "t", "lower_bound_verified", "upper_bound_verified"],
          [[tok, n, t, lo, hi] for (n, t, tok), (lo, hi) in sdp.items()])

    bounds = []
    for n in NS:
        for t in TS:
            if t > n:
                continue
            up, how = T.forgery_upper(n, t)
            gl, gh = T.guess_bounds(n, t)
            bounds.append([n, t, T.volume(n, t)] + [v for p in PS for v in T.honest_bounds(n, t, p)]
                          + [gl, gh, up, how])
    write("stage4_bounds_coset.csv", ["n", "t", "ball_size"] + [f"honest_{p}_{s}" for p in PS for s in ("low", "high")]
          + ["guess_low", "guess_high", "forgery_upper", "upper_method"], bounds)

    # ---- decision at p = 2%: honest >= 90% and forgery <= 1% ----
    ex_by = {(r["n"], r["t"]): r for r in exact}
    mc_by = {(r[0], r[1]): r for r in mc}
    pi = PS.index(P_TARGET)
    dec = []
    for b in bounds:
        n, t = b[0], b[1]
        if (n, t) in ex_by:
            e = ex_by[(n, t)]
            h_lo = h_hi = e[f"coset_honest_{P_TARGET}"]
            f_up = f_lo = e["coset_optimal"]
            basis = "exact (every subspace)"
        else:
            h_lo, h_hi = b[3 + 2 * pi], b[4 + 2 * pi]
            f_up, f_lo = b[-2], b[-4]
            basis = f"honest: bounds; forgery: upper bound ({b[-1]}), lower = measure-then-guess bound"
        m = mc_by.get((n, t))
        found = m[-3] if m and m[-3] != "" else ""
        found_lo = m[-2] if m and m[-2] != "" else ""
        if h_lo >= HONEST_TARGET and f_up <= FORGE_TARGET:
            verdict = "MEETS (proved)"
        elif h_hi < HONEST_TARGET or f_lo > FORGE_TARGET:
            verdict = "fails (proved)"
        elif found_lo != "" and found_lo > FORGE_TARGET:
            verdict = "fails (an attack we found beats 1%; 95% CI)"
        else:
            verdict = "undecided"
        dec.append([n, t, h_lo, h_hi, found, found_lo, f_lo, f_up, verdict, basis])
    write("stage4_decision_p02.csv", ["n", "t", "honest_low", "honest_high", "best_attack_found_est",
                                      "best_attack_found_ci_low", "forgery_lower_proved", "forgery_upper_proved",
                                      "verdict", "basis"], dec)

    print(f"Exact (every subspace), coset token, p = {P_TARGET}:")
    for r in exact:
        if r["t"] <= 2:
            print(f"  n={r['n']} t={r['t']}  honest {r[f'coset_honest_{P_TARGET}']:.4f}  guess {r['coset_guess']:.4f}"
                  f"  family {r['coset_family']:.5f}  optimal {r['coset_optimal']:.5f}   "
                  f"subspace: honest {r[f'subspace_honest_{P_TARGET}']:.4f} guess {r['subspace_guess']:.4f}")
    print("SDP checks (no symmetry assumed):")
    for (n, t, tok), (lo, hi) in sdp.items():
        print(f"  {tok:8s} n={n} t={t}: between {lo:.6f} and {hi:.6f}")
    meets = [d for d in dec if d[8].startswith("MEETS")]
    print(f"Lengths meeting honest >= 90% and forgery <= 1% at p = 2% (n <= {NS[-1]}, t <= {TS[-1]}):")
    for d in meets[:8]:
        print(f"  n={d[0]} t={d[1]}  honest >= {d[2]:.4f}  forgery <= {d[7]:.5f}")
    for n, t in ((22, 1), (24, 1), (26, 1), (32, 2), (34, 2)):
        d = next(x for x in dec if x[0] == n and x[1] == t)
        f = "" if d[4] == "" else f"  best found {d[4]:.5f} (CI low {d[5]:.5f})"
        print(f"  check n={n} t={t}: honest {d[2]:.4f}-{d[3]:.4f}  forgery {d[6]:.5f}-{d[7]:.5f}{f}  -> {d[8]}")
    gaps = [r for r in exact if r["coset_optimal"] - r["coset_family"] > 1e-3]
    print(f"Attack family vs exact optimum (n <= 8): largest shortfall "
          f"{max(r['coset_optimal'] - r['coset_family'] for r in exact):.2e}")
    bad = [r for r in exact if T.forgery_upper(r["n"], r["t"])[0] < r["coset_optimal"] - 1e-12]
    if bad or any(abs(sdp[(4, 1, "coset")][i] - ex_by[(4, 1)]["coset_optimal"]) > 1e-6 for i in (0, 1)):
        raise SystemExit("Stage 4 FAILED: bound below exact value, or SDP disagrees")


if __name__ == "__main__":
    main()
