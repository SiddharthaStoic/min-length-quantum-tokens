"""BB84 comparison (before Stage 7): the same questions as Stages 3-5, for a BB84 token. Writes results/bb84_*.csv"""
import csv
from pathlib import Path

import numpy as np

from qtoken import bb84 as B
from qtoken.formulas import coset_guess_valid, coset_optimal_attack

OUT = Path(__file__).resolve().parents[1] / "results"
TARGETS = [(0.90, 0.01), (0.95, 0.01), (0.90, 0.001)]  # same as Stage 5
PS = np.round(np.arange(0.001, 0.05000001, 0.0005), 4)  # same as Stage 5
N_MAX = 512


def write(name, header, rows):
    OUT.mkdir(exist_ok=True)
    with open(OUT / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def shortest(p, h, tm):
    for n in range(1, N_MAX + 1):
        for t in range(0, tm[n] + 1):
            if B.honest(n, t, p) >= h:
                return n, t
    return None, None


def main():
    strict = []
    for n in range(1, 65):
        cos_opt = coset_optimal_attack(n) if n % 2 == 0 else ""
        cos_guess = coset_guess_valid(n) if n % 2 == 0 else ""
        strict.append([n, cos_opt, cos_guess, B.strict_optimum(n), B.measure_then_guess(n)])
    write("bb84_strict.csv", ["n", "coset_optimal_forgery", "coset_measure_then_guess", "bb84_optimal_forgery",
                              "bb84_measure_then_guess"], strict)
    first = lambda col, a: next(r[0] for r in strict if r[col] != "" and r[col] <= a)
    print("Strict verification (t = 0), shortest n with optimal forgery <= 1%:",
          f"coset n = {first(1, 0.01)}, BB84 n = {first(3, 0.01)}")

    small = []
    for n in range(1, 11):
        for t in range(0, 3):
            if 2 * t <= n:
                small.append([n, t, B.breidbart(n, t), B.exact_optimum(n, t), B.forgery_upper(n, t), B.relaxed_exact(n, t)])
    write("bb84_exact_small.csv", ["n", "t", "best_found_breidbart", "exact_optimum", "proved_upper_bound",
                                   "relaxed_rule_exact_numerical"], small)

    rows, ranges, highest = [], [], []
    for h, a in TARGETS:
        tm = {n: B.t_max(n, a) for n in range(1, N_MAX + 1)}
        last = None
        for p in PS:
            n, t = shortest(p, h, tm)
            if n is None:
                rows.append([h, a, p] + [""] * 8)
                continue
            hon, fu = B.honest(n, t, p), B.forgery_upper(n, t)
            rows.append([h, a, p, n, t, tm[n], hon, hon - h, fu, a - fu, B.breidbart(n, t)])
            if (n, t) != last:
                ranges.append([h, a, p, n, t])
                last = (n, t)
        for nmax in (32, 64, 128, 256, 512):
            cands = [(B.p_limit(n, tm[n], h), n, tm[n]) for n in range(1, nmax + 1) if tm[n] >= 0]
            best = max(cands) if cands else ("none", "", "")
            highest.append([h, a, nmax, *best])
    highest.append(["any", "any", "infinity (estimate)", B.asymptotic_noise_limit(), "", ""])
    write("bb84_shortest.csv", ["honest_target", "forgery_target", "p", "n", "t", "largest_allowed_t", "honest",
                                "honest_margin", "forgery_upper_bound", "forgery_margin", "best_found_breidbart"], rows)
    write("bb84_ranges.csv", ["honest_target", "forgery_target", "from_p", "n", "t"], ranges)
    write("bb84_highest.csv", ["honest_target", "forgery_target", "lengths_tested_up_to", "highest_p", "at_n", "at_t"],
          highest)

    for h, a in TARGETS:
        r = next(r for r in rows if r[0] == h and r[1] == a and abs(r[2] - 0.02) < 1e-9)
        print(f"  {h:.0%}/{a:g} at p = 2%: BB84 shortest proved (n, t) = ({r[3]}, {r[4]}); honest {r[6]:.4f}, "
              f"forgery bound {r[8]:.5f}, Breidbart attack {r[10]:.5f}")
    for r in highest:
        if r[0] == "any":
            print(f"  long-key estimate (not proved): p below {100 * r[3]:.2f}%")
        elif r[2] == 512 and r[3] != "none":
            print(f"  {r[0]:.0%}/{r[1]:g}: highest p with n <= 512: {100 * r[3]:.3f}% at (n, t) = ({r[4]}, {r[5]})")


if __name__ == "__main__":
    main()
