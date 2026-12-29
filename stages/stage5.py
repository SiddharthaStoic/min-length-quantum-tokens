"""Stage 5: shortest useful key against noise, proved bounds only. Writes results/stage5_*.csv"""
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from math import comb, log2

import numpy as np

from qtoken import design as D
from qtoken.parallel import workers

OUT = Path(__file__).resolve().parents[1] / "results"
TARGETS = [(0.90, 0.01), (0.95, 0.01), (0.90, 0.001)]
PS = np.round(np.arange(0.001, 0.05000001, 0.0005), 4)
N_MAX = 512
COMPARE = [(26, 1), (34, 2)]


def write(name, header, rows):
    OUT.mkdir(exist_ok=True)
    with open(OUT / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def job(n):
    return n, D.bounds_for_n(n, max(a for _, a in TARGETS))


def main():
    with ProcessPoolExecutor(max_workers=workers()) as ex:
        table = dict(ex.map(job, range(N_MAX, 1, -2)))  # large n first: those are slow

    rows, ranges = [], []
    for h, a in TARGETS:
        prev = None
        for p in PS:
            n, t, tm = D.shortest(p, h, a, table)
            if n is None:
                rows.append([h, a, p, "", "", "", "", "", "", "", "none tested works"])
                cur = None
            else:
                hl, fu = D.honest_lower(n, t, p), table[n][t]
                rows.append([h, a, p, n, t, tm, hl, hl - h, fu, a - fu, a / fu])
                cur = (n, t)
            if cur != prev:
                ranges.append([h, a, p, *(cur or ("none", "none"))])
                prev = cur
    write("stage5_shortest.csv", ["honest_target", "forgery_target", "p", "n", "t", "largest_allowed_t",
                                  "honest_lower_bound", "honest_margin", "forgery_upper_bound",
                                  "forgery_margin", "forgery_target_over_bound"], rows)
    write("stage5_ranges.csv", ["honest_target", "forgery_target", "from_p", "n", "t"], ranges)

    # robustness: for every n, the most noise it can take (with its largest allowed t)
    robust, highest = [], []
    for h, a in TARGETS:
        best = (0.0, None, None)
        for n in sorted(table):
            tm = D.t_max(table[n], a)
            pl = D.p_limit(n, tm, h)
            robust.append([h, a, n, tm, pl])
            if pl > best[0]:
                best = (pl, n, tm)
            if n in (32, 64, 128, 256, 512):
                highest.append([h, a, n, best[0], best[1], best[2]])
    write("stage5_robustness.csv", ["honest_target", "forgery_target", "n", "largest_allowed_t", "max_p"], robust)
    highest.append(["any", "any", "infinity (estimate)", D.asymptotic_noise_limit(), "", ""])
    write("stage5_highest.csv", ["honest_target", "forgery_target", "lengths_tested_up_to", "highest_p",
                                 "at_n", "at_t"], highest)

    # Where does the ~11% ceiling come from? Compare our proved bound with a concrete attack.
    ceil = []
    for n in (64, 128, 256, 512, 1024, 2048):
        ts = D.simple_attack_t_limit(n, 0.01)
        tb = D.t_max(table[n], 0.01) if n in table else ""
        for name, t in (("simple attack (lower bound)", ts), ("proved bound (any attack)", tb)):
            if t == "":
                continue
            V = sum(comb(n, i) for i in range(t + 1))
            ceil.append([n, name, t, t / n, D.binary_entropy(t / n), log2(V) / (n // 2), D.p_limit(n, t, 0.9)])
    ceil.append(["infinity", "h(t/n) = 1/2", "", D.asymptotic_noise_limit(),
                 D.binary_entropy(D.asymptotic_noise_limit()), 1.0, D.asymptotic_noise_limit()])
    write("stage5_ceiling.csv", ["n", "limited_by", "largest_t_with_forgery_le_1pct", "t_over_n", "h_of_t_over_n",
                                 "log2V_over_k", "max_p_for_honest_90pct"], ceil)

    comp = []
    for h, a in TARGETS:
        for n, t in COMPARE:
            fu = table[n][t] if t < len(table[n]) else 1.0
            pl = D.p_limit(n, t, h)
            hl = D.honest_lower(n, t, 0.02)
            comp.append([h, a, n, t, fu, fu <= a, a - fu, pl, pl - 0.02, hl, hl - h])
    write("stage5_compare.csv", ["honest_target", "forgery_target", "n", "t", "forgery_upper_bound",
                                 "forgery_ok", "forgery_margin", "max_p_honest", "p_headroom_above_2pct",
                                 "honest_lower_at_2pct", "honest_margin_at_2pct"], comp)

    for h, a in TARGETS:
        print(f"Targets honest >= {h:.0%}, forgery <= {a:g}: shortest proved design")
        for r in ranges:
            if r[0] == h and r[1] == a:
                print(f"   from p = {100 * r[2]:.2f}%:  n = {r[3]}, t = {r[4]}")
    print("Highest tolerable p (lengths up to n = ...):")
    for r in highest:
        if r[0] == "any":
            print(f"  long-key estimate (not proved): p below {100 * r[3]:.2f}%")
            continue
        print(f"  {r[0]:.0%}/{r[1]:g}: n <= {r[2]:3d}: p up to {100 * r[3]:.3f}%  (n = {r[4]}, t = {r[5]})")
    print("Compare (26,1) and (34,2):")
    for r in comp:
        print(f"  {r[0]:.0%}/{r[1]:g} (n={r[2]}, t={r[3]}): forgery bound {r[4]:.5f} ({'ok' if r[5] else 'FAILS'}); "
              f"honest holds up to p = {100 * r[7]:.3f}%  (honest bound at 2%: {r[9]:.4f})")


if __name__ == "__main__":
    main()
