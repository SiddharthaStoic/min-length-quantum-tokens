"""Recheck the Stage 1 alarm: n=32, blind guess valid, 14 hits where 3.05 were expected."""
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import binom, binomtest, chi2_contingency

from qtoken import independent, montecarlo
from qtoken.parallel import workers

OUT = Path(__file__).resolve().parents[1] / "results"
N, K = 32, 16
RATE = (2**K - 1) / (2**N - 1)
CHUNK, CHUNKS = 100_000, 50  # 5 million trials
COMPARISONS = 300  # Monte Carlo comparisons in Stage 1


def independent_chunk(i):
    """A from Philox with the independent sampler; guess from SFC64, a different stream."""
    a_seq, g_seq = np.random.SeedSequence([20261229, i]).spawn(2)
    V = independent.sample_basis(np.random.Generator(np.random.Philox(a_seq)), CHUNK, N, K)
    g = np.random.Generator(np.random.SFC64(g_seq)).integers(1, 2**N, size=CHUNK, dtype=np.uint64)
    return int(independent.orthogonal_to_all(V, g).sum())


def dependence_chunk(j):
    """The ORIGINAL Stage 1 code, fresh seed. Compare its guess with one from a separate stream.

    Statistic: how many of the 16 basis rows the guess is orthogonal to. If the guess
    reused A's random numbers, the two histograms would differ.
    """
    R, _, _, guess, _ = montecarlo.draw(N, 0.02, 200_000, [20261228, 32, 3, 2, j])
    other = np.random.Generator(np.random.SFC64([77, j])).integers(1, 2**N, size=len(R), dtype=np.uint64)
    hist = lambda g: np.bincount(((np.bitwise_count(R & g[:, None]) & 1) == 0).sum(axis=1), minlength=K + 1)
    return hist(guess), hist(other)


def main():
    with ProcessPoolExecutor(max_workers=workers()) as ex:
        dep = ex.map(dependence_chunk, range(5))
        hits = list(ex.map(independent_chunk, range(CHUNKS)))
        dep = list(dep)

    rows = []
    one_sided = binom.sf(13, 200_000, RATE)
    two_sided = binomtest(14, 200_000, RATE).pvalue
    rows.append(["stage1_original", 200_000, 14, 200_000 * RATE, one_sided, "P(14 or more) in that one cell"])
    # One- and two-sided agree here: the low side (few hits) is never this surprising.
    rows.append(["two_sided_p_value_that_cell", 200_000, 14, 200_000 * RATE, two_sided, ""])
    rows.append(["any_of_300_bonferroni", "", "", "", min(1, COMPARISONS * two_sided),
                 "upper bound: a result this extreme somewhere among 300 comparisons; valid even though they are correlated"])
    rows.append(["any_of_300_if_independent", "", "", "", 1 - (1 - two_sided) ** COMPARISONS, "Sidak"])
    six = 14 + 3 + 2 + 5 + 4 + 2  # blind_guess_valid at n=32 for all six noise levels, Stage 1
    rows.append(["stage1_all_six_n32_cells", 1_200_000, six, 1_200_000 * RATE, binom.sf(six - 1, 1_200_000, RATE),
                 "the guess ignores p, so the six cells repeat the same experiment"])
    rows.append(["stage1_other_five_n32_cells", 1_000_000, six - 14, 1_000_000 * RATE,
                 binomtest(six - 14, 1_000_000, RATE).pvalue, "the six cells without the alarming one"])
    rows.append(["stage1_followup_fresh_10x", 2_000_000, 27, 2_000_000 * RATE,
                 binomtest(27, 2_000_000, RATE).pvalue, "already in stage1_followup.csv"])
    first, total = sum(hits[:2]), sum(hits)
    rows.append(["independent_first_200k", 200_000, first, 200_000 * RATE,
                 binomtest(first, 200_000, RATE).pvalue, "Philox + sequential sampler; SFC64 guesses"])
    t = binomtest(total, CHUNK * CHUNKS, RATE)
    ci = t.proportion_ci(0.95, method="wilson")
    rows.append(["independent_5M", CHUNK * CHUNKS, total, CHUNK * CHUNKS * RATE, t.pvalue,
                 f"rate 95% CI {ci.low:.3e} to {ci.high:.3e}; exact {RATE:.3e}"])
    orig = sum(d[0] for d in dep)
    other = sum(d[1] for d in dep)
    bins = lambda h: [h[:5].sum(), *h[5:12], h[12:].sum()]  # merge sparse tails
    chi = chi2_contingency([bins(orig), bins(other)])
    rows.append(["dependence_test_1M", 1_000_000, int(orig[K]), 1_000_000 * RATE, chi.pvalue,
                 f"chi-square, original guess vs separate-stream guess; separate-stream hits {int(other[K])}"])

    OUT.mkdir(exist_ok=True)
    with open(OUT / "stage2_recheck_n32.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["check", "trials", "hits", "expected_hits", "probability", "note"])
        w.writerows(rows)
    with open(OUT / "stage2_recheck_dependence.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["rows_orthogonal_to_guess", "original_code_guess", "separate_stream_guess"])
        w.writerows([[z, int(orig[z]), int(other[z])] for z in range(K + 1)])
    for r in rows:
        print(f"  {r[0]:30s} hits {str(r[2]):>4s}  expected {r[3] if r[3] == '' else f'{r[3]:7.2f}'}  probability {r[4]:.3g}")
    if t.pvalue < 0.001 or chi.pvalue < 0.001:
        raise SystemExit("Recheck FAILED")


if __name__ == "__main__":
    main()
