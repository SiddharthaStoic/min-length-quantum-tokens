"""Figure (a): how a coset key works, with the n = 4 example from LEARN.md (Stage 2):
A = {0000, 1100, 0110, 1010}, slide s = 0001, signs s' = 1000.

The script first computes the example exactly (state vector, 16 amplitudes) and writes
results/fig_a_coset_example.csv; the drawing then reads only that CSV.
"""
import csv
from fractions import Fraction
from itertools import product

import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

import style as S

N = 4
A_BASIS = ("1100", "0110")
SHIFT, SIGNS = "0001", "1000"
MEASURED = "0001"  # the sign-0 result in the "try both" row (the first string of A + s)


def bits(x):
    return np.array([int(c) for c in x])


def compute():
    strings = ["".join(b) for b in product("01", repeat=N)]
    A = sorted({"".join(map(str, (sum(c * bits(v) for c, v in zip(cs, A_BASIS)) % 2))) for cs in product((0, 1), repeat=2)})
    psi = np.zeros(2**N)
    for a in A:
        x = "".join(str(int(u) ^ int(v)) for u, v in zip(a, SHIFT))
        psi[int(x, 2)] = (-1) ** int(bits(a) @ bits(SIGNS) % 2) / np.sqrt(len(A))
    H1 = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    H = H1
    for _ in range(N - 1):
        H = np.kron(H, H1)
    p0 = psi**2
    p1 = (H @ psi) ** 2
    after = np.zeros(2**N)
    after[int(MEASURED, 2)] = 1
    p_both = (H @ after) ** 2
    valid0 = {"".join(str(int(u) ^ int(v)) for u, v in zip(a, SHIFT)) for a in A}
    perp = [y for y in strings if all(bits(y) @ bits(a) % 2 == 0 for a in A)]
    valid1 = {"".join(str(int(u) ^ int(v)) for u, v in zip(y, SIGNS)) for y in perp}
    rows = []
    for x in strings:
        i = int(x, 2)
        rows.append([x, round(psi[i] * 2) / 2 if psi[i] else 0, Fraction(p0[i]).limit_denominator(64),
                     int(x in valid0), Fraction(p1[i]).limit_denominator(64), int(x in valid1),
                     Fraction(p_both[i]).limit_denominator(64)])
    with open(S.RESULTS / "fig_a_coset_example.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["string", "amplitude", "P_sign0", "accepted_for_sign0", "P_sign1", "accepted_for_sign1",
                    f"P_after_measuring_{MEASURED}_then_H"])
        w.writerows(rows)


def box(ax, x, y, w, h, text, fc="white", ec="black", size=S.SMALL, weight="normal"):
    ax.add_patch(FancyBboxPatch((x, y - h / 2), w, h, boxstyle="round,pad=0.05,rounding_size=0.25", fc=fc, ec=ec,
                                lw=2.5))
    ax.text(x + w / 2, y, text, ha="center", va="center", fontsize=size, fontweight=weight)
    return x + w


def arrow(ax, x0, x1, y):
    ax.add_patch(FancyArrowPatch((x0 + 0.1, y), (x1 - 0.1, y), arrowstyle="-|>", mutation_scale=28, lw=2.5,
                                 color="black"))
    return x1


def main():
    compute()
    S.setup()
    rows = S.read("fig_a_coset_example.csv")
    amp = {r["string"]: float(r["amplitude"]) for r in rows}
    ok0 = [r["string"] for r in rows if r["accepted_for_sign0"] == "1"]
    ok1 = [r["string"] for r in rows if r["accepted_for_sign1"] == "1"]
    can1 = [r["string"] for r in rows if Fraction(r["P_sign1"]) > 0]
    both = {r["string"]: Fraction(r[f"P_after_measuring_{MEASURED}_then_H"]) for r in rows}
    p_ok0 = sum(Fraction(r["P_sign0"]) for r in rows if r["accepted_for_sign0"] == "1")
    p_ok1 = sum(Fraction(r["P_sign1"]) for r in rows if r["accepted_for_sign1"] == "1")
    p_both = sum(both[x] for x in ok1)
    assert set(can1) == set(ok1)

    W, Hh = 26, 26
    fig = S.plt.figure(figsize=(W * S.CM, Hh * S.CM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(-1, Hh - 1)
    ax.axis("off")

    # the key and the token, written from the CSV
    ax.text(0.4, 24.2, "How a coset key works (n = 4)", fontsize=S.BIG, fontweight="bold", va="center")
    xor = lambda u, v: "".join(str(int(a) ^ int(b)) for a, b in zip(u, v))
    A = sorted(xor(x, SHIFT) for x in ok0)
    ax.text(0.4, 22.8, f"Secret (verifier only): A = {{{', '.join(A)}}}", fontsize=S.SMALL, va="center")
    ax.text(0.4, 21.75, f"slide s = {SHIFT},  signs s$'$ = {SIGNS}", fontsize=S.SMALL, va="center")
    terms = [x for x in sorted(amp) if amp[x]]
    ket = " ".join(("+" if amp[x] > 0 else "$-$") + f" |{x}$\\rangle$" for x in terms)
    ket = ket[2:] if ket.startswith("+") else ket
    lead = Fraction(abs(amp[terms[0]])).limit_denominator(16)
    assert all(Fraction(abs(amp[x])).limit_denominator(16) == lead for x in terms)
    ax.text(0.4, 20.55, f"Token $\\psi$ = {lead} ( {ket} )",
            fontsize=S.SMALL, va="center")

    L, BH, AR, MW, HW = 4.2, 2.1, 0.95, 4.0, 4.6  # label column, box height, arrow, box widths
    ys = (18.4, 13.4, 8.4)
    for y, title in zip(ys, ("Sign 0", "Sign 1", "Both?")):
        ax.text(0.4, y, title, fontsize=S.MED, fontweight="bold", va="center")
    psi = lambda y: box(ax, L, y, 1.5, BH, "$\\psi$", fc="#DDEEFF", size=S.MED)
    # row 1: measure directly
    y = ys[0]
    x = arrow(ax, psi(y), psi(y) + AR, y)
    box(ax, x, y, MW, BH, "Measure")
    ax.text(L, y - 2.0, f"Gives {', '.join(ok0[:2])}, {ok0[2]} or {ok0[3]}", fontsize=S.SMALL, va="center")
    ax.text(L, y - 2.95, f"$\\checkmark$ always accepted ({float(p_ok0):.0%})", fontsize=S.SMALL, va="center",
            color=S.GREEN, fontweight="bold")
    # row 2: H on every qubit, then measure
    y = ys[1]
    x = arrow(ax, psi(y), psi(y) + AR, y)
    x = box(ax, x, y, HW, BH, "H on all\nqubits")
    x = arrow(ax, x, x + AR, y)
    box(ax, x, y, MW, BH, "Measure")
    ax.text(L, y - 2.0, f"Gives {', '.join(ok1[:2])}, {ok1[2]} or {ok1[3]}", fontsize=S.SMALL, va="center")
    ax.text(L, y - 2.95, f"$\\checkmark$ always accepted ({float(p_ok1):.0%})", fontsize=S.SMALL, va="center",
            color=S.GREEN, fontweight="bold")
    # row 3: sign 0 first, then try sign 1 on what is left
    y = ys[2]
    x = arrow(ax, psi(y), psi(y) + AR, y)
    x = box(ax, x, y, MW, BH, "Measure")
    x = arrow(ax, x, x + AR, y)
    x = box(ax, x, y, 3.2, BH, f"{MEASURED}\n(sign 0)", fc="#EEEEEE")
    x = arrow(ax, x, x + AR, y)
    x = box(ax, x, y, HW, BH, "H on all\nqubits")
    x = arrow(ax, x, x + AR, y)
    box(ax, x, y, MW, BH, "Measure")
    # the 16 equally likely results, accepted ones marked
    strings = [r["string"] for r in rows]
    cell, gap = 1.12, 0.12
    y0 = y - 2.35
    for j, s in enumerate(strings):
        good = s in ok1
        ax.add_patch(Rectangle((L + j * (cell + gap), y0 - cell / 2), cell, cell, lw=2.5, ec="black",
                               fc=S.GREEN if good else "white", hatch="//" if good else None))
        if good:
            ax.text(L + j * (cell + gap) + cell / 2, y0, "$\\checkmark$", ha="center", va="center",
                    fontsize=S.SMALL, color="white", fontweight="bold")
    probs = sorted(set(both.values()))
    ax.text(L, y0 - 1.2, f"All {len(strings)} results equally likely ({probs[0]} each);",
            fontsize=S.SMALL, va="center")
    ax.text(L, y0 - 2.15, f"$\\times$ only {len(ok1)} are accepted ({float(p_both):.0%})", fontsize=S.SMALL,
            va="center", color=S.VERMILION, fontweight="bold")
    # the best possible attack at this n (Stage 3), read from results/bb84_strict.csv
    best = float([r for r in S.read("bb84_strict.csv") if int(r["n"]) == N][0]["coset_optimal_forgery"])
    ax.text(L, y0 - 3.1, f"A cleverer attack reaches {best:.0%} (see b).", fontsize=S.SMALL, va="center",
            style="italic")
    # why
    ax.text(0.4, 0.45, "Measuring turns the token into one plain string.\n"
                       "The +/$-$ signs that sign 1 needs are destroyed,\n"
                       "so the second signature is only a guess.",
            fontsize=S.SMALL, va="center", linespacing=1.15)
    S.save(fig, "fig_a_schematic")


if __name__ == "__main__":
    main()
