"""Figure (b): the best possible cheat against key length. Data: results/bb84_strict.csv
(no noise, no errors forgiven, t = 0)."""
import numpy as np

import style as S

N_MAX = 48
TARGET = 0.01


def main():
    S.setup()
    rows = S.read("bb84_strict.csv")
    n = np.array([int(r["n"]) for r in rows])
    keep = n <= N_MAX
    col = lambda c: np.array([float(r[c]) if r[c] else np.nan for r in rows])[keep]
    n = n[keep]
    # (column, look, label, label position (x, y), arrow target n or None, crossing-label position (x, y))
    series = [
        ("coset_optimal_forgery", S.COSET, "Coset key:\nbest cheat  2/(2$^k$+1)", (32.5, 3.4e-5), None, (10.8, 3.2e-4)),
        ("coset_measure_then_guess", S.MTG, "Coset key: measure,\nthen guess  2$^{-k}$", (1, 3.5e-8), 34, (10.8, 2.6e-3)),
        ("bb84_optimal_forgery", S.BB84, "BB84 key: best cheat\ncos$^2$($\\pi$/8)$^n$", (26.5, 0.07), None, (33, 6e-4)),
    ]
    fig, ax = S.plt.subplots(figsize=(S.WIDTH, 19 * S.CM), constrained_layout=True)
    ax.axhline(TARGET, color="black", lw=2.5, ls=(0, (6, 4)), zorder=1)
    ax.text(N_MAX, TARGET * 1.3, "1% target", ha="right", va="bottom", fontsize=S.SMALL)
    for c, look, label, (lx, ly), arrow_n, (cx, cy) in series:
        y = col(c)
        ok = np.isfinite(y)
        xs, ys = n[ok], y[ok]
        hollow = c == "coset_measure_then_guess"
        ax.plot(xs, ys, color=look["color"], ls=look["ls"], marker=look["marker"], markevery=4,
                markerfacecolor="white" if hollow else look["color"], markeredgewidth=2.5, zorder=3)
        first = xs[np.argmax(ys <= TARGET)]  # shortest length with forgery <= 1%, read from the CSV
        fy = ys[xs == first][0]
        ax.plot([first], [fy], marker=look["marker"], ms=26, color=look["color"], markerfacecolor="none",
                markeredgewidth=3, zorder=4)
        ax.annotate(f"n = {first}", (first, fy), xytext=(cx, cy), ha="right" if cx < first else "left", va="center",
                    fontsize=S.SMALL, color=look["color"], fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=look["color"], lw=2, shrinkB=14))
        ax.text(lx, ly, label, color=look["color"], fontsize=S.SMALL, va="bottom", ha="left", linespacing=1.15)
        if arrow_n is not None:
            ty = ys[xs == arrow_n][0]
            ax.annotate("", (arrow_n, ty), xytext=(lx + 21.5, ly * (6 if c.startswith("coset_opt") else 4)),
                        arrowprops=dict(arrowstyle="->", color=look["color"], lw=2.5, shrinkA=4, shrinkB=10))
    ax.set_yscale("log")
    ax.set_ylim(1e-8, 1.5)
    ax.set_xlim(0, N_MAX + 1)
    ax.set_yticks([1, 1e-2, 1e-4, 1e-6, 1e-8])
    ax.set_yticklabels(["1", "1%", "10$^{-4}$", "10$^{-6}$", "10$^{-8}$"])
    ax.set_xlabel("Key length n (qubits)")
    ax.set_ylabel("Chance a cheater forges")
    ax.set_title("Best possible cheat, no noise", loc="left", fontweight="bold")
    S.save(fig, "fig_b_forgery")


if __name__ == "__main__":
    main()
