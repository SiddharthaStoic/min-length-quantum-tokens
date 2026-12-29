"""Figure (c): shortest proved key length against noise p, honest >= 90% and forgery <= 1%.
Data: results/stage5_shortest.csv and results/bb84_shortest.csv (p up to 5%, every length searched),
results/stage5_highest.csv and results/bb84_highest.csv (highest p reachable with keys up to 64, 128,
256 and 512 qubits, and each verification rule's long-key limit, the "infinity (estimate)" row)."""
import numpy as np

import style as S

HONEST, FORGERY = "0.9", "0.01"


def shortest(name):
    rows = [r for r in S.read(name) if r["honest_target"] == HONEST and r["forgery_target"] == FORGERY]
    return np.array([float(r["p"]) for r in rows]), np.array([int(r["n"]) for r in rows]), \
        np.array([int(r["t"]) for r in rows])


def highest(name):
    rows = [r for r in S.read(name) if r["honest_target"] in (HONEST, "any")]
    pts = [(float(r["highest_p"]), int(r["at_n"])) for r in rows
           if r["honest_target"] == HONEST and r["forgery_target"] == FORGERY and r["highest_p"] != "none"]
    limit = [float(r["highest_p"]) for r in rows if r["honest_target"] == "any"][0]
    return sorted(pts), limit


def main():
    S.setup()
    fig, ax = S.plt.subplots(figsize=(S.WIDTH, 20 * S.CM), constrained_layout=True)
    ymin, ymax = 6, 1500
    specs = [("stage5", S.COSET, "Coset key", 0.50), ("bb84", S.BB84, "BB84 key", 0.50)]
    for prefix, look, name, _ in specs:
        p, n, t = shortest(f"{prefix}_shortest.csv")
        pts, limit = highest(f"{prefix}_highest.csv")
        # step curve over the fully searched range (p <= 5%)
        ax.step(100 * p, n, where="post", color=look["color"], ls=look["ls"], lw=4, zorder=3)
        # one marker per design (where the shortest length changes)
        change = np.r_[True, n[1:] != n[:-1]]
        ax.plot(100 * p[change], n[change], ls="none", marker=look["marker"], color=look["color"], ms=15, zorder=4)
        # beyond 5%: highest p reachable with longer keys (hollow markers, thin line)
        hp = [q for q, m in pts if q > p[-1]]
        hn = [m for q, m in pts if q > p[-1]]
        ax.plot([100 * p[-1]] + [100 * q for q in hp], [n[-1]] + hn, color=look["color"], ls=":", lw=3, zorder=2)
        ax.plot([100 * q for q in hp], hn, ls="none", marker=look["marker"], color=look["color"], ms=15,
                markerfacecolor="white", markeredgewidth=3, zorder=4)
        # the verification rule's long-key limit
        ax.axvline(100 * limit, color=look["color"], ls=look["ls"], lw=3, zorder=1)
        if prefix == "stage5":
            ax.text(100 * limit - 0.25, ymin * 1.15, f"{100 * limit:.1f}%: limit of the\ncoset verification rule",
                    color=look["color"], ha="right", va="bottom", fontsize=S.SMALL, linespacing=1.1)
        else:
            ax.text(100 * limit - 0.2, ymin * 1.15, f"{100 * limit:.1f}%:\nlimit of\nthe BB84\nrule",
                    color=look["color"], ha="right", va="bottom", fontsize=S.SMALL, linespacing=1.1)
        # the design at p = 2%
        i = int(np.argmin(abs(p - 0.02)))
        if prefix == "bb84":
            xy, ha = (100 * p[i] - 0.3, n[i] * 1.9), "right"
        else:
            xy, ha = (100 * p[i] + 0.8, n[i] * 0.66), "left"
        label = f"({n[i]}, {t[i]})"
        if prefix == "stage5":  # how far the 2% design keeps working, from results/stage5_compare.csv
            row = [r for r in S.read("stage5_compare.csv") if r["honest_target"] == HONEST
                   and r["forgery_target"] == FORGERY and int(r["n"]) == n[i] and int(r["t"]) == t[i]][0]
            label += f" works\nup to {100 * float(row['max_p_honest']):.2f}%"
        ax.annotate(label, (100 * p[i], n[i]), xytext=xy, ha=ha, va="center", color=look["color"], linespacing=1.1,
                    fontsize=S.SMALL, fontweight="bold",
                    arrowprops=dict(arrowstyle="-", color=look["color"], lw=2, shrinkB=8))
    # direct series labels
    ax.text(0.3, 330, "BB84 key", color=S.VERMILION, fontsize=S.MED, fontweight="bold", ha="left")
    ax.text(5.9, 40, "Coset key", color=S.BLUE, fontsize=S.MED, fontweight="bold", ha="left")
    ax.text(0.3, ymax * 0.97, "Hollow: above 5% noise,\nkeys up to 512 qubits",
            fontsize=S.SMALL, ha="left", va="top", color="black", linespacing=1.1)
    ax.plot([2, 2], [ymin, 700], color="black", lw=1.5, ls=(0, (2, 3)), zorder=0)
    ax.text(2.1, ymin * 1.08, "p = 2%", ha="left", va="bottom", fontsize=S.SMALL)
    ax.set_yscale("log")
    ax.set_ylim(ymin, ymax)
    ax.set_yticks([16, 32, 64, 128, 256, 512])
    ax.set_yticklabels(["16", "32", "64", "128", "256", "512"])
    ax.minorticks_off()
    ax.set_xlim(0, 15.5)
    ax.set_xticks(range(0, 16, 2))
    ax.set_xticklabels([f"{x}%" for x in range(0, 16, 2)])
    ax.set_xlabel("Bit-flip noise p")
    ax.set_ylabel("Shortest proved key length n")
    ax.set_title("Honest $\\geq$ 90%, forgery $\\leq$ 1%", loc="left", fontweight="bold")
    S.save(fig, "fig_c_shortest")


if __name__ == "__main__":
    main()
