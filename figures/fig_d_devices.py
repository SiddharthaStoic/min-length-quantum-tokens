"""Figure (d): honest success on three simulated IBM chips (offline fake backends, simulator only).
Data: results/stage6_designs.csv (coset (26, 1) and (34, 2)) and results/stage6_bb84_designs.csv
(BB84 (76, 2)). Each point is the worse of the two signs, with its 95% interval over 12 random keys."""
from matplotlib.patches import Rectangle

import style as S

TARGET = 0.90
CHIPS = ("kingston", "torino", "sherbrooke")
WIRING = (("device", "real wiring", dict(marker="s", fill=True, dy=0.19)),
          ("all-to-all", "all-to-all", dict(marker="o", fill=False, dy=-0.19)))


def worse_sign(rows, device, scenario, n):
    sel = [r for r in rows if r["device"] == device and r["scenario"] == scenario and int(r["n"]) == n]
    r = min(sel, key=lambda r: float(r["honest_accept"]))
    return float(r["honest_accept"]), float(r["ci_low"]), float(r["ci_high"])


def main():
    S.setup()
    coset = S.read("stage6_designs.csv")
    bb84 = S.read("stage6_bb84_designs.csv")
    designs = [(f"Coset key ({n}, {t})", coset, n, S.BLUE) for n, t in ((26, 1), (34, 2))]
    designs.append(("BB84 key (76, 2)", bb84, 76, S.VERMILION))
    t_of = {26: 1, 34: 2, 76: 2}
    for name, rows, n, _ in designs:  # the (n, t) in the label must match the CSV
        assert all(int(r["t"]) == t_of[n] for r in rows if int(r["n"]) == n)

    fig, ax = S.plt.subplots(figsize=(S.WIDTH, 22 * S.CM), constrained_layout=True)
    y, ticks, labels = 0.0, [], []
    for g, (name, rows, n, color) in enumerate(designs):
        ax.text(-0.01, y - 0.2, name, color=color, fontsize=S.MED, fontweight="bold", va="bottom", ha="left",
                transform=ax.get_yaxis_transform())
        y -= 1.0
        for chip in CHIPS:
            for sc, wname, look in WIRING:
                a, lo, hi = worse_sign(rows, chip, sc, n)
                ax.errorbar([100 * a], [y + look["dy"]], xerr=[[100 * (a - lo)], [100 * (hi - a)]], fmt=look["marker"], ms=17,
                            color=color, mfc=color if look["fill"] else "white", mew=3, elinewidth=3, capsize=6,
                            zorder=4)
            ticks.append(y)
            labels.append(chip.capitalize())
            y -= 1.0
        y -= 0.8
    # key for the two marker shapes, in the empty space beside the BB84 rows
    yk = ticks[-3]
    ax.add_patch(Rectangle((5, yk - 1.65), 62, 2.2, fc="white", ec="#888888", lw=1.8, zorder=3))
    for j, (sc, wname, look) in enumerate(WIRING):
        ax.plot([9], [yk - 1.1 * j], ls="none", marker=look["marker"], ms=17, color="black",
                mfc="black" if look["fill"] else "white", mew=3, zorder=5)
        ax.text(13, yk - 1.1 * j, {"device": "real wiring (chip's own layout)", "all-to-all": "all-to-all wiring"}[sc],
                va="center", ha="left", fontsize=S.SMALL, zorder=5)
    ax.axvline(100 * TARGET, color="black", lw=2.5, ls=(0, (6, 4)), zorder=1)
    ax.text(100 * TARGET - 1, 0.55, "90% target", ha="right", va="bottom", fontsize=S.SMALL)
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(y + 0.9, 1.25)
    ax.set_xlim(-2.5, 101)
    ax.set_xticks(range(0, 101, 20))
    ax.set_xticklabels([f"{v}%" for v in range(0, 101, 20)])
    ax.grid(axis="x", color="#CCCCCC", lw=1)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Honest success (worse of the two signs)")
    ax.set_title("Simulated IBM chips, no storage", loc="left", fontweight="bold")
    S.save(fig, "fig_d_devices")


if __name__ == "__main__":
    main()
