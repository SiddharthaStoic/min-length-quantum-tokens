"""Check: with strict verification, which bit-flip rates allow honest >= h AND attack <= a?"""
import csv
from pathlib import Path

from qtoken import targets as T

OUT = Path(__file__).resolve().parents[1] / "results"
PAIRS = [(0.90, 0.01), (0.95, 0.01), (0.90, 0.001)]


def main():
    rows = []
    for h, a in PAIRS:
        for model, (token, what, _) in T.ATTACKS.items():
            n, p, p_plain = T.shortest(h, a, model)
            ok = T.every_lower_p_works(h, a, model, p) if n else ""
            rows.append([h, a, model, token, what, n, n // 2 if n else "", p, p_plain, ok])
    OUT.mkdir(exist_ok=True)
    with open(OUT / "stage3_targets.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["honest_target", "attack_target", "attack_model", "token", "attack_is", "shortest_n", "k",
                    "max_bit_flip_rate", "max_rate_without_lucky_term", "every_lower_rate_works"])
        w.writerows(rows)
    print("targets          attack model               shortest n   max bit-flip rate (without lucky term)")
    for r in rows:
        rate = f"{100 * r[7]:.4f}%  ({100 * r[8]:.4f}%)" if r[5] else "none"
        print(f"  {100 * r[0]:.0f}% / {100 * r[1]:g}%  {r[2]:26s} {str(r[5]):>4s}      {rate}")


if __name__ == "__main__":
    main()
