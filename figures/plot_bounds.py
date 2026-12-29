#!/usr/bin/env python3
"""
Generate figures/kg_d_to_n_bounds.png from data/comparison.csv.

Compares certified vector-valued Davie-Reeds lower bounds on K_G(d -> 2) and K_G(inf -> n)
against Briet-Buhrman-Toner (2011), Designolle-Vertesi-Pokutta (2024-2026), Eriksson (2026),
and the December 2026 composition baseline using K_G^R >= 1.773437 (teorth/optimizationproblems
PRs #1481 and #1531).
"""

import csv
from math import exp, lgamma
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image


def bbt_g(n: int) -> float:
    return 2.0 / n * exp(2.0 * (lgamma((n + 1) / 2.0) - lgamma(n / 2.0)))


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    csv_path = repo_root / "data" / "comparison.csv"
    out_path = repo_root / "figures" / "kg_d_to_n_bounds.png"

    with open(csv_path, "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 11,
        "text.color": "#191919",
        "axes.labelcolor": "#555555",
        "xtick.color": "#555555",
        "ytick.color": "#555555",
    })

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.4), dpi=160)
    blue, orange, teal = "#257de0", "#f47230", "#00b894"

    # Left panel: K_G(d -> 2)
    ax0 = axes[0]
    ds = list(range(3, 17))
    new_d2 = [
        float(next(r for r in rows if r["d"] == str(d) and r["n"] == "2")["new_certified"])
        for d in ds
    ]
    num_dvp = {3: 1.1028, 4: 1.1741, 5: 1.1540, 6: 1.1846, 7: 1.2139, 8: 1.2251}

    ax0.plot(ds, new_d2, color=blue, lw=2.0, marker="o", ms=6.5, mec="white", mew=1.4,
             label="This work, certified")
    ax0.plot(ds, [bbt_g(d) / bbt_g(2) for d in ds], color=orange, lw=2.0, marker="s", ms=5.8,
             mec="white", mew=1.4, label="Briet, Buhrman, Toner 2011, rigorous")
    ax0.plot(list(num_dvp), list(num_dvp.values()), ls="", color=teal, marker="D", ms=7.2,
             mec="white", mew=1.4, label="Designolle et al. 2024 to 2026, uncertified numerics")

    ax0.annotate("1.15249", (4, new_d2[1]), xytext=(2.55, 1.157), fontsize=9.8)
    ax0.annotate("1.24115", (8, new_d2[5]), xytext=(7.25, 1.253), fontsize=9.8)
    ax0.set_title(r"Lower bounds on $K_G(d \to 2)$: advantage over real qubits", loc="left", fontsize=12.2)
    ax0.set_xlabel("Vector dimension d")
    ax0.set_ylabel("Violation ratio")
    ax0.set_xticks(ds[1::2])
    ax0.set_ylim(1.06, 1.32)

    # Right panel: K_G(inf -> n)
    ax1 = axes[1]
    ns = [3, 4, 5, 6, 8]
    get_inf = lambda n: next(r for r in rows if r["d"] == "inf" and r["n"] == str(n))
    KU = {
        3: 1.445134973191,
        4: 1.518985686137,
        5: 1.571478298885,
        6: 1.608560856330,
        8: 1.654291763476,
    }
    kg_r_lower = 1.773437

    ax1.plot(ns, [float(get_inf(n)["new_certified"]) for n in ns], color=blue, lw=2.0,
             marker="o", ms=6.5, mec="white", mew=1.4, label="This work, certified")
    ax1.plot(ns, [1.0 / bbt_g(n) for n in ns], color=orange, lw=2.0, marker="s", ms=5.8,
             mec="white", mew=1.4, label="Briet, Buhrman, Toner 2011, rigorous")
    ax1.plot(ns, [kg_r_lower / KU[n] for n in ns], color="#f2a600", lw=2.0, marker="^", ms=7.2,
             mec="white", mew=1.4, label="Composition of best Dec 2026 records")
    ax1.plot([3, 4, 8], [1.18104, 1.13420, 1.06548], ls="", color="#ee7fac", marker="v", ms=8.0,
             mec="white", mew=1.4, label="Eriksson Dec 2026, certified")

    ax1.annotate("1.23246", (3, 1.23246), xytext=(3.14, 1.236), fontsize=9.8)
    ax1.annotate("1.17839", (4, 1.17839), xytext=(4.14, 1.182), fontsize=9.8)
    ax1.set_title(r"Lower bounds on $K_G(\infty \to n)$", loc="left", fontsize=12.2)
    ax1.set_xlabel("Comparison dimension n")
    ax1.set_xticks(ns)
    ax1.set_ylim(1.04, 1.26)

    for ax in axes:
        ax.grid(axis="y", color="#e8e8e8", lw=0.8)
        ax.set_axisbelow(True)
        for spine in ("top", "right", "left"):
            ax.spines[spine].set_visible(False)
        ax.spines["bottom"].set_color("#cccccc")
        ax.tick_params(length=0)

    ax0.legend(frameon=False, loc="lower right", fontsize=9.4)
    ax1.legend(frameon=False, loc="upper right", fontsize=9.4)
    fig.tight_layout(w_pad=3.0)
    fig.savefig(out_path, facecolor="white")
    plt.close(fig)

    # Losslessly optimize PNG palette to keep file compact (<= 150 KB) with crisp typography
    img = Image.open(out_path).convert("RGB")
    quantized = img.quantize(colors=128, method=Image.Quantize.MEDIANCUT)
    quantized.save(out_path, format="PNG", optimize=True)


if __name__ == "__main__":
    main()
