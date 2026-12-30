#!/usr/bin/env python3
"""
Generate figures/kg_d_to_n_bounds.png from data/comparison.csv after full preflight
validation of certificate.json, comparison.csv, .zenodo.json, README.md, and paper/proof.md.
"""

from __future__ import annotations

import argparse
import importlib.util
from math import exp, lgamma
import os
from pathlib import Path
import shutil
import sys
import tempfile
from types import ModuleType
from typing import Dict, List, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image


def _load_verify_exact() -> ModuleType:
    mod_path = Path(__file__).resolve().parent.parent / "verification" / "verify_exact.py"
    spec = importlib.util.spec_from_file_location("_shared_verify_exact", mod_path)
    if spec is None or spec.loader is None:
        raise ValueError(f"Unable to load verifier module at {mod_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ve = _load_verify_exact()
_require = ve._require


def bbt_g(n: int) -> float:
    _require(type(n) is int and n >= 1, f"n must be positive int, got {n!r}")
    return 2.0 / n * exp(2.0 * (lgamma((n + 1) / 2.0) - lgamma(n / 2.0)))


def validate_inputs(repo_root: Path) -> List[Dict[str, str]]:
    """Run full exact rational, certificate, CSV, metadata, and prose preflight."""
    res = ve.verify_repository_exact(repo_root, verbose=False, check_repo_extras=True)
    return res["csv_rows"]


def render_bounds_png(rows: List[Dict[str, str]], out_path: Path) -> int:
    """Render and quantize PNG into a temp file before atomic write to out_path."""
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

    with tempfile.TemporaryDirectory(prefix="groth_plot_") as tmp_str:
        tmp = Path(tmp_str)
        raw_png = tmp / "raw.png"
        staged_png = tmp / "staged.png"
        fig.savefig(raw_png, facecolor="white")
        plt.close(fig)

        img = Image.open(raw_png).convert("RGB")
        quantized = img.quantize(colors=128, method=Image.Quantize.MEDIANCUT)
        quantized.save(staged_png, format="PNG", optimize=True)
        png_bytes = staged_png.read_bytes()

    _require(png_bytes.startswith(b"\x89PNG\r\n\x1a\n"), "Rendered output missing PNG header")
    _require(len(png_bytes) <= 150 * 1024, f"Rendered PNG exceeds 150 KB target ({len(png_bytes)} bytes)")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    atomic_tmp = out_path.parent / f".{out_path.name}.tmp.{os.getpid()}"
    try:
        atomic_tmp.write_bytes(png_bytes)
        os.replace(atomic_tmp, out_path)
    finally:
        if atomic_tmp.exists():
            atomic_tmp.unlink()
    return len(png_bytes)


def run_selftest(repo_root: Path) -> int:
    print("[SELFTEST] Pre-validating clean shipped baseline...")
    rows = validate_inputs(repo_root)
    with tempfile.TemporaryDirectory(prefix="groth_plot_st_") as tmp_str:
        tmp = Path(tmp_str)
        out_tmp = tmp / "kg_d_to_n_bounds.png"
        size_bytes = render_bounds_png(rows, out_tmp)
        _require(0 < size_bytes <= 150 * 1024, f"Unexpected staged PNG size {size_bytes}")

        # Negative control: corrupted comparison.csv must fail before any PNG write
        bad_repo = tmp / "bad_repo"
        shutil.copytree(repo_root, bad_repo, ignore=shutil.ignore_patterns(".git"))
        cmp_p = bad_repo / "data" / "comparison.csv"
        cmp_p.write_text(cmp_p.read_text(encoding="utf-8").replace("1.15249", "1.15248", 1), encoding="utf-8")
        ve._expect_raises("corrupted comparison.csv", lambda: validate_inputs(bad_repo))
    print(f"[PASS] PLOT_BOUNDS SELFTEST PASSED ({size_bytes:,} bytes staged in temp).")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Generate figures/kg_d_to_n_bounds.png after full preflight validation."
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=None,
        help="Path to repository root (defaults to parent of figures/).",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Destination PNG path (defaults to <repo-root>/figures/kg_d_to_n_bounds.png).",
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="Run full preflight validation without writing any PNG.",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Pre-validate shipped inputs, render into temp, and verify negative controls.",
    )
    args = parser.parse_args(argv)
    repo_root = (
        args.repo_root.resolve()
        if args.repo_root is not None
        else Path(__file__).resolve().parent.parent
    )
    if args.selftest:
        return run_selftest(repo_root)

    rows = validate_inputs(repo_root)
    if args.check_only:
        print("[PASS] Plot preflight check-only passed (0 PNGs written).")
        return 0

    out_path = args.out.resolve() if args.out is not None else (repo_root / "figures" / "kg_d_to_n_bounds.png")
    size_bytes = render_bounds_png(rows, out_path)
    print(f"Generated {out_path.name}: {size_bytes:,} bytes ({size_bytes / 1024:.1f} KB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
