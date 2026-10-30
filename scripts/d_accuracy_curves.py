#!/usr/bin/env python3
"""D allele accuracy against missing-D rate and minimum remaining D length."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm

INK = "#141414"
GRID = "#E2E2E8"
SPINE = "#222222"
DISPLAY = {
    "igblast-aux": "IgBLAST",
    "swig": "swig",
    "mixcr": "MiXCR",
}
COLOR = {
    "igblast-aux": "#00A878",
    "swig": "#E35D6A",
    "mixcr": "#4C6EF5",
}
TOOLS = ["igblast-aux", "swig", "mixcr"]


def register_fonts() -> None:
    for name in ("NotoSans-Regular.ttf", "NotoSans-Bold.ttf", "NotoSans-Medium.ttf"):
        path = Path("/usr/share/fonts/truetype/noto") / name
        if path.is_file():
            fm.fontManager.addfont(str(path))
    plt.rcParams.update({
        "font.family": "Noto Sans",
        "font.size": 12,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
    })


def load(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def style_axis(ax, xlabel: str, ylabel: str) -> None:
    ax.set_xlabel(xlabel, fontsize=13, labelpad=6)
    ax.set_ylabel(ylabel, fontsize=13, labelpad=6)
    ax.tick_params(labelsize=12, length=4, width=0.9)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(SPINE)
        ax.spines[side].set_linewidth(1.0)
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, lw=0.8)


def panel_heading(ax, letter: str, title: str) -> None:
    ax.text(0.0, 1.04, letter, transform=ax.transAxes,
            fontsize=16, fontweight="bold", va="bottom", ha="left", color=INK, clip_on=False)
    ax.text(0.06, 1.045, title, transform=ax.transAxes,
            fontsize=13, va="bottom", ha="left", color=INK, clip_on=False)


def series(rows: list[dict[str, str]], curve: str, isotype: str, tool: str) -> tuple[list[float], list[float]]:
    picked = [r for r in rows if r["curve"] == curve and r["isotype"] == isotype and r["tool"] == tool]
    picked.sort(key=lambda r: float(r["x"]))
    return [float(r["x"]) for r in picked], [100.0 * float(r["d_accuracy"]) for r in picked]


def y_limits(rows: list[dict[str, str]], curve: str) -> tuple[float, float]:
    vals = [100.0 * float(r["d_accuracy"]) for r in rows if r["curve"] == curve]
    lo = min(vals) - 6
    return max(0.0, lo - (lo % 5)), 100.0


def draw(rows: list[dict[str, str]], curve: str, xlabel: str, xticks, out: Path, footnote: str) -> None:
    register_fonts()
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 5.2), sharey=True, facecolor="white")
    fig.subplots_adjust(left=0.08, right=0.98, top=0.78, bottom=0.22, wspace=0.12)
    n = int(float(next(r["n"] for r in rows if r["curve"] == curve)))
    for ax, iso, letter, title in (
        (axes[0], "igm", "A", "IgM"),
        (axes[1], "igg", "B", "IgG"),
    ):
        for tool in TOOLS:
            xs, ys = series(rows, curve, iso, tool)
            ax.plot(xs, ys, color=COLOR[tool], lw=2.2, marker="o", ms=6.5,
                    label=DISPLAY[tool])
        style_axis(ax, xlabel, "D allele accuracy (%)")
        lo, hi = y_limits(rows, curve)
        ax.set_ylim(lo, hi)
        ax.set_yticks(list(range(int(lo), 101, 10)))
        if xticks is not None:
            ax.set_xticks(xticks)
        panel_heading(ax, letter, title)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.53, 0.98),
               ncol=3, frameon=False, fontsize=13)
    fig.text(0.08, 0.06,
             f"Rhesus IgSim, n = {n:,} reads. D allele accuracy is the mean per-read score. "
             "Both empty scores 1; a call on either side only scores 0.",
             fontsize=10, color=INK, ha="left", va="bottom")
    fig.text(0.08, 0.02, footnote, fontsize=10, color=INK, ha="left", va="bottom")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out.with_suffix(".pdf"), facecolor="white")
    fig.savefig(out.with_suffix(".svg"), facecolor="white")
    fig.savefig(out.with_suffix(".png"), dpi=200, facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tsv", type=Path)
    parser.add_argument("-o", "--out", type=Path, required=True)
    args = parser.parse_args()
    rows = load(args.tsv)
    missing = []
    for row in rows:
        if row["curve"] != "missing":
            continue
        copied = dict(row)
        copied["x"] = str(100.0 * float(row["x"]))
        missing.append(copied)
    draw(missing, "missing", "Reads with no simulated D (%)",
         [0, 25, 50, 75, 100],
         args.out / "d_accuracy_vs_missing",
         "Present Ds keep the default trim (remnant at least 1 nt). No tandem DD. "
         "IgBLAST is igblast-aux. swig is the swig CLI. MiXCR is mixcr align.")
    draw(rows, "min_length", "Minimum remaining D length (nt)",
         [1, 4, 8, 12, 16, 20],
         args.out / "d_accuracy_vs_min_d_length",
         "Every read has a D remnant at least this long. No tandem DD. "
         "IgBLAST is igblast-aux. swig is the swig CLI. MiXCR is mixcr align.")
    for name in ("d_accuracy_vs_missing", "d_accuracy_vs_min_d_length"):
        for ext in (".pdf", ".svg", ".png"):
            print(f"wrote {args.out / (name + ext)}")


if __name__ == "__main__":
    main()
