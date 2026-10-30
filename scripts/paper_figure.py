#!/usr/bin/env python3
"""Landscape full-page panel of IgM/IgG accuracy and throughput.

Reads figures/summary.tsv and writes PDF (editable text), SVG, and PNG.
The page is US Letter landscape (11 × 8.5 in) so axis type is 13–14 pt
at print size. Place it as a landscape page; scaling it down shrinks the type.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SUMMARY = ROOT / "runs/full/igblast_swig_v0.38.10/figures/summary.tsv"

# Viewer palette and IgM/IgG tint (web/src/util.ts, web/src/viewer.ts).
PALETTE = ["#00CC96", "#19D3F3", "#AB63FA", "#FFA15A", "#FF6692", "#FECB52", "#636EFA"]
TOOL_ORDER = [
    "igblast-aux",
    "swig-riat-prep",
    "swig-aer-prep",
    "swig-aer-igblast-balanced",
    "swig",
    "swig-aer-robust-sensitive-d",
    "mixcr",
    "vdj-assign",
]
SHOW = ["igblast-aux", "swig", "mixcr"]
PANELS = ["IgM", "IgG"]
DISPLAY = {
    "igblast-aux": "IgBLAST",
    "swig": "swig",
    "mixcr": "MiXCR",
}

INK = "#141414"
GRID = "#E2E2E8"
GRID_TOP = "#C4C4CC"
SPINE = "#222222"

# Letter landscape. Fonts below are the size on that page.
FIG_W = 11.0
FIG_H = 8.5


def mix_hex(hex_color: str, toward: int, t: float) -> str:
    h = hex_color.lstrip("#")
    out = []
    for i in (0, 2, 4):
        c = int(h[i : i + 2], 16)
        out.append(int(c + (toward - c) * t + 0.5))
    return "#{:02X}{:02X}{:02X}".format(*out)


def panel_color(tool: str, panel_index: int) -> str:
    base = PALETTE[TOOL_ORDER.index(tool) % len(PALETTE)]
    if panel_index == 0:
        return mix_hex(base, 0, 0.18)
    return mix_hex(base, 255, 0.32)


def load_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def cell(rows: list[dict[str, str]], label: str, tool: str, ref: str) -> dict[str, str]:
    for row in rows:
        if row["label"] == label and row["tool"] == tool and row["ref"] == ref:
            return row
    raise KeyError(f"missing {label} {tool} vs {ref}")


def series_for(rows: list[dict[str, str]], ref: str, fields: list[str], tools: list[str]) -> list[dict]:
    out = []
    for tool in tools:
        for pi, panel in enumerate(PANELS):
            row = cell(rows, panel, tool, ref)
            out.append({
                "name": f"{DISPLAY[tool]} · {panel}",
                "color": panel_color(tool, pi),
                "values": [float(row[f]) for f in fields],
            })
    return out


def rate_series(rows: list[dict[str, str]]) -> list[dict]:
    """One series per isotype, one bar per tool, colored like the other panels."""
    out = []
    for pi, panel in enumerate(PANELS):
        values = []
        colors = []
        for tool in SHOW:
            values.append(float(cell(rows, panel, tool, "sim")["seq_per_s"]))
            colors.append(panel_color(tool, pi))
        out.append({
            "name": panel,
            "color": colors[0],
            "colors": colors,
            "values": values,
        })
    return out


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


def style_axis(ax, categories: list[str], ylabel: str, tick_size: float) -> None:
    ax.set_xlim(-0.58, len(categories) - 0.42)
    ax.set_xticks(range(len(categories)))
    ax.set_xticklabels(categories, fontsize=tick_size)
    ax.set_ylabel(ylabel, fontsize=13, labelpad=8)
    # Category names already say locus or boundary; an extra axis title
    # collides with the panel heading underneath.
    ax.tick_params(axis="y", labelsize=12, length=4.5, width=0.9, pad=3)
    ax.tick_params(axis="x", labelsize=tick_size, length=0, pad=5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(SPINE)
        ax.spines[side].set_linewidth(1.0)
    ax.set_axisbelow(True)


def panel_heading(ax, letter: str, title: str) -> None:
    ax.text(
        0.0, 1.03, letter, transform=ax.transAxes,
        fontsize=16, fontweight="bold", va="bottom", ha="left", color=INK, clip_on=False,
    )
    ax.text(
        0.055, 1.034, title, transform=ax.transAxes,
        fontsize=13, va="bottom", ha="left", color=INK, clip_on=False,
    )


def draw_bars(ax, categories: list[str], series: list[dict], *, percent: bool, value_size: float) -> None:
    n_s = len(series)
    n_g = len(categories)
    span = 0.80 if n_s >= 6 else 0.70
    pitch = span / n_s
    bar_w = pitch * 0.76
    origin = -span / 2
    vertical = percent
    for si, s in enumerate(series):
        xs = [g + origin + pitch * (si + 0.5) for g in range(n_g)]
        colors = s.get("colors", [s["color"]] * len(s["values"]))
        bars = ax.bar(
            xs, s["values"], width=bar_w, color=colors,
            linewidth=0, zorder=3, align="center",
        )
        for bar, value in zip(bars, s["values"]):
            if percent:
                label = f"{value * 100:.1f}%"
                pad_pt = 4
            else:
                label = f"{round(value):,}"
                pad_pt = 6
            ax.annotate(
                label,
                xy=(bar.get_x() + bar.get_width() / 2, bar.get_height()),
                xytext=(0, pad_pt),
                textcoords="offset points",
                ha="center",
                va="bottom",
                rotation=90 if vertical else 0,
                rotation_mode="anchor",
                fontsize=value_size,
                color=INK,
                clip_on=False,
                zorder=4,
                annotation_clip=False,
                gid="barlabel",
            )


def percent_axis(ax) -> None:
    # Headroom stays inside the axes so "100.0%" clears the frame and the title.
    ax.set_ylim(0, 1.48)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_yticklabels(["0", "25", "50", "75", "100"])
    for y, color, lw in (
        (0.25, GRID, 0.8),
        (0.5, GRID, 0.8),
        (0.75, GRID, 0.8),
        (1.0, GRID_TOP, 1.0),
    ):
        ax.axhline(y, color=color, lw=lw, zorder=0)


def rate_axis(ax, ymax: float) -> None:
    # About five ticks, with room above the tallest bar for its label.
    raw = max(ymax * 1.35, 1.0) / 5
    mag = 10 ** math.floor(math.log10(raw))
    step = mag
    for mult in (1, 2, 5, 10):
        if mult * mag >= raw:
            step = mult * mag
            break
    tick_max = step * math.ceil(ymax / step)
    while tick_max < ymax * 1.22:
        tick_max += step
    ticks = list(range(0, int(tick_max) + 1, int(step)))
    ax.set_ylim(0, tick_max * 1.12)
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{t:,}" for t in ticks])
    for y in ticks[1:]:
        ax.axhline(y, color=GRID, lw=0.8, zorder=0)


def report_layout(fig, axes) -> list[str]:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    problems = []
    fw = fig.bbox.width
    fh = fig.bbox.height
    for text in fig.findobj(match=lambda o: hasattr(o, "get_text") and o.get_text() and o.get_gid() != "barlabel"):
        if not hasattr(text, "get_window_extent"):
            continue
        bb = text.get_window_extent(renderer)
        if bb.width < 2 or bb.height < 2:
            continue
        if bb.x1 > fw - 1 or bb.x0 < 1 or bb.y1 > fh - 1 or bb.y0 < 1:
            problems.append(f"clipped text {text.get_text()!r}")
    for ax in axes:
        labels = [t for t in ax.findobj(match=lambda o: getattr(o, "get_gid", lambda: None)() == "barlabel")]
        boxes = []
        for t in labels:
            bb = t.get_window_extent(renderer)
            boxes.append(bb)
        ax_box = ax.get_window_extent(renderer)
        for i, a in enumerate(boxes):
            if a.y1 > ax_box.y1 + 2:
                problems.append(f"label above {ax.get_ylabel()!r}")
                break
            for b in boxes[i + 1 :]:
                # Ignore a 0.4 pt sliver; flag real collisions.
                if a.overlaps(b) and (min(a.x1, b.x1) - max(a.x0, b.x0)) > 0.6 and (min(a.y1, b.y1) - max(a.y0, b.y0)) > 0.6:
                    problems.append(f"label collision in {ax.get_ylabel()!r}")
                    break
    return problems


def build(summary: Path, out_prefix: Path) -> list[str]:
    register_fonts()
    rows = load_rows(summary)
    n = int(float(cell(rows, "IgM", "igblast-aux", "sim")["n"]))

    allele_fields = ["allele_v", "allele_d", "allele_j"]
    span_fields = [
        "span_start_v", "span_end_v",
        "span_start_d", "span_end_d",
        "span_start_j", "span_end_j",
    ]
    allele_sim = series_for(rows, "sim", allele_fields, SHOW)
    allele_igb = series_for(rows, "igblast-aux", allele_fields, SHOW[1:])
    span_sim = series_for(rows, "sim", span_fields, SHOW)
    span_igb = series_for(rows, "igblast-aux", span_fields, SHOW[1:])
    rates = rate_series(rows)

    fig = plt.figure(figsize=(FIG_W, FIG_H), facecolor="white")
    gs = fig.add_gridspec(
        4, 2,
        height_ratios=[1.02, 1.12, 1.12, 0.86],
        width_ratios=[1.22, 1.0],
        left=0.098, right=0.988,
        top=0.868, bottom=0.118,
        hspace=0.62, wspace=0.28,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, :])
    ax_d = fig.add_subplot(gs[2, :])
    ax_e = fig.add_subplot(gs[3, :])

    specs = [
        (ax_a, "A", "Allele accuracy versus simulation", ["V", "D", "J"], allele_sim, True, 11, 14),
        (ax_b, "B", "Allele agreement with IgBLAST", ["V", "D", "J"], allele_igb, True, 11, 14),
        (ax_c, "C", "Boundary accuracy versus simulation",
         ["V start", "V end", "D start", "D end", "J start", "J end"], span_sim, True, 10.5, 13),
        (ax_d, "D", "Boundary agreement with IgBLAST",
         ["V start", "V end", "D start", "D end", "J start", "J end"], span_igb, True, 11, 13),
        (ax_e, "E", "Annotation throughput",
         [DISPLAY[t] for t in SHOW], rates, False, 13, 14),
    ]
    ylabels = {
        "A": "Accuracy (%)",
        "B": "Agreement (%)",
        "C": "Accuracy (%)",
        "D": "Agreement (%)",
        "E": "Reads per second",
    }
    for ax, letter, title, cats, series, percent, value_size, tick_size in specs:
        draw_bars(ax, cats, series, percent=percent, value_size=value_size)
        style_axis(ax, cats, ylabels[letter], tick_size)
        if percent:
            percent_axis(ax)
        else:
            rate_axis(ax, max(v for s in series for v in s["values"]))
        panel_heading(ax, letter, title)

    # Matplotlib fills legend columns top-to-bottom, so tool-major order
    # reads as IgM over IgG within each method.
    handles = [Patch(facecolor=s["color"], edgecolor="none", label=s["name"]) for s in allele_sim]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.53, 0.992),
        ncol=3,
        frameon=False,
        fontsize=13,
        handlelength=1.25,
        handleheight=0.85,
        columnspacing=1.4,
        labelspacing=0.55,
        borderaxespad=0,
    )
    fig.text(
        0.098, 0.042,
        f"Rhesus IgSim, n = {n:,} reads per isotype. Accuracy is the mean per-read score against simulation.",
        fontsize=10, color=INK, ha="left", va="bottom",
    )
    fig.text(
        0.098, 0.016,
        "IgBLAST is igblast-aux.   swig is the swig CLI.   MiXCR is mixcr align.",
        fontsize=10, color=INK, ha="left", va="bottom",
    )

    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    problems = report_layout(fig, [ax_a, ax_b, ax_c, ax_d, ax_e])
    fig.savefig(out_prefix.with_suffix(".pdf"), facecolor="white")
    fig.savefig(out_prefix.with_suffix(".svg"), facecolor="white")
    fig.savefig(out_prefix.with_suffix(".png"), dpi=300, facecolor="white")
    plt.close(fig)
    return problems


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", nargs="?", type=Path, default=DEFAULT_SUMMARY)
    parser.add_argument("-o", "--out", type=Path, default=DEFAULT_SUMMARY.parent / "paper_panel")
    args = parser.parse_args()
    problems = build(args.summary, args.out)
    for ext in (".pdf", ".svg", ".png"):
        print(f"wrote {args.out.with_suffix(ext)}")
    if problems:
        print("LAYOUT:")
        for item in dict.fromkeys(problems):
            print(" -", item)


if __name__ == "__main__":
    main()
