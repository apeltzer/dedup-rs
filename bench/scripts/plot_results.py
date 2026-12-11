#!/usr/bin/env python3
"""Draws bench/results.tsv as a bar chart of wall times, one row per dataset, in light and dark
versions: bench/results-light.svg and bench/results-dark.svg. No dependencies.

    python3 bench/scripts/plot_results.py [prefix|merged]
"""
import csv
import math
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parent.parent
MODE = sys.argv[1] if len(sys.argv) > 1 else "prefix"

THEMES = {
    "light": dict(surface="#ffffff", ink="#191919", ink2="#666666", grid="#e7e7e7", axis="#c2c2c2",
                  series=["#257de0", "#f47230", "#00b894"]),
    "dark": dict(surface="#191919", ink="#efefef", ink2="#9c9c9c", grid="#303030", axis="#474747",
                 series=["#338ced", "#e76624", "#00a888"]),
}
FONT = "system-ui, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"

rows = list(csv.DictReader(open(BENCH / "results.tsv"), delimiter="\t"))
rows = [r for r in rows if r["mode"] == MODE]
datasets = list(dict.fromkeys(r["dataset"] for r in rows))
series = list(dict.fromkeys((r["tool"], r["threads"]) for r in rows))


def label(tool, threads):
    if tool == "dedup":
        return "DeDup 0.13.0 (Java)"
    return f"dedup-rs, {threads} thread" + ("s" if threads != "1" else "")


value = {(r["dataset"], r["tool"], r["threads"]): float(r["wall_s"]) for r in rows}
vmax = max(value.values())
step = next(s for s in [0.5, 1, 2, 2.5, 5, 10, 20, 25, 50, 100] if vmax / s <= 6)
xmax = math.ceil(vmax / step) * step

W = 860
LEFT = 150  # dataset names
RIGHT = 50  # room for the last value label
TOP = 96
BAR = 12
GAP = 2
BAND = len(series) * BAR + (len(series) - 1) * GAP + 20
H = TOP + BAND * len(datasets) + 44
plot_w = W - LEFT - RIGHT


def x(v):
    return LEFT + plot_w * v / xmax


def fmt(v):
    return f"{v:.2f}" if v < 10 else f"{v:.1f}"  # as in results.tsv


def bar(x0, y, w, h, color):
    """Square at the baseline, 4px rounded data end."""
    r = min(4, w / 2, h / 2)
    return (
        f'<path d="M{x0:.1f},{y:.1f} H{x0 + w - r:.1f} Q{x0 + w:.1f},{y:.1f} {x0 + w:.1f},{y + r:.1f} '
        f'V{y + h - r:.1f} Q{x0 + w:.1f},{y + h:.1f} {x0 + w - r:.1f},{y + h:.1f} H{x0:.1f} Z" fill="{color}"/>'
    )


def svg(theme):
    t = THEMES[theme]
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
        f'font-family="{FONT}" role="img" aria-label="Wall time of DeDup and dedup-rs per dataset, {MODE} mode">',
        f'<rect width="{W}" height="{H}" rx="12" fill="{t["surface"]}"/>',
        f'<text x="24" y="36" font-size="18" font-weight="600" fill="{t["ink"]}">'
        f'Wall time per dataset, {"prefix mode" if MODE == "prefix" else "all reads merged (-m)"}</text>',
        f'<text x="24" y="58" font-size="13" fill="{t["ink2"]}">Seconds, fastest of 3 runs; lower is better</text>',
    ]
    # legend, one row above the plot
    lx = 24
    for i, (tool, threads) in enumerate(series):
        out.append(f'<rect x="{lx}" y="72" width="12" height="12" rx="3" fill="{t["series"][i]}"/>')
        text = label(tool, threads)
        out.append(f'<text x="{lx + 18}" y="82.5" font-size="13" fill="{t["ink2"]}">{text}</text>')
        lx += 18 + 7.2 * len(text) + 24
    # gridlines and ticks
    v = 0.0
    while v <= xmax + 1e-9:
        gx = x(v)
        color = t["axis"] if v == 0 else t["grid"]
        out.append(f'<line x1="{gx:.1f}" y1="{TOP - 6}" x2="{gx:.1f}" y2="{H - 38}" stroke="{color}" stroke-width="1"/>')
        out.append(
            f'<text x="{gx:.1f}" y="{H - 20}" font-size="12" fill="{t["ink2"]}" text-anchor="middle" '
            f'style="font-variant-numeric: tabular-nums">{v:g} s</text>'
        )
        v += step
    # bars
    for d, ds in enumerate(datasets):
        y0 = TOP + d * BAND
        mid = y0 + (BAND - 20) / 2
        out.append(
            f'<text x="{LEFT - 14}" y="{mid + 4.5:.1f}" font-size="13" fill="{t["ink"]}" text-anchor="end">{ds}</text>'
        )
        for i, (tool, threads) in enumerate(series):
            val = value.get((ds, tool, threads))
            if val is None:
                continue
            y = y0 + i * (BAR + GAP)
            out.append(bar(LEFT, y, max(x(val) - LEFT, 1.5), BAR, t["series"][i]))
            out.append(
                f'<text x="{x(val) + 6:.1f}" y="{y + BAR - 2:.1f}" font-size="11" fill="{t["ink2"]}" '
                f'style="font-variant-numeric: tabular-nums">{fmt(val)}</text>'
            )
    out.append("</svg>")
    return "\n".join(out) + "\n"


for theme in THEMES:
    path = BENCH / f"results-{MODE}-{theme}.svg"
    path.write_text(svg(theme))
    print(f"wrote {path.relative_to(BENCH.parent)}")
