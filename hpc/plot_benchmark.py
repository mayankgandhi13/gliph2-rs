#!/usr/bin/env python3
"""Plot the measured three-way runtime benchmark.

Reads the JSONL written by benchmark_three_way.sbatch and draws end-to-end
runtime vs. input size (log-log), one line per tool. This produces the
*measured* version of docs/runtime_vs_immgliph.png, replacing the model.

Usage:
    python3 hpc/plot_benchmark.py RESULTS.jsonl OUT.png [--title "..."]

Each input line looks like:
    {"tool":"gliph2-rs","scores":false,"n":2000,"run":{...,"t_total":1.03}}
    {"tool":"turboGliph","n":2000,"run":{"tool":"turboGliph","t_total":18.3}}
Lines whose "run" has no numeric t_total (errors, timeouts) are skipped.
"""
import argparse
import json
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

# One colour and marker per tool; unknown tools fall back to a neutral grey.
STYLE = {
    "gliph2-rs": ("#2563EB", "-", "o"),
    "gliph2-rs+scores": ("#60A5FA", "--", "o"),
    "turboGliph": ("#CA8A04", "-", "s"),
    "immGLIPH": ("#EA580C", "-", "^"),
}


def load(path):
    series = defaultdict(list)  # tool -> list of (n, seconds)
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            tool, n, run = rec.get("tool"), rec.get("n"), rec.get("run")
            if tool is None or n is None or not isinstance(run, dict):
                continue
            t = run.get("t_total")
            if isinstance(t, (int, float)) and t > 0:
                series[tool].append((int(n), float(t)))
    for tool in series:
        series[tool].sort()
    return series


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("out")
    ap.add_argument("--title", default="GLIPH2 pipeline runtime vs. input size (measured)")
    args = ap.parse_args()

    series = load(args.results)
    if not series:
        sys.exit(f"no usable timings in {args.results}")

    fig, ax = plt.subplots(figsize=(9, 5.6), dpi=200)
    ax.set_xscale("log")
    ax.set_yscale("log")

    for tool, points in series.items():
        xs = [p[0] for p in points]
        ys = [p[1] for p in points]
        color, ls, marker = STYLE.get(tool, ("#6B7280", "-", "D"))
        ax.plot(xs, ys, ls, color=color, marker=marker, lw=2.2, ms=6, label=tool,
                markeredgecolor="white", markeredgewidth=1.0)

    for yv, lab in [(1, "1 s"), (60, "1 min"), (3600, "1 hr")]:
        ax.axhline(yv, color="#D9DDE3", lw=1.0, ls=(0, (4, 4)), zorder=0)
        ax.text(ax.get_xlim()[0], yv * 1.1, lab, color="#6B7280", fontsize=8.5, va="bottom")

    ax.set_xlabel("Input CDR3\u03b2 sequences", fontsize=11.5)
    ax.set_ylabel("End-to-end pipeline time (seconds)", fontsize=11.5)
    ax.xaxis.set_major_formatter(FuncFormatter(
        lambda v, _: f"{v/1e6:g}M" if v >= 1e6 else (f"{v/1e3:g}K" if v >= 1e3 else f"{v:g}")))
    ax.yaxis.set_major_formatter(FuncFormatter(
        lambda v, _: f"{v:g}" if v < 1000 else f"{v/1000:g}k"))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", color="#D9DDE3", lw=0.8, alpha=0.5)
    ax.set_title(args.title, fontsize=14, fontweight="bold", loc="left", pad=12)
    ax.legend(loc="upper left", frameon=False, fontsize=10)

    fig.tight_layout()
    fig.savefig(args.out, bbox_inches="tight", facecolor="white")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
