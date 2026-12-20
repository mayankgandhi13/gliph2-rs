import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

# ---- data (modeled / extrapolated; see chat) ----
# input CDR3 counts
x = np.array([2e3, 1e4, 5e4, 1e5, 5e5, 1e6, 1e7, 1.51e8])

# gliph2-rs seconds. Real: 2k,10k,50k,100k and 151M. Interpolated: 500k,1M,10M.
rs       = np.array([1.0, 0.8, 1.0, 1.0, 1.5, 2.5, 18.0, 264.0])
rs_real  = np.array([True, True, True, True, False, False, False, True])

# immGLIPH modeled seconds; feasible only up to ~1M (pure-R, in-memory).
imm_x    = np.array([2e3, 1e4, 5e4, 1e5, 5e5, 1e6])
imm      = np.array([20.0, 30.0, 55.0, 90.0, 960.0, 4000.0])
imm_anchor = np.array([True, True, True, True, False, False])  # 100k from turboGliph

# ---- styling ----
BLUE   = "#2563EB"   # gliph2-rs
ORANGE = "#EA580C"   # immGLIPH
INK    = "#1F2933"
GRID   = "#D9DDE3"
MUTE   = "#6B7280"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.edgecolor": GRID,
    "axes.linewidth": 1.0,
    "text.color": INK,
    "axes.labelcolor": INK,
    "xtick.color": MUTE,
    "ytick.color": MUTE,
})

fig, ax = plt.subplots(figsize=(9, 5.6), dpi=200)
ax.set_xscale("log")
ax.set_yscale("log")

# gliph2-rs line
ax.plot(x, rs, "-", color=BLUE, lw=2.4, zorder=3,
        label="gliph2-rs  (Rust core)")
# real vs extrapolated markers
ax.scatter(x[rs_real], rs[rs_real], s=58, color=BLUE, zorder=4,
           edgecolor="white", linewidth=1.2, label="gliph2-rs: measured")
ax.scatter(x[~rs_real], rs[~rs_real], s=52, facecolor="white", zorder=4,
           edgecolor=BLUE, linewidth=1.8, label="gliph2-rs: interpolated")

# immGLIPH line (modeled, dashed)
ax.plot(imm_x, imm, "--", color=ORANGE, lw=2.4, zorder=3,
        label="immGLIPH  (pure R, modeled)")
ax.scatter(imm_x[imm_anchor], imm[imm_anchor], s=58, color=ORANGE, zorder=4,
           edgecolor="white", linewidth=1.2)
ax.scatter(imm_x[~imm_anchor], imm[~imm_anchor], s=52, facecolor="white", zorder=4,
           edgecolor=ORANGE, linewidth=1.8)

# "feasibility wall" for immGLIPH beyond ~1M
ax.axvspan(1.3e6, 2e8, color=ORANGE, alpha=0.055, zorder=0)
ax.text(5e6, 9000, "pure-R\nin-memory\nceiling", color=ORANGE, fontsize=9.5,
        ha="center", va="center", linespacing=1.25, alpha=0.9)

# annotate the cohort-scale real point
ax.annotate("151M rows\n4.4 min · 64 cores",
            xy=(1.51e8, 264), xytext=(1.3e7, 620),
            color=BLUE, fontsize=9.5, ha="center", va="bottom", linespacing=1.2,
            arrowprops=dict(arrowstyle="-", color=BLUE, lw=1.1, alpha=0.6))

# reference horizontal guides
for yv, lab in [(1, "1 s"), (60, "1 min"), (3600, "1 hr")]:
    ax.axhline(yv, color=GRID, lw=1.0, ls=(0, (4, 4)), zorder=1)
    ax.text(1.4e3, yv*1.12, lab, color=MUTE, fontsize=8.5, va="bottom")

# axes
ax.set_xlim(1.5e3, 2e8)
ax.set_ylim(0.5, 2e4)
ax.set_xlabel("Input CDR3β sequences", fontsize=11.5)
ax.set_ylabel("End-to-end pipeline time (seconds)", fontsize=11.5)

def kfmt(v, _):
    if v >= 1e6: return f"{v/1e6:g}M"
    if v >= 1e3: return f"{v/1e3:g}K"
    return f"{v:g}"
ax.xaxis.set_major_formatter(FuncFormatter(kfmt))
ax.yaxis.set_major_formatter(FuncFormatter(
    lambda v, _: (f"{v:g}" if v < 1000 else f"{v/1000:g}k")))

for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.grid(axis="x", color=GRID, lw=0.8, alpha=0.5)

ax.set_title("GLIPH2 pipeline runtime vs. input size  (log–log)",
             fontsize=14, fontweight="bold", pad=14, loc="left")
ax.text(0, 1.015, "gliph2-rs measured to 151M rows; immGLIPH modeled from turboGliph scaling. Hypothetical — not a benchmark of immGLIPH.",
        transform=ax.transAxes, fontsize=9, color=MUTE)

ax.legend(loc="lower right", frameon=False, fontsize=9.5, handlelength=1.8,
          labelspacing=0.5)

fig.tight_layout()
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runtime_vs_immgliph.png")
fig.savefig(out, bbox_inches="tight", facecolor="white")
print("saved", out)
