"""Figure of the model note: the bare coupling c needed for a fixed scattering length.

Data: runs/coupling/twobody.json (notebooks/coupling/twobody.jl), a = 0.0173 xi, L_y = 2 xi.
    python3 docs/model_note/figure_coupling.py
"""
import json
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.special import digamma

HERE = Path(__file__).resolve().parent
DATA = json.load(open(HERE.parent.parent / "runs" / "coupling" / "twobody.json"))
a, Ly = 0.0173, 2.0

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix",
    "font.size": 8.5, "axes.labelsize": 8.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.linewidth": 0.6, "lines.linewidth": 1.4, "lines.markersize": 3.6,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.5, 2.2), constrained_layout=True)

# ---- (a) against the transverse cutoff, r = 2
d = DATA["recipes_vs_M"]["2.0"]
M = np.array(d["M"])
R1, R1p, fo = (np.array(d["c"][k], dtype=float) for k in ("R1", "R1p", "first_order"))
# pole of c_M: H_M = psi(M + 1) + gamma = ln(Ly / 2 pi a), continued to real M
target = np.log(Ly / (2 * np.pi * a))
Mpole = float(brentq(lambda m: digamma(m + 1) + np.euler_gamma - target, 1, 100))
Mc = np.linspace(0, Mpole - 0.03, 400)
ax1.plot(Mc, 2 * np.pi / (target - digamma(Mc + 1) - np.euler_gamma), color=BLUE, lw=0.8, alpha=0.5)
ax1.plot(M, R1, "o", color=BLUE, mec="white", mew=0.5)
ax1.plot(M, fo, "s--", color=ORANGE, mec="white", mew=0.5, lw=1.0)
ax1.plot(M, R1p, "D-", color=AQUA, mec="white", mew=0.5, ms=3.2)
ax1.axvline(Mpole, color=INK2, lw=0.8, ls=":")
ax1.text(Mpole + 0.4, 85, f"pole of $c_M$\n$M\\approx{Mpole:.1f}$", ha="left", va="top", color=INK2, fontsize=7.5)
ax1.axvline(Ly / 2, color=GRID, lw=4, zorder=0)
ax1.text(Ly / 2 + 0.4, 90, "$M = L_y/2\\xi$", color=INK2, fontsize=7.5, va="top")
ax1.set_yscale("log")
ax1.set_ylim(1.3, 100)
ax1.set_xlim(-0.5, 17)
ax1.set_xticks(range(0, 17, 2))
ax1.set_yticks([1.5, 2, 3, 5, 10, 20, 50, 100])
ax1.set_yticklabels(["1.5", "2", "3", "5", "10", "20", "50", "100"])
ax1.minorticks_off()
ax1.set_xlabel("transverse cutoff $M$   ($\\Delta x = \\xi/4$)")
ax1.set_ylabel("bare coupling $c$")
ax1.text(6.4, 30, "$c_M$ ($\\Delta x\\to 0$)", color=INK, fontsize=7.5, ha="right")
ax1.text(15.0, 5.3, "$c_{r,M}$", color=INK, fontsize=7.5)
ax1.text(11.5, 2.4, "first order", color=INK, fontsize=7.5, ha="center")
ax1.set_title("(a) fixed $a$: $c$ runs with $M$", fontsize=8.5, color=INK, loc="left")

# ---- (b) against the resolution, M = 2
d = DATA["recipes_vs_r"]["2.0"]
r = np.array(d["r"])
R1, R1p, fo = (np.array(d["c"][k], dtype=float) for k in ("R1", "R1p", "first_order"))
ax2.axvspan(1.5, 4.5, color="#f3f3f3", zorder=0)
ax2.text(3, 1.72, "window\n$3.3a\\leq\\Delta x\\leq\\xi/4$", ha="center", va="bottom", color=INK2, fontsize=7)
ax2.plot(r, R1, "o-", color=BLUE, mec="white", mew=0.5, lw=1.0)
ax2.plot(r, fo, "s--", color=ORANGE, mec="white", mew=0.5, lw=1.0)
ax2.plot(r, R1p, "D-", color=AQUA, mec="white", mew=0.5, ms=3.2)
ax2.set_xticks(r)
ax2.set_xticklabels([f"{x}" for x in r])
ax2.set_xlim(-0.3, 8.3)
ax2.set_ylim(1.65, 3.4)
ax2.set_xlabel("resolution $r$   ($\\Delta x = 2^{-r}\\xi$, $M = 1$)")
ax2.text(0.1, 3.32, "$c_M$", color=INK, fontsize=7.5)
ax2.text(0.85, 2.4, "$c_{r,M}$", color=INK, fontsize=7.5, ha="right")
ax2.text(0.35, 1.72, "first order", color=INK, fontsize=7.5)
ax2.set_title("(b) fixed $a$ and $M$: $c$ against $\\Delta x$", fontsize=8.5, color=INK, loc="left")

for ax in (ax1, ax2):
    ax.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

fig.savefig(HERE / "fig_coupling.pdf")
print("M_pole =", Mpole)
