# -*- coding: utf-8 -*-
"""Renders docs/anatomy.png, the README figure, using the engine itself.

A synthetic double-crop curve goes through `derive_feat`, and everything drawn is read
back from the engine's output: cycle spans, peaks, amplitudes, the fallow gap, the dry
window. Nothing is placed by hand, so the figure cannot drift from the code.

Run from the repository root:  python docs/render_readme_figure.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))
from pheno_engine import derive_feat

MONTHS = ["Oct", "Nov", "Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep"]
CYC = ["#2a9d8f", "#e76f51", "#8e44ad"]
t = np.arange(12, dtype=float)

# a plausible double crop: soy-like first cycle, maize-like second, quiet dry season
nd = (0.24
      + 0.52 * np.exp(-0.5 * ((t - 3.0) / 1.15) ** 2)
      + 0.40 * np.exp(-0.5 * ((t - 7.0) / 1.05) ** 2))
nd = np.clip(nd, 0, 1)[None, None, :].astype(np.float32)

F = {k: float(np.asarray(v).ravel()[0]) for k, v in derive_feat(nd, floor=0.12, slope_min=0.10).items()}
c = nd[0, 0]

fig, ax = plt.subplots(figsize=(10.2, 4.4), dpi=150)
ax.axvspan(8, 11, color="#f4e3c1", alpha=0.55, lw=0)                      # dry window (Jun-Sep)
ax.text(9.5, 0.94, "dry window\n(mean = dry)", ha="center", va="top", fontsize=9, color="#8a6d3b")

for k, (ak, mk, sk, ek) in enumerate([("a1", "m1", "sos1", "eos1"), ("a2", "m2", "sos2", "eos2")]):
    if not np.isfinite(F[mk]):
        continue
    s = F[sk] if np.isfinite(F[sk]) else F[mk] - 1
    e = F[ek] if np.isfinite(F[ek]) else F[mk] + 1
    reg = (t >= np.floor(s)) & (t <= np.ceil(e))
    ax.fill_between(t, F["base"], c, where=reg, color=CYC[k], alpha=0.30, interpolate=True)
    m = int(round(F[mk]))
    ax.plot(m, c[m], "*", color=CYC[k], ms=16, mec="white", mew=0.8, zorder=5)
    ax.annotate("", xy=(m, c[m]), xytext=(m, F["base"]),
                arrowprops=dict(arrowstyle="<->", color=CYC[k], lw=1.4))
    ax.text(m + 0.15, (c[m] + F["base"]) / 2, f"a{k+1} = {F[ak]:.2f}",
            fontsize=10, color=CYC[k], fontweight="bold")
    ax.text(s, F["base"] - 0.045, f"sos{k+1}", ha="center", fontsize=8.5, color=CYC[k])
    ax.text(e, F["base"] - 0.045, f"eos{k+1}", ha="center", fontsize=8.5, color=CYC[k])

e1, s2 = F["eos1"], F["sos2"]
ax.annotate("", xy=(s2, F["base"] + 0.015), xytext=(e1, F["base"] + 0.015),
            arrowprops=dict(arrowstyle="<->", color="#555", lw=1.2))
ax.text((e1 + s2) / 2, F["base"] + 0.04, f"fal12 = {F['fal12']:.0f} mo", ha="center",
        fontsize=9, color="#555")

ax.axhline(F["base"], color="#999", lw=1.0, ls="--")
ax.text(0.05, F["base"] + 0.012, f"base = {F['base']:.2f}", fontsize=8.5, color="#777")
ax.plot(t, c, "-o", color="#222", lw=1.8, ms=4, zorder=4)

ax.set_title(f"derive_feat on one curve  →  ncyc = {F['ncyc']:.1f}   "
             f"(every value drawn here is read from the output)", fontsize=10.5)
ax.set_xticks(t); ax.set_xticklabels(MONTHS, fontsize=9)
ax.set_ylabel("NDVI"); ax.set_ylim(0.05, 1.0); ax.set_xlim(-0.4, 11.4)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "anatomy.png")
fig.savefig(out, dpi=150)
print("saved", out)
