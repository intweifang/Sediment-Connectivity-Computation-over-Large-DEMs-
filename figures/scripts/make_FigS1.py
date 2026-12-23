# -*- coding: utf-8 -*-
"""R1-m3 supplementary figure: one piecewise-change-point example (large 90 m)."""
import csv
import json
import os
import pathlib

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
OUT = pathlib.Path(__file__).resolve().parents[1] / 'figures'
OUT.mkdir(parents=True, exist_ok=True)
cfg = ("大流域", "90m")
thr_path = ROOT / f"result_{cfg[0]}" / "resolutions" / cfg[1] / "threshold"
rows = list(csv.DictReader((thr_path / "threshold_candidates.csv").open(encoding="utf-8-sig")))
info = json.loads((thr_path / "threshold_selection.json").read_text(encoding="utf-8"))
x_raw = np.array([float(r["threshold_km2"]) for r in rows])
y_raw = np.array([float(r["drainage_density_km_per_km2"]) for r in rows])
ok = np.isfinite(x_raw) & np.isfinite(y_raw) & (x_raw > 0) & (y_raw > 0)
x = np.log10(x_raw[ok]); y = np.log10(y_raw[ok])
order = np.argsort(x); x = x[order]; y = y[order]

min_side = 2
best = None
for k in range(min_side, x.size - min_side):
    xl, yl = x[:k + 1], y[:k + 1]
    xr, yr = x[k:], y[k:]
    def sse(xx, yy):
        p = np.polyfit(xx, yy, 1)
        resid = yy - np.polyval(p, xx)
        return float((resid ** 2).sum()), p
    sl, pl = sse(xl, yl)
    sr, pr = sse(xr, yr)
    total = sl + sr
    if best is None or total < best[0] - 1e-15:
        best = (total, k, pl, pr, sl, sr)
total, kbest, pl, pr, sl, sr = best
print("candidates", x.size, "breakpoint idx", kbest, "threshold_km2", 10 ** x[kbest], "stored", info["threshold_km2"])

fig, ax = plt.subplots(figsize=(4.6, 3.4), layout="constrained")
ax.scatter(x, y, s=18, color="#0072B2", zorder=3, label="candidate thresholds")
xs = np.linspace(x.min(), x.max(), 100)
left = xs <= x[kbest]
ax.plot(xs[left], np.polyval(pl, xs[left]), color="#D55E00", lw=1.3, label="fitted segments")
ax.plot(xs[~left], np.polyval(pr, xs[~left]), color="#D55E00", lw=1.3)
ax.axvline(x[kbest], color="#555555", ls="--", lw=1.0)
ax.annotate(f"Breakpoint\n{10**x[kbest]:.2f} km²", xy=(x[kbest], y[kbest]), xytext=(x[kbest] + 0.09, 0.07),
            fontsize=9.5, color="#333333")
ax.set_xlabel("log₁₀ threshold (km²)")
ax.set_ylabel("log₁₀ drainage density (km km⁻²)")
ax.set_title("Large domain, 90 m: piecewise change-point example", loc="left", fontsize=10.5)
ax.legend(frameon=False, fontsize=9, loc="lower left")
ax.grid(color="#d6dbe0", lw=0.5, alpha=0.7)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.savefig(OUT / "Figure_S1.png", dpi=600, bbox_inches="tight")
fig.savefig(OUT / "Figure_S1.pdf", bbox_inches="tight")
plt.close(fig)
print("saved", OUT)
