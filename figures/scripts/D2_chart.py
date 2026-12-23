# -*- coding: utf-8 -*-
"""D2 chart: median complete-IC runtime of M1, original M4 and M4-opt per configuration."""
import csv
import pathlib
from pathlib import Path
import statistics as st

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SRC = Path(__file__).resolve().parents[1] / "data" / "D2_m4_numba_runs.csv"
OUT = pathlib.Path(__file__).resolve().parents[1] / "figures"
plt.rcParams.update({'font.family':'Times New Roman','mathtext.fontset':'stix','pdf.fonttype':42,'font.size':8.5})
OUT.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(SRC.open(encoding="utf-8-sig")))

order = [("小流域", "30m", "S 30 m"), ("中流域", "30m", "M 30 m"), ("大流域", "30m", "L 30 m"),
         ("小流域", "90m", "S 90 m"), ("中流域", "90m", "M 90 m"), ("大流域", "90m", "L 90 m"),
         ("小流域", "12.5m", "S 12.5 m")]
labels, m1, m4, m4o = [], [], [], []
for dom, res, lab in order:
    sub = [r for r in rows if r["domain"] == dom and r["grid"] == res]
    assert len(sub)==5 and all(r['M4opt_vs_M4_equal']=='True' and int(r['M4opt_lost'])==0 for r in sub)
    labels.append(lab)
    m1.append(st.median(float(r["M1_s"]) for r in sub))
    m4.append(st.median(float(r["M4_s"]) for r in sub))
    m4o.append(st.median(float(r["M4opt_s"]) for r in sub))

x = np.arange(len(labels))
w = 0.26
fig, ax = plt.subplots(figsize=(6.4, 3.2), layout="constrained")
ax.bar(x - w, m1, w, color="#0072B2", label="M1 (serial recurrence)")
ax.bar(x, m4, w, color="#8C564B", label="M4 (Python reference)")
ax.bar(x + w, m4o, w, color="#009E73", label="M4-opt (Numba/array)")
ax.set_yscale("log")
ax.set_ylabel("Complete-IC runtime (s, log scale)")
ax.set_xticks(x, labels)
ax.tick_params(axis="x", labelsize=8)
ax.legend(frameon=False, fontsize=8, loc="lower center", ncol=3, bbox_to_anchor=(.5,1.01), columnspacing=1.4, handlelength=1.5)
ax.grid(axis="y", color="#d6dbe0", lw=0.6, alpha=0.7)
ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.savefig(OUT / "Figure_R1-1.pdf", bbox_inches="tight")
fig.savefig(OUT / "Figure_R1-1.png", dpi=600, bbox_inches="tight")
plt.close(fig)
print("saved D2 chart", OUT)
