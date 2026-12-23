# -*- coding: utf-8 -*-
"""Reproduce the stored large 30 m adaptive_base scenario on its own grid and
compare target/weight/IC with the stored files."""
import json
import os
import pathlib
import sys

import numpy as np
import rasterio

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
REPO = pathlib.Path(__file__).resolve().parents[2]
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))
from gullyconn.ic_core import (  # noqa: E402
    flow_accumulation_area, horn_slope_tangent, make_graph, priority_flood_epsilon,
    read_dem, run_state,
)

OUT = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", ROOT / "返修" / "本轮执行")).expanduser().resolve() / "E3_输入范围"
DEM = ROOT / "result_大流域" / "preprocessed" / "30m" / "dem.tif"
LC = ROOT / "result_大流域" / "preprocessed" / "30m" / "landcover.tif"
SC = ROOT / "result_大流域" / "resolutions" / "30m" / "scenarios" / "adaptive_base"
TH = 74.05684692262435
BASE_W = {1: 0.327, 2: 0.090, 3: 0.085, 4: 0.101, 5: 1.000, 7: 1.000, 8: 0.200}
EPS = 1e-6

grid = read_dem(DEM)
valid = grid.valid.copy()
with rasterio.open(LC) as s:
    lc = s.read(1, masked=True).filled(0).astype(np.int16)
valid &= (lc >= 1) & (lc <= 8) & (lc != 6)
water = valid & (lc == 5)
weight = np.full(valid.shape, np.nan)
for c, wv in BASE_W.items():
    weight[valid & (lc == c)] = wv
dem = grid.array.astype(np.float64); dem[~valid] = np.nan
cond = priority_flood_epsilon(dem, valid); cond[~valid] = np.nan
slope = horn_slope_tangent(cond, valid, grid.xres, grid.yres, 0.005, 10.0)
graph = make_graph(cond, valid, grid.xres, grid.yres)
vf = graph.valid_flat
acc = flow_accumulation_area(graph, grid.cell_area)
target = (vf & (acc >= TH * 1e6)) | water.ravel()
target &= vf
tl = np.where(target, 1, 0).astype(np.int32)
wf = np.where(vf, np.nan_to_num(weight, nan=1.0).ravel(), 1.0)
sf = slope.ravel()
st, _ = run_state(graph, wf, sf, grid.cell_area, target, tl, threads=1, epsilon=EPS, parallel=False, mask_target=True)
with rasterio.open(SC / "ic.tif") as s:
    ic_stored = s.read(1, masked=True).filled(np.nan).astype(np.float64)
with rasterio.open(SC / "target_used.tif") as s:
    tgt_stored = s.read(1, masked=True)
tgt_stored = tgt_stored.filled(0) if hasattr(tgt_stored, "filled") else tgt_stored
with rasterio.open(SC / "weight_used.tif") as s:
    w_stored = s.read(1, masked=True).filled(np.nan).astype(np.float64)
ic = st.ic.reshape(valid.shape)
tgt = target.reshape(valid.shape).astype(np.uint8)
w = wf.reshape(valid.shape)
both = valid & np.isfinite(ic) & np.isfinite(ic_stored) & (~tgt.astype(bool))
d = ic[both] - ic_stored[both]
target_match = float(np.mean(tgt[valid] == (tgt_stored[valid] >= 0.5))) if np.isfinite(tgt_stored).any() else None
weight_both = valid & np.isfinite(w) & np.isfinite(w_stored)
wdiff = np.abs(w[weight_both] - w_stored[weight_both])
out = {
    "n_valid": int(valid.sum()), "n_target": int(target.sum()),
    "stored_valid_cells": int(np.isfinite(tgt_stored).sum()),
    "stored_target_cells": int((tgt_stored >= 0.5).sum()),
    "n_common_finite_ic": int(both.sum()),
    "ic_mean_rebuilt": float(np.mean(ic[both])),
    "ic_mean_stored": float(np.mean(ic_stored[both])),
    "mean_diff": float(np.mean(d)),
    "median_diff": float(np.median(d)),
    "rmse": float(np.sqrt(np.mean(d * d))),
    "max_abs": float(np.max(np.abs(d))),
    "target_match_fraction": target_match,
    "weight_max_abs_diff": float(np.max(wdiff)) if wdiff.size else None,
    "target_changed": int((tgt != (tgt_stored >= 0.5)).sum()),
}
(OUT / "E3_stored_repro.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
print(json.dumps(out, indent=2))
