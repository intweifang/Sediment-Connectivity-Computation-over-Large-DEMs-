# -*- coding: utf-8 -*-
"""Helpers for E1 (Hailiutu + Dali middle) experiments."""
import os
import pathlib
import sys
import time

import geopandas as gpd
import numpy as np
import rasterio
from rasterio import features
from rasterio.transform import Affine

ROOT = pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve()
OUT = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", ROOT / "返修" / "本轮执行")).expanduser().resolve() / "E1_第二研究区"
REPO = pathlib.Path(__file__).resolve().parents[2]
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))
if str(REPO / "experiments" / "RT1") not in sys.path:
    sys.path.insert(0, str(REPO / "experiments" / "RT1"))

from gullyconn.ic_core import (  # noqa: E402
    flow_accumulation_area, make_graph, priority_flood_epsilon, read_dem,
)

EPS = 1e-6
TH_KM2 = 5.0


def load_hailiutu_30m():
    """Hailiutu 30 m: cropped FABDEM, masked to the HydroBASINS level-8 polygon."""
    grid = read_dem(OUT / "hailiutu_fabdem_30m.tif")
    bnd = gpd.read_file(OUT / "hailiutu_boundary_albers.shp")
    mask = features.rasterize(
        [(bnd.geometry.union_all(), 1)],
        out_shape=grid.array.shape, transform=grid.profile["transform"],
        fill=0, dtype="uint8",
    ).astype(bool)
    valid = grid.valid & mask
    return grid, valid, "Hailiutu"


def load_dali_middle_30m():
    grid = read_dem(ROOT / "result_中流域" / "preprocessed" / "30m" / "dem.tif")
    return grid, grid.valid, "DaliMiddle"


def build_inputs(grid, valid):
    """Return arrays for slope/graph/target from a DEM grid and valid mask."""
    t0 = time.perf_counter()
    dem = grid.array.astype(np.float64)
    dem[~valid] = np.nan
    cond = priority_flood_epsilon(dem, valid)
    cond[~valid] = np.nan
    xres, yres = grid.xres, grid.yres
    from gullyconn.ic_core import horn_slope_tangent
    slope = horn_slope_tangent(cond, valid, xres, yres, 0.005, 10.0)
    # pre-clipping slope (no lower/upper clipping) for terrain table
    slope_raw = horn_slope_tangent(cond, valid, xres, yres, 0.0, 1.0e9)
    graph = make_graph(cond, valid, xres, yres)
    cell_area = grid.cell_area
    vf = graph.valid_flat
    acc = flow_accumulation_area(graph, cell_area)
    target = vf & (acc >= TH_KM2 * 1e6)
    wf = np.ones(vf.size, dtype=np.float64)
    return {
        "dem": dem, "cond": cond, "slope": slope, "slope_raw": slope_raw,
        "graph": graph, "vf": vf, "acc": acc, "target": target,
        "wf": wf, "cell_area": cell_area, "build_s": time.perf_counter() - t0,
    }
