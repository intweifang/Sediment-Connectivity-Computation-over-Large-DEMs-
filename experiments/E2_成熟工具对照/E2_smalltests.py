# -*- coding: utf-8 -*-
"""E2 small-graph interface tests for PyGeoprocessing D8 routing routines."""
import csv
import os
import pathlib
import sys

import numpy as np
import rasterio
from rasterio.transform import Affine

OUT = pathlib.Path(os.environ.get("GULLYCONN_OUTPUT_ROOT", pathlib.Path(os.environ["GULLYCONN_DATA_ROOT"]).expanduser().resolve() / "返修" / "本轮执行")).expanduser().resolve() / "E2_成熟工具对照"
SYN = OUT / "synthetic"
SYN.mkdir(parents=True, exist_ok=True)
DLL = OUT / "dll"
os.add_dll_directory(str(DLL))

os.environ["PATH"] = str(DLL) + os.pathsep + os.environ["PATH"]
_arcgis = os.environ.get("ARCGIS_HOME")
if _arcgis:
    _arcbin = pathlib.Path(_arcgis) / "bin"
    if _arcbin.is_dir():
        os.add_dll_directory(str(_arcbin))
        os.environ["PATH"] = str(_arcbin) + os.pathsep + os.environ["PATH"]
import osgeo.gdal as gdal  # noqa: E402

gdal.__version__ = "3.10.2"  # ArcGIS reports 3.10.2e; pygeoprocessing parses ints
from pygeoprocessing.routing import (  # noqa: E402
    distance_to_channel_d8, flow_dir_d8, flow_accumulation_d8,
)
import pygeoprocessing  # noqa: E402

TR = Affine(1, 0, 0, 0, -1, 0)


def write(name, arr, dtype="float32", nodata=None):
    p = SYN / name
    with rasterio.open(p, "w", driver="GTiff", height=arr.shape[0], width=arr.shape[1],
                        count=1, dtype=dtype, crs="EPSG:32649", transform=TR,
                        nodata=nodata, compress="lzw") as ds:
        ds.write(arr.astype(dtype), 1)
    return p


def acc(fd, weight=None):
    out = SYN / f"tmp_acc_{os.getpid()}.tif"
    if weight is None:
        flow_accumulation_d8((str(fd), 1), str(out))
    else:
        flow_accumulation_d8((str(fd), 1), str(out), weight_raster_path_band=(str(weight), 1))
    with rasterio.open(out) as s:
        a = s.read(1)
    out.unlink(missing_ok=True)
    return a


def dist(fd, channel, weight=None):
    out = SYN / f"tmp_dist_{os.getpid()}.tif"
    if weight is None:
        distance_to_channel_d8((str(fd), 1), (str(channel), 1), str(out))
    else:
        distance_to_channel_d8((str(fd), 1), (str(channel), 1), str(out), weight_raster_path_band=(str(weight), 1))
    with rasterio.open(out) as s:
        a = s.read(1)
    out.unlink(missing_ok=True)
    return a


rows = []
# 1 orthogonal chain: 1x4 east; outlet east
fd = write("orth_dir.tif", np.array([[0, 0, 0, 0]], dtype=np.uint8), dtype="uint8")
a_none = acc(fd)
w = write("orth_w.tif", np.array([[10, 20, 30, 40]], dtype=np.float32), dtype="float32")
a_w = acc(fd, w)
ch = write("orth_ch.tif", np.array([[0, 0, 0, 1]], dtype=np.uint8), dtype="uint8")
d_none = dist(fd, ch)
d_w = dist(fd, ch, w)
rows += [
    ("orth_chain", "A_none_expected [1,2,3,4]", list(a_none[0]), [1, 2, 3, 4]),
    ("orth_chain", "A_weight_expected [10,30,60,100]", list(a_w[0]), [10, 30, 60, 100]),
    ("orth_chain", "D_none_expected [3,2,1,0]", list(d_none[0]), [3, 2, 1, 0]),
    ("orth_chain", "D_weight_expected [60,50,30,0] (channel weight ignored)", list(d_w[0]), [60, 50, 30, 0]),
]
# 2 diagonal chain 8x8
fd = np.zeros((8, 8), dtype=np.uint8)
for i in range(7):
    fd[i, i] = 7
p_diag = write("diag_dir.tif", fd, dtype="uint8")
ch = np.zeros((8, 8), dtype=np.uint8); ch[7, 7] = 1
p_ch = write("diag_ch.tif", ch, dtype="uint8")
d_diag = dist(p_diag, p_ch)
w = write("diag_w2.tif", np.full((8, 8), 2.0, dtype=np.float32), dtype="float32")
d_diag_w = dist(p_diag, p_ch, w)
rows += [
    ("diag_chain", "D_none_diagonal n*sqrt2", [round(float(x), 4) for x in [d_diag[i, i] for i in range(8)]],
     [round(i * 2 ** 0.5, 4) for i in range(8)][::-1]),
    ("diag_chain", "D_weight2_diagonal sum weights=2n", [round(float(x), 4) for x in [d_diag_w[i, i] for i in range(8)]],
     [2.0 * i for i in range(8)][::-1]),
]
# 3 Y confluence: 8x8 special cells
fd = np.full((8, 8), 2, dtype=np.uint8)  # default north (out for top row)
fd[2:, :] = 6  # lower rows flow south out of the raster, avoiding the test cells
fd[0, 0] = 6; fd[0, 1] = 6; fd[1, 0] = 0; fd[1, 1] = 0; fd[1, 2] = 0; fd[1, 3] = 0
p_y = write("y_dir.tif", fd, dtype="uint8")
w = np.ones((8, 8), dtype=np.float32)
w[0, 0] = 1; w[0, 1] = 2; w[1, 0] = 3; w[1, 1] = 4; w[1, 2] = 5
p_w = write("y_w.tif", w, dtype="float32")
a_y = acc(p_y, p_w)
ch = np.zeros((8, 8), dtype=np.uint8); ch[1, 2] = 1
p_ch = write("y_ch.tif", ch, dtype="uint8")
d_y = dist(p_y, p_ch, p_w)
rows += [
    ("y_confluence", "A at (1,2) inclusive sum=15", float(a_y[1, 2]), 15.0),
    ("y_confluence", "A at (1,1) inclusive sum=10", float(a_y[1, 1]), 10.0),
    ("y_confluence", "D at (1,1)=4", float(d_y[1, 1]), 4.0),
    ("y_confluence", "D at (1,0)=7", float(d_y[1, 0]), 7.0),
    ("y_confluence", "D at (0,1)=6", float(d_y[0, 1]), 6.0),
    ("y_confluence", "D at (0,0)=8", float(d_y[0, 0]), 8.0),
]
# 4 first target: channel only at (1,3), so (1,1) must pass through (1,2)
ch2 = np.zeros((8, 8), dtype=np.uint8); ch2[1, 3] = 1
p_ch2 = write("y_ch_first.tif", ch2, dtype="uint8")
d_y2 = dist(p_y, p_ch2, p_w)
rows += [
    ("target_absorption", "D at (1,1) stops at first target (1,3)=9", float(d_y2[1, 1]), 9.0),
    ("target_absorption", "D at (1,2)=5", float(d_y2[1, 2]), 5.0),
]
# 5 flow_dir_d8 encoding on plane
dem = np.fromfunction(lambda r, c: -(r + c), (8, 8), dtype=float)
p_dem = write("fd_plane_dem.tif", dem, dtype="float32")
flow_dir_d8((str(p_dem), 1), str(SYN / "fd_plane_dir.tif"))
with rasterio.open(SYN / "fd_plane_dir.tif") as s:
    fdir = s.read(1).astype(int)
rows.append(("flow_dir", "interior cell (1,1) points SE=7", int(fdir[1, 1]), 7))
# save
with (OUT / "E2_smalltests.csv").open("w", newline="", encoding="utf-8-sig") as fh:
    w = csv.writer(fh); w.writerow(["case", "test", "observed", "expected"]); w.writerows(rows)
print("saved small tests")
for r in rows:
    print(r)
print("PyGeoprocessing", pygeoprocessing.__version__)
