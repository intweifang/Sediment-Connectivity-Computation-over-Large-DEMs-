# -*- coding: utf-8 -*-
"""E5 addendum: spatial-block bootstrap confidence intervals for hotspot overlap.

The 500 m reporting grid is divided into 10 km x 10 km blocks (20 x 20 cells).
Blocks are resampled with replacement (2,000 replicates).  The block size is
large enough to contain local hotspot patches and yields many blocks over the
large evaluation domain; blocks are grid-based because no independent
sub-basin partition with suitable coverage was retained for this grid.
"""
import csv
import json
import pathlib
import sys
import numpy as np
import rasterio
from rasterio.warp import reproject, Resampling

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e5_new as E5  # noqa: E402

OUT = pathlib.Path(r"hotspot_new")
B_SIZE = 20                 # 20 x 500 m cells = 10 km
N_BOOT = 2000
SEED = 20261220
PCTS = [85, 90, 95]
FRACS = [0.25, 0.50, 0.75]
SCENARIOS = ["fixed_5km2_w1", "adaptive_base"]
GRIDS = ["90m", "500m"]


def coarse_from_hot(hot, reporting, transform, crs, frac, ref_t, ref_shape, common):
    dest = np.full(ref_shape, np.nan, dtype=np.float32)
    src = np.where(hot, 1.0, 0.0).astype(np.float32)
    src[~reporting] = np.nan
    reproject(source=src, destination=dest, src_transform=transform, src_crs=crs,
              src_nodata=np.nan, dst_transform=ref_t, dst_crs=crs,
              dst_nodata=np.nan, resampling=Resampling.average)
    coarse = np.isfinite(dest) & (dest >= frac)
    return coarse & common


def block_ids(shape, block_size, common):
    rows, cols = shape
    br = np.arange(rows) // block_size
    bc = np.arange(cols) // block_size
    bid = (br[:, None] * (cols // block_size + 1) + bc[None, :]).astype(np.int64)
    uniq = np.unique(bid[common])
    remap = {int(v): i for i, v in enumerate(uniq)}
    ids = np.full(shape, -1, dtype=np.int64)
    mask = common
    ids[mask] = np.array([remap[int(v)] for v in bid[mask]], dtype=np.int64)
    return ids, len(uniq)


def bootstrap(tp, fp, fn, nb, nrep=N_BOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    js, ps, rs = [], [], []
    for _ in range(nrep):
        take = rng.integers(0, nb, size=nb)
        t = int(tp[take].sum()); fpp = int(fp[take].sum()); fnn = int(fn[take].sum())
        js.append(t / (t + fpp + fnn) if (t + fpp + fnn) else np.nan)
        ps.append(t / (t + fpp) if (t + fpp) else np.nan)
        rs.append(t / (t + fnn) if (t + fnn) else np.nan)
    out = {}
    for name, arr in [("jaccard", js), ("precision", ps), ("recall", rs)]:
        a = np.asarray(arr, dtype=float)
        out[name] = (np.nanpercentile(a, 2.5), np.nanmedian(a), np.nanpercentile(a, 97.5))
    return out


def main():
    rows = []
    block_metric_rows = []
    for scenario in SCENARIOS:
        arrays, common = E5.load_common(scenario)
        ref_t = E5.get_ref_grid(scenario).transform
        ref_shape = (next(rasterio.open(E5.ROOT / "result_大流域" / "common_grid" / scenario / "30m_ic_500m.tif").height,
                           None) if False else None)
        with rasterio.open(E5.ROOT / "result_大流域" / "common_grid" / scenario / "30m_ic_500m.tif") as s:
            ref_shape = (s.height, s.width)
            ref_t = s.transform
        b_ids, nb = block_ids(ref_shape, B_SIZE, common)
        print("scenario", scenario, "common", int(common.sum()), "blocks", nb, flush=True)
        cache = {}
        for pct in PCTS:
            for grid in ["30m"] + GRIDS:
                hot, cutoff, transform, shape, crs, reporting = E5.native_hotspots(scenario, grid, pct)
                cache[(grid, pct)] = (hot, reporting, transform, crs)
            for frac in FRACS:
                ref = coarse_from_hot(*cache[("30m", pct)], frac, ref_t, ref_shape, common)
                for grid in GRIDS:
                    cand = coarse_from_hot(*cache[(grid, pct)], frac, ref_t, ref_shape, common)
                    tp = (cand & ref & common).astype(np.int64)
                    fp = (cand & (~ref) & common).astype(np.int64)
                    fn = ((~cand) & ref & common).astype(np.int64)
                    # aggregate to blocks
                    m = common
                    bids = b_ids[m]
                    tpb = np.bincount(bids, weights=tp[m], minlength=nb).astype(np.int64)
                    fpb = np.bincount(bids, weights=fp[m], minlength=nb).astype(np.int64)
                    fnb = np.bincount(bids, weights=fn[m], minlength=nb).astype(np.int64)
                    ci = bootstrap(tpb, fpb, fnb, nb)
                    inter = int(tp.sum()); union = int((cand | ref).sum())
                    row = {
                        "scenario": scenario, "percentile": pct, "coarse_fraction": frac,
                        "candidate_grid": grid, "reference_grid": "30m",
                        "n_blocks": nb, "block_size_cells": B_SIZE,
                        "n_boot": N_BOOT,
                        "observed_jaccard": inter / union if union else None,
                        "observed_precision": inter / int(cand.sum()) if cand.sum() else None,
                        "observed_recall": inter / int(ref.sum()) if ref.sum() else None,
                        "jaccard_ci_low": ci["jaccard"][0], "jaccard_median": ci["jaccard"][1], "jaccard_ci_high": ci["jaccard"][2],
                        "precision_ci_low": ci["precision"][0], "precision_median": ci["precision"][1], "precision_ci_high": ci["precision"][2],
                        "recall_ci_low": ci["recall"][0], "recall_median": ci["recall"][1], "recall_ci_high": ci["recall"][2],
                    }
                    rows.append(row)
                    # per-block observed metrics for descriptive spread (only blocks with any hotspot)
                    for bi in range(nb):
                        if tpb[bi] + fpb[bi] + fnb[bi] == 0:
                            continue
                        t = tpb[bi]; fpp = fpb[bi]; fnn = fnb[bi]
                        block_metric_rows.append({
                            "scenario": scenario, "percentile": pct, "coarse_fraction": frac,
                            "candidate_grid": grid, "block": bi,
                            "tp": t, "fp": fpp, "fn": fnn,
                            "jaccard": t / (t + fpp + fnn) if (t + fpp + fnn) else None,
                            "precision": t / (t + fpp) if (t + fpp) else None,
                            "recall": t / (t + fnn) if (t + fnn) else None,
                        })
        # free memory
        del arrays, common, cache, b_ids
    with (OUT / "E5_block_bootstrap.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with (OUT / "E5_block_metrics.csv").open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(block_metric_rows[0].keys())); w.writeheader(); w.writerows(block_metric_rows)
    # primary summary P90/0.50
    prim = [r for r in rows if r["percentile"] == 90 and abs(r["coarse_fraction"] - 0.50) < 1e-9]
    summary = {"block_size_cells": B_SIZE, "n_boot": N_BOOT, "n_blocks": sorted(set(r["n_blocks"] for r in rows)),
               "primary_P90_0.50": prim}
    (OUT / "E5_block_bootstrap_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("saved", len(rows), "rows", len(block_metric_rows), "block rows", flush=True)
    print(json.dumps(summary["primary_P90_0.50"], indent=2)[:4000], flush=True)


if __name__ == "__main__":
    main()
