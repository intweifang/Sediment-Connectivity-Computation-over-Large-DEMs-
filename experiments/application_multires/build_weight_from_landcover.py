from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from ic_core import read_aligned_raster, read_dem, write_raster


def main() -> None:
    parser = argparse.ArgumentParser(description="将分类土地覆盖栅格重分类为 IC 权重栅格")
    parser.add_argument("--dem", required=True, help="目标 DEM，用于投影、分辨率和范围对齐")
    parser.add_argument("--landcover", required=True, help="分类土地覆盖栅格")
    parser.add_argument("--mapping", required=True, help="CSV，至少包含 class_code 和 weight")
    parser.add_argument("--output", required=True, help="输出权重 GeoTIFF")
    parser.add_argument("--default-weight", type=float, default=None, help="未匹配类别的默认权重")
    parser.add_argument("--weight-min", type=float, default=0.001)
    parser.add_argument("--weight-max", type=float, default=1.0)
    args = parser.parse_args()

    grid = read_dem(args.dem)
    landcover = read_aligned_raster(args.landcover, grid, categorical=True)
    table = pd.read_csv(args.mapping)
    required = {"class_code", "weight"}
    if not required.issubset(table.columns):
        raise ValueError("mapping CSV 必须包含 class_code 和 weight 两列。")
    if table["weight"].isna().any():
        raise ValueError("mapping CSV 中存在空的 weight，请先完成赋值。")

    out = np.full(grid.array.shape, np.nan, dtype=np.float64)
    rounded = np.rint(landcover)
    for row in table.itertuples(index=False):
        code = int(getattr(row, "class_code"))
        weight = float(getattr(row, "weight"))
        out[np.isfinite(rounded) & (rounded == code)] = weight

    unmatched = grid.valid & ~np.isfinite(out)
    if np.any(unmatched):
        if args.default_weight is None:
            codes = np.unique(rounded[unmatched & np.isfinite(rounded)]).astype(int)
            preview = ", ".join(map(str, codes[:20]))
            raise ValueError(
                f"有 {np.count_nonzero(unmatched)} 个有效像元未匹配，类别示例：{preview}。"
                "请补全映射或设置 --default-weight。"
            )
        out[unmatched] = float(args.default_weight)

    out = np.clip(out, args.weight_min, args.weight_max)
    out[~grid.valid] = np.nan
    write_raster(args.output, out.ravel(), grid)
    print(f"权重栅格已写入: {Path(args.output).resolve()}")
    print(f"有效范围: {float(np.nanmin(out)):.6f} ~ {float(np.nanmax(out)):.6f}")


if __name__ == "__main__":
    main()
