from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml


def main() -> None:
    parser = argparse.ArgumentParser(description="只给 DEM 即可启动 IC 专利实验")
    parser.add_argument("--dem", required=True, help="DEM GeoTIFF 路径")
    parser.add_argument("--output", required=True, help="输出目录")
    parser.add_argument("--weight", default=None, help="可选权重栅格")
    parser.add_argument("--target", default=None, help="可选目标区栅格")
    parser.add_argument(
        "--weight-mode",
        default="auto",
        choices=["auto", "constant", "raster", "dem_roughness"],
    )
    parser.add_argument("--target-threshold-km2", type=float, default=5.0)
    parser.add_argument("--threads", default="1,2,4,8")
    parser.add_argument("--block-sizes", default="256,512,1024,2048")
    parser.add_argument("--no-fill", action="store_true", help="DEM 已完成填洼时使用")
    args = parser.parse_args()

    cfg = {
        "input": {
            "dem": str(Path(args.dem).expanduser().resolve()),
            "weight_mode": args.weight_mode,
            "weight": str(Path(args.weight).expanduser().resolve()) if args.weight else None,
            "target": str(Path(args.target).expanduser().resolve()) if args.target else None,
        },
        "output_dir": str(Path(args.output).expanduser().resolve()),
        "parameters": {
            "fill_depressions": not args.no_fill,
            "slope_min": 0.005,
            "slope_max": 10.0,
            "weight_min": 0.001,
            "weight_max": 1.0,
            "roughness_window_pixels": 5,
            "roughness_lower_percentile": 2.0,
            "roughness_upper_percentile": 98.0,
            "target_area_threshold_km2": args.target_threshold_km2,
            "epsilon": 1e-6,
            "mask_target_in_ic": True,
        },
        "experiments": {
            "threads": [int(x) for x in args.threads.split(",") if x.strip()],
            "block_sizes": [int(x) for x in args.block_sizes.split(",") if x.strip()],
            "boundary_width_pixels": 5,
            "run_naive_independent_blocks": True,
            "run_path_trace_baseline": True,
            "path_trace_max_cells": 1_000_000,
            "path_trace_sample_cells": 200_000,
            "random_seed": 42,
        },
    }

    root = Path(__file__).resolve().parent
    with tempfile.NamedTemporaryFile("w", suffix=".yml", encoding="utf-8", delete=False) as f:
        yaml.safe_dump(cfg, f, allow_unicode=True, sort_keys=False)
        config_path = Path(f.name)
    try:
        subprocess.run(
            [sys.executable, str(root / "run_ic.py"), "--config", str(config_path)],
            check=True,
            cwd=str(root),
        )
    finally:
        config_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
