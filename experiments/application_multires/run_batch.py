from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml


def main() -> None:
    parser = argparse.ArgumentParser(description="批量运行三市或多区域 IC 实验")
    parser.add_argument("--batch", required=True, help="batch YAML 文件")
    args = parser.parse_args()

    batch_path = Path(args.batch).resolve()
    with batch_path.open("r", encoding="utf-8") as f:
        batch = yaml.safe_load(f) or {}
    jobs = batch.get("jobs", [])
    if not jobs:
        raise ValueError("batch 文件中没有 jobs。")

    rows = []
    root = Path(__file__).resolve().parent
    for job in jobs:
        name = str(job.get("name", "unnamed"))
        config_path = Path(job["config"])
        if not config_path.is_absolute():
            config_path = (batch_path.parent / config_path).resolve()
        print(f"\n=== 运行 {name}: {config_path} ===")
        subprocess.run(
            [sys.executable, str(root / "run_ic.py"), "--config", str(config_path)],
            check=True,
            cwd=str(root),
        )
        with config_path.open("r", encoding="utf-8") as f:
            cfg = yaml.safe_load(f) or {}
        out_dir = Path(cfg.get("output_dir", "output_ic"))
        if not out_dir.is_absolute():
            out_dir = (config_path.parent / out_dir).resolve()
        summary_path = out_dir / "run_summary.json"
        with summary_path.open("r", encoding="utf-8") as f:
            summary = json.load(f)
        perf_path = out_dir / "thread_and_method_performance.csv"
        perf = pd.read_csv(perf_path)
        parallel = perf[perf["method"] == "topology_parallel"].copy()
        best = parallel.sort_values("state_seconds").iloc[0].to_dict() if not parallel.empty else {}
        rows.append({
            "job": name,
            "dem": summary.get("dem"),
            "rows": summary.get("shape", [None, None])[0],
            "cols": summary.get("shape", [None, None])[1],
            "valid_cells": summary.get("valid_cells"),
            "topological_levels": summary.get("topological_levels"),
            "cycle_cells": summary.get("cycle_cells"),
            "target_cells": summary.get("target_cells"),
            "reachable_cells": summary.get("reachable_cells"),
            "best_threads": best.get("threads"),
            "best_state_seconds": best.get("state_seconds"),
            "best_speedup_vs_parallel_1": best.get("speedup_vs_parallel_1"),
            "best_parallel_efficiency": best.get("parallel_efficiency"),
            "best_mae": best.get("mae"),
            "best_rmse": best.get("rmse"),
            "output_dir": str(out_dir),
        })

    out_csv = Path(batch.get("summary_csv", batch_path.parent / "batch_summary.csv"))
    if not out_csv.is_absolute():
        out_csv = (batch_path.parent / out_csv).resolve()
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out_csv, index=False, encoding="utf-8-sig")
    print(f"\n批量汇总已写入: {out_csv}")


if __name__ == "__main__":
    main()
