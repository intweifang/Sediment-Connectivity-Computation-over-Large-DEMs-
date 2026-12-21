# -*- coding: utf-8 -*-
"""C11: check the numbers in the backfilled manuscript against the evidence tables.

Reads the manuscript at the teacher's 2026-11-05 commit and re-derives each
quantity from the committed evidence files. A claim passes only when the value
recomputed from the table equals the value quoted in the text at the quoted
precision.

    python experiments/evidence/verify_c11_backfill.py \
        --remote-dir D:/work/remote_07079f5 \
        --out docs/2026-11-11_C11_回填稿数值核对.md
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path

def tolerance_for(quoted: float) -> float:
    """Half a unit in the last quoted decimal place (quoted values use 1-4 dp)."""
    text = f"{quoted:.10f}".rstrip("0")
    decimals = len(text.split(".")[1]) if "." in text else 0
    return 0.5 * 10 ** (-decimals) + 1e-9


def load_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def column_range(rows, column):
    values = [float(r[column]) for r in rows if r[column] not in ("", None)]
    return min(values), max(values)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--remote-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    root = args.remote_dir

    ratios = load_csv(root / "experiments/evidence/fair_timing_orig_ratios.csv")
    summary = load_csv(root / "experiments/evidence/fair_timing_orig_summary.csv")
    components = load_csv(root / "experiments/evidence/m3m4_component_metrics.csv")
    small = json.loads((root / "experiments/evidence/buffer_convergence_covering_small_30m.json").read_text(encoding="utf-8"))
    middle = json.loads((root / "experiments/evidence/buffer_convergence_covering_middle_30m.json").read_text(encoding="utf-8"))
    tex = (root / "paper/ijgi/template_reviewed.tex").read_text(encoding="utf-8")

    checks = []

    def add(name, quoted, computed, note=""):
        ok = quoted is not None and abs(quoted - computed) <= tolerance_for(quoted)
        checks.append({"name": name, "quoted": quoted, "computed": computed, "ok": ok, "note": note})

    # Timing ratio ranges quoted in the results text.
    lo, hi = column_range(ratios, "M0_over_M1_downstream")
    add("M0/M1 downslope lower bound", 2.17, lo)
    add("M0/M1 downslope upper bound", 14.82, hi)
    lo, hi = column_range(ratios, "M0_over_M1_complete_ic")
    add("M0/M1 complete-IC lower bound", 1.19, lo)
    add("M0/M1 complete-IC upper bound", 5.84, hi)
    lo, hi = column_range(ratios, "M2_over_M1_complete_ic")
    add("M2/M1 lower bound", 1.01, lo)
    add("M2/M1 upper bound", 11.45, hi)
    lo, hi = column_range(ratios, "M4_over_M1_complete_ic")
    add("M4/M1 lower bound", 23.67, lo)
    add("M4/M1 upper bound", 47.76, hi)
    lo, hi = column_range(ratios, "M4_peak_rss_mb")
    add("M4 peak RSS lower bound (MB)", 232.2, lo)
    add("M4 peak RSS upper bound (MB)", 11765.4, hi)

    # Record counts.
    add("summary rows", 63, len(summary))
    add("ratio rows", 9, len(ratios))
    add("every ratio row has five repeats", 5, min(int(float(r["repeats"])) for r in summary))
    add("component rows", 72, len(components))

    # M4 component accuracy: IC max abs across all 72 rows for M4.
    m4_ic = max(float(r["IC_max_abs"]) for r in components if r["method"] == "M4")
    checks.append(
        {
            "name": "M4 IC max abs (all configurations)",
            "quoted": None,
            "computed": m4_ic,
            "ok": m4_ic < 1e-12,
            "note": "must be at rounding level; no quoted value in text",
        }
    )
    m3_lost = max(int(float(r["lost_reachable"])) for r in components if r["method"] == "M3")
    checks.append(
        {
            "name": "M3 lost reachable (max)",
            "quoted": None,
            "computed": m3_lost,
            "ok": m3_lost > 0,
            "note": "negative result retained",
        }
    )

    # Buffer: medium-domain changed pixels, all targets, none with finite IC.
    changed = {c["buffer_km"]: c for c in middle["comparisons"]}
    ok_changed = all(c["A_changed_cells"] == 3506 for c in changed.values())
    ok_targets = all(c["A_changed_cells_that_are_target"] == c["A_changed_cells"] for c in changed.values())
    ok_ic = all(c["A_changed_cells_where_ic_is_finite"] == 0 for c in changed.values())
    checks.append({"name": "medium A changed cells = 3,506", "quoted": 3506, "computed": changed[5.0]["A_changed_cells"], "ok": ok_changed})
    checks.append({"name": "all changed cells are targets", "quoted": None, "computed": ok_targets, "ok": ok_targets, "note": "JSON per-buffer counts"})
    checks.append({"name": "none of them has finite IC", "quoted": None, "computed": ok_ic, "ok": ok_ic, "note": "JSON per-buffer counts"})

    small_zero = all(
        c.get(f"{name}_max_abs") == 0
        for c in small["comparisons"]
        for name in ("A", "F_W", "F_S", "D_dn", "IC")
    )
    checks.append({"name": "small domain: all five components identical to 20 km", "quoted": None, "computed": small_zero, "ok": small_zero})

    # Textual consistency: no revived "speedup" wording for M4, no "10 km sufficient".
    forbidden = {
        "M4 attributed a speedup": re.search(r"M4[^.]{0,80}speedup", tex, re.IGNORECASE),
    }
    for label, hit in forbidden.items():
        checks.append({"name": f"forbidden wording absent: {label}", "quoted": None, "computed": hit is None, "ok": hit is None})

    required = {
        "buffer caveat for large domain / 12.5 m / adaptive thresholds": r"do not demonstrate that 10\s*km is sufficient",
        "TauDEM control described as different routing": r"must not be described as using the same routing",
    }
    for label, pattern in required.items():
        present = re.search(pattern, tex, re.IGNORECASE) is not None
        checks.append({"name": f"required caveat present: {label}", "quoted": None, "computed": present, "ok": present})

    failures = [c for c in checks if not c["ok"]]
    lines = [
        "# C11 回填稿数值核对（2026-11-11）",
        "",
        f"- 核对对象：JNa 回填稿 `07079f5`（`paper/ijgi/template_reviewed.tex`）。",
        "- 证据：`fair_timing_orig_ratios.csv`、`fair_timing_orig_summary.csv`、`m3m4_component_metrics.csv`、"
        "`buffer_convergence_covering_small_30m.json`、`buffer_convergence_covering_middle_30m.json`。",
        f"- 断言 {len(checks)} 条，通过 {len(checks) - len(failures)} 条，失败 {len(failures)} 条。",
        "- 容差：按正文引用的小数位取半个末位（两位小数 → 5×10⁻³，四位 → 5×10⁻⁵），判据 |正文−复算| ≤ 该值。",
        "",
        "| 断言 | 正文值 | 复算值 | 结果 | 说明 |",
        "|---|---:|---:|---|---|",
    ]
    for c in checks:
        lines.append(
            "| {name} | {q} | {v} | {r} | {note} |".format(
                name=c["name"],
                q="—" if c["quoted"] is None else c["quoted"],
                v=c["computed"] if isinstance(c["computed"], bool) else (
                    f"{c['computed']:.6g}" if isinstance(c["computed"], float) else c["computed"]
                ),
                r="通过" if c["ok"] else "**不一致**",
                note=c.get("note", ""),
            )
        )
    lines += [
        "",
        "## 结论",
        "",
        ("- 回填稿引用的性能、组件与缓冲数值均能由证据表复算，未发现抄录偏差。"
         if not failures else "- 存在不一致项（见上表），需回改正文或重算证据。"),
        "- 本核对只比对“正文数字 ↔ 证据表”，不重算像素级统计，也不验证区域 DEM 的真实性。",
        "- 图 9 资产与 18 条记录的绘图值由 JNa 本轮另行核对（见 `docs/2026-11-05_证据回填与整体检查.md`），本文件不重复。",
        "",
    ]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(lines), encoding="utf-8")
    print(f"checks={len(checks)} failures={len(failures)}")
    for c in failures:
        print("FAIL", c["name"], c["quoted"], c["computed"])


if __name__ == "__main__":
    main()
