"""Shared helpers for the reproducibility scripts under ``experiments/``.

Every script in this folder follows the same contract:

- the repository is located relative to ``__file__`` (no absolute machine paths);
- the IC implementation is imported from ``src/gullyconn/ic_core.py``;
- DEM inputs are passed as ``path|label`` command-line arguments;
- outputs are written to an explicit ``--out-dir`` (default ``.work/experiments``);
- no script writes below the repository root or into a Git-tracked path by default.
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC = REPO_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

DEFAULT_OUT_DIR = REPO_ROOT / ".work" / "experiments"


def parse_inputs(values: list[str]) -> list[tuple[Path, str]]:
    """Parse repeated ``/path/to/dem.tif|label`` arguments."""
    parsed: list[tuple[Path, str]] = []
    for item in values:
        if "|" not in item:
            raise SystemExit(f"input must be 'DEM_PATH|LABEL': {item!r}")
        raw_path, label = item.split("|", 1)
        path = Path(raw_path).expanduser()
        if not path.is_file():
            raise SystemExit(f"DEM not found: {path}")
        parsed.append((path, label))
    return parsed


def add_common_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "inputs",
        nargs="+",
        metavar="DEM|LABEL",
        help="DEM raster and configuration label, e.g. 'data/dem_30m.tif|30m_small'",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=DEFAULT_OUT_DIR,
        help="directory for result JSON/CSV/log files (default: .work/experiments)",
    )


def ic_core_source_hash() -> str:
    """Return the sha256 of the committed IC implementation."""
    return hashlib.sha256((SRC / "gullyconn" / "ic_core.py").read_bytes()).hexdigest()


def ensure_out_dir(out_dir: Path) -> Path:
    out_dir = out_dir.expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def write_json(path: Path, payload: object) -> None:
    import json

    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")