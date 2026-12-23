from __future__ import annotations

from make_experiment_figures import make_all_figures, write_paper_materials


def test_all_expected_figures_are_written(minimal_finished_output):
    paths = make_all_figures(minimal_finished_output)
    expected = {
        "threshold_diagnostics",
        "ic_common_scale",
        "ic_quantile_scale",
        "difference_from_30m",
        "runtime_memory",
        "hotspot_overlap",
    }
    assert {path.stem for path in paths if path.suffix == ".png"} == expected
    assert all(path.stat().st_size > 1000 for path in paths)


def test_paper_text_names_fallback_honestly(tmp_path):
    path = write_paper_materials(
        tmp_path,
        selection_rows=[
            {"resolution": "500m", "selection_method": "fallback_fixed_5km2"}
        ],
    )
    text = path.read_text(encoding="utf-8")
    assert "预注册的 5 km² 备用值" in text
    assert "实测河网校准" not in text


def test_paper_text_refuses_to_invent_missing_results(tmp_path):
    path = write_paper_materials(tmp_path, selection_rows=[])
    assert "尚未运行真实数据，不能填写数值结果" in path.read_text(encoding="utf-8")
