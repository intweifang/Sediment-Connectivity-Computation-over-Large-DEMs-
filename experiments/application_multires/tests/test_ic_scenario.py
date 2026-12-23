from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
import rasterio

import ic_scenario
from conftest import scenario
from ic_scenario import prepare_hydrology, run_ic_scenario


def test_hydrology_is_prepared_once_for_multiple_scenarios(
    synthetic_prepared_inputs, monkeypatch, tmp_path
):
    calls = 0
    original = ic_scenario.make_graph

    def counted(*args, **kwargs):
        nonlocal calls
        calls += 1
        return original(*args, **kwargs)

    monkeypatch.setattr(ic_scenario, "make_graph", counted)
    context = prepare_hydrology(
        synthetic_prepared_inputs.dem,
        synthetic_prepared_inputs.analysis_valid,
        synthetic_prepared_inputs.preprocess_config,
        synthetic_prepared_inputs.shared_output_dir,
    )
    run_ic_scenario(
        context,
        scenario("fixed_w1", 5.0, "constant"),
        synthetic_prepared_inputs.weight_result,
        tmp_path / "s1",
        synthetic_prepared_inputs.runtime_config,
        (1,),
        (),
    )
    run_ic_scenario(
        context,
        scenario("adaptive_base", 3.0, "base"),
        synthetic_prepared_inputs.weight_result,
        tmp_path / "s2",
        synthetic_prepared_inputs.runtime_config,
        (1,),
        (),
    )
    assert calls == 1


def test_water_is_union_of_stream_target(
    synthetic_prepared_inputs, weight_result, runtime_config, tmp_path
):
    context = prepare_hydrology(
        synthetic_prepared_inputs.dem,
        synthetic_prepared_inputs.analysis_valid,
        synthetic_prepared_inputs.preprocess_config,
        synthetic_prepared_inputs.shared_output_dir,
    )
    result = run_ic_scenario(
        context,
        scenario("adaptive_base", 3.0, "base"),
        weight_result,
        tmp_path / "scenario",
        runtime_config,
        (1,),
        (),
    )
    assert np.all(result.target[weight_result.water_mask.ravel()])


def test_cycle_fraction_above_zero_tolerance_fails(
    synthetic_prepared_inputs, monkeypatch, tmp_path
):
    original = ic_scenario.make_graph

    def with_cycle(*args, **kwargs):
        graph = original(*args, **kwargs)
        graph.cycle_mask[0] = True
        return graph

    monkeypatch.setattr(ic_scenario, "make_graph", with_cycle)
    with pytest.raises(ValueError, match=r"cycle_fraction=.*tolerance=0"):
        prepare_hydrology(
            synthetic_prepared_inputs.dem,
            synthetic_prepared_inputs.analysis_valid,
            synthetic_prepared_inputs.preprocess_config,
            tmp_path / "cycle",
        )


def test_scenario_writes_outputs_statistics_and_consistent_parallel_result(
    synthetic_prepared_inputs, tmp_path
):
    context = prepare_hydrology(
        synthetic_prepared_inputs.dem,
        synthetic_prepared_inputs.analysis_valid,
        synthetic_prepared_inputs.preprocess_config,
        synthetic_prepared_inputs.shared_output_dir,
    )
    spec = scenario(
        "adaptive_base",
        3.0,
        "base",
        run_performance_matrix=True,
        run_block_validation=True,
    )
    out = tmp_path / "scenario"
    result = run_ic_scenario(
        context,
        spec,
        synthetic_prepared_inputs.weight_result,
        out,
        synthetic_prepared_inputs.runtime_config,
        (1, 2),
        (32,),
    )
    expected = {
        "ic.tif", "d_up.tif", "d_down.tif", "target_used.tif",
        "target_id.tif", "diagnostic_code.tif", "weight_used.tif",
        "hotspot_top10.tif", "scenario_summary.json",
    }
    assert expected <= {path.name for path in out.iterdir()}
    assert result.summary["ic_median"] == pytest.approx(
        np.nanmedian(result.state.ic), nan_ok=True
    )
    assert result.summary["parallel_validation"]["max_abs"] < 1e-10
    assert result.summary["block_validation"][0]["max_abs"] < 1e-10
    with rasterio.open(out / "hotspot_top10.tif") as src:
        assert set(np.unique(src.read(1))) <= {0, 1}


def test_reporting_polygon_masks_outputs_but_not_hydrology(
    synthetic_prepared_inputs, tmp_path
):
    reporting = np.zeros_like(synthetic_prepared_inputs.analysis_valid)
    reporting[:, : reporting.shape[1] // 2] = True
    context = prepare_hydrology(
        synthetic_prepared_inputs.dem,
        synthetic_prepared_inputs.analysis_valid,
        synthetic_prepared_inputs.preprocess_config,
        synthetic_prepared_inputs.shared_output_dir,
        reporting_mask=reporting,
    )
    out = tmp_path / "masked_scenario"
    result = run_ic_scenario(
        context,
        scenario("adaptive_base", 3.0, "base"),
        synthetic_prepared_inputs.weight_result,
        out,
        synthetic_prepared_inputs.runtime_config,
        (1,),
        (),
    )
    expected_valid = context.graph.valid_flat & reporting.ravel()
    assert result.summary["valid_cells"] == np.count_nonzero(expected_valid)
    with rasterio.open(out / "ic.tif") as source:
        output = source.read(1, masked=True)
    assert np.all(np.ma.getmaskarray(output)[~reporting])
