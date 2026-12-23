from __future__ import annotations

import numpy as np

from ic_core import (
    block_state_transfer,
    boundary_band_mask,
    dem_roughness_weight,
    horn_slope_tangent,
    make_graph,
    metrics,
    naive_independent_blocks,
    prepare_target,
    prepare_weight,
    run_state,
    warmup_numba,
)


def synthetic_dem(n: int = 192) -> tuple[np.ndarray, np.ndarray]:
    y, x = np.mgrid[0:n, 0:n]
    z = 1200 - 2.2 * y - 0.6 * x
    z += 25 * np.sin(x / 15.0) + 12 * np.cos(y / 21.0)
    z -= 80 * np.exp(-((x - n * 0.52) ** 2) / (2 * (n * 0.12) ** 2))
    valid = np.ones_like(z, dtype=bool)
    return z.astype(np.float64), valid


def main() -> None:
    warmup_numba()
    dem, valid = synthetic_dem()
    slope = horn_slope_tangent(dem, valid, 30.0, 30.0)
    graph = make_graph(dem, valid, 30.0, 30.0)

    # Default patent-performance mode: W=1.
    weight = prepare_weight(None, valid, 0.001, 1.0).ravel()
    slope_flat = slope.ravel()

    from ic_core import forward_accumulate_serial

    area, _, _ = forward_accumulate_serial(
        graph.receiver, graph.order, graph.valid_flat, weight, slope_flat, 900.0
    )
    target, label = prepare_target(None, area, valid, threshold_km2=2.0)

    serial, _ = run_state(
        graph,
        weight,
        slope_flat,
        900.0,
        target,
        label,
        threads=1,
        epsilon=1e-6,
        parallel=False,
        mask_target=True,
    )
    parallel, _ = run_state(
        graph,
        weight,
        slope_flat,
        900.0,
        target,
        label,
        threads=4,
        epsilon=1e-6,
        parallel=True,
        mask_target=True,
    )
    parallel_m = metrics(serial.ic, parallel.ic, graph.valid_flat)
    print("serial vs parallel:", parallel_m)
    assert parallel_m["max_abs"] < 1e-10

    transferred, report = block_state_transfer(
        graph,
        weight,
        slope_flat,
        900.0,
        target,
        label,
        block_size=48,
        epsilon=1e-6,
        mask_target=True,
    )
    transfer_m = metrics(serial.ic, transferred.ic, graph.valid_flat)
    print("serial vs block state transfer:", transfer_m, report)
    assert transfer_m["max_abs"] < 1e-10
    assert report["cross_block_edges"] > 0

    naive = naive_independent_blocks(
        graph,
        weight,
        slope_flat,
        900.0,
        target,
        label,
        block_size=48,
        epsilon=1e-6,
        mask_target=True,
    )
    boundary_m = metrics(
        serial.ic,
        naive.ic,
        graph.valid_flat & boundary_band_mask(graph.nrows, graph.ncols, 48, 4),
    )
    print("naive block boundary error:", boundary_m)
    assert boundary_m["rmse"] > 0

    rough_w, ri = dem_roughness_weight(dem, valid, window_pixels=5)
    assert np.nanmin(rough_w) >= 0.001
    assert np.nanmax(rough_w) <= 1.0
    assert np.isfinite(ri[valid]).all()
    print("DEM roughness W range:", float(np.nanmin(rough_w)), float(np.nanmax(rough_w)))


if __name__ == "__main__":
    main()
