# -*- coding: utf-8 -*-
"""Optimized M4 (block_state_transfer) with Numba-compiled forward/reverse passes.

Semantics are identical to gullyconn.ic_core.block_state_transfer: contributions
that cross tile boundaries are accumulated at the receiving pixel and delivered
when that pixel is processed in topological order; reverse states are read from
the downstream pixel. Only the Python loops and the sparse inbox dictionary are
replaced by compiled loops over preallocated arrays.
"""
from __future__ import annotations

import time
from math import isfinite

import numpy as np
from numba import njit

from gullyconn.ic_core import (GraphData, ICState, cross_block_edges, derive_block_ids, synthesize_ic)


@njit(cache=True)
def _forward(order, receiver, valid, bid, cell_area, inb_a, inb_w, inb_s, area, qw, qs):
    for k in range(order.size):
        i = order[k]
        a = area[i] + inb_a[i]
        w = qw[i] + inb_w[i]
        s = qs[i] + inb_s[i]
        area[i] = a
        qw[i] = w
        qs[i] = s
        r = receiver[i]
        if r < 0 or not valid[r]:
            continue
        if bid[i] == bid[r]:
            area[r] += a
            qw[r] += w
            qs[r] += s
        else:
            inb_a[r] += a
            inb_w[r] += w
            inb_s[r] += s


@njit(cache=True)
def _reverse(order, receiver, valid, bid, target, weight, slope, link_distance, epsilon,
             d_down, target_id):
    records = 0
    for pos in range(order.size - 1, -1, -1):
        i = order[pos]
        if target[i]:
            continue
        r = receiver[i]
        if r < 0 or not valid[r] or not isfinite(d_down[r]):
            continue
        dd = d_down[r]
        tt = target_id[r]
        if bid[i] != bid[r]:
            records += 1
        denom = weight[i] * slope[i]
        if denom < epsilon:
            denom = epsilon
        d_down[i] = link_distance[i] / denom + dd
        target_id[i] = tt
    return records


def block_state_transfer_numba(
    graph: GraphData,
    weight_flat: np.ndarray,
    slope_flat: np.ndarray,
    cell_area: float,
    target: np.ndarray,
    target_label: np.ndarray,
    block_size: int,
    epsilon: float,
    mask_target: bool,
) -> tuple[ICState, dict[str, int | float]]:
    n = graph.receiver.size
    bid = derive_block_ids(graph.nrows, graph.ncols, block_size)
    cross = cross_block_edges(graph, block_size)

    area = np.zeros(n, dtype=np.float64)
    q_weight = np.zeros(n, dtype=np.float64)
    q_slope = np.zeros(n, dtype=np.float64)
    area[graph.valid_flat] = cell_area
    q_weight[graph.valid_flat] = weight_flat[graph.valid_flat] * cell_area
    q_slope[graph.valid_flat] = slope_flat[graph.valid_flat] * cell_area
    inb_a = np.zeros(n, dtype=np.float64)
    inb_w = np.zeros(n, dtype=np.float64)
    inb_s = np.zeros(n, dtype=np.float64)

    t0 = time.perf_counter()
    _forward(graph.order, graph.receiver, graph.valid_flat, bid, cell_area,
             inb_a, inb_w, inb_s, area, q_weight, q_slope)
    forward_seconds = time.perf_counter() - t0

    d_down = np.full(n, np.inf, dtype=np.float64)
    target_id = np.zeros(n, dtype=np.int32)
    d_down[target] = 0.0
    target_id[target] = target_label[target]

    t0 = time.perf_counter()
    reverse_records = int(_reverse(graph.order, graph.receiver, graph.valid_flat, bid,
                                   target, weight_flat, slope_flat, graph.link_distance,
                                   epsilon, d_down, target_id))
    reverse_seconds = time.perf_counter() - t0

    d_up, ic = synthesize_ic(area, q_weight, q_slope, d_down, graph.valid_flat, target,
                             epsilon, mask_target=mask_target)
    state = ICState(area=area, q_weight=q_weight, q_slope=q_slope, d_up=d_up,
                    d_down=d_down, ic=ic, target_id=target_id,
                    reachable=np.isfinite(d_down) & graph.valid_flat)

    cross_count = int(np.count_nonzero(cross))
    recv = graph.receiver[np.flatnonzero(cross)]
    rr = graph.receiver
    rev_mask = graph.valid_flat & (~target) & (rr >= 0) & np.isfinite(d_down) & (bid != bid[np.maximum(rr, 0)])
    report = {
        "cross_block_edges": cross_count,
        "up_boundary_state_records": cross_count,
        "up_boundary_receiving_pixels": int(np.unique(recv).size),
        "down_boundary_state_records": reverse_records,
        "down_boundary_receiving_pixels": int(np.count_nonzero(rev_mask)),
        "estimated_up_state_bytes": cross_count * 40,
        "estimated_down_state_bytes": reverse_records * 24,
        "forward_seconds": forward_seconds,
        "reverse_seconds": reverse_seconds,
        "state_seconds": forward_seconds + reverse_seconds,
    }
    return state, report
