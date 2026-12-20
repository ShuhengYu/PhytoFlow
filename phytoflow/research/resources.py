"""Best-effort host capacity and transparent planning for single-block WGCNA."""
from __future__ import annotations

import shutil

from .compute_node import MIB, capacity, memory


def snapshot(data_dir):
    return dict(capacity(data_dir, memory), hmmsearch=bool(shutil.which("hmmsearch")))


def fit_budget(meta, input_bytes, host):
    """Planning figures, not calibrated peak RSS. Do not downsample the experiment."""
    n = min(meta["settings"]["max_genes"], meta["genes"])
    samples, rows = meta["samples"], meta["genes"]
    pairs = n * (n - 1) // 2
    matrix = 8 * n * n
    # One possible all-retained fit. At the tree stage both TOM and 1 - TOM coexist.
    two_matrices = 2 * matrix
    # Count 6 copies of the input matrix, 10 working matrices, 72 bytes per
    # potential edge (indices, weights and sort buffers), and 1 GiB for R.
    memory_plan = 1024 * MIB + 48 * rows * samples + 10 * matrix + 72 * pairs
    disk_plan = 128 * MIB + 3 * input_bytes + rows * 240 + meta["settings"]["edge_limit"] * 400
    ram, disk = host["available"], host["disk"]
    cap_at_headroom = None
    if ram is not None:
        # A planning aid only. Never substitute this value into a fit request.
        minimum = max(50, 2 * meta["settings"].get("min_size", 5))
        fixed = memory_plan - 10 * matrix - 72 * pairs
        cap_at_headroom = next((k for k in range(n, minimum-1, -1)
                                if fixed + 80*k*k + 36*k*(k-1) <= .75 * ram), 0)
    issues = []
    if host.get("issue"):
        issues.append(host["issue"])
    if host.get("writable") is False:
        issues.append("read_only")
    if disk is not None and disk < input_bytes:
        issues.append("disk_short")
    warnings = []
    if ram is None or disk is None or host.get("writable") is None:
        warnings.append("unknown_capacity")
    if ram is not None and memory_plan > ram * 0.75:
        warnings.append("ram_pressure")
    if disk is not None and disk_plan > disk * 0.85:
        warnings.append("disk_pressure")
    return dict(genes=rows, samples=samples, cap=n, pairs=pairs, one_matrix=matrix,
                cap_at_headroom=cap_at_headroom,
                two_matrices=two_matrices, input_bytes=input_bytes, ram_plan=memory_plan,
                disk_plan=disk_plan, errors=issues, warnings=warnings,
                verdict="unavailable" if issues else "review" if warnings else "ready")
