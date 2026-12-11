"""Private interface to the vendored Duration BPC and its native diagnostic records."""

from __future__ import annotations

import json
from decimal import Decimal
from typing import Any, Callable

from mamut_routing_lib.td import LoadedTDInstance


_AUTO_MEMORY_FRACTION = 0.8  # fraction of available memory the auto guard may use


def _read_meminfo_kb(field: str) -> int | None:
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith(field + ":"):
                    return int(line.split()[1])
    except OSError:
        return None
    return None


def _read_own_rss_bytes() -> int | None:
    try:
        import os
        with open("/proc/self/statm") as f:
            resident_pages = int(f.read().split()[1])
        return resident_pages * os.sysconf("SC_PAGE_SIZE")
    except (OSError, IndexError, ValueError):
        return None


def _read_cgroup_limit_bytes() -> int | None:
    """Effective cgroup memory limit (v2 then v1), None when unlimited/unknown."""
    for path in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        try:
            with open(path) as f:
                raw = f.read().strip()
        except OSError:
            continue
        if raw == "max":
            return None
        try:
            value = int(raw)
        except ValueError:
            continue
        # cgroup v1 reports a huge sentinel (~PAGE_COUNTER_MAX) when unlimited.
        if 0 < value < 1 << 60:
            return value
    return None


def _auto_memory_limit_mb() -> float:
    """Resolve the default RSS watermark for the native memory guard.

    Rule: own current RSS + a fraction of the memory available right now,
    capped by the cgroup limit when one is set. On a quiet dedicated machine
    this approximates ~80% of RAM; on a shared node it never claims more than
    what is actually free at solve start. Returns 0.0 (guard disabled) when
    the /proc interface is unavailable (non-Linux); never a false verdict.
    """
    own_rss = _read_own_rss_bytes()
    available_kb = _read_meminfo_kb("MemAvailable")
    if own_rss is None or available_kb is None:
        return 0.0
    limit = own_rss + _AUTO_MEMORY_FRACTION * available_kb * 1024
    cgroup = _read_cgroup_limit_bytes()
    if cgroup is not None:
        limit = min(limit, _AUTO_MEMORY_FRACTION * cgroup)
    return limit / 1048576.0


def _atf_to_travel_time_pieces(xs, ys) -> list[list[list[float]]]:
    """ATF breakpoints -> Lera PWL travel-time pieces tau(t) = f(t) - t.

    Each piece is ``[[x1, y1], [x2, y2]]`` (goc ``LinearFunction`` JSON).
    Duplicate abscissae encode value jumps as zero-width vertical pieces. Step-carrying instances keep these jumps through preprocessing. The reverse labeling of jump-free instances separately normalizes departure-choice verticals. See item 9 in cpp/lera/NOTICE.md.
    """
    xs = [float(x) for x in xs]
    ys = [float(y) for y in ys]
    return [
        [[xs[k], ys[k] - xs[k]], [xs[k + 1], ys[k + 1] - xs[k + 1]]]
        for k in range(len(xs) - 1)
    ]


def _has_stepwise_atfs(loaded: LoadedTDInstance) -> bool:
    """True iff any arc ATF carries a value jump (duplicate-x breakpoints)."""
    return any(
        f.xs[k + 1] == f.xs[k]
        for f in loaded.atfs.arcs.values()
        for k in range(len(f.xs) - 1)
    )


def _fleet_limit(instance: Any) -> int:
    """The fleet limit K for the bridge, -1 when the instance has none (num_vehicles None).

    K = 0 passes through, so that the exact layer refuses it with its own message instead of reading it as no limit.
    """
    fleet = getattr(instance, "num_vehicles", None)
    if fleet is None:
        return -1
    if fleet < 0:
        raise ValueError(f"num_vehicles is {Decimal(int(fleet))}, outside the supported range of positive integers")
    return int(fleet)


def to_lera_payload(loaded: LoadedTDInstance) -> dict[str, Any]:
    """Build the normalized instance JSON consumed by the ``_lera`` bridge."""
    instance = loaded.instance
    atfs = loaded.atfs
    n = instance.num_customers
    fleet = _fleet_limit(instance)
    nv = n + 2  # 0 = start depot, 1..n = customers, n+1 = end depot (copy of 0)

    # TDVRP instances carry no time windows: trivial-TW encoding maps
    # every vertex to the full horizon; Lera's own preprocessing then tightens
    # (earliest arrivals / latest feasible departures) to recover pruning.
    # Checker TDVRP semantics: only DEPARTURES must lie in the ATF domains
    # (the horizon); the return arrival at the depot is unbounded ("the route
    # ends upon arrival"), so the end-depot window and Lera's planning horizon
    # must extend to the maximum ATF image, not stop at h1 — capping at h1
    # shrinks the feasible set and produced provably-wrong "optima" on the
    # short-horizon R1xx TDVRP twins.
    tws = getattr(instance, "time_windows", None)
    horizon = [float(atfs.horizon[0]), float(atfs.horizon[1])]
    if tws is None:
        h0, h1 = horizon
        t_ext = max(h1, max(max(f.ys) for f in atfs.arcs.values()))
        time_windows = [[h0, h1] for _ in range(n + 1)]
        time_windows.append([h0, t_ext])  # end depot: arrival may exceed h1
        horizon = [h0, t_ext]
    else:
        time_windows = [[float(earliest), float(latest)] for earliest, latest in tws]
        time_windows.append(list(time_windows[0]))  # end depot mirrors the depot

    demands = [int(q) for q in instance.demands] + [0]
    service_times = [float(s) for s in instance.service_times] + [0.0]

    arcs = [[0] * nv for _ in range(nv)]
    travel_times: list[list[Any]] = [[[] for _ in range(nv)] for _ in range(nv)]
    for (i, j), f in atfs.arcs.items():
        pieces = _atf_to_travel_time_pieces(f.xs, f.ys)
        if j == 0:
            i2, j2 = i, n + 1  # arcs into the depot go to the end-depot copy
        else:
            i2, j2 = i, j
        arcs[i2][j2] = 1
        travel_times[i2][j2] = pieces

    # Raw MAMUT data for the bridge's exact evaluation of the master columns.
    # Lera's preprocessing mutates travel_times/time_windows in place and
    # the tau pieces store y-x (whose re-addition is not bit-exact), so the
    # exact evaluation gets the untouched ATF breakpoints verbatim.
    mamut_raw = {
        "num_customers": n,
        # Large JSON numbers can become binary64 before the bridge reads them.
        "num_vehicles": str(Decimal(fleet)) if fleet > 2**63 - 1 else fleet,
        "vehicle_capacity": int(instance.vehicle_capacity),
        "horizon": [float(atfs.horizon[0]), float(atfs.horizon[1])],
        "has_time_windows": tws is not None,
        "demands": [int(q) for q in instance.demands],
        "service_times": [float(s) for s in instance.service_times],
        "tw_earliest": [float(e) for e, _ in tws] if tws is not None else [],
        "tw_latest": [float(l) for _, l in tws] if tws is not None else [],
        "atfs": [
            [int(i), int(j), [float(x) for x in f.xs], [float(y) for y in f.ys]]
            for (i, j), f in atfs.arcs.items()
        ],
    }

    return {
        "problem_type": "TDVRPTW" if tws is not None else "TDVRP",
        "mamut_raw": mamut_raw,
        "benchmark_basename": "MAMUT-TD",
        "instance_basename": getattr(instance, "name", "mamut-td-instance"),
        "nb_vertices": nv,
        "start_depot": 0,
        "end_depot": n + 1,
        "nb_vehicles": min(n, fleet),
        "vehicle_capacity": int(instance.vehicle_capacity),
        "horizon": horizon,
        "time_windows": time_windows,
        "demands": demands,
        "service_times": service_times,
        "arc_count": sum(map(sum, arcs)),
        "arcs": arcs,
        "travel_times": travel_times,
    }


def solve_duration(
    loaded: LoadedTDInstance,
    *,
    time_limit: float = 7200.0,
    cut_limit: int = 100,
    node_limit: int | None = None,
    solution_limit: int = 3000,
    on_incumbent: Callable[[dict[str, Any]], None] | None = None,
    on_event: Callable[[dict[str, Any]], None] | None = None,
    initial_routes: list[list[int]] | None = None,
    memory_limit_mb: float | None = None,
    verify_final_mask: int = 0,
    exact_forward_cap: float = 2400.0,
    exact_short_cap_ratio: float = 0.125,
) -> dict[str, Any]:
    """Return the bridge's search record, using its native vertex numbering.

    The status Optimum of exact_log means that the ledger of the exact layer is certified (block "ledger", whose "record" the verifier replays). The floating-point bounds and the pricing counters are diagnostic. The public API (kayros.exact.solve_exact) checks the incumbents under the family profile and gates the claim against the library checker.
    """
    try:
        from kayros import _lera
    except ImportError as exc:  # pragma: no cover - build-dependent
        raise ImportError(
            "kayros._lera is not available in this build. The exact BPC "
            "component requires a source build with -DKAYROS_WITH_LERA=ON "
            "(HiGHS backend by default; see cpp/lera/NOTICE.md)."
        ) from exc

    stepwise = _has_stepwise_atfs(loaded)
    payload = to_lera_payload(loaded)
    kwargs: dict[str, Any] = {
        "time_limit": time_limit,
        "cut_limit": cut_limit,
        "solution_limit": solution_limit,
        "stepwise": stepwise,
        "verify_final_mask": verify_final_mask,
        "exact_forward_cap": float(exact_forward_cap),
        "exact_short_cap_ratio": float(exact_short_cap_ratio),
        "memory_limit_mb": (
            _auto_memory_limit_mb() if memory_limit_mb is None else float(memory_limit_mb)
        ),
    }
    if node_limit is not None:
        kwargs["node_limit"] = node_limit
    if on_incumbent is not None:
        def _hook(incumbent_json: str) -> None:
            on_incumbent(json.loads(incumbent_json))

        kwargs["on_incumbent"] = _hook
    if on_event is not None:
        kwargs["on_event"] = lambda payload: on_event(json.loads(payload))
    if initial_routes is not None:
        kwargs["initial_routes"] = [[int(c) for c in route] for route in initial_routes]
    result = json.loads(_lera.solve_exact_json(json.dumps(payload), **kwargs))
    result["stepwise_atfs"] = stepwise
    return result


def routes_to_mamut(routes: list[dict[str, Any]], num_customers: int) -> list[list[int]]:
    """Map Lera route paths back to MAMUT vertex numbering (end depot -> 0)."""
    end_depot = num_customers + 1
    return [[0 if v == end_depot else int(v) for v in route["path"]] for route in routes]
