"""Independent Duration verification for small instances under mamut-routing-lib 0.11.0.

The verifier uses the checker's original arrival functions. It shares no pricing,
dominance or LP machinery with the search. A verified bound applies to the whole
integer problem only. It says nothing about a particular node or relaxation.
"""

from __future__ import annotations

import math
import time
from typing import Any

import mamut_routing_lib
from mamut_routing_lib.models import BenchmarkSolution
from mamut_routing_lib.td import (
    BenchmarkInstanceTDVRP,
    BenchmarkInstanceTDVRPTW,
    LoadedTDInstance,
    NDCPWLF,
    check_td_solution,
    make_service_theta,
    make_theta,
)

_MAX_CUSTOMERS = 10
_Path = tuple[int, ...]
_Partition = tuple[_Path, ...]


class _Unverified(Exception):
    """Stop without publishing a bound."""


def _check_time(deadline: float) -> None:
    if time.monotonic() >= deadline:
        raise _Unverified("time_limit")


def _enumerate_routes(
    loaded: LoadedTDInstance, report: dict[str, Any], deadline: float, node_limit: int
) -> list[dict[int, tuple[float, _Path]]]:
    """Reuse the checker's ready-time function for each elementary prefix."""
    inst = loaded.instance
    arcs = loaded.atfs.arcs
    customers = range(1, inst.num_customers + 1)
    lo, hi = loaded.atfs.horizon
    return_window = None
    windows = {}
    if isinstance(inst, BenchmarkInstanceTDVRPTW):
        depot_lo, depot_hi = map(float, inst.time_windows[0])
        lo, hi = max(lo, depot_lo), min(hi, depot_hi)
        return_window = NDCPWLF.identity(0.0, depot_hi)
        for v in customers:
            start, end = inst.time_windows[v]
            windows[v] = make_theta(float(start), float(end), float(inst.service_times[v]))

    # Keep a separate group for every possible first customer. Changing the
    # first customer can change the rounding order of the final sum.
    groups: list[dict[int, tuple[float, _Path]]] = [{} for _ in customers]

    def visit(ready: NDCPWLF, last: int, path: _Path, mask: int, load: int) -> None:
        for v in customers:
            bit = 1 << (v - 1)
            if mask & bit:
                continue
            next_load = load + inst.demands[v]
            if next_load > inst.vehicle_capacity:
                continue
            _check_time(deadline)
            if report["nodes"] >= node_limit:
                raise _Unverified("node_limit")
            report["nodes"] += 1
            arrival = arcs[last, v].compose(ready)
            if arrival.is_empty():
                continue
            service = windows[v] if windows else make_service_theta(
                arrival.max_image, float(inst.service_times[v])
            )
            after = service.compose(arrival)
            if after.is_empty():
                continue
            route = path + (v,)
            subset = mask | bit
            back = arcs[v, 0].compose(after)
            if return_window is not None and not back.is_empty():
                back = return_window.compose(back)
            if not back.is_empty():
                cost = back.min_shifted_image()[0]
                if not math.isfinite(cost):
                    raise _Unverified("nonfinite_cost")
                report["feasible_routes"] += 1
                group = groups[route[0] - 1]
                if subset not in group or cost < group[subset][0]:
                    group[subset] = (cost, route)
            # Failure to return directly does not rule out an extension.
            visit(after, v, route, subset, next_load)

    visit(NDCPWLF.identity(lo, hi), 0, (), 0, 0)
    return groups


def _partition(
    groups: list[dict[int, tuple[float, _Path]]], fleet: int, deadline: float
) -> tuple[float, _Partition]:
    """Minimize the ordered binary64 sum, including the declared fleet limit.

    At each first customer, take zero or one route from its group. Equal
    coverage and vehicle count leave the same possible continuations. Adding
    the same finite cost is monotone, so the smaller partial total suffices.
    """
    states: dict[tuple[int, int], tuple[float, _Partition]] = {(0, 0): (0.0, ())}
    for i, group in enumerate(groups):
        following = states.copy()
        for (covered, used), (total, routes) in states.items():
            _check_time(deadline)
            if used >= fleet or covered & (1 << i):
                continue
            for subset, (cost, route) in group.items():
                if covered & subset:
                    continue
                value = total + cost
                if not math.isfinite(value):
                    raise _Unverified("nonfinite_cost")
                key = (covered | subset, used + 1)
                if key not in following or value < following[key][0]:
                    following[key] = (value, routes + (route,))
        states = following
    full = (1 << len(groups)) - 1
    best = min((pair for (mask, _), pair in states.items() if mask == full), default=None)
    if best is None:
        raise _Unverified("no_partition")
    return best


def _incumbent(
    result: dict[str, Any], initial_routes: list[list[int]] | None, n: int
) -> list[list[int]]:
    records = result.get("routes")
    if records == [] and initial_routes and "ub" in (result.get("warm_start") or {}):
        routes = initial_routes
    elif isinstance(records, list) and records:
        routes = []
        for record in records:
            path = record["path"]
            if not isinstance(path, list) or len(path) < 3 or path[0] != 0 or path[-1] != n + 1:
                raise _Unverified("invalid_path")
            routes.append(path[1:-1])
    else:
        raise _Unverified("missing_incumbent")
    if any(type(v) is not int for route in routes for v in route):
        raise _Unverified("invalid_path")
    return routes


def _replay(loaded: LoadedTDInstance, routes: list[list[int]], value: float) -> None:
    solution = BenchmarkSolution(instance_name=loaded.instance.instance_name, routes=routes, cost=value)
    checked = check_td_solution(loaded, solution)
    if not checked.is_valid() or checked.routing_cost != value:
        raise _Unverified("checker_disagreement")


def verify_duration(
    loaded: LoadedTDInstance,
    result: dict[str, Any],
    *,
    initial_routes: list[list[int]] | None = None,
    time_limit_s: float = 60.0,
    node_limit: int = 30_000_000,
) -> dict[str, Any]:
    """Verify a global optimum by exhaustive enumeration and ordered partitioning.

    The time budget is separate from the solver's and checked between checker
    operations. The node budget counts capacity-feasible prefix extensions.
    No unverified outcome supplies a lower bound. Native status, counters and
    floating-point bounds are never inputs to the proof.
    """
    report: dict[str, Any] = {
        "method": "exhaustive-duration-dp",
        "checker_version": mamut_routing_lib.__version__,
        "verified": False,
        "lower_bound": None,
        "nodes": 0,
        "feasible_routes": 0,
    }
    try:
        if report["checker_version"] != "0.11.0":
            raise _Unverified("unsupported_checker")
        if not math.isfinite(time_limit_s) or type(node_limit) is not int or node_limit < 0:
            raise _Unverified("invalid_budget")
        deadline = time.monotonic() + time_limit_s
        _check_time(deadline)
        inst = loaded.instance
        if not isinstance(inst, (BenchmarkInstanceTDVRP, BenchmarkInstanceTDVRPTW)) or inst.depot != 0:
            raise _Unverified("unsupported_instance")
        n = inst.num_customers
        if not 1 <= n <= _MAX_CUSTOMERS:
            raise _Unverified("customer_limit")
        value = result.get("value")
        if type(value) not in (int, float) or not math.isfinite(value):
            raise _Unverified("missing_value")
        routes = _incumbent(result, initial_routes, n)
        _replay(loaded, routes, value)
        groups = _enumerate_routes(loaded, report, deadline, node_limit)
        fleet = inst.num_vehicles if inst.num_vehicles is not None else n
        optimum, witness = _partition(groups, fleet, deadline)
        _replay(loaded, [list(path) for path in witness], optimum)
        _check_time(deadline)
        if value != optimum:
            raise _Unverified("objective_disagreement")
        report.update(verified=True, lower_bound=optimum, reason="verified")
    except _Unverified as exc:
        report["reason"] = str(exc)
    except Exception as exc:
        # Keep the search result usable if the checker or enumeration fails.
        report.update(reason="verification_error", error=type(exc).__name__)
    return report
