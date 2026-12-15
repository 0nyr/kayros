"""Small, self-contained checks of independent Duration verification."""

import math
import sys
from itertools import permutations
from pathlib import Path

import mamut_routing_lib
import pytest
from mamut_routing_lib.models import BenchmarkSolution
from mamut_routing_lib.td import (
    BenchmarkInstanceTDVRP,
    BenchmarkInstanceTDVRPTW,
    InstanceATFs,
    LoadedTDInstance,
    NDCPWLF,
    check_td_solution,
)

from kayros.lera.verification import _partition, verify_duration


def _instance(*, windows=False, fleet=None, capacity=2, n=2):
    cls = BenchmarkInstanceTDVRPTW if windows else BenchmarkInstanceTDVRP
    instance = cls(
        instance_name="tiny",
        benchmark_name="Rifki2020",
        instance_origin="Rifki2020",
        num_customers=n,
        num_vehicles=fleet,
        vehicle_capacity=capacity,
        coordinates=[(i, 0) for i in range(n + 1)],
        demands=[0] + [1] * n,
        service_times=[0] * (n + 1),
        horizon=(0, 20),
        td={"model": "atf-ndcpwlf", "atf_path": "tiny.atf.json"},
        **({"time_windows": [(0, 20)] * (n + 1)} if windows else {}),
    )
    arcs = {
        (i, j): NDCPWLF([0.0, 20.0], [1.0, 21.0])
        for i in range(n + 1)
        for j in range(n + 1)
        if i != j
    }
    atfs = InstanceATFs("tiny", "Rifki2020", (0.0, 20.0), n, arcs)
    return LoadedTDInstance(instance, atfs, Path("tiny.vrp.json"), None)


def _result(value=3.0, paths=((0, 1, 2, 3),)):
    return {
        "value": value,
        "routes": [{"path": list(path)} for path in paths],
        "exact_log": {"status": "Optimum", "best_bound": 123.0},
    }


def _refused(report, reason):
    assert report["verified"] is False
    assert report["lower_bound"] is None
    assert report["reason"] == reason


@pytest.mark.parametrize("windows", [False, True])
def test_enumerates_both_orders_and_ignores_native_bound(windows):
    report = verify_duration(_instance(windows=windows), _result())
    assert report["verified"] is True
    assert report["lower_bound"] == 3.0
    assert report["nodes"] == report["feasible_routes"] == 4


def test_replays_warm_incumbent_if_search_returns_no_routes():
    result = _result(paths=())
    result["warm_start"] = {"ub": 3.0}
    assert verify_duration(_instance(), result, initial_routes=[[2, 1]])["verified"]
    _refused(verify_duration(_instance(), result), "missing_incumbent")
    _refused(verify_duration(_instance(), result, initial_routes=[[1]]), "checker_disagreement")


def test_feasible_incumbent_is_not_a_proof():
    split = _result(4.0, ((0, 1, 3), (0, 2, 3)))
    _refused(verify_duration(_instance(), split), "objective_disagreement")
    assert verify_duration(_instance(capacity=1), split)["lower_bound"] == 4.0
    _refused(verify_duration(_instance(fleet=1), split), "checker_disagreement")


def test_fleet_removes_cheaper_partition():
    loaded = _instance(fleet=1)
    for arc in [(1, 2), (2, 1)]:
        loaded.atfs.arcs[arc] = NDCPWLF([0.0, 20.0], [5.0, 25.0])
    assert verify_duration(loaded, _result(7.0))["lower_bound"] == 7.0


def test_depot_return_after_horizon_is_legal_only_without_windows():
    for windows in (False, True):
        loaded = _instance(windows=windows, n=1)
        loaded.atfs.arcs[1, 0] = NDCPWLF([0.0, 20.0], [20.0, 40.0])
        report = verify_duration(loaded, _result(21.0, ((0, 1, 2),)))
        if windows:
            _refused(report, "checker_disagreement")
        else:
            assert report["lower_bound"] == 21.0


def test_jump_uses_lower_ordinate_at_exact_departure():
    loaded = _instance(windows=True, n=1)
    loaded.instance.time_windows[1] = (1, 1)
    loaded.atfs.arcs[1, 0] = NDCPWLF([0.0, 1.0, 1.0, 20.0], [1.0, 2.0, 6.0, 25.0])
    assert verify_duration(loaded, _result(2.0, ((0, 1, 2),)))["lower_bound"] == 2.0


def test_equal_subset_costs_can_have_different_ordered_totals():
    # In binary64, (1 + 1) + big exceeds (1 + big) + 1 by two.
    big = float(2**53)
    groups = [
        {0b1001: (1.0, (1, 4))},
        {0b0010: (1.0, (2,))},
        {0b0100: (big, (3,))},
        {0b1001: (1.0, (4, 1))},
    ]
    assert _partition(groups, 3, math.inf) == (big, ((2,), (3,), (4, 1)))


@pytest.mark.parametrize(
    ("result", "reason"),
    [
        (_result(math.nextafter(3.0, math.inf)), "checker_disagreement"),
        (_result(math.nan), "missing_value"),
        (_result(paths=((0, 1, 2, 0),)), "invalid_path"),
        (_result(paths=((0, 1, 3),)), "checker_disagreement"),
        (_result(paths=((0, 1, 3), (0, 1, 2, 3))), "checker_disagreement"),
    ],
)
def test_no_certificate_on_bad_incumbent(result, reason):
    _refused(verify_duration(_instance(), result), reason)


def test_refuse_partial_enumeration():
    report = verify_duration(_instance(), _result(), node_limit=3)
    _refused(report, "node_limit")
    assert report["nodes"] == 3
    _refused(verify_duration(_instance(), _result(), time_limit_s=0), "time_limit")
    _refused(verify_duration(_instance(n=11), _result()), "customer_limit")


def test_checker_failure_on_an_alternative_route_cannot_prove_optimality():
    loaded = _instance()
    del loaded.atfs.arcs[2, 1]
    _refused(verify_duration(loaded, _result()), "verification_error")


def test_refuse_another_checker_contract(monkeypatch):
    monkeypatch.setattr(mamut_routing_lib, "__version__", "0.13.0")
    _refused(verify_duration(_instance(), _result()), "unsupported_checker")


def _direct_optimum(loaded):
    """Check all permutations and every possible placement of route breaks."""
    n = loaded.instance.num_customers
    best, witness = math.inf, None
    for order in permutations(range(1, n + 1)):
        for mask in range(1 << (n - 1)):
            routes = [[order[0]]]
            for i, customer in enumerate(order[1:]):
                if mask & (1 << i):
                    routes.append([])
                routes[-1].append(customer)
            solution = BenchmarkSolution(instance_name=loaded.instance.instance_name, routes=routes)
            checked = check_td_solution(loaded, solution)
            if checked.is_valid() and checked.routing_cost < best:
                best, witness = checked.routing_cost, routes
    assert witness is not None
    return best, witness


@pytest.mark.parametrize("windows", [False, True])
@pytest.mark.parametrize("capacity, fleet", [(2, None), (3, 2), (4, 1)])
def test_against_direct_enumeration_of_whole_solutions(windows, capacity, fleet):
    loaded = _instance(n=4, windows=windows, capacity=capacity, fleet=fleet)
    loaded.instance.service_times[2] = 1
    if windows:
        loaded.instance.time_windows[1] = (2, 4)
        loaded.instance.time_windows[4] = (6, 12)
    for i, j in loaded.atfs.arcs:
        duration = 1.0 + ((3 * i + j) % 4) / 10
        loaded.atfs.arcs[i, j] = NDCPWLF(
            [0.0, 4.0, 4.0, 20.0],
            [duration, 4 + duration, 5 + duration, 21 + duration],
        )
    optimum, witness = _direct_optimum(loaded)
    result = _result(optimum, [[0, *route, 5] for route in witness])
    report = verify_duration(loaded, result)
    assert report["verified"] is True
    assert report["lower_bound"] == optimum


@pytest.mark.skipif(sys.platform != "linux", reason="The memory watermark reads /proc")
def test_verification_memory_watermark():
    _refused(verify_duration(_instance(), _result(), memory_limit_mb=1), "memory_limit")
    assert verify_duration(_instance(), _result(), memory_limit_mb=0)["verified"]


def test_allocation_failure_after_complete_route_enumeration(monkeypatch):
    from kayros.lera import verification

    def exhausted(*args, **kwargs):
        raise MemoryError

    monkeypatch.setattr(verification, "_partition", exhausted)
    report = verify_duration(_instance(), _result())
    assert report["feasible_routes"] == 4
    assert report["verified"] is False
    assert report["lower_bound"] is None
    assert report["reason"] == "verification_error"
    assert report["error"] == "MemoryError"


@pytest.mark.parametrize("override", [{"objective": "FleetCostDuration"}, {"instance_name": "other"}])
def test_verify_rejects_mismatched_context(override):
    _refused(verify_duration(_instance(), _result() | override), "context_mismatch")
