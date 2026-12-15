"""Small, self-contained checks of independent Duration verification."""

import math
from pathlib import Path

import mamut_routing_lib
import pytest
from mamut_routing_lib.td import (
    BenchmarkInstanceTDVRP,
    BenchmarkInstanceTDVRPTW,
    InstanceATFs,
    LoadedTDInstance,
    NDCPWLF,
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
