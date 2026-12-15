"""Inject native responses to test what crosses the public Duration interface."""

import json
import math

import mamut_routing_lib
import pytest
from mamut_routing_lib.td import NDCPWLF

from kayros import _lera
from kayros.lera import optimality_metadata, solve_duration, verification
from test_lera_verification import _instance, _refused, _result


def _native(monkeypatch, response):
    def solve(payload, **kwargs):
        for stream, hook in (("incumbents", "on_incumbent"), ("bound_events", "on_event")):
            if hook in kwargs:
                for row in response.get(stream, []):
                    kwargs[hook](json.dumps(row))
        return json.dumps(response)

    monkeypatch.setattr(_lera, "solve_duration_json", solve)


def _uncertified(result, reason, status="feasible"):
    assert result["status"] == status
    _refused(result["verification"], reason)
    assert result.get("lower_bound") is None
    assert result.get("gap") is None
    assert optimality_metadata(result) is None


def test_native_objective_and_bounds_have_no_authority(monkeypatch):
    native = _result() | {"lower_bound": 123.0, "gap": 0.0}
    native["exact_log"]["gap"] = 0.0
    _native(monkeypatch, native)
    result = solve_duration(_instance(), verification_time_limit_s=0)
    _uncertified(result, "time_limit")
    assert result["value"] == 3.0
    log = result["exact_log"]
    assert log["diagnostic_only"] is True
    assert log["search_best_bound"] == 123.0
    assert "best_bound" not in log and "gap" not in log

    verified = solve_duration(_instance())
    assert verified["status"] == "optimal"
    assert verified["lower_bound"] == optimality_metadata(verified)["dual_bound"] == 3.0


@pytest.mark.parametrize("status", ["TimeLimitReached", "MemoryLimitReached"])
def test_cut_short_search_retains_only_a_checked_seed(monkeypatch, status):
    _native(monkeypatch, {"exact_log": {"status": status, "best_bound": 3.0}})
    result = solve_duration(_instance(), initial_routes=[[2, 1]])
    _uncertified(result, "search_incomplete")
    assert result["value"] == 3.0
    assert result["routes"][0]["path"] == [0, 2, 1, 3]
    empty = solve_duration(_instance())
    _uncertified(empty, "search_incomplete", "no_incumbent")
    assert empty["routes"] == [] and empty["value"] is None


@pytest.mark.parametrize("seed", [[[1]], [[1, 1, 2]], [[1], [2]], [[0, 1, 2]], [[1, 3]], [[True, 2]]])
def test_invalid_seed_cannot_reach_native_solver(monkeypatch, seed):
    def unexpected(*args, **kwargs):
        pytest.fail("native search called on an invalid seed")

    monkeypatch.setattr(_lera, "solve_duration_json", unexpected)
    with pytest.raises(ValueError, match="initial_routes"):
        solve_duration(_instance(fleet=1), initial_routes=seed)


def test_native_warm_start_without_routes_keeps_a_verifiable_witness(monkeypatch):
    _native(monkeypatch, _result(paths=()) | {"warm_start": {"ub": 3.0}})
    seed = [[2, 1]]
    result = solve_duration(_instance(), initial_routes=seed)
    seed[0].clear()
    assert result["status"] == "optimal"
    assert result["routes"][0]["path"] == [0, 2, 1, 3]
    assert optimality_metadata(result)["proven_optimum"] == 3.0


def test_native_claim_above_true_optimum_is_only_feasible(monkeypatch):
    _native(monkeypatch, _result(4.0, [(0, 1, 3), (0, 2, 3)]))
    result = solve_duration(_instance())
    _uncertified(result, "objective_disagreement")
    assert result["value"] == 4.0


def test_discrepant_native_cost_is_replaced_and_reported(monkeypatch):
    _native(monkeypatch, _result(math.nextafter(3.0, 0.0)))
    result = solve_duration(_instance())
    _uncertified(result, "checker_disagreement")
    assert result["value"] == 3.0


def test_large_instance_invalid_final_route_has_no_incumbent(monkeypatch):
    _native(monkeypatch, _result(paths=[(0, 1, 12)]))
    result = solve_duration(_instance(n=11))
    _uncertified(result, "invalid_incumbent", "no_incumbent")
    assert result["value"] is None and result["routes"] == []


def test_callbacks_reprice_routes_and_never_advertise_a_bound(monkeypatch):
    invalid = {"time": 0.1, "origin": "first", "value": 2.0, "routes": [{"path": [0, 1, 3]}]}
    valid = {"time": 0.2, "origin": "next", "value": 1.0, "routes": [{"path": [0, 1, 2, 3]}]}
    event = {"event": "search_closed", "certified": True, "global_lb": 42.0}
    native = _result(paths=[(0, 1, 3)]) | {"incumbents": [invalid, valid], "bound_events": [event]}
    _native(monkeypatch, native)
    incumbents, events = [], []
    result = solve_duration(_instance(), on_incumbent=incumbents.append, on_event=events.append)
    _uncertified(result, "invalid_incumbent")
    assert result["value"] == 3.0
    assert result["incumbents"] == incumbents
    assert len(incumbents) == 1
    assert incumbents[0]["origin"] == "next" and incumbents[0]["value"] == 3.0
    assert incumbents[0]["routes"][0]["duration"] == 3.0
    assert result["bound_events"] == events
    assert events[0]["certified"] is False and events[0]["global_lb"] is None
    assert events[0]["search_global_lb"] == 42.0


def test_callback_exception_propagates(monkeypatch):
    def stop(record):
        raise RuntimeError("interrupted")

    _native(monkeypatch, _result() | {"incumbents": [_result()]})
    with pytest.raises(RuntimeError, match="interrupted"):
        solve_duration(_instance(), on_incumbent=stop)


def test_mutating_an_unused_arc_during_search_blocks_certification(monkeypatch):
    loaded = _instance()

    def change_input(record):
        loaded.atfs.arcs[2, 1] = NDCPWLF([0.0, 20.0], [0.5, 20.5])

    _native(monkeypatch, _result() | {"incumbents": [_result()]})
    _uncertified(solve_duration(loaded, on_incumbent=change_input), "binding_mismatch")


def test_verification_of_another_solution_is_rejected(monkeypatch):
    loaded = _instance()
    proof = verification.verify_duration(loaded, _result(paths=[(0, 2, 1, 3)]))
    assert proof["verified"] is True
    monkeypatch.setattr(verification, "verify_duration", lambda *args, **kwargs: proof)
    _native(monkeypatch, _result())
    _uncertified(solve_duration(loaded), "binding_mismatch")


@pytest.mark.parametrize("field", ["route", "value", "objective", "input", "checker", "binding", "bound"])
def test_stale_or_reconstructed_result_cannot_be_stamped(monkeypatch, field):
    loaded = _instance()
    _native(monkeypatch, _result())
    result = solve_duration(loaded)
    assert optimality_metadata(result) is not None
    assert optimality_metadata(json.loads(json.dumps(result))) is None
    if field == "route":
        result["routes"][0]["path"][1:3] = [2, 1]
    elif field == "value":
        result["value"] = math.nextafter(3.0, math.inf)
    elif field == "objective":
        result["objective"] = "FleetCostDuration"
    elif field == "input":
        loaded.atfs.arcs[2, 1] = NDCPWLF([0.0, 20.0], [0.5, 20.5])
    elif field == "checker":
        monkeypatch.setattr(mamut_routing_lib, "__version__", "0.13.0")
    elif field == "binding":
        result["verification"]["binding"] = "0" * 64
    elif field == "bound":
        result["lower_bound"] = 123.0
    assert optimality_metadata(result) is None


def _legacy_checker_value(result):
    # The 1.x recertification worker used the legacy token as its only gate.
    status = (result.get("exact_log") or {}).get("status")
    return result["value"] if status == "Optimum" else None


@pytest.mark.parametrize("disabled, mismatch", [(True, False), (False, True), (False, False)])
def test_legacy_client_only_accepts_verified_result(monkeypatch, disabled, mismatch):
    native = _result(4.0, [(0, 1, 3), (0, 2, 3)]) if mismatch else _result()
    _native(monkeypatch, native)
    result = solve_duration(_instance(), verification_time_limit_s=0 if disabled else 60)
    assert result["exact_log"]["search_status"] == "Optimum"
    saved = json.loads(json.dumps(result))
    for record in (result, saved):
        if disabled or mismatch:
            assert record["exact_log"]["status"] == "Unverified"
            assert _legacy_checker_value(record) is None
            assert optimality_metadata(record) is None
        else:
            assert _legacy_checker_value(record) == 3.0
    assert optimality_metadata(saved) is None


@pytest.mark.parametrize("kind,name,paths,value", [
    ("TDVRP", "Rifki-17", [[7, 4, 10, 6, 1], [3, 8, 9], [2, 5]], 4039.0),
    ("TDVRPTW", "Rifki-8", [[7, 4, 3, 6], [5, 9, 10], [2, 8, 1]], 3903.0000000000073),
])
def test_checker_valid_near_ties_do_not_certify(monkeypatch, kind, name, paths, value):
    """Replay the observed incumbents regardless of the LP backend's tie breaking."""
    from conftest import benchmarks_root, require_benchmarks
    from mamut_routing_lib.td import load_td_instance

    require_benchmarks()
    path = benchmarks_root() / kind / "Rifki2020" / "n=10" / f"{name}.vrp.json"
    loaded = load_td_instance(path, verify_sha256=True)
    _native(monkeypatch, _result(value, [[0, *route, 11] for route in paths]))
    result = solve_duration(loaded, verification_time_limit_s=900)
    assert result["value"] == value
    assert result["exact_log"]["search_status"] == "Optimum"
    for record in (result, json.loads(json.dumps(result, allow_nan=False))):
        _uncertified(record, "objective_disagreement")
        assert record["exact_log"]["status"] == "Unverified"
        assert _legacy_checker_value(record) is None
