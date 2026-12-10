"""Public branch-price-and-cut result and exact-family incumbent checks."""

import copy
import os
import subprocess
import sys
from fractions import Fraction

import pytest
from mamut_routing_lib.enums import ObjectiveFunction
from mamut_routing_lib.td import compute_solution_cost, load_td_instance

from kayros import _bpc
from kayros.exact import ExactResult, solve_exact
from conftest import family_instances


def named(family, size, name):
    return [path for path in family_instances("TDVRPTW", family, [size]) if path.name == name]


C101 = named("Dabia2013", "n=25", "C101.vrp.json")
RIFKI = named("Rifki2020", "n=10", "Rifki-1.vrp.json")
RIFKI_BRANCHING = named("Rifki2020", "n=10", "Rifki-17.vrp.json")


def test_exact_backend_is_available():
    from kayros import _lera
    assert _lera.LP_BACKEND in ("HiGHS", "CPLEX")


@pytest.mark.parametrize("instance_path", C101 + RIFKI, ids=lambda p: p.stem)
def test_cold_result_and_callbacks(instance_path):
    events = []
    result = solve_exact(instance_path, verify=True, time_limit=120, on_incumbent=lambda event, routes: events.append((event, routes)))
    loaded = load_td_instance(instance_path)
    assert isinstance(result, ExactResult)
    # The ledger certified the run and the final gate passed.
    assert result.status == "optimal" and result.termination_reason == "search_closed"
    assert result.raw["exact_log"]["status"] == "Optimum" and result.raw["ledger"]["certified"]
    assert result.certified_dual_bound == result.exact_cost and result.certified_gap == 0 and result.objective == "Duration"
    assert result.certified_dual_bound_binary64 == float(result.exact_cost) and result.certificate_gate is None
    assert result.routes == result.raw["ledger"]["incumbent"]
    assert result.reported_best_bound == result.raw["exact_log"].get("best_bound")
    assert result.pricing_integrity == result.raw["pricing_integrity"]
    assert result.closure_conditions == result.raw["closure_conditions"]
    assert [r["path"] for r in result.raw["routes"]] == result.routes
    assert result.raw["stepwise_atfs"] == ("Rifki" in instance_path.name)
    assert events and result.incumbents == [event for event, _ in events]
    costs = []
    for event, routes in events:
        assert sorted(c for route in routes for c in route) == list(range(1, loaded.instance.num_customers + 1))
        value = compute_solution_cost(loaded.instance, loaded.atfs, routes, ObjectiveFunction.DURATION)
        assert event.value == float(value) and event.exact_cost == value
        costs.append(value)
    assert all(b < a for a, b in zip(costs, costs[1:]))
    assert result.routes == events[-1][1]
    assert result.cost == float(result.exact_cost) and result.exact_cost == costs[-1]
    assert (result.exact_evaluation["objective"], result.exact_evaluation["profile"]) == ("Duration", "td-binary64-exact-v1")
    # The ledger names the same profile as the library record of the incumbent.
    assert result.raw["ledger"]["profile"] == result.exact_evaluation["profile"]


@pytest.mark.parametrize("instance_path", C101, ids=["C101"])
def test_winning_warm_start_keeps_its_routes(instance_path):
    cold = solve_exact(instance_path, time_limit=120)
    events = []
    warm = solve_exact(load_td_instance(instance_path), time_limit=120, initial_routes=cold.routes,
                       on_incumbent=lambda event, routes: events.append((event, routes)))
    # The warm start is the incumbent of the ledger, whose routes the native record now returns.
    assert warm.raw["exact_log"]["status"] == "Optimum"
    assert [r["path"] for r in warm.raw["routes"]] == cold.routes
    assert warm.routes == cold.routes and warm.exact_cost == cold.exact_cost
    assert warm.incumbents[0].origin == "warm_start" and events[0][1] == cold.routes
    assert warm.status == "optimal" and warm.certified_dual_bound == cold.exact_cost


@pytest.mark.parametrize("instance_path", C101, ids=["C101"])
def test_invalid_or_depot_delimited_warm_start_does_not_start_the_solver(instance_path, monkeypatch):
    from kayros import _bpc
    monkeypatch.setattr(_bpc, "solve_duration", lambda *a, **kw: pytest.fail("invalid seed reached BPC"))
    with pytest.raises(ValueError, match="invalid initial_routes"):
        solve_exact(instance_path, initial_routes=[[1]])
    with pytest.raises(ValueError, match="invalid initial_routes"):
        solve_exact(instance_path, initial_routes=[[0, 1, 0]])
    with pytest.raises(ValueError, match="verify=True"):
        solve_exact(load_td_instance(instance_path), verify=True)


@pytest.mark.parametrize("instance_path", RIFKI, ids=["Rifki-1"])
def test_raw_closure_cannot_certify_an_invalid_incumbent(instance_path, monkeypatch):
    from kayros import _bpc
    loaded = load_td_instance(instance_path)
    bad = [{"path": [0, 1, loaded.instance.num_customers + 1]}]

    def raw(loaded, *, on_incumbent, **kwargs):
        event = {"routes": bad, "time": 1.0, "origin": "lp", "value": 1.0}
        on_incumbent(event)
        return {"routes": bad, "value": 1.0, "incumbents": [event],
                "exact_log": {"status": "Optimum", "time": 1.0, "best_bound": 1.0},
                "closure_conditions": {"all_hold": True}, "pricing_integrity": {}}

    monkeypatch.setattr(_bpc, "solve_duration", raw)
    result = solve_exact(loaded, on_incumbent=lambda *args: pytest.fail("published invalid incumbent"))
    # A native Optimum without a certified ledger is no claim.
    assert result.status == "no_incumbent" and result.termination_reason == "certificate_gate_failed"
    assert result.certificate_gate == "ledger_not_certified"
    assert result.routes == [] and not result.incumbents and result.rejected_incumbents == 1
    assert result.cost is result.exact_cost is result.certified_dual_bound is None


@pytest.mark.parametrize("instance_path", RIFKI, ids=["Rifki-1"])
def test_instance_refused_by_the_exact_layer_fails_before_the_search(instance_path):
    # A demand above the capacity passes the library checks of the instance and is refused by the constructor of the ledger, so the solve must fail there.
    loaded = load_td_instance(instance_path)
    capacity = loaded.instance.vehicle_capacity
    loaded.instance.demands[3] = capacity + 1
    events = []
    expected = (
        r"^the exact layer refuses this instance \(demand outside 0\.\.capacity\)\. "
        rf"Customer 3 has demand {capacity + 1}, outside 0 to the vehicle capacity {capacity}\. "
        r"No search was run"
    )
    with pytest.raises(ValueError, match=expected):
        solve_exact(loaded, time_limit=120, on_incumbent=lambda event, routes: events.append(event))
    assert events == []


@pytest.mark.parametrize("instance_path", RIFKI, ids=["Rifki-1"])
def test_demand_that_could_overflow_a_load_is_refused_with_its_input(instance_path):
    # The pass refuses a demand above 2^63 - 1 minus the capacity first ("demand too large"), and the message still names the customer and its demand. The library accepts only demands and capacities exact in binary64, so the demand is 2^63 - 1024, the largest such value below 2^63, and the capacity is raised to 2048 so that the sum overflows.
    loaded = load_td_instance(instance_path)
    loaded.instance.vehicle_capacity = capacity = 2048
    loaded.instance.demands[3] = demand = 2**63 - 1024
    expected = (
        r"^the exact layer refuses this instance \(demand too large\)\. "
        rf"Customer 3 has demand {demand}, outside 0 to the vehicle capacity {capacity}\. "
        r"No search was run"
    )
    with pytest.raises(ValueError, match=expected):
        solve_exact(loaded, time_limit=120)


@pytest.mark.parametrize("instance_path", RIFKI, ids=["Rifki-1"])
def test_fleet_limit_zero_is_refused_and_not_read_as_unlimited(instance_path):
    # The library accepts num_vehicles = 0. The payload passes it through, and the exact layer refuses K < 1 before the search, so 0 is never read as an unlimited fleet (-1).
    loaded = load_td_instance(instance_path)
    loaded.instance.num_vehicles = 0
    assert _bpc.to_lera_payload(loaded)["mamut_raw"]["num_vehicles"] == 0
    expected = (
        r"^the exact layer refuses this instance \(fleet limit below 1\)\. "
        r"The fleet limit K is 0, and it must be at least 1\. No search was run"
    )
    with pytest.raises(ValueError, match=expected):
        solve_exact(loaded, time_limit=120)
    loaded.instance.num_vehicles = None
    assert _bpc.to_lera_payload(loaded)["mamut_raw"]["num_vehicles"] == -1


@pytest.mark.parametrize("instance_path", RIFKI, ids=["Rifki-1"])
def test_binding_fleet_limit_ends_with_its_reason(instance_path):
    # The optimum of Rifki-1 n=10 has 3 routes. With at most 2, the root of the master (which has no fleet row) is integral with 3 routes, so it can be neither closed nor branched.
    loaded = load_td_instance(instance_path)
    loaded.instance.num_vehicles = 2
    result = solve_exact(loaded, time_limit=120)
    assert result.termination_reason == "fleet_limit" and result.certified_dual_bound is None
    assert result.status in ("feasible", "no_incumbent") and len(result.routes) <= 2
    master = result.raw["exact_master"]
    assert 0 < master["fleet_refused_candidates"] <= master["rejected_candidates"]


@pytest.mark.parametrize("instance_path", C101, ids=["C101"])
def test_memory_limit_is_independent_of_incumbent_status(instance_path):
    result = solve_exact(instance_path, time_limit=120, memory_limit_mb=1)
    assert result.termination_reason == "memory_limit"
    assert result.raw["memory"]["limit_reached"]
    assert result.certified_dual_bound is None
    if result.routes:
        assert result.status == "feasible" and isinstance(result.exact_cost, Fraction)
    else:
        assert result.status == "no_incumbent" and result.exact_cost is None


@pytest.mark.parametrize("instance_path", C101, ids=["C101"])
@pytest.mark.parametrize(("limits", "expected"), [
    ({"time_limit": 0.0}, "time_limit"),
    ({"memory_limit_mb": 1}, "memory_limit"),
])
def test_checked_warm_start_survives_limits(instance_path, limits, expected):
    seed = solve_exact(instance_path, time_limit=120)
    stopped = solve_exact(instance_path, initial_routes=seed.routes, **limits)
    assert stopped.status == "feasible" and stopped.termination_reason == expected
    assert stopped.routes == seed.routes and stopped.exact_cost == seed.exact_cost
    assert stopped.incumbents[0].origin == "warm_start"
    assert stopped.certified_dual_bound is stopped.certified_gap is None


@pytest.mark.parametrize("instance_path", C101, ids=["C101"])
def test_native_closure_with_no_routes_is_no_incumbent(instance_path, monkeypatch):
    from kayros import _bpc
    monkeypatch.setattr(_bpc, "solve_duration", lambda *args, **kwargs: {
        "routes": [], "incumbents": [], "value": 0.0,
        "exact_log": {"status": "Optimum", "best_bound": 0.0, "time": 0.1},
        "closure_conditions": {"all_hold": True}, "pricing_integrity": {},
    })
    result = solve_exact(instance_path)
    assert result.status == "no_incumbent" and result.termination_reason == "certificate_gate_failed"
    assert result.routes == [] and result.incumbents == []
    assert result.cost is result.exact_cost is result.certified_dual_bound is result.certified_gap is None
    assert result.reported_best_bound == 0.0 and result.closure_conditions["all_hold"]


@pytest.mark.parametrize("instance_path", C101, ids=["C101"])
def test_unresolved_lp_keeps_checked_warm_start_without_claim(instance_path, monkeypatch):
    seed = solve_exact(instance_path, time_limit=120)
    from kayros import _bpc
    monkeypatch.setattr(_bpc, "solve_duration", lambda *args, **kwargs: {
        "routes": [], "incumbents": [], "value": 0.0,
        "exact_log": {"status": "Unresolved", "time": 0.1},
        "closure_conditions": {"all_hold": False}, "pricing_integrity": {},
    })
    result = solve_exact(instance_path, initial_routes=seed.routes)
    assert result.status == "feasible" and result.termination_reason == "lp_unresolved"
    assert result.routes == seed.routes and result.exact_cost == seed.exact_cost
    assert result.reported_best_bound is None and result.certified_dual_bound is None


@pytest.mark.parametrize("instance_path", RIFKI, ids=["Rifki-1"])
def test_ledger_record_sidecar_and_header_check(instance_path, tmp_path):
    from kayros.exact import _header_mismatch
    loaded = load_td_instance(instance_path)
    path = tmp_path / "rifki.record"
    result = solve_exact(loaded, time_limit=120, record_path=path)
    assert result.status == "optimal" and result.record_path == str(path)
    record = path.read_text()
    assert record == result.raw["ledger"]["record"] and record.startswith("kayros-ledger-record 1\n")
    assert _header_mismatch(record, loaded) is None
    lines = record.split("\n")
    capacity = next(k for k, line in enumerate(lines) if line.startswith("capacity "))
    wrong = list(lines)
    wrong[capacity] = "capacity " + str(int(lines[capacity].split()[1]) + 1)
    assert _header_mismatch("\n".join(wrong), loaded) == "capacity"
    arc = next(k for k, line in enumerate(lines) if line.startswith("arc "))
    tokens = lines[arc].split()
    tokens[-1] = float(float.fromhex(tokens[-1]) + 1).hex()
    wrong = list(lines)
    wrong[arc] = " ".join(tokens)
    assert _header_mismatch("\n".join(wrong), loaded) == "arcs"
    assert _header_mismatch("garbage", loaded).startswith("unreadable header")


@pytest.mark.parametrize("instance_path", RIFKI, ids=["Rifki-1"])
def test_final_gate_refuses_a_certified_ledger_that_disagrees_with_the_checker(instance_path, monkeypatch):
    from kayros import _bpc
    loaded = load_td_instance(instance_path)
    real = _bpc.solve_duration(loaded, time_limit=120)
    assert real["ledger"]["certified"] and real["exact_log"]["status"] == "Optimum"
    for field, value in (("U", str(Fraction(real["ledger"]["U"]) - Fraction(1, 3))), ("record", "kayros-ledger-record 1\nfleet none\n")):
        tampered = copy.deepcopy(real)
        tampered["ledger"][field] = value
        monkeypatch.setattr(_bpc, "solve_duration", lambda *args, _t=tampered, **kwargs: _t)
        result = solve_exact(loaded)
        assert result.status == "feasible" and result.certified_dual_bound is None
        assert result.termination_reason == "certificate_gate_failed" and result.certificate_gate


@pytest.mark.parametrize("instance_path", RIFKI, ids=["Rifki-1"])
def test_split_pass_closes_with_the_cost_of_the_forward_pass(instance_path):
    """exact_forward_cap reaches the search. With 0 every close uses the split pass, whose record lines carry the split time, and the run certifies the cost of the default run, whose closes use the forward pass only."""
    loaded = load_td_instance(instance_path)
    default = solve_exact(loaded, time_limit=300)
    forced = solve_exact(loaded, time_limit=300, exact_forward_cap=0)
    assert default.raw["effective_algorithm_settings"]["exact_forward_cap"] == 2400.0
    assert default.raw["effective_algorithm_settings"]["exact_short_cap_ratio"] == 0.125
    assert default.raw["exact_layer"]["short_cap_closes"] == 0
    assert forced.raw["effective_algorithm_settings"]["exact_forward_cap"] == 0.0
    assert default.status == forced.status == "optimal"
    assert forced.exact_cost == default.exact_cost and forced.certified_dual_bound == default.certified_dual_bound
    d, f = default.raw["exact_layer"], forced.raw["exact_layer"]
    assert d["split_closes"] == 0 and d["removed_by_split"] == 0 and d["split_fallbacks"] == 0 and d["forward_closes"] > 0
    assert f["forward_closes"] == 0 and f["split_closes"] > 0 and f["removed_by_split"] == f["removed_by_close"]
    assert d["root_pass"] in ("forward", "") and f["root_pass"] in ("split", "")
    closes = lambda raw: [line for line in raw["ledger"]["record"].split("\n") if line.startswith("close node ")]
    assert closes(default.raw) and all(" split " not in line for line in closes(default.raw))
    assert closes(forced.raw) and all(" split " in line for line in closes(forced.raw))
    middle = solve_exact(loaded, time_limit=300, exact_forward_cap=37.5, exact_short_cap_ratio=0.5)
    assert middle.raw["effective_algorithm_settings"]["exact_forward_cap"] == 37.5 and middle.exact_cost == default.exact_cost
    assert middle.raw["effective_algorithm_settings"]["exact_short_cap_ratio"] == 0.5


@pytest.mark.parametrize("instance_path", C101, ids=["C101"])
def test_a_close_that_throws_ends_the_run_without_claim(instance_path, monkeypatch):
    """The search ends a run whose close threw with the status Unresolved and the reason close_exception (tests/cpp/test_node_loop.cpp checks this on a copy of the search whose closes throw, built for the C++ tests only). Here the raw result of such a run is given to solve_exact, which must make no claim and report close_exception with its message."""
    from kayros import _bpc
    monkeypatch.setattr(_bpc, "solve_duration", lambda *args, **kwargs: {
        "routes": [], "incumbents": [], "value": 0.0,
        "exact_log": {"status": "Unresolved", "time": 0.1},
        "closure_conditions": {"all_hold": False}, "pricing_integrity": {},
        "ledger": {"available": True, "certified": False},
        "exact_layer": {"unresolved_reason": "close_exception", "close_exception": "forward pass: injected close exception"},
    })
    result = solve_exact(instance_path)
    assert result.status != "optimal" and result.certified_dual_bound is None
    assert result.termination_reason == "close_exception"
    assert result.raw["exact_layer"]["close_exception"] == "forward pass: injected close exception"


@pytest.mark.parametrize("instance_path", RIFKI_BRANCHING, ids=["Rifki-17"])
def test_first_branch_trace_cannot_stop_a_solve(instance_path, tmp_path):
    """KAYROS_FIRST_BRANCH_TRACE is a diagnostic. When its file cannot be created the solve goes on without a trace, says so in 1 line on the standard error, and returns what it returns without the variable. Each solve runs in its own process, since the trace is claimed once per process."""
    script = "import sys\nfrom kayros.exact import solve_exact\nresult = solve_exact(sys.argv[1], time_limit=300)\nprint(result.status, result.exact_cost, sorted(result.routes))"

    def solve(trace):
        environment = {key: value for key, value in os.environ.items() if key != "KAYROS_FIRST_BRANCH_TRACE"}
        if trace is not None:
            environment["KAYROS_FIRST_BRANCH_TRACE"] = str(trace)
        return subprocess.run([sys.executable, "-c", script, str(instance_path)], env=environment, capture_output=True, text=True, timeout=900)

    trace = tmp_path / "trace.jsonl"
    plain, traced = solve(None), solve(trace)
    assert traced.returncode == 0, traced.stderr
    written = trace.read_bytes()
    assert len(written.splitlines()) == 2  # the search branches on this instance
    blocked, missing = solve(trace), solve(tmp_path / "absent" / "trace.jsonl")
    for run in (plain, blocked, missing):
        assert run.returncode == 0, run.stderr
    assert plain.stdout.startswith("optimal ")
    assert traced.stdout == blocked.stdout == missing.stdout == plain.stdout
    assert trace.read_bytes() == written and not (tmp_path / "absent").exists()
    message = "first-branch trace not written"
    assert message in blocked.stderr and message in missing.stderr
    assert message not in plain.stderr and message not in traced.stderr
