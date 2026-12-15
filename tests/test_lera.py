"""Public Duration results from the installed branch-price-and-cut solver."""

import pytest
from mamut_routing_lib.models import OptimalityMetadata
from mamut_routing_lib.td import compute_solution_cost, load_td_instance

from conftest import family_instances


def pick(paths, names):
    return [p for p in paths if p.name.removesuffix(".vrp.json") in names]


C101_25 = pick(family_instances("TDVRPTW", "Dabia2013", ["n=25"]), {"C101"})
RIFKI_10 = pick(family_instances("TDVRPTW", "Rifki2020", ["n=10"]), {"Rifki-1"})


def test_lera_module_present() -> None:
    import kayros._lera  # noqa: F401
    from kayros import lera  # noqa: F401


def test_lera_exposes_lp_backend() -> None:
    import kayros._lera as _lera

    assert _lera.LP_BACKEND in ("HiGHS", "CPLEX")


@pytest.mark.parametrize("instance_path", C101_25, ids=lambda p: "C101")
def test_lera_checks_c101_without_certifying_it(instance_path) -> None:
    from kayros.lera import optimality_metadata, routes_to_mamut, solve_duration

    loaded = load_td_instance(instance_path)
    incumbents, events = [], []
    result = solve_duration(
        loaded, time_limit_s=120.0, on_incumbent=incumbents.append, on_event=events.append
    )
    assert result["exact_log"]["search_status"] == "Optimum"
    assert result["exact_log"]["status"] == "Unverified"
    assert result["exact_log"]["diagnostic_only"] is True
    assert result["status"] == "feasible"
    assert result["verification"]["reason"] == "customer_limit"
    assert result.get("lower_bound") is None and result.get("gap") is None
    assert optimality_metadata(result) is None
    assert events and result["bound_events"] == events
    for event in events:
        assert event["certified"] is False
        assert event["global_lb"] is None
    assert result["incumbents"] == incumbents
    for record in [result, *incumbents]:
        routes = [r[1:-1] for r in routes_to_mamut(record["routes"], loaded.instance.num_customers)]
        assert record["value"] == compute_solution_cost(loaded.instance, loaded.atfs, routes)


@pytest.mark.parametrize("instance_path", RIFKI_10, ids=lambda p: "Rifki-1")
def test_stepwise_certification_cold_and_warm(instance_path) -> None:
    from kayros.lera import CERTIFICATE, optimality_metadata, solve_duration

    loaded = load_td_instance(instance_path)
    seed = [[4, 8, 5], [6, 3, 7, 2], [9, 10, 1]]
    for initial in (None, seed):
        result = solve_duration(loaded, time_limit_s=120.0, initial_routes=initial)
        assert result["stepwise_atfs"] is True
        assert result["exact_log"]["search_status"] == "Optimum"
        assert result["exact_log"]["status"] == "Optimum"
        assert result["status"] == "optimal"
        assert result["verification"]["verified"] is True
        assert result["value"] == result["lower_bound"] == 3594.0
        assert result["gap"] == 0
        routes = [row["path"][1:-1] for row in result["routes"]]
        assert compute_solution_cost(loaded.instance, loaded.atfs, routes) == result["value"]

        stamp = optimality_metadata(result, wall_time_s=1.0, time_limit_s=120.0, date="2026-07-07")
        assert stamp is not None
        OptimalityMetadata.model_validate(stamp)
        assert stamp["proven"] is True
        assert stamp["certificate"] == CERTIFICATE
        assert stamp["proven_optimum"] == stamp["dual_bound"] == result["value"]
        assert stamp["prover"].startswith("kayros ")
        assert "LP backend" in stamp["prover"]
        assert stamp["date"] == "2026-07-07"
        assert "campaign" not in stamp


def test_optimality_metadata_rejects_native_status_alone() -> None:
    from kayros.lera import optimality_metadata

    for status in ("Optimum", "TimeLimitReached"):
        assert optimality_metadata({"exact_log": {"status": status}}) is None
    assert optimality_metadata({}) is None


@pytest.mark.parametrize("instance_path", C101_25, ids=lambda p: "C101")
def test_lera_warm_start_contract(instance_path) -> None:
    from kayros.lera import optimality_metadata, routes_to_mamut, solve_duration

    loaded = load_td_instance(instance_path)
    cold = solve_duration(loaded, time_limit_s=120.0)
    assert cold["exact_log"]["search_status"] == "Optimum"
    seed = [r[1:-1] for r in routes_to_mamut(cold["routes"], loaded.instance.num_customers)]
    warm = solve_duration(loaded, time_limit_s=120.0, initial_routes=seed)
    assert warm["exact_log"]["search_status"] == "Optimum"
    assert warm["value"] == cold["value"]
    assert warm["status"] == "feasible"
    assert optimality_metadata(warm) is None
    # Return an explicit witness even when the search does not improve the seed.
    routes = [r[1:-1] for r in routes_to_mamut(warm["routes"], loaded.instance.num_customers)]
    assert compute_solution_cost(loaded.instance, loaded.atfs, routes) == warm["value"]
