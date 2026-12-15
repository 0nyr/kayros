"""Check an installed Kayros wheel against the 0.11.0 archived fixtures.

Usage: python tests/wheel_smoke.py MAMUT_ROUTING_ROOT
"""

import math
import os
import sys
from pathlib import Path

import kayros
import mamut_routing_lib
from kayros.lera import optimality_metadata, solve_duration
from mamut_routing_lib.models import BenchmarkSolution, OptimalityMetadata
from mamut_routing_lib.td import check_td_solution, load_td_instance


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def check_incumbent(loaded, result):
    require(result["exact_log"]["search_status"] == "Optimum", "Unexpected native termination")
    require(result["checker_infeasible_columns"] == 0, "Infeasible priced column")
    solution = BenchmarkSolution(
        instance_name=loaded.instance.instance_name,
        routes=[row["path"][1:-1] for row in result["routes"]],
        cost=result["value"],
    )
    checked = check_td_solution(loaded, solution)
    require(checked.is_valid() and checked.routing_cost == result["value"], "Invalid incumbent")
    print(loaded.instance.instance_name, result["status"], result["value"], result["verification"]["reason"])


def check_unverified(result):
    require(result["exact_log"]["status"] != "Optimum", "Legacy status reported an unverified optimum")
    require(result["verification"]["verified"] is False, "Unexpected verification")
    require(result["verification"].get("lower_bound") is None, "Verifier leaked a bound")
    require(result.get("lower_bound") is None and result.get("gap") is None, "Unverified bound or gap")
    require(optimality_metadata(result) is None, "Unverified optimality stamp")


def main(root: str) -> int:
    require(mamut_routing_lib.__version__ == "0.11.0", "Unexpected checker version")
    base = Path(root) / "benchmarks/TDVRPTW"
    path = base / "Dabia2013/n=25/C101.vrp.json"
    solution = kayros.solve(str(path), time_limit=2.0, seed=1, verify=True)
    print(f"kayros {kayros.__version__} anytime: {solution.duration} ({solution.num_routes} routes)")
    loaded = load_td_instance(path)
    result = solve_duration(loaded, time_limit_s=300.0)
    check_incumbent(loaded, result)
    require(result["value"] <= solution.duration, "Search missed a known feasible cost")
    require(result["status"] == "feasible", "Expected a checked C101 incumbent")
    require(result["verification"]["reason"] == "customer_limit", "Unexpected C101 verification result")
    check_unverified(result)

    rifki = base / "Rifki2020/n=10"
    loaded = load_td_instance(rifki / "Rifki-1.vrp.json")
    result = solve_duration(loaded, time_limit_s=120.0)
    check_incumbent(loaded, result)
    require(result["status"] == "optimal" and result["verification"]["verified"], "Unverified Rifki-1")
    require(result["exact_log"]["status"] == "Optimum", "Missing verified legacy status")
    stamp = OptimalityMetadata.model_validate(optimality_metadata(result))
    require(stamp.proven_optimum == stamp.dual_bound == result["lower_bound"] == result["value"] == 3594.0,
            "Incorrect Rifki-1 certificate")
    require(result["gap"] == 0, "Incorrect verified gap")

    # Original value-jump regression. This checks only the cut-free root relaxation.
    os.environ["KAYROS_LBL_SYMMETRIC"] = "1"
    loaded = load_td_instance(rifki / "Rifki-30.vrp.json")
    root_result = solve_duration(
        loaded, time_limit_s=120.0, cut_limit=0, node_limit=0, verification_time_limit_s=0
    )
    root_value = root_result["exact_log"]["root_lp_value"]
    print("Rifki-30 cut-free root", root_value)
    require(math.isclose(root_value, 4193.857142857141, abs_tol=1e-6, rel_tol=0), "Incorrect Rifki-30 root")
    require(root_result["status"] in ("feasible", "no_incumbent"), "Root solve claimed optimality")
    check_unverified(root_result)
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1]))
