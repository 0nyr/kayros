"""Public exact solves at resource boundaries, with analytic route costs."""
from decimal import Decimal
from pathlib import Path

import pytest
from mamut_routing_lib.td import InstanceATFs, LoadedTDInstance, NDCPWLF
from mamut_routing_lib.td.models import BenchmarkInstanceTDVRPTW

from kayros.exact import _header_mismatch, solve_exact


def integer_instance(capacity, demands, fleet, *, directed_cycle=False):
    n = len(demands)
    name = "integer-resources"
    instance = BenchmarkInstanceTDVRPTW(
        instance_name=name, instance_origin="Blauth2024", benchmark_name="Blauth2024",
        num_customers=n, num_vehicles=fleet, vehicle_capacity=capacity,
        coordinates=[(i, 0) for i in range(n + 1)], demands=[0, *demands], service_times=[0] * (n + 1),
        time_windows=[(0, 100)] * (n + 1), horizon=(0, 100), fleet_fixed_cost=0,
        td={"model": "atf-ndcpwlf", "atf_path": "toy.atf.json"},
    )
    arcs = {}
    for i in range(n + 1):
        for j in range(n + 1):
            if i != j:
                cost = 8 if directed_cycle and j != (i + 1) % (n + 1) else 1
                arcs[i, j] = NDCPWLF([0, 100], [cost, 100 + cost])
    atfs = InstanceATFs(name, "Blauth2024", (0, 100), n, arcs)
    return LoadedTDInstance(instance, atfs, Path("synthetic.vrp.json"), None)


Q = 2**62


@pytest.mark.parametrize("forward_cap", [30, 0], ids=["forward", "split"])
@pytest.mark.parametrize(("capacity", "demands", "fleet", "optimum"), [
    pytest.param(Q, (Q - 512, 512), 2, 3, id="exact-fill"),
    pytest.param(Q, (Q, 0), 2, 3, id="full-demand-and-zero"),
    pytest.param(Q, (Q, 1), 2, 4, id="one-over"),
    pytest.param(Q, (Q, Q), 2, 4, id="signed-sum-overflow"),
    pytest.param(1, (1, 1), 2**32 + 1, 4, id="wide-fleet"),
    pytest.param(1, (1, 1), 2**64 + 1, 4, id="beyond-uint64-fleet"),
    pytest.param(1, (1, 1), 10**4301 + 1, 4, id="4302-digit-fleet"),
])
def test_exact_integer_resources(capacity, demands, fleet, optimum, forward_cap, tmp_path):
    loaded = integer_instance(capacity, demands, fleet)
    path = tmp_path / f"u{optimum}.record"
    result = solve_exact(loaded, time_limit=30, exact_forward_cap=forward_cap, record_path=path)
    assert result.status == "optimal" and result.termination_reason == "search_closed"
    assert result.exact_cost == result.certified_dual_bound == optimum
    if optimum == 3:
        assert result.routes in ([[1, 2]], [[2, 1]])
    else:
        assert sorted(result.routes) == [[1], [2]]

    record = path.read_text()
    fleet_line = f"fleet {Decimal(fleet)}"
    assert fleet_line in record.splitlines()
    assert _header_mismatch(record, loaded) is None
    if fleet > 2:
        for wrong_limit in (1, 2):
            changed = record.replace(f"\n{fleet_line}\n", f"\nfleet {wrong_limit}\n", 1)
            assert _header_mismatch(changed, loaded) == "fleet"


def test_exactly_full_route_with_upward_rounded_prefix(tmp_path):
    # The binary64 sum in route order is 2**53 + 8. The unit-cost directed
    # cycle is the only tour of cost 4, and its integer load equals capacity.
    loaded = integer_instance(2**53 + 6, (2**53 + 2, 1, 3), 1, directed_cycle=True)
    result = solve_exact(loaded, time_limit=30, record_path=tmp_path / "u4.record")
    assert result.status == "optimal" and result.termination_reason == "search_closed"
    assert result.exact_cost == result.certified_dual_bound == 4
    assert result.routes == [[1, 2, 3]]


@pytest.mark.parametrize(("capacity", "demands", "expected"), [
    (2**64, (1, 1), rf"vehicle_capacity is {2**64}, outside 0 to 2\^62"),
    (2048, (1, 2**64), rf"Customer 2 has demand {2**64}, outside 0 to the vehicle capacity 2048"),
])
def test_public_resource_refusal_names_original_integer(capacity, demands, expected):
    loaded = integer_instance(capacity, demands, 2)
    with pytest.raises(ValueError, match=expected):
        solve_exact(loaded, time_limit=30)
