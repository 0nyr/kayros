"""Random TD-instance generation for differential prover testing.

The exact BPC prover is verified against the ILS heuristic on *random* small
instances, the instance-level analogue of the ``pwlf_compare`` random-curve
tests. Random instances are built by **subsampling real benchmark instances**:
a random subset of customers is kept and relabelled, and the per-arc ATFs are
reused verbatim. This preserves genuine value-jump (stepwise) structure exactly
-- the feature that breaks the prover -- without synthesising ATFs from scratch.

Two soundness invariants are checked per instance (see
``test_prover_fuzz_soundness``):

  (S1) a certified optimum must not exceed any checker-valid feasible cost
       (the ILS solution); a proof cannot be worse than a known solution.
  (S2) the certified value must not depend on the warm start (cold == warm).

Both are violated exactly when the labeling misprices value jumps.
"""
from __future__ import annotations

import random
from pathlib import Path

from mamut_routing_lib.td import InstanceATFs, LoadedTDInstance, load_td_instance

# Rifki2020 = genuine value-jump ATFs (exercises the bug); the others are the
# jump-free control that must stay sound.
STEPWISE_POOL = [("Rifki2020", "n=10"), ("Rifki2020", "n=20")]
JUMPFREE_POOL = [("Dabia2013", "n=25")]
# This legacy TD source is available in some local trees. The pinned MAMUT
# umbrella does not publish it, and the required CI data checkout omits it.
OPTIONAL_JUMPFREE_POOL = [("Solomon1987", "n=25")]


def instances_in(root: Path, family: str, size: str, problem: str = "TDVRPTW") -> list[Path]:
    d = Path(root) / family / problem / size  # family-first layout (library 0.13)
    return sorted(d.glob("*.vrp.json")) if d.is_dir() else []


def fuzz_sources(root: Path, require_all: bool):
    """Report source availability independently of the random choice of a stratum."""
    paths = {(family, size): instances_in(root, family, size)
             for family, size in STEPWISE_POOL + JUMPFREE_POOL + OPTIONAL_JUMPFREE_POOL}
    missing = [key for key in STEPWISE_POOL + JUMPFREE_POOL if not paths[key]]
    if require_all and missing:
        raise ValueError(f"Missing required TDVRPTW fuzz sources {missing} under {root}")

    def populated(pool):
        return [(family, size, paths[family, size]) for family, size in pool if paths[family, size]]

    return populated(STEPWISE_POOL), populated(JUMPFREE_POOL + OPTIONAL_JUMPFREE_POOL)


def subsample(loaded: LoadedTDInstance, keep_customers: list[int], name: str) -> LoadedTDInstance:
    """Restrict `loaded` to `keep_customers` (1-based), relabelled depot=0, 1..k.

    Surviving arc ATFs are reused unchanged, so all value jumps are preserved.
    """
    inst = loaded.instance
    old_nodes = [0] + list(keep_customers)
    remap = {old: new for new, old in enumerate(old_nodes)}
    k = len(keep_customers)

    def pick(seq):
        return [seq[o] for o in old_nodes]

    new_inst = inst.model_copy(update={
        "instance_name": name,
        "num_customers": k,
        "coordinates": pick(inst.coordinates),
        "demands": pick(inst.demands),
        "service_times": pick(inst.service_times),
        "time_windows": pick(inst.time_windows),
    })
    new_arcs = {
        (remap[i], remap[j]): f
        for (i, j), f in loaded.atfs.arcs.items()
        if i in remap and j in remap
    }
    new_atfs = InstanceATFs(
        instance_name=name,
        benchmark_name=loaded.atfs.benchmark_name,
        horizon=loaded.atfs.horizon,
        num_customers=k,
        arcs=new_arcs,
        generator=dict(loaded.atfs.generator),
        format_version=loaded.atfs.format_version,
    )
    return LoadedTDInstance(
        instance=new_inst, atfs=new_atfs,
        instance_path=loaded.instance_path, atf_path=loaded.atf_path,
        categories_path=None,
    )


def random_case(rng: random.Random, root: Path, *, stepwise_prob: float = 0.7,
                full_prob: float = 0.3, sources=None):
    """A random instance: subsampled (k<=8) or, with ``full_prob``, the FULL
    source instance. Returns (family, size, name, LoadedTDInstance).

    Full-instance cases exist because the 2026-07-10 campaign showed defects
    that only express with full jump mass (the k<=8 subsamples all passed
    while full n=10 instances misclosed): a fuzz round without full instances
    under-tests the labeling.
    """
    stepwise, jumpfree = sources if sources is not None else fuzz_sources(root, require_all=False)
    pool = stepwise if rng.random() < stepwise_prob else jumpfree
    if not pool:
        raise ValueError(f"The selected TDVRPTW fuzz stratum is empty under {root}")
    family, size, paths = rng.choice(pool)
    src = rng.choice(paths)
    loaded = load_td_instance(src)
    n = loaded.instance.num_customers
    stem = src.name.removesuffix(".vrp.json")
    if rng.random() < full_prob:
        return family, size, f"{stem}~full", loaded
    k = rng.randint(4, min(8, n))
    keep = sorted(rng.sample(range(1, n + 1), k))
    name = f"{stem}~{'.'.join(map(str, keep))}"
    return family, size, name, subsample(loaded, keep, name)


def _ils(loaded: LoadedTDInstance, seed: int, tl: float):
    from kayros.solve import Params, solve

    return solve(loaded, Params(strategy="ils"), time_limit=tl, seed=seed)


def run_ils(loaded: LoadedTDInstance, seed: int, tl: float):
    """ILS feasible reference. Returns (checker-priced cost, routes)."""
    sol = _ils(loaded, seed, tl)
    routes = [list(r) for r in sol.routes]
    return sol.cost, routes


def run_exact(loaded: LoadedTDInstance, tl: float, warm=None):
    from kayros._bpc import solve_duration

    return solve_duration(loaded, time_limit=tl, initial_routes=warm)


def soundness(loaded: LoadedTDInstance, *, tl_ils: float = 5.0, tl_exact: float = 30.0,
              seed: int = 0) -> dict:
    """Run ILS + cold + warm and evaluate the two soundness invariants.

    Returns a dict with costs/status and booleans ``s1`` (cold <= ILS) and
    ``s2`` (cold == warm). ``sound`` is their conjunction.
    """
    sol = _ils(loaded, seed, tl_ils)
    ils_cost, ils_routes = sol.cost, [list(r) for r in sol.routes]
    cold = run_exact(loaded, tl_exact)
    warm = run_exact(loaded, tl_exact, warm=ils_routes)
    # .get: a TL-hit solve (full-instance cases especially) carries no value.
    cs, cv = cold["exact_log"]["status"], cold.get("value")
    ws, wv = warm["exact_log"]["status"], warm.get("value")
    s1 = not (cs == "Optimum" and cv > ils_cost + 1e-6)
    s2 = not (cs == "Optimum" and ws == "Optimum" and abs(cv - wv) > 1e-6)
    return {
        "ils_cost": ils_cost, "ils_exact_cost": sol.exact_cost, "ils_routes": ils_routes,
        "cold_status": cs, "cold_value": cv,
        "warm_status": ws, "warm_value": wv,
        "s1": s1, "s2": s2, "sound": s1 and s2,
    }


def claims(loaded: LoadedTDInstance, ils_exact_cost, ils_routes, *, tl_exact: float = 30.0) -> dict:
    """The claims of kayros.exact.solve_exact on the case, cold and warm-started by the ILS routes.

    (C1) a result with status "optimal" has an exact cost at most the exact cost of the ILS solution, and a certified dual bound equal to its cost.
    (C2) when cold and warm are both "optimal", their certified values are equal, as rationals.
    """
    from kayros.exact import solve_exact

    cold = solve_exact(loaded, time_limit=tl_exact)
    warm = solve_exact(loaded, time_limit=tl_exact, initial_routes=ils_routes)

    def ok(r):
        return r.status != "optimal" or (r.exact_cost <= ils_exact_cost and r.certified_dual_bound == r.exact_cost)

    c1 = ok(cold) and ok(warm)
    c2 = not (cold.status == warm.status == "optimal" and cold.exact_cost != warm.exact_cost)
    return {
        "cold_status": cold.status, "cold_value": cold.exact_cost, "cold_reason": cold.termination_reason,
        "warm_status": warm.status, "warm_value": warm.exact_cost, "warm_reason": warm.termination_reason,
        "c1": c1, "c2": c2, "sound": c1 and c2,
    }
