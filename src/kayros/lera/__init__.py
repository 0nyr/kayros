"""Exact BPC component (Lera-Romero, Networks 2019), shipped in the default build.

The LP backend is HiGHS by default (no external dependency, built statically
into the wheels); CPLEX is a source-build opt-in via
``-DLERA_LP_BACKEND=cplex``. The bridge is in-memory: a loaded MAMUT TD
instance (+ ATF sidecars) is converted to the normalized payload the vendored
solver's preprocessing expects; no legacy instance files are involved.

Vertex conventions: MAMUT uses ``0..n`` with the depot at 0; Lera's BPC uses a
start depot ``o = 0``, customers ``1..n`` and a distinct end depot ``d = n+1``
(a copy of the depot). ``routes_to_mamut`` maps solver paths back.

Native search provides candidate routes and diagnostics. Only complete independent verification under mamut-routing-lib 0.11.0 can establish a global Duration optimum.
"""

from __future__ import annotations

from copy import deepcopy
import json
from typing import Any, Callable

from mamut_routing_lib.td import LoadedTDInstance

from . import _results


_AUTO_MEMORY_FRACTION = 0.8  # M13.2: fraction of available memory the auto guard may use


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
    """Resolve the default RSS watermark for the M13.2 memory self-guard.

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
    Breakpoints are emitted verbatim: duplicate-x pairs (value jumps of
    stepwise ATFs) become zero-width vertical pieces (M13.0; the exact
    value-jump path is the production default on step-carrying instances; see
    :func:`_has_stepwise_atfs` in :func:`solve_duration`). From 1.1.0 to 1.7.1
    these verticals did not survive the solver's preprocessing, and the
    departure functions built from the resulting bare jumps were wrong (see
    ``cpp/lera/NOTICE.md`` item 18). Since 1.8.0 they reach the labeling. The M5.7 forward
    mollifier (``_continuize_breakpoints``, a 1e-3 steep-bridge
    under-approximation) was retired with M13.0: its sliver admitted
    checker-infeasible priced columns (the 23 integrity-guard refusals) and
    its bridges amplified epsilon comparisons into O(step) mispricing. For
    jump-free ATFs this emission is bit-identical to what the mollifier
    produced (it was a no-op without duplicate-x pairs). Its reverse-side
    counterpart in the labeling (``continuize_value_jumps``) is a different
    animal and is RETAINED: it flattens the choice verticals that the
    reflection leaves in the reverse arrival, which the legacy jump-free
    arithmetic depends on (2026-08-05 removal attempt refused; see
    ``cpp/lera/NOTICE.md`` item 9, amendment 7).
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


def to_lera_payload(loaded: LoadedTDInstance) -> dict[str, Any]:
    """Build the normalized instance JSON consumed by the ``_lera`` bridge."""
    instance = loaded.instance
    atfs = loaded.atfs
    n = instance.num_customers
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

    # Raw MAMUT data for the bridge's checker-exact route pricing.
    # Lera's preprocessing mutates travel_times/time_windows in place and
    # the tau pieces store y-x (whose re-addition is not bit-exact), so the
    # certification arithmetic gets the untouched ATF breakpoints verbatim.
    mamut_raw = {
        "num_customers": n,
        "num_vehicles": int(getattr(instance, "num_vehicles", -1) or -1),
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
        "nb_vehicles": int(getattr(instance, "num_vehicles", -1) or -1),
        "vehicle_capacity": float(instance.vehicle_capacity),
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
    time_limit_s: float = 7200.0,
    cut_limit: int = 100,
    node_limit: int | None = None,
    solution_limit: int = 3000,
    on_incumbent: Callable[[dict[str, Any]], None] | None = None,
    on_event: Callable[[dict[str, Any]], None] | None = None,
    initial_routes: list[list[int]] | None = None,
    stab_alpha: float = 0.0,
    memory_limit_mb: float | None = None,
    near_rel: float = 0.10,
    heuristic_cut_blind: bool = True,
    verification_time_limit_s: float = 60.0,
) -> dict[str, Any]:
    """Run the Lera BPC (duration objective) on a loaded MAMUT TD instance.

    The result's ``status`` is ``optimal`` only after independent verification. In that case ``lower_bound`` equals the checked ``value`` and ``gap`` is zero. Otherwise the result is ``feasible`` with a checked solution, or ``no_incumbent`` with ``value=None`` and empty routes. Routes use Lera numbering (see ``routes_to_mamut``).

    ``verification_time_limit_s`` allows an additional 60 seconds by default after native completion. Use 0 to disable verification. The independent enumeration supports up to 10 customers. See ``verification`` for its outcome. Time and memory interruptions leave the result uncertified.

    ``initial_routes`` must contain a complete, feasible solution as customer sequences without depots. Invalid seeds raise ValueError before search. An unbeaten seed is returned with explicit paths, departure times and durations.

    ``on_incumbent`` runs synchronously for each checker-valid candidate in ``incumbents``, with its checked ``value``, ``routes``, ``time`` and ``origin``. An exception in a user callback aborts the solve and propagates.

    The native termination reason is ``exact_log["search_status"]``. The legacy ``exact_log["status"]`` is ``"Optimum"`` only for an independently verified optimum. Otherwise a completed search reports ``"Unverified"``. Interruption reasons are preserved. Neither ``root_lp_value`` nor ``search_best_bound`` establishes a verified bound. Likewise, ``on_event`` and ``bound_events`` expose search estimates in ``search_global_lb``, with ``certified=False`` and ``global_lb=None``.

    ``stab_alpha`` is the Neame dual-smoothing factor in [0, 1):
    pricing runs on EMA-smoothed duals with misprice-safe termination (CG
    only ever stops on true duals). Default 0.0 (off): smoothing measured
    monotonically harmful with the pool-based pricing ladder — experimental
    knob only. When on, the result carries a ``stabilization`` record.

    ``memory_limit_mb`` is a resident memory watermark in MiB. A positive value applies to both search and verification, and 0 disables the guard. The default ``None`` enables an automatic guard for native search based on current memory availability and cgroup limits. The ``memory`` record carries the native limit, peak usage and whether the guard tripped.

    ``near_rel`` (1.7.0) lets an Exact pricing pass that found at least one new
    negative column also contribute the routes whose reduced cost lies in
    ``[0, near_rel * mean customer dual)``, where the mean customer dual is the
    sum of the positive customer duals divided by the number of customers
    (customers with a non-positive dual count in the denominator). They cost
    only merges, because the labeling never prunes on reduced cost, and they
    spare later Exact passes near convergence. ``0`` disables it. ``heuristic_cut_blind`` (1.7.0) makes
    the heuristic elementarity pricing level ignore cut memory in dominance,
    which keeps it cheap once many subset-row cuts are active. Neither changes
    the termination rule: a node is declared optimal only after an Exact pass
    on true duals finishes without a new negative column. The effective values
    are in ``effective_algorithm_settings["pricing_options"]`` and the
    ``pricing_counters`` record. Further experimental levers and diagnostics
    are reachable through ``KAYROS_BPC_*`` environment variables (see
    ``cpp/lera/bridge/lera_bridge.cpp``). They are off by default.

    A set ``KAYROS_BPC_*`` variable takes precedence over the matching argument
    of this function without any warning: ``KAYROS_BPC_NEAR_REL`` over
    ``near_rel`` and ``KAYROS_BPC_HE_CUTBLIND`` over ``heuristic_cut_blind``. Check the recorded
    ``effective_algorithm_settings["pricing_options"]``, which holds the values
    in force. Its keys are the names of the environment overrides, so two of
    them differ from the parameter names: ``he_cutblind`` is the mode of
    ``heuristic_cut_blind`` (0 off, 1 on, 2 an extra cut-blind level before the
    ordinary one) and ``lam_iterate`` records the queue-iterating last-arc merge.

    The following records describe the native search only. The independent verifier does not use either record.

    ``closure_conditions`` states whether every node closure was backed by a
    finished Exact pricing pass that found no new column:
    ``status_optimum`` (the search ended with status ``Optimum``),
    ``all_closures_certified`` (``closure_census["cg_unresolved_final_pricing"]``
    is 0), ``no_unpriced_closure`` (no node was closed without pricing, i.e.
    ``cg_infeasible_unverified``, ``selected_rmp_infeasible_unverified`` and
    ``unbranched_fractional_unverified`` are 0),
    ``no_checker_infeasible_column`` and their conjunction ``all_hold``.
    ``verify_final_mask`` repeats ``KAYROS_BPC_VERIFY_FINAL``. With a non-zero
    mask, ``all_closures_certified`` also requires a finished verification pass
    at each closure. ``pricing_counters["verify_final_runs"]`` does not say
    that: it counts passes that were started.

    ``pricing_integrity`` compares the labeling with the checker on every route
    that a pricing pass returns as negative, at the duals of that pass and with
    a tolerance ``epsilon`` of 1e-6. ``phantom_columns`` counts new columns
    whose checker reduced cost is above ``epsilon``, ``phantom_duplicates``
    counts master columns priced negative again although their checker reduced
    cost is above ``epsilon``, and ``max_phantom_reduced_cost`` is the largest
    such reduced cost. ``labeling_below_checker_columns`` counts new columns
    whose labeling duration is below the checker duration
    (``max_labeling_below_checker`` is the largest gap).
    ``route_duration_mismatches`` counts those on which the solver's own route
    evaluation and the checker differ (``max_route_duration_gap`` is the
    largest difference and ``route_duration_below_checker`` counts those where
    the solver's value is the smaller one). That evaluation does not set the
    cost of a column, which comes from the checker, so the counter is
    information. It is non-zero on Poryos2026 road-graph instances.
    ``verify_final_negative_columns`` counts the columns added by a
    verification pass whose checker reduced cost is below ``-epsilon``, i.e.
    the columns that the verified pass really missed, where
    ``pricing_counters["verify_final_columns"]`` counts all of them.
    ``negative_duplicates`` counts master columns whose checker reduced cost at
    the duals of the pass is below ``-epsilon``, which an optimal LP on true
    duals excludes. A sound pricing leaves the phantom counters,
    ``labeling_below_checker_columns`` and ``verify_final_negative_columns``
    at 0. Nonzero phantom counts indicate optimistic labeling arithmetic. ``empty_route_reconstructions`` counts failures to recover a timed route from a priced path.
    """
    try:
        from kayros import _lera
    except ImportError as exc:  # pragma: no cover - build-dependent
        raise ImportError(
            "kayros._lera is not available in this build. The exact BPC "
            "component requires a source build with -DKAYROS_WITH_LERA=ON "
            "(HiGHS backend by default; see cpp/lera/NOTICE.md)."
        ) from exc

    # M13.0 promotion: the exact value-jump labeling is the production path on
    # step-carrying instances. The KAYROS_STEP_EXACT flag (formerly a dev
    # toggle) is now set per solve from the instance data, BEFORE the payload
    # is built and before the solver constructs its instance (both consult
    # it): stepwise ATFs get true tagged verticals end to end; jump-free
    # instances take the unchanged v1.0.0 arithmetic bit-identically. M13.3
    # made this flag the decisive gate for the exact vertical arithmetic inside
    # the solver too (goc::step_exact_arithmetic). It also gates the
    # reverse-side normalizer, which the jump-free path genuinely needs: it is
    # not a step mollifier but the pass that keeps the reflected reverse
    # arrival vertical-free for the legacy arithmetic.
    import os as _os

    if loaded.instance.depot != 0:
        raise ValueError("solve_duration requires depot 0")
    # Callbacks and concurrent Python code can mutate the caller's data while
    # native search releases the GIL. Price and verify the submitted snapshot.
    original = loaded
    loaded = deepcopy(original)
    seed = None if initial_routes is None else _results.checked_seed(loaded, initial_routes)
    stepwise = _has_stepwise_atfs(loaded)
    if stepwise:
        _os.environ["KAYROS_STEP_EXACT"] = "1"
    else:
        _os.environ.pop("KAYROS_STEP_EXACT", None)

    payload = to_lera_payload(loaded)
    kwargs: dict[str, Any] = {
        "time_limit_s": time_limit_s,
        "cut_limit": cut_limit,
        "solution_limit": solution_limit,
        "stab_alpha": float(stab_alpha),
        "near_rel": float(near_rel),
        "heuristic_cut_blind": bool(heuristic_cut_blind),
        "memory_limit_mb": (
            _auto_memory_limit_mb() if memory_limit_mb is None else float(memory_limit_mb)
        ),
    }
    if node_limit is not None:
        kwargs["node_limit"] = node_limit
    if on_incumbent is not None:
        def _hook(incumbent_json: str) -> None:
            checked = _results.checked_incumbent(loaded, json.loads(incumbent_json))
            if checked is not None:
                on_incumbent(checked)

        kwargs["on_incumbent"] = _hook
    if on_event is not None:
        kwargs["on_event"] = lambda data: on_event(_results.search_event(json.loads(data)))
    if seed is not None:
        kwargs["initial_routes"] = [row["path"][1:-1] for row in seed["routes"]]
    result = json.loads(_lera.solve_duration_json(json.dumps(payload), **kwargs))
    result["stepwise_atfs"] = stepwise
    return _results.finish(
        loaded, original, result, seed, verification_time_limit_s, memory_limit_mb
    )


def routes_to_mamut(routes: list[dict[str, Any]], num_customers: int) -> list[list[int]]:
    """Map Lera route paths back to MAMUT vertex numbering (end depot -> 0)."""
    end_depot = num_customers + 1
    return [[0 if v == end_depot else int(v) for v in route["path"]] for route in routes]


CERTIFICATE = (
    "Global Duration optimum under mamut-routing-lib 0.11.0, verified by "
    "exhaustive route enumeration and ordered subset dynamic programming."
)


def optimality_metadata(
    result: dict[str, Any],
    *,
    wall_time_s: float | None = None,
    time_limit_s: float | None = None,
    campaign: str | None = None,
    date: str | None = None,
) -> dict[str, Any] | None:
    """Build a structured optimality stamp from a :func:`solve_duration` result.

    Pass the unchanged result directly. An edited dictionary, a JSON round trip or a change to the original input invalidates the association with the verified solve. In these cases and for any uncertified result the function returns ``None``.

    The returned dictionary conforms to mamut-routing-lib's ``OptimalityMetadata`` schema. The ``date`` defaults to today in ISO format.
    """
    if not _results.can_stamp(result):
        return None

    from datetime import date as _date

    from kayros import __version__, _lera

    backend = getattr(_lera, "LP_BACKEND", "HiGHS")
    stamp: dict[str, Any] = {
        "proven": True,
        "prover": f"kayros {__version__} exhaustive Duration verifier (search with {backend} LP backend)",
        "certificate": CERTIFICATE,
        "date": date if date is not None else _date.today().isoformat(),
        "arithmetic": "binary64 route durations summed in first-customer order",
        "checker": "mamut-routing-lib 0.11.0",
        "note": f"Duration on {result['instance_name']}, input and solution SHA-256 {result['verification']['binding']}",
        "proven_optimum": result.get("value"),
        "dual_bound": result["lower_bound"],
    }
    if wall_time_s is not None:
        stamp["wall_time_s"] = float(wall_time_s)
    if time_limit_s is not None:
        stamp["time_limit_s"] = float(time_limit_s)
    if campaign is not None:
        stamp["campaign"] = campaign
    return stamp
