"""Check the BPC's candidate routes and separate its diagnostics from proof."""

from __future__ import annotations

import hashlib
import json
import math
from typing import Any

import mamut_routing_lib
from mamut_routing_lib.models import BenchmarkSolution
from mamut_routing_lib.td import LoadedTDInstance, check_td_solution

from . import verification


def _check_routes(loaded: LoadedTDInstance, routes: list[list[int]]) -> dict[str, Any]:
    """Rebuild the complete solution, including each departure, from the checker."""
    if not routes or any(not r or any(type(v) is not int for v in r) for r in routes):
        raise ValueError("expected nonempty customer sequences with integer IDs")
    solution = BenchmarkSolution(instance_name=loaded.instance.instance_name, routes=routes)
    checked = check_td_solution(loaded, solution)
    if not checked.is_valid():
        raise ValueError(checked.error_message)
    if not math.isfinite(checked.routing_cost):
        raise ValueError("nonfinite cost")
    end = loaded.instance.num_customers + 1
    records = []
    for evaluation in checked.route_evaluations:
        if not math.isfinite(evaluation.duration) or not math.isfinite(evaluation.departure_time):
            raise ValueError("nonfinite route evaluation")
        records.append({
            "path": [0, *evaluation.route, end],
            "t0": evaluation.departure_time,
            "duration": evaluation.duration,
        })
    return {"routes": records, "value": checked.routing_cost}


def checked_seed(loaded: LoadedTDInstance, initial_routes: list[list[int]]) -> dict[str, Any]:
    try:
        # The native bridge sums in input order. Match the checker's left fold.
        routes = sorted((list(r) for r in initial_routes), key=lambda r: r[0])
        return _check_routes(loaded, routes)
    except (ValueError, TypeError, IndexError, KeyError) as exc:
        raise ValueError(f"invalid initial_routes: {exc}") from exc


def _candidate(loaded: LoadedTDInstance, record: dict[str, Any]) -> dict[str, Any] | None:
    try:
        routes = []
        end = loaded.instance.num_customers + 1
        for row in record["routes"]:
            path = row["path"]
            if (not isinstance(path, list) or len(path) < 3 or path[0] != 0 or path[-1] != end
                    or type(path[0]) is not int or type(path[-1]) is not int):
                return None
            routes.append(path[1:-1])
        return _check_routes(loaded, routes)
    except Exception:
        # A rejected path or failed checker cannot supply an incumbent.
        return None


def checked_incumbent(loaded: LoadedTDInstance, record: dict[str, Any]) -> dict[str, Any] | None:
    candidate = _candidate(loaded, record)
    if candidate is not None:
        # The callback's native value may sum columns in an LP-specific order.
        candidate.update({k: record[k] for k in ("time", "origin") if k in record})
    return candidate


def search_event(event: dict[str, Any]) -> dict[str, Any]:
    """Keep live and recorded bounds explicitly diagnostic, including on closure."""
    fields = ("event", "source", "time", "exact_pricing", "closure_census")
    return {
        **{k: event[k] for k in fields if k in event},
        "certified": False,
        "global_lb": None,
        "search_global_lb": event.get("search_global_lb", event.get("global_lb")),
    }


def _digest(result: dict[str, Any]) -> bytes:
    data = json.dumps(result, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return hashlib.sha256(data.encode()).digest()


class _VerifiedDuration(dict):
    """Retain the input and a snapshot digest outside the mutable JSON record."""

    __slots__ = ("_loaded", "_digest")

    def __reduce__(self):
        # Serialized data carries the public report, never the live association.
        return dict, (dict(self),)


def can_stamp(result: dict[str, Any]) -> bool:
    # Plain, deserialized and edited records are data, never proof of a solve.
    if type(result) is not _VerifiedDuration:
        return False
    try:
        return (
            result._digest == _digest(result)
            and result["status"] == "optimal"
            and result["verification"]["verified"] is True
            and result["verification"]["checker_version"] == mamut_routing_lib.__version__ == "0.11.0"
            and result["verification"]["binding"] == verification._binding(result._loaded, result)
        )
    except Exception:
        return False


def _unverified(reason: str) -> dict[str, Any]:
    return {"verified": False, "reason": reason, "lower_bound": None}


def _verify(
    loaded: LoadedTDInstance, original: LoadedTDInstance, result: dict[str, Any],
    time_limit_s: float, memory_limit_mb: float | None,
) -> dict[str, Any]:
    try:
        proof = verification.verify_duration(
            loaded, result, time_limit_s=time_limit_s, memory_limit_mb=memory_limit_mb
        )
        if proof["verified"] is False:
            return {**proof, "lower_bound": None}
        if (
            proof["verified"] is True
            and proof.get("reason") == "verified"
            and proof.get("method") == "exhaustive-duration-dp"
            and proof.get("checker_version") == mamut_routing_lib.__version__ == "0.11.0"
            and type(proof.get("lower_bound")) in (float, int)
            and proof["lower_bound"] == result["value"]
            and proof.get("binding") == verification._binding(loaded, result)
            == verification._binding(original, result)
        ):
            return proof
        return _unverified("binding_mismatch")
    except Exception as exc:
        return {**_unverified("verification_error"), "error": type(exc).__name__}


def finish(
    loaded: LoadedTDInstance, original: LoadedTDInstance, result: dict[str, Any],
    seed: dict[str, Any] | None, time_limit_s: float, memory_limit_mb: float | None,
) -> dict[str, Any]:
    """Select the cheapest checked candidate even if native search aborted."""
    log = result["exact_log"]
    # Legacy clients use this exact status token to accept an optimum.
    log["search_status"] = log.get("status")
    if log["search_status"] == "Optimum":
        log["status"] = "Unverified"
    log["diagnostic_only"] = True
    if "best_bound" in log:
        log["search_best_bound"] = log.pop("best_bound")
    if "gap" in log:
        log["search_gap"] = log.pop("gap")
    result["bound_events"] = [search_event(event) for event in result.get("bound_events", [])]
    incumbents = [
        checked for row in result.get("incumbents", [])
        if (checked := checked_incumbent(loaded, row)) is not None
    ]
    result["incumbents"] = incumbents
    warm = result.get("warm_start") or {}
    if "ub" in warm:
        warm["search_ub"] = warm.pop("ub")
        if seed is not None:
            warm["ub"] = seed["value"]

    # An empty path list denotes an unbeaten seed only when the native bridge
    # actually accepted the seed as an upper bound.
    final = seed if result.get("routes") == [] and "ub" in warm else _candidate(loaded, result)
    best = min(
        (c for c in (final, seed, *incumbents) if c is not None),
        key=lambda c: c["value"], default=None,
    )
    native_value = result.get("value")
    log["search_value"] = native_value
    result.update(
        objective="Duration", instance_name=loaded.instance.instance_name,
        status="feasible" if best else "no_incumbent",
        routes=best["routes"] if best else [], value=best["value"] if best else None,
    )
    result.pop("lower_bound", None)
    result.pop("gap", None)
    if log["search_status"] != "Optimum" or (result.get("memory") or {}).get("limit_reached"):
        proof = _unverified("search_incomplete")
    elif final is None:
        proof = _unverified("invalid_incumbent")
    elif (
        type(native_value) not in (int, float)
        or native_value != final["value"]
        or native_value != result["value"]
        or ("ub" in warm and warm["search_ub"] != warm["ub"])
    ):
        proof = _unverified("checker_disagreement")
    elif time_limit_s == 0:
        proof = _unverified("time_limit")
    else:
        proof = _verify(loaded, original, result, time_limit_s, memory_limit_mb)
    result["verification"] = proof
    if proof["verified"]:
        log["status"] = "Optimum"
        result.update(status="optimal", lower_bound=proof["lower_bound"], gap=0.0)
        verified = _VerifiedDuration(result)
        verified._loaded = original
        verified._digest = _digest(result)
        return verified
    return result
