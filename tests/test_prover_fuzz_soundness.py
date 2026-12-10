"""Randomized differential soundness of the exact prover vs the ILS heuristic.

Instance-level analogue of the ``pwlf_compare`` random-curve tests: random small
TD instances (subsampled from real benchmarks, value-jump ATFs preserved) are
solved by both the exact BPC prover and the ILS heuristic, and the two soundness
invariants S1/S2 (see ``td_fuzz``) are asserted.

- The fixed Rifki-22 subset previously closed cold at 2,504 while a feasible solution costs 2,496. The inverse of a nondecreasing function must preserve its value jumps. These comparisons exercise the current build.
- ``test_fuzz_batch`` is the sweep. It runs by default on ``DEFAULT_CASES`` random cases per seed, the largest count that kept the 3 seeds under about 3 minutes on a 2 x Xeon 5218R node. ``KAYROS_FUZZ_CASES`` raises the count, never lowers it. Each case runs the ILS, 2 solves of the search (``kayros._bpc.solve_duration``, cold and warm-started by the ILS routes, invariants S1 and S2 on the internal status of the search) and 2 solves of ``kayros.exact.solve_exact`` (invariants C1 and C2 on the claim, see ``td_fuzz.claims``). It prints every case so that new reproducers can be pinned.

Run a larger sweep with:
    KAYROS_FUZZ_CASES=8 pytest tests/test_prover_fuzz_soundness.py -s
"""
from __future__ import annotations

from collections import Counter
import os
import random

import pytest

from conftest import benchmarks_root, instance_path, require_benchmarks
from td_fuzz import OPTIONAL_JUMPFREE_POOL, claims, fuzz_sources, random_case, run_exact, run_ils, soundness, subsample

# Random cases per seed of test_fuzz_batch when KAYROS_FUZZ_CASES does not ask for more.
DEFAULT_CASES = 2

# Pinned minimal reproducer (fuzzer seed 7, case 06).
RIFKI22_SRC = ("Rifki2020", "n=20", "Rifki-22")
RIFKI22_KEEP = [4, 6, 8, 10, 12, 13, 15, 19]
RIFKI22_TRUE_OPT = 2496.0
RIFKI22_COLD_WRONG = 2504.0


def _load_rifki22():
    from mamut_routing_lib.td import load_td_instance

    fam, size, name = RIFKI22_SRC
    src = instance_path("TDVRPTW", fam, size, name)
    # Skip (not fail) when this specific instance is absent: require_benchmarks()
    # only asserts the root exists, but a sparse/CI checkout may carry only a
    # subset (e.g. Dabia n=25) without Rifki2020.
    if not src.exists():
        pytest.skip("Rifki-22 n=20 TDVRPTW instance not in the benchmark checkout")
    return subsample(load_td_instance(src), RIFKI22_KEEP, "Rifki-22-repro")


def test_rifki22_reproducer_ils_finds_true_optimum():
    """Anchor: ILS reaches 2496 -- the certified 2504 is provably too high."""
    require_benchmarks()
    inst = _load_rifki22()
    cost, _ = run_ils(inst, seed=1, tl=8.0)
    assert cost == pytest.approx(RIFKI22_TRUE_OPT, abs=1e-3)


def test_rifki22_reproducer_cold_is_sound():
    """Cold certified optimum must not exceed the true optimum 2496.

    The nondecreasing inverse must retain both endpoints of a jump.
    """
    require_benchmarks()
    inst = _load_rifki22()
    res = run_exact(inst, tl=40.0)
    assert res["exact_log"]["status"] == "Optimum"
    assert res["value"] <= RIFKI22_TRUE_OPT + 1e-6


def test_rifki22_reproducer_warm_start_independent():
    """Cold and optimal-warm solves must certify the same value.

    The historical discrepancy was 2,504 cold versus 2,496 warm.
    """
    require_benchmarks()
    inst = _load_rifki22()
    cold = run_exact(inst, tl=40.0)
    warm = run_exact(inst, tl=40.0, warm=[[4, 1, 6, 7, 8, 5], [3, 2]])
    assert cold["exact_log"]["status"] == warm["exact_log"]["status"] == "Optimum"
    assert cold["value"] == pytest.approx(warm["value"], abs=1e-6)


@pytest.mark.parametrize("seed0", [7, 11, 23])
def test_fuzz_batch(seed0):
    """Random subsampled instances must all be sound: S1 and S2 on the search, C1 and C2 on the claim of solve_exact."""
    require_benchmarks()
    root = benchmarks_root()
    sources = fuzz_sources(root, require_all=os.environ.get("KAYROS_REQUIRE_BENCHMARKS") == "1")
    available = {(family, size): len(paths) for pool in sources for family, size, paths in pool}
    print(f"fuzz sources: {available}; absent optional sources: "
          f"{[key for key in OPTIONAL_JUMPFREE_POOL if key not in available]}")
    rng = random.Random(seed0)
    n_cases = max(DEFAULT_CASES, int(os.environ.get("KAYROS_FUZZ_CASES", "0")))
    unsound = []
    unclaimed = []
    generated, solved, cold_certified, warm_certified, certified_pairs = (Counter() for _ in range(5))
    for c in range(n_cases):
        family, size, name, inst = random_case(rng, root, sources=sources)
        generated[family] += 1
        r = soundness(inst, seed=seed0 + c, tl_ils=5.0, tl_exact=30.0)
        tag = "OK " if r["sound"] else "*** UNSOUND"
        fmt = lambda v: f"{v:8.1f}" if v is not None else "    None"
        print(f"[{seed0}:{c:02d}] {family:10s} k={inst.instance.num_customers} "
              f"{name[:36]:36s} ILS={r['ils_cost']:8.1f} "
              f"cold={r['cold_status'][:4]}:{fmt(r['cold_value'])} "
              f"warm={r['warm_status'][:4]}:{fmt(r['warm_value'])} {tag}")
        if not r["sound"]:
            unsound.append((name, r["ils_cost"], r["cold_value"], r["warm_value"]))
        e = claims(inst, r["ils_exact_cost"], r["ils_routes"], tl_exact=30.0)
        print(f"[{seed0}:{c:02d}] solve_exact cold={e['cold_status']}:{e['cold_reason']} warm={e['warm_status']}:{e['warm_reason']} "
              f"{'OK ' if e['sound'] else '*** UNSOUND CLAIM'}")
        solved[family] += 1
        cold_certified[family] += e["cold_status"] == "optimal"
        warm_certified[family] += e["warm_status"] == "optimal"
        certified_pairs[family] += e["cold_status"] == e["warm_status"] == "optimal"
        if not e["sound"]:
            unclaimed.append((name, str(r["ils_exact_cost"]), str(e["cold_value"]), str(e["warm_value"])))
    for family, count in sorted(generated.items()):
        print(f"fuzz seed={seed0} family={family} generated={count} solved={solved[family]} "
              f"cold_certified={cold_certified[family]} warm_certified={warm_certified[family]} "
              f"certified_pairs={certified_pairs[family]}")
    assert sum(generated.values()) == n_cases and solved == generated
    assert sum(certified_pairs.values()) > 0, f"seed {seed0} exercised no cold/warm certified comparison"
    assert not unsound, f"unsound instances: {unsound}"
    assert not unclaimed, f"unsound claims of solve_exact: {unclaimed}"
