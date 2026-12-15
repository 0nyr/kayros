"""Shared benchmark-resolution helpers for the test suite.

Suite-wide convention: every ``kayros.io.load_instance`` call in these tests
passes ``verify=True`` explicitly. The library default is ``False`` because it
is the solver's hot path, but the test suite is exactly where the check belongs:
it keeps the verification code path exercised on every run, and it turns a
corrupted or mismatched benchmark artifact into a test failure instead of a
silently wrong gate.
"""

import os
from pathlib import Path

import pytest


def benchmarks_root() -> Path | None:
    """MAMUT-routing benchmarks tree, from the standard lib env vars."""
    for var in ("MAMUT_ROUTING_BENCHMARKS_ROOT", "MAMUT_ROUTING_ROOT"):
        value = os.environ.get(var)
        if value:
            root = Path(value)
            if var == "MAMUT_ROUTING_ROOT":
                root = root / "benchmarks"
            if root.is_dir():
                return root
    if os.environ.get("KAYROS_REQUIRE_BENCHMARKS") == "1":
        raise pytest.UsageError("CI requires the archived MAMUT-routing tree")
    return None


def family_instances(problem_type: str, family: str, size_dirs: list[str]) -> list:
    """Instance paths for pytest parametrization; empty when benchmarks are absent."""
    root = benchmarks_root()
    if root is None:
        return []
    paths: list[Path] = []
    for size_dir in size_dirs:
        directory = root / problem_type / family / size_dir
        instances = sorted(directory.glob("*.vrp.json"))
        if not instances and os.environ.get("KAYROS_REQUIRE_BENCHMARKS") == "1":
            raise pytest.UsageError(f"No archived instances found in {directory}")
        paths.extend(instances)
    return paths


def blauth2024_instances(size_dir: str) -> list:
    """Converted Blauth2024 instances (M7 FleetCostDuration gates).

    The family is CC-BY-NC and not vendored with kayros: it resolves through
    KAYROS_BLAUTH2024_DIR (a directory of ``Blauth-<city>.vrp.json`` + ATF
    sidecars, e.g. a size dir of the converted preview tree) or, once the
    satellite repo is mounted, through the standard benchmarks tree. Empty
    when neither is reachable (tests skip).
    """
    env = os.environ.get("KAYROS_BLAUTH2024_DIR")
    if env:
        directory = Path(env)
        if directory.is_dir():
            return sorted(directory.glob("*.vrp.json"))
    return family_instances("TDVRPTW", "Blauth2024", [size_dir])


def require_benchmarks() -> None:
    if benchmarks_root() is None:
        pytest.skip(
            "MAMUT-routing benchmarks not found: set MAMUT_ROUTING_BENCHMARKS_ROOT "
            "(or MAMUT_ROUTING_ROOT) to the archived MAMUT-routing checkout"
        )


def pytest_sessionstart(session):
    """Catch missing cases even when a parameter list still has other entries."""
    if os.environ.get("KAYROS_REQUIRE_BENCHMARKS") != "1":
        return
    root = benchmarks_root() / "TDVRPTW"
    required = {
        "Dabia2013/n=25": ["C101", "C205", "R201"],
        "Dabia2013/n=50": ["RC107"],
        "Rifki2020/n=10": ["Rifki-1", "Rifki-16", "Rifki-18", "Rifki-25", "Rifki-30"],
        "Rifki2020/n=20": ["Rifki-2", "Rifki-16", "Rifki-18", "Rifki-22"],
        "Rifki2020/n=30": ["Rifki-14"],
        "Rifki2020/n=40": ["Rifki-23"],
        "Rifki2020/n=50": ["Rifki-17"],
    }
    for directory, names in required.items():
        for name in names:
            path = root / directory / f"{name}.vrp.json"
            if not path.is_file():
                raise pytest.UsageError(f"Missing archived regression fixture {path}")


@pytest.hookimpl(wrapper=True)
def pytest_runtest_makereport(item, call):
    """In CI only explicit conditional skips, such as the opt-in fuzz sweep, are expected."""
    report = yield
    if (
        os.environ.get("KAYROS_REQUIRE_BENCHMARKS") == "1"
        and report.skipped
        and item.get_closest_marker("skipif") is None
    ):
        report.outcome = "failed"
        report.longrepr = f"Unexpected skip in the required benchmark suite: {report.longrepr}"
    return report
