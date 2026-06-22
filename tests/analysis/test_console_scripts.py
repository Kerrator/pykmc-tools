"""The two M1 console-script targets must resolve to zero-arg callables."""
from __future__ import annotations

import importlib
import inspect
import tomllib
from pathlib import Path

import pytest


@pytest.mark.parametrize(
    "module_path, func",
    [
        ("pykmc_tools.analysis.lattice_map_events", "main"),
        ("pykmc_tools.analysis.build_rate_table", "main"),
    ],
)
def test_entry_point_is_zero_arg_callable(module_path, func):
    fn = getattr(importlib.import_module(module_path), func)
    assert callable(fn)
    sig = inspect.signature(fn)
    required = [
        p for p in sig.parameters.values()
        if p.default is inspect.Parameter.empty
        and p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)
    ]
    assert required == [], f"{module_path}:{func} needs args: {required}"


def test_console_scripts_declared_in_pyproject():
    pyproject = Path(__file__).resolve().parents[2] / "pyproject.toml"
    scripts = tomllib.loads(pyproject.read_text())["project"]["scripts"]
    assert scripts["pykmc-classify-events"] == "pykmc_tools.analysis.lattice_map_events:main"
    assert scripts["pykmc-build-rate-table"] == "pykmc_tools.analysis.build_rate_table:main"
