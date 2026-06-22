"""Gate: pykmc-kmos-export console script + [kmos] extra are wired."""
from __future__ import annotations

import tomllib
from importlib import import_module
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def pyproject() -> dict:
    with (REPO_ROOT / "pyproject.toml").open("rb") as fh:
        return tomllib.load(fh)


def test_console_script_declared(pyproject):
    scripts = pyproject["project"]["scripts"]
    assert scripts.get("pykmc-kmos-export") == "pykmc_tools.analysis.kmos_export.cli:main"


def test_kmos_extra_declared(pyproject):
    extras = pyproject["project"]["optional-dependencies"]
    assert any(d.replace(" ", "").startswith("pydantic") for d in extras["kmos"])


def test_cli_main_is_callable():
    assert callable(import_module("pykmc_tools.analysis.kmos_export.cli").main)
