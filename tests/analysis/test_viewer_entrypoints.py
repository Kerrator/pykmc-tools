import importlib
import inspect
import tomllib
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]


def _zero_arg(fn) -> bool:
    sig = inspect.signature(fn)
    return not [
        p for p in sig.parameters.values()
        if p.default is inspect.Parameter.empty
        and p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)
    ]


def test_schematic_cli_entry_is_zero_arg():
    pytest.importorskip("matplotlib")
    cli = importlib.import_module("pykmc_tools.analysis.schematic_viewer.cli")
    assert _zero_arg(cli._cli)  # script target


def test_blender_prepare_main_zero_arg():
    mod = importlib.import_module("pykmc_tools.analysis.blender_viewer.prepare")
    assert callable(mod.main) and _zero_arg(mod.main)


def test_blender_showreel_main_zero_arg():
    mod = importlib.import_module("pykmc_tools.analysis.blender_viewer.showreel")
    assert callable(mod.main) and _zero_arg(mod.main)


def test_viewer_scripts_declared():
    scripts = tomllib.loads((REPO / "pyproject.toml").read_text())["project"]["scripts"]
    assert scripts["pykmc-event-viewer"] == "pykmc_tools.analysis.event_viewer.app:main"
    assert scripts["pykmc-event-viewer-simple"] == "pykmc_tools.analysis.event_viewer.simple:main"
    assert scripts["pykmc-schematic"] == "pykmc_tools.analysis.schematic_viewer.cli:_cli"
    assert scripts["pykmc-blender-prepare"] == "pykmc_tools.analysis.blender_viewer.prepare:main"
    assert scripts["pykmc-blender-showreel"] == "pykmc_tools.analysis.blender_viewer.showreel:main"
