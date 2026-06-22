"""pyproject.toml carries the analysis extras, package-data, and requires-python."""
import ast
import os
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
PYPROJECT = REPO / "pyproject.toml"


def _cfg():
    return tomllib.loads(PYPROJECT.read_text(encoding="utf-8"))


def test_extras_present_and_correct():
    extras = _cfg()["project"]["optional-dependencies"]
    assert set(extras["analysis"]) == {"pandas", "scipy", "matplotlib", "scikit-learn"}
    # viewer includes the analysis set at install time (spec: "plus analysis").
    assert set(extras["viewer"]) == {
        "dash", "plotly", "pandas", "scipy", "matplotlib", "scikit-learn",
    }
    assert extras["kmos"] == ["pydantic>=2"]
    assert extras["blender"] == []
    assert set(extras["notebook"]) == {"ipywidgets", "nbformat", "ipython"}
    assert extras["dev"] == ["pytest"]


def test_all_extra_is_union():
    extras = _cfg()["project"]["optional-dependencies"]
    union = set()
    for name in ("analysis", "viewer", "kmos", "blender", "notebook"):
        union.update(extras[name])
    assert set(extras["all"]) == union


def test_no_networkx_anywhere():
    assert "networkx" not in PYPROJECT.read_text(encoding="utf-8").lower()


def test_package_data_includes_config_and_assets():
    pd = _cfg()["tool"]["setuptools"]["package-data"]
    assert pd["pykmc_tools.analysis"] == [
        "lattice_event_classification/*.json",
        "lattice_event_classification/*.csv",
    ]
    assert pd["pykmc_tools.analysis.event_viewer"] == ["assets/*"]


def test_requires_python_stays_39():
    assert _cfg()["project"]["requires-python"] == ">=3.9"


def test_shipset_parses_under_39_grammar():
    """Re-runnable proof of the requires-python verdict."""
    pkg = REPO / "src" / "pykmc_tools" / "analysis"
    for root, _dirs, files in os.walk(pkg):
        for fn in files:
            if not fn.endswith(".py"):
                continue
            p = Path(root) / fn
            ast.parse(p.read_text(encoding="utf-8"), filename=str(p),
                      feature_version=(3, 9))
