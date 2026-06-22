import importlib

import pytest


def test_event_viewer_data_imports_without_data_root(monkeypatch):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    import pykmc_tools.analysis._paths as paths
    importlib.reload(paths)
    mod = importlib.import_module("pykmc_tools.analysis.event_viewer.data")
    importlib.reload(mod)
    assert mod.find_simulations.__module__ == "pykmc_tools.analysis._sim_discovery"
    assert not hasattr(mod, "DATA_RESEARCH")
    assert not hasattr(mod, "KMC_ROOT")


def test_discover_runs_default_root_calls_data_research(monkeypatch, tmp_path):
    monkeypatch.setenv("PYKMC_KMC_ROOT", str(tmp_path))
    (tmp_path / "Data" / "Research").mkdir(parents=True)
    import pykmc_tools.analysis._paths as paths
    importlib.reload(paths)
    mod = importlib.import_module("pykmc_tools.analysis.event_viewer.data")
    importlib.reload(mod)
    assert isinstance(mod.discover_runs(), list)


def test_event_viewer_app_has_main():
    pytest.importorskip("dash")
    mod = importlib.import_module("pykmc_tools.analysis.event_viewer.app")
    assert callable(mod.main)


def test_scatter_palette_no_stale_families_ref():
    import pykmc_tools.analysis.event_viewer.scatter_palette as sp
    text = open(sp.__file__).read()
    assert "families.py" not in text
    assert sp.ALL_FAMILY_IDS
