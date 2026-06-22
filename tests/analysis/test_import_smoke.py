"""Clean-room import smoke test for the analysis subpackage."""
import importlib


def test_import_analysis_package_without_data_root(monkeypatch):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    mod = importlib.import_module("pykmc_tools.analysis")
    assert mod.__doc__ is not None
    assert hasattr(mod, "__all__")
