import importlib

import pytest

SUBPACKAGES = [
    "pykmc_tools.analysis",
    "pykmc_tools.analysis._paths",
    "pykmc_tools.analysis.lattice_3d",
    "pykmc_tools.analysis.env_fingerprint",
    "pykmc_tools.analysis.lattice_map_events",
    "pykmc_tools.analysis.build_rate_table",
    "pykmc_tools.analysis.kmos_export.schema",
    "pykmc_tools.analysis.kmos_export.cli",
    "pykmc_tools.analysis.event_viewer.data",
    "pykmc_tools.analysis.event_viewer.app",
    "pykmc_tools.analysis.schematic_viewer.cli",
    "pykmc_tools.analysis.blender_viewer.prepare",
    "pykmc_tools.analysis.blender_viewer.showreel",
]


@pytest.mark.parametrize("mod", SUBPACKAGES)
def test_imports_with_data_root_unset(monkeypatch, mod):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    importlib.import_module(mod)


def test_data_root_error_is_clear(monkeypatch):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    from pykmc_tools.analysis import _paths
    _paths.set_data_root(None)
    monkeypatch.setattr(_paths, "_AUTODETECT_START", _paths.Path("/nonexistent/x"))
    with pytest.raises(RuntimeError, match="PYKMC_KMC_ROOT"):
        _paths.data_research()
