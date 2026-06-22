"""kmos_export must import clean-room (no kmos, no data root) and be namespace-clean."""
from __future__ import annotations

from pathlib import Path

PKG = (
    Path(__file__).resolve().parents[2]
    / "src" / "pykmc_tools" / "analysis" / "kmos_export"
)


def test_no_old_namespace_in_source():
    for py in PKG.glob("*.py"):
        assert "Analysis." not in py.read_text(), f"{py.name} still references Analysis."


def test_import_without_kmos_or_data_root(monkeypatch):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    import importlib

    k = importlib.import_module("pykmc_tools.analysis.kmos_export")
    assert hasattr(k, "translate_pilot_surface_1NN")
    assert hasattr(k, "KmosProjectDescriptor")
    from pykmc_tools.analysis.kmos_export.cli import main
    from pykmc_tools.analysis.kmos_export.emitter import (
        coord_to_kmos_str, descriptor_to_kmos_project,
    )
    from pykmc_tools.analysis.kmos_export.lattice_fcc100 import (
        build_layer_descriptor, first_neighbours,
    )
    assert callable(main)
    assert callable(descriptor_to_kmos_project) and callable(coord_to_kmos_str)
    assert callable(build_layer_descriptor) and callable(first_neighbours)
