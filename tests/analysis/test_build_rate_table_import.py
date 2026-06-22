"""build_rate_table must import with no data root, and resolve it lazily."""
from __future__ import annotations

import pytest


def test_import_without_data_root(monkeypatch):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    import pykmc_tools.analysis.build_rate_table as brt

    assert hasattr(brt, "main")
    assert brt.BARRIER_CUTOFF > 0.0


def test_data_root_resolution_is_lazy(monkeypatch, tmp_path):
    """main() with no resolvable data root must raise the clear _paths error,
    not a NameError/ImportError at module load."""
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    import pykmc_tools.analysis._paths as paths
    paths.set_data_root(None)
    monkeypatch.setattr(paths, "_AUTODETECT_START", tmp_path)  # no Data/Research ancestor
    import pykmc_tools.analysis.build_rate_table as brt

    with pytest.raises(RuntimeError, match="PYKMC_KMC_ROOT"):
        brt.main()
