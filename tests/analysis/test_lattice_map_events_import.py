"""Smoke test: lattice_map_events imports cleanly with no data root set."""
from __future__ import annotations

import inspect


def test_imports_without_data_root(monkeypatch):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    import pykmc_tools.analysis.lattice_map_events as lme

    assert lme.REQUIRED_POTENTIAL == "NiAlH"
    assert lme.NN1_DIST > 0.0
    for name in (
        "classify_event_from_row", "read_sim_config", "parse_pykmc_out",
        "generate_ideal_sites", "coarsen_event_type", "main",
    ):
        assert hasattr(lme, name), name


def test_cli_main_is_zero_arg():
    import pykmc_tools.analysis.lattice_map_events as lme

    sig = inspect.signature(lme.main)
    required = [
        p for p in sig.parameters.values()
        if p.default is inspect.Parameter.empty
        and p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)
    ]
    assert required == [], f"main() must take no required args, got {required}"
