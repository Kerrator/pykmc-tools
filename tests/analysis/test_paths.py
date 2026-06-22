"""Locked-API tests for pykmc_tools.analysis._paths lazy data-root resolution."""
import importlib

import pytest

MOD = "pykmc_tools.analysis._paths"


@pytest.fixture
def paths(monkeypatch):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    m = importlib.import_module(MOD)
    importlib.reload(m)
    m.set_data_root(None)
    return m


def test_import_succeeds_without_data_root(paths):
    assert paths.__name__ == MOD
    assert not hasattr(paths, "KMC_ROOT")
    assert not hasattr(paths, "DATA_RESEARCH")


def test_eager_constants_present(paths):
    assert paths.A_NI == pytest.approx(3.524)
    assert paths.BARRIER_CUTOFF == pytest.approx(1.2)
    assert paths.REQUIRED_POTENTIAL == "NiAlH"
    assert paths.NN1_DIST == pytest.approx(3.524 / (2 ** 0.5))
    assert paths.NN2_DIST == pytest.approx(3.524)
    assert paths.CONFIG.lattice_constant_A == pytest.approx(3.524)


def test_classification_paths_are_package_relative(paths):
    assert paths.ANALYSIS_ROOT.name == "analysis"
    assert paths.CLASSIFICATION_DIR == paths.ANALYSIS_ROOT / "lattice_event_classification"
    assert paths.AUDIT_CSV == paths.CLASSIFICATION_DIR / "audit_log.csv"
    assert paths.CLASSIFIED_CSV.name == "classified_events.csv"
    assert paths.CLASSIFIED_WITH_FAMILIES_CSV.name == "classified_events_with_families.csv"


def test_kmc_root_raises_clear_error_when_unresolvable(paths, monkeypatch, tmp_path):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    paths.set_data_root(None)
    monkeypatch.setattr(paths, "_AUTODETECT_START", tmp_path)
    with pytest.raises(RuntimeError, match="PYKMC_KMC_ROOT"):
        paths.kmc_root()
    with pytest.raises(RuntimeError, match="PYKMC_KMC_ROOT"):
        paths.data_research()


def test_env_var_resolves_data_root(paths, monkeypatch, tmp_path):
    (tmp_path / "Data" / "Research").mkdir(parents=True)
    monkeypatch.setenv("PYKMC_KMC_ROOT", str(tmp_path))
    paths.set_data_root(None)
    assert paths.kmc_root() == tmp_path.resolve()
    assert paths.data_research() == tmp_path.resolve() / "Data" / "Research"


def test_env_var_without_data_research_raises(paths, monkeypatch, tmp_path):
    monkeypatch.setenv("PYKMC_KMC_ROOT", str(tmp_path))
    paths.set_data_root(None)
    with pytest.raises(RuntimeError, match="Data/Research"):
        paths.kmc_root()


def test_explicit_override_wins_over_env(paths, monkeypatch, tmp_path):
    env_root = tmp_path / "env"
    (env_root / "Data" / "Research").mkdir(parents=True)
    override = tmp_path / "override"
    (override / "Data" / "Research").mkdir(parents=True)
    monkeypatch.setenv("PYKMC_KMC_ROOT", str(env_root))
    paths.set_data_root(override)
    assert paths.kmc_root() == override.resolve()


def test_set_data_root_none_clears_override(paths, monkeypatch, tmp_path):
    # Put the override tree under a subdir so tmp_path itself stays clean —
    # otherwise the autodetect walk from tmp_path/"nowhere" finds this
    # Data/Research via its tmp_path parent and never raises.
    root = tmp_path / "root"
    (root / "Data" / "Research").mkdir(parents=True)
    paths.set_data_root(root)
    assert paths.kmc_root() == root.resolve()
    paths.set_data_root(None)
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)
    monkeypatch.setattr(paths, "_AUTODETECT_START", tmp_path / "nowhere")
    with pytest.raises(RuntimeError):
        paths.kmc_root()
