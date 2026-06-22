"""The three tracked classification config files ship inside the package."""
import json

from pykmc_tools.analysis import _paths


def test_audit_log_ships_at_locked_path():
    assert _paths.AUDIT_CSV.is_file()
    first = _paths.AUDIT_CSV.read_text(encoding="utf-8").splitlines()[0]
    assert first.startswith("composition,nvac,temp")


def test_adaptive_thresholds_is_valid_json():
    p = _paths.CLASSIFICATION_DIR / "adaptive_thresholds.json"
    assert p.is_file()
    json.loads(p.read_text(encoding="utf-8"))


def test_lattice_parameters_is_valid_json():
    p = _paths.CLASSIFICATION_DIR / "lattice_parameters.json"
    assert p.is_file()
    json.loads(p.read_text(encoding="utf-8"))
