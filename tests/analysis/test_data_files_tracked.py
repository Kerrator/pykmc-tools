"""Spec item ".gitignore additions": shipped non-.py data files must be git-tracked."""
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SHIPPED_DATA = [
    "src/pykmc_tools/analysis/lattice_event_classification/adaptive_thresholds.json",
    "src/pykmc_tools/analysis/lattice_event_classification/lattice_parameters.json",
    "src/pykmc_tools/analysis/lattice_event_classification/audit_log.csv",
]


def _is_tracked(rel: str) -> bool:
    r = subprocess.run(
        ["git", "ls-files", "--error-unmatch", rel],
        cwd=REPO, capture_output=True, text=True,
    )
    return r.returncode == 0


def test_config_files_tracked():
    missing = [p for p in SHIPPED_DATA if (REPO / p).is_file() and not _is_tracked(p)]
    assert not missing, f"shipped config not git-tracked (check .gitignore): {missing}"
