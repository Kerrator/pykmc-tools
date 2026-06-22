"""event_viewer assets must ship: present on disk, declared in package-data, git-tracked."""
import subprocess
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ASSETS = REPO / "src" / "pykmc_tools" / "analysis" / "event_viewer" / "assets"
EXPECTED = {"keyboard.js", "scatter_move_types.css", "style.css", "tokens.css"}


def test_assets_present():
    assert ASSETS.is_dir()
    assert EXPECTED.issubset({p.name for p in ASSETS.iterdir()})


def test_assets_in_package_data():
    cfg = tomllib.loads((REPO / "pyproject.toml").read_text())
    pd = cfg["tool"]["setuptools"]["package-data"]
    assert pd["pykmc_tools.analysis.event_viewer"] == ["assets/*"]


def test_assets_git_tracked():
    for name in EXPECTED:
        rel = f"src/pykmc_tools/analysis/event_viewer/assets/{name}"
        r = subprocess.run(["git", "ls-files", "--error-unmatch", rel],
                           cwd=REPO, capture_output=True, text=True)
        assert r.returncode == 0, f"{rel} not git-tracked"
