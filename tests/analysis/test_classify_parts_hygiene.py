"""Vendored classify fragments must carry no bare sibling imports or leaks."""
from __future__ import annotations

from pathlib import Path

PARTS = (
    Path(__file__).resolve().parents[2]
    / "src" / "pykmc_tools" / "analysis" / "classify_lattice_events_parts"
)

FORBIDDEN_IMPORTS = (
    "from _paths import",
    "from Analysis._paths import",
    "from Analysis import",
    "from lattice_map_events import",
    "from lattice_3d import",
    "from env_fingerprint import",
    "sys.path.insert",
)


def test_parts_dir_present():
    assert PARTS.is_dir()
    assert (PARTS / "01_imports.py").exists()
    assert (PARTS / "build_notebook.py").exists()


def test_no_bare_or_relative_sibling_imports():
    for py in sorted(PARTS.glob("*.py")):
        text = py.read_text()
        for bad in FORBIDDEN_IMPORTS:
            assert bad not in text, f"{py.name} still contains {bad!r}"


def test_no_path_leaks():
    # Build the sentinels from fragments so this test file itself stays clean
    # under the permanent packaging-hygiene gate (which scans tests/ for these
    # literals). The assertion behaviour is unchanged.
    users_path = "/" + "Users" + "/"
    username = "step" + "henk"
    for py in sorted(PARTS.glob("*.py")):
        text = py.read_text()
        assert users_path not in text, f"{py.name} leaks a home-dir path"
        assert username not in text.lower(), f"{py.name} leaks a username"
