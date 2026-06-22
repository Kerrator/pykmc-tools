from pathlib import Path

DOCS = Path(__file__).resolve().parents[2] / "docs" / "analysis"

EXPECTED = [
    "index.md", "classification/usage.md", "kmos_export/usage.md",
    "htst/usage.md", "event_viewer/usage.md", "blender_viewer/usage.md",
    "schematic_viewer/usage.md",
]


def test_expected_usage_docs_exist():
    missing = [p for p in EXPECTED if not (DOCS / p).is_file()]
    assert not missing, f"missing analysis docs: {missing}"


def test_docs_are_namespaced_not_internal():
    offenders = []
    for md in DOCS.rglob("*.md"):
        text = md.read_text(encoding="utf-8")
        for bad in ("python -m Analysis.", "from Analysis.", "import Analysis"):
            if bad in text:
                offenders.append(f"{md.name}: {bad}")
    assert not offenders, offenders


def test_no_unshipped_htst_module_ref():
    """HTST is documented as external; no doc may reference an htst module path."""
    for md in DOCS.rglob("*.md"):
        text = md.read_text(encoding="utf-8")
        assert "pykmc_tools.analysis.htst" not in text, f"{md.name} refs unshipped htst module"


def test_readme_lists_analysis():
    readme = (Path(__file__).resolve().parents[2] / "README.md").read_text(encoding="utf-8")
    assert "pykmc_tools.analysis" in readme, "README missing analysis tools entry"
    assert 'pip install ".[analysis]"' in readme
