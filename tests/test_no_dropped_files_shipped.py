from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCAN = ("src", "docs", "examples", "tests")

FORBIDDEN_NAMES = {
    "PRESENTATION_PLAN.md", "classify_lattice_events_executed.ipynb",
    "families.py", "family_assignment.py", "build_family_rate_table.py",
    "compare_family_vs_current.py", "export_hybrid_event_actions.py",
}
FORBIDDEN_DIR_PARTS = {"hybrid_actions", "dissolution", "_archive",
                       "renders", "canonical_kappa_archive"}


def _iter():
    for d in SCAN:
        root = ROOT / d
        if root.exists():
            yield from root.rglob("*")


def test_excluded_files_absent():
    bad = []
    for p in _iter():
        if p.is_file() and p.name in FORBIDDEN_NAMES:
            bad.append(str(p.relative_to(ROOT)))
        if p.is_dir() and p.name in FORBIDDEN_DIR_PARTS:
            bad.append(str(p.relative_to(ROOT)) + "/")
    assert not bad, f"spec-excluded artifacts present: {bad}"


def test_no_agent_md_shipped():
    leaked = [str(p.relative_to(ROOT)) for p in _iter()
              if p.is_file() and p.name == "AGENT.md"]
    assert not leaked, f"internal AGENT.md leaked: {leaked}"
