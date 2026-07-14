import json
from pathlib import Path

import pytest

EX = Path(__file__).resolve().parents[2] / "examples" / "analysis"
NOTEBOOKS = ["classify_lattice_events.ipynb", "event_viewer.ipynb", "simple_event_viewer.ipynb"]
BANNED_IMPORTS = ("from Analysis.", "import Analysis", "Analysis._paths",
                  "from _paths", "from lattice_map_events", "from lattice_3d",
                  "from env_fingerprint", "sys.path.insert")


@pytest.mark.parametrize("name", NOTEBOOKS)
def test_notebook_exists(name):
    assert (EX / name).is_file(), f"missing example notebook {name}"


@pytest.mark.parametrize("name", NOTEBOOKS)
def test_notebook_outputs_stripped(name):
    nb = json.loads((EX / name).read_text(encoding="utf-8"))
    for cell in nb.get("cells", []):
        if cell.get("cell_type") == "code":
            assert cell.get("outputs", []) == [], f"{name}: code cell has outputs"
            assert cell.get("execution_count") is None, f"{name}: execution_count set"


@pytest.mark.parametrize("name", NOTEBOOKS)
def test_notebook_imports_namespaced(name):
    src = "".join(
        "".join(c.get("source", []))
        for c in json.loads((EX / name).read_text(encoding="utf-8")).get("cells", [])
    )
    hits = [b for b in BANNED_IMPORTS if b in src]
    assert not hits, f"{name}: stale imports {hits}"
