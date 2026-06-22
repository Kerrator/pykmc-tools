"""Discover simulation directories in the Research nested hierarchy.

Structure: {composition}/{nvac}vac/T{temp}/{coloring}/

Usage:
    from pykmc_tools.analysis._sim_discovery import find_simulations, sim_label

    for sim in find_simulations(Path(".")):
        print(sim_label(sim), sim.path)
"""

from pathlib import Path
from typing import NamedTuple


class SimInfo(NamedTuple):
    """Metadata for a simulation directory."""

    path: Path
    composition: str  # e.g. "100Ni", "95Ni_5Fe"
    n_vacancies: int  # e.g. 5
    temperature: float  # e.g. 400.0
    coloring: str  # e.g. "full", "grey", "unknown"


SIM_MARKER_FILES = ["trajkmc.xyz", "input.in", "reference_table.pickle"]

SKIP_DIRS = {
    "cluster_scripts",
    "templates",
    "analysis",
    ".ipynb_checkpoints",
    "__pycache__",
}


def find_simulations(research_dir: Path) -> list[SimInfo]:
    """Walk the 4-level hierarchy and return all simulation directories.

    Expects: research_dir/{composition}/{nvac}vac/T{temp}/{coloring}/
    """
    sims = []
    for comp_dir in sorted(research_dir.iterdir()):
        if not comp_dir.is_dir() or comp_dir.name in SKIP_DIRS:
            continue
        if comp_dir.name.startswith("."):
            continue
        # Must look like a composition directory
        if not any(c.isdigit() for c in comp_dir.name):
            continue

        for nvac_dir in sorted(comp_dir.iterdir()):
            if not nvac_dir.is_dir() or "vac" not in nvac_dir.name:
                continue

            for temp_dir in sorted(nvac_dir.iterdir()):
                if not temp_dir.is_dir() or not temp_dir.name.startswith("T"):
                    continue

                for color_dir in sorted(temp_dir.iterdir()):
                    if not color_dir.is_dir():
                        continue
                    if not any((color_dir / f).exists() for f in SIM_MARKER_FILES):
                        continue

                    try:
                        nvac = int(nvac_dir.name.replace("vac", ""))
                        temp = float(temp_dir.name.replace("T", ""))
                    except ValueError:
                        continue

                    sims.append(
                        SimInfo(
                            path=color_dir,
                            composition=comp_dir.name,
                            n_vacancies=nvac,
                            temperature=temp,
                            coloring=color_dir.name,
                        )
                    )
    return sims


def sim_label(sim: SimInfo) -> str:
    """Human-readable label for a simulation (for display, filtering, dict keys)."""
    return f"{sim.composition}_{sim.n_vacancies}vac_T{int(sim.temperature)}_{sim.coloring}"


def sim_relpath(sim: SimInfo, research_dir: Path) -> str:
    """Relative path from research_dir (for summary.json dirname field)."""
    return str(sim.path.relative_to(research_dir))
