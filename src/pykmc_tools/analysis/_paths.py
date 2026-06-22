"""Central path resolution for the analysis subpackage.

Eager attributes (``KMCConfig``, ``CONFIG``, the ``*_DIST``/``BARRIER_CUTOFF``
constants, and the ``ANALYSIS_ROOT``-relative classification paths) resolve at
import and never touch the KMC data root, so ``import pykmc_tools.analysis`` and
every submodule import succeed in a clean room with no data on disk.

Only the data-root values are lazy. Resolution order, evaluated when
``kmc_root()`` / ``data_research()`` is called:

1. an explicit override set via :func:`set_data_root`,
2. the ``PYKMC_KMC_ROOT`` environment variable (a tree containing
   ``Data/Research/``),
3. ancestor auto-detect: walk up from this file until a ``Data/Research/``
   sibling is found.

If none succeeds, a clear :class:`RuntimeError` is raised telling the caller to
set ``PYKMC_KMC_ROOT``.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class KMCConfig:
    """Physical + analysis parameters for one dataset (FCC(100) Ni defaults)."""

    lattice_constant_A: float = 3.524
    barrier_cutoff_eV: float = 1.2
    required_potential: str = "NiAlH"

    @property
    def nn1_dist(self) -> float:
        return self.lattice_constant_A / math.sqrt(2)

    @property
    def nn2_dist(self) -> float:
        return self.lattice_constant_A


CONFIG: KMCConfig = KMCConfig()

A_NI: float = CONFIG.lattice_constant_A
NN1_DIST: float = CONFIG.nn1_dist
NN2_DIST: float = CONFIG.nn2_dist
BARRIER_CUTOFF: float = CONFIG.barrier_cutoff_eV
REQUIRED_POTENTIAL: str = CONFIG.required_potential

ANALYSIS_ROOT: Path = Path(__file__).resolve().parent
CLASSIFICATION_DIR: Path = ANALYSIS_ROOT / "lattice_event_classification"
CLASSIFIED_CSV: Path = CLASSIFICATION_DIR / "classified_events.csv"
CLASSIFIED_WITH_FAMILIES_CSV: Path = (
    CLASSIFICATION_DIR / "classified_events_with_families.csv"
)
AUDIT_CSV: Path = CLASSIFICATION_DIR / "audit_log.csv"

# --- Lazy data-root resolution -------------------------------------------------

_DATA_ROOT_OVERRIDE: "Path | None" = None
_AUTODETECT_START: Path = Path(__file__).resolve()


def set_data_root(path: "str | os.PathLike[str] | None") -> None:
    """Set (or, with ``None``, clear) the explicit KMC data-root override."""
    global _DATA_ROOT_OVERRIDE
    _DATA_ROOT_OVERRIDE = None if path is None else Path(path).expanduser().resolve()


def kmc_root() -> Path:
    """Resolve the KMC root (a tree containing ``Data/Research/``).

    Order: explicit override -> ``PYKMC_KMC_ROOT`` env -> ancestor autodetect.
    Raises :class:`RuntimeError` with a clear message if none resolves.
    """
    if _DATA_ROOT_OVERRIDE is not None:
        return _DATA_ROOT_OVERRIDE
    env = os.environ.get("PYKMC_KMC_ROOT")
    if env:
        p = Path(env).expanduser().resolve()
        if (p / "Data" / "Research").is_dir():
            return p
        raise RuntimeError(
            f"PYKMC_KMC_ROOT={env!r} does not contain a Data/Research/ directory."
        )
    for parent in _AUTODETECT_START.parents:
        if (parent / "Data" / "Research").is_dir():
            return parent
    raise RuntimeError(
        "Could not locate the KMC data root. Set PYKMC_KMC_ROOT to the "
        "directory containing Data/Research/, or call "
        "pykmc_tools.analysis._paths.set_data_root(...)."
    )


def data_research() -> Path:
    """Return ``kmc_root() / 'Data' / 'Research'``."""
    return kmc_root() / "Data" / "Research"
