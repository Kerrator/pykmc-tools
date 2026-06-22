"""kmos_export — translate the curated FCC event catalogue into kmos OTF Process descriptions.

Pipeline (research plan R0–R6):
    classified_events_with_families.csv      (existing curated catalogue)
              │
              ▼  R3+R5 translator
    list[ProcessDescriptor]                  (intermediate IR — schema.py)
              │
              ▼  R5 emitter
    kmos project file (Python or XML)        (kmos's native form)
              │
              ▼  kmos's own export-to-fortran
    compiled kmos binary                     (R6 cross-validation)

Public API (current — R1):
    from pykmc_tools.analysis.kmos_export import (
        ProcessDescriptor, ConditionDescriptor, ActionDescriptor,
        BystanderDescriptor, CoordOffset, SiteDescriptor,
        LatticeDescriptor, KmosProjectDescriptor,
    )

R3 added: translator + emitter for the `surface_1NN_inplane` pilot.
R5 will add: rate_formulas (per-bucket OTF Eas), build_kmos_project (full
catalogue), and the bystander-aware OTF processes.
"""
from __future__ import annotations

from pykmc_tools.analysis.kmos_export.lattice_fcc100 import (
    A_LAT_DEFAULT,
    LAYER_NAME,
    SITE_A,
    SITE_B,
    build_layer_descriptor,
    first_neighbours,
    populate_kmos_project,
)
from pykmc_tools.analysis.kmos_export.schema import (
    ActionDescriptor,
    BystanderDescriptor,
    ConditionDescriptor,
    CoordOffset,
    KmosProjectDescriptor,
    LatticeDescriptor,
    ProcessDescriptor,
    SiteDescriptor,
)
from pykmc_tools.analysis.kmos_export.translator import (
    FamilyEaSummary,
    emit_in_plane_processes,
    summarize_family,
    translate_pilot_surface_1NN,
)

__all__ = [
    "ActionDescriptor",
    "A_LAT_DEFAULT",
    "BystanderDescriptor",
    "ConditionDescriptor",
    "CoordOffset",
    "FamilyEaSummary",
    "KmosProjectDescriptor",
    "LAYER_NAME",
    "LatticeDescriptor",
    "ProcessDescriptor",
    "SITE_A",
    "SITE_B",
    "SiteDescriptor",
    "build_layer_descriptor",
    "emit_in_plane_processes",
    "first_neighbours",
    "populate_kmos_project",
    "summarize_family",
    "translate_pilot_surface_1NN",
]
