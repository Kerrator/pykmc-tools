"""Periodic System Generator — build periodic crystal structures.

Subcommands (``python -m pykmc_tools.periodic_system_generator <cmd>``):

- ``single-crystal`` — random substitutional alloys (FCC/BCC/diamond)
- ``grain-boundary`` — symmetric-tilt grain-boundary LAMMPS input sets
- ``slab``           — slabs with optional step edges
- ``minimize``       — LAMMPS CG minimization of generated structures
- ``vacancies``      — surface-vacancy variants of a slab
- ``bulk-defects``   — bulk cells with vacancies + <100> SIA dumbbells
"""

from .generate_single_crystal import (
    generate_positions,
    largest_remainder_counts,
    assign_types,
    compositions_from_config,
    write_lammps_data,
    LatticeConfig,
)
from .build_gb_inputs import main as build_gb_inputs

__all__ = [
    "generate_positions",
    "largest_remainder_counts",
    "assign_types",
    "compositions_from_config",
    "write_lammps_data",
    "build_gb_inputs",
    "LatticeConfig",
]
