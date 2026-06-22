"""
config.py — Unified configuration for the periodic system generator.

Edit THIS FILE ONLY to change material, composition, grain-boundary
orientation, potential, or simulation parameters.  Both the single-crystal
generator (generate_single_crystal.py) and the GB LAMMPS-input builder
(build_gb_inputs.py) import from here.

Style notes
-----------
- All lengths are in Angstrom (LAMMPS "metal" units).
- All masses are in g/mol (amu).
- Composition fractions are atomic fractions (0 to 1).
- Crystal orientations follow the Miller-index convention used by
  LAMMPS `lattice ... orient`.
"""

from __future__ import annotations
from typing import Dict, List, Optional

# =====================================================================
# 1. LATTICE
# =====================================================================
LATTICE = {
    "type": "fcc",        # "fcc" or "bcc"
    "a": 3.524,           # lattice parameter (Angstrom) — Ni
}

# Supercell dimensions (unit cells per direction)
# Used by the single-crystal generator; the GB script computes its own
# box from the orientation vectors and multiplier settings below.
SUPERCELL = {
    "nx": 8,
    "ny": 8,
    "nz": 3,
}

# =====================================================================
# 2. ELEMENTS AND MASSES
# =====================================================================
# Order defines LAMMPS atom-type numbering: type 1, 2, 3, ...
# The FIRST element is always the matrix / solvent.
ELEMENTS: List[str] = ["Ni"]

MASSES: Dict[str, float] = {
    "Ni": 58.6934,
    "Fe": 55.8450,
    "Cr": 51.9961,   # available if you switch to ternary
    "Al": 26.9815,
    "Si": 28.0855,   # diamond-cubic Si
    "Ge": 72.6300,   # diamond-cubic Ge
    "C":  12.0107,   # diamond C, graphite, etc.
    "Cu": 63.5460,
    "W":  183.8400,
}

# =====================================================================
# 3. COMPOSITION
# =====================================================================
# Three modes are supported.  Uncomment ONE block and comment the others.
#
# Mode A — binary_sweep:  vary one element from min_at to max_at (at.%)
# Mode B — ternary_grid:  simplex grid in step_at increments
# Mode C — explicit:      list of composition dicts {element: fraction}

COMPOSITION = {
    "mode": "explicit",

    # --- binary_sweep ---
    # "vary": "Fe",
    # "min_at": 5,
    # "max_at": 95,
    # "step_at": 5,

    # --- ternary_grid (uncomment & set mode above) ---
    # "step_at": 5,

    # --- explicit ---
    "list": [
        {"Ni": 1.0},
    ],
}

# =====================================================================
# 4. SINGLE-CRYSTAL SETTINGS
# =====================================================================
SINGLE_CRYSTAL = {
    "add_vacancy": False,      # no vacancy for slab systems
    "seed": 12345,             # base random seed
    "replicates": 1,           # independent random realisations per composition
    "outdir": "single_crystal_outputs",
}

# =====================================================================
# 5. GRAIN-BOUNDARY ORIENTATION
# =====================================================================
# Crystal directions that map onto sample X / Y / Z.
# Z is perpendicular to the GB plane.
# Sigma-5 <001> {310} symmetric tilt GB shown as default.
GB_ORIENTATION = {
    "crystal_1": {
        "x": [0, 3,  1],
        "y": [0, -1, 3],
        "z": [1, 0,  0],
    },
    "crystal_2": {
        "x": [0, 3, -1],
        "y": [0, 1,  3],
        "z": [1, 0,  0],
    },
    "label": "sigma5_001_310",   # used in output file names
}

# =====================================================================
# 6. GRAIN-BOUNDARY SIMULATION PARAMETERS
# =====================================================================
GB_PARAMS = {
    # Minimisation tolerances
    "etol": 1.0e-25,
    "ftol": 1.0e-25,
    "maxiter": 5000,
    "maxeval": 10000,

    # Supercell multiplier (how many periodic lengths in each direction)
    "xy_mult": 7,       # multiplier for in-plane (x, y)
    "z_mult": 5,        # multiplier for z (each grain slab)

    # Overlap-deletion sweep (fraction of nearest-neighbour distance)
    "overlap_frac_start": 1.0 / 3.0,
    "overlap_frac_end": 0.85,
    "overlap_step": 0.05,
    "overlap_both": True,     # sweep deletion in both directions

    # Output
    "outdir": "gb_outputs",
}

# =====================================================================
# 7. INTERATOMIC POTENTIAL
# =====================================================================
# Provide the LAMMPS commands that define the potential.
# The placeholder {type_string} will be replaced with the element list
# in type-ID order, e.g. "Ni Fe".
# If your EAM file requires specific ordering, adjust ELEMENTS above.
POTENTIAL = {
    "style": "eam/alloy",
    "file": "FeNiCrCoAl-heaweight.setfl",  # path relative to run directory
    "pair_coeff": "* * {potential_file} {type_string}",
    # Additional pair settings (optional)
    "extra_commands": [],
    # Example:
    # "extra_commands": ["pair_modify shift yes"],
}

# =====================================================================
# 8. COHESIVE ENERGY (for GB energy calculation)
# =====================================================================
# If set to None, the build script will generate an `in.find_minimum`
# routine that computes the cohesive energy automatically.
# Otherwise, provide a known value (eV/atom) to skip the search.
COHESIVE_ENERGY: Optional[float] = None   # e.g., -4.45 for Ni with this EAM

# =====================================================================
# 9. SLAB SETTINGS
# =====================================================================
# Used by `python -m pykmc_tools.periodic_system_generator slab`
# Generates a slab from the single-crystal bulk with surface + step edge.
SLAB = {
    "surface": [0, 0, 1],          # Miller index for surface normal (001)
    "orientation": "110",           # "100" (standard cubic) or "110" (close-packed rows along x)
    "vacuum": 40.0,                 # vacuum thickness above slab (Angstrom)
    "step_edge": False,             # flat surface (no step edge)
    "step_fraction": 0.5,           # fraction of top layer to remove (if step_edge=True)
    "step_direction": "x",          # "x", "y", or "diagonal" (with orientation=110, x-cut = [110] step)
    "n_fixed_layers": 3,            # number of bottom layers (for reference/LAMMPS fix)
    "boundary": "p p p",            # LAMMPS boundary conditions
    "outdir": "slab_outputs",
}

# =====================================================================
# 10. MINIMIZATION SETTINGS
# =====================================================================
# Used by `python -m pykmc_tools.periodic_system_generator minimize`
# Runs LAMMPS CG minimization on generated .data files.
MINIMIZE = {
    "potential_file": None,                         # REQUIRED: pass --potential or set your EAM potential path
    "pair_style": "eam/alloy",                   # LAMMPS pair_style
    "etol": 1e-10,                               # energy tolerance
    "ftol": 1e-12,                               # force tolerance
    "maxiter": 10000,                            # max CG iterations
    "maxeval": 10000,                            # max force evaluations
}

# =====================================================================
# 11. VACANCY SETTINGS
# =====================================================================
# Used by `python -m pykmc_tools.periodic_system_generator vacancies`
# Creates surface vacancy variants from slab structures.
VACANCIES = {
    "nvac_list": [1],                  # just 1 vacancy for basin validation
    "seed": 42,                        # random seed for reproducibility
    "layer_tol": 0.5,                  # Angstrom tolerance for top-layer detection
}

# =====================================================================
# 12. BULK DEFECTS SETTINGS
# =====================================================================
# Used by `python -m pykmc_tools.periodic_system_generator bulk-defects`
# Builds a large periodic FCC Ni cube with 4 monovacancies + 4 <100>
# split-dumbbell self-interstitials (SIAs), one defect near each octant
# center (box cut at 0.5x/0.5y/0.5z).  Vac/SIA are assigned by a 3-D
# checkerboard parity rule so like defects stay maximally separated.
# Default 20x20x20 cells -> 32000 perfect atoms; 4 vac + 4 SIA nets to
# 32000 atoms in a 70.48 A cube.
BULK_DEFECTS = {
    # --- lattice / supercell ---
    "lat_type": "fcc",          # "fcc" | "bcc" | "diamond"
    "element": "Ni",            # single chemical symbol; must be in MASSES
    "a": 3.524,                 # lattice parameter (Angstrom); Ni-FCC default
    "ncell": 20,                # cells per axis -> 4*20^3 = 32000 perfect FCC atoms
    "orientation": "100",       # must be "100" for the 32000 count (FCC only)

    # --- defect placement ---
    "assignment": "checkerboard",  # "checkerboard" (fixed 4+4, octant parity)
                                   # or "random" (n_vacancies + n_sia, PBC min_sep)
    "octant_cut": 0.5,          # checkerboard: single cut per axis -> 0.25/0.75 centres
    "n_vacancies": 4,           # random mode: number of vacancies (checkerboard: ignored, always 4)
    "n_sia": 4,                 # random mode: number of SIAs        (checkerboard: ignored, always 4)
    "min_sep": 15.0,            # random mode: min PBC pair separation (Angstrom)

    # --- SIA dumbbell ---
    "sia_direction": "z",       # "x"|"y"|"z", a Miller index like "110"/"111",
                                # a vector like "1,2,0", or "cycle" (x/y/z per SIA)
    "half_sep": 0.9,            # +/- half-separation along sia_direction (Angstrom)

    # --- determinism ---
    "seed": 12345,              # RNG seed for random mode (ignored for checkerboard)

    # --- optional LAMMPS relaxation (LKB potential) ---
    "relax": False,             # CG-minimize before use (needs LAMMPS + --potential); enable with --relax
    "write_lammps_data": True,  # needed when relax=True
    # EAM potential for --relax (set to your own; relative paths resolve from cwd):
    "potential_file": None,     # REQUIRED for --relax: pass --potential or set your EAM path
    "pair_style": "eam/alloy",  # an .eam file may still use the eam/alloy pair style
    "etol": 1e-10,
    "ftol": 1e-12,
    "maxiter": 10000,
    "maxeval": 10000,

    # --- output ---
    "outdir": "bulk_defects_outputs/Ni_fcc_32000at_4vac+4sia",
}
