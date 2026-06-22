#!/usr/bin/env python3
"""
vacancies.py
============
Create surface vacancy variants from minimized (or unminimized) slab structures.

For each ``.xyz`` file in the input directory, identifies the topmost atomic
layer and creates variants with 1-N surface atoms removed.  Vacancy selection
uses a seeded RNG so that the 1-vacancy variant is always a subset of the
2-vacancy variant, etc.

Usage
-----
    python -m pykmc_tools.periodic_system_generator vacancies
    python -m pykmc_tools.periodic_system_generator vacancies --indir path/to/structures
    python -m pykmc_tools.periodic_system_generator vacancies --nvac 1 5 10
    python -m pykmc_tools.periodic_system_generator vacancies --seed 42
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from ase.io import read as ase_read
from ase.io import write as ase_write

from . import config as cfg


def find_surface_atoms(atoms, layer_tol: float = 0.5) -> list[int]:
    """Find indices of atoms in the topmost layer of a slab.

    Parameters
    ----------
    atoms : ase.Atoms
        Slab structure.
    layer_tol : float
        Tolerance (Angstrom) for grouping atoms into the top layer.

    Returns
    -------
    list[int]
        Indices of surface atoms.
    """
    z = atoms.positions[:, 2]
    z_max = z.max()
    surface_mask = z > (z_max - layer_tol)
    return np.where(surface_mask)[0].tolist()


def create_vacancy_variants(
    xyz_path: str | Path,
    nvac_list: list[int],
    seed: int = 42,
    layer_tol: float = 0.5,
) -> list[str]:
    """Create vacancy variants from a slab structure.

    Parameters
    ----------
    xyz_path : str or Path
        Path to slab XYZ file.
    nvac_list : list[int]
        List of vacancy counts to create.
    seed : int
        Random seed for reproducibility.
    layer_tol : float
        Tolerance for identifying the top layer.

    Returns
    -------
    list[str]
        Paths to generated XYZ files.
    """
    xyz_path = Path(xyz_path)
    atoms = ase_read(str(xyz_path))
    surface_indices = find_surface_atoms(atoms, layer_tol=layer_tol)
    n_surface = len(surface_indices)

    outdir = xyz_path.parent
    basename = xyz_path.stem
    # Strip suffixes like "_minimized" or "_base"
    for suffix in ("_base", "_minimized"):
        if basename.endswith(suffix):
            basename = basename[: -len(suffix)]

    output_files: list[str] = []
    for nvac in nvac_list:
        if nvac > n_surface:
            print(
                f"  WARNING: {nvac} vacancies requested but only {n_surface} "
                f"surface atoms in {xyz_path.name}. Skipping."
            )
            continue

        # Use a fresh RNG per nvac so 1-vac is always a subset of 2-vac etc.
        rng = np.random.default_rng(seed)
        shuffled = rng.permutation(surface_indices)
        remove_indices = sorted(shuffled[:nvac], reverse=True)

        slab_vac = atoms.copy()
        del slab_vac[remove_indices]

        outfile = outdir / f"{basename}_{nvac}vac.xyz"
        ase_write(str(outfile), slab_vac)
        output_files.append(str(outfile))
        print(
            f"  Created {nvac}-vacancy variant: {len(slab_vac)} atoms -> {outfile.name}"
        )

    return output_files


def main() -> None:
    vac_cfg = cfg.VACANCIES

    parser = argparse.ArgumentParser(
        description="Create surface vacancy variants from slab structures"
    )
    parser.add_argument(
        "--indir", type=str, default=None,
        help="Directory containing .xyz files (default: config.SLAB['outdir'])",
    )
    parser.add_argument(
        "--nvac", type=int, nargs="+",
        default=None,
        help="Vacancy counts to create (default: from config.VACANCIES)",
    )
    parser.add_argument(
        "--seed", type=int, default=None,
        help="Random seed (default: from config.VACANCIES)",
    )
    args = parser.parse_args(sys.argv[2:])

    indir = Path(args.indir) if args.indir else Path(cfg.SLAB["outdir"])
    nvac_list = args.nvac or vac_cfg["nvac_list"]
    seed = args.seed if args.seed is not None else vac_cfg["seed"]
    layer_tol = float(vac_cfg.get("layer_tol", 0.5))

    if not indir.exists():
        sys.exit(f"ERROR: directory {indir} does not exist")

    print("=" * 60)
    print("Creating surface vacancy variants")
    print(f"Input directory: {indir}")
    print(f"Vacancy counts: {nvac_list}")
    print(f"Seed: {seed}")
    print("=" * 60)

    # Find .xyz files recursively — prefer *_minimized.xyz, skip existing *_vac.xyz
    xyz_files = sorted(
        f for f in indir.glob("**/*.xyz")
        if "vac" not in f.stem
    )

    # If there are minimized versions, use only those
    minimized = [f for f in xyz_files if "_minimized" in f.stem]
    if minimized:
        xyz_files = minimized

    if not xyz_files:
        print(f"No .xyz files found in {indir}")
        return

    for xyz_file in xyz_files:
        print(f"\n--- {xyz_file.name} ---")
        atoms = ase_read(str(xyz_file))
        surface_indices = find_surface_atoms(atoms, layer_tol=layer_tol)
        print(f"  Base structure: {len(atoms)} atoms, {len(surface_indices)} surface atoms")
        create_vacancy_variants(xyz_file, nvac_list, seed=seed, layer_tol=layer_tol)

    print(f"\n{'=' * 60}")
    print("Surface vacancy creation complete.")
    print("=" * 60)


if __name__ == "__main__":
    main()
