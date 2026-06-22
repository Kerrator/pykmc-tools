#!/usr/bin/env python3
"""
generate_slab.py
================
Build a slab with an optional monatomic step edge from a random
substitutional alloy on an FCC (or BCC) lattice.

Reuses the bulk lattice generation and composition logic from
generate_single_crystal.py, then post-processes to create the slab
geometry (remove part of the top layer, add vacuum, set PBC to p p f).

Reads all parameters from config.py (LATTICE, SUPERCELL, ELEMENTS,
MASSES, COMPOSITION, SLAB sections).

Usage
-----
    python -m pykmc_tools.periodic_system_generator slab

Output
------
    LAMMPS .data, extended .xyz, and info .txt files per
    (composition, replicate) in config.SLAB["outdir"].
"""

from __future__ import annotations

import random
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from . import config as cfg
from .generate_single_crystal import (
    LatticeConfig,
    box_lengths,
    generate_positions,
    largest_remainder_counts,
    assign_types,
    compositions_from_config,
    composition_tag,
)


# =====================================================================
# Slab creation
# =====================================================================
def make_slab(
    positions: List[Tuple[float, float, float]],
    types: List[int],
    lc: LatticeConfig,
) -> Tuple[List[Tuple[float, float, float]], List[int], float, int]:
    """Remove part of the top layer to create a step edge and add vacuum.

    Returns
    -------
    slab_positions : list of (x, y, z)
    slab_types : list of int
    new_zhi : float
        New cell z-dimension including vacuum.
    n_removed : int
        Number of atoms removed from the top layer.
    """
    slab_cfg = cfg.SLAB
    vacuum = float(slab_cfg["vacuum"])
    step_edge = bool(slab_cfg.get("step_edge", True))
    step_fraction = float(slab_cfg.get("step_fraction", 0.5))

    # Layer spacing: a/2 for FCC(001), a for BCC(001)
    if lc.lat_type == "fcc":
        layer_spacing = lc.a / 2.0
    else:
        layer_spacing = lc.a

    tol = layer_spacing * 0.1
    z_coords = np.array([p[2] for p in positions])
    z_max = z_coords.max()
    Lx, Ly, old_zhi = box_lengths(lc)

    # Find top-layer atoms
    top_mask = z_coords > (z_max - tol)

    # Build removal mask
    if step_edge:
        x_coords = np.array([p[0] for p in positions])
        y_coords = np.array([p[1] for p in positions])
        direction = slab_cfg.get("step_direction", "x")
        if direction == "y":
            remove_mask = top_mask & (y_coords > Ly * step_fraction)
        elif direction in ("diagonal", "110"):
            remove_mask = top_mask & (
                (x_coords + y_coords) > (Lx + Ly) * step_fraction
            )
        else:  # "x" (default, backward-compatible)
            remove_mask = top_mask & (x_coords > Lx * step_fraction)
    else:
        remove_mask = np.zeros(len(positions), dtype=bool)

    # Filter
    keep = ~remove_mask
    slab_positions = [p for p, k in zip(positions, keep) if k]
    slab_types = [t for t, k in zip(types, keep) if k]
    n_removed = int(remove_mask.sum())

    # New z-dimension with vacuum
    new_zhi = old_zhi + vacuum

    return slab_positions, slab_types, new_zhi, n_removed


# =====================================================================
# Writers
# =====================================================================
def write_lammps_data_slab(
    path: Path,
    positions: List[Tuple[float, float, float]],
    types: List[int],
    lc: LatticeConfig,
    elements: List[str],
    masses: Dict[str, float],
    comp: Dict[str, float],
    new_zhi: float,
) -> None:
    """Write a LAMMPS data file for a slab (atom_style atomic)."""
    n = len(positions)
    xhi, yhi, _ = box_lengths(lc)

    counts = {e: 0 for e in elements}
    for t in types:
        counts[elements[t - 1]] += 1

    with path.open("w") as f:
        boundary = cfg.SLAB.get("boundary", "p p f")
        f.write(f"# Slab ({lc.lat_type.upper()}), boundary {boundary}\n")
        f.write(f"# Supercell: {lc.nx}x{lc.ny}x{lc.nz}, a = {lc.a} A\n")
        f.write(f"# Target:   { {e: f'{comp[e]:.4f}' for e in elements} }\n")
        f.write(f"# Realised: {counts}, N = {n}\n")
        f.write(f"\n{n} atoms\n")
        f.write(f"{len(elements)} atom types\n\n")
        f.write(f"{0.0:.8f} {xhi:.8f} xlo xhi\n")
        f.write(f"{0.0:.8f} {yhi:.8f} ylo yhi\n")
        f.write(f"{0.0:.8f} {new_zhi:.8f} zlo zhi\n\n")
        f.write("Masses\n\n")
        for i, e in enumerate(elements, 1):
            f.write(f"{i} {masses[e]:.6f}  # {e}\n")
        f.write("\nAtoms # atomic\n\n")
        for atom_id, (t, (x, y, z)) in enumerate(zip(types, positions), 1):
            f.write(f"{atom_id} {t} {x:.8f} {y:.8f} {z:.8f}\n")

    print(f"  -> {path}  ({n} atoms)")


def write_extended_xyz_slab(
    path: Path,
    positions: List[Tuple[float, float, float]],
    types: List[int],
    lc: LatticeConfig,
    elements: List[str],
    new_zhi: float,
) -> None:
    """Write an extended XYZ file with configurable PBC for slab geometry."""
    n = len(positions)
    xhi, yhi, _ = box_lengths(lc)

    cell_str = (
        f"{xhi:.8f} 0.00000000 0.00000000 "
        f"0.00000000 {yhi:.8f} 0.00000000 "
        f"0.00000000 0.00000000 {new_zhi:.8f}"
    )
    boundary = cfg.SLAB.get("boundary", "p p f")
    pbc_xyz = " ".join("T" if c == "p" else "F" for c in boundary.split())
    header = f'Lattice="{cell_str}" Properties=species:S:1:pos:R:3 pbc="{pbc_xyz}"'

    with path.open("w") as f:
        f.write(f"{n}\n")
        f.write(f"{header}\n")
        for t, (x, y, z) in zip(types, positions):
            symbol = elements[t - 1]
            f.write(f"{symbol} {x:.8f} {y:.8f} {z:.8f}\n")

    print(f"  -> {path}  ({n} atoms)")


def write_info(
    path: Path,
    label: str,
    n_atoms: int,
    lc: LatticeConfig,
    new_zhi: float,
    elements: List[str],
    types: List[int],
    n_removed: int,
) -> None:
    """Write a metadata info file."""
    slab_cfg = cfg.SLAB
    layer_spacing = lc.a / 2.0 if lc.lat_type == "fcc" else lc.a
    tol = layer_spacing * 0.1
    n_fixed_layers = int(slab_cfg.get("n_fixed_layers", 3))
    fixed_z_cutoff = n_fixed_layers * layer_spacing - tol

    counts = {e: 0 for e in elements}
    for t in types:
        counts[elements[t - 1]] += 1

    with path.open("w") as f:
        f.write(f"Slab: {label}\n")
        f.write(f"N atoms: {n_atoms}\n")
        xhi, yhi, _ = box_lengths(lc)
        f.write(f"Cell: {xhi:.4f} x {yhi:.4f} x {new_zhi:.4f}\n")
        f.write(f"Vacuum: {slab_cfg['vacuum']} A\n")
        f.write(f"Step edge atoms removed: {n_removed}\n")
        f.write(f"Fixed layers: {n_fixed_layers} (z < {fixed_z_cutoff:.4f})\n")
        boundary = slab_cfg.get("boundary", "p p f")
        pbc_xyz = " ".join("T" if c == "p" else "F" for c in boundary.split())
        f.write(f"PBC: {pbc_xyz}\n")
        for elem in elements:
            frac = counts[elem] / n_atoms * 100
            f.write(f"  {elem}: {counts[elem]} ({frac:.1f}%)\n")

    print(f"  -> {path}")


# =====================================================================
# Main
# =====================================================================
def main() -> None:
    orientation = cfg.SLAB.get("orientation", "100")
    lc = LatticeConfig(
        lat_type=cfg.LATTICE["type"].lower(),
        a=float(cfg.LATTICE["a"]),
        nx=int(cfg.SUPERCELL["nx"]),
        ny=int(cfg.SUPERCELL["ny"]),
        nz=int(cfg.SUPERCELL["nz"]),
        orientation=orientation,
    )

    positions = generate_positions(lc)
    n_bulk = len(positions)
    print(f"Lattice: {lc.lat_type.upper()}, a = {lc.a} A")
    print(f"Supercell: {lc.nx}x{lc.ny}x{lc.nz}  ->  {n_bulk} bulk atoms")

    n_atoms = len(positions)
    elements = cfg.ELEMENTS
    masses = cfg.MASSES
    seed_base = int(cfg.SINGLE_CRYSTAL["seed"])
    reps = int(cfg.SINGLE_CRYSTAL["replicates"])

    missing = [e for e in elements if e not in masses]
    if missing:
        sys.exit(f"ERROR: missing masses for {missing}")

    comps = compositions_from_config()
    print(f"Compositions to generate: {len(comps)}")

    outdir = Path(cfg.SLAB["outdir"])
    outdir.mkdir(parents=True, exist_ok=True)

    total_files = 0
    for ci, comp in enumerate(comps):
        fracs = [comp[e] for e in elements]
        counts = largest_remainder_counts(n_atoms, fracs)

        for r in range(reps):
            rng = random.Random(seed_base + 10_000 * ci + r)
            types = assign_types(n_atoms, counts, rng)

            # Create slab from bulk
            slab_positions, slab_types, new_zhi, n_removed = make_slab(
                positions, types, lc
            )

            tag = composition_tag(elements, comp)
            base_name = (
                f"slab_{'_'.join(elements)}_{lc.lat_type.upper()}"
                f"_{lc.nx}x{lc.ny}x{lc.nz}_{tag}"
                f"_rep{r:02d}"
            )

            print(f"\n[{tag} rep{r:02d}] Bulk: {n_bulk}, Slab: {len(slab_positions)} "
                  f"(removed {n_removed} for step edge)")

            write_lammps_data_slab(
                path=outdir / f"{base_name}.data",
                positions=slab_positions,
                types=slab_types,
                lc=lc,
                elements=elements,
                masses=masses,
                comp=comp,
                new_zhi=new_zhi,
            )
            write_extended_xyz_slab(
                path=outdir / f"{base_name}.xyz",
                positions=slab_positions,
                types=slab_types,
                lc=lc,
                elements=elements,
                new_zhi=new_zhi,
            )
            write_info(
                path=outdir / f"{base_name}_info.txt",
                label=tag,
                n_atoms=len(slab_positions),
                lc=lc,
                new_zhi=new_zhi,
                elements=elements,
                types=slab_types,
                n_removed=n_removed,
            )
            total_files += 1

    print(f"\nDone. Wrote {total_files} slab configurations to {outdir.resolve()}")


if __name__ == "__main__":
    main()
