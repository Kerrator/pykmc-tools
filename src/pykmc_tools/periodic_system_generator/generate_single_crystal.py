#!/usr/bin/env python3
"""
generate_single_crystal.py
==========================
Build random substitutional alloy structures on an FCC (or BCC) lattice
and write LAMMPS data files (atom_style atomic).

Reads all parameters from config.py.  Supports binary sweeps, ternary
grids, and explicit composition lists.

Usage
-----
    python -m pykmc_tools.periodic_system_generator single-crystal

Output
------
    One LAMMPS .data file per (composition, replicate) pair in the
    directory specified by config.SINGLE_CRYSTAL["outdir"].
"""

from __future__ import annotations

import math
import random
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

from . import config as cfg


# =====================================================================
# Data structures
# =====================================================================
@dataclass(frozen=True)
class LatticeConfig:
    """Immutable container for lattice + supercell geometry."""
    lat_type: str
    a: float
    nx: int
    ny: int
    nz: int
    orientation: str = "100"  # "100" (standard cubic) or "110" (close-packed rows along x)


# =====================================================================
# Lattice generators
# =====================================================================
_FCC_BASIS = [
    (0.0, 0.0, 0.0),
    (0.0, 0.5, 0.5),
    (0.5, 0.0, 0.5),
    (0.5, 0.5, 0.0),
]

# [110]-oriented FCC: x along [110], y along [-110], z along [001]
# Repeat vectors: dx = a/sqrt(2), dy = a/sqrt(2), dz = a
# 2 atoms per primitive cell (body-centered tetragonal arrangement)
# Each z-repeat contains 2 FCC(001) layers at z=0 and z=a/2.
_FCC_BASIS_110 = [
    (0.0, 0.0, 0.0),
    (0.5, 0.5, 0.5),
]

_BCC_BASIS = [
    (0.0, 0.0, 0.0),
    (0.5, 0.5, 0.5),
]

# Diamond cubic (Si, Ge, C-diamond): FCC + FCC shifted by (1/4, 1/4, 1/4).
# 8 atoms / cubic cell; NN distance = a*sqrt(3)/4; cubic-only (no 110 orientation).
_DIAMOND_BASIS = [
    (0.0, 0.0, 0.0),
    (0.0, 0.5, 0.5),
    (0.5, 0.0, 0.5),
    (0.5, 0.5, 0.0),
    (0.25, 0.25, 0.25),
    (0.25, 0.75, 0.75),
    (0.75, 0.25, 0.75),
    (0.75, 0.75, 0.25),
]


def generate_positions(lc: LatticeConfig) -> List[Tuple[float, float, float]]:
    """Return Cartesian positions for every atom in the supercell."""
    if lc.lat_type == "fcc":
        if lc.orientation == "110":
            basis = _FCC_BASIS_110
            dx = lc.a / math.sqrt(2)
            dy = lc.a / math.sqrt(2)
            dz = lc.a
        else:
            basis = _FCC_BASIS
            dx = dy = dz = lc.a
    elif lc.lat_type == "bcc":
        basis = _BCC_BASIS
        dx = dy = dz = lc.a
    elif lc.lat_type == "diamond":
        basis = _DIAMOND_BASIS
        dx = dy = dz = lc.a
    else:
        raise ValueError(f"Unsupported lattice type: {lc.lat_type}")

    positions: List[Tuple[float, float, float]] = []
    for i in range(lc.nx):
        for j in range(lc.ny):
            for k in range(lc.nz):
                for bx, by, bz in basis:
                    positions.append(
                        ((i + bx) * dx, (j + by) * dy, (k + bz) * dz)
                    )
    return positions


# =====================================================================
# Composition helpers
# =====================================================================
def largest_remainder_counts(n_atoms: int, fractions: List[float]) -> List[int]:
    """
    Convert target fractions into integer atom counts that sum to n_atoms.

    Uses the largest-remainder (Hamilton) method to minimise rounding error.
    """
    if n_atoms <= 0:
        raise ValueError("n_atoms must be positive.")
    total = sum(fractions)
    if not math.isclose(total, 1.0, abs_tol=1e-10):
        raise ValueError(f"Fractions must sum to 1.0; got {total}.")

    targets = [f * n_atoms for f in fractions]
    floors = [int(math.floor(t)) for t in targets]
    deficit = n_atoms - sum(floors)

    # Indices sorted by descending fractional part
    indexed_remainders = sorted(
        enumerate(t - f for t, f in zip(targets, floors)),
        key=lambda x: x[1],
        reverse=True,
    )
    counts = floors[:]
    for i in range(deficit):
        counts[indexed_remainders[i][0]] += 1
    return counts


def assign_types(
    n_atoms: int, counts: List[int], rng: random.Random
) -> List[int]:
    """
    Build a shuffled type-ID list (1-indexed) with exact per-type counts.
    """
    if sum(counts) != n_atoms:
        raise ValueError("counts must sum to n_atoms.")
    types: List[int] = []
    for type_id, c in enumerate(counts, start=1):
        types.extend([type_id] * c)
    rng.shuffle(types)
    return types


def compositions_from_config() -> List[Dict[str, float]]:
    """
    Parse config.COMPOSITION and return a list of normalised composition
    dictionaries {element: fraction}.
    """
    elems = cfg.ELEMENTS
    comp = cfg.COMPOSITION
    mode = comp["mode"].strip().lower()

    if mode == "binary_sweep":
        if len(elems) != 2:
            raise ValueError("binary_sweep requires exactly 2 elements.")
        vary = comp["vary"]
        if vary not in elems:
            raise ValueError(f"'{vary}' is not in ELEMENTS {elems}.")
        base = elems[0] if elems[1] == vary else elems[1]
        out = []
        for at in range(int(comp["min_at"]), int(comp["max_at"]) + 1, int(comp["step_at"])):
            fv = at / 100.0
            out.append({vary: fv, base: 1.0 - fv})
        return out

    if mode == "ternary_grid":
        if len(elems) != 3:
            raise ValueError("ternary_grid requires exactly 3 elements.")
        step = int(comp["step_at"])
        if 100 % step != 0:
            raise ValueError("step_at must divide 100 evenly.")
        A, B, C = elems
        out = []
        for b_at in range(0, 101, step):
            for c_at in range(0, 101, step):
                a_at = 100 - b_at - c_at
                if a_at < 0:
                    continue
                out.append({A: a_at / 100.0, B: b_at / 100.0, C: c_at / 100.0})
        return out

    if mode == "explicit":
        raw = comp.get("list", [])
        if not raw:
            raise ValueError("Explicit mode requires a non-empty 'list'.")
        out = []
        for entry in raw:
            total = sum(float(entry[e]) for e in elems)
            if total <= 0:
                raise ValueError("Composition entries must have positive sum.")
            out.append({e: float(entry[e]) / total for e in elems})
        return out

    raise ValueError(f"Unknown composition mode: '{mode}'.")


# =====================================================================
# Vacancy
# =====================================================================
def remove_central_atom(
    positions: List[Tuple[float, float, float]], lc: LatticeConfig
) -> Tuple[List[Tuple[float, float, float]], int]:
    """
    Remove the atom nearest the geometric centre.

    Returns the pruned list and the index of the removed atom.
    """
    import numpy as np

    centre = (lc.nx * lc.a / 2.0, lc.ny * lc.a / 2.0, lc.nz * lc.a / 2.0)
    pos_arr = np.array(positions)
    dists = np.linalg.norm(pos_arr - np.array(centre), axis=1)
    idx = int(np.argmin(dists))
    pruned = list(positions)
    pruned.pop(idx)
    return pruned, idx


# =====================================================================
# Box dimension helper
# =====================================================================
def box_lengths(lc: LatticeConfig) -> Tuple[float, float, float]:
    """Return (xhi, yhi, zhi) box dimensions for the given lattice config."""
    if lc.lat_type == "fcc" and lc.orientation == "110":
        d = lc.a / math.sqrt(2)
        return lc.nx * d, lc.ny * d, lc.nz * lc.a
    return lc.nx * lc.a, lc.ny * lc.a, lc.nz * lc.a


# =====================================================================
# LAMMPS writer
# =====================================================================
def composition_tag(elements: List[str], comp: Dict[str, float]) -> str:
    """Filename-safe composition string, e.g. Ni95_Fe05."""
    parts = []
    for e in elements:
        pct = 100.0 * comp[e]
        if abs(pct - round(pct)) < 1e-8:
            parts.append(f"{e}{int(round(pct)):02d}")
        else:
            parts.append(f"{e}{pct:05.2f}".replace(".", "p"))
    return "_".join(parts)


def write_lammps_data(
    path: Path,
    positions: List[Tuple[float, float, float]],
    types: List[int],
    lc: LatticeConfig,
    elements: List[str],
    masses: Dict[str, float],
    comp: Dict[str, float],
    vacancy_index: int | None = None,
) -> None:
    """Write a LAMMPS data file (atom_style atomic)."""
    n = len(positions)
    xhi, yhi, zhi = box_lengths(lc)

    # Realised counts for header comment
    counts = {e: 0 for e in elements}
    for t in types:
        counts[elements[t - 1]] += 1

    with path.open("w") as f:
        f.write(f"# Single-crystal random alloy ({lc.lat_type.upper()})\n")
        f.write(f"# Supercell: {lc.nx}x{lc.ny}x{lc.nz}, a = {lc.a} A\n")
        f.write(f"# Target:   { {e: f'{comp[e]:.4f}' for e in elements} }\n")
        f.write(f"# Realised: {counts}, N = {n}\n")
        if vacancy_index is not None:
            f.write(f"# Central vacancy removed (original index {vacancy_index})\n")
        f.write(f"\n{n} atoms\n")
        f.write(f"{len(elements)} atom types\n\n")
        f.write(f"{0.0:.8f} {xhi:.8f} xlo xhi\n")
        f.write(f"{0.0:.8f} {yhi:.8f} ylo yhi\n")
        f.write(f"{0.0:.8f} {zhi:.8f} zlo zhi\n\n")
        f.write("Masses\n\n")
        for i, e in enumerate(elements, 1):
            f.write(f"{i} {masses[e]:.6f}  # {e}\n")
        f.write("\nAtoms # atomic\n\n")
        for atom_id, (t, (x, y, z)) in enumerate(zip(types, positions), 1):
            f.write(f"{atom_id} {t} {x:.8f} {y:.8f} {z:.8f}\n")

    print(f"  -> {path}  ({n} atoms)")


def write_extended_xyz(
    path: Path,
    positions: List[Tuple[float, float, float]],
    types: List[int],
    lc: LatticeConfig,
    elements: List[str],
    vacancy_index: int | None = None,
) -> None:
    """Write an extended XYZ file compatible with pyKMC / ASE."""
    n = len(positions)
    xhi, yhi, zhi = box_lengths(lc)

    cell_str = (
        f"{xhi:.8f} 0.00000000 0.00000000 "
        f"0.00000000 {yhi:.8f} 0.00000000 "
        f"0.00000000 0.00000000 {zhi:.8f}"
    )
    header = f'Lattice="{cell_str}" Properties=species:S:1:pos:R:3 pbc="T T T"'

    with path.open("w") as f:
        f.write(f"{n}\n")
        f.write(f"{header}\n")
        for t, (x, y, z) in zip(types, positions):
            symbol = elements[t - 1]
            f.write(f"{symbol} {x:.8f} {y:.8f} {z:.8f}\n")

    print(f"  -> {path}  ({n} atoms)")


# =====================================================================
# Main
# =====================================================================
def main() -> None:
    # Build lattice config
    lc = LatticeConfig(
        lat_type=cfg.LATTICE["type"].lower(),
        a=float(cfg.LATTICE["a"]),
        nx=int(cfg.SUPERCELL["nx"]),
        ny=int(cfg.SUPERCELL["ny"]),
        nz=int(cfg.SUPERCELL["nz"]),
    )

    # Generate positions
    positions = generate_positions(lc)
    n_total = len(positions)
    print(f"Lattice: {lc.lat_type.upper()}, a = {lc.a} A")
    print(f"Supercell: {lc.nx}x{lc.ny}x{lc.nz}  ->  {n_total} atoms")

    # Optional central vacancy
    vacancy_index = None
    if cfg.SINGLE_CRYSTAL.get("add_vacancy", False):
        positions, vacancy_index = remove_central_atom(positions, lc)
        print(f"Vacancy: removed atom {vacancy_index} (centre)")

    n_atoms = len(positions)
    elements = cfg.ELEMENTS
    masses = cfg.MASSES
    seed_base = int(cfg.SINGLE_CRYSTAL["seed"])
    reps = int(cfg.SINGLE_CRYSTAL["replicates"])

    # Validate masses
    missing = [e for e in elements if e not in masses]
    if missing:
        sys.exit(f"ERROR: missing masses for {missing}")

    # Generate compositions
    comps = compositions_from_config()
    print(f"Compositions to generate: {len(comps)}")

    outdir = Path(cfg.SINGLE_CRYSTAL["outdir"])
    outdir.mkdir(parents=True, exist_ok=True)

    total_files = 0
    for ci, comp in enumerate(comps):
        fracs = [comp[e] for e in elements]
        counts = largest_remainder_counts(n_atoms, fracs)

        for r in range(reps):
            rng = random.Random(seed_base + 10_000 * ci + r)
            types = assign_types(n_atoms, counts, rng)

            tag = composition_tag(elements, comp)
            fname = (
                f"{'_'.join(elements)}_{lc.lat_type.upper()}"
                f"_{lc.nx}x{lc.ny}x{lc.nz}_{tag}"
                f"_rep{r:02d}.data"
            )
            write_lammps_data(
                path=outdir / fname,
                positions=positions,
                types=types,
                lc=lc,
                elements=elements,
                masses=masses,
                comp=comp,
                vacancy_index=vacancy_index,
            )
            xyz_fname = fname.replace(".data", ".xyz")
            write_extended_xyz(
                path=outdir / xyz_fname,
                positions=positions,
                types=types,
                lc=lc,
                elements=elements,
                vacancy_index=vacancy_index,
            )
            total_files += 1

    print(f"\nDone. Wrote {total_files} configurations to {outdir.resolve()}")


if __name__ == "__main__":
    main()
