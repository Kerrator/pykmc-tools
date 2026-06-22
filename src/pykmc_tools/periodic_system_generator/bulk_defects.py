#!/usr/bin/env python3
"""
bulk_defects.py
===============
Build a large bulk FCC validation system containing several well-separated
point defects: N monovacancies and M <100> split-dumbbell self-interstitials
(SIAs), one defect near the centre of each octant of the supercell.

The box is cut into eight octants (a single cut at 0.5 along x, y and z).  Each
octant centre is snapped to the nearest FCC lattice site and assigned a defect
by a 3-D checkerboard parity rule ``(i + j + k) % 2``:

    parity 0  ->  vacancy
    parity 1  ->  <100> split-dumbbell SIA

The checkerboard places vacancies on one sub-lattice of octant corners and SIAs
on the other, so like defects sit on body diagonals (~sqrt(3)/2 box apart) while
unlike defects are face-adjacent (~0.5 box apart).  This maximises like-defect
separation, which is exactly what we want for a clean multi-defect test system.

For the default 20x20x20 FCC Ni cube (a = 3.524 A) this yields 32000 perfect
atoms, then 4 vacancies + 4 SIAs nets back to 32000 atoms in a 70.48 A cube.

Parameters come from ``config.BULK_DEFECTS``.  Lattice / writer helpers are
reused from ``generate_single_crystal.py`` and the optional LAMMPS relaxation
from ``minimize.py``.

Usage
-----
    python -m pykmc_tools.periodic_system_generator bulk-defects
    python -m pykmc_tools.periodic_system_generator bulk-defects --ncell 20 --sia-direction z
    python -m pykmc_tools.periodic_system_generator bulk-defects --no-relax
    python -m pykmc_tools.periodic_system_generator bulk-defects --lmp /path/to/lmp_mpi
"""

from __future__ import annotations

import argparse
import os
import sys
from dataclasses import dataclass
from itertools import product
from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np

from . import config as cfg
from .generate_single_crystal import (
    LatticeConfig,
    box_lengths,
    generate_positions,
    write_extended_xyz,
)
from .generate_single_crystal import write_lammps_data as _write_lammps_data

# Backward-compat alias for any external caller still importing
# `bulk_defects.write_lammps_data`.
write_lammps_data = _write_lammps_data
from .minimize import default_mpirun, find_lammps_binary, minimize_structure

Position = Tuple[float, float, float]

# Unit vectors for the three <100> dumbbell orientations (kept for back-compat;
# new code should call `direction_vector(token)` so 110/111/comma-vectors work).
_AXIS_VEC: Dict[str, np.ndarray] = {
    "x": np.array([1.0, 0.0, 0.0]),
    "y": np.array([0.0, 1.0, 0.0]),
    "z": np.array([0.0, 0.0, 1.0]),
}


def direction_vector(token: str) -> np.ndarray:
    """Return a unit 3-vector for a direction token.

    Accepts:
      * 'x' | 'y' | 'z'                  -> coordinate axes
      * '100' | '010' | ... | '111'       -> Miller indices (single digits 0-9
        per axis); each digit optionally signed via the '1,2,0' form below
      * '1,2,0' / '1 2 0' / '-1,1,0'      -> arbitrary integer or float vector
                                            (whitespace or comma separated)

    The result is always L2-normalised.  ValueError on garbage or the zero vector.
    """
    s = token.strip().lower()
    if s in _AXIS_VEC:
        return _AXIS_VEC[s].copy()

    # Comma / whitespace separated triple (supports signs and floats).
    parts: List[str]
    if "," in s or " " in s or "\t" in s:
        parts = [p for p in s.replace(",", " ").split() if p]
        try:
            comps = [float(p) for p in parts]
        except ValueError as exc:
            raise ValueError(f"cannot parse direction {token!r}") from exc
    elif len(s) == 3 and all(c in "0123456789" for c in s):
        # Miller index like '110', '111' — single unsigned digit per axis.
        comps = [float(c) for c in s]
    else:
        raise ValueError(
            f"unknown direction {token!r}; expected x|y|z, a Miller index "
            "like '110', or a comma/space vector like '1,2,0'"
        )

    if len(comps) != 3:
        raise ValueError(f"direction {token!r} must have exactly 3 components")
    vec = np.asarray(comps, dtype=float)
    norm = float(np.linalg.norm(vec))
    if norm == 0.0:
        raise ValueError(f"direction {token!r} is the zero vector")
    return vec / norm


# =====================================================================
# Geometry helpers
# =====================================================================
def octant_centers(
    box: Tuple[float, float, float], cut: float = 0.5
) -> Tuple[List[Position], List[Tuple[int, int, int]]]:
    """Return the 8 octant-centre points and their ``(i, j, k)`` corner indices.

    A single cut at fraction ``cut`` along each axis splits the box into two
    halves per axis; the octant centres are the midpoints of those halves, i.e.
    at fractions ``cut/2`` and ``1 - cut/2`` of the box length (0.25 and 0.75
    for the default cut=0.5).  Iteration order is fixed (``itertools.product``
    over (0, 1)) so the result is fully deterministic.
    """
    lo = cut / 2.0
    hi = 1.0 - cut / 2.0
    frac = (lo, hi)
    lx, ly, lz = box
    centers: List[Position] = []
    ijk: List[Tuple[int, int, int]] = []
    for i, j, k in product((0, 1), repeat=3):
        centers.append((frac[i] * lx, frac[j] * ly, frac[k] * lz))
        ijk.append((i, j, k))
    return centers, ijk


def snap_to_nearest_site(
    pos_arr: np.ndarray, target: Position, used: Set[int]
) -> int:
    """Index of the lattice site nearest ``target`` not already in ``used``.

    Mirrors ``generate_single_crystal.remove_central_atom``'s nearest-atom
    search.  Already-used indices are masked to ``+inf`` so the snapped sites
    are guaranteed distinct.  Plain (non-PBC) Euclidean distance is correct
    here because every octant centre lies at least a quarter box length from any
    face, so the nearest site never sits across a periodic boundary.
    """
    d = np.linalg.norm(pos_arr - np.asarray(target), axis=1)
    if used:
        d[list(used)] = np.inf
    return int(np.argmin(d))


def resolve_sia_axis(sia_direction: str, ordinal: int) -> str:
    """Resolve the SIA direction label for the ``ordinal``-th SIA.

    ``sia_direction`` is a fixed token (anything accepted by
    :func:`direction_vector`: 'x'|'y'|'z', Miller indices like '110'/'111', or
    a comma/space-separated vector), or the literal 'cycle' to rotate x/y/z
    deterministically across SIAs.  The returned label is the same token
    passed in (lowercased) — the geometry is materialised by
    :func:`direction_vector` later.
    """
    s = sia_direction.lower()
    if s == "cycle":
        return ("x", "y", "z")[ordinal % 3]
    # Validate by parsing — raises ValueError on garbage.
    direction_vector(s)
    return s


# =====================================================================
# System builder (pure, deterministic, RNG-free)
# =====================================================================
def build_defected_system(
    lc: LatticeConfig,
    sia_direction: str,
    half_sep: float,
    cut: float = 0.5,
) -> Tuple[List[Position], List[int], Dict]:
    """Build the defected bulk system.

    Returns ``(positions, types, meta)`` where ``types`` are all 1 (Ni) and
    ``meta`` carries the defect bookkeeping for verification / reporting.
    """
    positions = generate_positions(lc)
    n_perfect = len(positions)
    box = box_lengths(lc)
    pos_arr = np.asarray(positions, dtype=float)

    centers, ijk = octant_centers(box, cut=cut)

    # Snap each octant centre to a distinct nearest lattice site.
    used: Set[int] = set()
    snapped_idx: List[int] = []
    for c in centers:
        idx = snap_to_nearest_site(pos_arr, c, used)
        used.add(idx)
        snapped_idx.append(idx)
    assert len(set(snapped_idx)) == len(centers), "snapped sites are not distinct"

    # Checkerboard assignment: parity 0 -> vacancy, parity 1 -> SIA.
    parities = [(i + j + k) % 2 for (i, j, k) in ijk]
    vac_sites = [snapped_idx[n] for n in range(len(centers)) if parities[n] == 0]
    sia_sites = [snapped_idx[n] for n in range(len(centers)) if parities[n] == 1]

    # Remove every host atom (both vacancy hosts AND SIA hosts) in one pass so
    # there is no index-shift bookkeeping.
    host_set: Set[int] = set(vac_sites) | set(sia_sites)
    new_positions: List[Position] = [
        p for n, p in enumerate(positions) if n not in host_set
    ]

    # Insert a split dumbbell (two atoms) at each SIA host site, along the
    # resolved crystallographic direction.
    sia_axes: List[str] = []
    sia_centers: List[Position] = []
    for ordinal, idx in enumerate(sia_sites):
        axis = resolve_sia_axis(sia_direction, ordinal)
        sia_axes.append(axis)
        host = pos_arr[idx]
        sia_centers.append((float(host[0]), float(host[1]), float(host[2])))
        offset = half_sep * direction_vector(axis)
        plus = host + offset
        minus = host - offset
        new_positions.append((float(plus[0]), float(plus[1]), float(plus[2])))
        new_positions.append((float(minus[0]), float(minus[1]), float(minus[2])))

    types = [1] * len(new_positions)

    meta: Dict = {
        "n_perfect": n_perfect,
        "box": box,
        "vac_sites": vac_sites,
        "sia_sites": sia_sites,
        "vac_centers": [tuple(float(v) for v in pos_arr[i]) for i in vac_sites],
        "sia_centers": sia_centers,
        "sia_axes": sia_axes,
        "host_sites": sorted(host_set),
        "host_xyz": [tuple(float(v) for v in pos_arr[i]) for i in sorted(host_set)],
    }
    return new_positions, types, meta


# =====================================================================
# Random multi-defect placement with PBC min-sep enforcement
# =====================================================================
def _pbc_min_distance_to_set(
    candidate: np.ndarray, placed: np.ndarray, box: np.ndarray
) -> float:
    """Return the smallest min-image distance from `candidate` to any row of `placed`."""
    if placed.shape[0] == 0:
        return float("inf")
    d = placed - candidate[None, :]
    d -= box * np.round(d / box)
    return float(np.linalg.norm(d, axis=1).min())


def build_defected_random(
    lc: LatticeConfig,
    n_vacancies: int,
    n_sia: int,
    min_sep: float,
    sia_direction: str,
    half_sep: float,
    seed: int,
) -> Tuple[List[Position], List[int], Dict]:
    """Random vacancy + SIA placement with PBC min-image min-separation.

    Picks ``n_vacancies + n_sia`` distinct lattice sites by shuffling the site
    indices with a seeded RNG and accepting each candidate iff every
    already-placed defect centre is at least ``min_sep`` Angstrom away under
    the box's PBC.  Vacancies are taken first, SIAs second.

    Raises ``RuntimeError`` if the constraints are infeasible (no candidate
    passes the min-sep test for the next defect).
    """
    if n_vacancies < 0 or n_sia < 0:
        raise ValueError("n_vacancies and n_sia must be non-negative")
    if min_sep < 0:
        raise ValueError("min_sep must be non-negative")

    positions = generate_positions(lc)
    n_perfect = len(positions)
    box = np.asarray(box_lengths(lc), dtype=float)
    pos_arr = np.asarray(positions, dtype=float)

    rng = np.random.default_rng(int(seed))
    order = rng.permutation(n_perfect)

    placed: List[int] = []
    placed_xyz_rows: List[np.ndarray] = []

    n_total = n_vacancies + n_sia
    for _ in range(n_total):
        placed_arr = (
            np.vstack(placed_xyz_rows) if placed_xyz_rows
            else np.empty((0, 3), dtype=float)
        )
        chosen = -1
        for idx in order:
            if idx in placed:  # set-membership would be faster; n is small
                continue
            d = _pbc_min_distance_to_set(pos_arr[idx], placed_arr, box)
            if d >= min_sep:
                chosen = int(idx)
                break
        if chosen < 0:
            raise RuntimeError(
                f"could not place defect #{len(placed) + 1} of {n_total} "
                f"with min_sep={min_sep} A in a "
                f"{box[0]:.2f}x{box[1]:.2f}x{box[2]:.2f} A box; "
                "lower min_sep, fewer defects, or larger cell"
            )
        placed.append(chosen)
        placed_xyz_rows.append(pos_arr[chosen])

    vac_sites = placed[:n_vacancies]
    sia_sites = placed[n_vacancies:]

    host_set: Set[int] = set(vac_sites) | set(sia_sites)
    new_positions: List[Position] = [
        p for n, p in enumerate(positions) if n not in host_set
    ]

    sia_axes: List[str] = []
    sia_centers: List[Position] = []
    for ordinal, idx in enumerate(sia_sites):
        axis = resolve_sia_axis(sia_direction, ordinal)
        sia_axes.append(axis)
        host = pos_arr[idx]
        sia_centers.append((float(host[0]), float(host[1]), float(host[2])))
        offset = half_sep * direction_vector(axis)
        plus = host + offset
        minus = host - offset
        new_positions.append((float(plus[0]), float(plus[1]), float(plus[2])))
        new_positions.append((float(minus[0]), float(minus[1]), float(minus[2])))

    types = [1] * len(new_positions)

    meta: Dict = {
        "n_perfect": n_perfect,
        "box": tuple(float(b) for b in box),
        "vac_sites": vac_sites,
        "sia_sites": sia_sites,
        "vac_centers": [tuple(float(v) for v in pos_arr[i]) for i in vac_sites],
        "sia_centers": sia_centers,
        "sia_axes": sia_axes,
        "host_sites": sorted(host_set),
        "host_xyz": [tuple(float(v) for v in pos_arr[i]) for i in sorted(host_set)],
        "assignment": "random",
        "min_sep": float(min_sep),
        "seed": int(seed),
    }
    return new_positions, types, meta


def verify_random_system(
    positions: List[Position],
    types: List[int],
    meta: Dict,
    lc: LatticeConfig,
    *,
    expected_vac: int,
    expected_sia: int,
    min_sep: float,
    min_neighbor_dist: float = 1.5,
) -> None:
    """Assert counts, PBC min-sep, no dumbbell-neighbour overlap. Raise on failure."""
    n_perfect = meta["n_perfect"]
    n_expected = n_perfect - expected_vac + expected_sia
    assert len(positions) == n_expected, (
        f"atom count {len(positions)} != expected {n_expected}"
    )
    assert len(types) == len(positions), "types/positions length mismatch"
    assert all(t == 1 for t in types), "random builder produces type-1 atoms only"
    assert len(meta["vac_sites"]) == expected_vac
    assert len(meta["sia_sites"]) == expected_sia

    # PBC min-image: every defect-centre pair must be >= min_sep apart.
    centers = meta["vac_centers"] + meta["sia_centers"]
    if len(centers) >= 2:
        arr = np.asarray(centers, dtype=float)
        box = np.asarray(meta["box"], dtype=float)
        d = arr[:, None, :] - arr[None, :, :]
        d -= box * np.round(d / box)
        dist = np.linalg.norm(d, axis=-1)
        np.fill_diagonal(dist, np.inf)
        assert dist.min() + 1e-9 >= min_sep, (
            f"min defect pair distance {dist.min():.3f} A < min_sep {min_sep}"
        )

    # Dumbbell atoms must not overlap neighbours.
    arr = np.asarray(positions, dtype=float)
    n_db = 2 * expected_sia
    if n_db > 0:
        base = len(arr) - n_db
        box = np.asarray(meta["box"], dtype=float)
        for di in range(n_db):
            d = arr - arr[base + di]
            d -= box * np.round(d / box)
            dist = np.linalg.norm(d, axis=1)
            dist[base + di] = np.inf
            dmin = float(dist.min())
            assert dmin > min_neighbor_dist, (
                f"dumbbell atom {di} too close to a neighbour ({dmin:.3f} A "
                f"< {min_neighbor_dist} A floor); increase half_sep "
                "or pick a different sia_direction"
            )


# =====================================================================
# Verification (run BEFORE writing any file)
# =====================================================================
def verify_system(
    positions: List[Position],
    types: List[int],
    meta: Dict,
    lc: LatticeConfig,
    half_sep: float,
    *,
    expected_vac: int = 4,
    expected_sia: int = 4,
    min_neighbor_dist: float = 1.5,
) -> None:
    """Assert the built system is correct; raise ``AssertionError`` otherwise."""
    n_perfect = meta["n_perfect"]
    assert n_perfect == 4 * lc.nx * lc.ny * lc.nz, (
        f"perfect count {n_perfect} != 4*nx*ny*nz {4 * lc.nx * lc.ny * lc.nz}"
    )

    # Net atom count: remove (vac + sia) hosts, add 2 per SIA.
    n_expected = n_perfect - expected_vac + expected_sia
    assert len(positions) == n_expected, (
        f"atom count {len(positions)} != expected {n_expected}"
    )
    assert len(types) == len(positions), "types/positions length mismatch"
    assert all(t == 1 for t in types), "all atoms must be type 1 (Ni)"

    # Defect bookkeeping.
    assert len(meta["vac_sites"]) == expected_vac, "wrong vacancy count"
    assert len(meta["sia_sites"]) == expected_sia, "wrong SIA count"
    assert len(set(meta["host_sites"])) == expected_vac + expected_sia, (
        "host sites not distinct"
    )
    n_dumbbell = len(positions) - (n_perfect - len(meta["host_sites"]))
    assert n_dumbbell == 2 * expected_sia, (
        f"appended dumbbell atoms {n_dumbbell} != {2 * expected_sia}"
    )

    # Defects must be well separated: nearest host sites ~0.5*L apart.
    hosts = np.asarray(meta["host_xyz"], dtype=float)
    dmat = np.linalg.norm(hosts[:, None, :] - hosts[None, :, :], axis=-1)
    np.fill_diagonal(dmat, np.inf)
    min_host = float(dmat.min())
    expected_sep = 0.5 * meta["box"][0]
    assert abs(min_host - expected_sep) <= lc.a, (
        f"min inter-defect distance {min_host:.2f} A not ~{expected_sep:.2f} A "
        f"(tol {lc.a:.2f})"
    )

    # Dumbbell atoms must not overlap neighbours (would cause LAMMPS lost atoms).
    arr = np.asarray(positions, dtype=float)
    n_db = 2 * expected_sia
    base = len(arr) - n_db
    for di in range(n_db):
        d = np.linalg.norm(arr - arr[base + di], axis=1)
        d[base + di] = np.inf  # exclude self
        dmin = float(d.min())
        assert dmin > min_neighbor_dist, (
            f"dumbbell atom {di} too close to a neighbour ({dmin:.3f} A "
            f"< {min_neighbor_dist} A floor); increase half_sep"
        )


# =====================================================================
# CLI helpers
# =====================================================================
def _build_lc(bd: Dict) -> LatticeConfig:
    n = int(bd["ncell"])
    return LatticeConfig(
        lat_type=str(bd.get("lat_type", "fcc")),
        a=float(bd["a"]),
        nx=n,
        ny=n,
        nz=n,
        orientation=str(bd.get("orientation", "100")),
    )


def write_outputs(
    positions: List[Position],
    types: List[int],
    lc: LatticeConfig,
    *,
    element: str,
    outdir: Path,
    stem: str,
    write_lammps_data: bool = True,
) -> Dict[str, Path | None]:
    """Write extended-XYZ (always) and LAMMPS data (optional) for a single-element cell.

    Centralises the element/mass lookup so that any species in `cfg.MASSES`
    works. Raises KeyError if `element` is unknown.
    """
    if element not in cfg.MASSES:
        raise KeyError(
            f"element {element!r} not in cfg.MASSES; "
            f"available: {sorted(cfg.MASSES)}"
        )
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    xyz_path = outdir / f"{stem}.xyz"
    write_extended_xyz(xyz_path, positions, types, lc, [element],
                       vacancy_index=None)

    data_path: Path | None = None
    if write_lammps_data:
        # `write_lammps_data` is also the parameter name above; reach the
        # writer via the module-level alias to avoid the shadowing.
        data_path = outdir / f"{stem}.data"
        _write_lammps_data(data_path, positions, types, lc, [element],
                           cfg.MASSES, comp={element: 1.0}, vacancy_index=None)

    return {"xyz": xyz_path, "data": data_path}


def _resolve_potential(bd: Dict, override: str | None) -> str:
    """Return an absolute path to the EAM potential file.

    The path comes from ``--potential`` or ``config.BULK_DEFECTS['potential_file']``;
    relative paths resolve against the current working directory. The file must
    exist — we never fabricate a machine-specific path.
    """
    p = override or bd.get("potential_file")
    if not p:
        raise SystemExit(
            "ERROR: no potential file for --relax. Pass --potential /path "
            "or set BULK_DEFECTS['potential_file'] in config.py."
        )
    pp = Path(p)
    if not pp.exists():
        raise SystemExit(f"ERROR: potential file not found: {p}")
    return str(pp.resolve())


# =====================================================================
# Main
# =====================================================================
def main() -> None:
    bd: Dict = dict(cfg.BULK_DEFECTS)

    parser = argparse.ArgumentParser(
        description="Build a bulk FCC system with vacancies + <100> SIA dumbbells"
    )
    parser.add_argument("--a", type=float, default=None,
                        help="lattice parameter in Angstrom (default: config)")
    parser.add_argument("--ncell", type=int, default=None,
                        help="cells per axis (default: config)")
    parser.add_argument("--sia-direction", type=str, default=None,
                        help="x|y|z|cycle (default: config)")
    parser.add_argument("--half-sep", type=float, default=None,
                        help="dumbbell half-separation in Angstrom (default: config)")
    parser.add_argument("--relax", dest="relax", action="store_true", default=None,
                        help="LAMMPS CG relax after building")
    parser.add_argument("--no-relax", dest="relax", action="store_false",
                        help="skip LAMMPS relaxation")
    parser.add_argument("--potential", type=str, default=None,
                        help="path to EAM potential (default: config)")
    parser.add_argument("--lmp", type=str, default=None,
                        help="path to LAMMPS binary (default: auto-detect)")
    parser.add_argument("--mpirun", type=str, default=None,
                        help="MPI launcher (default: PYKMC_MPIRUN env var, else 'mpirun')")
    parser.add_argument("--outdir", type=str, default=None,
                        help="output directory (default: config)")
    parser.add_argument("--element", type=str, default=None,
                        help="single chemical symbol (default: config; e.g. Ni, Si, Cu)")
    parser.add_argument("--lat-type", type=str, default=None,
                        help="lattice type: fcc | bcc | diamond (default: config)")
    parser.add_argument("--assignment", type=str, default=None,
                        choices=["checkerboard", "random"],
                        help="defect placement strategy (default: config)")
    parser.add_argument("--n-vacancies", type=int, default=None,
                        help="number of vacancies (random mode; default: config)")
    parser.add_argument("--n-sia", type=int, default=None,
                        help="number of SIAs (random mode; default: config)")
    parser.add_argument("--min-sep", type=float, default=None,
                        help="minimum PBC pair separation in A (random mode; default: config)")
    parser.add_argument("--seed", type=int, default=None,
                        help="RNG seed for random mode (unused for checkerboard)")
    args = parser.parse_args(sys.argv[2:])  # skip 'pykmc_tools.periodic_system_generator bulk-defects'

    # Apply CLI overrides.
    if args.a is not None:
        bd["a"] = args.a
    if args.ncell is not None:
        bd["ncell"] = args.ncell
    if args.sia_direction is not None:
        bd["sia_direction"] = args.sia_direction
    if args.half_sep is not None:
        bd["half_sep"] = args.half_sep
    if args.relax is not None:
        bd["relax"] = args.relax
    if args.outdir is not None:
        bd["outdir"] = args.outdir
    if args.element is not None:
        bd["element"] = args.element
    if args.lat_type is not None:
        bd["lat_type"] = args.lat_type
    if args.assignment is not None:
        bd["assignment"] = args.assignment
    if args.n_vacancies is not None:
        bd["n_vacancies"] = args.n_vacancies
    if args.n_sia is not None:
        bd["n_sia"] = args.n_sia
    if args.min_sep is not None:
        bd["min_sep"] = args.min_sep
    if args.seed is not None:
        bd["seed"] = args.seed

    assignment = str(bd.get("assignment", "checkerboard")).lower()
    if assignment not in ("checkerboard", "random"):
        raise NotImplementedError(
            f"assignment {assignment!r} not supported; choose 'checkerboard' or 'random'"
        )

    lc = _build_lc(bd)
    cut = float(bd.get("octant_cut", 0.5))
    sia_direction = str(bd["sia_direction"])
    half_sep = float(bd["half_sep"])
    element = str(bd.get("element", "Ni"))

    print("=" * 60)
    print("Bulk defects: vacancies + SIA dumbbells")
    print(f"Lattice: {lc.lat_type.upper()} {element}, a = {lc.a} A, "
          f"{lc.nx}x{lc.ny}x{lc.nz} cells")
    print(f"Assignment: {assignment}")
    print(f"SIA direction: {sia_direction}, dumbbell half-sep: {half_sep} A")
    print("=" * 60)

    if assignment == "checkerboard":
        positions, types, meta = build_defected_system(
            lc, sia_direction, half_sep, cut=cut
        )
        verify_system(positions, types, meta, lc, half_sep)
    else:  # random
        n_vac_req = int(bd.get("n_vacancies", 4))
        n_sia_req = int(bd.get("n_sia", 4))
        min_sep = float(bd.get("min_sep", 15.0))
        seed = int(bd["seed"])
        print(f"Random placement: {n_vac_req} vac + {n_sia_req} SIA, "
              f"min_sep={min_sep} A, seed={seed}")
        positions, types, meta = build_defected_random(
            lc, n_vac_req, n_sia_req, min_sep,
            sia_direction, half_sep, seed=seed,
        )
        verify_random_system(positions, types, meta, lc,
                             expected_vac=n_vac_req,
                             expected_sia=n_sia_req,
                             min_sep=min_sep)

    n = len(positions)
    n_vac = len(meta["vac_sites"])
    n_sia = len(meta["sia_sites"])
    lx = meta["box"][0]

    print(f"\nPerfect lattice atoms : {meta['n_perfect']}")
    print(f"Vacancies             : {n_vac}")
    print(f"SIA dumbbells         : {n_sia}  ({2 * n_sia} atoms)")
    print(f"Final atom count      : {n}")
    print(f"Box                   : {lx:.4f} A cube, pbc T T T")
    print("Vacancy centres (A)   :")
    for c in meta["vac_centers"]:
        print(f"    ({c[0]:7.2f}, {c[1]:7.2f}, {c[2]:7.2f})")
    print("SIA centres (A)       :")
    for c, ax in zip(meta["sia_centers"], meta["sia_axes"]):
        print(f"    ({c[0]:7.2f}, {c[1]:7.2f}, {c[2]:7.2f})  axis={ax}")

    outdir = Path(bd["outdir"])
    stem = f"{element}_{lc.lat_type}_{n}at_{n_vac}vac_{n_sia}sia"

    print()
    paths = write_outputs(
        positions, types, lc,
        element=element, outdir=outdir, stem=stem,
        write_lammps_data=bool(bd.get("write_lammps_data", True)),
    )
    xyz_path = paths["xyz"]
    data_path = paths["data"]

    # Optional LAMMPS CG relaxation with the LKB potential.
    final_path = xyz_path
    if bd.get("relax", False):
        if data_path is None or not data_path.exists():
            print("\nrelax requested but no .data written "
                  "(set write_lammps_data=True); skipping relaxation.")
        else:
            if args.lmp and not Path(args.lmp).exists():
                sys.exit(f"ERROR: LAMMPS binary not found: {args.lmp}")
            lmp_path = args.lmp or find_lammps_binary()
            if lmp_path is None:
                print("\nWARNING: no LAMMPS binary found; skipping relaxation. "
                      "Re-run `minimize` with --lmp, or pass --lmp here.")
            else:
                potential = _resolve_potential(bd, args.potential)
                mpirun = args.mpirun or default_mpirun()
                lmp_dir = os.path.dirname(lmp_path)
                lmp_env = os.environ.copy()
                for _var in ("DYLD_LIBRARY_PATH", "LD_LIBRARY_PATH"):
                    lmp_env[_var] = lmp_dir + ":" + lmp_env.get(_var, "")
                lmp_cmd = [mpirun, "-n", "1", lmp_path]
                print(f"\nRelaxing with LAMMPS ({potential})")
                ok = minimize_structure(
                    data_path, lmp_cmd, lmp_env, potential,
                    str(bd["pair_style"]),
                    float(bd["etol"]), float(bd["ftol"]),
                    int(bd["maxiter"]), int(bd["maxeval"]),
                )
                if ok:
                    final_path = outdir / f"{stem}_minimized.xyz"
                    print(f"Relaxed structure: {final_path}")
                else:
                    print("WARNING: relaxation failed; see the minimize log. "
                          "Using the unrelaxed structure.")

    print("\n" + "=" * 60)
    print("Done. To run pyKMC, copy the (relaxed) structure as initial_config.xyz:")
    print(f"    cp {final_path} {outdir}/initial_config.xyz")
    print("=" * 60)


# ---------------------------------------------------------------------
# Controlled-separation defect PAIR API (used by the recycling profiler)
# ---------------------------------------------------------------------

def min_image_distance(p1: np.ndarray, p2: np.ndarray, box: np.ndarray) -> float:
    """PBC minimum-image distance for an orthorhombic box (lengths in `box`)."""
    d = np.asarray(p1, dtype=float) - np.asarray(p2, dtype=float)
    d -= box * np.round(d / box)
    return float(np.linalg.norm(d))


@dataclass(frozen=True)
class DefectPairResult:
    """Result of building a two-defect cell."""
    positions: List[Position]
    lc: LatticeConfig
    actual_separation: float
    centers: Tuple[Position, Position]
    defect_type: str


def build_defect_pair(
    a: float,
    n_cells: int,
    defect_type: str,
    separation: float,
    *,
    axis: str = "x",
    dumbbell_axis: str = "z",
    dumbbell_half_sep: float = 0.9,
) -> DefectPairResult:
    """Build a cubic FCC cell with two defects ~`separation` Angstrom apart.

    defect_type: "vacancy" (remove the site atom) or "sia" (replace the site
    atom with a <100> split dumbbell along `dumbbell_axis`). Each defect snaps
    to a distinct nearest lattice site via the module's `snap_to_nearest_site`.
    """
    if defect_type not in ("vacancy", "sia"):
        raise ValueError(f"defect_type must be 'vacancy' or 'sia', got {defect_type!r}")
    nn = a / np.sqrt(2.0)  # FCC nearest-neighbour distance
    if separation < nn:
        raise ValueError(
            f"separation {separation} A below FCC NN distance {nn:.3f} A; "
            "cannot place two distinct defects that close"
        )

    lc = LatticeConfig(lat_type="fcc", a=a, nx=n_cells, ny=n_cells, nz=n_cells)
    positions = generate_positions(lc)
    pos_arr = np.asarray(positions, dtype=float)
    box = np.asarray(box_lengths(lc), dtype=float)

    centre = (box[0] / 2.0, box[1] / 2.0, box[2] / 2.0)
    iA = snap_to_nearest_site(pos_arr, centre, set())
    posA = pos_arr[iA]
    target_b = tuple(posA + separation * direction_vector(axis))
    iB = snap_to_nearest_site(pos_arr, target_b, {iA})
    posB = pos_arr[iB]
    actual_sep = min_image_distance(posA, posB, box)

    remove = {iA, iB}
    kept: List[Position] = [tuple(p) for i, p in enumerate(positions) if i not in remove]

    added: List[Position] = []
    if defect_type == "sia":
        dvec = dumbbell_half_sep * direction_vector(dumbbell_axis)
        for host in (posA, posB):
            added.append(tuple(host + dvec))
            added.append(tuple(host - dvec))

    return DefectPairResult(
        positions=kept + added,
        lc=lc,
        actual_separation=actual_sep,
        centers=(tuple(posA), tuple(posB)),
        defect_type=defect_type,
    )


def write_pair_xyz(path, result: DefectPairResult, element: str = "Ni") -> None:
    """Write a defect-pair cell as an ASE-readable extended XYZ.

    Delegates to `write_extended_xyz` (already imported) for the cell/header so
    the format matches every other generator output.
    """
    types = [1] * len(result.positions)
    write_extended_xyz(Path(path), result.positions, types, result.lc,
                       [element], vacancy_index=None)


if __name__ == "__main__":
    main()
