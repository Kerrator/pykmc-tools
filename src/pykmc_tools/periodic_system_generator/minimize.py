#!/usr/bin/env python3
"""
minimize.py
===========
Run LAMMPS CG minimization on generated slab (or single-crystal) structures.

Scans a directory for LAMMPS ``.data`` files, minimizes each with conjugate-
gradient, and converts the result back to extended XYZ.

Element-type mapping is auto-detected from the Masses section comments in the
``.data`` file (e.g. ``1 58.693400  # Ni``), so no hardcoded element map is
needed.

Usage
-----
    python -m pykmc_tools.periodic_system_generator minimize
    python -m pykmc_tools.periodic_system_generator minimize --indir path/to/structures
    python -m pykmc_tools.periodic_system_generator minimize --lmp /path/to/lmp_mpi
    python -m pykmc_tools.periodic_system_generator minimize --potential /path/to/potential.eam
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from ase.data import atomic_numbers
from ase.io import read as ase_read
from ase.io import write as ase_write

from . import config as cfg

# Embedded LAMMPS minimization template
LAMMPS_TEMPLATE = """\
units           metal
atom_style      atomic
boundary        p p p

read_data       {datafile}

pair_style      {pair_style}
pair_coeff      * * {potential} {elemmap}

min_style       cg
minimize        {etol} {ftol} {maxiter} {maxeval}

write_data      {outdata}
"""


def find_lammps_binary() -> str | None:
    """Locate a LAMMPS binary.

    Resolution order: the ``PYKMC_LMP`` environment variable, then ``lmp`` or
    ``lmp_mpi`` on ``PATH``. Returns ``None`` if nothing is found; callers
    should then require the user to pass ``--lmp``.
    """
    env = os.environ.get("PYKMC_LMP")
    if env:
        if Path(env).exists():
            return env
        print(f"WARNING: PYKMC_LMP is set to {env!r} but that file does not exist; "
              "falling back to PATH.", file=sys.stderr)
    for name in ("lmp", "lmp_mpi"):
        found = shutil.which(name)
        if found:
            return found
    return None


def default_mpirun() -> str:
    """Return the MPI launcher: ``PYKMC_MPIRUN`` env var, else ``mpirun``.

    Set ``PYKMC_MPIRUN=srun`` (or another launcher) on systems without mpirun.
    """
    return os.environ.get("PYKMC_MPIRUN", "mpirun")


def parse_elements_from_data(datafile: str | Path) -> list[str]:
    """Read element names from a LAMMPS data file's Masses section.

    Expects comment-annotated mass lines like::

        1 58.693400  # Ni
        2 55.845000  # Fe

    Returns element symbols in type-ID order.
    """
    elements: list[str] = []
    in_masses = False
    with open(datafile) as f:
        for line in f:
            stripped = line.strip()
            if stripped == "Masses":
                in_masses = True
                continue
            if in_masses:
                if not stripped:
                    if elements:
                        break
                    continue
                # Match: <type_id> <mass>  # <element>
                m = re.match(r"\d+\s+[\d.]+\s+#\s*(\w+)", stripped)
                if m:
                    elements.append(m.group(1))
                elif stripped.startswith("Atoms"):
                    break
    return elements


def minimize_structure(
    datafile: Path,
    lmp_cmd: list[str],
    lmp_env: dict[str, str],
    potential: str,
    pair_style: str,
    etol: float,
    ftol: float,
    maxiter: int,
    maxeval: int,
) -> bool:
    """Run LAMMPS minimization on a single .data file."""
    outdir = datafile.parent
    stem = datafile.stem
    outdata = outdir / f"{stem}_minimized.data"
    outxyz = outdir / f"{stem}_minimized.xyz"

    # Parse element map from the data file
    elements = parse_elements_from_data(datafile)
    if not elements:
        print(f"  SKIP: cannot parse element names from {datafile}")
        return False
    elemmap = " ".join(elements)

    # Write temporary LAMMPS input script
    script_content = LAMMPS_TEMPLATE.format(
        datafile=str(datafile),
        pair_style=pair_style,
        potential=potential,
        elemmap=elemmap,
        etol=etol,
        ftol=ftol,
        maxiter=maxiter,
        maxeval=maxeval,
        outdata=str(outdata),
    )
    script_path = outdir / f"in.minimize_{stem}.lmp"
    script_path.write_text(script_content)

    # Run LAMMPS
    cmd = lmp_cmd + [
        "-in", str(script_path),
        "-log", str(outdir / f"minimize_{stem}.log"),
    ]

    print(f"  Running: {' '.join(cmd[:3])} ...")
    result = subprocess.run(cmd, capture_output=True, text=True, env=lmp_env)

    if result.returncode != 0:
        print(f"  ERROR (exit code {result.returncode}):")
        for line in result.stderr.strip().split("\n")[-5:]:
            print(f"    {line}")
        return False

    if not outdata.exists():
        print(f"  ERROR: {outdata.name} was not created")
        return False

    # Convert minimized LAMMPS data to extended XYZ
    z_of_type = {}
    for i, elem in enumerate(elements, 1):
        z_of_type[i] = atomic_numbers[elem]

    atoms = ase_read(str(outdata), format="lammps-data",
                     atom_style="atomic", Z_of_type=z_of_type)

    # Read original to get PBC
    orig_xyz_candidates = list(outdir.glob(f"{stem}.xyz"))
    if orig_xyz_candidates:
        orig = ase_read(str(orig_xyz_candidates[0]))
        atoms.pbc = orig.pbc
    else:
        atoms.pbc = [True, True, True]

    ase_write(str(outxyz), atoms)
    print(f"  -> {outxyz} ({len(atoms)} atoms)")
    return True


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Minimize structures with LAMMPS CG"
    )
    parser.add_argument(
        "--indir", type=str, default=None,
        help="Directory containing .data files (default: config.SLAB['outdir'])",
    )
    parser.add_argument(
        "--lmp", type=str, default=None,
        help="Path to LAMMPS binary (default: auto-detect)",
    )
    parser.add_argument(
        "--potential", type=str, default=None,
        help="Path to potential file (default: from config.MINIMIZE)",
    )
    args = parser.parse_args(sys.argv[2:])  # skip 'pykmc_tools.periodic_system_generator minimize'

    # Resolve input directory
    indir = Path(args.indir) if args.indir else Path(cfg.SLAB["outdir"])
    if not indir.exists():
        sys.exit(f"ERROR: directory {indir} does not exist")

    # Resolve potential (must exist; never fabricate a cwd-relative path)
    min_cfg = cfg.MINIMIZE
    potential = args.potential or min_cfg.get("potential_file")
    if not potential:
        sys.exit(
            "ERROR: no potential file. Pass --potential /path/to/potential.eam "
            "or set MINIMIZE['potential_file'] in config.py."
        )
    pot_path = Path(potential)
    if not pot_path.exists():
        sys.exit(f"ERROR: potential file not found: {potential}")
    potential = str(pot_path.resolve())
    pair_style = min_cfg["pair_style"]
    etol = float(min_cfg["etol"])
    ftol = float(min_cfg["ftol"])
    maxiter = int(min_cfg["maxiter"])
    maxeval = int(min_cfg["maxeval"])

    # Find LAMMPS binary
    if args.lmp:
        if not Path(args.lmp).exists():
            sys.exit(f"ERROR: LAMMPS binary not found: {args.lmp}")
        lmp_path = args.lmp
    else:
        lmp_path = find_lammps_binary()
        if lmp_path is None:
            sys.exit(
                "ERROR: Cannot find LAMMPS binary. Use --lmp /path/to/lmp_mpi"
            )

    # Make the LAMMPS shared libraries discoverable (macOS + Linux)
    lmp_dir = os.path.dirname(lmp_path)
    lmp_env = os.environ.copy()
    for _var in ("DYLD_LIBRARY_PATH", "LD_LIBRARY_PATH"):
        lmp_env[_var] = lmp_dir + ":" + lmp_env.get(_var, "")

    lmp_cmd = [default_mpirun(), "-n", "1", lmp_path]

    print("=" * 60)
    print("Minimizing structures with LAMMPS")
    print(f"LAMMPS binary: {lmp_path}")
    print(f"Potential: {potential}")
    print(f"Input directory: {indir}")
    print("=" * 60)

    # Find all .data files recursively (skip *_minimized.data and bare minimized.data)
    data_files = sorted(
        f for f in indir.glob("**/*.data")
        if "_minimized" not in f.stem and f.stem != "minimized"
    )

    if not data_files:
        print(f"No .data files found in {indir}")
        return

    n_ok = 0
    n_fail = 0
    for df in data_files:
        print(f"\n--- {df.name} ---")
        if minimize_structure(
            df, lmp_cmd, lmp_env,
            potential, pair_style, etol, ftol, maxiter, maxeval,
        ):
            n_ok += 1
        else:
            n_fail += 1

    print(f"\n{'=' * 60}")
    print(f"Minimization complete: {n_ok} succeeded, {n_fail} failed")
    print("=" * 60)


if __name__ == "__main__":
    main()
