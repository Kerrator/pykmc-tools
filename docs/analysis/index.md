# Analysis — Usage Guide

`pykmc_tools.analysis` is the post-processing toolkit for off-lattice pyKMC
simulations: it classifies the raw event catalogue into FCC lattice move
families, builds rate-lookup tables for an on-lattice KMC engine, and provides
interactive viewers (Dash event browser, Blender animation pipeline, 2D
schematic renderer) for inspecting and auditing events.

The package keeps its core dependencies tiny (`numpy` + `ase`); everything
heavier lives in optional extras you opt into per workflow.

## Install matrix

Install the package with only the extras a given workflow needs:

| Extra | Command | What it pulls in | For |
|---|---|---|---|
| analysis | `pip install ".[analysis]"` | pandas, scipy, matplotlib, scikit-learn | Event classification, rate-table builder |
| viewer | `pip install ".[viewer]"` | dash, plotly (+ analysis) | The Dash event-audit viewer |
| kmos | `pip install ".[kmos]"` | pydantic | The kmos export pipeline (kmos itself is a separate external prereq) |
| blender | `pip install ".[blender]"` | (no Python deps; Blender binary is BYO) | The Blender event-animation pipeline |
| notebook | `pip install ".[notebook]"` | ipywidgets, nbformat, ipython | Running the bundled example notebooks |
| all | `pip install ".[all]"` | union of the above | Everything |

## Data-root resolution

The classification and rate-table tools read simulation outputs from a KMC
data tree (a directory containing `Data/Research/`). The root is resolved
lazily, the first time a data path is needed, in this order:

1. an explicit override set in code via
   `pykmc_tools.analysis._paths.set_data_root("/path/to/kmc_root")`;
2. the `PYKMC_KMC_ROOT` environment variable (must point at a tree containing
   `Data/Research/`);
3. ancestor auto-detect — walking up from the installed package until a
   `Data/Research/` directory is found.

If none resolves, a clear `RuntimeError` tells you to set `PYKMC_KMC_ROOT`.
Importing `pykmc_tools.analysis` never touches the data root, so the package
imports cleanly with `PYKMC_KMC_ROOT` unset.

## Input contract

Each pyKMC simulation directory should provide:

| File | Required | Description |
|---|---|---|
| `trajkmc.xyz` | Yes | KMC trajectory (ASE extended XYZ, one frame per step plus the initial). **Frame 0 is the lattice reference** (see the gotcha below). |
| `pykmc.out` | Yes | Step log (columns: step, dt, time, ref_event, Ea, k_evt, k_tot, energy). |
| `input.in` | Yes | Simulation config (temperature, basin settings, potential). |
| `reference_table.pickle` | Optional | Event catalogue (a pandas DataFrame). Event-level analysis is skipped if it is missing. |

You bring your own simulation outputs — none are bundled with the package.

### `reference_table.pickle` gotcha

Two things matter when working with the event catalogue:

- **Positions are NOT indexable into `initial_config.xyz`.** pyKMC re-minimises
  the structure at startup, so `initial_config.xyz` positions can differ from
  the trajectory by tens of Angstroms. Classification uses **trajectory frame
  0** as the lattice reference, not `initial_config.xyz`. When you need the
  per-event local geometry, use the `(initial/saddle/final)_positions` arrays
  stored *inside* the pickle directly — they are the local-environment subset
  and cannot be recovered by indexing into the full-system XYZ.
- **Legacy pickles need a compatibility loader.** Some catalogues were written
  by an older pandas and fail a plain `pandas.read_pickle` with
  `NotImplementedError` (the column index was pickled in a legacy 2-tuple form
  that modern pandas rejects; the row data is intact). The viewer's
  data-loading helper transparently recovers these via a scoped custom
  unpickler — prefer it over a bare `read_pickle` when loading a catalogue, and
  see [event_viewer/usage.md](event_viewer/usage.md).

## External binaries (bring your own)

Some workflows shell out to external tools. None are bundled; install them
yourself and point the package at them:

| Binary | Used by | How to point at it |
|---|---|---|
| LAMMPS | Blender NEB pipeline (saddle-path frames) | `PYKMC_LMP` env var, else `lmp`/`lmp_mpi` on `PATH` |
| MPI launcher | Blender NEB pipeline | `PYKMC_MPIRUN` env var (default `mpirun`) |
| EAM potential | Blender NEB pipeline | `PYKMC_EAM` env var, or pass the path explicitly |
| Blender | Blender event-animation pipeline | Blender binary on `PATH` (BYO) |
| ffmpeg | Blender pipeline (PNG sequence → MP4) | `ffmpeg` on `PATH` |

Interatomic potentials are not redistributed; obtain EAM files from the
[NIST Interatomic Potentials Repository](https://www.ctcms.nist.gov/potentials/)
or [OpenKIM](https://openkim.org/).

## Tools

| Tool | Guide |
|---|---|
| Event classification + rate tables | [classification/usage.md](classification/usage.md) |
| kmos export (experimental third reference engine) | [kmos_export/usage.md](kmos_export/usage.md) |
| HTST prefactors (external — not a bundled module) | [htst/usage.md](htst/usage.md) |
| Dash event-audit viewer | [event_viewer/usage.md](event_viewer/usage.md) |
| Blender event-animation pipeline | [blender_viewer/usage.md](blender_viewer/usage.md) |
| 2D schematic renderer | [schematic_viewer/usage.md](schematic_viewer/usage.md) |
