# pykmc-tools

Utilities for preparing and analysing [PyKMC](https://github.com/hugomoison/pyKMC)
kinetic Monte Carlo simulations. This repository is a collection that will grow
over time; the first tool is the **periodic system generator**.

## Tools

| Tool | Module | What it does |
|------|--------|--------------|
| Periodic System Generator | `pykmc_tools.periodic_system_generator` | Build periodic crystal structures: random alloys, grain boundaries, slabs, and bulk-defect cells. |
| Analysis Toolkit | `pykmc_tools.analysis` | Classify pyKMC events, build on-lattice rate tables, and visualize events (Dash 3D viewer, 2D schematics, Blender animations). Optional extras keep the core install light. |

## Install

```bash
pip install git+https://github.com/Kerrator/pykmc-tools.git
# or, from a clone:
pip install .
```

Runtime dependencies: `numpy`, `ase`. Python ≥ 3.9.

## Periodic System Generator — quickstart

```bash
python -m pykmc_tools.periodic_system_generator <command>
# or use the installed console script:
pykmc-generate <command>
```

| Command | Purpose |
|---------|---------|
| `single-crystal` | Random substitutional FCC/BCC/diamond alloy `.data`/`.xyz`. |
| `grain-boundary` | Symmetric-tilt grain-boundary LAMMPS input set + `run_gb.sh`. |
| `slab` | Slab with optional step edge (orientations `100`/`110`/`diagonal`). |
| `minimize` | LAMMPS CG relaxation of generated structures. |
| `vacancies` | Surface-vacancy variants of a slab. |
| `bulk-defects` | Bulk FCC/BCC/diamond cell with vacancies + ⟨100⟩ SIA dumbbells. |

Configuration defaults live in `pykmc_tools/periodic_system_generator/config.py`;
most commands accept CLI flags that override them. See
[`docs/periodic_system_generator/usage.md`](docs/periodic_system_generator/usage.md)
for the full per-command reference, the config schema, and copy-paste recipes.

### Example

```bash
# A pure-Ni FCC bulk cell with 4 vacancies + 4 ⟨100⟩ self-interstitials:
python -m pykmc_tools.periodic_system_generator bulk-defects --element Ni --ncell 20
```

## Analysis Toolkit — quickstart

`pykmc_tools.analysis` post-processes off-lattice pyKMC runs: it classifies the
raw event catalogue into FCC move families, builds rate-lookup tables for an
on-lattice engine, and ships interactive viewers (Dash event browser, 2D
schematic renderer, Blender animation pipeline). The core install stays tiny
(`numpy` + `ase`); everything heavier lives in optional extras you opt into per
workflow.

```bash
# Pick the extras a given workflow needs:
pip install ".[analysis]"   # event classification + rate-table builder
pip install ".[viewer]"     # the Dash event-audit viewer (+ analysis)
pip install ".[kmos]"       # the kmos export pipeline (kmos itself is a separate prereq)
pip install ".[blender]"    # the Blender animation pipeline (Blender binary is BYO)
pip install ".[notebook]"   # the bundled example notebooks
pip install ".[all]"        # everything
```

| Extra | Pulls in | For |
|-------|----------|-----|
| `analysis` | pandas, scipy, matplotlib, scikit-learn | Event classification, rate-table builder |
| `viewer` | dash, plotly (+ analysis) | The Dash event-audit viewer |
| `kmos` | pydantic | The kmos export pipeline (kmos itself is a separate external prereq) |
| `blender` | (no Python deps; Blender binary is BYO) | The Blender event-animation pipeline |
| `notebook` | ipywidgets, nbformat, ipython | Running the bundled example notebooks |
| `all` | union of the above | Everything |

Installing the package exposes these console scripts:

| Console script | Extra | What it does |
|----------------|-------|--------------|
| `pykmc-classify-events` | `analysis` | Classify a run's event catalogue into FCC lattice move families. |
| `pykmc-build-rate-table` | `analysis` | Build an on-lattice rate-lookup table from the classified events. |
| `pykmc-kmos-export` | `kmos` | Export a classified catalogue to a kmos on-lattice model. |
| `pykmc-event-viewer` | `viewer` | Launch the interactive Dash 3D event-audit viewer. |
| `pykmc-event-viewer-simple` | `viewer` | Launch the minimal Dash 3D event viewer (browse one run's events and energies; no audit/scatter). |
| `pykmc-schematic` | `analysis` | Render 2D schematics of classified events. |
| `pykmc-blender-prepare` | `analysis` | Prepare per-event scene data for the Blender pipeline (reads `reference_table.pickle` via pandas). |
| `pykmc-blender-showreel` | `blender` | Render the Blender event-animation showreel. |

The classification and rate-table tools read simulation outputs from a KMC data
tree (a directory containing `Data/Research/`). Point them at your workspace with
the `PYKMC_KMC_ROOT` environment variable (or call
`pykmc_tools.analysis._paths.set_data_root(...)` in code); importing
`pykmc_tools.analysis` never touches the data root, so the package imports
cleanly with `PYKMC_KMC_ROOT` unset.

See [`docs/analysis/index.md`](docs/analysis/index.md) for the full extras
matrix, per-tool guides, the input-file contract, and data-root resolution
rules, and [`examples/analysis/`](examples/analysis/) for runnable example
notebooks.

## Bring your own LAMMPS and potentials

The `minimize` command and `bulk-defects --relax` shell out to **LAMMPS**, which
you supply yourself:

- Put `lmp`/`lmp_mpi` on your `PATH`, set `PYKMC_LMP=/path/to/lmp`, or pass `--lmp`.
- Set `PYKMC_MPIRUN` (e.g. `srun`) to change the MPI launcher (default `mpirun`).

**Interatomic potential files are not distributed with this package** (they carry
their own licenses). Download the one you need — for example from the
[NIST Interatomic Potentials Repository](https://www.ctcms.nist.gov/potentials/) —
and pass it with `--potential /path/to/potential.eam` (or set it in `config.py`).

## Development

```bash
pip install -e ".[dev]"
pytest
```

## License

MIT — see [LICENSE](LICENSE).
