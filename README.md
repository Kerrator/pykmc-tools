# pykmc-tools

Utilities for preparing and analysing [PyKMC](https://github.com/hugomoison/pyKMC)
kinetic Monte Carlo simulations. This repository is a collection that will grow
over time; the first tool is the **periodic system generator**.

## Tools

| Tool | Module | What it does |
|------|--------|--------------|
| Periodic System Generator | `pykmc_tools.periodic_system_generator` | Build periodic crystal structures: random alloys, grain boundaries, slabs, and bulk-defect cells. |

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
