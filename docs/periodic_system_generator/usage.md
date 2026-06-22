# Periodic System Generator — Usage Guide

This tool generates periodic crystal structures for materials-science simulations. It lives in the `pykmc_tools.periodic_system_generator` package.

## What You Can Generate

### 1. Single-crystal random substitutional alloys
- **Lattice types**: FCC (4-atom basis), BCC (2-atom basis), or diamond cubic (8-atom basis; Si, Ge, C)
- **Composition modes**:
  - `binary_sweep`: Sweep one solute element from min to max at.% in fixed steps
  - `ternary_grid`: Full simplex grid over three elements
  - `explicit`: User-supplied list of specific compositions
- **Optional**: Central vacancy removal
- **Output**: LAMMPS `.data` + extended `.xyz` files (atom_style atomic) with exact composition counts

### 2. Grain boundary LAMMPS inputs
- Symmetric tilt grain boundaries using the Tschopp algorithm
- Configurable crystal orientations for both grains (Miller indices)
- Two-stage CG minimization with automatic GB energy calculation
- Translation + overlap parameter space exploration
- **Output**: Complete set of 8 LAMMPS input files + bash launcher

> **Potentials not bundled.** The grain boundary workflow uses `config.POTENTIAL["file"]` to name an EAM potential file. You must supply your own potential. See the README and the [NIST Interatomic Potentials Repository](https://www.ctcms.nist.gov/potentials/) for suitable files.

### 3. Bulk defect cells (vacancies + SIA dumbbells)
- **Lattice types**: FCC, BCC, or diamond cubic (Ni, Cu, Fe, W, Si, Ge, C, ...)
- **Two placement strategies**:
  - `checkerboard` (default): exactly 4 vacancies + 4 SIA dumbbells, one per
    octant of the cube, assigned by `(i+j+k)%2` parity. Maximises like-defect
    separation; fully deterministic (no RNG).
  - `random`: N vacancies + M SIAs placed at random lattice sites with a
    seeded RNG and an enforced PBC min-image min separation between every
    defect pair. Raises a clear `RuntimeError` if the constraints are
    infeasible.
- **SIA direction**: any of `x`/`y`/`z`, a Miller index like `100`/`110`/`111`,
  a comma/space vector like `1,2,0`, or `cycle` (rotate x/y/z per SIA).
- **Verification**: every build is checked for correct atom count, requested
  separation, and dumbbell-vs-neighbour clearance (>1.5 Å) BEFORE any file is
  written — catches the silent "LAMMPS lost atoms" failure mode.
- **Optional**: in-place LAMMPS CG relaxation with a supplied EAM potential.
- **Output**: LAMMPS `.data` + extended `.xyz`.

> **Potentials not bundled.** If you pass `--relax` (or set `relax: True` in config), you must supply an EAM potential file via `--potential` or `config.BULK_DEFECTS["potential_file"]`. See the README and the [NIST Interatomic Potentials Repository](https://www.ctcms.nist.gov/potentials/) for suitable files.

### 4. Slab systems with step edges
- FCC(001) or BCC(001) surfaces from bulk alloy
- Configurable vacuum layer above surface
- Configurable PBC: `"p p p"` (periodic with vacuum gap) or `"p p f"` (free z)
- **Step edge options** (monatomic step, configurable fraction of top layer removed):
  - `step_direction = "x"` — step runs parallel to y-axis ([010]), removes atoms with x > Lx×fraction
  - `step_direction = "y"` — step runs parallel to x-axis ([100]), removes atoms with y > Ly×fraction
  - `step_direction = "diagonal"` or `"110"` — step along [110] close-packed direction (most physical for FCC(001)), removes atoms with x+y > (Lx+Ly)×fraction
- Or `step_edge = False` for a flat slab with no step
- Metadata file with fixed-layer z-cutoff for LAMMPS boundary constraints
- **Output**: LAMMPS `.data` + extended `.xyz` + info `.txt` files

## Workflow

### Step 1: Decide what to build
Choose the subcommand based on what you need:
- What lattice type? (fcc or bcc)
- What elements? (e.g., Ni, Fe, Cr, Al)
- What lattice parameter? (Angstrom)
- What supercell size? (nx, ny, nz unit cells)
- What compositions? (binary sweep, ternary grid, or explicit list)
- Vacancy? (yes/no)
- Grain boundary? (if so, what orientation — e.g., Sigma-5 <001> {310})
- What interatomic potential? (EAM file name and style)
- Slab? (if so, what surface orientation, vacuum thickness, step edge direction, PBC)
- Need minimization? (if so, which potential, what minimizer)

### Step 2: Edit config.py
The file `config.py` in the package is the single source of truth. Modify the relevant sections:

**LATTICE** — set `type` ("fcc", "bcc", or "diamond") and `a` (lattice parameter in Angstrom)

**SUPERCELL** — set `nx`, `ny`, `nz` (unit cell repetitions). Total atoms = 4×nx×ny×nz (FCC) or 2×nx×ny×nz (BCC).

**ELEMENTS** — list of element symbols in order. First element is the matrix/solvent. Order defines LAMMPS atom-type numbering (type 1, 2, 3, ...)

**MASSES** — dict of element symbol → atomic mass (g/mol). Must include all elements in ELEMENTS.

**COMPOSITION** — set `mode` and corresponding parameters:
- `binary_sweep`: set `vary` (element to sweep), `min_at`, `max_at`, `step_at` (all in atomic %)
- `ternary_grid`: set `step_at` (must divide 100 evenly)
- `explicit`: set `list` as a list of {element: fraction} dicts

**SINGLE_CRYSTAL** — set `add_vacancy` (True/False), `seed`, `replicates`, `outdir`

**SLAB** — set:
- `surface`: Miller index (e.g. [0,0,1])
- `vacuum`: thickness in Angstrom above slab
- `step_edge`: True/False
- `step_fraction`: 0-1, fraction of top layer to remove
- `step_direction`: `"x"`, `"y"`, or `"diagonal"`/`"110"` (step edge orientation)
- `n_fixed_layers`: number of bottom layers (for reference in LAMMPS fix commands)
- `boundary`: `"p p p"` or `"p p f"` (LAMMPS boundary conditions)
- `outdir`: output directory

**GB_ORIENTATION** — set Miller index vectors for `crystal_1` and `crystal_2` (x, y, z directions), and `label` for filenames

**GB_PARAMS** — minimization tolerances, supercell multipliers, overlap sweep parameters, `outdir`

**POTENTIAL** — set `style`, `file`, `pair_coeff` template, optional `extra_commands`. The `file` field must point to a potential file you supply (not bundled with this package).

**COHESIVE_ENERGY** — set to a float (eV/atom) to skip the search, or None to auto-compute

**MINIMIZE** — set for LAMMPS minimization:
- `potential_file`: path to EAM potential file (must be supplied by the user; not bundled)
- `pair_style`: LAMMPS pair style (e.g. `eam/alloy`)
- `etol`, `ftol`: energy/force tolerances
- `maxiter`, `maxeval`: iteration limits

**VACANCIES** — set for surface vacancy creation:
- `nvac_list`: list of vacancy counts to create (e.g. `list(range(1, 11))`)
- `seed`: random seed for reproducibility
- `layer_tol`: Angstrom tolerance for topmost layer detection

### Step 3: Run the generator

For single-crystal alloys:
```bash
cd <repo-root> (the directory you installed/cloned into)
python3 -m pykmc_tools.periodic_system_generator single-crystal
```

For grain boundary inputs:
```bash
cd <repo-root> (the directory you installed/cloned into)
python3 -m pykmc_tools.periodic_system_generator grain-boundary
```

For slab (with or without step edge):
```bash
cd <repo-root> (the directory you installed/cloned into)
python3 -m pykmc_tools.periodic_system_generator slab
```

For a bulk defect cell (vacancies + SIA dumbbells):
```bash
cd <repo-root> (the directory you installed/cloned into)
python3 -m pykmc_tools.periodic_system_generator bulk-defects
# Override almost anything from the CLI without touching config.py, e.g.
python3 -m pykmc_tools.periodic_system_generator bulk-defects \
    --assignment random --lat-type diamond --element Si --a 5.431 \
    --ncell 10 --n-vacancies 8 --n-sia 8 --min-sep 15 \
    --sia-direction 110 --half-sep 1.0 --seed 42 --no-relax \
    --outdir bulk_defects_outputs/bd_si
```

### Step 4: Minimize structures (optional)

Run LAMMPS CG minimization on generated `.data` files:

```bash
cd <repo-root> (the directory you installed/cloned into)
python3 -m pykmc_tools.periodic_system_generator minimize
```

With options:
```bash
python3 -m pykmc_tools.periodic_system_generator minimize --indir path/to/structures
python3 -m pykmc_tools.periodic_system_generator minimize --lmp /path/to/lmp_mpi
python3 -m pykmc_tools.periodic_system_generator minimize --potential /path/to/potential.eam
```

**Config** — edit `config.MINIMIZE`:
- `potential_file`: path to EAM potential file (**not bundled** — bring your own; see README and the [NIST Interatomic Potentials Repository](https://www.ctcms.nist.gov/potentials/))
- `pair_style`: LAMMPS pair style (default: `eam/alloy`)
- `etol`, `ftol`: energy and force convergence tolerances
- `maxiter`, `maxeval`: iteration limits

**How it works:**
1. Scans `--indir` (default: `config.SLAB["outdir"]`) for `.data` files
2. Auto-detects element names from the Masses section comments (e.g. `1 58.693400  # Ni`)
3. Writes a LAMMPS minimization script, runs `mpirun -n 1 <lmp>`
4. Converts minimized LAMMPS `.data` back to extended `.xyz` using ASE
5. Outputs: `*_minimized.data` + `*_minimized.xyz` alongside originals

**LAMMPS binary detection:** set `PYKMC_LMP` or put `lmp`/`lmp_mpi` on your `PATH`, or pass `--lmp /path/to/lmp`. Set `PYKMC_MPIRUN` (e.g. `srun`) to change the launcher.

### Step 5: Create surface vacancies (optional)

Create vacancy variants by removing atoms from the topmost surface layer:

```bash
cd <repo-root> (the directory you installed/cloned into)
python3 -m pykmc_tools.periodic_system_generator vacancies
```

With options:
```bash
python3 -m pykmc_tools.periodic_system_generator vacancies --nvac 1 5 10
python3 -m pykmc_tools.periodic_system_generator vacancies --indir path/to/structures --seed 42
```

**Config** — edit `config.VACANCIES`:
- `nvac_list`: list of vacancy counts (default: 1 through 10)
- `seed`: random seed for reproducible vacancy selection (default: 42)
- `layer_tol`: tolerance in Angstrom for identifying the topmost layer (default: 0.5)

**How it works:**
1. Scans `--indir` for `.xyz` files (prefers `*_minimized.xyz` if available)
2. Identifies topmost atomic layer (atoms with z > z_max - layer_tol)
3. For each vacancy count N: removes N randomly-selected surface atoms (seeded RNG ensures the 1-vacancy set is always a subset of the 2-vacancy set, etc.)
4. Outputs: `*_Nvac.xyz` files alongside the source structure

### What the run reports

After each subcommand completes, the tool prints:
- How many files were generated and where
- Key parameters (atom count, compositions, lattice info, step edge direction)
- For slabs: vacuum thickness, PBC, step atoms removed, fixed-layer z-cutoff
- For minimized structures: convergence info, final energy
- For vacancy variants: number of surface atoms available, vacancy counts created
- For GB: a reminder to copy the potential file into the output directory before running LAMMPS

## Available Potentials

**Potentials are not bundled with this package.** You must supply your own EAM potential files and set the relevant `potential_file` config key (or `--potential` CLI flag) to point at them.

Common sources:
- [NIST Interatomic Potentials Repository](https://www.ctcms.nist.gov/potentials/)
- [OpenKIM](https://openkim.org/)
- See the project README for further guidance.

The examples in this guide reference potential filenames such as `FeNiCrCoAl-heaweight.setfl`, `NiAlH_jea.eam.alloy`, `FeNiCr_EDDE_V2.eam`, and `Ni_v6_2.0_LKBeland2016.eam` — these are **not** included in the repository and must be obtained and placed at the paths you configure.

## Common Recipes

### Pure FCC metal with vacancy (e.g., Ni)
```python
LATTICE = {"type": "fcc", "a": 3.524}
SUPERCELL = {"nx": 8, "ny": 8, "nz": 8}
ELEMENTS = ["Ni"]
COMPOSITION = {"mode": "explicit", "list": [{"Ni": 1.0}]}
SINGLE_CRYSTAL = {"add_vacancy": True, "seed": 12345, "replicates": 1, "outdir": "periodic_system_generator/single_crystal_outputs"}
```
Note: For single-element, use explicit mode with fraction 1.0.

### Binary alloy sweep (Ni-Fe)
```python
ELEMENTS = ["Ni", "Fe"]
COMPOSITION = {"mode": "binary_sweep", "vary": "Fe", "min_at": 5, "max_at": 50, "step_at": 5}
```

### Ternary alloy grid (Ni-Fe-Cr)
```python
ELEMENTS = ["Ni", "Fe", "Cr"]
COMPOSITION = {"mode": "ternary_grid", "step_at": 10}
```

### FCC(001) flat slab with vacuum (pure Ni, ~10k atoms)
```python
LATTICE = {"type": "fcc", "a": 3.524}
SUPERCELL = {"nx": 16, "ny": 16, "nz": 10}
ELEMENTS = ["Ni"]
COMPOSITION = {"mode": "explicit", "list": [{"Ni": 1.0}]}
SLAB = {
    "surface": [0, 0, 1],
    "vacuum": 40.0,
    "step_edge": False,
    "boundary": "p p p",
    "outdir": "periodic_system_generator/slab_outputs",
}
```

### FCC(001) slab with [110] step edge (most physical for FCC)
```python
SLAB = {
    "surface": [0, 0, 1],
    "vacuum": 40.0,
    "step_edge": True,
    "step_fraction": 0.5,
    "step_direction": "diagonal",   # [110] close-packed step
    "n_fixed_layers": 3,
    "boundary": "p p p",
    "outdir": "periodic_system_generator/slab_outputs",
}
```

### FCC(001) slab with step edge along x or y
```python
# Step parallel to y-axis (remove atoms with x > Lx/2):
"step_direction": "x"

# Step parallel to x-axis (remove atoms with y > Ly/2):
"step_direction": "y"
```

### Slab with p p f boundaries (free z, for pyKMC non-periodic)
```python
SLAB = {
    "surface": [0, 0, 1],
    "vacuum": 20.0,
    "step_edge": True,
    "step_fraction": 0.5,
    "step_direction": "x",
    "n_fixed_layers": 3,
    "boundary": "p p f",
    "outdir": "periodic_system_generator/slab_outputs",
}
```

### Complete slab-to-pyKMC workflow (Ni-Fe binary sweep)
```python
# 1. config.py — set up Ni-Fe binary sweep with flat slab
LATTICE = {"type": "fcc", "a": 3.524}
SUPERCELL = {"nx": 22, "ny": 22, "nz": 10}
ELEMENTS = ["Ni", "Fe"]
COMPOSITION = {"mode": "binary_sweep", "vary": "Fe", "min_at": 5, "max_at": 30, "step_at": 5}
SLAB = {
    "surface": [0, 0, 1],
    "orientation": "110",
    "vacuum": 40.0,
    "step_edge": False,
    "boundary": "p p p",
    "n_fixed_layers": 3,
    "outdir": "periodic_system_generator/slab_outputs",
}
MINIMIZE = {
    "potential_file": "FeNiCr_EDDE_V2.eam",  # bring your own — not bundled
    "pair_style": "eam/alloy",
    "etol": 1e-10, "ftol": 1e-12, "maxiter": 10000, "maxeval": 10000,
}
VACANCIES = {"nvac_list": list(range(1, 11)), "seed": 42, "layer_tol": 0.5}
```
```bash
# 2. Generate slabs
python3 -m pykmc_tools.periodic_system_generator slab

# 3. Minimize with LAMMPS
python3 -m pykmc_tools.periodic_system_generator minimize

# 4. Create surface vacancies (1-10)
python3 -m pykmc_tools.periodic_system_generator vacancies

# Output: slab_outputs/ contains .data, .xyz, *_minimized.xyz, *_1vac.xyz ... *_10vac.xyz
# Each *_Nvac.xyz is ready to use as pyKMC initial_config.xyz
```

### Bulk defect cell — checkerboard (32k Ni cube, 4 vac + 4 SIA)
```python
BULK_DEFECTS = {
    "lat_type": "fcc", "element": "Ni",
    "a": 3.524, "ncell": 20, "orientation": "100",
    "assignment": "checkerboard",
    "sia_direction": "z", "half_sep": 0.9,
    "relax": True, "write_lammps_data": True,
    "potential_file": "<path>/Ni_v6_2.0_LKBeland2016.eam",  # bring your own — not bundled
    "pair_style": "eam/alloy",
    "etol": 1e-10, "ftol": 1e-12, "maxiter": 10000, "maxeval": 10000,
    "outdir": "bulk_defects_outputs/Ni_fcc_32000at_4vac+4sia",
}
```

### Bulk defect cell — random (8 Si vac + 8 <110> SIA in diamond Si)
Reproduces a loose reference ASE script as one CLI call, with PBC min-image
distance, seeded RNG, dumbbell-clearance verification, and a clean error if
the constraints are infeasible:
```bash
python3 -m pykmc_tools.periodic_system_generator bulk-defects \
    --assignment random --lat-type diamond --element Si --a 5.431 \
    --ncell 10 --n-vacancies 8 --n-sia 8 --min-sep 15 \
    --sia-direction 110 --half-sep 1.0 --seed 42 --no-relax \
    --outdir periodic_system_generator/bulk_defect_outputs/Si_diamond_8vac8sia
```

### Batch minimization of alloy sweep (legacy)
The `random_alloys/` directory contains an older batch minimization workflow:
1. Generate alloy `.data` files with `single-crystal` command (binary_sweep mode)
2. Copy files to `random_alloys/`
3. Run `python random_alloys/run_minimisations.py` — auto-detects element mapping from Masses comments, runs LAMMPS for all `.data` files, writes `summary.csv`

For new workflows, prefer the integrated `minimize` command instead.

### Common lattice parameters (Angstrom)
- Ni (FCC): 3.524
- Fe (BCC): 2.866
- Cu (FCC): 3.615
- Al (FCC): 4.050
- Cr (BCC): 2.910
- W (BCC): 3.165
- Si (diamond): 5.431
- Ge (diamond): 5.658
- C (diamond): 3.567

### Common GB orientations
- Sigma-5 <001> {310}: x=[0,3,1] y=[0,-1,3] z=[1,0,0] / x=[0,3,-1] y=[0,1,3] z=[1,0,0]
- Sigma-3 <110> {111} (twin): x=[1,-1,0] y=[1,1,-2] z=[1,1,1] / x=[-1,1,0] y=[1,1,-2] z=[1,1,1]

## Important Notes
- Always run from the directory where you want outputs written (relative `outdir` paths resolve from the cwd).
- Output directories: `periodic_system_generator/single_crystal_outputs/`, `periodic_system_generator/slab_outputs/`, `periodic_system_generator/gb_outputs/`
- The generator uses seeded RNG for reproducibility
- LAMMPS `.data` files use `atom_style atomic` format
- The `minimize` command auto-detects element names from `.data` file Masses comments — no manual element mapping needed
- The `vacancies` command prefers `*_minimized.xyz` files; if none exist, it falls back to any `.xyz` files in the directory
- GB scripts require a LAMMPS installation to actually run the simulations
- For slabs with `step_direction = "diagonal"`: the step runs along the [110] close-packed direction on FCC(001) — this is the most physically relevant step orientation

## Full Pipeline Summary
```
single-crystal / slab / grain-boundary     → Generate structures (.data + .xyz)
         ↓
minimize                                   → LAMMPS CG relaxation (*_minimized.xyz)
         ↓
vacancies                                  → Surface vacancy variants (*_Nvac.xyz)
         ↓
pyKMC simulation                           → Use *_Nvac.xyz as initial_config.xyz
```
