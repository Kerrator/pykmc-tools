# Lattice Event Classification — Usage Guide

Cross-simulation analysis that loads the `reference_table.pickle` event
catalogues from a set of pyKMC simulations (filtered by potential), classifies
events under a barrier cutoff into FCC lattice move types, and extracts the
parameters and rate tables an on-lattice KMC model consumes.

Install with `pip install ".[analysis]"`.

## Three distinct paths

The workflow has three paths that should not be conflated:

1. **Event classification** — displacement-based typing via
   `classify_event_from_row()`, with optional saddle-point, GMM-threshold, and
   species-aware refinements.
2. **Per-simulation diagnostic lattice projection** — local-cluster projection
   via `lattice_map_events`. Useful for diagnostics, but **not** the
   authoritative cross-simulation KMC parameter source.
3. **Authoritative step-based global mapping** — environment counting for KMC
   rate extraction via `build_rate_table`. Replays selected 1NN steps against
   full trajectory frames, identifies the hopping vacancy from global
   vacancy-site changes, and counts true in-plane vacant neighbours.

## Run commands

Classify events and build the rate table with the console scripts (each has an
equivalent module form):

```bash
pykmc-classify-events            # or: python -m pykmc_tools.analysis.lattice_map_events
```

Per-simulation diagnostic mapping for a single directory:

```bash
python -m pykmc_tools.analysis.lattice_map_events /path/to/simulation/directory
```

Build the authoritative rate-lookup tables:

```bash
pykmc-build-rate-table           # or: python -m pykmc_tools.analysis.build_rate_table
```

A worked example is available at
`examples/analysis/classify_lattice_events.ipynb` (install the `notebook`
extra to run it: `pip install ".[notebook]"`).

## Classification rules

Events are classified by the primary moving atom's displacement into 14
subtypes, which `coarsen_event_type()` maps back to these 6 base types:

| Type | Criteria |
|---|---|
| `1NN_hop` | No layer change, displacement ≈ a/√2 = 2.49 Å (±0.5) |
| `2NN_hop` | No layer change, displacement ≈ a = 3.52 Å (±0.5) |
| `exchange` | Layer change (dz > 1.0 Å), 2+ atoms moved, displacement < a + 0.5 |
| `exchange_lateral` | Layer change, displacement ≥ a + 0.5 |
| `concerted` | 3+ atoms significantly displaced |
| `complex` | None of the above (flagged for review) |

Subtypes further distinguish cooperative/triple hops, directional exchange, and
interlayer hops. `classify_event_enhanced()` optionally refines boundary events
using saddle-point geometry and GMM-derived thresholds.

The classifier exposes enhanced helpers used by the notebook pipeline:
`compute_saddle_features()` (6 saddle-point geometry descriptors),
`compute_thresholds_gmm()` (GMM-based adaptive threshold fitting alongside the
geometric `compute_thresholds()`), `classify_event_adaptive()` (GMM-derived
acceptance windows), `classify_event_enhanced()` (saddle-assisted boundary
disambiguation + near-zero-barrier relaxation detection), and
`_extract_species_info()` (mover/partner species and NN species counts).
`classify_event_from_row()` accepts optional `include_saddle_features` and
`include_species` parameters.

## Pipeline

```
Raw events from sims (reference_table.pickle per sim)
        |
        v
[notebook] classify_lattice_events                (17 cells)
        |  cell 02: scan sims, filter by potential
        |  cell 04: classify_event_from_row() per row
        |  cell 04b: augment with Tier 1-4 ML descriptors
        |  cell 06: GMM-thresholded reclassification (displacement)
        |  cell 07: z-layer + floating-atom reclassification
        |  cell 17: export classified_events.csv (+ _enhanced.csv)
        v
classified_events.csv
        |
        v  (with audit_log.csv from the event viewer)
[step] family assignment
        |  declarative family registry + override priority
        v
classified_events_with_families.csv   <-- canonical input downstream
        |
        v  (separate aggregation pass)
[step] build the family rate table
        v
rate_lookup_table_family.csv
```

### Notebook cell map

| Cell | Purpose |
|---|---|
| 00 | Title; corpus filter (potential, barrier cutoff < 1.2 eV). |
| 01 | Standard imports (pandas, numpy, matplotlib, scipy). |
| 02 | Walk the `{nvac}vac/T{temp}/` tree; filter by potential. |
| 03 | Coverage matrix of (nvac, temp) combinations sampled. |
| 04 | **Base classifier**: `classify_event_from_row()` per sub-cutoff event. |
| 04b | **ML augmentation** (additive): Tier 1–4 features (mover depth, coordination, Ea/kT, reverse barrier, KMC fire count). |
| 05 | Validate saddle-point geometry (hop vs exchange discriminator). |
| 06 | Fit a 2-component GMM to displacement; derive adaptive thresholds (~2.15% reclassified). |
| 07 | **Z-layer + floating-atom reclassification** (subsurface relabelling; floating-atom artifact catch). |
| 08 | Species breakdown: tag mover / partner per event. |
| 09 | Displacement scatter: barrier vs move distance by move type. |
| 10 | Histogram: barrier per move type. |
| 11 | Arrhenius: mean Ea vs T per move type. |
| 12 | Vacancy-count dependence: barrier statistics vs nvac. |
| 13 | Forward/backward pair analysis. |
| 14 | Lattice-model parameter extraction. |
| 15 | Validation: analytical D from on-lattice rates vs off-lattice MSD. |
| 16 | Kinetic coverage per simulation (fraction of steps captured by 1NN + 2NN). |
| 17 | **Export**: `classified_events.csv`, the enhanced variant, rate tables, kinetic coverage. |

Reclassification waves are sequential — cell 06 (displacement-based GMM) feeds
cell 07 (z-layer + floating-atom). Don't reorder them.

## Conventions and constants

- **Active barrier window**: `energy_barrier < 1.2 eV` (above is dropped at
  cell 04).
- **NN distances** (Ni FCC): `NN1 = 2.49 Å`, `NN2 = 3.52 Å`.
- **Lattice parameter**: `a = 3.524 Å`.

### Family assignment status enum

The `assignment_status` column takes one of three values:

- `accepted` — a predicate matched a registered family. Feeds the rate table.
- `excluded` — the event was removed from the rate table (e.g. via an
  audit-override mechanism applied through the event viewer, recorded in the
  `audit_excluded` column). Does NOT feed the rate table.
- `unresolved` — no family matched. Reported, but does NOT feed the rate table.

### Bucket IDs

Auto-derived from each family's bucket rule. Examples: `nv1=5` (single axis —
the mover's 1NN vacancy count); `li=0_nv1=6` (two axes — layer index + 1NN
vacancy count). The bucket-ID format is a stable key for downstream consumers.

## Output files

All outputs land in the package's `lattice_event_classification/` directory:

| File | Description |
|---|---|
| `classified_events.csv` | Per-event classification (composition, sim_path, nvac, temp, Ea, move_type, displacement). |
| `classified_events_with_families.csv` | The curated catalogue: `classified_events.csv` plus `family_id`, `family_name`, `family_bucket_id`, `family_bucket_name`, `assignment_status` (`accepted`/`excluded`/`unresolved`), `assignment_note`, `audit_excluded`. Preferred input downstream. |
| `classified_events_enhanced.csv` | Per-event with saddle features, enhanced type, adaptive type, reclassification flags. |
| `saddle_feature_distributions.csv` | Saddle-point geometry descriptors. |
| `adaptive_thresholds.json` | GMM-fitted thresholds (nn1/nn2 centres, acceptance windows, confidence). |
| `mapped_1nn_steps.csv` | Step-level global vacancy mapping for selected 1NN hops (authoritative environment-count source). |
| `mapped_steps.csv` | Step-level mapping for all move types (superset of `mapped_1nn_steps.csv`). |
| `rate_lookup_table.csv` | Environment-dependent rate catalogue, kept for downstream callers. |
| `rate_lookup_table_directional.csv` | Directional rate table by (n_vnn, vacancy_pattern). |
| `rate_lookup_table_extended.csv` | Extended rate table by (n_vnn, n_vacant_2nn). |
| `rate_lookup_table_exchange.csv` | Exchange-event rate table by environment. |
| `rate_lookup_table_species.csv` | Species-dependent rate table (when multi-element data is available). |
| `lattice_parameters.json` | Parameter set for on-lattice KMC (barriers, prefactors, displacement vectors per type). |
| `kinetic_coverage.csv` | Per-simulation kinetic coverage (% steps/time captured by lattice moves). |
| `audit_log.csv` | Per-event human verdicts from the event viewer (see [event_viewer/usage.md](event_viewer/usage.md)). |
| `coverage_heatmap.png`, `displacement_scatter.png`, `barrier_distributions.png`, `temperature_dependence.png`, `vacancy_dependence.png`, `pair_analysis.png`, `diffusion_validation.png`, `kinetic_coverage.png`, `saddle_feature_distributions.png`, `gmm_threshold_comparison.png` | Diagnostic plots. |

## Reference-table schema

`reference_table.pickle` is a pandas DataFrame with one row per generic event:

| Column | Type | Description |
|---|---|---|
| `idx_ref` | int | Reference event index |
| `event_id` | int | Event identifier |
| `initial_positions` | ndarray (N,3) | Local-environment positions at the initial state |
| `saddle_positions` | ndarray (N,3) | Positions at the saddle point |
| `final_positions` | ndarray (N,3) | Positions at the final state |
| `initial_types` | ndarray (N,) | Atom types in the local environment |
| `energy_barrier` | float | Activation energy Ea (eV) |
| `k` | float | Rate constant at the simulation temperature (ps⁻¹) |
| `id_saddle` | int | Saddle-point identifier |
| `id_final` | int | Final-state identifier |
| `move_atom_idx` | int | Index of the primary moving atom within the local environment |
| `sym_matrix` | ndarray (3,3) | Symmetry rotation matrix |
| `sym_perm` | ndarray | Symmetry permutation |
| `idx_backward` | int | Index of the reverse event (may be out of range) |
| `dra` | float | Displacement from initial to saddle (Å) |

## Known quirks

- **Use trajectory frame 0 as the lattice reference**, not `initial_config.xyz`
  (pyKMC re-minimises at startup; positions can differ by tens of Angstroms).
- **Out-of-range `idx_backward`**: the catalogue can reference reverse events
  that were later pruned. Guard with membership checks before access.
- **Empty step logs**: simulations with only step 0 (no completed events)
  produce empty step DataFrames; guard accesses accordingly.
- **Legacy pickles**: some catalogues fail a bare `pandas.read_pickle`; use the
  viewer's compatibility loader (see [event_viewer/usage.md](event_viewer/usage.md)).
