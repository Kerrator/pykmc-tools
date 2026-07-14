# KMC Event Viewer — Usage Guide

Interactive 3D browser **and ML-masking audit UI** for every KMC event in
every simulation under your data root (see [the input contract](../index.md)).
Built on Dash + Plotly, it runs as a standalone web app or inline in a Jupyter
notebook. Audit verdicts persist to `audit_log.csv` (in the package's
`lattice_event_classification/` directory), which is the labeled mask
downstream ML training consumes.

The app has three linked panels:

1. A **3D viewer** of one event's initial → saddle → final configuration.
2. An **audit side-panel** where you record a verdict (confirm / reclassify /
   flag / ignore) with an optional `move_type`, `family_id`, or
   `family_bucket_id` override and free-text notes.
3. A **descriptor scatter** below (defaults to `move_dist` vs `|move_dz|`
   colored by `move_type`) that acts as the primary event picker — any of the
   33 numeric columns in `classified_events.csv` (including all 31 Tier 1–4 ML
   descriptors) can be used as x/y axes or continuous color, `family_id` is
   available as a categorical color mode, and optional family / bucket
   checklists narrow the scatter to one curated FCC family and/or bucket. Click
   a point to load it in the 3D viewer, or box/lasso-select a region to
   batch-audit.

## Install and launch

```bash
pip install ".[viewer]"
pykmc-event-viewer                       # http://127.0.0.1:8050
# or: python -m pykmc_tools.analysis.event_viewer.app  (port via EVENT_VIEWER_PORT)
```

Startup prints how many simulations and classifier rows were loaded. To run on
a different port, set `EVENT_VIEWER_PORT=8052` in the environment before launch.

### Inside a Jupyter notebook

Run both code cells of the bundled `event_viewer.ipynb` top-to-bottom. The app
embeds as an iframe inside the second cell's output (Dash's
`jupyter_mode="inline"`). **Click into the iframe once** so keyboard focus is
inside it — then the ← ↑ → hotkeys work. The notebook uses a distinct port by
default so it doesn't collide with the standalone server if you also have that
running.

## Simple viewer

For a general audience that just wants to *look* at a run's events — no
classification, no auditing — there is a second, deliberately minimal app:
`pykmc_tools.analysis.event_viewer.simple`. It browses the events of one
simulation in 3D and shows each event's energies. It has **none** of the full
viewer's descriptor scatter, audit log, classification joins, camera-lock /
view-defaults, CNA coloring, direction overlays, or keyboard shortcuts.

```bash
pip install ".[viewer]"

# Discovery mode — lists every run under your data root in a dropdown:
PYKMC_KMC_ROOT=/path/to/kmc pykmc-event-viewer-simple      # http://127.0.0.1:8060
# or: python -m pykmc_tools.analysis.event_viewer.simple

# Single-run mode — point it straight at one run directory (or its pickle):
python -m pykmc_tools.analysis.event_viewer.simple --run /path/to/run
python -m pykmc_tools.analysis.event_viewer.simple \
    --run /path/to/run_a --run /path/to/run_b            # repeat for a few runs
```

The port defaults to `$SIMPLE_EVENT_VIEWER_PORT` then `8060`; `--port` and
`--host` override it. `--run` accepts a run directory or a direct
`reference_table.pickle` path and may be repeated.

Inside Jupyter, run the bundled `examples/analysis/simple_event_viewer.ipynb`
top-to-bottom to embed this viewer inline (it uses a distinct port so it won't
collide with the standalone server).

**Controls**

| Control | What it does |
|---|---|
| **Run** | Dropdown of discovered runs (or a fixed label when you pass a single `--run`). |
| **Event** | Dropdown of `#idx — barrier (eV)` for the run, plus **← Prev** / **Next →** to step through in `idx_ref` order. |
| **Barrier overview** | A small scatter of forward barrier (eV) vs event index. Click a point to jump to that event; the selected event gets a gold ring. |
| **Frame** | initial / saddle / final (default initial). |
| **Render** | markers (default) or spheres. |
| **Overlay: vacancies** | On by default — open diamonds at empty lattice sites. |
| **Atom radius (Å)** | 0.3 – 3.0, default 1.25 (Ni metallic radius). |

**What it shows** — the same Plotly 3D event figure as the full app (mover
highlighted, initial → saddle → final path), an info card with the forward
barrier `Ea`, the reverse barrier (the `energy_barrier` of the `idx_backward`
event, or *n/a* when it can't be resolved), `ΔE = Ea − Ea_rev`, the rate `k`
(s⁻¹), the mover displacement `dra` (Å), the mover element and atom index, and
the atom count — plus a mini energy profile through initial → saddle → final.

Use the full [audit viewer](#kmc-event-viewer--usage-guide) instead when you
need move-type classification, the descriptor scatter, or to record audit
verdicts; reach for the simple viewer when you only want to browse geometry and
energies.

## 3D viewer controls

| Control | What it does |
|---|---|
| **Composition / Vacancies / Temperature** | **Multi-select** dropdowns — they filter which events appear in the scatter below. The 3D viewer loads whichever single event is clicked. |
| **Event** | Within-run stepper — populates once you click a point on the scatter. `#idx — barrier (eV) — move_type` |
| **Frame** | ← initial, ↑ saddle, → final (or click the pill buttons) |
| **Color by** | `element` (Ni / Fe / Cr colors) or **CNA** (FCC / HCP / BCC / ICO / OTHER / BOUNDARY) |
| **Render** | `markers` (fast, pixel-fixed Scatter3d sprites) or **spheres** (Mesh3d — true 3D, atoms in the foreground look larger) |
| **Projection** | `perspective` (default) or `orthographic` (isometric feel) |
| **Overlay: vacancies** | Off by default. Toggle on to show open-diamond markers at empty lattice sites in each frame, with faint ghost diamonds showing where vacancies sit in the other two frames. |
| **Atom radius (Å)** | 0.3 — 3.0, default 1.25 (Ni metallic radius). Scales marker pixel size in markers mode; actual sphere radius in data units in spheres mode. |

The mover atom is always highlighted — in markers mode with an amber outline,
in spheres mode as a lightened shade of its element color. A red polyline
traces its initial → saddle → final path across all frames.

Your camera (rotate / zoom / pan) is preserved across every control change, so
you can set a viewing angle once and explore freely.

## Scatter (displacement + ML descriptor space)

| Control | What it does |
|---|---|
| **Scatter graph** | Default axes: `move_dist` vs `|move_dz|`. Default color: per-`move_type` categorical palette. Reference lines at 1NN (2.49 Å), 2NN (3.52 Å), and the 1 Å layer-change threshold — shown **only** on the default axes. Audited events get a black ring. |
| **Move-type checklist** | Toggle traces on/off. Each label highlights in its scatter color on hover; checked labels get a colored underline matching the trace. |
| **Families checklist** | Narrow the scatter to one or more curated FCC families. Empty = no family filter. Populates from `classified_events_with_families.csv`. |
| **Buckets checklist** | Narrow further by `family_bucket_id` (e.g. `nv1=5`, `li=0_nv1=6`). Options reflect the buckets actually present in the currently selected families; toggling the Families list re-populates this list automatically. |
| **X axis / Y axis dropdowns** | Pick any of the 33 numeric columns in `classified_events.csv` as the x or y axis. Includes all ML descriptors (Tiers 1–4: `disp_top{1-5}`, `Ea_over_kT`, `mover_depth_{initial,final,delta}`, `nn{1,2}_count_{Ni,Fe,Cr}`, `coord_mover_{initial,final,saddle}`, `path_straightness`, `bonds_{broken,formed}_init_to_saddle`, `Ea_gap`, `reverse_barrier`, `kmc_fire_count`, etc.). Search-as-you-type in the dropdown. |
| **Color by dropdown** | `move_type (categorical)` uses the existing palette. `family_id (categorical)` uses a dedicated 14-hue palette. Any numeric column switches to a continuous Viridis colorscale with a colorbar. |
| **Filter by column + min/max** | Pick any numeric column; enter min and/or max; scatter is filtered to rows in that range. Composes with the composition / vacancies / temperature cascade. |
| **Options: merge up/down** | Collapse directional suffixes (`_up`/`_down`/`_lateral`) into base types via `move_type_base`. |
| **Options: show only un-audited** | Hide events that already have a row in `audit_log.csv`. |
| **Click** | Load the clicked event into the 3D viewer and audit panel. |
| **Box / lasso select** | Drag on the plot to pick a region; the audit panel shows `📦 N events selected`. Double-click to clear. |

The ML descriptor dropdowns are populated from the scatter frame at app startup
via `numeric_scatter_columns(...)`.

## Auditing the classification

The audit panel to the right of the 3D viewer records your verdict on the
currently loaded event (and, with box-select, on an entire region at once).

| Field | Values / effect |
|---|---|
| **Verdict** | `confirm` (classifier got it right) · `reclassify` (wrong label, fill an override) · `flag` (suspicious but no override yet) · `ignore (mask out)` (exclude from ML training) · `unset` |
| **Override move_type** | Only meaningful when verdict = `reclassify`. Options cover every value in `ALL_TYPES` and `ALL_TYPES_BASE`. |
| **Override family_id** | Only meaningful when verdict = `reclassify`. Direct pick from the 14 curated families. Bypasses seed-rule matching — this value is trusted verbatim. |
| **Override family_bucket_id** | Free-form text (e.g. `nv1=5`, `li=0_nv1=7`). Optional; when empty, the family's environment rule derives the bucket from the row. |
| **Notes** | Free-text — why you chose this verdict, observations about the local environment, etc. |
| **Save audit** | Upserts one row for the current event into `audit_log.csv`. |
| **Apply to selection** | Writes the same verdict / overrides / notes to every event inside the current box or lasso selection. Counts are shown in the status line after save. |

The header above these fields shows the current `move_type`, `family_id` /
`family_bucket_id`, and `assignment_status` so you can see what the family
assignment landed on before you override.

> **Note:** `interlayer_hop_down` events with `|d| > 3 Å` (atoms that detached
> from the surface) are reclassified as `relaxation` **in the classification
> pipeline** itself, not here — no manual flagging step is needed.

### Audit-log schema

`audit_log.csv` lives in the package's `lattice_event_classification/`
directory and is keyed by `(composition, nvac, temp, idx_ref)`. Re-saving the
same key upserts — one row per event. Columns (in order):

| Column | Type | Notes |
|---|---|---|
| `composition` | str | "100Ni", "95Ni_5Cr", etc. |
| `nvac` | int | Number of vacancies |
| `temp` | float | Temperature (K) |
| `idx_ref` | int | Event index in run |
| `original_move_type` | str | Classifier's label at audit time (snapshot) |
| `verdict` | str | `confirm` / `reclassify` / `flag` / `ignore` / `unset` |
| `override_move_type` | str | Empty when unused |
| `override_family_id` | str | Curated family; empty when unused |
| `override_bucket_id` | str | e.g. `nv1=5`, `li=0_nv1=6`; empty when unused |
| `override_direction_id` | str | Direction override; empty when unused |
| `notes` | str | Free-text observations |
| `render_flag` | str | "1" = curated for showreel; "" = not flagged |
| `updated_at` | str | ISO timestamp |

Older audit logs written before the family-override columns existed load
cleanly — the loader back-fills the missing columns with empty strings.

Downstream code can read the log without touching the Dash app:

```python
from pykmc_tools.analysis.event_viewer.audit import load_audit, audited_keys

df = load_audit()
ignored = set(audited_keys(df[df["verdict"] == "ignore"]))
```

### Scatter customdata schema

Each scatter point's `customdata` is a 6-element list:

```python
[composition, nvac, temp, idx_ref, energy_barrier, move_type]
```

The **halo overlay trace** (the gold ring marking the selected event) has
**no customdata**. When handling a `clickData` event, iterate the points list
and pick the first one with valid customdata — do NOT read
`points[0].customdata` blindly.

### Camera state

Two-layer camera persistence keeps your viewing angle stable:

1. **Live session** — a `camera-store` holds
   `{idx_ref, eye: {x,y,z}, center: {x,y,z}, up: {x,y,z}}`. It is updated by a
   clientside callback when you rotate / pan / zoom, read back on every figure
   rebuild, and applied via `make_event_figure(camera_state=...)`. It survives
   intra-event toggles (frame switch / atom-size / color mode / overlays) and
   lives only for the browser session.
2. **Persistent default** — a `view_defaults.json` next to `audit_log.csv`,
   keyed by `f"{composition}|{nvac}|{temp:.1f}|{idx_ref}"`. Written when you
   click the **🔒 Lock view** button in the viewer toolbar, and read as a
   fallback when the live store has no fresh match (e.g. fresh page load).

Priority order when rendering a figure:

```
1. Live camera-store (idx_ref matches) → use it
2. view_defaults.json default for this event → use it
3. None → Plotly auto-fits to the bounding box
```

## Keyboard shortcuts

Arrow keys switch the Frame — **but only when no input, dropdown, or slider has
keyboard focus**, so typing into dropdowns and sliding the radius slider with
← / → continue to work normally.

| Key | Frame |
|---|---|
| ← | initial |
| ↑ or ↓ | saddle |
| → | final |

## Data sources

- **Simulations** — discovered from your data root (see
  [the input contract](../index.md)). The viewer expects the standard 4-level
  layout `{composition}/{N}vac/T{temp}/{coloring}/` with a
  `reference_table.pickle` inside.
- **Move-type + family labels** — the viewer prefers
  `classified_events_with_families.csv`, which carries the curated `family_id`,
  `family_bucket_id`, and `assignment_status` columns on top of the raw
  classifier output. It transparently falls back to `classified_events.csv`
  when the family-tagged export is absent — the audit panel then just shows
  empty family fields. Labels are joined to the event catalogue on
  `(idx_ref, energy_barrier)` with a ±1e-6 eV tolerance (the CSV's `sim_label`
  collapses all compositions under the same short key, so a barrier match is
  needed to disambiguate). If the CSV is missing, every event renders with
  `move_type = "unclassified"` and the viewer still works. Old CSVs lacking the
  `composition` column are tolerated — rows default to `composition = "100Ni"`.
- **Audit log** — `audit_log.csv`. Optional read, absent on first launch,
  created on first save from the audit panel.

Legacy `reference_table.pickle` files written by older pandas are handled
transparently — the data loader falls back to a scoped compatibility unpickler.
See the [`reference_table.pickle` gotcha](../index.md) for details.

## As a direct Plotly figure

If you just want a static figure for a paper — no Dash, no app — the underlying
builder is importable:

```python
from pykmc_tools.analysis.event_viewer.data import (
    discover_runs, load_events, load_classifications,
)
from pykmc_tools.analysis.event_viewer.plots import make_event_figure

sim = next(
    s for s in discover_runs()
    if s.composition == "100Ni" and s.n_vacancies == 8 and s.temperature == 600.0
)
events = load_events(sim, load_classifications())
row = events[events["move_type"] == "1NN_hop"].iloc[0]

fig = make_event_figure(
    row, frame="saddle", color_mode="cna",
    render_style="spheres", atom_size=0.9, show_vacancies=True,
)
fig.show()                          # or fig.write_image("event.png")
```

The figure builders (`plots`, `scatter`, `scatter_palette`, `audit`,
`spheres`, `analysis`) have **no Dash dependency** — they're pure Plotly /
NumPy / SciPy / pandas, reusable from any notebook.

## Troubleshooting

**"Pick composition, vacancies, temperature." shown indefinitely** — no
simulations were discovered. Check that your data root exists with the 4-level
layout.

**Status bar shows "Loaded 0 events … (pickle missing or unreadable)"** — that
run's `reference_table.pickle` is missing, a new-format failure, or genuinely
corrupted. The loader logs a warning and skips genuinely corrupt files rather
than crashing on the first one.

**Every event is `unclassified`** — the classifier hasn't been run for that
composition/nvac/temp combo, or its rows don't match by barrier. Run the
classification pipeline first if you want move_type labels (see
[classification/usage.md](../classification/usage.md)).

**Keyboard hotkeys do nothing** — click into the 3D plot area (or anywhere
outside the dropdowns and slider) first to give the page keyboard focus. When
the slider thumb is focused the arrow keys adjust the slider instead, which is
intentional.

**Spheres mode is sluggish** — switching from markers to spheres builds
`n_atoms × 80` triangles in one `Mesh3d` (~10k for a 130-atom cutout). First
render takes 1–2 s. Subsequent frame toggles with the same event are instant
(CNA results are cached per event+frame).

**Atoms at the edge of the cutout look wrong in CNA mode** — they are. The CNA
algorithm needs a full 1st / 2nd NN shell to classify, which boundary atoms
don't have. The viewer labels the outer 15 % shell as `BOUNDARY` (light grey)
instead of misleadingly calling them `OTHER`.

**Port already in use** — set a different `EVENT_VIEWER_PORT` before launch, or
free the port (`lsof -i :8050 -P -n` shows what holds it).

**`Apply to selection` does nothing** — a double-click on the plot clears the
current selection (Plotly default). Drag a fresh box / lasso, then click the
button.

**Audited ring doesn't appear after I save** — the scatter only re-renders when
filters/options change or the internal `audit-refresh` store bumps. Every
successful save bumps it, so either the save itself failed (check the
`audit-status` line under the buttons) or the CSV path is unwritable.
