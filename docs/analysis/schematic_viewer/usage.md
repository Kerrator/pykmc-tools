# Schematic Viewer — Usage Guide

Flat 2D triptych renderer for pyKMC events, in the visual language of the
Automatic Process Explorer (APE) figure from Trochet et al. — colour-coded
atoms by role, strong silhouettes, side-by-side **init / saddle / final**
panels with arrows.

This is the sibling of the Blender viewer:

- `pykmc_tools.analysis.blender_viewer` → photorealistic Cycles renders
  (animations, slides that need shininess, presentation flair).
- `pykmc_tools.analysis.schematic_viewer` → flat APE-style 2D figures (thesis
  chapters, static slides, journal supplements).

Both modules read the **same** `event_<...>.npz` files produced by
`pykmc_tools.analysis.blender_viewer.prepare`. One `prepare` run feeds both
viewers.

## Pipeline

```
reference_table.pickle ──▶ pykmc_tools.analysis.blender_viewer.prepare ──▶ event_<...>.npz
                                                                              │
                                       ┌──────────────────────────────────────┴───────────┐
                                       ▼                                                   ▼
                          pykmc_tools.analysis.blender_viewer.cli       pykmc_tools.analysis.schematic_viewer.cli
                          (photorealistic .blend / MP4)                 (flat .png / .pdf triptych)
```

The npz event files come from `pykmc_tools.analysis.blender_viewer.prepare`
(see [blender_viewer/usage.md](../blender_viewer/usage.md) for how to produce
them).

## Install and run

```bash
pip install ".[analysis]"
pykmc-schematic --npz path/to/event_<family>.npz --out-dir ./renders
# or: python -m pykmc_tools.analysis.schematic_viewer.cli ...
```

This module needs only matplotlib + numpy + scipy (all in the `analysis`
extra); no Blender, no MPI, no GPU. The `matplotlib.use("Agg")` switch is set
in the CLI before pyplot import, so headless / cluster runs work out of the box.

## CLI options

| Flag | Default | What |
|---|---|---|
| `--npz NPZ` | (required) | Prepared event npz from `blender_viewer.prepare`. |
| `--view VIEW` | `z` | `x` / `y` / `z`, or three comma-separated floats (e.g. `1,1,0`) for an arbitrary view vector. |
| `--side {forward,backward}` | `forward` | Which direction of the event to render. |
| `--show-cell` | off | Currently a no-op (the npz lacks cell info); emits a `FutureWarning`. |
| `--barrier-ev BARRIER_EV` | — | Override the saddle panel's Ea label. |
| `--out-dir OUT_DIR` | `Analysis/schematic_viewer/renders/` | Output directory. |
| `--active-idx ACTIVE_IDX` | (auto) | Comma-separated indices to colour yellow; overrides auto-detection. |
| `--coord-thr COORD_THR` | `9` | Undercoordination threshold. |
| `--rnei RNEI` | `3.5` | 1NN cutoff radius (Å). |
| `--disp-thr DISP_THR` | `0.5` | Displacement threshold for the motion-based co-mover rule (Å). |
| `--no-save` | off | Build but do not write PNG/PDF. |
| `-v`, `--verbose` | off | Verbose logging. |

### Examples

```bash
# render one event (default view: drop z)
pykmc-schematic --npz path/to/event_surface_1NN_inplane_idx242.npz --out-dir ./renders

# sweep three viewing axes for an event
for v in x y z; do
    pykmc-schematic --npz path/to/event_<family>.npz --view "$v" --out-dir ./renders
done

# arbitrary view vector (e.g. [110] direction)
pykmc-schematic --npz path/to/event_<family>.npz --view "1,1,0" --out-dir ./renders

# manually pick the yellow atoms (e.g. the 3 atoms of a cooperative hop)
pykmc-schematic --npz path/to/event_<family>.npz --active-idx 33,60,63 --out-dir ./renders
```

## Visual spec

| Role | Colour | Hex | Radius factor |
|---|---|---|---|
| Mover (the hopping atom) | vivid orange | `#FF6633` | 1.15× |
| Active neighbour (undercoordinated, near mover) | yellow | `#F4C430` | 1.0× |
| Regular substrate | light grey | `#CCCCCC` | 1.0× |
| Vacancy outline (optional) | dashed grey | `#666666` | – |
| Flow arrow | dark navy | `#1F3A5F` | – |

- Every atom carries a black silhouette (0.6 pt).
- Atoms are drawn back-to-front by projection-axis depth.
- White background, no axes / ticks / grid.
- Cell box rendering is currently a no-op — the npz pipeline doesn't carry cell
  data. `show_cell=True` will emit a `FutureWarning` to flag it.

## Role inference

The mover is read straight from the npz (`<side>_mover_idx`). The active
("yellow") set is computed automatically by intersecting two rules:

1. **Undercoordinated**: neighbour count `< coord_thr` (default 9 — the FCC slab
   convention).
2. **Near the mover**: within `rnei` Å of the mover (default 3.5 Å — one 1NN
   shell on FCC Ni).

This gives the tight ring around the defect that the APE figure shows, not the
entire slab surface. Override with `--active-idx i,j,k` or tweak the cutoffs
with `--coord-thr N --rnei R`.

## Conventions and constants

All constants live in `constants.py` (re-exported from the package root):

| Constant | Default | What |
|---|---|---|
| `MOVER_HEX` | `#FF6633` | Primary mover fill |
| `ACTIVE_HEX` | `#F4C430` | Yellow (undercoordinated near mover) |
| `SUBSTRATE_HEX` | `#CCCCCC` | Regular atoms |
| `ARROW_HEX` | `#1F3A5F` | Flow arrows |
| `ATOM_EDGE_WIDTH_PT` | `0.6` | matplotlib pt |
| `SCHEMATIC_RADIUS_SCALE` | `0.45` | × metallic radius |
| `MOVER_RADIUS_BOOST` | `1.15` | mover overscale |
| `DEFAULT_RNEI_A` | `3.5` | 1NN cutoff (Å) |
| `DEFAULT_COORD_THR` | `9` | undercoordination threshold |
| `DEFAULT_FIGSIZE_IN` | `(12, 4.5)` | 1×3 panel layout |
| `DEFAULT_DPI` | `300` | PNG dpi |

Element colours and metallic radii are imported from
`pykmc_tools.analysis.blender_viewer.constants` so the photo and schematic
renderers agree on element identity.

## Outputs

```
renders/        # your working output
```

Naming convention: `schematic_<fwd_idx_ref>_<sim_label>.{png,pdf}` — e.g.
`schematic_242_100Ni_5vac_T700.png`. Each render emits a PNG (300 dpi) and a
vector PDF side-by-side.

## Verification

`main()` runs three programmatic checks after each render and raises
`AssertionError` on failure:

1. **Shared axis limits** — `xlim` and `ylim` are identical across all three
   panels (so motion reads cleanly).
2. **Mover projection round-trip** — the rendered mover position matches the
   original 3D coordinates re-projected, to within 0.01 Å.
3. **Non-trivial PNG file size** — `> 5 kB` (catches silent matplotlib backend
   failures).

For a library caller that wants the figure object directly (no file output),
use `pykmc_tools.analysis.schematic_viewer.render.make_triptych_figure`.

## Known quirks

1. **`show_cell` is a no-op** — the blender_viewer npz pipeline doesn't write
   cell data. The flag emits `FutureWarning` and returns. If you need cell
   rendering, plumb cell through `blender_viewer/prepare.py` first (a separate
   task).
2. **`coord_thr=9` covers FCC slabs**; for other geometries the auto-set may
   need tuning. Use `--coord-thr` or `--active-idx` as escape hatches.
3. **Matplotlib backend** — `Agg` is forced in the CLI before pyplot import.
   Don't override unless you have a display and explicitly want interactive
   viewing.
4. **Mover projection round-trip tolerance** is 0.01 Å. If you change the
   projection basis maths, the verify step flags any drift.

## References

- Trochet et al., *Off-Lattice Self-Learning Kinetic Monte Carlo* — the APE
  figure that defines the visual language.
- [blender_viewer/usage.md](../blender_viewer/usage.md) — the photorealistic
  sibling and the shared npz data contract.
