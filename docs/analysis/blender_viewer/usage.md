# Blender Viewer — Usage Guide

Photorealistic Blender animation pipeline for pyKMC events. Animate a single
event (forward + backward) as a seamless loop, batch a whole event taxonomy
into a "showreel" MP4, or drive the mover along a physically correct NEB
minimum-energy path.

This is the sibling of the schematic viewer:

- `pykmc_tools.analysis.blender_viewer` → photorealistic Cycles renders
  (animations, slides that need shininess, presentation flair).
- `pykmc_tools.analysis.schematic_viewer` → flat 2D figures (thesis chapters,
  static slides, journal supplements).

Both modules read the **same** `event_<...>.npz` intermediates (see
[the input contract](../index.md)).

## What it can generate

1. **Single-event animations** — forward + backward, multiple styles, seamless
   loops, via `blender_viewer.cli.main()`.
2. **Batch event animations** — iterate over a `family_id` / taxonomy bucket
   and prep + render each, via `blender_viewer.showreel`.
3. **Static lattice figures** — FCC/BCC supercells, alloys, vacancies, slabs,
   via `blender_viewer.lattice`.
4. **Trajectory playback** — LAMMPS dump or multi-frame extxyz, via
   `blender_viewer.trajectory`.
5. **NEB image interpolation** — Bezier (auto-clamped) through the MEP, via
   `blender_viewer.neb`.
6. **Publication-grade stills** — Cycles, AgX, transparent RGBA, via
   `blender_viewer.render.configure_publication_still`.

What it does **not** do: run the KMC simulation, generate initial structures,
or compute numerical analysis (MSD, barriers, basin stats). Those live in
pyKMC and the other analysis tools.

## Host venv vs. Blender Python

The pipeline is split deliberately across two Python interpreters:

- **Host venv** (the one where you `pip install ".[analysis]"`) handles all
  pandas / ASE / pyKMC I/O. It reads `reference_table.pickle`, selects events,
  and writes numpy-only `.npz` intermediates.
- **Blender's bundled Python** (numpy only) reads the `.npz` and builds the
  scene.

The reason for the split: Blender's bundled numpy cannot unpickle the pandas
DataFrame written under a newer numpy ABI. The `.npz` intermediate avoids the
pickle path entirely, so the two interpreters never have to agree on a pandas
or numpy version.

Blender itself is **bring-your-own** — the `blender` extra pulls in no Python
deps (`pip install ".[blender]"` is a no-op marker); install Blender separately
and put it on your `PATH`.

## Host-side prep

Install the analysis extra (prep reads `reference_table.pickle` via pandas),
then dump one event pair to an `.npz`:

```bash
pip install ".[analysis]"   # prepare reads reference_table.pickle via pandas
pykmc-blender-prepare --sim /path/to/simulation --idx-ref-fwd 6467 --out /tmp/kmc_event.npz
# or: python -m pykmc_tools.analysis.blender_viewer.prepare --sim ... --idx-ref-fwd ... --out ...
```

`--sim` is a pyKMC simulation directory containing `reference_table.pickle`;
`--idx-ref-fwd` is the forward event's `idx_ref`; `--out` is the `.npz` to write.

## Blender-side build

Inside Blender's Python (headless `blender --background --python ...` or an
interactive session), import the package and build the scene:

```python
from pykmc_tools.analysis.blender_viewer.cli import main

# Loopable demo with an orbiting camera:
main(npz_path="/tmp/kmc_event.npz", style="loop", camera_style="orbit")
# True asymmetric backward with a static camera:
main(npz_path="/tmp/kmc_event.npz", style="dual", camera_style="static")
# Dramatized saddle crossing:
main(npz_path="/tmp/kmc_event.npz", style="loop", camera_style="dolly")
```

For lattices, trajectories and NEB the entry points are
`blender_viewer.lattice.spawn_atoms_instanced(...)`,
`blender_viewer.trajectory.play_trajectory_from_npz(...)`, and
`blender_viewer.neb.play_neb_from_npz(...)` — each with a matching host-venv
`dump_*_npz` helper that writes the `.npz` they read.

## Styles and cameras

Two orthogonal choices on `cli.main`:

| Flag | Value | What it does |
|---|---|---|
| `style` | `dual` | Two collections (Forward_Event / Backward_Event), visibility-toggled. Shows the true asymmetric saddle geometry of both directions. The two end frames differ at the atom-set level (edge-of-ball atoms differ), so a loop wrap has a minor pop. |
| `style` | `loop` | Single atom set; plays init → saddle → final → saddle → init. Passes through the saddle on the return but loops **seamlessly** — the first and last frames are pixel-identical. Best for GIFs / looping previews. |
| `camera_style` | `static` | Stationary 3/4 view. |
| `camera_style` | `orbit` | 360° pan around the mover over the full timeline. Keyframed so 0° at frame 1 and 360° ≡ 0° at the final frame — wrap-around is seamless. Linear interpolation for steady rotation. |
| `camera_style` | `dolly` | Breathing zoom: pull out → push in at the saddle → pull out at mid → push in at the backward saddle → pull out at the end. Dramatizes the barrier crossing. |

Recommended combinations:

- **`loop` + `orbit`** — looping demo GIF or short clip; seamless on both axes.
- **`dual` + `static`** — showing the actual asymmetric barrier geometry.
- **`loop` + `dolly`** — a dramatic single-event explainer (zoom on the barrier).

`close_pack=True` (on `cli.main` and the showreel builder) overrides per-element
radii with a uniform fraction of the actual minimum pairwise distance. Atoms
read as a dense crystal but never overlap, even at the saddle. It drops the
mover size boost (which would break no-overlap).

## Timelines

**Dual style** (24 fps):

| Frame | State |
|---|---|
| 1 | Forward initial (Forward_Event visible, Backward hidden) |
| 30 | Forward saddle |
| 60 | Forward final |
| 80 | Backward initial (visibility flips: Forward hidden) |
| 105 | Backward saddle |
| 130 | Backward final (≈ forward initial) |

**Loop style** (24 fps, last frame ≡ first frame):

| Frame | State |
|---|---|
| 1 | Initial |
| 30 | Saddle (outbound) |
| 60 | Final |
| 90 | Saddle (return) |
| 120 | Initial — loop boundary |

All location keyframes are Bezier with **Auto Clamped** handles, so the curve
passes cleanly through the saddle without overshoot. Orbit rotations use
**Linear** interpolation for steady pan speed.

## Scene structure

```
KMC_Event_<fwd>_<bwd>/
├── Forward_Event/              (neighbour subset, animated 1..60)
│   ├── fwd.mover               (highlighted; orange, emission, enlarged)
│   └── fwd.nei.000..nei.NNN
├── Backward_Event/             (neighbour subset, animated 80..130)
│   ├── bwd.mover
│   └── bwd.nei.000..nei.NNN
└── Templates/ (hidden)
    └── IcoTemplate             (subdivided icosphere shared across all atoms)
```

Forward and backward store **different** neighbour subsets — they are centred
on their respective movers, which sit at neighbouring lattice sites a couple of
Å apart. The two balls overlap but are not identical, so rather than align them
the `dual` style keeps them as separate visibility-toggled object sets.

## Material conventions

- Atoms share a single icosphere mesh for memory efficiency, with **per-object**
  material overrides (`material_slots[0].link = 'OBJECT'`) — **not** the
  shared-mesh material slot, which would force every atom to use the same
  material.
- `Mat_<Element>_neighbor`: Principled BSDF, element colour (Jmol/VESTA palette),
  moderate roughness.
- `Mat_<Element>_mover`: vivid orange, emission, slightly enlarged covalent
  radius — the mover always reads as the hot atom.
- Metallic atoms use Principled BSDF with high metallic and roughness in the
  0.25–0.35 window; below ~0.20 gives chrome pinpricks, above ~0.40 looks plastic.

## Showreel pipeline

`blender_viewer.showreel` batches one representative event per `family_id` into
a single compiled MP4. The CLI is staged so you can run one phase at a time or
the whole thing end to end:

```bash
pykmc-blender-showreel <subcommand>
# or: python -m pykmc_tools.analysis.blender_viewer.showreel <subcommand>
```

Subcommands: `select`, `curated`, `prepare`, `neb`, `build`, `render`,
`compile`, `draft`, `all`. The typical sequence:

1. **`select`** — pick one median-barrier event per family from
   `classified_events_with_families.csv`; write `manifest.json`. (`curated`
   instead reads the `render_flag` column the event viewer's audit panel sets,
   to render exactly the events you flagged.)
2. **`prepare`** — host venv: load the pickle for each selected event and dump
   its `EventPair` to an `npz/<family>.npz`.
3. **`neb`** *(optional)* — host venv + LAMMPS: run NEB per event and write
   `neb_npz/<family>.npz` so the mover follows the real MEP (see below).
4. **`build`** — Blender: build a loop-orbit scene per event and save a `.blend`.
5. **`render`** — Blender headless: render a PNG sequence per event.
6. **`compile`** — host shell + ffmpeg: per-family MP4s with drawtext overlays
   and a final concatenated showreel.

`all` runs the full chain. Useful flags: `--family-id` (which family to draft),
`--manifest` (point at `curated_manifest.json` instead of the default),
`--out-mp4` (final filename), `--engine`/`--samples`/`--fps`,
`--skip-existing` (resume a partial run), `--force` (override the flagged-event
cap), and `--parallel N`.

### Draft-then-batch

Iterating visual parameters (radius, pan arc, lighting, theme, camera distance)
on a full batch is slow. Draft on **one** representative event first:

```bash
pykmc-blender-showreel draft --family-id surface_1NN_inplane
```

This builds, renders and compiles a single event so you can review the look
quickly. Only once the look is locked do you rebuild and render the whole
batch. Selection step + `npz/` + `neb_npz/` are generated once per corpus and
reused across every draft.

Programmatic build inside Blender:

```python
from pykmc_tools.analysis.blender_viewer.showreel import build_all, DEFAULT_ROOT

build_all(
    manifest_path=DEFAULT_ROOT / "manifest.json",
    style="loop", camera_style="orbit",
    embed_title=False, close_pack=True,
)
```

Outputs land under a repo-relative `renders/showreel/` directory (gitignored —
regenerate on demand): `manifest.json`, `blend/event_<family>.blend`,
`mp4/event_<family>.mp4`, and the final compiled showreel MP4.

Selection rule: `assignment_status == 'accepted'`, `idx_ref != idx_backward`,
the median `energy_barrier` within each `family_id`, gated by a minimum
mover-displacement so pure-relaxation events aren't picked. Families with no
candidate meeting the gate are skipped with a warning.

### Parallel rendering

`showreel render --parallel N` runs N `blender --background` processes at once,
each on its own blend. The default is `--parallel 1`. On some macOS/Metal
configurations two Eevee processes can deadlock partway through a render (both
stall at 0% CPU with no error); if you try `--parallel 2`, add
`--skip-existing` so a partial failure resumes cleanly, and fall back to
`--parallel 1 --skip-existing` to finish the remainder serially.

## NEB (physically correct MEP)

The 3-keyframe loop (init / saddle / final) moves only the mover — Bezier can't
interpolate neighbour relaxation. For physically correct intermediate positions,
run LAMMPS NEB per event and keyframe **all** atoms at N images along the
minimum-energy path. NEB is the recommended path for any shareable / publication
render; the 3-keyframe Bezier is fine for drafts.

LAMMPS NEB needs one MPI rank per replica, so the module drives a LAMMPS
**binary** built with the REPLICA package (the bundled Python bindings usually
omit REPLICA). This module ships **no machine-specific paths** — it is
bring-your-own. Configure it via call arguments or environment variables:

| Variable / argument | Meaning |
|---|---|
| `PYKMC_LMP` (or `lmp_binary=`) | LAMMPS binary built with the REPLICA package. Falls back to `lmp` / `lmp_mpi` on `PATH`. |
| `PYKMC_MPIRUN` | MPI launcher matching the LAMMPS / mpi4py OpenMPI build. Default `mpirun`; set e.g. `srun` on clusters. |
| `PYKMC_EAM` (or `potential=`) | **Required** EAM potential file covering the event's elements. NEB raises if neither is supplied. |

The launcher is invoked as `mpirun -n 11 <lmp> -partition 11x1 -in neb.in` with
`--map-by :OVERSUBSCRIBE` so the 11 replicas can run on fewer physical cores.
Subset NEB freezes atoms beyond `mover_ball_A` of the mover's initial position
(`fix setforce 0 0 0`) — this approximates the full-system constraint without
the full background, which the pickle does not preserve.

```bash
# host venv + LAMMPS on PATH (or PYKMC_LMP set), PYKMC_EAM pointing at the potential
export PYKMC_EAM=/path/to/potential.eam.alloy
pykmc-blender-showreel select
pykmc-blender-showreel prepare
pykmc-blender-showreel neb       # writes neb_npz/<family>.npz per event
pykmc-blender-showreel build     # build step picks up neb_npz automatically (use_neb=True)
pykmc-blender-showreel render
pykmc-blender-showreel compile
```

Sanity checks the runner enforces (warnings if any fail): NEB converges within
the iteration cap; `|Ea_NEB − Ea_pickle| < 0.1 eV` per event; mover-position
drift below ~0.15 Å at the init/final keyframes (NEB re-minimises the endpoints
slightly — physically correct, not a bug).

## Verification

`cli.main` runs two programmatic assertions after building the scene — at the
forward-final frame and the backward-final frame, the mover's world position
must match the event's stored final positions within 1e-3 Å. For a visual smoke
test, scrub the timeline: the orange mover should hop one NN distance forward,
disappear and reappear at the visibility flip, then hop back.

## Known quirks

1. **Shared mesh = shared material slot.** Instanced icospheres share one mesh.
   `obj.active_material = mat` writes to the mesh's slot 0 and silently
   overwrites every instance. Always use the per-object override
   (`material_slots[0].link = 'OBJECT'` then assign `.material`).
   `spawn_atoms_instanced` already does this.

2. **Single-still file format.** A scene left configured for an animation
   container can't write a single image — the still render fails with "Cannot
   write a single file with an animation format selected". The `configure_*`
   helpers force PNG; set `file_format = 'PNG'` explicitly if you render a still
   from a raw scene.

3. **Orbit seamless close.** An orbit camera's last keyframe must sit at the
   total frame count (not total + 1) with angle 2π, so 360° ≡ 0° and the wrap
   is seamless. An off-by-one here causes a visible jump at the loop boundary.

4. **`reference_table.pickle` positions are NOT globally indexed** into
   `initial_config.xyz`. They are centred-per-event neighbour subsets from a
   minimized snapshot taken mid-run, not from the pristine initial config. Do
   not try to recover global indices by nearest-neighbour matching against the
   initial config — it mismatches by several Å. For event viz, use the pickle
   subset directly (which is what `cli.main` does). See
   [the `reference_table.pickle` gotcha](../index.md).

5. **Render loop stdin.** When looping a headless `blender --background` render
   over event IDs, read the IDs into a shell array first and iterate with a
   `for` loop. Piping into `while read` can silently skip events because a
   process in the pipeline consumes stdin from the shared pipe. Eliminate the
   pipe (array + `for`) for a reliable bulk render.

6. **Chunked render vs. compile.** If your render loop deletes frame
   directories after building each event's MP4, a compile step that reads frame
   directories will skip every event. For that pattern, compile from the
   existing per-event MP4s instead — generate native-resolution title cards,
   apply the drawtext overlay, and concatenate with `-c copy` so there's no
   re-encode.
