# kmos Export — Usage Guide

An experimental pipeline that translates the curated lattice-event catalogue
(`classified_events_with_families.csv`) into
[kmos](https://github.com/kmcos/kmcos) OTF Process descriptors. The goal is to
let kmos serve as a third reference engine alongside the off-lattice and
on-lattice KMC engines, and to unlock multi-site `actions` for concerted events
that a scalar rate cube cannot represent.

Install with `pip install ".[kmos]"`.

> **kmos itself is a separate external prerequisite.** The `[kmos]` extra pulls
> in `pydantic` (for the intermediate representation) but **not** the kmos
> Fortran package, which has its own toolchain (a Fortran compiler and build
> tools). kmos is imported **lazily**: the schema and translator modules are
> import-safe and fully testable without kmos installed; only the emitter and
> the actual XML/build step require it.

## The five modules

| Module | Role |
|---|---|
| `schema` | Pydantic intermediate representation — `CoordOffset`, `Condition`/`Action`/`Bystander`/`Process`/`Site`/`LatticeDescriptor`, `KmosProjectDescriptor`. Frozen models with cross-reference validators (site/species/formula symbols) and `nr_<species>_<flag>` counter naming that mirrors kmos. No kmos import; CI-safe. |
| `lattice_fcc100` | FCC(100) two-basis `Layer` factory. `build_layer_descriptor()` (pure-Python IR) and `populate_kmos_project()` (lazy kmos import). Cell `(d, d, a_lat)` with `d = a_lat / sqrt(2)`; site_a at frac (0, 0, 0), site_b at (0.5, 0.5, 0.5); 12 1NN at distance d verified by tests. |
| `translator` | Catalogue rows → list of process descriptors. The pilot `translate_pilot_surface_1NN()` emits 8 in-plane hops (4 directions × 2 sites) with event-weighted-mean Ea across the `nv1` buckets. |
| `emitter` | IR → kmos `Project` rendering (lazy kmos import). Switches between `rate_constant=` (local_smart) and `otf_rate=` (OTF) based on whether the descriptor carries bystanders. |
| `cli` | Command-line entry point. `build-pilot` emits a runnable kmos XML; `info` prints the IR descriptor as JSON without compiling. |

## Run

```bash
pip install ".[kmos]"   # the kmos Fortran package itself is a separate external prereq

pykmc-kmos-export build-pilot \
    --catalogue path/to/classified_events_with_families.csv \
    --out-xml /tmp/pilot.xml --temperature 500
```

This produces a kmos project XML (the pilot emits 8 processes, 1 layer, 2
species, 3 parameters). To inspect the intermediate representation without
compiling anything:

```bash
pykmc-kmos-export info \
    --catalogue path/to/classified_events_with_families.csv \
    --temperature 500
```

With kmos installed, you can then compile and run the project through the kmos
toolchain (`kmos export ...`). The pilot has been verified end-to-end against
kmos using the local_smart backend, with rates matching the Arrhenius
expectation.

## Status

This is an experimental, single-motif pilot. The catalogue translator currently
covers the surface 1NN in-plane family; bucket-by-bucket rates, the remaining
family ids, and concerted multi-site events are future work.
