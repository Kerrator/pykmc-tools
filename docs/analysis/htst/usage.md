# HTST Prefactors — External Workflow (not a bundled module)

> **HTST is not shipped in this package.** Harmonic Transition State Theory
> (HTST) prefactor computation is an **external / companion workflow** — there
> is no `htst` module inside `pykmc_tools.analysis`, and nothing here imports or
> runs it. This page documents the *theory, output schema, and limitations* of
> that external workflow so you understand the artefact it produces: a
> per-family `family_prefactors.csv`, which the on-lattice KMC engine's
> prefactor loader can consume to replace a constant Debye-ballpark prefactor
> with per-family Vineyard values.

The HTST workflow takes pyKMC reference events (or canonical Ni(100) slab
geometries) and computes:

- **Vineyard ν₀** — the harmonic-approximation prefactor in the rate
  expression `k(T) = ν₀ · exp(-Eₐ / kᵦT)`. This replaces a constant
  `k₀ = 1×10¹³ Hz` (Ni Debye ballpark) with a per-family value derived from the
  actual Hessian spectrum of the transition.
- **κ (Sharia & Henkelman 2016 RPA recrossing correction)** — the
  multiplicative correction `0 < κ ≤ 1` accounting for trajectories that cross
  the dividing surface multiple times before committing. The full rate becomes
  `k(T) = κ · ν₀ · exp(-Eₐ / kᵦT)`.

The output is a per-family `family_prefactors.csv`. As of the latest validated
results, ν₀ values for `surface_1NN_inplane` (13.1 THz) and
`subsurface_1NN_inplane` (27.6 THz) are validated, while κ values are still NaN
(a perturbation-theory breakdown — see [Known limitations](#known-limitations)).
The workflow therefore operates in **bare-Vineyard mode** (k₀_eff = ν₀, no κ
correction).

---

## Theory

### Vineyard's harmonic prefactor (HTST)

Vineyard (1957) showed that for a first-order saddle on a multidimensional PES,
the rate of crossing under HTST is

```
k_HTST(T) = ( Π_{i=1..N} ω_i^init / Π_{i=1..N-1} ω_i^sad ) · exp(-Eₐ / kᵦT)
          = ν₀ · exp(-Eₐ / kᵦT)
```

where the `ω_i^init` are the `N` positive normal-mode frequencies at the
initial-state minimum, the `ω_i^sad` are the `N-1` positive normal-mode
frequencies at the saddle (the single imaginary mode is dropped), and ν₀ is the
**Vineyard prefactor** (units: Hz). The ratio of mode products gives the
harmonic entropy difference between the initial state and the saddle. For
typical FCC vacancy hops, ν₀ ~ 5–30 THz.

### Beyond HTST: the recrossing correction κ

HTST assumes any trajectory that crosses the saddle commits to the product side
(no recrossings). For real systems, anharmonic coupling between the reaction
coordinate and the bath modes can cause the trajectory to oscillate near the
saddle before committing. Sharia & Henkelman 2016 (*New J. Phys.* **18**,
013023) derived an analytic correction:

```
κ = exp[ -(α_h + α_f) kᵦT / (1 + α_f kᵦT) ]
```

where `α_h = ½ [Tr G]²` and `α_f = Tr(G Gᵀ)` are scalars built from a
`2N × 2N` matrix `G` encoding the coupling between the imaginary mode ω₀ and the
real modes ω_i via the **coupling matrix** Λ_ij (the mass-weighted third
derivative of the potential). For weak coupling, κ → 1 (HTST is exact); for
strong coupling, κ < 1 (the rate is slower than HTST predicts).

### Mass-weighted Hessian convention

All quantities use a single unit convention:

| Quantity | Units | Notes |
|---|---|---|
| Hessian `H_mw` | eV/(amu·Å²) | mass-weighted force-constant matrix |
| Eigenvalue `λ_i` of `H_mw` | eV/(amu·Å²) | equals `ω_i²` in natural units |
| ℏω in eV | eV | `ℏω = HBAR_OMEGA_EV · √λ_i`, with `HBAR_OMEGA_EV ≈ 0.06466 eV / √(eV/(amu·Å²))` |
| dQ (mass-weighted Cartesian) | √amu·Å | conjugate to `H_mw` for finite differences |
| `kᵦT` | eV | `kᵦ = 8.617333 × 10⁻⁵ eV/K` |
| ν₀ | Hz | Vineyard prefactor |

---

## How the external workflow is structured

The companion workflow builds clean Ni(100) slab geometries from scratch, finds
the saddle via NEB (optionally Dimer-refined), computes mass-weighted Hessians
at the minimum and saddle, and returns ν₀ + κ. It auto-freezes surface atoms
above a buried subsurface vacancy to prevent spurious soft modes.

Three motifs are supported (the motif name matches a `family_id`):

| Motif | Vacancy site | Hop distance |
|---|---|---|
| `surface_1NN_inplane` | top layer | a/√2 ≈ 2.49 Å |
| `subsurface_1NN_inplane` | layer 1 | a/√2 ≈ 2.49 Å |
| `surface_2NN_diagonal` | top layer | a ≈ 3.52 Å |

A per-event variant (reading `(initial_positions, saddle_positions)` from
`reference_table.pickle` and running Hessians on local clusters) was tried but
parked: per-event cluster outer atoms are not true stationary points of the
cluster-only potential, so their Hessians give spurious soft modes that inflate
ν₀. The canonical-slab approach avoids this by building geometrically clean
slabs where every free atom is a true stationary point — at the cost of one ν₀
per family rather than per event, which is acceptable for correcting
bucket-averaged barriers.

---

## Output schema (`family_prefactors.csv`)

One row per motif, 22 columns:

| Column | Type | Meaning |
|---|---|---|
| `motif` | str | Family ID — must match the family registry |
| `T_K` | float | Temperature in K (the rate cube is baked at one T) |
| `n_free` | int | Number of free atoms in the Hessian region |
| `Ea_eV` | float | NEB-derived activation energy |
| `omega0_eV` | float | ℏω of the imaginary mode at the saddle |
| `omega0_THz` | float | Same, in THz |
| `nu0_Hz` | float | **Vineyard prefactor** |
| `nu0_THz` | float | Same, in THz |
| `kappa_RPA` | float \| NaN | Sharia & Henkelman 2016 RPA κ |
| `kappa_HF` | float | Simpler Hartree-Fock κ |
| `alpha_h`, `alpha_f`, `alpha_f_kT` | float | κ formula scalars (provenance) |
| `k0_assumed_Hz` | float | The k₀ this is compared against (1×10¹³) |
| `rate_correction_factor` | float | ν₀·κ / k₀_assumed |
| `saddle_converged` | bool | NEB+Dimer reached the convergence threshold |
| `fmax_at_saddle_eV_per_A` | float | Max force at the saddle (post-refinement) |
| `neb_n_images` | int | Number of NEB images used |
| `free_radius_A` | float | Hessian free-region radius |
| `delta_q0` | float | FD step along the imaginary mode (√amu·Å) |
| `dx` | float | FD step for the force-constant matrix (Å) |
| `notes` | str | Free-form provenance |

### How the on-lattice engine consumes it

The on-lattice KMC engine's prefactor loader reads `motif`, `T_K`, `nu0_Hz`,
`kappa_RPA`, and `saddle_converged`, returning a per-family prefactor mapping.
Its filtering rules:

- Drop rows with `saddle_converged == False` (unless explicitly overridden).
- Drop rows with ν₀ outside `[10¹⁰, 10¹⁴]` Hz (sanity range).
- Drop rows with κ outside `(0, 1.0001]` — unless `kappa_RPA = NaN`, in which
  case bare-Vineyard mode kicks in.
- Filter by the target temperature.

When `kappa_RPA = NaN` and bare-Vineyard mode is allowed (the default),
`k0_eff = ν₀` (no κ correction).

---

## Validated results

Two motifs validated end-to-end on an EAM Ni potential at T = 500 K:

| Motif | n_free | Ea (eV) | ω₀ (THz) | ν₀ (THz) | k₀ correction | Notes |
|---|---|---|---|---|---|---|
| `surface_1NN_inplane` | 35 (r=6 Å) | 0.629 | 2.6 | **13.1** | 1.31× | literature: 5–15 THz ✓ |
| `subsurface_1NN_inplane` | 41 (r=6 Å + auto-frozen surface above mover) | 0.826 | 2.9 | **27.6** | 2.76× | literature for FCC bulk-like 1NN: 10–30 THz ✓ |

Both: κ_RPA = NaN, κ_HF = 0 (perturbation-theory breakdown, below). The Ea for
`surface_1NN` matches the catalogue's `surface_1NN_inplane / nv1=0_nv2=0` mean
(0.646 eV) within 3%.

---

## Known limitations

### κ_RPA still NaN (open issue)

Runs produce `κ_RPA = NaN` because `α_f · kT ≈ 10⁹` versus the safety threshold
of 0.5 — the perturbation-theory-breakdown guard. The suspected cause is a
unit/scaling issue in the Λ pipeline (the coupling matrix is computed with units
`eV·amu^(-1.5)·Å^(-3)` but the G-matrix formula assumes `eV²`; the conversion
factor is ambiguous). Re-derivation from the Sharia & Henkelman equations is
needed. Mitigation: bare-Vineyard mode (k₀_eff = ν₀) is used when κ is NaN. ν₀
alone is still the dominant correction (~10–100% magnitude); κ is typically a
5–30% effect for well-behaved saddles.

### Surface-layer soft modes for subsurface motifs

The auto-freeze (freeze atoms above `mover_z + a/4`) works for single-vacancy
subsurface 1NN, but is wrong for motifs that need surface flexibility (e.g.
surface–subsurface exchange). Per-motif freeze configuration may be needed for
the exchange family.

### NEB convergence threshold

NEB runs with `fmax = 0.05` and the climbing image relaxed to `fmax × 2 = 0.10`,
giving saddles converged to ~0.10 eV/Å — slightly loose by ART/Dimer standards.

### Single potential / single T

Each `family_prefactors.csv` row carries a `T_K` column; the rate cube is baked
at a single T per build, and the loader filters to the target T. Multi-T builds
require running the workflow at each T and accumulating into the CSV.

### One ν₀ per family, not per (family, n_vac)

ν₀ is computed for a single representative geometry per family. The Vineyard
prefactor's environment dependence is assumed to be captured by Eₐ alone — a
reasonable approximation for FCC vacancy hops where the mode density is
dominated by bulk-like phonons. For environments with strong anharmonic
coupling, a per-bucket ν₀ may be needed in future.

### Caveat — Vineyard alone widens the 1-vac MSD gap

The 1.31× `surface_1NN` correction makes an existing MSD overshoot *worse*, so
the dominant residual is not a Vineyard issue; the leading suspects are
catalogue under-representation of truly-isolated subsurface 1NN events and basin
acceleration in the multi-vacancy reference. The HTST work is still worth doing
for *correctness*; it just doesn't close the residual gap on its own.

---

## References

1. **Sharia, O. & Henkelman, G.** "Analytic dynamical corrections to transition
   state theory." *New J. Phys.* **18**, 013023 (2016). The core paper for
   κ_RPA (eqs. 9, 16–18, 29, 33).
2. **Vineyard, G. H.** "Frequency factors and isotope effects in solid state
   rate processes." *J. Phys. Chem. Solids* **3**, 121 (1957). The original
   harmonic-prefactor derivation.
3. **Henkelman, G. & Jónsson, H.** "Improved tangent estimate in the nudged
   elastic band method for finding minimum energy paths and saddle points."
   *J. Chem. Phys.* **113**, 9978 (2000). The NEB variant.
4. **Henkelman, G. & Jónsson, H.** "A dimer method for finding saddle points on
   high dimensional potential surfaces using only first derivatives."
   *J. Chem. Phys.* **111**, 7010 (1999). The Dimer method.
