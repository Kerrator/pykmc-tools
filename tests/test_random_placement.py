# periodic_system_generator/tests/test_random_placement.py
"""Random multi-defect placement with PBC min-image min-separation enforcement."""
import numpy as np
import pytest

from pykmc_tools.periodic_system_generator.bulk_defects import (
    build_defected_random,
    min_image_distance,
    verify_random_system,
)
from pykmc_tools.periodic_system_generator.generate_single_crystal import (
    LatticeConfig,
    box_lengths,
)

# 20^3 FCC Ni cube (70.48 A) — reference setup scaled to FCC for these tests.
LC = LatticeConfig(lat_type="fcc", a=3.524, nx=20, ny=20, nz=20)
SIA_DIR = "110"
HSEP = 0.9


def _pair_distances_pbc(centers, box):
    arr = np.asarray(centers, dtype=float)
    d = arr[:, None, :] - arr[None, :, :]
    box = np.asarray(box, dtype=float)
    d -= box * np.round(d / box)
    dist = np.linalg.norm(d, axis=-1)
    np.fill_diagonal(dist, np.inf)
    return dist


# -------------------- count invariant --------------------
def test_random_atom_count_matches_n_vac_n_sia():
    positions, types, meta = build_defected_random(
        LC, n_vacancies=8, n_sia=8, min_sep=15.0,
        sia_direction=SIA_DIR, half_sep=HSEP, seed=42,
    )
    n_perfect = 4 * LC.nx * LC.ny * LC.nz
    # 8 vac removed, 8 SIA hosts removed, 16 dumbbell atoms added.
    assert len(positions) == n_perfect - 8 - 8 + 2 * 8
    assert len(types) == len(positions)
    assert len(meta["vac_centers"]) == 8
    assert len(meta["sia_centers"]) == 8


# -------------------- PBC min-sep invariant --------------------
def test_random_all_defect_pairs_respect_min_sep_under_pbc():
    min_sep = 15.0
    positions, types, meta = build_defected_random(
        LC, n_vacancies=8, n_sia=8, min_sep=min_sep,
        sia_direction=SIA_DIR, half_sep=HSEP, seed=42,
    )
    centers = meta["vac_centers"] + meta["sia_centers"]
    box = box_lengths(LC)
    dist = _pair_distances_pbc(centers, box)
    assert dist.min() >= min_sep - 1e-9, (
        f"min defect pair distance {dist.min():.3f} A < min_sep {min_sep}"
    )


# -------------------- determinism --------------------
def test_random_is_deterministic_under_same_seed():
    kw = dict(
        lc=LC, n_vacancies=4, n_sia=4, min_sep=15.0,
        sia_direction="x", half_sep=HSEP, seed=12345,
    )
    p1, _, m1 = build_defected_random(**kw)
    p2, _, m2 = build_defected_random(**kw)
    assert p1 == p2
    assert m1["vac_centers"] == m2["vac_centers"]
    assert m1["sia_centers"] == m2["sia_centers"]


def test_random_differs_under_different_seed():
    common = dict(
        lc=LC, n_vacancies=4, n_sia=4, min_sep=15.0,
        sia_direction="x", half_sep=HSEP,
    )
    _, _, m1 = build_defected_random(**common, seed=1)
    _, _, m2 = build_defected_random(**common, seed=2)
    assert m1["vac_centers"] != m2["vac_centers"]


# -------------------- unsatisfiable separation --------------------
def test_random_raises_when_min_sep_too_large_for_box():
    # Box is ~70 A across; asking for min_sep = 200 A in a 70 A cube is
    # unsatisfiable since the max PBC pairwise distance is sqrt(3)/2 * L ~= 61 A.
    with pytest.raises(RuntimeError):
        build_defected_random(
            LC, n_vacancies=4, n_sia=4, min_sep=200.0,
            sia_direction="x", half_sep=HSEP, seed=42,
        )


def test_random_raises_when_requesting_too_many_defects_to_fit():
    # 1000 defects with 15 A min-sep cannot fit in a 70 A cube.
    with pytest.raises(RuntimeError):
        build_defected_random(
            LC, n_vacancies=500, n_sia=500, min_sep=15.0,
            sia_direction="x", half_sep=HSEP, seed=42,
        )


# -------------------- dumbbell sanity --------------------
def test_random_dumbbell_atoms_are_not_too_close_to_neighbours():
    positions, types, meta = build_defected_random(
        LC, n_vacancies=4, n_sia=4, min_sep=15.0,
        sia_direction="110", half_sep=HSEP, seed=42,
    )
    verify_random_system(positions, types, meta, LC,
                         expected_vac=4, expected_sia=4,
                         min_sep=15.0, min_neighbor_dist=1.5)


def test_random_verify_catches_overlap_when_half_sep_tiny():
    """A nearly-zero half_sep means both dumbbell atoms sit on top of the host's NN.

    The host position itself is gone, but the +half_sep / -half_sep pair
    collapses onto the host site, so they are ~NN-distance away from the
    nearest host neighbour — that's fine. Use a value that pushes the
    dumbbell atom INTO a neighbour to actually trip the assertion.
    """
    positions, types, meta = build_defected_random(
        LC, n_vacancies=2, n_sia=2,
        min_sep=15.0, sia_direction="x",
        half_sep=2.4,  # FCC NN ~ 2.49 A; +2.4 A lands on top of the neighbour
        seed=42,
    )
    with pytest.raises(AssertionError):
        verify_random_system(positions, types, meta, LC,
                             expected_vac=2, expected_sia=2,
                             min_sep=15.0, min_neighbor_dist=1.5)
