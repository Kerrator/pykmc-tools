# periodic_system_generator/tests/test_diamond_lattice.py
"""Diamond cubic lattice support in generate_positions / box_lengths."""
import math

import numpy as np
import pytest

from pykmc_tools.periodic_system_generator.generate_single_crystal import (
    LatticeConfig,
    box_lengths,
    generate_positions,
)

A_SI = 5.431  # Angstrom, Si


def test_diamond_unit_cell_has_eight_atoms():
    lc = LatticeConfig(lat_type="diamond", a=A_SI, nx=1, ny=1, nz=1)
    positions = generate_positions(lc)
    assert len(positions) == 8


def test_diamond_supercell_count_scales_as_8_per_cell():
    lc = LatticeConfig(lat_type="diamond", a=A_SI, nx=3, ny=2, nz=2)
    positions = generate_positions(lc)
    assert len(positions) == 8 * 3 * 2 * 2


def test_diamond_box_is_nx_a():
    lc = LatticeConfig(lat_type="diamond", a=A_SI, nx=4, ny=5, nz=6)
    lx, ly, lz = box_lengths(lc)
    assert lx == pytest.approx(4 * A_SI)
    assert ly == pytest.approx(5 * A_SI)
    assert lz == pytest.approx(6 * A_SI)


def test_diamond_nearest_neighbour_distance_is_a_sqrt3_over_4():
    """Every atom in a 2x2x2 diamond cell has 4 NNs at a*sqrt(3)/4 (with PBC)."""
    nc = 2
    lc = LatticeConfig(lat_type="diamond", a=A_SI, nx=nc, ny=nc, nz=nc)
    pos = np.asarray(generate_positions(lc))
    box = np.array([nc * A_SI] * 3)
    expected_nn = A_SI * math.sqrt(3) / 4

    # Pairwise PBC min-image distances.
    d = pos[:, None, :] - pos[None, :, :]
    d -= box * np.round(d / box)
    dist = np.linalg.norm(d, axis=-1)
    np.fill_diagonal(dist, np.inf)

    # Each atom must have exactly 4 NNs at the expected distance.
    nn_mask = np.isclose(dist, expected_nn, atol=1e-6)
    nn_counts = nn_mask.sum(axis=1)
    assert (nn_counts == 4).all(), f"NN counts: {sorted(set(nn_counts.tolist()))}"


def test_diamond_supercell_has_no_overlapping_atoms():
    nc = 3
    lc = LatticeConfig(lat_type="diamond", a=A_SI, nx=nc, ny=nc, nz=nc)
    pos = np.asarray(generate_positions(lc))
    box = np.array([nc * A_SI] * 3)

    d = pos[:, None, :] - pos[None, :, :]
    d -= box * np.round(d / box)
    dist = np.linalg.norm(d, axis=-1)
    np.fill_diagonal(dist, np.inf)

    # No two atoms closer than 0.99 * NN distance.
    assert dist.min() >= 0.99 * A_SI * math.sqrt(3) / 4
