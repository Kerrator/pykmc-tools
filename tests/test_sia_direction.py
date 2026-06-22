# periodic_system_generator/tests/test_sia_direction.py
"""SIA dumbbell direction: must accept x/y/z, 100/110/111, comma-vectors, cycle."""
import math

import numpy as np
import pytest

from pykmc_tools.periodic_system_generator.bulk_defects import (
    build_defected_system,
    direction_vector,
    resolve_sia_axis,
)
from pykmc_tools.periodic_system_generator.generate_single_crystal import LatticeConfig

LC = LatticeConfig(lat_type="fcc", a=3.524, nx=20, ny=20, nz=20)
HSEP = 0.9


# -------------------- direction_vector parser --------------------
def test_axis_letters_return_unit_vectors():
    assert np.array_equal(direction_vector("x"), [1, 0, 0])
    assert np.array_equal(direction_vector("y"), [0, 1, 0])
    assert np.array_equal(direction_vector("z"), [0, 0, 1])


def test_miller_100_010_001_are_unit_axes():
    assert np.allclose(direction_vector("100"), [1, 0, 0])
    assert np.allclose(direction_vector("010"), [0, 1, 0])
    assert np.allclose(direction_vector("001"), [0, 0, 1])


def test_miller_110_is_normalized():
    v = direction_vector("110")
    assert np.allclose(v, [1, 1, 0] / np.sqrt(2))
    assert np.linalg.norm(v) == pytest.approx(1.0)


def test_miller_111_is_normalized():
    v = direction_vector("111")
    assert np.allclose(v, [1, 1, 1] / np.sqrt(3))


def test_comma_vector_supports_arbitrary_direction():
    v = direction_vector("1,2,0")
    assert np.allclose(v, np.array([1.0, 2.0, 0.0]) / np.sqrt(5))


def test_space_vector_is_accepted():
    v = direction_vector("1 1 0")
    assert np.allclose(v, [1, 1, 0] / np.sqrt(2))


def test_negative_components_are_supported():
    v = direction_vector("-1,1,0")
    assert np.allclose(v, np.array([-1.0, 1.0, 0.0]) / np.sqrt(2))


def test_unknown_token_raises():
    with pytest.raises(ValueError):
        direction_vector("garbage")


def test_zero_vector_raises():
    with pytest.raises(ValueError):
        direction_vector("0,0,0")


# -------------------- resolve_sia_axis (label, used in meta) --------------------
def test_resolve_sia_axis_passes_through_concrete_token():
    assert resolve_sia_axis("110", 0) == "110"
    assert resolve_sia_axis("x", 7) == "x"


def test_resolve_sia_axis_cycles_xyz():
    assert resolve_sia_axis("cycle", 0) == "x"
    assert resolve_sia_axis("cycle", 1) == "y"
    assert resolve_sia_axis("cycle", 2) == "z"
    assert resolve_sia_axis("cycle", 3) == "x"


# -------------------- integration through build_defected_system --------------------
def test_build_defected_system_places_dumbbells_along_110():
    positions, types, meta = build_defected_system(LC, "110", HSEP)
    # All recorded SIA axes are "110".
    assert all(a == "110" for a in meta["sia_axes"])
    # For each SIA centre, find the two appended dumbbell atoms and check the
    # vector between them is along [1,1,0] (length = 2*HSEP).
    pos = np.asarray(positions)
    n_db = 2 * len(meta["sia_centers"])
    db_start = len(pos) - n_db
    expected = np.array([1.0, 1.0, 0.0]) / math.sqrt(2)
    for s, centre in enumerate(meta["sia_centers"]):
        a = pos[db_start + 2 * s]
        b = pos[db_start + 2 * s + 1]
        delta = (a - b) / np.linalg.norm(a - b)
        # The dumbbell separation must point along +/- expected.
        assert np.allclose(np.abs(delta), np.abs(expected), atol=1e-9)
        assert np.linalg.norm(a - b) == pytest.approx(2 * HSEP)


def test_build_defected_system_along_111():
    positions, types, meta = build_defected_system(LC, "111", HSEP)
    pos = np.asarray(positions)
    n_db = 2 * len(meta["sia_centers"])
    db_start = len(pos) - n_db
    expected = np.ones(3) / math.sqrt(3)
    for s in range(len(meta["sia_centers"])):
        a = pos[db_start + 2 * s]
        b = pos[db_start + 2 * s + 1]
        delta = (a - b) / np.linalg.norm(a - b)
        assert np.allclose(np.abs(delta), np.abs(expected), atol=1e-9)
