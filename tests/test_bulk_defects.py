# periodic_system_generator/tests/test_bulk_defects.py
"""Bulk defect-pair generator: separations, counts, dumbbell geometry."""
import math
import numpy as np
import pytest

from pykmc_tools.periodic_system_generator.bulk_defects import (
    min_image_distance,
    build_defect_pair,
)

A = 3.524
NCELLS = 12  # 42.3 A box, supports separations up to ~20 A


def test_min_image_distance_wraps():
    box = np.array([10.0, 10.0, 10.0])
    # 9 A apart directly is 1 A apart through the periodic boundary
    assert min_image_distance(np.array([0.5, 0, 0]), np.array([9.5, 0, 0]), box) == pytest.approx(1.0)


def test_vacancy_pair_atom_count():
    res = build_defect_pair(A, NCELLS, "vacancy", separation=8.0)
    perfect = 4 * NCELLS**3
    assert len(res.positions) == perfect - 2


def test_sia_pair_atom_count():
    res = build_defect_pair(A, NCELLS, "sia", separation=8.0)
    perfect = 4 * NCELLS**3
    # two sites removed, four dumbbell atoms added => net +2
    assert len(res.positions) == perfect + 2


def test_actual_separation_close_to_target():
    res = build_defect_pair(A, NCELLS, "vacancy", separation=8.0, axis="x")
    # snapped to a real lattice site, so within half an FCC NN distance of target
    assert abs(res.actual_separation - 8.0) <= A / math.sqrt(2)


def test_separation_uses_minimum_image():
    res = build_defect_pair(A, NCELLS, "vacancy", separation=10.0)
    box = np.array([NCELLS * A] * 3)
    d = min_image_distance(np.array(res.centers[0]), np.array(res.centers[1]), box)
    assert d == pytest.approx(res.actual_separation, abs=1e-9)


def test_too_small_separation_rejected():
    with pytest.raises(ValueError):
        build_defect_pair(A, NCELLS, "vacancy", separation=0.5)
