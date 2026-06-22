# periodic_system_generator/tests/test_bulk_defects_element.py
"""bulk_defects element parameter: writers must emit the chosen species."""
import pytest
from ase.io import read as ase_read

from pykmc_tools.periodic_system_generator import config as cfg
from pykmc_tools.periodic_system_generator.bulk_defects import write_outputs
from pykmc_tools.periodic_system_generator.generate_single_crystal import (
    LatticeConfig,
    generate_positions,
)


def _build(lat_type, a, nc):
    lc = LatticeConfig(lat_type=lat_type, a=a, nx=nc, ny=nc, nz=nc)
    positions = generate_positions(lc)
    types = [1] * len(positions)
    return lc, positions, types


def test_si_is_in_masses_table():
    assert "Si" in cfg.MASSES, "Si mass must be available for diamond defect cells"


def test_write_outputs_emits_si_for_diamond(tmp_path):
    lc, positions, types = _build("diamond", 5.431, 2)
    paths = write_outputs(positions, types, lc,
                          element="Si", outdir=tmp_path, stem="test_si")
    atoms = ase_read(str(paths["xyz"]))
    assert all(s == "Si" for s in atoms.get_chemical_symbols())


def test_write_outputs_defaults_to_ni_for_fcc(tmp_path):
    lc, positions, types = _build("fcc", 3.524, 2)
    paths = write_outputs(positions, types, lc,
                          element="Ni", outdir=tmp_path, stem="test_ni")
    atoms = ase_read(str(paths["xyz"]))
    assert all(s == "Ni" for s in atoms.get_chemical_symbols())


def test_write_outputs_writes_data_when_requested(tmp_path):
    lc, positions, types = _build("fcc", 3.524, 2)
    paths = write_outputs(positions, types, lc,
                          element="Ni", outdir=tmp_path, stem="ni",
                          write_lammps_data=True)
    assert paths["data"].exists()
    # Mass line must reflect Ni (58.6934).
    assert "58.69" in paths["data"].read_text()


def test_write_outputs_skips_data_when_not_requested(tmp_path):
    lc, positions, types = _build("fcc", 3.524, 2)
    paths = write_outputs(positions, types, lc,
                          element="Ni", outdir=tmp_path, stem="ni",
                          write_lammps_data=False)
    assert paths["data"] is None


def test_write_outputs_rejects_unknown_element(tmp_path):
    lc, positions, types = _build("fcc", 3.524, 2)
    with pytest.raises((KeyError, ValueError)):
        write_outputs(positions, types, lc,
                      element="Xx", outdir=tmp_path, stem="bad")
