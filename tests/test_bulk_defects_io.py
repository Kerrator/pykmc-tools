# periodic_system_generator/tests/test_bulk_defects_io.py
"""The pair writer must emit an ASE-readable extended XYZ."""
from ase.io import read

from pykmc_tools.periodic_system_generator.bulk_defects import build_defect_pair, write_pair_xyz

A = 3.524


def test_write_pair_xyz_roundtrips(tmp_path):
    res = build_defect_pair(A, 12, "sia", separation=8.0)
    out = tmp_path / "pair.xyz"
    write_pair_xyz(out, res)
    atoms = read(str(out))
    assert len(atoms) == len(res.positions)
    assert all(s == "Ni" for s in atoms.get_chemical_symbols())
    assert atoms.pbc.all()
