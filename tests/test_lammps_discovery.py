"""Tests for portable LAMMPS-binary and MPI-launcher discovery."""
import os

from pykmc_tools.periodic_system_generator.minimize import (
    default_mpirun,
    find_lammps_binary,
)


def test_find_lammps_binary_honors_env(tmp_path, monkeypatch):
    fake = tmp_path / "lmp_mpi"
    fake.write_text("#!/bin/sh\n")
    monkeypatch.setenv("PYKMC_LMP", str(fake))
    assert find_lammps_binary() == str(fake)


def test_find_lammps_binary_missing_returns_none(monkeypatch):
    monkeypatch.delenv("PYKMC_LMP", raising=False)
    monkeypatch.setenv("PATH", "")  # nothing on PATH
    assert find_lammps_binary() is None


def test_default_mpirun_env_override(monkeypatch):
    monkeypatch.setenv("PYKMC_MPIRUN", "srun")
    assert default_mpirun() == "srun"


def test_default_mpirun_default(monkeypatch):
    monkeypatch.delenv("PYKMC_MPIRUN", raising=False)
    assert default_mpirun() == "mpirun"
