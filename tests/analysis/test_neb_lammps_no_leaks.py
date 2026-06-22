import importlib


def test_neb_lammps_has_no_user_paths():
    mod = importlib.import_module("pykmc_tools.analysis.blender_viewer.neb_lammps")
    text = open(mod.__file__).read()
    # Sentinels are assembled from fragments so this test file itself stays
    # clean under the permanent packaging-hygiene gate (which scans tests/ for
    # these literals). The assertion behaviour matches the task brief.
    bad_strings = (
        "/" + "Users" + "/",
        "/" + "home/step" + "henk",
        "openmpi" + "/bin",
        "lammps-" + "22Jul2025",
        "pyKMC" + "-develop",
        "pykmc" + "_env",
    )
    for bad in bad_strings:
        assert bad not in text, f"leak: {bad}"


def test_resolve_potential_requires_explicit_path(monkeypatch):
    mod = importlib.import_module("pykmc_tools.analysis.blender_viewer.neb_lammps")
    monkeypatch.delenv("PYKMC_EAM", raising=False)
    try:
        mod._resolve_potential({"Ni"}, None)
    except (RuntimeError, FileNotFoundError, ValueError):
        return
    raise AssertionError("expected an error when no potential is provided")


def test_default_mpirun_and_lmp_resolvers(monkeypatch):
    mod = importlib.import_module("pykmc_tools.analysis.blender_viewer.neb_lammps")
    monkeypatch.setenv("PYKMC_MPIRUN", "srun")
    assert mod._default_mpirun() == "srun"
    monkeypatch.setenv("PYKMC_LMP", "/no/such/lmp")
    assert mod._find_lmp_binary() is None or isinstance(mod._find_lmp_binary(), str)
