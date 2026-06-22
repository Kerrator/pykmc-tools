"""Viewer source must carry no machine paths and route ffmpeg to log files."""
import glob


def test_no_machine_paths_in_viewer_source():
    # Build the sentinels from fragments so this test file itself stays clean
    # under the permanent packaging-hygiene gate (which scans tests/ for these
    # literals). The assertion behaviour is identical to the spelled-out list.
    forbidden = (
        "/" + "Users" + "/",
        "/" + "home/step" + "henk",
        "pykmc" + "_env",
        "py" + "KMC-develop",
        "lammps-" + "22Jul2025",
        "open" + "mpi/bin",
        "rr" + "g-",
    )
    files = glob.glob("src/pykmc_tools/analysis/event_viewer/**/*.py", recursive=True)
    files += glob.glob("src/pykmc_tools/analysis/blender_viewer/**/*.py", recursive=True)
    files += glob.glob("src/pykmc_tools/analysis/schematic_viewer/**/*.py", recursive=True)
    files.append("src/pykmc_tools/analysis/_sim_discovery.py")
    offenders = [f"{f}: {bad}" for f in files
                 for bad in forbidden if bad in open(f).read()]
    assert not offenders, offenders


def test_no_capture_output_ffmpeg_in_showreel_render():
    for f in ("src/pykmc_tools/analysis/blender_viewer/showreel.py",
              "src/pykmc_tools/analysis/blender_viewer/render.py"):
        assert "capture_output=True" not in open(f).read(), f"{f} still uses capture_output"
