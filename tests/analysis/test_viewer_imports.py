import importlib

import pytest

IMPORT_SAFE = [
    "pykmc_tools.analysis._sim_discovery",
    "pykmc_tools.analysis.event_viewer",
    "pykmc_tools.analysis.event_viewer.data",
    "pykmc_tools.analysis.event_viewer.scatter_palette",
    "pykmc_tools.analysis.event_viewer.audit",
    "pykmc_tools.analysis.event_viewer.analysis",
    "pykmc_tools.analysis.event_viewer.view_defaults",
    "pykmc_tools.analysis.blender_viewer",
    "pykmc_tools.analysis.blender_viewer.constants",
    "pykmc_tools.analysis.blender_viewer.data",
    "pykmc_tools.analysis.blender_viewer.neb_lammps",
    "pykmc_tools.analysis.blender_viewer.prepare",
    "pykmc_tools.analysis.blender_viewer.lattice",
    "pykmc_tools.analysis.blender_viewer.neb",
    "pykmc_tools.analysis.blender_viewer.trajectory",
    "pykmc_tools.analysis.blender_viewer.cli",
    "pykmc_tools.analysis.blender_viewer.showreel",
    "pykmc_tools.analysis.schematic_viewer",
    "pykmc_tools.analysis.schematic_viewer.cli",
    "pykmc_tools.analysis.schematic_viewer.constants",
    "pykmc_tools.analysis.schematic_viewer.coordination",
    "pykmc_tools.analysis.schematic_viewer.projection",
    "pykmc_tools.analysis.schematic_viewer.render",
]

DASH_MODULES = [
    "pykmc_tools.analysis.event_viewer.app",
    "pykmc_tools.analysis.event_viewer.simple",
    "pykmc_tools.analysis.event_viewer.plots",
    "pykmc_tools.analysis.event_viewer.scatter",
    "pykmc_tools.analysis.event_viewer.spheres",
]

BPY_MODULES = [
    "pykmc_tools.analysis.blender_viewer.camera",
    "pykmc_tools.analysis.blender_viewer.scene_builder",
    "pykmc_tools.analysis.blender_viewer.animation",
    "pykmc_tools.analysis.blender_viewer.lighting",
    "pykmc_tools.analysis.blender_viewer.materials",
    "pykmc_tools.analysis.blender_viewer.render",
    "pykmc_tools.analysis.blender_viewer.render_one_blend",
]


@pytest.fixture(autouse=True)
def _no_data_root(monkeypatch):
    monkeypatch.delenv("PYKMC_KMC_ROOT", raising=False)


@pytest.mark.parametrize("name", IMPORT_SAFE)
def test_import_safe_modules(name):
    importlib.import_module(name)


@pytest.mark.parametrize("name", DASH_MODULES)
def test_dash_modules(name):
    pytest.importorskip("dash")
    importlib.import_module(name)


@pytest.mark.parametrize("name", BPY_MODULES)
def test_bpy_modules(name):
    pytest.importorskip("bpy")
    importlib.import_module(name)
