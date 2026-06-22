"""pykmc_tools.analysis — companion analysis & visualization toolkit for PyKMC.

Classify lattice events, build rate tables, and visualize KMC trajectories.
Functionality is grouped behind optional extras (``analysis``, ``viewer``,
``kmos``, ``blender``, ``notebook``); install ``pykmc-tools[all]`` for
everything. Importing this package has no side effects and never touches the
KMC data root — see :mod:`pykmc_tools.analysis._paths` for lazy data-root
resolution (set ``PYKMC_KMC_ROOT`` or call ``set_data_root``).
"""

from __future__ import annotations

__all__: list[str] = []
