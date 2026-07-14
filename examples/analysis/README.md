# Analysis example notebooks

Three runnable notebooks demonstrating the `pykmc_tools.analysis` subpackage. They
are shipped **output-stripped** and re-namespaced to absolute
`pykmc_tools.analysis.*` imports, so they import correctly against an installed
package without any `sys.path` shims.

| Notebook | What it shows | Install extras |
|---|---|---|
| [`classify_lattice_events.ipynb`](classify_lattice_events.ipynb) | Load NiAlH simulations, classify lattice events by mechanism, and plot per-type summaries. | `pip install -e ".[analysis,notebook]"` |
| [`event_viewer.ipynb`](event_viewer.ipynb) | Launch the interactive Dash event viewer inline (or in a tab), and call the figure builders directly. | `pip install -e ".[viewer,notebook]"` |
| [`simple_event_viewer.ipynb`](simple_event_viewer.ipynb) | Launch the minimal event viewer inline (or in a tab): browse one run's events in 3D with per-event energies, no classification or audit tooling. | `pip install -e ".[viewer,notebook]"` |

## Data root

No simulation data is bundled with this package. Each notebook resolves the KMC
data root (a directory containing `Data/Research/`) at run time. Point it at your
workspace by either:

- setting the `PYKMC_KMC_ROOT` environment variable before launching Jupyter, or
- calling `set_data_root` in the first code cell:

```python
from pykmc_tools.analysis._paths import set_data_root
set_data_root("/path/to/workspace")
```

If neither is set, the package walks up its install location looking for a
`Data/Research/` sibling and raises a clear error if it finds none.

## Where the data lives

These notebooks expect a `Data/Research/` tree that is **not** part of this
repository. See [`../../docs/analysis/index.md`](../../docs/analysis/index.md)
for the dataset layout and how the analysis tools consume it.
