"""Minimal Dash app for browsing the events of a single KMC simulation run.

A deliberately small, general-audience companion to the full event-audit app in
:mod:`pykmc_tools.analysis.event_viewer.app`. It does one thing: let a non-expert
pick a run, step through its events in 3D, and read off each event's energies.
Everything the full app adds — descriptor/classification scatter, audit log,
classification-CSV joins, camera-lock/view-defaults, CNA color modes, direction
overlays, keyboard navigation — is intentionally absent.

It reuses the pure builders in
:mod:`pykmc_tools.analysis.event_viewer.plots` (``make_event_figure`` /
``empty_figure``) and the legacy-tolerant loader in
:mod:`pykmc_tools.analysis.event_viewer.data` (``_load_pickle``) so the 3D view
matches the full app exactly.

Two design points worth calling out:

* No Dash app exists at import time; :func:`build_app` is a factory, so the
  module imports cleanly with no data on disk (``discover_runs`` runs only inside
  the factory).
* Asset isolation: the factory points Dash at a non-existent ``simple_assets``
  folder — so Dash serves none of the full app's ``tokens.css`` / ``style.css`` /
  ``keyboard.js`` / generated CSS — and injects its own small stylesheet inline.

Launch::

    python -m pykmc_tools.analysis.event_viewer.simple            # discovery mode
    python -m pykmc_tools.analysis.event_viewer.simple --run DIR   # one run
    pykmc-event-viewer-simple                                      # console script
"""

from __future__ import annotations

import pickle
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
from dash import (
    Dash,
    Input,
    Output,
    State,
    callback_context,
    dcc,
    html,
    no_update,
)
from dash.exceptions import PreventUpdate

from pykmc_tools.analysis._sim_discovery import sim_label
from pykmc_tools.analysis.event_viewer import data
from pykmc_tools.analysis.event_viewer.plots import empty_figure, make_event_figure

# ---------------------------------------------------------------------------
# Constants.
# ---------------------------------------------------------------------------
DEFAULT_PORT = 8060
PORT_ENV = "SIMPLE_EVENT_VIEWER_PORT"
DEFAULT_HOST = "127.0.0.1"
DEFAULT_ATOM_SIZE = 1.25
FRAME_DEFAULT = "initial"

EMPTY_MESSAGE = (
    "No events to display. Set PYKMC_KMC_ROOT to your KMC data root, "
    "or launch with --run /path/to/run."
)

SELECTED_RING_COLOR = "#FFC400"  # gold — matches the mover outline in plots.py
STRIP_MARKER_COLOR = "#5b6bd6"

# Per-run event tables, keyed by the string form of the dropdown value (a run
# directory or a direct pickle path). Populated lazily by load_run_events.
_RUN_CACHE: dict[str, pd.DataFrame] = {}

# Small self-contained stylesheet injected via app.index_string. Kept inline so
# the app ships no assets/ directory of its own (see module docstring).
_INLINE_CSS = """
:root { --sv-ink:#1c1e26; --sv-muted:#6b7280; --sv-line:#e5e7eb;
        --sv-accent:#5b6bd6; --sv-panel:#ffffff; --sv-bg:#f7f8fa; }
body { margin:0; font-family: system-ui, -apple-system, "Segoe UI", sans-serif;
       color: var(--sv-ink); background: var(--sv-bg); }
.sv-header { display:flex; align-items:center; justify-content:space-between;
             gap:16px; padding:14px 22px; background: var(--sv-panel);
             border-bottom:1px solid var(--sv-line); }
.sv-eyebrow { font-size:11px; letter-spacing:.18em; text-transform:uppercase;
              color: var(--sv-accent); font-weight:700; }
.sv-title { margin:2px 0 0; font-size:20px; font-weight:700; }
.sv-run-dd { min-width:340px; }
.sv-run-fixed { font-size:14px; font-weight:600; color: var(--sv-muted); }
.sv-picker { display:flex; align-items:center; gap:10px; padding:12px 22px; }
.sv-picker .sv-event-dd { min-width:320px; }
.sv-btn { border:1px solid var(--sv-line); background:var(--sv-panel);
          border-radius:8px; padding:7px 14px; font-size:13px; cursor:pointer; }
.sv-btn:hover { border-color: var(--sv-accent); color: var(--sv-accent); }
.sv-strip { padding:0 18px; }
.sv-main { display:flex; gap:18px; padding:12px 22px 24px; align-items:flex-start;
           flex-wrap:wrap; }
.sv-viewer { flex:1 1 560px; min-width:420px; }
.sv-side { flex:0 1 320px; min-width:280px; }
.sv-controls { display:flex; flex-wrap:wrap; gap:18px; align-items:center;
               padding:10px 12px; margin-bottom:8px; background:var(--sv-panel);
               border:1px solid var(--sv-line); border-radius:10px; }
.sv-control-label { font-size:11px; letter-spacing:.08em; text-transform:uppercase;
                    color: var(--sv-muted); font-weight:600; margin-right:6px; }
.sv-slider { width:190px; }
.sv-side-title { font-size:11px; letter-spacing:.1em; text-transform:uppercase;
                 color: var(--sv-muted); font-weight:700; margin:4px 2px 8px; }
.sv-info { background:var(--sv-panel); border:1px solid var(--sv-line);
           border-radius:10px; padding:6px 14px; margin-bottom:16px; }
.sv-info-row { display:flex; justify-content:space-between; gap:12px;
               padding:7px 0; border-bottom:1px solid var(--sv-line); }
.sv-info-row:last-child { border-bottom:none; }
.sv-info-label { color: var(--sv-muted); font-size:13px; }
.sv-info-value { font-weight:600; font-size:13px; font-variant-numeric: tabular-nums; }
.sv-info-empty { color: var(--sv-muted); padding:14px; }
"""


# ---------------------------------------------------------------------------
# Data loading (pure, cached).
# ---------------------------------------------------------------------------
def load_run_events(path: Path) -> pd.DataFrame:
    """Load one run's ``reference_table.pickle`` into a DataFrame, cached.

    ``path`` may be a run directory (``<dir>/reference_table.pickle`` is read)
    or a direct path to a ``.pickle`` file. Uses ``data._load_pickle`` for
    legacy-pandas compatibility and swallows the same load failures
    ``data.load_events`` does, returning an empty DataFrame (and printing a
    short warning) so the UI can fall back to its empty state.
    """
    key = str(path)
    if key in _RUN_CACHE:
        return _RUN_CACHE[key]

    pickle_path = path if path.suffix == ".pickle" else path / "reference_table.pickle"
    try:
        events = data._load_pickle(pickle_path)
    except (FileNotFoundError, pickle.UnpicklingError, NotImplementedError, EOFError) as exc:
        print(f"[simple_viewer] WARN: could not load {pickle_path}: {type(exc).__name__}: {exc}")
        events = pd.DataFrame()

    _RUN_CACHE[key] = events
    return events


def _sorted_idx(events: pd.DataFrame) -> list[int]:
    """Ascending list of ``idx_ref`` values for the run."""
    if events.empty:
        return []
    return sorted(int(i) for i in events["idx_ref"].tolist())


def _row_for(events: pd.DataFrame, idx_ref: int) -> pd.Series | None:
    """Return the single event row whose ``idx_ref`` equals ``idx_ref``."""
    if events.empty:
        return None
    sub = events[events["idx_ref"].astype(int) == int(idx_ref)]
    return None if sub.empty else sub.iloc[0]


def _current_idx(sel: int | None, events: pd.DataFrame) -> int | None:
    """Resolve the event to show: the store's value, else the first event.

    The fallback keeps the viewer populated on first paint even before the
    selection store has been written by the selection callback.
    """
    if sel is not None:
        return int(sel)
    idxs = _sorted_idx(events)
    return idxs[0] if idxs else None


def _reverse_barrier(events: pd.DataFrame, row: pd.Series) -> float | None:
    """Reverse forward-barrier = ``energy_barrier`` of the ``idx_backward`` row.

    Looks the reverse event up by matching its ``idx_ref`` *value* to this row's
    ``idx_backward`` (not by positional index). Returns None when the column is
    absent, the value is missing, or no matching row exists.
    """
    if "idx_backward" not in events.columns:
        return None
    idx_back = row.get("idx_backward")
    if idx_back is None or pd.isna(idx_back):
        return None
    match = _row_for(events, int(idx_back))
    if match is None:
        return None
    val = match["energy_barrier"]
    return None if pd.isna(val) else float(val)


# ---------------------------------------------------------------------------
# Figure + card builders (pure).
# ---------------------------------------------------------------------------
def _blank_figure(height: int, message: str = "") -> go.Figure:
    """A short empty figure for the strip / profile placeholders."""
    fig = go.Figure()
    fig.update_layout(
        height=height,
        margin=dict(l=40, r=10, t=10, b=30),
        xaxis=dict(visible=False),
        yaxis=dict(visible=False),
    )
    if message:
        fig.add_annotation(
            text=message, showarrow=False, xref="paper", yref="paper",
            x=0.5, y=0.5, font=dict(size=13, color="#888"),
        )
    return fig


def _event_label(row: pd.Series) -> str:
    """Dropdown label: ``#<idx_ref> — <energy_barrier:.3f> eV``."""
    return f"#{int(row['idx_ref'])} — {float(row['energy_barrier']):.3f} eV"


def barrier_strip_figure(
    events: pd.DataFrame, selected_idx: int | None, ui_key: str | None = None
) -> go.Figure:
    """Small overview scatter of ``energy_barrier`` vs ``idx_ref``.

    One trace carries ``customdata=idx_ref`` for click-to-select; a separate
    gold-ring trace (with no customdata) marks the current selection.

    Both traces are ``Scattergl`` (WebGL): runs can hold >10k events, and SVG
    ``Scatter`` at that size floods the DOM with one path node per point,
    making the page nearly unresponsive. All-GL also avoids the layering
    quirks of mixing SVG and GL scatter traces in one figure.

    ``ui_key`` seeds ``layout.uirevision`` so a user's zoom/pan survives the
    figure rebuild that moves the gold ring on each selection. Pass a per-run
    key (the app passes the run-dropdown value) so switching runs still
    refits the axes.
    """
    if events.empty:
        return _blank_figure(230)
    ev = events.sort_values("idx_ref")
    xs = ev["idx_ref"].astype(int).tolist()
    ys = ev["energy_barrier"].astype(float).tolist()

    fig = go.Figure()
    fig.add_trace(
        go.Scattergl(
            x=xs, y=ys, mode="markers",
            marker=dict(size=6, color=STRIP_MARKER_COLOR, opacity=0.75),
            customdata=xs,
            hovertemplate="event #%{customdata}<br>%{y:.3f} eV<extra></extra>",
            name="barrier",
        )
    )
    if selected_idx is not None:
        sel_row = _row_for(events, int(selected_idx))
        if sel_row is not None:
            fig.add_trace(
                go.Scattergl(
                    x=[int(selected_idx)],
                    y=[float(sel_row["energy_barrier"])],
                    mode="markers",
                    marker=dict(
                        size=14, color="rgba(0,0,0,0)", symbol="circle",
                        line=dict(color=SELECTED_RING_COLOR, width=3),
                    ),
                    hoverinfo="skip", showlegend=False, name="selected",
                )
            )
    fig.update_layout(
        height=230,
        margin=dict(l=52, r=12, t=10, b=36),
        xaxis_title="event index",
        yaxis_title="barrier (eV)",
        showlegend=False,
        clickmode="event",
        uirevision=ui_key or "barrier-strip",
    )
    return fig


def energy_profile_figure(ea: float, delta_e: float | None) -> go.Figure:
    """Mini energy profile through initial → saddle → final.

    ``y = [0, Ea, ΔE]`` over the three frames when ΔE is known; otherwise
    ``[0, Ea]`` over initial → saddle with a "reverse barrier unknown" note.
    """
    if delta_e is not None:
        xs = ["initial", "saddle", "final"]
        ys = [0.0, ea, delta_e]
    else:
        xs = ["initial", "saddle"]
        ys = [0.0, ea]

    fig = go.Figure()
    fig.add_trace(
        go.Scatter(
            x=xs, y=ys, mode="lines+markers",
            line=dict(color=STRIP_MARKER_COLOR, width=3, shape="spline"),
            marker=dict(size=9, color=STRIP_MARKER_COLOR),
            hovertemplate="%{x}: %{y:.3f} eV<extra></extra>",
            name="energy",
        )
    )
    if delta_e is None:
        fig.add_annotation(
            text="reverse barrier unknown", showarrow=False,
            xref="paper", yref="paper", x=0.5, y=1.08,
            font=dict(size=11, color="#b26a00"),
        )
    fig.update_layout(
        height=230,
        margin=dict(l=52, r=12, t=22, b=30),
        yaxis_title="energy (eV)",
        showlegend=False,
    )
    return fig


def _info_row(label: str, value: str) -> html.Div:
    return html.Div(
        [
            html.Span(label, className="sv-info-label"),
            html.Span(value, className="sv-info-value"),
        ],
        className="sv-info-row",
    )


def info_children(events: pd.DataFrame, row: pd.Series) -> list:
    """Rows for the info card: energies, rate, displacement, mover, atom count."""
    idx = int(row["idx_ref"])
    ea = float(row["energy_barrier"])
    ea_rev = _reverse_barrier(events, row)
    delta_e = (ea - ea_rev) if ea_rev is not None else None
    k = float(row["k"])
    dra = float(row["dra"])
    types = [str(t) for t in row["initial_types"]]
    mover = int(row["move_atom_idx"])
    mover_el = types[mover] if 0 <= mover < len(types) else "?"

    return [
        _info_row("Event", f"#{idx}"),
        _info_row("Forward barrier Ea", f"{ea:.3f} eV"),
        _info_row("Reverse barrier", f"{ea_rev:.3f} eV" if ea_rev is not None else "n/a"),
        _info_row("ΔE (final − initial)", f"{delta_e:+.3f} eV" if delta_e is not None else "n/a"),
        _info_row("Rate k", f"{k:.3e} s⁻¹"),
        _info_row("Displacement dra", f"{dra:.3f} Å"),
        _info_row("Mover", f"{mover_el} (atom #{mover})"),
        _info_row("Atoms", str(len(types))),
    ]


# ---------------------------------------------------------------------------
# Run discovery / dropdown wiring.
# ---------------------------------------------------------------------------
def _run_label(p: Path) -> str:
    """Directory name for an explicit --run path (dir or pickle)."""
    if p.suffix == ".pickle" or p.is_file():
        return p.parent.name
    return p.name


def _run_options(run_paths: list[Path] | None) -> list[dict]:
    """Dropdown options: discovered runs (labelled via sim_label) or --run paths."""
    if run_paths is None:
        return [
            {"label": sim_label(sim), "value": str(sim.path)}
            for sim in data.discover_runs()
        ]
    return [{"label": _run_label(p), "value": str(p)} for p in run_paths]


def _run_selector(options: list[dict], default_value: str | None) -> html.Div:
    """Header run control: a dropdown, or a fixed label when there is one run.

    A hidden dropdown is always present so the callbacks keep a ``run-dd``
    ``value`` to read regardless of how many runs there are.
    """
    dropdown = dcc.Dropdown(
        id="run-dd",
        options=options,
        value=default_value,
        clearable=False,
        placeholder="No runs discovered — set PYKMC_KMC_ROOT",
        className="sv-run-dd",
    )
    if len(options) == 1:
        return html.Div(
            [
                html.Span(options[0]["label"], className="sv-run-fixed"),
                html.Div(dropdown, style={"display": "none"}),
            ]
        )
    return html.Div(dropdown)


# ---------------------------------------------------------------------------
# Layout.
# ---------------------------------------------------------------------------
def _control(label: str, component) -> html.Div:
    """A labelled control cell for the viewer toolbar."""
    return html.Div([html.Span(label, className="sv-control-label"), component])


def _radio(cid: str, values: tuple[str, ...], default: str) -> dcc.RadioItems:
    return dcc.RadioItems(
        id=cid,
        options=[{"label": v, "value": v} for v in values],
        value=default,
        inline=True,
    )


def _layout(options: list[dict], default_value: str | None) -> html.Div:
    header = html.Div(
        [
            html.Div(
                [
                    html.Div("KMC", className="sv-eyebrow"),
                    html.H1("Event Viewer — Simple", className="sv-title"),
                ]
            ),
            _run_selector(options, default_value),
        ],
        className="sv-header",
    )
    picker = html.Div(
        [
            html.Span("Event", className="sv-control-label"),
            html.Div(
                dcc.Dropdown(id="event-dd", clearable=False, className="sv-event-dd"),
                style={"flex": "0 1 340px"},
            ),
            html.Button("← Prev", id="prev-btn", n_clicks=0, className="sv-btn"),
            html.Button("Next →", id="next-btn", n_clicks=0, className="sv-btn"),
        ],
        className="sv-picker",
    )
    slider = dcc.Slider(
        id="atom-size-slider",
        min=0.3, max=3.0, step=0.05, value=DEFAULT_ATOM_SIZE,
        marks={0.5: "0.5", 1.25: "Ni", 2.0: "2.0", 3.0: "3.0"},
        tooltip={"placement": "bottom", "always_visible": False},
    )
    controls = html.Div(
        [
            _control("Frame", _radio("frame-radio", ("initial", "saddle", "final"), FRAME_DEFAULT)),
            _control("Render", _radio("render-style-radio", ("markers", "spheres"), "markers")),
            _control("Overlay", dcc.Checklist(
                id="vacancy-toggle",
                options=[{"label": "vacancies", "value": "on"}], value=["on"], inline=True)),
            _control("Atom radius (Å)", html.Div(slider, className="sv-slider")),
        ],
        className="sv-controls",
    )
    viewer = html.Div(
        [controls, dcc.Graph(id="event-graph", figure=empty_figure(EMPTY_MESSAGE))],
        className="sv-viewer",
    )
    side = html.Div(
        [
            html.Div("Event details", className="sv-side-title"),
            html.Div(id="info-card", className="sv-info"),
            html.Div("Energy profile", className="sv-side-title"),
            dcc.Graph(id="energy-profile", config={"displayModeBar": False}),
        ],
        className="sv-side",
    )
    return html.Div(
        [
            header,
            picker,
            html.Div(
                dcc.Graph(id="barrier-strip", config={"displayModeBar": False}),
                className="sv-strip",
            ),
            html.Div([viewer, side], className="sv-main"),
            dcc.Store(id="sel-store"),
        ]
    )


# ---------------------------------------------------------------------------
# App factory.
# ---------------------------------------------------------------------------
def build_app(run_paths: list[Path] | None = None) -> Dash:
    """Build the simple viewer Dash app.

    ``run_paths=None`` discovers runs via ``data.discover_runs`` (labelled with
    ``sim_label``); an explicit list (from ``--run``) yields one entry per path
    labelled by directory name. ``assets_folder`` points at a non-existent
    directory so Dash serves none of the full app's assets; the small
    stylesheet is injected inline instead.
    """
    options = _run_options(run_paths)
    default_value = options[0]["value"] if options else None

    app = Dash(__name__, assets_folder="simple_assets", title="KMC Event Viewer — Simple")
    app.index_string = """<!DOCTYPE html>
<html>
    <head>
        {%metas%}
        <title>{%title%}</title>
        {%favicon%}
        <style>""" + _INLINE_CSS + """</style>
        {%css%}
    </head>
    <body>
        {%app_entry%}
        <footer>{%config%}{%scripts%}{%renderer%}</footer>
    </body>
</html>"""
    app.layout = _layout(options, default_value)

    # -- 1. Run change → event dropdown options + default (first) event. -----
    @app.callback(
        Output("event-dd", "options"),
        Output("event-dd", "value"),
        Input("run-dd", "value"),
    )
    def on_run_change(run_value):
        if not run_value:
            return [], None
        events = load_run_events(Path(run_value))
        if events.empty:
            return [], None
        ev = events.sort_values("idx_ref")
        options = [
            {"label": _event_label(row), "value": int(row["idx_ref"])}
            for _, row in ev.iterrows()
        ]
        return options, int(ev.iloc[0]["idx_ref"])

    # -- 2. Consolidated selection: dropdown / Prev / Next / strip click. -----
    @app.callback(
        Output("sel-store", "data"),
        Output("event-dd", "value", allow_duplicate=True),
        Input("event-dd", "value"),
        Input("prev-btn", "n_clicks"),
        Input("next-btn", "n_clicks"),
        Input("barrier-strip", "clickData"),
        State("sel-store", "data"),
        State("run-dd", "value"),
        prevent_initial_call=True,
    )
    def on_select(dd_value, _prev, _next, click_data, current, run_value):
        trig = callback_context.triggered_id
        events = load_run_events(Path(run_value)) if run_value else pd.DataFrame()
        idxs = _sorted_idx(events)
        if not idxs:
            raise PreventUpdate
        cur = int(current) if current is not None else None

        if trig == "event-dd":
            if dd_value is None:
                raise PreventUpdate
            new_idx = int(dd_value)
            if new_idx == cur:
                raise PreventUpdate  # also breaks the value-sync feedback loop
            return new_idx, no_update

        if trig in ("prev-btn", "next-btn"):
            pos = idxs.index(cur) if cur in idxs else 0
            pos = pos - 1 if trig == "prev-btn" else pos + 1
            pos = max(0, min(len(idxs) - 1, pos))
            new_idx = idxs[pos]
            if new_idx == cur:
                raise PreventUpdate
            return new_idx, new_idx

        if trig == "barrier-strip":
            if not click_data:
                raise PreventUpdate
            # Iterate points and take the first with valid customdata — the
            # gold highlight trace carries none, so points[0] may have no
            # customdata. Never read points[0].customdata blindly.
            picked = None
            for point in click_data.get("points", []):
                cd = point.get("customdata")
                if cd is None:
                    continue
                picked = cd[0] if isinstance(cd, (list, tuple)) else cd
                break
            if picked is None:
                raise PreventUpdate
            new_idx = int(picked)
            if new_idx == cur:
                raise PreventUpdate
            return new_idx, new_idx

        raise PreventUpdate

    # -- 3. Render the 3D figure. --------------------------------------------
    @app.callback(
        Output("event-graph", "figure"),
        Input("sel-store", "data"),
        Input("frame-radio", "value"),
        Input("render-style-radio", "value"),
        Input("vacancy-toggle", "value"),
        Input("atom-size-slider", "value"),
        Input("run-dd", "value"),
    )
    def render_3d(sel, frame, style, vac_value, size, run_value):
        events = load_run_events(Path(run_value)) if run_value else pd.DataFrame()
        idx = _current_idx(sel, events)
        row = _row_for(events, idx) if idx is not None else None
        if row is None:
            return empty_figure(EMPTY_MESSAGE)
        frame = frame or FRAME_DEFAULT
        fig = make_event_figure(
            row,
            frame=frame,
            color_mode="element",
            show_vacancies="on" in (vac_value or []),
            atom_size=float(size) if size is not None else DEFAULT_ATOM_SIZE,
            render_style=style or "markers",
        )
        # Override the default title — it embeds a move_type that this app has
        # no notion of.
        fig.update_layout(
            title=f"Event #{int(idx)} — {float(row['energy_barrier']):.3f} eV — {frame} frame"
        )
        return fig

    # -- 4. Info card + energy profile. --------------------------------------
    @app.callback(
        Output("info-card", "children"),
        Output("energy-profile", "figure"),
        Input("sel-store", "data"),
        Input("run-dd", "value"),
    )
    def render_info(sel, run_value):
        events = load_run_events(Path(run_value)) if run_value else pd.DataFrame()
        idx = _current_idx(sel, events)
        row = _row_for(events, idx) if idx is not None else None
        if row is None:
            return html.Div("No event loaded.", className="sv-info-empty"), _blank_figure(230)
        ea = float(row["energy_barrier"])
        ea_rev = _reverse_barrier(events, row)
        delta_e = (ea - ea_rev) if ea_rev is not None else None
        return info_children(events, row), energy_profile_figure(ea, delta_e)

    # -- 5. Barrier strip (base scatter + selected-event highlight). ---------
    @app.callback(
        Output("barrier-strip", "figure"),
        Input("sel-store", "data"),
        Input("run-dd", "value"),
    )
    def render_strip(sel, run_value):
        events = load_run_events(Path(run_value)) if run_value else pd.DataFrame()
        idx = _current_idx(sel, events)
        return barrier_strip_figure(events, idx, ui_key=run_value)

    return app


# ---------------------------------------------------------------------------
# CLI entry point.
# ---------------------------------------------------------------------------
def main() -> None:
    """Launch the simple viewer.

    ``--run PATH`` (repeatable; a run directory or a ``reference_table.pickle``)
    restricts the viewer to explicit runs; omit it to discover runs under the
    configured KMC data root. ``--port`` defaults to ``$SIMPLE_EVENT_VIEWER_PORT``
    then ``8060``; ``--host`` defaults to ``127.0.0.1``.
    """
    import argparse
    import os

    parser = argparse.ArgumentParser(
        description="Minimal 3D viewer for the events of one KMC run."
    )
    parser.add_argument(
        "--run",
        action="append",
        metavar="PATH",
        help="Run directory or reference_table.pickle to browse (repeatable). "
             "Omit to discover runs under PYKMC_KMC_ROOT.",
    )
    parser.add_argument("--port", type=int, default=None, help="TCP port to serve on.")
    parser.add_argument("--host", default=DEFAULT_HOST, help="Host/interface to bind.")
    args = parser.parse_args()

    run_paths = [Path(p) for p in args.run] if args.run else None
    port = args.port or int(os.environ.get(PORT_ENV, str(DEFAULT_PORT)))

    build_app(run_paths).run(debug=False, host=args.host, port=port)


if __name__ == "__main__":
    main()
