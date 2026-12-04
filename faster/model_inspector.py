"""Interactive checkpoint and parameter inspector for the soil model.

Run from the project root with::

    python faster/model_inspector.py
    python faster/model_inspector.py PARTIAL-CP-ID
    python faster/model_inspector.py converted_checkpoints/model-.../CHECKPOINT

The inspector is deliberately a local Tk application: it needs no web server,
and it calls the same checkpoint replay and report plotting code used by
``plot_checkpoint.py``.  Checkpoints are read-only; changing a control creates
a clearly labelled manual replay in memory.
"""

from __future__ import annotations

import copy
import argparse
import math
import traceback
from dataclasses import dataclass
from pathlib import Path

import matplotlib

# Select the interactive backend before importing pyplot or Tk canvas helpers.
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.colors import to_hex, to_rgb
import tkinter as tk
from tkinter import messagebox, ttk

import candidate_selection as selection
import data
import parameters
import checkpoint_report as report
import converted_checkpoint
import plot_checkpoint
from checkpoint import evaluation_metadata
from checkpoint_io import checkpoint_id, replay_inputs, resolve_checkpoint
from fit_sample import run
from hashing import DEFAULT_TOC_MINIMUM_FRACTION, TERMINAL_POOL_MAX_PENALTY, TERMINAL_POOL_PENALTY
from model_factory import build_model


FILTER_DEBOUNCE_MS = 250
MAXIMUM_CATALOGUE_ROWS = 500
CATALOGUE_SORT_OPTIONS = {
    'Loss': 'loss',
    'Checkpoint ID': 'checkpoint_id',
    'Run ID': 'run_id',
    'Model ID': 'model_id',
    'Sample': 'sample',
    'Replica': 'replica',
    'Fit mode': 'fit_mode',
    'Model version': 'model_version',
}

# Keep controls for one biological pathway together.  Fe3 reduction and
# acetate conversion are the most commonly inspected first, then the remaining
# pathway groups follow alphabetically.  Values shared across pathways come
# last rather than being arbitrarily assigned to one of them.
PARAMETER_PATHWAY_ORDER = (
    ('Fe3', ('Fe3', 'M_Fe3')),
    ('Acetate', ('Aceto_', 'Ac_', 'M_Ac', 'Acetate')),
    ('Fermentation', ('Ferm_',)),
    ('Homo', ('Homo_', 'M_Homo')),
    ('Hydro', ('Hydro_', 'M_Hydro')),
    ('Hydrolysis', ('Hydrolysis_',)),
)


@dataclass(frozen=True)
class FailedCheckpoint:
    """A catalogue entry retained solely to explain a load failure."""

    source: str
    id: str
    error: str
    filename_metadata: dict

    @property
    def replica(self):
        metadata = self.filename_metadata or {}
        return str(metadata.get('sample', '?')), str(metadata.get('replica', '?'))

    @property
    def fit_mode(self):
        return (self.filename_metadata or {}).get('fit_mode', '?')

    @property
    def model_id(self):
        return (self.filename_metadata or {}).get('model_id', '?')

    @property
    def loss_id(self):
        return (self.filename_metadata or {}).get('loss_id', '?')

    @property
    def run_id(self):
        return (self.filename_metadata or {}).get('run_id', self.source)


def is_failed_checkpoint(checkpoint):
    return isinstance(checkpoint, FailedCheckpoint)


def parameter_sort_key(parameter):
    """Group a control by pathway, then retain alphabetical order within it."""
    name = parameter.name if hasattr(parameter, 'name') else str(parameter)
    for position, (_, prefixes) in enumerate(PARAMETER_PATHWAY_ORDER):
        if name.startswith(prefixes):
            return position, name.casefold()
    return len(PARAMETER_PATHWAY_ORDER), name.casefold()


def apply_plot_y_scale(figure, log_y):
    """Apply the inspector-wide y-axis scale selection to every axis."""
    import plot
    for axis in figure.axes:
        if not log_y:
            axis.set_yscale('linear')
        # format_ax declines log scaling for non-positive data, which is the
        # only safe exception to applying the toggle.
        plot.format_ax(axis, log_scale=log_y)


def apply_plot_options(figure, show_legend=True, y_min='', y_max=''):
    """Apply legend visibility and optional bounds to every plot axis."""
    lower = float(y_min) if str(y_min).strip() else None
    upper = float(y_max) if str(y_max).strip() else None
    if any(value is not None and not math.isfinite(value) for value in (lower, upper)):
        raise ValueError('Y limits must be finite numbers.')
    if lower is not None and upper is not None and lower >= upper:
        raise ValueError('Y min must be smaller than Y max.')
    for axis in figure.axes:
        if axis.get_yscale() == 'log' and any(
                value is not None and value <= 0 for value in (lower, upper)):
            raise ValueError('Y limits must be positive for a logarithmic axis.')
        if lower is not None or upper is not None:
            axis.set_ylim(bottom=lower, top=upper)
        legend = axis.get_legend()
        if legend is not None:
            legend.set_visible(show_legend)
    for legend in figure.legends:
        legend.set_visible(show_legend)


def load_checkpoint(identifier):
    """Load one checkpoint identified by a path or a unique partial CP ID.

    This deliberately does not use :func:`checkpoint_report.collect_all`:
    resolving an explicitly requested checkpoint should not deserialize the
    rest of the results catalogue first.
    """
    source = resolve_checkpoint(identifier)
    _, run_config, loaded_parameters, contents = replay_inputs(source)
    identifier = checkpoint_id(source)
    checkpoint_name = f"cp-{identifier}" if identifier is not None else source.name
    metadata = {'replicas': contents.get('replicas', [])} \
        if isinstance(contents, dict) else {}
    metadata.update(report.saved_score_metadata(contents))
    converted_metadata = converted_checkpoint.metadata_for_document(contents)
    if converted_metadata is not None:
        metadata.update(converted_metadata)
        version, pathways, normalized = converted_checkpoint.replay_spec(metadata)
        # The stored config is source provenance.  Give the inspector an
        # effective display configuration so labels, comparisons, and manual
        # values use the converted file's one-replica replay contract.
        run_config = copy.deepcopy(run_config)
        run_config['model']['version'] = version
        chosen = run_config['chosen']
        chosen.update({'pathways': list(pathways), 'normalized_parameters': normalized,
                       'fit_mode': 'single'})
        replica = metadata['unit_conversion']['replica']
        chosen['sample'] = replica['sample']
        chosen['validation_replica'] = replica['replica_number']
    try:
        loss = float(contents['total_loss'])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f'Checkpoint {source} does not contain a total loss') from error
    return report.Checkpoint(
        loaded_parameters, loss, run_config, checkpoint_name, str(source), metadata,
        report.checkpoint_filename_metadata(str(source)))


def checkpoint_details(checkpoint) -> str:
    """Return the selected checkpoint's provenance in a popup-friendly form."""
    if is_failed_checkpoint(checkpoint):
        return '\n'.join((
            f'Checkpoint ID: {checkpoint.id}',
            'Format: Could not load checkpoint',
            f'Error: {checkpoint.error}',
            f'Source: {checkpoint.source}',
        ))
    sample, replica = checkpoint.replica
    metadata = getattr(checkpoint, 'metadata', None)
    converted = converted_checkpoint.replay_spec(metadata)
    fields = (
        ('Checkpoint ID', checkpoint.id),
        ('Format', 'Converted, litre-normalized' if converted else 'Saved checkpoint'),
        ('Loss', f'{checkpoint.loss:.12g}'),
        ('Loss ID', checkpoint_filter_value(checkpoint, 'loss_id')),
        ('Source model version',
         (metadata or {}).get('converted_checkpoint', {}).get(
             'source_model_version', checkpoint.run_config['model'].get('version', '?'))),
        ('Model ID', checkpoint.model_id),
        ('Run ID', checkpoint.run_id),
        ('Sample', sample),
        ('Replica', replica),
        ('Fit mode', checkpoint.fit_mode),
        ('Source', checkpoint.source or '(not recorded)'),
    )
    if converted:
        version, pathways, normalized = converted
        fields = fields[:2] + (
            ('Replay model version', version),
            ('Replay pathways', ', '.join(pathways)),
            ('Normalized parameters', normalized),
        ) + fields[2:]
    return '\n'.join(f'{label}: {value}' for label, value in fields)


def checkpoint_scores(checkpoint, replayed=None):
    """Prefer archived scores and fill missing fields from a matching replay."""
    scores = dict(replayed or {})
    saved = report.saved_score_metadata(checkpoint.metadata or {})
    scores.update({key: value for key, value in saved.items() if value is not None})
    return scores


def checkpoint_score_text(checkpoint, replayed=None):
    if checkpoint is None:
        return "Select a checkpoint to see fit scores."

    def format_score(value, digits='.8g'):
        try:
            numeric = float(value)
        except (TypeError, ValueError):
            return '—'
        return format(numeric, digits) if math.isfinite(numeric) else '—'

    scores = checkpoint_scores(checkpoint, replayed)
    penalties = checkpoint.run_config.get('objective', {}).get('penalties') or ()
    total_penalty = scores.get('penalty_loss', None if penalties else 0.)
    lines = [checkpoint.id, f'Total loss  {format_score(checkpoint.loss)}',
             f'Total penalty  {format_score(total_penalty)}',
             f'Fit R²  {format_score(scores.get("fit_r2"), ".4f")}']
    if penalties:
        saved = checkpoint.metadata or {}
        values = scores.get('penalty_values') or ()
        if (len(penalties) == 1 and not saved.get('penalty_values')
                and saved.get('penalty_loss') is not None):
            values = (saved['penalty_loss'],)
        elif values and not saved.get('penalty_values'):
            lines.append('Penalty breakdown from replay')
        for index, config in enumerate(penalties):
            label = config.get('type', 'Penalty')
            if label == TERMINAL_POOL_PENALTY:
                pool = config.get('pool', 'TOC')
                threshold = float(config.get('minimum_fraction', DEFAULT_TOC_MINIMUM_FRACTION))
                label = f'{pool} ≥ {100 * threshold:g}%'
            elif label == TERMINAL_POOL_MAX_PENALTY:
                pool = config.get('pool', 'Acetate')
                threshold = float(config['maximum_fraction'])
                label = f'{pool} ≤ {100 * threshold:g}%'
            value = values[index] if index < len(values) else None
            weight = float(config.get('weight', 1.))
            weight_label = '' if weight == 1. else f' (weight {weight:g})'
            lines.append(f'{index + 1}. {label}  {format_score(value)}{weight_label}')
    return '\n'.join(lines)


def replay_model_settings(checkpoint):
    """Return the model contract that should render this checkpoint."""
    converted = converted_checkpoint.replay_spec(getattr(checkpoint, 'metadata', None))
    if converted:
        return converted
    chosen = checkpoint.run_config['chosen']
    return (checkpoint.run_config['model']['version'], tuple(chosen['pathways']),
            chosen.get('normalized_parameters', True))


def is_converted_checkpoint(checkpoint):
    return converted_checkpoint.replay_spec(getattr(checkpoint, 'metadata', None)) is not None


def manual_converted_result(checkpoint, model_run):
    """Wrap an edited converted replay without requiring an objective call."""
    pathway_model, _, _ = model_run
    manual_checkpoint = report.Checkpoint(
        parameters=pathway_model.parameters(), loss=checkpoint.loss,
        run_config=copy.deepcopy(checkpoint.run_config), id='manual',
        source=checkpoint.source, metadata=checkpoint.metadata)
    return plot_checkpoint.CheckpointPlot(
        manual_checkpoint, model_run, comparison_name="manual values")


def checkpoint_label(checkpoint, hidden=(), details=True) -> str:
    """Keep the loss ID visible in both compact and filtered catalogue rows."""
    loss_id = checkpoint_filter_value(checkpoint, 'loss_id')
    if is_failed_checkpoint(checkpoint):
        label = f"[ERROR] {checkpoint.id}: {checkpoint.error}"
        return label if loss_id == '?' else f"{label}  |  {loss_id}"
    hidden = set(hidden)
    fields = [] if "checkpoint_id" in hidden else [f"{checkpoint.id}"]
    fields.extend(("loss ID ?" if loss_id == '?' else loss_id, f"loss {checkpoint.loss:.7g}"))
    if not details:
        return "  |  ".join(fields)
    sample, replica = checkpoint.replica
    replay_version, _, _ = replay_model_settings(checkpoint)
    details = (
        ("model_version", f"version {replay_version}"),
        ("converted", "converted → v" + replay_version) if is_converted_checkpoint(checkpoint) else ("converted", ""),
        ("sample", f"sample {sample}"),
        ("replica", f"replica {replica}"),
        ("fit_mode", checkpoint.fit_mode),
        ("model_id", checkpoint.model_id),
        ("run_id", checkpoint.run_id),
    )
    fields.extend(value for name, value in details if name not in hidden and value)
    return "  |  ".join(fields)


def checkpoint_filter_value(checkpoint, name):
    """Return one catalogue field, calculating an ID only if it is requested."""
    if name == 'loss_id':
        try:
            return getattr(checkpoint, 'loss_id', '?')
        except (KeyError, TypeError, ValueError):
            return '?'
    if is_failed_checkpoint(checkpoint):
        values = {
            'model_version': '',
            'sample': checkpoint.replica[0],
            'replica': checkpoint.replica[1],
            'fit_mode': checkpoint.fit_mode,
            'model_id': checkpoint.model_id,
            'checkpoint_id': checkpoint.id,
            'run_id': checkpoint.run_id,
        }
        return values[name]
    if name == 'model_version':
        return replay_model_settings(checkpoint)[0]
    if name == 'sample':
        return checkpoint.replica[0]
    if name == 'replica':
        return checkpoint.replica[1]
    if name == 'fit_mode':
        return checkpoint.fit_mode
    if name == 'model_id':
        return checkpoint.model_id
    if name == 'checkpoint_id':
        return checkpoint.id
    if name == 'run_id':
        return checkpoint.run_id
    raise KeyError(f'Unknown checkpoint filter field: {name}')


def filter_checkpoints(checkpoints, filters, best_per_run=False):
    """Return matching checkpoints in their existing order.

    ``checkpoints`` is already loss-sorted by :meth:`reload_catalogue`.
    Keeping that order means filtering does not need another full sort.  IDs
    are deliberately accessed only for active ID filters or best-per-run.
    Within each field, ``|`` separates alternative substrings; fields are
    combined with AND.  Whitespace and empty alternatives are ignored.
    """
    failures = [checkpoint for checkpoint in checkpoints if is_failed_checkpoint(checkpoint)]
    candidates = [checkpoint for checkpoint in checkpoints if not is_failed_checkpoint(checkpoint)]
    if best_per_run:
        best_by_run = {}
        for checkpoint in candidates:
            prior = best_by_run.get(checkpoint.run_id)
            if prior is None or checkpoint.loss < prior.loss:
                best_by_run[checkpoint.run_id] = checkpoint
        candidates = list(best_by_run.values())

    alternatives = {name: selection.alternatives(requested)
                    for name, requested in filters.items()}
    active = [(name, requested, selection.matches_sample if name == 'sample' else selection.matches)
              for name, requested in alternatives.items() if requested]
    matches = [
        checkpoint for checkpoint in candidates
        if all(match(checkpoint_filter_value(checkpoint, name), requested, partial=True)
               for name, requested, match in active)
    ]
    # Keep broken files visible so a filter cannot hide the reason that a
    # checkpoint catalogue is incomplete.
    matches.extend(failures)
    return matches


def prioritise_new_checkpoints(checkpoints, new_sources):
    """Keep freshly discovered matching checkpoints visible after Reload."""
    fresh = [checkpoint for checkpoint in checkpoints
             if checkpoint.source in new_sources]
    existing = [checkpoint for checkpoint in checkpoints
                if checkpoint.source not in new_sources]
    return fresh + existing


def sort_checkpoints(checkpoints, field, descending=False):
    """Sort usable entries by one catalogue field, retaining failures last."""
    usable = [checkpoint for checkpoint in checkpoints if not is_failed_checkpoint(checkpoint)]
    failures = [checkpoint for checkpoint in checkpoints if is_failed_checkpoint(checkpoint)]

    def key(checkpoint):
        if field == 'loss':
            return checkpoint.loss, checkpoint.id.casefold()
        return (str(checkpoint_filter_value(checkpoint, field)).casefold(),
                checkpoint.id.casefold())

    return sorted(usable, key=key, reverse=descending) + failures


def reload_scope(filters, best_per_run, displayed):
    """Return displayed run directories when a bounded reload is requested."""
    if not any(str(value).strip() for value in filters.values()) and not best_per_run:
        return None
    return tuple(dict.fromkeys(
        str(Path(checkpoint.source).parent) for checkpoint in displayed))


def merge_reloaded_sources(checkpoints, replacements, directories):
    """Replace refreshed run directories, retaining unchecked catalogue entries."""
    directories = {Path(directory) for directory in directories}
    retained = [checkpoint for checkpoint in checkpoints
                if Path(checkpoint.source).parent not in directories]
    usable = [checkpoint for checkpoint in retained + list(replacements)
              if not is_failed_checkpoint(checkpoint)]
    failures = [checkpoint for checkpoint in retained + list(replacements)
                if is_failed_checkpoint(checkpoint)]
    return sorted(usable, key=lambda checkpoint: checkpoint.loss) + failures


def parameter_bound_catalogues(model, default_parameters, normalized):
    """Find numeric ranges from the replay model's named parameter catalogues."""
    catalogues = {'default': default_parameters}
    suffix = '_model_parameters'
    for name in dir(type(model)):
        if not name.endswith(suffix) or name == 'default_model_parameters':
            continue
        method = getattr(type(model), name)
        if callable(method):
            preset = name.removesuffix(suffix)
            if preset == 'envelope_converted':
                preset = 'converted'
            catalogues[preset] = method(normalized)
    return {
        preset: {
            p.name: (p.low, p.high, p.scale)
            for p in catalogue
            if p.options is None and p.low is not None and p.high is not None
            and p.low < p.high
        }
        for preset, catalogue in catalogues.items()
    }


def slider_to_value(position: float, low: float, high: float, logarithmic: bool) -> float:
    """Map a 0..1000 Tk scale coordinate to a physical parameter value."""
    fraction = float(position) / 1000.0
    if fraction <= 0.0:
        return low
    if fraction >= 1.0:
        return high
    if logarithmic:
        return math.exp(math.log(low) + fraction * (math.log(high) - math.log(low)))
    return low + fraction * (high - low)


def value_to_slider(value: float, low: float, high: float, logarithmic: bool) -> float:
    """Map a physical parameter value to a 0..1000 Tk scale coordinate."""
    if high <= low or value <= low:
        return 0.0
    if value >= high:
        return 1000.0
    if logarithmic:
        return 1000.0 * (math.log(value) - math.log(low)) / (math.log(high) - math.log(low))
    return 1000.0 * (value - low) / (high - low)


@dataclass
class ParameterControl:
    parameter: parameters.Parameter
    slider: ttk.Scale
    position: tk.DoubleVar
    value: tk.StringVar
    low: tk.StringVar
    high: tk.StringVar
    scale: str
    comparison: tk.Canvas | None = None


COMPARISON_ROW_HEIGHT = 18


def draw_comparison_sliders(canvas, readings, bounds, logarithmic, foreground):
    """Draw read-only checkpoint values on parallel tracks with shared bounds."""
    canvas.delete("all")
    width = canvas.winfo_width()
    start = 132
    end = width - 88
    for row, (identifier, colour, value) in enumerate(readings):
        y = COMPARISON_ROW_HEIGHT * row + COMPARISON_ROW_HEIGHT / 2
        canvas.create_text(4, y, anchor="w", text=identifier, fill=foreground)
        text = "—"
        if value is not None and math.isfinite(value) and not isinstance(value, parameters.BOOLEAN_TYPES):
            text = f"{value:.7g}"
            if bounds is not None and start < end:
                low, high = bounds
                fraction = value_to_slider(value, low, high, logarithmic) / 1000
                x = start + fraction * (end - start)
                canvas.create_line(start, y, end, y, fill="#999999")
                canvas.create_oval(x - 4, y - 4, x + 4, y + 4, fill=colour, outline="")
                if value < low:
                    text = f"← {text}"
                elif value > high:
                    text = f"{text} →"
        canvas.create_text(width - 4, y, anchor="e", text=text, fill=foreground)


class FigurePane:
    """A Matplotlib canvas which can live in the main or a detached window."""

    def __init__(self, parent, figure, title=""):
        self.parent = parent
        self.figure = figure
        self.canvas = FigureCanvasTkAgg(figure, master=parent)
        self.toolbar = NavigationToolbar2Tk(self.canvas, parent, pack_toolbar=False)
        self.toolbar.update()
        self.toolbar.pack(fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        if title and hasattr(parent, "wm_title"):
            parent.wm_title(title)
        self.canvas.draw_idle()

    def destroy(self):
        self.toolbar.destroy()
        self.canvas.get_tk_widget().destroy()
        plt.close(self.figure)


class ModelInspector(ttk.Frame):
    """Checkpoint catalogue, parameter editor, and reusable report viewer."""

    def __init__(self, root, checkpoint_id=None, *, candidate_paths=None,
                 results_directory=report.RESULTS_DIRECTORY):
        super().__init__(root, padding=8)
        self.root = root
        self.requested_checkpoint_id = checkpoint_id
        self.candidate_paths = candidate_paths
        self.results_directory = results_directory
        self.dataset = None
        self.checkpoints = []
        self.filtered = []
        self.displayed = []
        self.failed_checkpoints = 0
        self.new_checkpoint_sources = set()
        self._filter_after_id = None
        self.active_checkpoint = None
        self.working_parameters = None
        self.controls: dict[str, ParameterControl] = {}
        self.parameter_comparisons = []
        self._coloured_catalogue_rows = []
        self.bound_catalogues = {}
        self.preferred_bounds = "hypothesis"
        self.bounds_preset = tk.StringVar(value=self.preferred_bounds)
        self.plot_names: list[str] = ["fit_CO2", "fit_CH4"]
        self.current_plot = tk.StringVar(value="fit_CO2")
        self.show_legend = tk.BooleanVar(value=True)
        self.y_min = tk.StringVar(value='')
        self.y_max = tk.StringVar(value='')
        self.log_y = tk.BooleanVar(value=False)
        # A newly loaded checkpoint is already one of the comparison curves.
        # Turn this on automatically as soon as a value is edited.
        self.include_manual = tk.BooleanVar(value=False)
        self._main_pane = None
        self._detached: list[tuple[tk.Toplevel, FigurePane]] = []
        # Each persisted checkpoint is replayed at most once per catalogue
        # load.  Comparison selections then only assemble cached run logs.
        self._saved_result_cache = {}
        self._saved_scores = {}
        self._result_cache = {}

        self._build()
        self.reload_catalogue()

    def _build(self):
        self.pack(fill="both", expand=True)
        self.root.title("Soil model inspector")
        self.root.geometry("1450x930")
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)

        # Sashes let the catalogue, parameter editor, and plot viewer each
        # take as much space as the current inspection task needs.
        self.panes = ttk.Panedwindow(self, orient="horizontal")
        self.panes.grid(row=0, column=0, sticky="nsew")
        catalogue = self._build_catalogue(self.panes)
        parameters_panel = self._build_parameters(self.panes)
        viewer = self._build_viewer(self.panes)
        self.panes.add(catalogue, weight=1)
        self.panes.add(parameters_panel, weight=2)
        self.panes.add(viewer, weight=3)
        self.after_idle(self._set_initial_pane_widths)

    def _set_initial_pane_widths(self):
        """Start with the former layout proportions while retaining sashes."""
        try:
            self.panes.sashpos(0, 270)
            self.panes.sashpos(1, 780)
        except tk.TclError:
            # The window can be destroyed before its first idle cycle.
            pass

    def _build_catalogue(self, parent):
        panel = ttk.LabelFrame(parent, text="Checkpoints", padding=6)
        panel.rowconfigure(3, weight=1)
        panel.columnconfigure(0, weight=1)

        self.filters = {name: tk.StringVar() for name in (
            "model_version", "sample", "replica", "fit_mode", "model_id", "loss_id",
            "checkpoint_id", "run_id")}
        filter_row = ttk.Frame(panel)
        filter_row.grid(row=0, column=0, sticky="ew")
        filter_row.columnconfigure(1, weight=1)
        for row, (label, variable) in enumerate((
                ("Model version", self.filters["model_version"]),
                ("Sample", self.filters["sample"]),
                ("Replica", self.filters["replica"]),
                ("Fit mode", self.filters["fit_mode"]),
                ("Model ID", self.filters["model_id"]),
                ("Loss ID", self.filters["loss_id"]),
                ("Checkpoint ID", self.filters["checkpoint_id"]),
                ("Run ID", self.filters["run_id"]))):
            ttk.Label(filter_row, text=label).grid(row=row, column=0, sticky="w", padx=(0, 4))
            entry = ttk.Entry(filter_row, textvariable=variable, width=20)
            entry.grid(row=row, column=1, sticky="ew", pady=1)
            entry.bind("<KeyRelease>", lambda _: self.schedule_filter())
        scores = ttk.LabelFrame(panel, text="Fit scores", padding=5)
        scores.grid(row=1, column=0, sticky="ew", pady=(5, 0))
        scores.columnconfigure(0, weight=1)
        self.checkpoint_score_label = ttk.Label(
            scores, text=checkpoint_score_text(None), justify="left", wraplength=225)
        self.checkpoint_score_label.grid(row=0, column=0, sticky="w")
        self.compute_joint_scores = ttk.Button(
            scores, text="Compute fit scores", command=self._compute_joint_scores)

        options = ttk.Frame(panel)
        options.grid(row=2, column=0, sticky="ew", pady=5)
        options.columnconfigure(1, weight=1)
        self.best_per_run = tk.BooleanVar(value=False)
        ttk.Checkbutton(options, text="Best loss per run", variable=self.best_per_run,
                        command=self.apply_filter).grid(row=0, column=0, sticky="w")
        ttk.Button(options, text="Reload", command=self.reload_catalogue).grid(
            row=0, column=1, sticky="e")
        self.sort_by = tk.StringVar(value='Loss')
        ttk.Label(options, text="Sort").grid(row=1, column=0, sticky="w", pady=(3, 0))
        sort_picker = ttk.Combobox(
            options, state="readonly", textvariable=self.sort_by,
            values=tuple(CATALOGUE_SORT_OPTIONS), width=13)
        sort_picker.grid(row=1, column=1, sticky="ew", pady=(3, 0))
        sort_picker.bind("<<ComboboxSelected>>", lambda _: self.apply_filter())
        self.sort_descending = tk.BooleanVar(value=False)
        ttk.Checkbutton(options, text="Descending", variable=self.sort_descending,
                        command=self.apply_filter).grid(row=2, column=0, sticky="w", pady=(3, 0))
        ttk.Button(options, text="Checkpoint details…", command=self.show_checkpoint_details).grid(
            row=2, column=1, sticky="e", pady=(3, 0))

        self.catalogue = tk.Listbox(panel, selectmode="extended", exportselection=False,
                                    width=21, height=28)
        self.catalogue.grid(row=3, column=0, sticky="nsew")
        self.catalogue.bind("<<ListboxSelect>>", self._checkpoint_selected)
        scroll = ttk.Scrollbar(panel, orient="vertical", command=self.catalogue.yview)
        scroll.grid(row=3, column=1, sticky="ns")
        horizontal_scroll = ttk.Scrollbar(panel, orient="horizontal", command=self.catalogue.xview)
        horizontal_scroll.grid(row=4, column=0, sticky="ew")
        self.catalogue.configure(yscrollcommand=scroll.set, xscrollcommand=horizontal_scroll.set)
        self.catalogue_status = ttk.Label(panel, text="Loading checkpoint catalogue…")
        self.catalogue_status.grid(row=5, column=0, sticky="w", pady=(5, 0))
        return panel

    def _build_parameters(self, parent):
        panel = ttk.LabelFrame(parent, text="Parameter values", padding=6)
        panel.rowconfigure(1, weight=1)
        panel.columnconfigure(0, weight=1)
        toolbar = ttk.Frame(panel)
        toolbar.grid(row=0, column=0, sticky="ew", pady=(0, 5))
        ttk.Button(toolbar, text="Restore checkpoint", command=self.restore_checkpoint).pack(side="left")
        ttk.Button(toolbar, text="Refresh plot", command=self.refresh_main_plot).pack(side="left", padx=4)
        ttk.Label(toolbar, text="Bounds").pack(side="left", padx=(5, 2))
        self.bounds_picker = ttk.Combobox(
            toolbar, textvariable=self.bounds_preset, state="disabled", width=14)
        self.bounds_picker.pack(side="left")
        self.bounds_picker.bind("<<ComboboxSelected>>", self._bounds_selected)
        style = ttk.Style(self)
        self.parameter_foreground = style.lookup("TLabel", "foreground") or "black"
        self.parameter_background = (style.lookup("TFrame", "background")
                                     or self.root.cget("background"))

        canvas = tk.Canvas(panel, width=510, highlightthickness=0)
        canvas.grid(row=1, column=0, sticky="nsew")
        scroll = ttk.Scrollbar(panel, orient="vertical", command=canvas.yview)
        scroll.grid(row=1, column=1, sticky="ns")
        canvas.configure(yscrollcommand=scroll.set)
        self.parameter_body = ttk.Frame(canvas)
        self.parameter_window = canvas.create_window((0, 0), window=self.parameter_body, anchor="nw")
        self.parameter_body.bind("<Configure>", lambda _: canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.bind("<Configure>", lambda event: canvas.itemconfigure(self.parameter_window, width=event.width))
        return panel

    def _build_viewer(self, parent):
        panel = ttk.LabelFrame(parent, text="Plots", padding=6)
        panel.rowconfigure(1, weight=1)
        panel.columnconfigure(0, weight=1)
        toolbar = ttk.Frame(panel)
        toolbar.grid(row=0, column=0, sticky="ew", pady=(0, 5))
        toolbar.columnconfigure(1, weight=1)
        ttk.Label(toolbar, text="Plot").grid(row=0, column=0, sticky="w")
        self.plot_picker = ttk.Combobox(toolbar, state="readonly", textvariable=self.current_plot,
                                        values=self.plot_names)
        self.plot_picker.grid(row=0, column=1, sticky="ew", padx=(5, 0))
        self.plot_picker.bind("<<ComboboxSelected>>", self._plot_selected)
        ttk.Checkbutton(toolbar, text="Log y", variable=self.log_y,
                        command=self.refresh_main_plot).grid(row=1, column=0, sticky="w", pady=(3, 0))
        ttk.Checkbutton(toolbar, text="Include manual values", variable=self.include_manual,
                        command=self.refresh_main_plot).grid(row=1, column=1, sticky="w", pady=(3, 0))
        options = ttk.Frame(toolbar)
        options.grid(row=5, column=0, columnspan=2, sticky="ew")
        self._plot_option_controls(options, self.show_legend, self.y_min,
                                   self.y_max, self.refresh_main_plot)
        ttk.Button(toolbar, text="Reset plot", command=self.reset_plot).grid(
            row=2, column=0, columnspan=2, sticky="ew", pady=(3, 0))
        ttk.Button(toolbar, text="Detach / compare", command=self.detach_plot).grid(
            row=3, column=0, columnspan=2, sticky="ew", pady=(3, 0))
        ttk.Button(toolbar, text="Compare selected", command=self.compare_selected).grid(
            row=4, column=0, columnspan=2, sticky="ew", pady=(3, 0))
        self.viewer = ttk.Frame(panel)
        self.viewer.grid(row=1, column=0, sticky="nsew")
        return panel

    def reload_catalogue(self):
        if self.requested_checkpoint_id:
            self._reload_requested_checkpoint()
            return
        filters = {name: variable.get().strip() for name, variable in self.filters.items()}
        scope = reload_scope(filters, self.best_per_run.get(), self.displayed)
        known_sources = {checkpoint.source for checkpoint in self.checkpoints}
        try:
            if self.candidate_paths is not None:
                loaded = [load_checkpoint(path) for path in self.candidate_paths]
                failures = []
                scope = None
            elif scope is None:
                loaded, failures = report.collect_all_with_failures(
                    self.results_directory, verbose=False)
            else:
                loaded, failures = report.collect_directories_with_failures(
                    scope, verbose=False)
            reloaded = sorted(loaded, key=lambda checkpoint: checkpoint.loss)

        except Exception as error:
            traceback.print_exc()
            messagebox.showerror("Could not load checkpoints", str(error))
            # A file from a separate, running optimiser should not make the
            # already usable catalogue disappear if its reload fails.
            return
        # Optimisers commonly replace checkpoint files atomically. A file
        # disappearing between the catalogue view and scoped Reload is not a
        # malformed checkpoint; simply drop its stale row rather than showing
        # a distracting "No such file" error.
        failed_entries = [FailedCheckpoint(
            failure.source, failure.checkpoint_id, failure.error,
            failure.filename_metadata) for failure in failures
            if Path(failure.source).exists()]
        if scope is None:
            self.new_checkpoint_sources = (
                {checkpoint.source for checkpoint in reloaded} - known_sources
                if known_sources else set())
            self.checkpoints = reloaded + failed_entries
            self._clear_caches(saved=True)
        else:
            self.new_checkpoint_sources = {checkpoint.source for checkpoint in reloaded} - known_sources
            self.checkpoints = merge_reloaded_sources(
                self.checkpoints, [*reloaded, *failed_entries], scope)
            scope_directories = {Path(directory) for directory in scope}
            for source in self._saved_result_cache.keys() | self._saved_scores.keys():
                if Path(source).parent in scope_directories:
                    self._saved_result_cache.pop(source, None)
                    self._saved_scores.pop(source, None)
            self._clear_caches()
        self.failed_checkpoints = sum(
            is_failed_checkpoint(checkpoint) for checkpoint in self.checkpoints)
        self.apply_filter()

    def _reload_requested_checkpoint(self):
        """Show the requested checkpoint without constructing a catalogue."""
        try:
            checkpoint = load_checkpoint(self.requested_checkpoint_id)
        except Exception as error:
            traceback.print_exc()
            messagebox.showerror("Could not load checkpoint", str(error))
            return
        self.checkpoints = [checkpoint]
        self.filtered = [checkpoint]
        self.displayed = [checkpoint]
        self.new_checkpoint_sources = set()
        self.failed_checkpoints = 0
        self._clear_caches(saved=True)
        self._render_catalogue()
        self.catalogue.selection_set(0)
        self._checkpoint_selected()

    def schedule_filter(self):
        """Wait for a pause in typing before scanning the catalogue."""
        if self._filter_after_id is not None:
            self.after_cancel(self._filter_after_id)
        self._filter_after_id = self.after(
            FILTER_DEBOUNCE_MS, self._apply_scheduled_filter)

    def _apply_scheduled_filter(self):
        self._filter_after_id = None
        self.apply_filter()

    def apply_filter(self):
        if self._filter_after_id is not None:
            self.after_cancel(self._filter_after_id)
            self._filter_after_id = None
        filters = {name: variable.get().casefold().strip()
                   for name, variable in self.filters.items()}

        # The common initial view needs no metadata comparisons: the catalogue
        # has already been loaded and loss-sorted in ``reload_catalogue``.
        # Avoid calculating every checkpoint's run hash just to conclude that
        # it belongs in the unfiltered list.
        if not any(filters.values()) and not self.best_per_run.get():
            self.filtered = list(self.checkpoints)
            self._render_catalogue(details=False)
            return

        self.filtered = filter_checkpoints(
            self.checkpoints, filters, best_per_run=self.best_per_run.get())
        hidden = {name for name, requested in filters.items() if requested}
        self._render_catalogue(hidden=hidden)

    def _render_catalogue(self, hidden=(), details=True):
        """Render a bounded window while retaining every filtered checkpoint."""
        ordered = sort_checkpoints(
            self.filtered, CATALOGUE_SORT_OPTIONS[self.sort_by.get()],
            self.sort_descending.get())
        self.displayed = ordered[:MAXIMUM_CATALOGUE_ROWS]
        self.catalogue.delete(0, "end")
        self._coloured_catalogue_rows.clear()
        for checkpoint in self.displayed:
            self.catalogue.insert("end", checkpoint_label(
                checkpoint, hidden=hidden, details=details))
        text = f"{len(self.filtered)} of {len(self.checkpoints)} checkpoint(s)"
        new_count = sum(checkpoint.source in self.new_checkpoint_sources
                        for checkpoint in self.filtered)
        if new_count:
            text += f" ({new_count} new since reload)"
        if self.failed_checkpoints:
            text += f" ({self.failed_checkpoints} could not be loaded; marked [ERROR])"
        if len(self.displayed) < len(self.filtered):
            text += f" (showing first {len(self.displayed)}; refine the filters)"
        self.catalogue_status.configure(text=text)
        self._update_checkpoint_scores()
        self._update_parameter_comparisons()

    def selected_catalogue_entries(self):
        return [self.displayed[index] for index in self.catalogue.curselection()]

    def selected_checkpoints(self):
        return [checkpoint for checkpoint in self.selected_catalogue_entries()
                if not is_failed_checkpoint(checkpoint)]

    def show_checkpoint_details(self):
        """Open selected-checkpoint provenance without consuming main-window space."""
        selected = self.selected_catalogue_entries()
        checkpoint = selected[0] if selected else self.active_checkpoint
        if checkpoint is None:
            messagebox.showinfo("Checkpoint details", "Select a checkpoint first.")
            return
        window = tk.Toplevel(self.root)
        window.title(f"Checkpoint details — {checkpoint.id}")
        window.geometry("720x300")
        window.minsize(480, 220)
        body = ttk.Frame(window, padding=10)
        body.pack(fill="both", expand=True)
        text = tk.Text(body, wrap="word", height=12, padx=4, pady=4)
        text.insert("1.0", checkpoint_details(checkpoint))
        text.configure(state="disabled")
        text.pack(fill="both", expand=True)
        ttk.Button(body, text="Close", command=window.destroy).pack(anchor="e", pady=(8, 0))

    def _checkpoint_selected(self, _event=None):
        selected = self.selected_checkpoints()
        if selected and selected[0] is not self.active_checkpoint:
            self.active_checkpoint = selected[0]
            self._update_checkpoint_scores()
            self.load_parameters(self.active_checkpoint)
        self._update_parameter_comparisons()

    def _update_checkpoint_scores(self):
        checkpoint = self.active_checkpoint
        replayed = None if checkpoint is None else self._saved_scores.get(checkpoint.source)
        self.checkpoint_score_label.configure(text=checkpoint_score_text(checkpoint, replayed))
        self.compute_joint_scores.grid_remove()
        if checkpoint is not None and checkpoint.multi_replica_results and replayed is None:
            scores = checkpoint_scores(checkpoint)
            penalties = checkpoint.run_config.get('objective', {}).get('penalties') or ()
            if (scores.get('fit_r2') is None
                    or (penalties and scores.get('penalty_loss') is None)
                    or (len(penalties) > 1 and not scores.get('penalty_values'))):
                self.compute_joint_scores.grid(row=1, column=0, sticky="w", pady=(4, 0))

    def _compute_joint_scores(self):
        checkpoint = self.active_checkpoint
        try:
            if self.dataset is None:
                self.dataset = data.get_data_before_day()
            self._saved_scores[checkpoint.source] = report.replay_joint_scores(
                checkpoint, self.dataset)
            self._update_checkpoint_scores()
        except Exception as error:
            messagebox.showerror("Could not compute fit scores", str(error))

    def _update_parameter_comparisons(self):
        """Use the same selection order for catalogue colours, sliders and plots."""
        for index in self._coloured_catalogue_rows:
            self.catalogue.itemconfigure(index, selectbackground="", selectforeground="")
        self._coloured_catalogue_rows.clear()
        comparisons = []
        for index in self.catalogue.curselection():
            checkpoint = self.displayed[index]
            if is_failed_checkpoint(checkpoint):
                continue
            colour = to_hex(plot_checkpoint.comparison_colour(len(comparisons)))
            r, g, b = to_rgb(colour)
            foreground = "black" if .2126 * r + .7152 * g + .0722 * b > .55 else "white"
            self.catalogue.itemconfigure(index, selectbackground=colour, selectforeground=foreground)
            self._coloured_catalogue_rows.append(index)
            comparisons.append((checkpoint.id, colour, checkpoint.parameters.get_values()))
        self.parameter_comparisons = comparisons if len(comparisons) > 1 else []
        for control in self.controls.values():
            self._show_parameter_comparisons(control)

    def compare_selected(self):
        """Draw every selected checkpoint as a labelled curve on shared axes."""
        if len(self.selected_checkpoints()) < 2:
            messagebox.showinfo(
                'Compare checkpoints',
                'Select two or more checkpoints (Shift-click or Command/Ctrl-click) first.')
            return
        self.refresh_main_plot()

    def load_parameters(self, checkpoint):
        version, pathways, normalized = replay_model_settings(checkpoint)
        model = build_model(version, pathways, normalized)
        self.working_parameters = parameters.ModelParameters(model.parameters())
        for saved in checkpoint.parameters:
            if saved.name in self.working_parameters:
                self.working_parameters[saved.name].value = saved.value
                continue
            if isinstance(saved.value, parameters.BOOLEAN_TYPES):
                continue
            value = float(saved.value)
            if saved.scale == "log" and value > 0:
                bounds = (value / 1_000, value * 1_000)
            else:
                width = max(abs(value), 1.0)
                bounds = (value - width, value + width)
            parameter = self.working_parameters[saved.name]
            parameter.scale = saved.scale
            parameter.variable(value, bounds)
        self.bound_catalogues = parameter_bound_catalogues(
            model, self.working_parameters, normalized)
        choices = sorted(self.bound_catalogues, key=lambda name: (name != "hypothesis", name))
        self.bounds_picker.configure(values=choices, state="readonly")
        preset = self.preferred_bounds
        self.bounds_preset.set(preset if preset in self.bound_catalogues else choices[0])
        self.include_manual.set(False)
        self._clear_caches()
        self._build_parameter_controls()

    def restore_checkpoint(self):
        if self.active_checkpoint is not None:
            self.load_parameters(self.active_checkpoint)

    def _bounds_selected(self, _event=None):
        self.preferred_bounds = self.bounds_preset.get()
        self._build_parameter_controls()

    def _build_parameter_controls(self):
        for child in self.parameter_body.winfo_children():
            child.destroy()
        self.controls.clear()
        if self.working_parameters is None:
            return
        catalogue = self.bound_catalogues[self.bounds_preset.get()]
        ranged_names = set().union(*self.bound_catalogues.values())
        for row, parameter in enumerate(sorted(self.working_parameters, key=parameter_sort_key)):
            if (parameter.name not in ranged_names or parameter.options is not None
                    or parameter.is_unset()
                    or isinstance(parameter.value, parameters.BOOLEAN_TYPES)):
                continue
            self._add_parameter_control(row, parameter, catalogue.get(parameter.name))

    def _add_parameter_control(self, row, parameter, bounds):
        frame = ttk.Frame(self.parameter_body, padding=(0, 3))
        frame.grid(row=row, column=0, sticky="ew")
        frame.columnconfigure(2, weight=1)
        ttk.Label(frame, text=parameter.name, width=20).grid(row=0, column=0, sticky="w")
        lower, upper, scale = bounds if bounds is not None else ("", "", parameter.scale)
        value = tk.StringVar(value=str(parameter.value))
        low = tk.StringVar(value=str(lower))
        high = tk.StringVar(value=str(upper))
        position = tk.DoubleVar()
        slider = ttk.Scale(frame, from_=0, to=1000, orient="horizontal", variable=position)
        ttk.Entry(frame, textvariable=value, width=11).grid(row=1, column=0, sticky="w")
        slider.grid(row=0, column=1, columnspan=5, sticky="ew", padx=(4, 4))
        ttk.Label(frame, text="min").grid(row=1, column=1, sticky="e")
        ttk.Entry(frame, textvariable=low, width=9).grid(row=1, column=2, padx=(2, 5))
        ttk.Label(frame, text="max").grid(row=1, column=3, sticky="e")
        ttk.Entry(frame, textvariable=high, width=9).grid(row=1, column=4, padx=(2, 5))
        scale_label = ttk.Label(frame, text=scale, width=6)
        scale_label.grid(row=1, column=5)
        comparison = tk.Canvas(frame, width=1, height=1, highlightthickness=0, borderwidth=0,
                               background=self.parameter_background)
        comparison.grid(row=2, column=0, columnspan=6, sticky="ew")
        control = ParameterControl(parameter, slider, position, value, low, high, scale, comparison)
        name = parameter.name
        self.controls[name] = control
        comparison.bind("<Configure>", lambda _: self._draw_parameter_comparisons(self.controls[name]))
        self._show_parameter_comparisons(control)
        self._set_slider_from_parameter(control)
        slider.configure(command=lambda position: self._slider_changed(name, position))
        value.trace_add("write", lambda *_args: self._entry_changed(self.controls[name]))
        for variable in (low, high):
            variable.trace_add(
                "write", lambda *_args: self._parameter_bounds_changed(self.controls[name]))

    def _bounds(self, control):
        low, high = float(control.low.get()), float(control.high.get())
        if not (math.isfinite(low) and math.isfinite(high) and low < high):
            raise ValueError("bounds must be finite and increasing")
        if control.scale == "log" and low <= 0:
            raise ValueError("logarithmic parameters need positive bounds")
        return low, high

    def _show_parameter_comparisons(self, control):
        canvas = control.comparison
        if self.parameter_comparisons:
            canvas.configure(height=COMPARISON_ROW_HEIGHT * len(self.parameter_comparisons))
            canvas.grid()
            self._draw_parameter_comparisons(control)
        else:
            canvas.grid_remove()
            canvas.delete("all")

    def _draw_parameter_comparisons(self, control):
        if control.comparison is None or not self.parameter_comparisons:
            return
        try:
            bounds = self._bounds(control)
        except ValueError:
            bounds = None
        readings = ((identifier, colour, values.get(control.parameter.name))
                    for identifier, colour, values in self.parameter_comparisons)
        draw_comparison_sliders(control.comparison, readings, bounds, control.scale == "log",
                                self.parameter_foreground)

    def _parameter_bounds_changed(self, control):
        self._set_slider_from_parameter(control)
        self._draw_parameter_comparisons(control)

    def _set_slider_from_parameter(self, control):
        try:
            low, high = self._bounds(control)
        except ValueError:
            control.slider.state(["disabled"])
            return
        control.slider.state(["!disabled"])
        # A change in the slider's range can pin its thumb to an endpoint.
        # Set the display variable to avoid invoking the user-edit callback.
        control.position.set(value_to_slider(control.parameter.value, low, high,
                                             control.scale == "log"))

    def _slider_changed(self, name, position):
        control = self.controls[name]
        try:
            low, high = self._bounds(control)
        except ValueError:
            return
        value = slider_to_value(position, low, high, control.scale == "log")
        control.value.set(str(value))

    def _entry_changed(self, control):
        try:
            value = float(control.value.get())
        except ValueError:
            return
        if math.isfinite(value) and value != control.parameter.value:
            control.parameter.value = value
            self._set_slider_from_parameter(control)
            self.include_manual.set(True)
            self._clear_caches()

    def _manual_result(self):
        """Replay edited values while keeping the checkpoint's data selection/config."""
        checkpoint = self.active_checkpoint
        parameter_values = parameters.ModelParameters(self.working_parameters.get_config())
        if is_converted_checkpoint(checkpoint):
            if self.dataset is None:
                self.dataset = data.get_data_before_day()
            model_run = converted_checkpoint.replay(
                checkpoint, self.dataset, parameter_values)
            # The converted replay directly predicts the selected replica; it
            # intentionally does not call the optimisation objective.  Do not
            # use ``plotted_checkpoint`` here because it expects a recorded
            # objective call in order to index ``last_call()`` for a loss.
            return manual_converted_result(checkpoint, model_run)
        else:
            model_run = run(copy.deepcopy(checkpoint.run_config), parameter_values, log_prediction=True)
        result = plot_checkpoint.plotted_checkpoint(
            "manual", checkpoint.source, checkpoint.metadata, checkpoint.run_config, model_run,
            comparison_name="manual values")
        return result

    def _clear_caches(self, *, saved=False):
        """Discard composite results, and optionally persisted replay logs."""
        self._result_cache.clear()
        if saved:
            self._saved_result_cache.clear()
            self._saved_scores.clear()

    def _saved_result(self, checkpoint):
        """Replay a saved checkpoint once, then reuse its logged trajectories."""
        cached = self._saved_result_cache.get(checkpoint.source)
        if cached is not None:
            return cached
        if self.dataset is None:
            self.dataset = data.get_data_before_day()
        converted = is_converted_checkpoint(checkpoint)
        result = (
            plot_checkpoint.CheckpointPlot(
                checkpoint, converted_checkpoint.replay(checkpoint, self.dataset))
            if converted
            else plot_checkpoint.replay_saved_checkpoint(checkpoint, score_fit=True)
        )
        self._saved_result_cache[checkpoint.source] = result
        if not converted:
            self._saved_scores[checkpoint.source] = evaluation_metadata(result.model_run[1])
        return result

    def _result_cache_key(self):
        selected = self.selected_checkpoints()
        if not selected and self.active_checkpoint is not None:
            selected = [self.active_checkpoint]
        selected_key = tuple(checkpoint.source for checkpoint in selected)
        manual_values = ()
        if self.include_manual.get() and self.working_parameters is not None:
            manual_values = tuple(sorted(
                (parameter.name, repr(parameter.value)) for parameter in self.working_parameters))
        return selected_key, manual_values

    def _comparison_results(self):
        cache_key = self._result_cache_key()
        cached = self._result_cache.get(cache_key)
        if cached is not None:
            return cached
        selected = self.selected_checkpoints()
        if not selected and self.active_checkpoint is not None:
            selected = [self.active_checkpoint]
        results = [self._saved_result(checkpoint) for checkpoint in selected]
        self._update_checkpoint_scores()
        if self.include_manual.get() and self.active_checkpoint is not None:
            results.append(self._manual_result())
        self._result_cache[cache_key] = results
        return results

    def _build_figures(self):
        if self.dataset is None:
            self.dataset = data.get_data_before_day()
        results = self._comparison_results()
        if not results:
            raise ValueError("Select one or more checkpoints first.")
        names = plot_checkpoint.comparison_plot_names(results, split_fit=True)
        if names != self.plot_names:
            current = self.current_plot.get()
            self.plot_names = names
            self.plot_picker.configure(values=names)
            self.current_plot.set(current if current in names else names[0])
        return results

    def _figures_for_results(self, results):
        """Return plot keys for a fixed set of replay results without drawing."""
        if self.dataset is None:
            self.dataset = data.get_data_before_day()
        return plot_checkpoint.comparison_plot_names(results, split_fit=True)

    def _plot_option_controls(self, parent, legend, lower, upper, redraw):
        ttk.Checkbutton(parent, text="Legend", variable=legend,
                        command=redraw).pack(side="left")
        for label, variable in (("Y min", lower), ("Y max", upper)):
            ttk.Label(parent, text=label).pack(side="left", padx=(6, 2))
            entry = ttk.Entry(parent, textvariable=variable, width=9)
            entry.pack(side="left")
            entry.bind("<Return>", lambda _: redraw())
        ttk.Button(parent, text="Apply", command=redraw).pack(side="left", padx=4)

    def _apply_y_scale(self, figure, log_y=None):
        log_y = self.log_y.get() if log_y is None else log_y
        apply_plot_y_scale(figure, log_y)

    def _plot_selected(self, _event=None):
        """Use the native logarithmic scale when opening the CH4 fit view."""
        self.log_y.set(self.current_plot.get() == 'fit_CH4')
        self.refresh_main_plot()

    def _choose_figure(self, name=None, log_y=None):
        results = self._build_figures()
        name = self.current_plot.get() if name is None else name
        if name not in self.plot_names:
            name = self.plot_names[0]
        if self.dataset is None:
            self.dataset = data.get_data_before_day()
        figure, _ = plot_checkpoint.comparison_figure(results, self.dataset, name)
        self._apply_y_scale(figure, log_y)
        apply_plot_options(figure, self.show_legend.get(), self.y_min.get(), self.y_max.get())
        return figure, name

    def reset_plot(self):
        """Restore the initial CO2 fit view and its linear y-axis."""
        self.current_plot.set('fit_CO2')
        self.show_legend.set(True)
        self.y_min.set('')
        self.y_max.set('')
        self.log_y.set(False)
        self.refresh_main_plot()

    def refresh_main_plot(self):
        if self.active_checkpoint is None:
            return
        try:
            figure, name = self._choose_figure()
            if self._main_pane is not None:
                self._main_pane.destroy()
            self._main_pane = FigurePane(self.viewer, figure, f"Soil model — {name}")
        except Exception as error:
            traceback.print_exc()
            messagebox.showerror("Could not render plot", str(error))

    def detach_plot(self):
        if self.active_checkpoint is None:
            return
        try:
            # Replay once at detachment.  The separate window deliberately
            # retains these curves even if selection or sliders later change.
            frozen_results = self._comparison_results()
            frozen_names = self._figures_for_results(frozen_results)
            checkpoint = self.active_checkpoint
            identity = (f"sample {checkpoint.replica[0]}, replica {checkpoint.replica[1]}, "
                        f"{checkpoint.fit_mode}, {checkpoint.id}")
            if self.include_manual.get():
                identity += " + manual values"
            window = tk.Toplevel(self.root)
            window.geometry("900x700")
            window.title(f"Soil model comparison — {identity}")
            controls = ttk.Frame(window, padding=6)
            controls.pack(fill="x")
            ttk.Label(controls, text="Plot").pack(side="left")
            plot_name = tk.StringVar(value=self.current_plot.get())
            picker = ttk.Combobox(controls, state="readonly", textvariable=plot_name,
                                  values=frozen_names, width=38)
            picker.pack(side="left", padx=4)
            detached_log_y = tk.BooleanVar(value=self.log_y.get())
            ttk.Checkbutton(controls, text="Log y", variable=detached_log_y).pack(side="left")
            detached_legend = tk.BooleanVar(value=self.show_legend.get())
            detached_min = tk.StringVar(value=self.y_min.get())
            detached_max = tk.StringVar(value=self.y_max.get())
            option_controls = ttk.Frame(window, padding=6)
            option_controls.pack(fill="x")
            canvas_host = ttk.Frame(window)
            canvas_host.pack(fill="both", expand=True)
            state = {"pane": None}

            def redraw(*_):
                selected_name = plot_name.get()
                if selected_name not in frozen_names:
                    selected_name = frozen_names[0]
                    plot_name.set(selected_name)
                figure, _ = plot_checkpoint.comparison_figure(
                    frozen_results, self.dataset, selected_name)
                self._apply_y_scale(figure, detached_log_y.get())
                apply_plot_options(figure, detached_legend.get(),
                                   detached_min.get(), detached_max.get())
                figure.suptitle(f"{selected_name} | {identity}", fontsize=10)
                if state["pane"] is not None:
                    state["pane"].destroy()
                state["pane"] = FigurePane(canvas_host, figure)

            def selected_plot(*_):
                detached_log_y.set(plot_name.get() == 'fit_CH4')

            def safe_redraw(*_):
                try:
                    redraw()
                except ValueError as error:
                    messagebox.showerror("Invalid plot range", str(error), parent=window)

            self._plot_option_controls(option_controls, detached_legend,
                                       detached_min, detached_max, safe_redraw)
            picker.bind("<<ComboboxSelected>>", selected_plot)
            detached_log_y.trace_add("write", safe_redraw)
            redraw()
            self._detached.append((window, state))
            window.protocol("WM_DELETE_WINDOW", lambda: self._close_detached(window, state))
        except Exception as error:
            traceback.print_exc()
            messagebox.showerror("Could not open comparison", str(error))

    def _close_detached(self, window, state):
        if state["pane"] is not None:
            state["pane"].destroy()
        self._detached = [(other_window, other_state) for other_window, other_state in self._detached
                          if other_window is not window]
        window.destroy()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        'checkpoint_id', nargs='?',
        help='checkpoint path or unique full/partial CP ID to inspect without loading the full catalogue')
    parser.add_argument('--results-directory', default=report.RESULTS_DIRECTORY)
    selection.add_arguments(parser)
    arguments = parser.parse_args(argv)
    filters = selection.Filters.from_args(arguments)
    candidate_paths = None
    scoped = arguments.checkpoint_id or arguments.dry_run or any(
        getattr(arguments, field) is not None
        for field in (*selection.REPLICA_FILTERS, *selection.CHECKPOINT_FILTERS))
    if scoped:
        identifiers = (arguments.checkpoint_id,) if arguments.checkpoint_id else ()
        candidates = filters.select_checkpoints(arguments.results_directory, identifiers)
        if not selection.confirm(candidates, arguments, kind='checkpoint',
                                 label=selection.checkpoint_label):
            return
        candidate_paths = [checkpoint.source for checkpoint in candidates]
    root = tk.Tk()
    if candidate_paths is not None and len(candidate_paths) == 1:
        ModelInspector(root, checkpoint_id=candidate_paths[0])
    else:
        ModelInspector(root, candidate_paths=candidate_paths,
                       results_directory=arguments.results_directory)
    root.mainloop()


if __name__ == "__main__":
    main()
