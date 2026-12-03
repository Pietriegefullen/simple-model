"""Compute fitted-parameter envelopes from selected saved checkpoints.

The selectors combine: a checkpoint must satisfy every supplied criterion.
Model IDs and excluded checkpoint IDs are case-insensitive substrings.  Site
and origin are resolved from the current dataset, so they can be used with
saved checkpoints that only record sample and replica numbers.

For example, write the envelope for the best ordinary checkpoint in each run
plus the best checkpoint retained for every CMA-ES restart in those runs::

    python faster/parameter_envelope.py --model-id UQ5A --site Samoylov \\
        --origin core --best-restart --exclude 46WF \\
        --output-directory bounds/samoylov_core
"""

from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path

import candidate_selection as selection
import parameter_bounds
from USER_VARIABLES import RESULTS_DIRECTORY

def select_checkpoints(checkpoints, **criteria):
    """Select checkpoint inputs using the common filters."""
    filters = selection.Filters(**{"loss_upper": 1e99, **criteria})
    return [checkpoint for checkpoint in checkpoints if filters.matches_checkpoint(checkpoint)]


def restart_index(checkpoint):
    """Return a CMA restart index, or ``None`` for an ordinary checkpoint."""
    restart = (getattr(checkpoint, 'metadata', None) or {}).get('cma_restart')
    if not isinstance(restart, dict):
        return None
    index = restart.get('index')
    return None if index is None else str(index)


def best_with_restarts(checkpoints):
    """Keep the best checkpoint per run and the best one per restart per run."""
    best = {}
    for checkpoint in checkpoints:
        ordinary_key = (checkpoint.run_id, None)
        current = best.get(ordinary_key)
        if current is None or checkpoint.loss < current.loss:
            best[ordinary_key] = checkpoint
        index = restart_index(checkpoint)
        if index is not None:
            restart_key = (checkpoint.run_id, index)
            current = best.get(restart_key)
            if current is None or checkpoint.loss < current.loss:
                best[restart_key] = checkpoint
    return sorted({checkpoint.source: checkpoint for checkpoint in best.values()}.values(),
                  key=lambda checkpoint: (checkpoint.model_id, checkpoint.run_id,
                                          checkpoint.loss, checkpoint.id))


def envelope_rows(checkpoints):
    """Return one minimum/maximum record for every finite fitted parameter."""
    values = defaultdict(list)
    for checkpoint in checkpoints:
        for name, value in checkpoint.parameters.get_values().items():
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                continue
            value = float(value)
            if math.isfinite(value):
                values[name].append((value, checkpoint))

    rows = []
    for name in sorted(values):
        entries = values[name]
        low, low_checkpoint = min(entries, key=lambda entry: entry[0])
        high, high_checkpoint = max(entries, key=lambda entry: entry[0])
        rows.append({
            'parameter': name,
            'low': low,
            'high': high,
            'value_count': len(entries),
            'low_checkpoint_id': low_checkpoint.id,
            'high_checkpoint_id': high_checkpoint.id,
        })
    return rows


def checkpoint_records(checkpoints):
    """Return concise provenance records for every checkpoint used in an envelope."""
    return [{
        'checkpoint_id': checkpoint.id,
        'model_id': checkpoint.model_id,
        'run_id': checkpoint.run_id,
        'source': checkpoint.source,
        'sample_replicas': [f'{sample}-{replica}'
                            for sample, replica in selection.checkpoint_replicas(checkpoint)],
    } for checkpoint in checkpoints]


def write_envelope(path, bounds_id, rows, checkpoints, args):
    """Write bounds and an auditable list of contributing checkpoints."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    document = {
        'bounds_id': bounds_id,
        'selection': {key: getattr(args, key, None) for key in (
            *selection.REPLICA_FILTERS, *selection.CHECKPOINT_FILTERS, 'best_restart')},
        'checkpoint_count': len(checkpoints),
        'checkpoint_ids': [checkpoint.id for checkpoint in checkpoints],
        'checkpoints': checkpoint_records(checkpoints),
        'parameters': rows,
    }
    with path.open('w') as handle:
        json.dump(document, handle, indent=2, sort_keys=True)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-directory', default=RESULTS_DIRECTORY,
                        help='Checkpoint root to scan (default: results/).')
    selection.add_arguments(parser)
    parser.set_defaults(loss_upper=1e99)
    parser.add_argument('--best-restart', action='store_true',
                        help=('Keep only the lowest-loss checkpoint for each run, plus '
                              'the lowest-loss checkpoint for each available CMA-ES restart.'))
    parser.add_argument('--output-directory', type=Path,
                        default=parameter_bounds.BOUNDS_DIRECTORY,
                        help='Directory for ID-named bounds files (default: bounds/).')
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    selected = selection.Filters.from_args(args).select_checkpoints(args.results_directory)
    if args.best_restart:
        selected = best_with_restarts(selected)
    if not selection.confirm(selected, args, kind='checkpoint',
                             label=selection.checkpoint_label):
        return
    rows = envelope_rows(selected)
    if not rows:
        raise ValueError('No finite parameter values found in the selected checkpoints.')
    output_directory = Path(args.output_directory)
    output_directory.mkdir(parents=True, exist_ok=True)
    bounds_id = parameter_bounds.new_bounds_id()
    output = parameter_bounds.bounds_path(bounds_id, output_directory)
    while output.exists():
        bounds_id = parameter_bounds.new_bounds_id()
        output = parameter_bounds.bounds_path(bounds_id, output_directory)
    write_envelope(output, bounds_id, rows, selected, args)
    print(f'Wrote {output}: {len(rows)} parameter envelope(s) from '
          f'{len(selected)} checkpoint(s).')
    print(f'Bounds ID: {bounds_id}')
    return rows


if __name__ == '__main__':
    main()
