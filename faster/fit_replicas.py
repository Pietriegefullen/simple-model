"""Fit many replicas with shared and replica-local model parameters.

Each outer optimiser candidate fixes the requested shared
parameters.  It then creates one model per selected replica and fits every
remaining (local) parameter independently with an inner differential
evolution or CMA-ES search. The outer loss is the mean of the successful inner losses.

The script deliberately evaluates outer candidates serially.  This is needed
to retain the local best parameter vectors that belong to an outer candidate;
the existing multiprocessing DE interface only publishes aggregate losses.
"""

import argparse
import fnmatch
import math
import multiprocessing
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import checkpoint
import candidate_selection as selection
import data
import hashing
from model_factory import (build_model, current_version,
                           envelope_converted_model_parameters,
                           hypothesis_model_parameters)
import optimizer
import parameters
import parameter_bounds
import user_input


PATHWAYS = ['Hydrolysis', 'Fermentation', 'Hydro', 'Aceto', 'Homo', 'Fe3']
REPLICA_PROVIDED_PARAMETERS = frozenset({'H2O', 'TOC', 'DOC', 'CH4', 'CO2'})
LOCAL_R2_HIGHLIGHT_THRESHOLD = 0.8
HIGHLIGHT_STYLE = '\033[1;31m'  # bold red; matches fit_status.py
RESET_STYLE = '\033[0m'



def objective_config(penalties=()):
    """Return the objective definition used by ``fit_sample.py``."""
    config = {
        'loss_weight': {'CO2': 1.0, 'CH4': 1.0},
        'reduction': {'CO2': 'mse', 'CH4': 'mse'},
        'transform': {'CO2': ['normalize'], 'CH4': ['log', 'normalize']},
    }
    if penalties:
        config['penalties'] = penalties
    return hashing.normalize_objective_config(config)


def copy_parameters(source):
    """Copy parameters without retaining mutable ``Parameter`` instances."""
    return parameters.ModelParameters({
        parameter.name: parameter.get_config()
        for parameter in source
    })


ALGORITHM_CHOICES = {'de': 'differential_evolution', 'cma-es': 'cma_es'}


def algorithm_label(name):
    return {'differential_evolution': 'DE', 'cma_es': 'CMA-ES'}.get(name, name)


def format_local_r2(r2_value):
    """Format a final local-fit R², highlighting fits below the target."""
    if r2_value is None or not np.isfinite(r2_value):
        return 'n/a'
    text = f'{r2_value:.2f}'
    if r2_value < LOCAL_R2_HIGHLIGHT_THRESHOLD:
        return f'{HIGHLIGHT_STYLE}{text}{RESET_STYLE}'
    return text


def is_failed_inner_loss(loss):
    """Whether an inner result is a penalty rather than a usable fit."""
    return bool(not np.isfinite(loss) or loss >= optimizer.INVALID_OBJECTIVE_PENALTY)


def parameters_x0(saved, parameter_set):
    """Return ``saved`` values in the transformed coordinates of a new fit."""
    values = []
    for parameter in parameter_set.variables():
        if parameter.name not in saved:
            return None
        value = saved[parameter.name].value
        if (not np.isfinite(value) or value < parameter.lower()
                or value > parameter.upper()):
            return None
        values.append(parameter.transform(value))
    return np.asarray(values)


def checkpoint_x0(checkpoint_data, parameter_set):
    """Return a checkpoint candidate in DE's transformed coordinates.

    ``None`` means the checkpoint cannot safely seed this (possibly narrowed)
    search space.
    """
    return parameters_x0(parameters.ModelParameters(checkpoint_data['parameters']),
                         parameter_set)


def checkpoint_final_inner_candidate(checkpoints, objective):
    """Try to persist an evaluated inner result and describe the attempt.

    CMA-ES can resume a state whose evaluation budget is already exhausted.
    It restores its selected vector without making another objective call, but
    annotated inner checkpoints are written by objective callbacks.  Replay
    the best in-memory vector once in the parent process so the normal
    callback stores it.  The returned result is always a real, readable
    checkpoint; in-memory checkpoint substitutes are deliberately forbidden.
    """
    stored = checkpoints.load_best_existing_checkpoint()
    if stored is not None:
        return stored, 'a readable checkpoint was already present'

    try:
        best_args, best_kwargs, _ = objective.best_call()
    except (IndexError, AttributeError):
        # A resumed CMA-ES may have selected a vector without recording a
        # local parent-process call.  Its model already holds that vector.
        try:
            objective(objective.model().parameters(), transformed=False)
        except (LocalR2ThresholdReached, LocalLossThresholdReached):
            return (checkpoints.load_best_existing_checkpoint(),
                    'replayed the selected model parameters; a local stop guard fired')
        except Exception as error:
            return None, (
                'there was no parent-process best-call record; replaying the '
                f'selected model parameters failed with {type(error).__name__}: {error}')
        return (checkpoints.load_best_existing_checkpoint(),
                'there was no parent-process best-call record; replayed the '
                'selected model parameters')

    # Use the best evaluated vector rather than the model's current vector:
    # the latter may be the final member of a CMA population, not its best.
    try:
        objective(best_args, **best_kwargs)
    except (LocalR2ThresholdReached, LocalLossThresholdReached):
        # CheckpointCallback precedes the local-stop callbacks, so a normal
        # result file may have been written despite the deliberate stop.
        return (checkpoints.load_best_existing_checkpoint(),
                'replayed the best recorded candidate; a local stop guard fired')
    except Exception as error:
        return None, (
            'replaying the best recorded candidate failed with '
            f'{type(error).__name__}: {error}')
    return (checkpoints.load_best_existing_checkpoint(),
            'replayed the best recorded candidate')


def select_shared_default_parameters(reference, shared_names):
    """Keep the declared full fitting ranges for the selected shared names."""
    shared = copy_parameters(reference)
    for name in list(shared.as_dict()):
        if name not in shared_names:
            del shared.as_dict()[name]
    return shared


def build_parameter_template(version, pathways=None, normalized_parameters=True,
                             converted_envelope=False, hypothesis=False):
    """Build a model and apply every declared default fitting range.

    ``Model.build`` creates several initial-state pools as constants before
    the defaults are applied.  Fitting must instead start from the declared
    parameter catalogue, just as ``fit_sample`` does; otherwise valid local
    parameters such as biomass and initial Fe3 would silently stay constant.
    """
    # Accept the historic ``(pathways, normalized)`` shape while callers are
    # migrated.  New code always supplies a version so the defaults come from
    # the same model implementation as the checkpoint/run.
    if pathways is None or isinstance(pathways, bool):
        if isinstance(pathways, bool):
            normalized_parameters = pathways
        pathways = version
        version = current_version()
    pathway_model = build_model(version, pathways, normalized_parameters)
    if converted_envelope:
        pathway_model.parameters().set(envelope_converted_model_parameters(
            version, normalized_parameters))
    elif hypothesis:
        pathway_model.parameters().set(hypothesis_model_parameters(
            version, normalized_parameters))
    return pathway_model


def expand_parameter_names(requested, available, option='--shared'):
    """Expand exact names and shell-style globs against model parameters."""
    if not requested:
        raise ValueError(f'Specify at least one parameter with {option}.')
    available = list(available)
    expanded = []
    for pattern in requested:
        matches = ([pattern] if pattern in available else
                   [name for name in available if fnmatch.fnmatchcase(name, pattern)])
        if not matches:
            raise ValueError(f'{option} pattern {pattern!r} matches no model parameter.')
        expanded.extend(matches)
    return list(dict.fromkeys(expanded))


def select_default_fixed_parameters(reference, requested, shared_names=()):
    """Return matching default values, except for outer-shared parameters."""
    if not requested:
        return {}
    names = expand_parameter_names(
        requested, reference.as_dict(), option='--fix-default')
    shared_names = set(shared_names)
    return {name: reference[name].value for name in names if name not in shared_names}


def parse_fixed_parameters(requested, shared_names=(), available_names=None, *, model_version=None):
    """Parse ``--p`` pairs, allowing shared parameters to escape globs.

    A wildcard is normally a convenient way to set a family of constants.  If
    one of those names is selected by ``--shared``, it must remain an outer
    variable instead.  Directly naming a shared parameter with ``--p`` is
    still rejected by the caller because that is an unambiguous conflict.
    """
    shared_names = set(shared_names)
    fixed = user_input.parse_override(
        requested, available_names, model_version=model_version, exclude_globs=shared_names)
    return fixed, set(fixed) & shared_names


def replica_identifier(replica):
    return f'{replica.sample.sample_name}{replica.replica_number}'


def select_replicas(dataset, samples=None, replicas=None, sites=None, origins=None,
                    depth=None, split=None, random_count=None, seed=None, *, allow_empty=False):
    """Select replicas using sample metadata and unambiguous replica IDs.

    A replica filter accepts either a replica number (``4``) or a full ID
    (``13514``).  ``split`` is a sample/replica pair and is convenient when
    reproducing a particular old ``fit_sample`` split.
    """
    filters = selection.Filters(samples=samples, replicas=replicas, sites=sites,
                                origins=origins, depth=depth, dataset=dataset)
    selected = filters.select_replicas(dataset)
    if split is not None:
        selected = [replica for replica in selected
                    if selection.replica_label(replica) == f'{split[0]}/{split[1]}']

    if random_count is not None:
        if random_count > len(selected):
            raise ValueError(
                f'--random requested {random_count} replicas, but only {len(selected)} match.')
        generator = np.random.default_rng(seed)
        indices = sorted(generator.choice(len(selected), size=random_count, replace=False))
        selected = [selected[index] for index in indices]

    if not selected and not allow_empty:
        raise ValueError('No replicas match the requested filters.')
    return selected


def _checkpoint_matches_model(run_config, model_id):
    try:
        return hashing.build_model_id(run_config['model']) == model_id
    except (KeyError, TypeError, ValueError):
        return False


def single_replica_checkpoint_candidates(model_id, source_directory=None, *, loss_id=None):
    """Return compatible checkpoints produced by ``fit_sample --single``."""
    criteria = {} if loss_id is None else {'loss_id': loss_id}
    candidates = parameters.get_candidates(criteria, source_directory=source_directory)
    selected = []
    for candidate in candidates:
        _, _, run_config, _ = candidate
        chosen = run_config.get('chosen', {})
        if (str(chosen.get('fit_mode')) == 'single'
                and _checkpoint_matches_model(run_config, model_id)):
            selected.append(candidate)
    return selected


def checkpoint_r2(candidate, pathways, normalized_parameters, objective):
    """Re-evaluate a single-replica checkpoint to obtain its missing R²."""
    candidate_parameters, _, run_config, _ = candidate
    chosen = run_config['chosen']
    dataset = data.get_data_before_day()
    sample = dataset[str(chosen['sample'])]
    replica = sample[str(chosen['validation_replica'])]
    version = run_config['model']['version']
    pathway_model = build_model(version, pathways, normalized_parameters)
    pathway_model.use_gas_limits = bool(chosen.get('gas_limits', False))
    pathway_model.parameters().set(candidate_parameters)
    candidate_objective = optimizer.build_objective_function(
        pathway_model, [replica], objective)
    candidate_objective._call(candidate_parameters, transformed=False)
    return candidate_objective.last_R2()


def shared_bounds_from_checkpoints(shared_names, pathways=PATHWAYS,
                                   normalized_parameters=True,
                                   objective=None, r2_threshold=0.9,
                                   source_directory=None, 
                                   version = None):
    """Derive shared search ranges from qualifying single-replica fits.

    Checkpoints predate R² storage, so R² is recomputed using the current
    model and objective.  Bounds are the extrema of every qualifying value.
    """
    if objective is None:
        objective = objective_config()
    if version is None:
        version = current_version()
    reference_model = build_parameter_template(version, pathways, normalized_parameters)
    model_id = hashing.build_model_id(reference_model.get_config(only_structure=True))
    reference = reference_model.parameters()
    for name in shared_names:
        if name not in reference:
            raise ValueError(f'Unknown shared parameter {name!r}.')

    qualifying = []
    for candidate in single_replica_checkpoint_candidates(model_id, source_directory):
        try:
            r2_value = checkpoint_r2(candidate, pathways, normalized_parameters, objective)
        except Exception as error:
            print(f'Skipping checkpoint {candidate[3]}: could not evaluate R² ({error}).')
            continue
        if r2_value is not None and np.isfinite(r2_value) and r2_value > r2_threshold:
            qualifying.append((candidate, float(r2_value)))

    if not qualifying:
        raise ValueError(
            'No compatible single-replica checkpoints exceed '
            f'--r2-threshold {r2_threshold:g}.')

    shared = copy_parameters(reference)
    for name in list(shared.as_dict()):
        if name not in shared_names:
            del shared.as_dict()[name]

    for name in shared_names:
        values = [candidate[0][name].value for candidate, _ in qualifying
                  if name in candidate[0] and np.isfinite(candidate[0][name].value)]
        if len(values) != len(qualifying):
            raise ValueError(f'Qualifying checkpoints do not all contain {name!r}.')
        low, high = min(values), max(values)
        if np.isclose(low, high):
            raise ValueError(
                f'Checkpoint values for shared parameter {name!r} do not span a range.')
        parameter = shared[name]
        if parameter.options is not None:
            raise ValueError(f'Shared parameter {name!r} is categorical and cannot use DE.')
        parameter.variable(parameter.inverse_transform(
            (parameter.transform(low) + parameter.transform(high)) / 2), (low, high))
        # ``Parameter`` caches its normalization transform.  It must be
        # rebuilt after narrowing the physical range.
        parameter.transformer = None
    return shared, qualifying


def _local_candidates(replica, model_id, count, source_directory=None, *, loss_id=None):
    candidates = single_replica_checkpoint_candidates(model_id, source_directory, loss_id=loss_id)
    matching = [candidate for candidate in candidates if (
        str(candidate[2]['chosen'].get('sample')) == str(replica.sample.sample_name)
        and str(candidate[2]['chosen'].get('validation_replica')) == str(replica.replica_number))]
    matching.sort(key=lambda candidate: candidate[1])
    selected = matching[:count]
    if len(selected) < count:
        loss_description = '' if loss_id is None else f' for {loss_id}'
        raise ValueError(
            f'Replica {replica_identifier(replica)} has only {len(selected)} compatible '
            f'single-replica checkpoints{loss_description}; --local-best {count} was requested.')
    return selected


def local_initial_parameters(replica, template, shared_names, fixed_parameters,
                             model_id, best_count=None, source_directory=None, *, loss_id=None):
    """Build the per-replica inner search space."""
    local = copy_parameters(template)
    for name, value in fixed_parameters.items():
        local[name].constant(value)
    for name in shared_names:
        # The outer objective supplies the actual value immediately before
        # each inner optimisation.
        local[name].constant(local[name].value)

    if best_count is None:
        return local

    candidates = _local_candidates(replica, model_id, best_count, source_directory, loss_id=loss_id)
    local_names = [parameter.name for parameter in local.variables()]
    for name in local_names:
        values = [candidate[0][name].value for candidate in candidates
                  if name in candidate[0]]
        if len(values) != len(candidates):
            raise ValueError(
                f'Local checkpoint candidates for {replica_identifier(replica)} '
                f'do not all contain {name!r}.')
        low, high = min(values), max(values)
        if np.isclose(low, high):
            local[name].constant(low)
        else:
            local[name].variable(local[name].inverse_transform(
                (local[name].transform(low) + local[name].transform(high)) / 2),
                (low, high))
            local[name].transformer = None
    return local


def prepare_local_parameters(replicas, template, shared_names, fixed_parameters,
                             model_id, best_count=None, source_directory=None, *, loss_id=None):
    """Create and validate each replica's local search space once."""
    return {
        replica_identifier(replica): local_initial_parameters(
            replica, template, shared_names, fixed_parameters, model_id,
            best_count, source_directory, loss_id=loss_id)
        for replica in replicas
    }


def _parameter_display(parameter):
    if parameter.is_variable():
        return f'[{parameter.lower():.6g}, {parameter.upper():.6g}]'
    if parameter.options is not None:
        return '{' + ', '.join(map(str, sorted(parameter.options, key=str))) + '}'
    return str(parameter.value)


def print_setup_summary(replicas, pathways, omitted_pathways, shared_names,
                        shared_parameters, local_parameters, fixed_parameters,
                        objective, qualifying_checkpoints, local_best=None,
                        local_call_budget=3000, local_r2_threshold=None,
                        local_loss_threshold=None,
                        max_failed_inner_runs=5,
                        local_workers=1, resume=True,
                        outer_algorithm='differential_evolution',
                        local_algorithm='differential_evolution',
                        local_warm_start=True,
                        shared_bounds_source='declared model ranges',
                        default_fixed_names=()):
    """Print the exact model, data, parameter, and nested-objective setup."""
    outer_label = algorithm_label(outer_algorithm)
    local_label = algorithm_label(local_algorithm)
    print('\nJOINT REPLICA FIT SETUP')
    print('=' * 24)
    print('Replicas in fit (' + str(len(replicas)) + '): ' + ', '.join(
        replica_identifier(replica) for replica in replicas))
    print('Active pathways: ' + ', '.join(pathways))
    print('Omitted pathways: ' + (', '.join(omitted_pathways) if omitted_pathways else 'none'))
    print('Shared parameter bounds: ' + shared_bounds_source)
    if qualifying_checkpoints:
        print('Shared-bound checkpoints: ' + str(len(qualifying_checkpoints))
              + ' qualifying single-replica fits')
    print('Local initialization: ' + (
        f'best {local_best} compatible single-replica checkpoints per replica'
        if local_best else 'default model bounds'))
    print('Outer algorithm: ' + outer_label)
    print('Inner algorithm: ' + local_label)
    print(f'Inner call budget: {local_call_budget} per replica')
    print(f'Inner workers: {local_workers}')
    print('Checkpoint continuation: ' + ('enabled' if resume else 'disabled'))
    print('Inner warm start from per-replica incumbent: ' +
          ('enabled' if local_warm_start else 'disabled'))
    print('Inner early-stop R²: ' + (
        f'{local_r2_threshold:g}' if local_r2_threshold is not None else 'disabled'))
    print('Inner loss guard / outer-candidate rejection threshold: ' + (
        f'{local_loss_threshold:g}' if local_loss_threshold is not None else 'disabled'))
    print(f'Maximum failed inner runs before outer rejection: {max_failed_inner_runs}')
    default_fixed_names = set(default_fixed_names)
    explicit_fixed = {
        name: value for name, value in fixed_parameters.items()
        if name not in default_fixed_names
    }
    if explicit_fixed:
        print('Fixed parameters (--p): ' + ', '.join(
            f'{name}={value}' for name, value in sorted(explicit_fixed.items())))
    else:
        print('Fixed parameters (--p): none')
    if default_fixed_names:
        print('Fixed at model defaults (--fix-default): ' + ', '.join(
            sorted(default_fixed_names)))

    reference = next(iter(local_parameters.values()))
    rows = []
    counts = {'global': 0, 'local': 0, 'const': 0}
    for parameter in reference:
        name = parameter.name
        if name in shared_names:
            role = 'global (outer ' + outer_label + ')'
            detail = _parameter_display(shared_parameters[name])
            counts['global'] += 1
        elif name in fixed_parameters:
            role = 'constant'
            detail = str(fixed_parameters[name])
            counts['const'] += 1
        elif name in REPLICA_PROVIDED_PARAMETERS:
            role = 'constant (data)'
            detail = 'derived separately for each replica'
        elif parameter.is_variable():
            role = 'local (inner ' + local_label + ')'
            detail = ('replica-specific bounds from best checkpoints'
                      if local_best else _parameter_display(parameter))
            counts['local'] += 1
        else:
            # These are fixed by the selected model structure (currently the
            # thermodynamics switches and any parameter with no declared
            # fitting range), not by the shared/local fitting policy.
            role = 'constant (model fixed)'
            detail = _parameter_display(parameter)
        rows.append((name, role, detail))

    widths = [max(len(header), *(len(row[index]) for row in rows))
              for index, header in enumerate(('parameter', 'role', 'range / value'))]
    print('\nMODEL PARAMETERS')
    print('  '.join(header.ljust(widths[index]) for index, header in enumerate(
        ('parameter', 'role', 'range / value'))))
    print('  '.join('-' * width for width in widths))
    for row in rows:
        print('  '.join(value.ljust(widths[index]) for index, value in enumerate(row)))

    print(f'global: {counts["global"]} parameters')
    print(f'local:  {counts["local"]} parameters')
    print(f'const:  {counts["const"]} parameters')

    print('\nOBJECTIVE STRUCTURE')
    print('  Per replica r:')
    print('    L_r = MSE(normalize(CO2_model), normalize(CO2_data))')
    print('        + MSE(normalize(log(CH4_model)), normalize(log(CH4_data)))')
    for penalty in objective.get('penalties', ()):
        weight, pool = penalty['weight'], penalty['pool']
        if penalty['type'] == hashing.TERMINAL_POOL_MAX_PENALTY:
            percentage = 100 * penalty['maximum_fraction']
            print(f'        + {weight:g} × squared normalized excess of final {pool}'
                  f' above {percentage:g}% of initial')
        else:
            print(f'        + {weight:g} × max(0, '
                  f'{penalty["minimum_fraction"]:g} − final {pool} fraction)²')
    print('  Inner optimization: θ_local,r*(g) = argmin_θ_local,r L_r(g, θ_local,r)')
    print('  Outer optimization: L(g) = Σ_r L_r(g, θ_local,r*(g)) / number of successful inner fits')
    print('  Global parameters g are constant during every inner fit; each replica')
    print('  has its own model instance and independent local parameter vector.')
    print()


def confirm_continue_after_inner_interrupt(input_function=input):
    """Ask whether a Ctrl-C should stop the outer run or skip one replica."""
    try:
        answer = input_function(
            'Inner optimisation interrupted. Continue with the next replica? [Y/n] ')
    except EOFError:
        # Non-interactive jobs retain the documented default: continue.
        return True
    return answer.strip().casefold() in {'', 'y', 'yes'}


class LocalR2ThresholdReached(Exception):
    """A replica fit already meets its requested quality threshold."""


class LocalLossThresholdReached(Exception):
    """A replica evaluation exceeded its requested loss guardrail."""


class StopWhenLocalR2Reached(checkpoint.Callback):
    """Stop the current inner optimisation run at a target R²."""
    def __init__(self, threshold):
        super().__init__(None)
        self.threshold = threshold
        self.objective = None

    def set_objective(self, objective):
        self.objective = objective

    def __call__(self):
        r2_value = self.objective.last_R2()
        if (r2_value is not None and np.isfinite(r2_value)
                and r2_value >= self.threshold
                and (not getattr(self.objective, 'has_penalties', lambda: False)()
                     or self.objective.last_loss_breakdown()[1] == 0.)):
            raise LocalR2ThresholdReached()


class StopWhenLocalLossExceeds(checkpoint.Callback):
    """Stop an inner search immediately after a prohibitively large loss."""
    def __init__(self, threshold):
        super().__init__(None)
        self.threshold = threshold
        self.objective = None

    def set_objective(self, objective):
        self.objective = objective

    def __call__(self):
        loss = self.objective.last_call()[-1]
        if np.isfinite(loss) and loss > self.threshold:
            raise LocalLossThresholdReached()


class _SharedModel:
    """Small model facade required by the existing optimiser interface."""
    def __init__(self, shared_parameters):
        self._parameters = shared_parameters

    def parameters(self):
        return self._parameters

    def __str__(self):
        return 'Shared parameters\n' + str(self._parameters)


class SharedReplicaObjective(optimizer.Addable):
    """Outer objective that performs a local fit for each selected replica."""
    def __init__(self, replicas, shared_parameters, local_template, shared_names,
                 fixed_parameters, pathways, normalized_parameters, objective,
                 local_algorithm, local_algorithm_name='differential_evolution',
                 local_best=None, checkpoint_source=None,
                 prepared_local_parameters=None, local_r2_threshold=None,
                 local_loss_threshold=None, max_failed_inner_runs=5,
                 resume=True, local_warm_start=True, use_cython=False,
                 version = None, gas_limits=False, converted_envelope=False,
                 hypothesis=False):
        super().__init__()
        self._model = _SharedModel(shared_parameters)
        self.replicas = list(replicas)
        self.local_template = local_template
        self.shared_names = tuple(shared_names)
        self.fixed_parameters = dict(fixed_parameters)
        self.pathways = list(pathways)
        self.normalized_parameters = normalized_parameters
        self.objective_config = hashing.normalize_objective_config(objective)
        self.local_algorithm = dict(local_algorithm)
        self.local_algorithm_name = local_algorithm_name
        self.local_best = local_best
        self.checkpoint_source = checkpoint_source
        if version is None:
            version = current_version()
        self.model_version = version
        self.model_id = hashing.build_model_id(
            build_parameter_template(self.model_version, pathways, normalized_parameters,
                                     converted_envelope, hypothesis).get_config(
                                         only_structure=True))
        self._last_results = []
        self._last_weighted_mse = (None, None)
        self._last_loss_breakdown = (None, None)
        self._last_penalty_values = None
        self._aborted_by_loss_guard = False
        self.prepared_local_parameters = prepared_local_parameters
        self.local_r2_threshold = local_r2_threshold
        self.local_loss_threshold = local_loss_threshold
        self.max_failed_inner_runs = max_failed_inner_runs
        self.resume = resume
        self.local_warm_start = local_warm_start
        self.use_cython = use_cython
        self.gas_limits = bool(gas_limits)
        self._local_warm_starts = {}
        self._local_pool = None
        self._failed_inner_runs = 0

    def _parallel_resources(self):
        """Create one reusable worker pool for all inner fits."""
        workers = self.local_algorithm.get('workers', 1)
        if workers == 1:
            return None, None
        if self._local_pool is None:
            worker_text = ('all available CPU cores' if workers == -1
                           else f'{workers} worker processes')
            print(f'   Starting inner parallel pool ({worker_text})...', flush=True)
            self._local_pool = ProcessPoolExecutor(
                max_workers=None if workers == -1 else workers)
        return None, self._local_pool

    def close_parallel_resources(self):
        """Release the persistent resources even if outer DE raises."""
        if self._local_pool is not None:
            self._local_pool.shutdown()
            self._local_pool = None

    def reset_parallel_resources(self):
        """Discard stalled inner workers after a user interrupts one fit."""
        if self._local_pool is not None:
            self._local_pool.shutdown(wait=False, cancel_futures=True)
            self._local_pool = None

    def _inner_run_config(self, local_model, local_parameters, replica, shared):
        """Build an ordinary annotated-checkpoint configuration for one inner fit."""
        shared_values = {name: shared[name].value for name in self.shared_names}
        return {
            'run_started_at': hashing.new_run_started_at(),
            'model': local_model.get_config(only_structure=True),
            'chosen': {
                'sample': int(replica.sample.sample_name),
                'validation_replica': int(replica.replica_number),
                't_start': None,
                't_end': None,
                'fit_mode': 'single',
                'pathways': list(self.pathways),
                'parameter_override': {**self.fixed_parameters, **shared_values},
                'normalized_parameters': self.normalized_parameters,
                'algorithm': self.local_algorithm_name,
                'gas_limits': self.gas_limits,
            },
            'objective': self.objective_config,
            'algo': self.local_algorithm,
            'range': local_parameters.get_config(only_range=True),
            'multi_replica': {
                'role': 'inner',
                'outer_shared_values': shared_values,
                'replica': replica_identifier(replica),
                'r2_threshold': self.local_r2_threshold,
                'loss_threshold': self.local_loss_threshold,
                'rhs_backend': 'cython' if self.use_cython else 'python',
            },
        }

    def set_parameters(self, parameter_list, values, transformed=False):
        for parameter, value in zip(parameter_list, np.atleast_1d(values)):
            parameter.set(parameter.inverse_transform(value) if transformed else value)

    def _call(self, values, transformed=True):
        shared = self.model().parameters()
        self.set_parameters(shared.variables(), values, transformed=transformed)

        self._last_loss_breakdown = (None, None)
        self._last_penalty_values = None
        results = []
        loss_contributions = []
        loss_breakdowns = []
        penalty_values = []
        failed_inner_runs = 0
        residual_total = 0.0
        variance_total = 0.0
        metrics_available = True
        self._aborted_by_loss_guard = False
        self._failed_inner_runs = 0

        for replica in self.replicas:
            if self.prepared_local_parameters is None:
                local_parameters = local_initial_parameters(
                    replica, self.local_template, self.shared_names, self.fixed_parameters,
                    self.model_id, self.local_best, self.checkpoint_source,
                    loss_id=hashing.build_loss_id(self.objective_config))
            else:
                local_parameters = copy_parameters(
                    self.prepared_local_parameters[replica_identifier(replica)])
            for name in self.shared_names:
                local_parameters[name].constant(shared[name].value)

            local_model = build_model(self.model_version,
                                      self.pathways, self.normalized_parameters)
            local_model.use_gas_limits = self.gas_limits
            local_model.parameters().set(local_parameters)

            local_objective = optimizer.build_objective_function(
                local_model, [replica], self.objective_config)
            # Invalid local evaluations (most commonly integration timeouts)
            # are still penalised, but one warning per evaluation would erase
            # the live best-loss/R² progress line.  Show their aggregate on
            # that line instead.
            local_objective.set_penalty_warning_output(False)

            inner_run_config = self._inner_run_config(
                local_model, local_parameters, replica, shared)

            # Each run ID encodes its replica and fixed shared values.  Keep
            # its best local result in the normal annotated-checkpoint format
            # so the parent can recover it after parallel worker evaluation.
            inner_run_id = hashing.build_run_id(inner_run_config)
            inner_target = os.path.join(
                checkpoint.CP_ROOT, 'joint_inner', inner_run_id,
                replica_identifier(replica))
            inner_checkpoints = checkpoint.CheckpointCallback(
                inner_run_config, keep_only_n=1, target=inner_target,
                overwrite_existing=not self.resume)
            inner_penalties = None
            if self.local_algorithm.get('workers', 1) != 1:
                inner_penalties = checkpoint.PenaltyCounter(inner_target)
                inner_penalties.reset()
            inner_cma_state = checkpoint.CMAStateCheckpoint(inner_run_config,
                                                           target=inner_target)
            if not self.resume:
                inner_cma_state.clear()
            local_objective.add_callback(inner_checkpoints)
            if inner_penalties is not None:
                local_objective.set_penalty_counter(inner_penalties)

            # With a parallel pool, callbacks execute in isolated worker
            # copies of this objective.  Their apparent "best" values are
            # only best for one worker, not for the whole local population.
            # Keep live progress for serial fits; parallel fits print the
            # verified best checkpoint below in the parent process instead.
            show_live_local_progress = self.local_algorithm.get('workers', 1) == 1
            if show_live_local_progress:
                local_objective.add_callback(
                    checkpoint.PrintCallback(
                        None, header=' ' * 3 + str(replica),
                        show_penalty_count=True))
            if self.local_r2_threshold is not None:
                local_objective.add_callback(
                    StopWhenLocalR2Reached(self.local_r2_threshold))
            if self.local_loss_threshold is not None:
                local_objective.add_callback(
                    StopWhenLocalLossExceeds(self.local_loss_threshold))

            local_algorithm = dict(self.local_algorithm)
            seed = None
            if self.resume:
                existing_inner = inner_checkpoints.load_best_existing_checkpoint()
                if existing_inner is not None:
                    seed = checkpoint_x0(existing_inner[1], local_parameters)
            if seed is None and self.local_warm_start:
                seed = parameters_x0(
                    self._local_warm_starts.get(replica_identifier(replica), {}),
                    local_parameters)
            if seed is not None:
                local_algorithm['x0'] = seed

            local_optimizer = optimizer.get(self.local_algorithm_name)
            local_optimizer.configure(local_algorithm)
            if self.local_algorithm_name == 'cma_es':
                local_optimizer.set_restart_checkpoint(inner_checkpoints)
            if self.resume and self.local_algorithm_name == 'cma_es':
                local_optimizer.set_state_checkpoint(inner_cma_state)

            local_manager, local_pool = self._parallel_resources()
            if local_manager is not None:
                local_optimizer.set_process_manager(local_manager)
            if local_pool is not None:
                local_optimizer.set_worker_map(local_pool.map)

            # Keep the local best vector available in this process.  The
            # existing DE multiprocessing mode shares only aggregate scores.
            threshold_reached = False
            loss_threshold_reached = False
            interrupted = False
            try:
                local_optimizer.minimize(local_objective, local_parameters, verbose = False)

            except LocalR2ThresholdReached:
                threshold_reached = True

            except LocalLossThresholdReached:
                loss_threshold_reached = True

            except KeyboardInterrupt:
                interrupted = True
                # ``Pool.map`` may have queued stalled work.  It cannot be
                # safely reused after Ctrl-C, so terminate it before moving
                # to the next replica; it is recreated lazily on demand.
                self.reset_parallel_resources()
                if not confirm_continue_after_inner_interrupt():
                    raise

            stored_inner = inner_checkpoints.load_best_existing_checkpoint()
            checkpoint_recovery = 'a readable checkpoint was present after optimisation'
            if stored_inner is None and not interrupted:
                stored_inner, checkpoint_recovery = checkpoint_final_inner_candidate(
                    inner_checkpoints, local_objective)
            if stored_inner is None:
                # A missing durable checkpoint must not terminate the outer
                # run.  It is nevertheless never safe to use an in-memory
                # approximation as a result: reject this outer candidate with
                # the normal finite invalid-objective penalty instead.
                reason = ('the inner optimisation was interrupted before recovery'
                          if interrupted else checkpoint_recovery)
                availability = inner_checkpoints.checkpoint_availability()
                print(
                    f'   WARNING: Inner {algorithm_label(self.local_algorithm_name)} '
                    f'for replica {replica_identifier(replica)} has no readable '
                    f'evaluated candidate checkpoint. Reason: {reason}. '
                    f'Objective calls: {local_objective.evaluation_count()}. '
                    f'Checkpoint directory: {availability}. '
                    f'Rejecting this outer candidate with penalty '
                    f'{optimizer.INVALID_OBJECTIVE_PENALTY:g} and continuing.')
                checkpoint_path = None
                best_parameters = local_parameters
                best_loss = optimizer.INVALID_OBJECTIVE_PENALTY
                local_r2 = None
                mse_residual, mse_total = None, None
                fit_loss, penalty_loss = None, None
                local_penalties = None
            else:
                checkpoint_path, checkpoint_data = stored_inner
                best_parameters = parameters.ModelParameters(checkpoint_data['parameters'])
                best_loss = local_objective._call(best_parameters, transformed=False)
                local_r2 = local_objective.last_R2()
                mse_residual, mse_total = local_objective.last_weighted_mse()
                fit_loss, penalty_loss = local_objective.last_loss_breakdown()
                local_penalties = local_objective.last_penalty_values()
            failed_inner = is_failed_inner_loss(best_loss)
            if failed_inner:
                failed_inner_runs += 1
                metrics_available = False
            else:
                if self.local_warm_start:
                    self._local_warm_starts[replica_identifier(replica)] = copy_parameters(
                        best_parameters)
                if mse_residual is None or mse_total is None:
                    metrics_available = False
                else:
                    residual_total += mse_residual
                    variance_total += mse_total
                # Failed runs are deliberately excluded: a rare integration
                # timeout must not erase CMA-ES's ordering among otherwise
                # useful outer candidates.
                loss_contributions.append(best_loss)
                loss_breakdowns.append((fit_loss, penalty_loss))
                penalty_values.append(local_penalties)
            results.append({
                'replica': replica_identifier(replica),
                'sample': str(replica.sample.sample_name),
                'replica_number': str(replica.replica_number),
                'loss': float(best_loss),
                'fit_loss': fit_loss,
                'penalty_loss': penalty_loss,
                'penalty_values': (None if local_penalties is None
                                   else [float(value) for value in local_penalties]),
                'r2': (None if local_r2 is None or not np.isfinite(local_r2)
                       else float(local_r2)),
                'r2_threshold_reached': threshold_reached,
                'loss_threshold_reached': loss_threshold_reached,
                'interrupted': interrupted,
                'failed': failed_inner,
                'checkpoint': checkpoint_path,
                'parameters': {
                    parameter.name: parameter.value
                    for parameter in local_model.parameters()
                    if parameter.name not in self.shared_names
                },
            })
            if show_live_local_progress:
                print()
            r2_text = format_local_r2(local_r2)
            penalty_text = (f', invalid evaluations {local_objective.penalty_count()}/'
                            f'{local_objective.evaluation_count()}')
            print(f'   {replica}: local best loss: {best_loss:8.3g}, '
                  f'{checkpoint.format_loss_breakdown(local_objective)}'
                  f'best R2 = {r2_text}' + penalty_text)
            if failed_inner:
                print(f'   failed inner runs: {failed_inner_runs}/'
                      f'{self.max_failed_inner_runs} allowed; excluded from total loss')
            if loss_threshold_reached:
                # This candidate has explicitly failed the local loss guard.
                # Its partial sum cannot stand in for the omitted replicas:
                # that could make a failed candidate look artificially good.
                # Return the same finite rejection penalty used for invalid
                # model evaluations and let the outer optimiser advance.
                self._last_results = results
                self._last_weighted_mse = (None, None)
                self._aborted_by_loss_guard = True
                print('   local loss guard reached; rejecting this outer candidate')
                return optimizer.INVALID_OBJECTIVE_PENALTY
            if failed_inner_runs > self.max_failed_inner_runs:
                remaining = len(self.replicas) - len(results)
                self._last_results = results
                self._last_weighted_mse = (None, None)
                self._failed_inner_runs = failed_inner_runs
                print(
                    f'   FAILED INNER-RUN LIMIT EXCEEDED: {failed_inner_runs} '
                    f'> {self.max_failed_inner_runs}; skipping {remaining} '
                    f'remaining replica(s) and rejecting this outer candidate.')
                return optimizer.INVALID_OBJECTIVE_PENALTY

        self._last_results = results
        self._failed_inner_runs = failed_inner_runs
        self._last_weighted_mse = ((residual_total, variance_total)
                                   if metrics_available else (None, None))
        if not loss_contributions:
            print('   No successful inner runs; rejecting this outer candidate.')
            return optimizer.INVALID_OBJECTIVE_PENALTY
        if all(fit_loss is not None for fit_loss, _ in loss_breakdowns):
            self._last_loss_breakdown = tuple(np.mean(loss_breakdowns, axis=0))
        if all(values is not None for values in penalty_values):
            self._last_penalty_values = tuple(np.mean(penalty_values, axis=0))
        total_loss = np.mean(loss_contributions)
        return total_loss

    def has_penalties(self):
        return bool(self.objective_config.get('penalties'))

    def last_loss_breakdown(self):
        return self._last_loss_breakdown

    def last_penalty_values(self):
        return self._last_penalty_values

    def last_weighted_mse(self):
        return self._last_weighted_mse

    def last_R2(self):
        residual, total = self.last_weighted_mse()
        return None if residual is None or total == 0 else 1 - residual / total

    def checkpoint_metadata(self):
        return {'replicas': self._last_results,
                'aborted_by_local_loss_guard': self._aborted_by_loss_guard,
                'failed_inner_runs': self._failed_inner_runs,
                'max_failed_inner_runs': self.max_failed_inner_runs}


def fit(replicas, shared_parameters, shared_names, local_template,
        fixed_parameters=None, pathways=PATHWAYS, normalized_parameters=True,
        objective=None, outer_algorithm=None, local_algorithm=None,
        outer_algorithm_name='differential_evolution',
        local_algorithm_name='differential_evolution',
        local_best=None, checkpoint_source=None, store_checkpoints=True,
        checkpoint_target=None, prepared_local_parameters=None,
        local_r2_threshold=None, local_loss_threshold=None, resume=True,
        local_warm_start=True, max_failed_inner_runs=5, use_cython=False,
        gas_limits=False, converted_envelope=False, hypothesis=False):
    """Run the nested shared/local fit and return its outer objective."""
    model_version = current_version()
    if objective is None:
        objective = objective_config()
    objective = hashing.normalize_objective_config(objective)
    fixed_parameters = {} if fixed_parameters is None else fixed_parameters
    outer_algorithm = {} if outer_algorithm is None else dict(outer_algorithm)
    local_algorithm = {} if local_algorithm is None else dict(local_algorithm)
    if outer_algorithm.get('workers', 1) != 1:
        raise ValueError(
            'Nested shared fitting requires outer workers=1 so each '
            'candidate retains its replica results.')
    local_workers = local_algorithm.get('workers', 1)
    if (not isinstance(local_workers, (int, np.integer)) or local_workers == 0
            or local_workers < -1):
        raise ValueError('Inner optimizer workers must be 1, -1, or a positive integer.')
    outer_algorithm['workers'] = 1
    local_algorithm['workers'] = local_workers
    # A nested run can otherwise inherit SciPy's very large generation
    # default for every replica and every outer candidate.
    if local_algorithm.get('max_evaluations') is None:
        local_algorithm['max_evaluations'] = 3000
    if (not isinstance(max_failed_inner_runs, (int, np.integer))
            or max_failed_inner_runs < 0):
        raise ValueError('max_failed_inner_runs must be a non-negative integer.')

    model_id = hashing.build_model_id(
        build_parameter_template(model_version, pathways, normalized_parameters,
                                 converted_envelope, hypothesis).get_config(only_structure=True))
    if prepared_local_parameters is None:
        prepared_local_parameters = prepare_local_parameters(
            replicas, local_template, shared_names, fixed_parameters, model_id,
            local_best, checkpoint_source, loss_id=hashing.build_loss_id(objective))
    outer_objective = SharedReplicaObjective(
        replicas, shared_parameters, local_template, shared_names, fixed_parameters,
        pathways, normalized_parameters, objective, local_algorithm,
        local_algorithm_name=local_algorithm_name, local_best=local_best,
        checkpoint_source=checkpoint_source,
        prepared_local_parameters=prepared_local_parameters,
        local_r2_threshold=local_r2_threshold,
        local_loss_threshold=local_loss_threshold,
        max_failed_inner_runs=max_failed_inner_runs, resume=resume,
        local_warm_start=local_warm_start, use_cython=use_cython,
        version=model_version, gas_limits=gas_limits,
        converted_envelope=converted_envelope, hypothesis=hypothesis)
    run_config = {
        'run_started_at': hashing.new_run_started_at(),
        'model': build_parameter_template(model_version, pathways, normalized_parameters,
                                          converted_envelope, hypothesis).get_config(
            only_structure=True),
        # The legacy checkpoint directory naming convention requires these
        # fields.  The real selection is preserved in ``multi_replica``.
        'chosen': {'sample': 0, 'validation_replica': 0, 't_start': None,
                   't_end': None, 'fit_mode': 'multi', 'pathways': list(pathways),
                   'parameter_override': fixed_parameters,
                   'normalized_parameters': normalized_parameters,
                   'algorithm': outer_algorithm_name,
                   'gas_limits': bool(gas_limits)},
        'objective': objective,
        'algo': dict(outer_algorithm),
        'range': shared_parameters.get_config(only_range=True),
        'multi_replica': {'shared': list(shared_names),
                          'replicas': [replica_identifier(replica) for replica in replicas],
                          'local_initialization': ('best' if local_best else 'default'),
                          'local_best': local_best,
                          'local_algorithm': local_algorithm_name,
                          'local_algo': dict(local_algorithm),
                          'local_r2_threshold': local_r2_threshold,
                          'local_loss_threshold': local_loss_threshold,
                          'max_failed_inner_runs': max_failed_inner_runs,
                          'local_warm_start': local_warm_start,
                          'parameter_catalogue': ('converted-envelope' if converted_envelope
                                                  else 'hypothesis' if hypothesis else 'default'),
                          'gas_limits': bool(gas_limits),
                          'rhs_backend': 'cython' if use_cython else 'python'
                          },
    }
    outer_checkpoints = None
    outer_cma_state = None
    if store_checkpoints:
        if checkpoint_target is None:
            # The legacy directory key only includes one sample/replica.  A
            # joint fit needs the full run ID to avoid mixing distinct replica
            # selections or shared-parameter sets during continuation.
            checkpoint_target = os.path.join(
                checkpoint.CP_ROOT, 'joint_multi', hashing.build_run_id(run_config))
        outer_checkpoints = checkpoint.CheckpointCallback(
            run_config, target=checkpoint_target, overwrite_existing=not resume)
        outer_cma_state = checkpoint.CMAStateCheckpoint(
            run_config, target=checkpoint_target)
        if not resume:
            outer_cma_state.clear()
        outer_objective.add_callback(outer_checkpoints)
        if resume:
            existing_outer = outer_checkpoints.load_best_existing_checkpoint()
            if existing_outer is None:
                # One-time compatibility path for joint fits saved before the
                # dedicated ``joint_multi`` directory existed.  Never use a
                # merely nearby legacy checkpoint: it must have the exact
                # full run identity, including its replica selection.
                legacy_checkpoints = checkpoint.CheckpointCallback(run_config)
                legacy_outer = legacy_checkpoints.load_best_existing_checkpoint()
                if (legacy_outer is not None
                        and hashing.build_run_id(legacy_outer[1]['run_config'])
                        == hashing.build_run_id(run_config)):
                    existing_outer = legacy_outer
            if existing_outer is not None:
                seed = checkpoint_x0(existing_outer[1], shared_parameters)
                if seed is not None:
                    outer_algorithm['x0'] = seed
                    print('Resuming from existing joint checkpoint '
                          + os.path.basename(existing_outer[0]))
    outer_objective.add_callback(checkpoint.PrintCallback(run_config, carriage_return = False, header = '\nTotal: ', footer = '\n\n'))

    outer_optimizer = optimizer.get(outer_algorithm_name)
    outer_optimizer.configure(outer_algorithm)
    if outer_algorithm_name == 'cma_es' and outer_checkpoints is not None:
        outer_optimizer.set_restart_checkpoint(outer_checkpoints)
    if resume and outer_algorithm_name == 'cma_es' and outer_cma_state is not None:
        outer_optimizer.set_state_checkpoint(outer_cma_state)
    try:
        # Inner replica fits have their own derived identities.  Report only
        # the enclosing joint-fit identity, once, before its optimisation.
        print(f'Run ID: {hashing.build_run_id(run_config)}')
        outer_optimizer.minimize(outer_objective, shared_parameters)
    finally:
        outer_objective.close_parallel_resources()
    return outer_objective


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog='fit_replicas',
        description='Jointly fit replicas with independently selectable outer and inner DE/CMA-ES searches.')
    user_input.add_penalty_arguments(parser)
    parser.add_argument('--shared', nargs='+', required=True,
                        help='Shared parameter names or globs, e.g. Hydro_v_max M_*.')
    parameter_source = parser.add_mutually_exclusive_group()
    parameter_source.add_argument('--default', action='store_true',
                                  help='Use the default model parameter catalogue (default).')
    parameter_source.add_argument('--converted-envelope', action='store_true',
                                  help='Use the converted-envelope model parameter catalogue.')
    parameter_source.add_argument('--hypothesis', action='store_true',
                                  help='Use the hypothesis model parameter catalogue.')
    parameter_source.add_argument('--bounds', metavar='ID',
                                  help='Use bounds stored by parameter_envelope.py (full or partial ID).')
    parser.add_argument('--p', nargs='+', action='append', dest='fixed_arguments',
                        help='Fix NAME VALUE pairs, or use PATTERN [PATTERN ...] CHECKPOINT.')
    parser.add_argument('--fix-default', nargs='+', metavar='PARAMETER',
                        help=('Fix matching parameter names or globs at their model defaults; '
                              'parameters selected by --shared remain free.'))
    parser.add_argument('--omit', choices=PATHWAYS, nargs='+', default=[],
                        help='Pathways to omit from the model.')
    selection.add_arguments(parser, checkpoints=False, fit_modes=('multi',))
    parser.add_argument('--split', nargs=2, metavar=('SAMPLE', 'REPLICA'),
                        help='Select one sample/replica pair.')
    parser.add_argument('--random', type=int, metavar='N',
                        help='Uniformly select N replicas after applying filters.')
    parser.add_argument('--seed', type=int, help='Random seed for --random and either optimiser.')
    parser.add_argument('--r2-threshold', type=float, default=0.9,
                        help='Checkpoint-bound filter: require recomputed R² above this (default: 0.9).')
    parser.add_argument('--shared-checkpoint-bounds', action='store_true',
                        help=('Restrict shared ranges to extrema of qualifying '
                              'single-fit checkpoints; default uses full declared model ranges.'))
    local_initialization = parser.add_mutually_exclusive_group()
    local_initialization.add_argument('--local-default', action='store_true',
                                      help='Use default bounds for every local parameter (default).')
    local_initialization.add_argument('--local-best', type=int, metavar='N',
                                      help='Derive each replica local bounds from its best N single-fit checkpoints.')
    parser.add_argument('--checkpoint-source',
                        help='Directory containing existing single-fit checkpoints.')
    parser.add_argument('--outer-max-evaluations', type=int,
                        help='Stop the outer search after this many completed evaluations.')
    parser.add_argument('--outer-algorithm', choices=ALGORITHM_CHOICES,
                        default='de', help='Outer search algorithm (default: de).')
    parser.add_argument('--local-algorithm', choices=ALGORITHM_CHOICES,
                        default='de', help='Per-replica search algorithm (default: de).')
    parser.add_argument('--outer-popsize', type=int,
                        help='Population size for outer DE or CMA-ES.')
    parser.add_argument('--local-popsize', type=int,
                        help='Population size for each local DE or CMA-ES fit.')
    parser.add_argument('--outer-cma-sigma', type=float,
                        help='Initial CMA-ES step size in unit-bound coordinates (default: 0.30).')
    parser.add_argument('--local-cma-sigma', type=float,
                        help='Initial local CMA-ES step size in unit-bound coordinates (default: 0.30).')
    parser.add_argument('--outer-funtol', type=float, default=1e-4,
                        help='Outer CMA-ES function-value convergence tolerance (default: 1e-4).')
    parser.add_argument('--local-funtol', type=float, default=1e-4,
                        help='Local CMA-ES function-value convergence tolerance (default: 1e-4).')
    parser.add_argument('--outer-cma-restarts', type=int, default=0,
                        help='Number of CMA-ES restarts after its first outer run (default: 0).')
    parser.add_argument('--local-cma-restarts', type=int, default=0,
                        help='Number of CMA-ES restarts after each first local run (default: 0).')
    parser.add_argument('--outer-cma-restart-strategy', choices=('ipop', 'bipop'), default='ipop',
                        help='Outer CMA-ES restart schedule (default: ipop).')
    parser.add_argument('--local-cma-restart-strategy', choices=('ipop', 'bipop'), default='ipop',
                        help='Per-replica CMA-ES restart schedule (default: ipop).')
    parser.add_argument('--local-call-budget', '--local-max-evaluations',
                        dest='local_max_evaluations', type=int, default=3000,
                        help=('Maximum completed inner-optimiser evaluations for each '
                              'individual replica (default: 3000).'))
    parser.add_argument('--local-r2-threshold', type=float,
                        help=('Stop an individual replica inner-optimizer fit once its '
                              'R² reaches this value, e.g. 0.7.'))
    parser.add_argument('--local-loss-threshold', type=float,
                        help=('Abort an individual inner fit and reject its entire '
                              'outer candidate after an evaluated loss exceeds this value.'))
    parser.add_argument('--max-failed-inner-runs', type=int, default=5,
                        help=('Exclude penalty-loss inner fits from the outer loss, but '
                              'reject the outer candidate after more than this many '
                              'failures (default: 5).'))
    parser.add_argument('--local-workers', type=int, default=1,
                        help=('Worker processes for each inner optimizer; use -1 for '
                              'all available cores (default: 1).'))
    parser.set_defaults(local_warm_start=True)
    parser.add_argument('--no-local-warm-start', dest='local_warm_start',
                        action='store_false',
                        help='Do not seed a replica fit from its best earlier inner result.')
    parser.set_defaults(resume=True)
    parser.add_argument('--resume', dest='resume', action='store_true',
                        help=('Continue compatible CMA-ES outer and inner searches from their '
                              'saved optimiser state; other searches use saved best candidates (default).'))
    parser.add_argument('--no-resume', dest='resume', action='store_false',
                        help='Do not use saved optimiser-state or best-candidate checkpoints.')
    parser.add_argument('--dry', action='store_true',
                        help='Select inputs and derive bounds, but do not run or save a fit.')
    parser.add_argument('--gas-limits', action='store_true',
                        help=('stop integrations when CO2 or CH4 exceeds a '
                              'replica-specific runaway limit; disabled by default'))
    args = parser.parse_args(argv)
    args.penalties = user_input.parse_penalty_arguments(args, parser)
    if {mode.casefold() for mode in selection.alternatives(args.fit_modes)} - {'multi'}:
        parser.error('--fit-mode must be multi for a joint fit.')
    if args.random is not None and args.random <= 0:
        parser.error('--random must be positive.')
    if args.local_best is not None and args.local_best <= 0:
        parser.error('--local-best must be positive.')
    if not -math.inf < args.r2_threshold <= 1:
        parser.error('--r2-threshold must be at most 1.')
    for name in ('outer_max_evaluations', 'local_max_evaluations'):
        value = getattr(args, name)
        if value is not None and value <= 0:
            parser.error(f'--{name.replace("_", "-")} must be positive.')
    if (args.local_r2_threshold is not None
            and not -math.inf < args.local_r2_threshold <= 1):
        parser.error('--local-r2-threshold must be at most 1.')
    if (args.local_loss_threshold is not None
            and (not np.isfinite(args.local_loss_threshold)
                 or args.local_loss_threshold < 0)):
        parser.error('--local-loss-threshold must be finite and non-negative.')
    if args.max_failed_inner_runs < 0:
        parser.error('--max-failed-inner-runs must be non-negative.')
    if args.local_workers == 0 or args.local_workers < -1:
        parser.error('--local-workers must be 1, -1, or a positive integer.')
    for name in ('outer_popsize', 'local_popsize'):
        value = getattr(args, name)
        if value is not None and value <= 0:
            parser.error('--' + name.replace('_', '-') + ' must be positive.')
    for name in ('outer_cma_sigma', 'local_cma_sigma'):
        value = getattr(args, name)
        if value is not None and (not np.isfinite(value) or value <= 0):
            parser.error('--' + name.replace('_', '-') + ' must be finite and positive.')
    for name in ('outer_funtol', 'local_funtol'):
        value = getattr(args, name)
        if not np.isfinite(value) or value <= 0:
            parser.error('--' + name.replace('_', '-') + ' must be finite and positive.')
    for name in ('outer_cma_restarts', 'local_cma_restarts'):
        if getattr(args, name) < 0:
            parser.error('--' + name.replace('_', '-') + ' cannot be negative.')
    return args


def run(args):
    version = current_version()
    objective = objective_config(getattr(args, 'penalties', ()))
    dataset = data.get_data_before_day()
    replicas = select_replicas(
        dataset, args.samples, args.replicas, args.sites, args.origins, args.depth,
        args.split, args.random, args.seed, allow_empty=True)
    if args.dry_run or not replicas:
        selection.confirm(replicas, args, kind='replica', label=selection.replica_label)
        return
    pathways = [pathway for pathway in PATHWAYS if pathway not in args.omit]
    if not pathways:
        raise ValueError('At least one pathway must remain after --omit.')
    reference = build_parameter_template(
        version, pathways, True, args.converted_envelope, args.hypothesis).parameters()
    if args.bounds is not None:
        _, bounds_document = parameter_bounds.load_bounds(args.bounds)
        parameter_bounds.apply_bounds(reference, bounds_document)

    shared_names = expand_parameter_names(args.shared, reference.as_dict())
    args.fixed = {}
    for group in args.fixed_arguments or ():
        fixed, overlap = parse_fixed_parameters(
            group, shared_names, reference.as_dict(), model_version=version)
        if overlap:
            raise ValueError('--shared and --p cannot both name ' + ', '.join(sorted(overlap)))
        args.fixed.update(fixed)
    unavailable = set(shared_names) & REPLICA_PROVIDED_PARAMETERS
    if unavailable:
        raise ValueError('Replica-provided parameters cannot be shared: '
                         + ', '.join(sorted(unavailable)))
    unknown_fixed = set(args.fixed) - set(reference.as_dict())
    if unknown_fixed:
        raise ValueError('Unknown --p parameter(s): ' + ', '.join(sorted(unknown_fixed)))
    default_fixed = select_default_fixed_parameters(
        reference, args.fix_default, shared_names)
    # An explicit --p value intentionally takes precedence over a default
    # selected by --fix-default.
    default_fixed_names = [name for name in default_fixed if name not in args.fixed]
    fixed_parameters = {**default_fixed, **args.fixed}
    if args.shared_checkpoint_bounds:
        shared_parameters, qualifying = shared_bounds_from_checkpoints(
            shared_names, pathways=pathways, objective=objective,
            r2_threshold=args.r2_threshold,
            source_directory=args.checkpoint_source, 
            version = version)
        shared_bounds_source = (
            f'qualifying checkpoint extrema (R² > {args.r2_threshold:g})')
    else:
        shared_parameters = select_shared_default_parameters(reference, shared_names)
        qualifying = []
        shared_bounds_source = 'full declared model ranges (default)'
    template = build_parameter_template(
        version, pathways, True, args.converted_envelope, args.hypothesis).parameters()
    if args.bounds is not None:
        parameter_bounds.apply_bounds(template, bounds_document)
    model_id = hashing.build_model_id(
        build_parameter_template(
            version, pathways, True, args.converted_envelope, args.hypothesis).get_config(
                only_structure=True))
    prepared_local_parameters = prepare_local_parameters(
        replicas, template, shared_names, fixed_parameters, model_id,
        args.local_best, args.checkpoint_source, loss_id=hashing.build_loss_id(objective))
    outer_algorithm_name = ALGORITHM_CHOICES[args.outer_algorithm]
    local_algorithm_name = ALGORITHM_CHOICES[args.local_algorithm]
    print_setup_summary(
        replicas, pathways, args.omit, shared_names, shared_parameters,
        prepared_local_parameters, fixed_parameters, objective, qualifying,
        args.local_best, args.local_max_evaluations, args.local_r2_threshold,
        args.local_loss_threshold, args.max_failed_inner_runs,
        args.local_workers, args.resume,
        outer_algorithm_name, local_algorithm_name,
        args.local_warm_start, shared_bounds_source, default_fixed_names)
    if args.dry:
        return replicas, shared_parameters, qualifying
    if not selection.confirm(replicas, args, kind='replica', label=selection.replica_label):
        return None

    outer_algorithm = {'workers': 1, 'seed': args.seed}
    local_algorithm = {'workers': args.local_workers, 'seed': args.seed}
    if args.outer_popsize is not None:
        outer_algorithm['popsize'] = args.outer_popsize
    if args.local_popsize is not None:
        local_algorithm['popsize'] = args.local_popsize
    if outer_algorithm_name == 'cma_es':
        if args.outer_cma_sigma is not None:
            outer_algorithm['sigma0'] = args.outer_cma_sigma
        outer_algorithm['restarts'] = args.outer_cma_restarts
        outer_algorithm['funtol'] = args.outer_funtol
        outer_algorithm['restart_strategy'] = args.outer_cma_restart_strategy
    if local_algorithm_name == 'cma_es':
        if args.local_cma_sigma is not None:
            local_algorithm['sigma0'] = args.local_cma_sigma
        local_algorithm['restarts'] = args.local_cma_restarts
        local_algorithm['funtol'] = args.local_funtol
        local_algorithm['restart_strategy'] = args.local_cma_restart_strategy
    if args.outer_max_evaluations is not None:
        outer_algorithm['max_evaluations'] = args.outer_max_evaluations
    local_algorithm['max_evaluations'] = args.local_max_evaluations
    return fit(
        replicas, shared_parameters, shared_names, template, fixed_parameters,
        pathways=pathways, objective=objective, outer_algorithm=outer_algorithm,
        local_algorithm=local_algorithm, local_best=args.local_best,
        checkpoint_source=args.checkpoint_source, store_checkpoints=True,
        prepared_local_parameters=prepared_local_parameters,
        local_r2_threshold=args.local_r2_threshold,
        local_loss_threshold=args.local_loss_threshold, resume=args.resume,
        max_failed_inner_runs=args.max_failed_inner_runs,
        outer_algorithm_name=outer_algorithm_name,
        local_algorithm_name=local_algorithm_name,
        local_warm_start=args.local_warm_start,
        gas_limits=args.gas_limits,
        converted_envelope=args.converted_envelope,
        hypothesis=args.hypothesis)


if __name__ == '__main__':
    run(parse_args())
