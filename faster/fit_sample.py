import fnmatch
import os

import candidate_selection as selection
import data
import system
import optimizer
import parameters
import parameter_bounds
import checkpoint
import hashing
import numpy as np
import user_input
from checkpoint_io import load_checkpoint_document as _requested_checkpoint
from model_factory import (build_model, current_version,
                           envelope_converted_model_parameters,
                           hypothesis_model_parameters)


class ExistingFitGoodEnough(Exception):
    """A compatible saved fit already satisfies the requested R² threshold."""

    def __init__(self, r2):
        self.r2 = float(r2)
        super().__init__(f'Existing fit has R2 {self.r2:.3f}')


def checkpoint_compatibility_warnings(checkpoint_data, chosen, model_config):
    """Describe metadata differences that need explicit operator approval."""
    saved_run = checkpoint_data.get('run_config')
    if not isinstance(saved_run, dict):
        return ['checkpoint has no run configuration to verify']

    warnings = []
    saved_chosen = saved_run.get('chosen', {})
    for key, label in (
            ('sample', 'sample'),
            ('validation_replica', 'validation replica'),
            ('fit_mode', 'fit mode')):
        expected = chosen.get(key)
        actual = saved_chosen.get(key)
        if str(actual) != str(expected):
            warnings.append(f'{label}: checkpoint={actual!r}, requested={expected!r}')

    saved_model = saved_run.get('model')
    try:
        expected_model_id = hashing.build_model_id(model_config)
        actual_model_id = hashing.build_model_id(saved_model)
    except (AttributeError, KeyError, TypeError, ValueError):
        warnings.append('checkpoint has no valid model variant metadata')
    else:
        if actual_model_id != expected_model_id:
            warnings.append(
                f'model variant: checkpoint={actual_model_id}, '
                f'requested={expected_model_id}')
    return warnings


def checkpoint_range_errors(checkpoint_data, fit_parameters):
    """Return values that cannot be used in this fit's declared search range."""
    saved_parameters = parameters.ModelParameters(checkpoint_data['parameters'])
    errors = []
    for saved in saved_parameters:
        # A variant mismatch can contain parameters unused by the requested
        # model.  Compatibility confirmation covers that case; values for
        # parameters the model does use must still be in its own range.
        if saved not in fit_parameters:
            continue
        target = fit_parameters[saved.name]
        if not target.is_variable():
            continue
        if target.options is not None:
            in_range = saved.value in target.options
            range_text = repr(target.options)
        else:
            in_range = target.low <= saved.value <= target.high
            range_text = f'[{target.low:g}, {target.high:g}]'
        if not in_range:
            errors.append(
                f'{saved.name}={saved.value!r} is outside {range_text}')
    return errors


def fix_v_max_except(model_parameters, exceptions, value=None):
    """Fix every ``*v_max`` parameter except the named parameters.

    When supplied, ``value`` is assigned to each fixed parameter.
    """
    exceptions = set(exceptions or [])
    v_max_names = {
        parameter.name for parameter in model_parameters
        if parameter.name.endswith('v_max')}
    unknown = exceptions - v_max_names
    if unknown:
        raise ValueError(
            '--fix-v-max-except only accepts *v_max parameters; got '
            + ', '.join(sorted(unknown)))

    for parameter in model_parameters:
        if parameter.name.endswith('v_max') and parameter.name not in exceptions:
            parameter.constant(parameter.value if value is None else value)


def confirm_checkpoint_compatibility(path, warnings, input_function=None):
    """Require a deliberate acknowledgement for an incompatible restart."""
    if not warnings:
        return
    print(f'WARNING: checkpoint {path} is not compatible with this fit:')
    for warning in warnings:
        print(f'  - {warning}')
    if input_function is None:
        input_function = input
    try:
        confirmed = input_function('Use this checkpoint anyway? [y/N] ')
    except EOFError as error:
        raise RuntimeError('Checkpoint use was not confirmed.') from error
    if confirmed.strip().lower() not in {'y', 'yes'}:
        raise RuntimeError('Checkpoint use was not confirmed.')

# TODO: for samples with two replicas, split is equivalent to single
#       => store only single folder
#       => but plotting differs!

# TODO: when loading candidates for fit_sample.py 1351 6 --best 10, 
#       Hydro.use_thermodynamics is variable and should be bool?
#       => when computing run ID for checkpoint
#       CAUSE: model use_thermodynamics is seen as variable. should not!?
#       SUSPICION: are checkpoints loaded from incompatible model variants!!!!

# TODO: handle few usable sample points!!!
# TODO: rename checkpoints:
#       recompute model_id from config and rename files.
#       => always compute id from config, b/c hashing makes config canonical.

def run(run_config, initial_parameters, *, log_prediction=False, **kwargs):
    chosen = run_config['chosen']
    objective_config = run_config['objective']
    algo_config = {chosen['algorithm']: run_config['algo']}
    rng = {k:v for k, v in run_config['range'].items() if k in initial_parameters}
    init_config = {'range': parameters.ModelParameters(rng),
                   'parameters': initial_parameters}
    model_version = run_config['model']['version']
    pathway_model, objective, run_log = fit(chosen, objective_config, algo_config, init_config, 
                                         model_version = model_version,
                                          store_checkpoints = False,
                                          minimize = False,
                                          **kwargs)
    if log_prediction:
        # The fit itself uses the lean prediction path.  Replay it once with
        # diagnostics only for consumers that will plot those diagnostics.
        # Older/lean objective logs can retain only the observed gases.  Do
        # not use TOC as an implicit prerequisite for requesting a diagnostic
        # replay: the replica's requested days are the authoritative grid.
        # A complete set of pools is created by ``predict_with_logging``.
        replica = getattr(run_log, 'replica', None)
        if replica is not None:
            pool_time = np.asarray(replica['days'], dtype=float)
        else:
            pool_time = next(
                (np.asarray(run_log[pool][0], dtype=float)
                 for pool in system.SYSTEM if pool in run_log.keys()),
                None)
            if pool_time is None:
                raise RuntimeError(
                    'Cannot choose a diagnostic replay grid: the fit log has '
                    'neither a replica nor any pool trajectory.')
        # Pathway contributions are time integrals of reaction rates.  The
        # measurement grid is generally too sparse for an accurate quadrature,
        # so replay diagnostics at least once per day while retaining every
        # original (possibly fractional-day) observation time.
        finite_time = pool_time[np.isfinite(pool_time)]
        if finite_time.size:
            daily_time = np.arange(
                np.floor(finite_time.min()), np.ceil(finite_time.max()) + 1.)
            # A measured time such as 0.999999999999 and an added daily time
            # of 1.0 are distinct to ``unique`` but indistinguishable to the
            # objective's tolerance-based observation lookup.  Retain the
            # measured point and add only genuinely new daily grid points.
            daily_time = daily_time[
                ~np.any(np.isclose(daily_time[:, np.newaxis], finite_time), axis=1)]
            pool_time = np.sort(np.concatenate((pool_time, daily_time)))
        run_log = pathway_model.predict_with_logging(
            replica, t_eval=pool_time, reference = 'gdw', microbe_unit = 'mg')
    return pathway_model, objective, run_log

def fit(chosen, objective_config, algo_config, init_config, model_version,
        store_checkpoints = True,
        checkpoint_keep_only_n = 10,
        verbose_callback = False,
        minimize = True, 
        cp_target = None,
        checkpoint_source = None,
        overwrite_existing_checkpoints = False,
        ignore_existing_checkpoints = False,
        checkpoint_confirmation = None, 
        call_limit = None,
        skip_existing_r2 = None,
        fixed_arguments=(), score_fit=False):
    # get sample from dataset
    dataset = data.get_data_before_day()
    sample = dataset[chosen['sample']]
    split = sample.get_split(chosen['validation_replica'], 
                             chosen['fit_mode'])

    # build model and configure parameters
    if model_version is None:
        model_version = current_version()
    pathway_model = build_model(model_version, chosen['pathways'], chosen['normalized_parameters'])
    pathway_model.use_gas_limits = bool(chosen.get('gas_limits', False))
    if fixed_arguments:
        overrides = dict(chosen['parameter_override'])
        for group in fixed_arguments:
            overrides.update(user_input.parse_override(
                group, pathway_model.parameters().as_dict(), model_version=model_version))
        chosen = dict(chosen, parameter_override=overrides)

    requested_checkpoint_path = init_config.get('file')
    if requested_checkpoint_path is not None:
        requested_checkpoint = _requested_checkpoint(requested_checkpoint_path)
        range_errors = checkpoint_range_errors(
            requested_checkpoint, pathway_model.parameters())
        if range_errors:
            raise ValueError(
                'Requested checkpoint has values outside the fit parameter range:\n  '
                + '\n  '.join(range_errors))
        compatibility_warnings = checkpoint_compatibility_warnings(
            requested_checkpoint, chosen,
            pathway_model.get_config(only_structure = True))
        confirm_checkpoint_compatibility(
            requested_checkpoint_path, compatibility_warnings,
            input_function=checkpoint_confirmation)

    if 'best_N' in init_config and not init_config['best_N'] is None:
        model_id = hashing.build_model_id(pathway_model.get_config(only_structure = True))
        init_config['model'] = model_id
        init_config['loss_id'] = hashing.build_loss_id(objective_config)

    legacy_path = None
    loaded_parameters = parameters.load_parameters(
        init_config, source_directory=checkpoint_source)
    # ``load_parameters`` deliberately has no global default catalogue now:
    # populate this fit from the versioned model we just built, then overlay
    # any saved/selected values.
    initial_parameters = parameters.ModelParameters(pathway_model.parameters())
    if chosen.get('converted_envelope', False):
        initial_parameters.set(envelope_converted_model_parameters(
            model_version, chosen['normalized_parameters']))
    elif chosen.get('hypothesis', False):
        initial_parameters.set(hypothesis_model_parameters(
            model_version, chosen['normalized_parameters']))
    initial_parameters.set(loaded_parameters)
    if chosen.get('bounds') is not None:
        _, bounds_document = parameter_bounds.load_bounds(chosen['bounds'])
        parameter_bounds.apply_bounds(initial_parameters, bounds_document)

    if chosen.get('fix_v_max_except') is not None:
        fix_v_max_except(
            initial_parameters,
            chosen['fix_v_max_except'],
            chosen.get('fix_v_max_value'))

    # override model parameters
    for p_name, p_value in chosen['parameter_override'].items():
        matching_names = ([parameter.name for parameter in initial_parameters
                           if fnmatch.fnmatchcase(parameter.name, p_name)]
                          if '*' in p_name else [p_name])
        if not matching_names:
            raise ValueError(f'--p pattern {p_name!r} matches no model parameter.')
        for name in matching_names:
            initial_parameters[name].constant(p_value)

    pathway_model.parameters().set(initial_parameters)

    # select optimiser
    algo = optimizer.get(chosen['algorithm'])
    algo.configure(algo_config[chosen['algorithm']])
    
    total_objective = optimizer.build_objective_function(pathway_model,
                                                         split['fit'],
                                                         objective_config,
                                                         t_start=chosen.get('t_start'),
                                                         t_end=chosen.get('t_end'))

    # make replica-provided parameters nan
    for name in ['H2O', 'CH4', 'CO2', 'TOC', 'DOC']:
        if name in initial_parameters:
            del initial_parameters._parameters[name] 

    run_config = {'model': pathway_model.get_config(only_structure = True),
                 'chosen': chosen,
                 'objective': objective_config,
                 'algo': algo.get_config(),
                 'range': initial_parameters.get_config(only_range = True)
                 }
    if store_checkpoints and minimize:
        run_config['run_started_at'] = hashing.new_run_started_at()
    if not legacy_path is None:
        run_config.update({'legacy': legacy_path, 'legacy_file': legacy_file})
    
    existing_best = None
    existing_best_r2 = None
    if store_checkpoints:
        checkpoint_callback = checkpoint.CheckpointCallback(
            run_config, keep_only_n = checkpoint_keep_only_n,
            verbose = verbose_callback, target = cp_target,
            overwrite_existing = overwrite_existing_checkpoints,
            ignore_existing = (ignore_existing_checkpoints
                               and not overwrite_existing_checkpoints))
        existing_best = checkpoint_callback.load_best_existing_checkpoint()

        if existing_best is not None:
            checkpoint_file, checkpoint_data = existing_best
            # Retain the range requested for this fit, but start from values
            # in the best compatible checkpoint.  This matters for local
            # minimisers and makes the loaded checkpoint a real incumbent,
            # rather than merely a number used for retention.
            saved_parameters = parameters.ModelParameters(
                checkpoint_data['parameters'])
            for saved_parameter in saved_parameters:
                if saved_parameter in initial_parameters:
                    initial_parameters[saved_parameter.name].set(
                        saved_parameter.value)
            pathway_model.parameters().set(initial_parameters)
            # Recreate the saved candidate's run log without incrementing the
            # fit's call count or running its top-level callbacks.  The
            # resulting R² combines the replica-specific logs of split fits.
            total_objective._call(initial_parameters, transformed = False)
            existing_best_r2 = total_objective.last_R2()
            r2_text = 'n/a' if existing_best_r2 is None else f'{existing_best_r2:.2f}'
            # Command-line overrides define this fit and must take precedence
            # over the values saved by an earlier checkpoint.
            for p_name, p_value in chosen['parameter_override'].items():
                initial_parameters[p_name].constant(p_value)
            pathway_model.parameters().set(initial_parameters)
            print('Loaded existing best checkpoint '
                  f'{os.path.basename(checkpoint_file)} '
                  f'(loss {float(checkpoint_data["total_loss"]):.6g}, '
                  f'R2 {r2_text})')
            if (skip_existing_r2 is not None
                    and existing_best_r2 is not None
                    and existing_best_r2 > skip_existing_r2
                    and (not total_objective.has_penalties()
                         or total_objective.last_loss_breakdown()[1] == 0.)):
                raise ExistingFitGoodEnough(existing_best_r2)

        total_objective.add_callback(checkpoint_callback)
        if isinstance(algo, optimizer.CMAEvolutionStrategy):
            algo.set_restart_checkpoint(checkpoint_callback)
    total_objective.add_callback(checkpoint.PrintCallback(
        run_config,
        initial_best_loss=(None if existing_best is None
                           else float(existing_best[1]['total_loss'])),
        initial_best_r2=existing_best_r2))

    if not call_limit is None:
        total_objective.add_callback(checkpoint.Interrupt(call_limit))

    if not minimize:
        t_start = chosen.get('t_start')
        t_end = chosen.get('t_end')
        t_eval = None
        if t_start is None:
            t_start = 0
        if t_end is not None and not score_fit and not total_objective.has_penalties():
            t_eval = np.arange(t_start, t_end)
        total_objective(initial_parameters, transformed = False, t_eval = t_eval)
        print()

    else:    
        print(f'Run ID: {hashing.build_run_id(run_config)}')
        algo.minimize(total_objective, initial_parameters)
    
    run_log = total_objective.model().system_state_log

    return pathway_model, total_objective, run_log

def fit_candidate(args, replica, mode):
    algorithm_name = ('Powell' if args.local else
                      {'de': 'differential_evolution',
                       'cma-es': 'cma_es'}[args.algorithm])

    chosen = {
            'sample':                   int(replica.sample.sample_name),
            'validation_replica':       int(replica.replica_number),
            
            't_start':                  args.t_start,
            't_end':                    args.t_end,
            
            'fit_mode':                 mode,
            'pathways':                 ['Hydrolysis',
                                         'Fermentation',
                                         'Hydro',
                                         'Aceto',
                                         'Homo',
                                         'Fe3'],
            'parameter_override':       {},
            'fix_v_max_except':         args.fix_v_max_except,
            'fix_v_max_value':          args.fix_v_max_value,
            'converted_envelope':        args.converted_envelope,
            'hypothesis':                args.hypothesis,
            'bounds':                    args.bounds,
            'normalized_parameters':    True,
            'algorithm':                algorithm_name,
            'gas_limits':               args.gas_limits,
            }

    objective_config = {
            'loss_weight':              {'CO2': 1.,
                                         'CH4': 1.},
            'reduction':                {'CO2': 'mse',
                                         'CH4': 'mse'},
            'transform':                {'CO2': ['normalize'],
                                         'CH4': ['log', 'normalize']},
            }
    if getattr(args, 'penalties', None):
        objective_config['penalties'] = args.penalties
    
    algo_options = {}
    if algorithm_name in {'differential_evolution', 'cma_es'}:
        algo_options['workers'] = args.workers
        if args.popsize is not None:
            algo_options['popsize'] = args.popsize
        if args.max_evaluations is not None:
            algo_options['max_evaluations'] = args.max_evaluations
    if algorithm_name == 'cma_es':
        if args.cma_sigma is not None:
            algo_options['sigma0'] = args.cma_sigma
        algo_options['funtol'] = args.funtol
        algo_options['restarts'] = args.cma_restarts
        algo_options['restart_strategy'] = args.cma_restart_strategy
    algo_config = {algorithm_name: algo_options}
    
    if args.checkpoint is not None:
        # Keep the configured default ranges while taking every starting value
        # from the selected checkpoint.
        init_config = {'file': args.checkpoint, 'range': 'default'}
    else:
        default_parameters = (args.default or args.converted_envelope or args.hypothesis
                              or args.bounds is not None)
        if not default_parameters and not args.estimate and args.best is None:
            # A checkpoint used by --p supplies only the requested constants.
            # The implicit legacy start may pull fitted values from another version.
            default_parameters = any(user_input.checkpoint_override_selector(group) is not None
                                     for group in args.p or ())
        fresh_parameters = default_parameters or args.estimate
        init_config = {
                'default':                  default_parameters,
                'estimate':                 args.estimate,
                'best_N':                   None if fresh_parameters else args.best,
                'sample':                   None if fresh_parameters else chosen['sample'],
                'validation_replica':       None if fresh_parameters else chosen['validation_replica'],
                'model':                    None,
                'run_ID':                   None,
                'file':                     None,
        }
    
    for omitted_pathway in args.omit:
        chosen['pathways'].remove(omitted_pathway)
    
    fit(chosen, objective_config, algo_config, init_config, model_version = None,
        fixed_arguments=args.p,
        store_checkpoints = not args.dry,
        overwrite_existing_checkpoints = args.overwrite_checkpoints,
        # Catalogue-based starts and ``--estimate`` are fresh searches from declared
        # parameter catalogues.  Do not resume or rank against files already
        # stored for the same run configuration.
        ignore_existing_checkpoints = (args.default or args.converted_envelope or args.hypothesis
                                       or args.estimate))


def main(argv=None):
    args = user_input.parse_args_fit(argv)
    dataset = data.get_data_before_day()
    filters = selection.Filters.from_args(args, dataset=dataset)
    replicas = filters.select_replicas(dataset)
    if args.sample is not None:
        replicas = [replica for replica in replicas
                    if selection.replica_label(replica) == f'{args.sample}/{args.validation_replica}']
    candidates = [(replica, mode) for replica in replicas for mode in args.fit_modes
                  if mode != 'split' or len(replica.sample.replicas) > 1]
    if selection.confirm(candidates, args, kind='fit',
                         label=lambda job: f'{selection.replica_label(job[0])}  {job[1]}'):
        for replica, mode in candidates:
            fit_candidate(args, replica, mode)


if __name__ == '__main__':
    main()
