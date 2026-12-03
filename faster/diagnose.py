"""Replay checkpoints and print the available logged quantities and CO2."""

import argparse

import candidate_selection as selection
from checkpoint_io import replay_inputs
from fit_sample import run
from USER_VARIABLES import RESULTS_DIRECTORY


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkpoints', nargs='*', metavar='CHECKPOINT')
    parser.add_argument('--results-directory', default=RESULTS_DIRECTORY)
    selection.add_arguments(parser)
    args = parser.parse_args(argv)
    filters = selection.Filters.from_args(args, fit_modes=args.fit_modes or ('single', 'split'))
    checkpoints = filters.select_checkpoints(args.results_directory, args.checkpoints)
    if selection.confirm(checkpoints, args, kind='checkpoint', label=selection.checkpoint_label):
        for checkpoint in checkpoints:
            _, run_config, parameters, _ = replay_inputs(checkpoint.source)
            _, _, run_log = run(run_config, parameters, log_prediction=True)
            print(checkpoint.id)
            print(', '.join(run_log.keys()))
            print(run_log['CO2'])


if __name__ == '__main__':
    main()
