import os
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import checkpoint_report as plot_best
from model_factory import build_model, current_version
import parameters


def multi_checkpoint(loss, checkpoint_id, replicas):
    version = current_version()
    pathway_model = build_model(version, ['Hydro'], normalized=True)
    run_config = {
        'model': pathway_model.get_config(only_structure=True),
        'chosen': {
            'sample': 0,
            'validation_replica': 0,
            't_start': None,
            't_end': None,
            'fit_mode': 'multi',
            'pathways': ['Hydro'],
            'parameter_override': {},
            'normalized_parameters': True,
            'algorithm': 'differential_evolution',
        },
        'objective': {
            'loss_weight': {'CO2': 1., 'CH4': 1.},
            'reduction': {'CO2': 'mse', 'CH4': 'mse'},
            'transform': {'CO2': ['normalize'], 'CH4': ['log', 'normalize']},
        },
        'algo': {},
        'range': {},
        'multi_replica': {'shared': ['Hydro_v_max'], 'replicas': replicas},
    }
    records = [
        {
            'sample': replica[:-1],
            'replica_number': replica[-1],
            'replica': replica,
            'loss': .1,
            'r2': .9,
            'checkpoint': f'/inner/{replica}',
            'parameters': {'M_Hydro': .01},
        }
        for replica in replicas
    ]
    return plot_best.Checkpoint(
        parameters.ModelParameters({'Hydro_v_max': 1.}), loss, run_config,
        checkpoint_id, f'/outer/{checkpoint_id}', {'replicas': records})


class MultiCheckpointCollectionTest(unittest.TestCase):
    def test_distinct_joint_configurations_are_not_collapsed_to_placeholder_replica(self):
        first = multi_checkpoint(3., 'cp-FIRST', ['13514', '13515'])
        replacement = multi_checkpoint(2., 'cp-BETTER', ['13514', '13515'])
        second = multi_checkpoint(1., 'cp-SECOND', ['13694', '13695'])

        with mock.patch.object(plot_best, 'collect_all',
                               return_value=[first, replacement, second]):
            selected = plot_best.collect_best()

        self.assertEqual({checkpoint.id for checkpoint in selected},
                         {'cp-BETTER', 'cp-SECOND'})

    def test_filters_match_replicas_inside_joint_fit(self):
        checkpoint = multi_checkpoint(1., 'cp-TEST', ['13514', '13515'])

        selected = plot_best.filter_checkpoints(
            [checkpoint], samples=['1351'], replicas=['5'], fit_modes=['multi'])

        self.assertEqual(selected, [checkpoint])

    def test_directory_and_manifest_identify_the_exact_joint_fit(self):
        checkpoint = multi_checkpoint(1., 'cp-TEST', ['13514', '13515'])
        directory = plot_best.multi_plot_directory(checkpoint)
        self.assertIn('_multi_', os.path.basename(directory))
        self.assertIn(checkpoint.run_id, directory)
        self.assertIn(checkpoint.id, directory)

        with tempfile.TemporaryDirectory() as temporary_directory:
            manifest = plot_best.write_multi_fit_manifest(
                temporary_directory, checkpoint)
            with open(manifest) as handle:
                contents = handle.read()

        self.assertIn('cp-TEST', contents)
        self.assertIn('/inner/13514', contents)
        self.assertIn('FULL FIT CONFIGURATION', contents)

    def test_joint_plot_creates_figure_before_formatting_and_uses_output_root(self):
        checkpoint = multi_checkpoint(1., 'cp-TEST', ['13514'])
        replica = SimpleNamespace(sample=SimpleNamespace(sample_name='1351'),
                                  replica_number='4')
        figure = mock.Mock()
        with tempfile.TemporaryDirectory() as output, \
                mock.patch.object(plot_best, 'multi_replica_model_run',
                                  return_value=(replica, mock.sentinel.model_run)), \
                mock.patch.object(plot_best, 'plot_fit', return_value=(figure, {})), \
                mock.patch.object(plot_best, 'plot_enabled', return_value=True), \
                mock.patch.object(plot_best, 'sample_time_limits', return_value=(0, 1)), \
                mock.patch.object(plot_best, '_save_diagnostic_plots', return_value=[]), \
                mock.patch.object(plot_best.plt, 'close'):
            manifest, fit_path = plot_best.plot_multi_checkpoint(
                checkpoint, None, output_root=output)
            self.assertTrue(Path(manifest).is_file())
            self.assertTrue(Path(fit_path).is_relative_to(output))
            self.assertEqual(Path(fit_path).suffix, '.png')
            figure.savefig.assert_called_once_with(fit_path, dpi=300)

    def test_multi_plot_filename_starts_with_figure_and_replica(self):
        checkpoint = multi_checkpoint(1., 'cp-TEST', ['13514'])

        _, filename = plot_best.multi_plot_target(
            checkpoint, type('Replica', (), {
                'sample': type('Sample', (), {'sample_name': '1351'})(),
                'replica_number': '4',
            })())

        self.assertTrue(filename.startswith('00_1351-4_'))


if __name__ == '__main__':
    unittest.main()
