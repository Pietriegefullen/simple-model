import copy
import io
import json
from contextlib import redirect_stdout
from pathlib import Path
import tempfile
import unittest

import numpy as np

import checkpoint
import fit_replicas
import hashing
from model_factory import build_model
from model_run import ModelRun
import optimizer
import parameters
from parameters import ModelParameters, Parameter
from test_hashing import checkpoint_with
from test_thermodynamics_logging import ObjectiveReplica
import user_input


class Replica(ObjectiveReplica):
    def __init__(self, toc_multiplier=1.):
        self.toc_multiplier = toc_multiplier
        self.incubation = {'days': np.array([0., 1., 2., 3.])}
        self.observed = np.array([1., 2., 3., 4.])

    def __getitem__(self, key):
        return self.incubation['days'] if key == 'days' else self.observed

    def CO2(self):
        return self['days'], self.observed

    CH4 = CO2


class TrajectoryModel:
    def __init__(self):
        self._parameters = ModelParameters({'fraction': Parameter('fraction', .8, (.5, .99))})
        self.run_log = ModelRun()

    def parameters(self):
        return self._parameters

    def predict(self, replica, t_eval, reference):
        self.run_log.reset(replica)
        fraction = self._parameters['fraction'].value * replica.toc_multiplier
        pool_values = 100. * (1. - (1. - fraction) * t_eval / 3.)
        for pool in ('TOC', 'Acetate'):
            self.run_log.log(pool, t_eval, pool_values)
        self.run_log.log('Fe3', t_eval, 200. - pool_values)
        for pool in ('CO2', 'CH4'):
            self.run_log.log(pool, t_eval, t_eval + 1.1)
        return self.run_log


class ObjectivePenaltyTest(unittest.TestCase):
    def setUp(self):
        self.model = TrajectoryModel()
        self.config = {
            'loss_weight': {'CO2': 1., 'CH4': 1.},
            'reduction': {'CO2': 'mse', 'CH4': 'mse'},
            'transform': {'CO2': [], 'CH4': []},
            'penalties': [{'type': hashing.TERMINAL_POOL_PENALTY, 'weight': 2.}],
        }

    def test_toc_penalty_is_one_sided_at_the_default_threshold(self):
        replica = Replica()
        penalty = optimizer.TerminalPoolFractionPenalty()
        for fraction, expected in ((.98, 0.), (.97, 0.), (.90, .07 ** 2)):
            with self.subTest(fraction=fraction):
                log = {'TOC': (np.array([0., 2., 3., 4.]),
                               np.array([100., 1., fraction * 100., 1.]))}
                self.assertAlmostEqual(penalty(replica, log), expected)

    def test_acetate_penalty_is_zero_through_the_terminal_threshold(self):
        penalty = optimizer.TerminalPoolMaximumFractionPenalty('Acetate', .25)
        for initial, final, expected in (
                (20., 4., 0.), (20., 5., 0.), (20., 8., .15 ** 2),
                (0., 0., 0.), (0., .2, .2 ** 2)):
            with self.subTest(initial=initial, final=final):
                log = {'Acetate': (np.array([0., 2., 3., 4.]),
                                   np.array([initial, 100., final, 100.]))}
                self.assertAlmostEqual(penalty(Replica(), log), expected)

    def test_fit_commands_configure_acetate_and_fe3_as_percentages_alongside_toc(self):
        options = ['--toc-penalty', '--acetate-maximum-percent', '25',
                   '--acetate-penalty-weight', '2', '--fe3-maximum-percent', '50']
        sample = user_input.parse_args_fit(['--single', *options])
        joint = fit_replicas.parse_args(['--shared', 'Hydrolysis_v_max', *options])
        self.assertEqual(sample.penalties, joint.penalties)
        config = hashing.normalize_objective_config({**self.config, 'penalties': sample.penalties})
        acetate = config['penalties'][1]
        self.assertEqual(acetate['pool'], 'Acetate')
        self.assertEqual(acetate['maximum_fraction'], .25)
        iron = config['penalties'][2]
        self.assertEqual(iron['pool'], 'Fe3')
        self.assertEqual(iron['maximum_fraction'], .5)
        self.assertEqual(iron['weight'], 1.)
        objective = optimizer.build_objective_function(self.model, Replica(), config, t_end=2.)

        objective([.8], transformed=False)

        np.testing.assert_array_equal(objective.t_eval(), [0., 1., 2., 3.])
        np.testing.assert_allclose(objective.last_penalty_values(),
                                   [(.97 - .8) ** 2, 2. * (.8 - .25) ** 2, (1.2 - .5) ** 2])
        updated = copy.deepcopy(config)
        updated['penalties'][1]['maximum_fraction'] = .30
        self.assertNotEqual(hashing.build_loss_id(config), hashing.build_loss_id(updated))

    def test_fe3_penalty_accepts_an_independent_weight(self):
        args = user_input.parse_args_fit(
            ['--single', '--fe3-maximum-percent', '0', '--fe3-penalty-weight', '4'])
        self.assertEqual(args.penalties, [{
            'type': hashing.TERMINAL_POOL_MAX_PENALTY,
            'pool': 'Fe3', 'maximum_fraction': 0., 'weight': 4.,
        }])

    def test_split_objective_adds_weighted_penalties_without_affecting_r2(self):
        replicas = [Replica(), Replica(.9)]
        self.config['penalties'].append({'type': hashing.TERMINAL_POOL_PENALTY,
                                         'minimum_fraction': .85, 'weight': 3.})
        objective = optimizer.build_objective_function(self.model, replicas, self.config, t_end=2.)
        baseline_config = {key: value for key, value in self.config.items() if key != 'penalties'}
        baseline = optimizer.build_objective_function(self.model, replicas, baseline_config, t_end=2.)

        np.testing.assert_array_equal(objective._left.t_eval(), [0., 1., 2., 3.])
        self.assertAlmostEqual(baseline([.8], transformed=False), .04)
        expected_terms = (2. * ((.97 - .8) ** 2 + (.97 - .72) ** 2),
                          3. * ((.85 - .8) ** 2 + (.85 - .72) ** 2))
        expected_penalty = sum(expected_terms)
        self.assertAlmostEqual(objective([.8], transformed=False), .04 + expected_penalty)
        np.testing.assert_allclose(objective.last_loss_breakdown(), [.04, expected_penalty])
        np.testing.assert_allclose(objective.last_penalty_values(), expected_terms)
        self.assertAlmostEqual(objective.last_R2(), baseline.last_R2())

    def test_v050_scores_toc_at_incubation_end_beyond_the_gas_fit_window(self):
        model = build_model('0.5.0', ['Hydrolysis'])
        for name, value in {
            'M_Ferm': 400., 'Hydrolysis_v_max': 100., 'Hydrolysis_Kmb': 1.,
        }.items():
            model.parameters()[name].constant(value)
        objective = optimizer.build_objective_function(model, Replica(), self.config, t_end=2.)
        score = objective(model.parameters(), transformed=False)

        times, toc = model.system_state_log['TOC']
        np.testing.assert_array_equal(times, [0., 1., 2., 3.])
        fit_loss, penalty_loss = objective.last_loss_breakdown()
        self.assertAlmostEqual(penalty_loss, 2. * max(0., .97 - toc[-1] / toc[0]) ** 2)
        self.assertGreater(penalty_loss, 0.)
        self.assertAlmostEqual(score, fit_loss + penalty_loss)

    def test_r2_early_stop_waits_until_the_toc_penalty_is_zero(self):
        objective = optimizer.build_objective_function(self.model, Replica(), self.config)
        stop = fit_replicas.StopWhenLocalR2Reached(.90)
        objective.add_callback(stop)

        objective([.8], transformed=False)
        self.assertGreater(objective.last_R2(), .90)
        with self.assertRaises(fit_replicas.LocalR2ThresholdReached):
            objective([.98], transformed=False)

    def test_empty_penalty_config_keeps_legacy_hashes(self):
        original = checkpoint_with()
        original_objective = original['run_config']['objective']
        empty = copy.deepcopy(original)
        empty['run_config']['objective']['penalties'] = []
        self.assertEqual(hashing.normalize_checkpoint_config(empty),
                         hashing.normalize_checkpoint_config(original))
        self.assertEqual(hashing.build_run_id(empty['run_config']),
                         hashing.build_run_id(original['run_config']))
        self.assertEqual(hashing.build_checkpoint_id(empty), hashing.build_checkpoint_id(original))
        self.assertEqual(hashing.build_loss_id(empty['run_config']['objective']),
                         hashing.build_loss_id(original_objective))
        self.assertNotEqual(hashing.build_loss_id({**original_objective, 'penalties': self.config['penalties']}),
                            hashing.build_loss_id(original_objective))

    def test_checkpoint_ranking_selects_candidates_from_the_requested_loss_id(self):
        baseline = checkpoint_with()
        penalized = copy.deepcopy(baseline)
        penalized['run_config']['objective']['penalties'] = self.config['penalties']
        with tempfile.TemporaryDirectory() as directory:
            for name, document in [('baseline', baseline), ('penalized', penalized)]:
                Path(directory, name).write_text(json.dumps(document))
            loss_id = hashing.build_loss_id(penalized['run_config']['objective'])
            candidates = parameters.get_candidates({'loss_id': loss_id}, source_directory=directory)
        self.assertEqual([Path(candidate[3]).name for candidate in candidates], ['penalized'])

    def test_fit_commands_share_penalty_options(self):
        expected = [{'type': hashing.TERMINAL_POOL_PENALTY,
                     'minimum_fraction': .95, 'weight': 2.}]
        options = ['--toc-penalty', '2', '--toc-minimum-fraction', '.95']
        self.assertEqual(user_input.parse_args_fit(['--single', *options]).penalties, expected)
        self.assertEqual(fit_replicas.parse_args(['--shared', 'Hydro_v_max', *options]).penalties,
                         expected)
        self.assertEqual(user_input.parse_args_fit(['--single', '--toc-penalty']).penalties[0]
                         ['minimum_fraction'], .97)

    def test_status_and_regular_and_cma_checkpoints_use_the_total_and_breakdown(self):
        config = checkpoint_with()['run_config']
        config['objective'] = self.config
        objective = optimizer.build_objective_function(self.model, Replica(), self.config)
        output = io.StringIO()
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(output):
            save = checkpoint.CheckpointCallback(config, target=directory)
            objective.add_callback(save)
            objective.add_callback(checkpoint.PrintCallback(config))
            cma = optimizer.CMAEvolutionStrategy()
            cma.configure({'workers': 2, 'seed': 23, 'popsize': 4, 'max_evaluations': 4})
            cma.set_worker_map(map)
            cma.set_restart_checkpoint(save)
            cma._minimize(objective, None)

            paths = [path for path in Path(directory).iterdir() if not path.name.startswith('.')]
            self.assertTrue(any('_restart-' in path.name for path in paths))
            self.assertTrue(any('_restart-' not in path.name for path in paths))
            for path in paths:
                document = json.loads(path.read_text())
                fraction = document['parameters']['fraction']
                expected_penalty = 2. * max(0., .97 - fraction) ** 2
                self.assertAlmostEqual(document['fit_loss'], .02)
                self.assertAlmostEqual(document['penalty_loss'], expected_penalty)
                np.testing.assert_allclose(document['penalty_values'], [expected_penalty])
                self.assertAlmostEqual(document['total_loss'], .02 + expected_penalty)
                loss_digits = f"{document['total_loss']:.6f}".replace('.', '').zfill(8)
                self.assertIn(f'_loss-{loss_digits}_', path.name)
                replay = optimizer.build_objective_function(
                    self.model, Replica(), document['run_config']['objective'])
                self.assertAlmostEqual(replay([fraction], transformed=False), document['total_loss'])
                self.assertAlmostEqual(document['fit_r2'], replay.last_R2())

        self.assertIn('total loss', output.getvalue())
        self.assertIn('penalty', output.getvalue())
