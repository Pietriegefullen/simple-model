import unittest
import json
import tempfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

from matplotlib.figure import Figure

import checkpoint_report
import model_inspector


class CheckpointFilenameMetadataTest(unittest.TestCase):
    def test_best_per_run_includes_legacy_and_canonical_restart_minima(self):
        payload = {
            'parameters': {}, 'total_loss': .25,
            'run_config': {
                'model': {'version': '0.4'},
                'chosen': {'sample': '1351', 'validation_replica': '4',
                           'fit_mode': 'single'},
                'objective': {},
            },
        }
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'cp-ORDINARY').write_text(json.dumps(payload))
            legacy = root / 'cma_restart_minima'
            legacy.mkdir()
            payload.update(total_loss=.1, cma_restart={'index': 0, 'kind': 'large'})
            (legacy / 'restart-000-large.json').write_text(json.dumps(payload))
            payload.update(total_loss=.2, cma_restart={'index': 1, 'kind': 'small'})
            (root / 'cp-RESTART_restart-001-small').write_text(json.dumps(payload))
            # Unrelated JSON reports must still be excluded.
            (root / 'report.json').write_text('not checkpoint data')

            checkpoints, failures = checkpoint_report.collect_all_with_failures(
                directory, verbose=False)

        self.assertEqual(failures, [])
        self.assertEqual(len(checkpoints), 3)
        best = model_inspector.filter_checkpoints(checkpoints, {}, best_per_run=True)
        self.assertEqual(len(best), 1)
        self.assertEqual(best[0].loss, .1)
        self.assertEqual(best[0].metadata['cma_restart']['index'], 0)
        self.assertTrue(best[0].id.startswith('cp-'))

    def test_extracts_catalogue_metadata_from_canonical_filename(self):
        metadata = checkpoint_report.checkpoint_filename_metadata(
            '/results/loss-ABCD_model-EFGH_1351_4_split_loss-1_run-IJK_cp-LMN')

        self.assertEqual(metadata, {
            'loss_id': 'loss-ABCD',
            'model_id': 'model-EFGH',
            'run_id': 'run-IJK',
            'checkpoint_id': 'cp-LMN',
            'sample': '1351',
            'replica': '4',
            'fit_mode': 'split',
        })

    def test_catalogue_reads_each_checkpoint_file_once(self):
        payload = {
            'parameters': {},
            'total_loss': .25,
            'run_config': {
                'model': {'version': '0.4'},
                'chosen': {'sample': '1351', 'validation_replica': '4',
                           'fit_mode': 'single'},
                'objective': {},
            },
        }
        with tempfile.TemporaryDirectory() as directory:
            Path(directory, 'loss-X_model-Y_1351_4_single_run-Z_cp-Q').touch()
            with patch.object(checkpoint_report.parameters, 'load_file',
                              return_value=payload) as load_file, \
                 patch.object(checkpoint_report.parameters, 'load_parameter_file',
                              side_effect=AssertionError('must not parse twice')):
                checkpoints = checkpoint_report.collect_all(directory, verbose=False)

        self.assertEqual(len(checkpoints), 1)
        load_file.assert_called_once()

    def test_collect_with_failures_keeps_an_unreadable_checkpoint(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory, 'loss-X_model-Y_1351_4_single_run-Z_cp-BAD')
            source.write_text('not checkpoint data')

            checkpoints, failures = checkpoint_report.collect_all_with_failures(
                directory, verbose=False)

        self.assertEqual(checkpoints, [])
        self.assertEqual(len(failures), 1)
        self.assertEqual(failures[0].checkpoint_id, 'cp-BAD')
        self.assertEqual(failures[0].source, str(source))

    def test_collect_directories_reads_all_checkpoints_in_requested_run(self):
        payload = {
            'parameters': {}, 'total_loss': .25,
            'run_config': {
                'model': {'version': '0.4'},
                'chosen': {'sample': '1351', 'validation_replica': '4',
                           'fit_mode': 'single'},
                'objective': {},
            },
        }
        with tempfile.TemporaryDirectory() as directory:
            selected = Path(directory, 'run-selected')
            other = Path(directory, 'run-other')
            selected.mkdir()
            other.mkdir()
            for identifier in ('ONE', 'TWO'):
                Path(selected, f'loss-X_model-Y_1351_4_single_run-Z_cp-{identifier}').write_text(
                    json.dumps(payload))
            Path(other, 'loss-X_model-Y_1351_4_single_run-Z_cp-THREE').write_text(
                json.dumps(payload))

            checkpoints, failures = checkpoint_report.collect_directories_with_failures(
                [selected], verbose=False)

        self.assertEqual(failures, [])
        self.assertEqual({checkpoint.id for checkpoint in checkpoints}, {'cp-ONE', 'cp-TWO'})


class InspectorFilterTest(unittest.TestCase):
    class Checkpoint:
        def __init__(self, sample, loss=1.):
            self.loss = loss
            self.id = 'cp-from-file'
            self.run_config = {'model': {'version': '0.4'}}
            self.replica = (sample, '4')
            self.fit_mode = 'single'

        @property
        def model_id(self):
            raise AssertionError('Model ID must not be read for a sample filter.')

        @property
        def run_id(self):
            raise AssertionError('Run ID must not be read for a sample filter.')

        @property
        def loss_id(self):
            raise AssertionError('Loss ID must not be read for a sample filter.')

    def test_sample_filter_does_not_evaluate_unrequested_ids(self):
        first = self.Checkpoint('1351', loss=.1)
        second = self.Checkpoint('1352', loss=.2)

        matched = model_inspector.filter_checkpoints(
            [first, second],
            {'sample': '1351', 'model_id': '', 'run_id': '', 'loss_id': '',
             'replica': '', 'fit_mode': '', 'model_version': '',
             'checkpoint_id': ''})

        self.assertEqual(matched, [first])

    def test_loss_id_filter_accepts_partial_ids_and_combines_with_sample(self):
        run_config = {
            'model': {'version': '0.5.0'},
            'chosen': {'sample': '1351', 'validation_replica': '4', 'fit_mode': 'single'},
            'objective': {},
        }
        legacy = checkpoint_report.Checkpoint(None, .5, run_config, 'cp-LEGACY')
        first = checkpoint_report.Checkpoint(
            None, .2, run_config, 'cp-ONE', filename_metadata={'loss_id': 'loss-ABCD-EFGH'})
        second = checkpoint_report.Checkpoint(
            None, .1, run_config, 'cp-TWO',
            filename_metadata={'loss_id': 'loss-ABCD-EFGH', 'sample': '1352', 'replica': '4'})

        self.assertEqual(model_inspector.filter_checkpoints(
            [legacy, first, second], {'sample': '1351', 'loss_id': f'efgh | {legacy.loss_id}'}),
            [legacy, first])

    def test_loss_id_is_visible_in_compact_and_filtered_rows(self):
        checkpoint = SimpleNamespace(
            id='cp-ONE', loss=.25, loss_id='loss-ABCD-EFGH',
            model_id='model-X', run_id='run-Y', replica=('1351', '4'),
            fit_mode='single', run_config={'model': {'version': '0.5.0'},
                                           'chosen': {'pathways': []}})

        for options in ({'details': False}, {'hidden': {'loss_id'}}):
            with self.subTest(options=options):
                label = model_inspector.checkpoint_label(checkpoint, **options)
                self.assertIn('loss-ABCD-EFGH', label)
                self.assertIn('loss 0.25', label)

    def test_new_matching_checkpoints_are_shown_before_older_results(self):
        older = self.Checkpoint('1351')
        older.source = 'older.json'
        newer = self.Checkpoint('1351')
        newer.source = 'newer.json'

        ordered = model_inspector.prioritise_new_checkpoints(
            [older, newer], {'newer.json'})

        self.assertEqual(ordered, [newer, older])

    def test_filter_accepts_or_alternatives_with_optional_spaces(self):
        checkpoints = [self.Checkpoint(sample) for sample in ('1354', '1352', '1351')]
        for requested in ('1354|1352', '1354 | 1352', '|1354||1352|'):
            with self.subTest(requested=requested):
                self.assertEqual(model_inspector.filter_checkpoints(
                    checkpoints, {'sample': requested}), checkpoints[:2])

    def test_or_filters_still_require_each_active_field_to_match(self):
        checkpoints = [self.Checkpoint(sample) for sample in ('1354', '1352', '1351')]
        checkpoints[1].fit_mode = 'split'
        self.assertEqual(model_inspector.filter_checkpoints(
            checkpoints, {'sample': '1354 | 1352', 'fit_mode': 'SPLIT | multi'}),
            [checkpoints[1]])

    def test_sample_filter_accepts_a_glob_with_a_numeric_bound(self):
        checkpoints = [self.Checkpoint(sample) for sample in ('1358', '1359', '1360', '2360')]
        self.assertEqual(model_inspector.filter_checkpoints(
            checkpoints, {'sample': '13*>=1359'}), checkpoints[1:3])

    def test_empty_or_filter_does_not_access_unused_ids(self):
        checkpoint = self.Checkpoint('1354')
        self.assertEqual(model_inspector.filter_checkpoints(
            [checkpoint], {'run_id': ' | '}), [checkpoint])

    def test_broken_checkpoint_remains_visible_despite_filters(self):
        failed = model_inspector.FailedCheckpoint(
            '/results/cp-BAD', 'cp-BAD', 'invalid JSON',
            {'sample': '1351', 'replica': '4', 'fit_mode': 'single'})

        matched = model_inspector.filter_checkpoints(
            [failed], {'sample': 'other', 'model_id': '', 'run_id': '',
                       'replica': '', 'fit_mode': '', 'model_version': '',
                       'checkpoint_id': ''})

        self.assertEqual(matched, [failed])
        self.assertIn('[ERROR] cp-BAD: invalid JSON',
                      model_inspector.checkpoint_label(failed))
        self.assertIn('Error: invalid JSON', model_inspector.checkpoint_details(failed))

    def test_catalogue_sorting_supports_ids_losses_and_keeps_failures_last(self):
        def checkpoint(identifier, loss, run_id):
            return SimpleNamespace(
                id=identifier, loss=loss, run_id=run_id, model_id='model-X',
                replica=('1351', '4'), fit_mode='single', metadata=None,
                run_config={'model': {'version': '0.4'},
                            'chosen': {'pathways': [], 'normalized_parameters': True}},
            )

        first = checkpoint('cp-B', .2, 'run-A')
        second = checkpoint('cp-A', .1, 'run-B')
        failed = model_inspector.FailedCheckpoint('/results/cp-BAD', 'cp-BAD', 'bad', {})

        self.assertEqual(
            model_inspector.sort_checkpoints([first, second, failed], 'checkpoint_id'),
            [second, first, failed])
        self.assertEqual(
            model_inspector.sort_checkpoints([first, second, failed], 'loss', descending=True),
            [first, second, failed])
        self.assertEqual(
            model_inspector.sort_checkpoints([first, second], 'run_id'),
            [first, second])

    def test_saved_replay_is_reused_across_comparison_selections(self):
        inspector = object.__new__(model_inspector.ModelInspector)
        inspector._saved_result_cache = {}
        inspector._saved_scores = {}
        inspector.dataset = object()
        checkpoint = SimpleNamespace(source='/results/cp-ONE', metadata=None)
        objective = Mock(last_loss_breakdown=lambda: (.25, .02),
                         last_penalty_values=lambda: (.02,), last_R2=lambda: .8,
                         checkpoint_metadata=lambda: {})
        result = model_inspector.plot_checkpoint.CheckpointPlot(
            checkpoint, (None, objective, None))

        with patch.object(model_inspector.plot_checkpoint, 'replay_saved_checkpoint',
                          return_value=result) as replay:
            self.assertIs(inspector._saved_result(checkpoint), result)
            self.assertIs(inspector._saved_result(checkpoint), result)

        replay.assert_called_once_with(checkpoint, score_fit=True)
        self.assertEqual(inspector._saved_scores[checkpoint.source], {
            'fit_loss': .25, 'penalty_loss': .02, 'penalty_values': [.02], 'fit_r2': .8,
        })


class InspectorScoresTest(unittest.TestCase):
    def test_lists_a_single_penalty_even_when_its_value_is_zero(self):
        checkpoint = checkpoint_report.checkpoint_from_document('cp-SCORES', {
            'parameters': {}, 'total_loss': .25, 'penalty_loss': 0., 'penalty_values': [0.],
            'run_config': {'objective': {'penalties': [
                {'type': model_inspector.TERMINAL_POOL_MAX_PENALTY,
                 'pool': 'Fe3', 'maximum_fraction': .5, 'weight': 2.}]}},
        })

        self.assertIn('1. Fe3 ≤ 50%  0 (weight 2)',
                      model_inspector.checkpoint_score_text(checkpoint))

    def test_older_checkpoint_uses_archived_total_for_its_only_penalty(self):
        checkpoint = checkpoint_report.checkpoint_from_document('cp-SCORES', {
            'parameters': {}, 'total_loss': .25, 'penalty_loss': .03,
            'run_config': {'objective': {'penalties': [
                {'type': model_inspector.TERMINAL_POOL_PENALTY}]}},
        })

        scores = model_inspector.checkpoint_score_text(checkpoint, {'penalty_values': [.04]})

        self.assertIn('1. TOC ≥ 97%  0.03', scores)

    def test_displays_saved_total_and_fills_missing_breakdown_from_replay(self):
        config = {'type': model_inspector.TERMINAL_POOL_PENALTY}
        document = {
            'parameters': {}, 'total_loss': .25, 'penalty_loss': .03,
            'run_config': {'objective': {'penalties': [
                config, {'type': model_inspector.TERMINAL_POOL_MAX_PENALTY,
                         'maximum_fraction': .25}]}},
        }
        checkpoint = checkpoint_report.checkpoint_from_document('cp-SCORES', document)
        before = model_inspector.checkpoint_score_text(checkpoint)
        self.assertIn('Total loss  0.25', before)
        self.assertIn('Total penalty  0.03', before)
        self.assertIn('Fit R²  —', before)
        self.assertIn('1. TOC ≥ 97%  —', before)

        after = model_inspector.checkpoint_score_text(checkpoint, {
            'penalty_loss': .031, 'penalty_values': [.01, .02], 'fit_r2': .875,
        })
        self.assertIn('Total penalty  0.03', after)
        self.assertIn('1. TOC ≥ 97%  0.01', after)
        self.assertIn('2. Acetate ≤ 25%  0.02', after)
        self.assertIn('Fit R²  0.8750', after)

    def test_joint_scores_average_penalties_and_pool_residuals(self):
        checkpoint = SimpleNamespace(multi_replica_results=[{}, {}])
        first = Mock(last_loss_breakdown=lambda: (.2, .03),
                     last_penalty_values=lambda: (.01, .02),
                     last_weighted_mse=lambda: (1., 2.))
        second = Mock(last_loss_breakdown=lambda: (.3, .05),
                      last_penalty_values=lambda: (.02, .03),
                      last_weighted_mse=lambda: (1., 8.))
        with patch.object(checkpoint_report, 'multi_replica_model_run',
                          side_effect=[(None, (None, first, None)),
                                       (None, (None, second, None))]):
            scores = checkpoint_report.replay_joint_scores(checkpoint, object())
        self.assertAlmostEqual(scores['penalty_loss'], .04)
        self.assertEqual(scores['penalty_values'], (.015, .025))
        self.assertAlmostEqual(scores['fit_r2'], .8)


class ReloadScopeTest(unittest.TestCase):
    def test_unfiltered_reload_scans_all_sources(self):
        self.assertIsNone(model_inspector.reload_scope(
            {'sample': '', 'model_id': ''}, False, [SimpleNamespace(source='one')]))

    def test_best_per_run_scans_the_displayed_run_directories(self):
        self.assertEqual(model_inspector.reload_scope(
            {'sample': '', 'model_id': ''}, True,
            [SimpleNamespace(source='/results/run-one/cp-ONE')]), ('/results/run-one',))

    def test_filtered_reload_checks_only_displayed_sources(self):
        displayed = [SimpleNamespace(source='/results/run-one/cp-ONE'),
                     SimpleNamespace(source='/results/run-two/cp-TWO')]

        self.assertEqual(model_inspector.reload_scope(
            {'sample': '1351', 'model_id': ''}, False, displayed),
            ('/results/run-one', '/results/run-two'))

    def test_scoped_reload_replaces_only_checked_entries(self):
        old_checked = SimpleNamespace(source='/results/run-one/cp-OLD', loss=2.)
        unchecked = SimpleNamespace(source='/results/run-two/cp-KEEP', loss=1.)
        refreshed = SimpleNamespace(source='/results/run-one/cp-NEW', loss=.5)

        merged = model_inspector.merge_reloaded_sources(
            [old_checked, unchecked], [refreshed], ('/results/run-one',))

        self.assertEqual(merged, [refreshed, unchecked])


class ParameterOrderingTest(unittest.TestCase):
    def test_groups_fe3_and_acetate_first_then_sorts_each_group(self):
        names = [
            'death_rate', 'Hydrolysis_v_max', 'Ferm_v_max', 'Fe3_v_max',
            'Fe3_CUE', 'Aceto_Km_Ac', 'Ac_CUE', 'M_Ac', 'Hydro_Km_H2',
            'Homo_CUE', 'M_Ferm',
        ]

        ordered = sorted(names, key=model_inspector.parameter_sort_key)

        self.assertEqual(ordered, [
            'Fe3_CUE', 'Fe3_v_max', 'Ac_CUE', 'Aceto_Km_Ac', 'M_Ac',
            'Ferm_v_max', 'Homo_CUE', 'Hydro_Km_H2', 'Hydrolysis_v_max',
            'death_rate', 'M_Ferm',
        ])


class PlotScaleTest(unittest.TestCase):
    def test_plot_options_hide_legends_and_set_limits(self):
        figure = Figure()
        axis = figure.add_subplot()
        axis.plot([0, 1], [1, 2], label='curve')
        axis.legend()
        model_inspector.apply_plot_options(figure, False, '0', '3')
        self.assertFalse(axis.get_legend().get_visible())
        self.assertEqual(axis.get_ylim(), (0., 3.))
        model_inspector.apply_plot_options(figure, True)
        self.assertTrue(axis.get_legend().get_visible())

    def test_plot_options_reject_invalid_limits(self):
        figure = Figure()
        axis = figure.add_subplot()
        for lower, upper in [('3', '1'), ('nan', ''), ('abc', '')]:
            with self.subTest(lower=lower), self.assertRaises(ValueError):
                model_inspector.apply_plot_options(figure, y_min=lower, y_max=upper)
        axis.set_yscale('log')
        with self.assertRaises(ValueError):
            model_inspector.apply_plot_options(figure, y_min='0')

    def test_log_y_applies_to_every_axis_with_positive_data(self):
        figure = Figure()
        first = figure.add_subplot(121)
        second = figure.add_subplot(122)
        first.plot([0, 1], [1, 2])
        second.plot([0, 1], [3, 4])

        model_inspector.apply_plot_y_scale(figure, log_y=True)

        self.assertEqual(first.get_yscale(), 'log')
        self.assertEqual(second.get_yscale(), 'log')

    def test_linear_y_toggle_overrides_plot_checkpoint_axis_choices(self):
        figure = Figure()
        axis = figure.add_subplot()
        axis.plot([0, 1], [1, 2])
        axis.set_yscale('log')

        model_inspector.apply_plot_y_scale(figure, log_y=False)

        self.assertEqual(axis.get_yscale(), 'linear')


class ParameterBoundsTest(unittest.TestCase):
    def test_selects_available_catalogues_without_moving_an_outlying_value(self):
        inspector = object.__new__(model_inspector.ModelInspector)
        tcl = model_inspector.tk.Tcl()
        inspector.bounds_preset = model_inspector.tk.StringVar(master=tcl)
        inspector.preferred_bounds = 'hypothesis'
        inspector.include_manual = Mock()
        inspector.bounds_picker = Mock()
        inspector.controls = {}
        inspector.parameter_body = Mock(winfo_children=lambda: [])
        inspector._clear_caches = Mock()
        inspector._add_parameter_control = Mock()
        checkpoint = SimpleNamespace(
            run_config={'model': {'version': '0.5.0'},
                        'chosen': {'pathways': ['Fe3']}},
            parameters=model_inspector.parameters.ModelParameters({'Fe3': 1_000_000.0}),
        )

        inspector.load_parameters(checkpoint)
        self.assertEqual(inspector.bounds_preset.get(), 'hypothesis')
        expected = {
            'hypothesis': (100, 100_000, 'log'),
            'default': (0, 300, 'linear'),
            'converted': (1_110, 659_000, 'linear'),
        }
        parameter = inspector.working_parameters['Fe3']
        inspector.include_manual.reset_mock()
        for preset, bounds in expected.items():
            with self.subTest(preset=preset):
                inspector._add_parameter_control.reset_mock()
                inspector.bounds_preset.set(preset)
                inspector._bounds_selected()
                self.assertIn((parameter, bounds), [
                    call.args[1:] for call in inspector._add_parameter_control.call_args_list])
                control = model_inspector.ParameterControl(
                    parameter, Mock(), Mock(), Mock(),
                    Mock(get=lambda: str(bounds[0])), Mock(get=lambda: str(bounds[1])),
                    bounds[2])
                inspector._set_slider_from_parameter(control)
                control.position.set.assert_called_once_with(1000.0)
                self.assertEqual(parameter.value, 1_000_000.0)
        inspector.include_manual.set.assert_not_called()

    def test_new_named_model_catalogue_is_discovered(self):
        class Model:
            @classmethod
            def narrow_model_parameters(cls, normalized):
                return [model_inspector.parameters.Parameter('test', 2, (1, 3))]

        catalogues = model_inspector.parameter_bound_catalogues(Model(), [], True)

        self.assertEqual(catalogues['narrow'], {'test': (1, 3, 'log')})


class ParameterComparisonTest(unittest.TestCase):
    def test_selecting_additional_checkpoints_keeps_the_active_editor(self):
        inspector = object.__new__(model_inspector.ModelInspector)
        first = SimpleNamespace(id='cp-FIRST', parameters=Mock(get_values=lambda: {'Fe3': 1}))
        failed = model_inspector.FailedCheckpoint('broken', 'cp-BROKEN', 'bad file', {})
        second = SimpleNamespace(id='cp-SECOND', parameters=Mock(get_values=lambda: {'Fe3': 2}))
        inspector.displayed = [first, failed, second]
        inspector.catalogue = Mock(curselection=lambda: (0, 1, 2))
        inspector.active_checkpoint = first
        inspector._coloured_catalogue_rows = []
        inspector.load_parameters = Mock()
        inspector.controls = {'Fe3': Mock()}
        inspector._show_parameter_comparisons = Mock()

        with patch.object(model_inspector.plot_checkpoint, 'comparison_colour',
                          side_effect=['#112233', '#eecc77']):
            inspector._checkpoint_selected()

        self.assertEqual(inspector.parameter_comparisons, [
            ('cp-FIRST', '#112233', {'Fe3': 1}), ('cp-SECOND', '#eecc77', {'Fe3': 2}),
        ])
        self.assertEqual([call.args[0] for call in inspector.catalogue.itemconfigure.call_args_list],
                         [0, 2])
        inspector.load_parameters.assert_not_called()
        inspector._show_parameter_comparisons.assert_called_once_with(inspector.controls['Fe3'])

    def test_tracks_share_log_bounds_and_display_values_outside_them(self):
        canvas = Mock(winfo_width=lambda: 500)
        model_inspector.draw_comparison_sliders(
            canvas, [('low', 'red', 0.1), ('mid', 'blue', 10), ('high', 'green', 120),
                     ('missing', 'orange', None)],
            (1, 100), True, 'black')

        thumbs = [(call.args[0] + 4, call.kwargs['fill'])
                  for call in canvas.create_oval.call_args_list]
        self.assertEqual(thumbs, [(132, 'red'), (272, 'blue'), (412, 'green')])
        self.assertEqual([call.kwargs['text'] for call in canvas.create_text.call_args_list],
                         ['low', '← 0.1', 'mid', '10', 'high', '120 →', 'missing', '—'])


class DirectCheckpointTest(unittest.TestCase):
    def test_loads_requested_checkpoint_without_collecting_catalogue(self):
        source = Path('/results/example_cp-ABCD-EFGH')
        contents = {
            'total_loss': .25,
            'replicas': [],
        }
        run_config = {
            'model': {'version': '0.4'},
            'chosen': {'sample': '1351', 'validation_replica': '4',
                       'fit_mode': 'single'},
            'objective': {},
        }
        with patch.object(model_inspector, 'resolve_checkpoint', return_value=source) as resolve, \
             patch.object(model_inspector, 'replay_inputs',
                          return_value=(source, run_config, 'parameters', contents)) as replay, \
             patch.object(model_inspector.report, 'collect_all',
                          side_effect=AssertionError('must not load the catalogue')):
            checkpoint = model_inspector.load_checkpoint('ABCD')

        resolve.assert_called_once_with('ABCD')
        replay.assert_called_once_with(source)
        self.assertEqual(checkpoint.id, 'cp-ABCD-EFGH')
        self.assertEqual(checkpoint.parameters, 'parameters')
        self.assertEqual(checkpoint.loss, .25)

    def test_checkpoint_details_include_selected_checkpoint_provenance(self):
        checkpoint = SimpleNamespace(
            id='cp-ABCD', loss=.25, loss_id='loss-ABCD-EFGH',
            run_config={'model': {'version': '0.4'}}, model_id='model-XYZ',
            run_id='run-123', replica=('1351', '4'), fit_mode='single',
            source='/results/checkpoint')

        details = model_inspector.checkpoint_details(checkpoint)

        self.assertIn('Checkpoint ID: cp-ABCD', details)
        self.assertIn('Loss ID: loss-ABCD-EFGH', details)
        self.assertIn('Model ID: model-XYZ', details)
        self.assertIn('Source: /results/checkpoint', details)

    def test_legacy_converted_checkpoint_uses_v042_display_contract(self):
        source = Path('/converted/cp-ABCD-EFGH__liter__1351_4')
        contents = {
            'total_loss': .25,
            'unit_conversion': {
                'target_units': {'M_*': 'micromol/L'},
                'replica': {'sample': '1351', 'replica_number': '4'},
            },
        }
        run_config = {
            'model': {'version': '0.3'},
            'chosen': {'sample': '0', 'validation_replica': '0', 'fit_mode': 'multi',
                       'pathways': ['old'], 'normalized_parameters': True},
            'objective': {},
        }
        with patch.object(model_inspector, 'resolve_checkpoint', return_value=source), \
             patch.object(model_inspector, 'replay_inputs',
                          return_value=(source, run_config, 'parameters', contents)):
            checkpoint = model_inspector.load_checkpoint(str(source))

        self.assertEqual(model_inspector.replay_model_settings(checkpoint), (
            '0.4.2', ('Hydrolysis', 'Fermentation', 'Hydro', 'Aceto', 'Homo', 'Fe3'), False))
        self.assertEqual(checkpoint.run_config['chosen']['fit_mode'], 'single')
        self.assertEqual(checkpoint.replica, ('1351', '4'))

    def test_manual_converted_result_does_not_require_an_objective_call(self):
        parameters = object()
        pathway_model = SimpleNamespace(parameters=lambda: parameters)
        checkpoint = SimpleNamespace(
            loss=.25, run_config={'model': {}}, source='/converted/cp-ABCD',
            metadata={'converted_checkpoint': {'format': 'litre-normalized-v1'}})

        result = model_inspector.manual_converted_result(
            checkpoint, (pathway_model, object(), object()))

        self.assertEqual(result.comparison_name, 'manual values')
        self.assertEqual(result.checkpoint.id, 'manual')
        self.assertEqual(result.checkpoint.loss, .25)


if __name__ == '__main__':
    unittest.main()
