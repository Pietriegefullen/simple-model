"""Regression tests for the shared CLI selection and confirmation flow."""

import argparse
import json
from types import SimpleNamespace
from unittest.mock import patch

import candidate_selection as selection
import fit_sample
import plot_checkpoint


def test_filters_use_one_replica_to_satisfy_all_joint_criteria():
    joint = SimpleNamespace(
        replica=('0', '0'),
        multi_replica_results=[
            {'sample': '1351', 'replica_number': '4'},
            {'sample': '1352', 'replica_number': '5'},
        ],
    )
    filters = selection.Filters(samples=['1351'], replicas=['5'])
    assert not filters.matches_checkpoint(joint)

    filters = selection.Filters(samples=['1351|1352'], replicas=['1352/5'],
                                sites=['Kurugnakh'], depth=(1, 3),
                                metadata={('1352', '5'): {'site': 'Kurugnakh', 'depth': 3}})
    assert filters.matches_checkpoint(joint)


def test_confirm_declines_and_dry_run_never_prompts(capsys):
    assert not selection.confirm([1, 2], argparse.Namespace(),
                                 input_function=lambda _: 'no')
    with patch('builtins.input', side_effect=AssertionError('unexpected prompt')):
        assert not selection.confirm([1, 2], argparse.Namespace(dry_run=True, yes=True),
                                     label=str)
    assert '2 candidate(s) selected' in capsys.readouterr().out


def test_sample_filter_combines_globs_numeric_bounds_and_alternatives():
    filters = selection.Filters(samples=['13* >= 1359 | 14* < 1410', '2000'])
    samples = ['1358', '1359', '1360', '139', '1405', '1410', '1500', '2000', '13A9']
    assert [sample for sample in samples if filters.matches_replica(sample, '4')] == [
        '1359', '1360', '1405', '2000']
    assert selection.Filters(samples=['<=1359']).matches_replica('1359', '4')
    assert not selection.Filters(samples=['>1359']).matches_replica('1359', '4')


def test_fit_sample_runs_the_confirmed_replica_mode_pairs():
    sample = SimpleNamespace(sample_name='1351', site='Kurugnakh')
    sample.replicas = [SimpleNamespace(sample=sample, replica_number=n) for n in ('4', '5')]
    dataset = SimpleNamespace(samples=[sample])

    with patch.object(fit_sample.data, 'get_data_before_day', return_value=dataset), \
            patch.object(fit_sample, 'fit_candidate') as fit, \
            patch('builtins.input', side_effect=['n', 'y']) as prompt:
        arguments = ['--sample', '1351', '--site', 'Kurugnakh', '--replica', '5',
                     '--fit-mode', 'single|split']
        fit_sample.main(arguments)
        fit.assert_not_called()
        fit_sample.main(arguments)
    assert prompt.call_count == 2
    assert [(call.args[1].replica_number, call.args[2]) for call in fit.call_args_list] == [
        ('5', 'single'), ('5', 'split')]


def test_checkpoint_plot_selects_candidates_before_replay(tmp_path):
    payload = {'parameters': {}, 'total_loss': 0.1, 'run_config': {
        'chosen': {'sample': '1351', 'validation_replica': '5', 'fit_mode': 'single'},
        'model': {'version': '0.5.0'}}}
    name = 'loss-ABCD-EFGH_model-ABCD-EFGH_1351_5_single_loss-00000001_cp-ABCD-EFGH'
    (tmp_path / name).write_text(json.dumps(payload))
    # A mismatching sample is eliminated from the filename without reading JSON.
    (tmp_path / name.replace('1351', '1352')).write_text('invalid JSON')
    args = ['--results-directory', str(tmp_path), '--sample', '13*<=1351',
            '--replica', '5', '--loss-id', 'ABCD', '--fit-mode', 'single']
    with patch.object(plot_checkpoint, 'save_best') as save:
        candidates = plot_checkpoint.main([*args, '--dry-run'])
        save.assert_not_called()
        assert [cp.id for cp in candidates] == ['cp-ABCD-EFGH']
        plot_checkpoint.main([*args, '--yes'])
        assert [cp.id for cp in save.call_args.args[0]] == ['cp-ABCD-EFGH']


def test_converted_json_matches_its_replay_version_and_replica(tmp_path):
    checkpoint = tmp_path / 'split_run-ABC-DEF_from-ABCD-EFGH_cp-DCBA-HGFE.json'
    checkpoint.write_text(json.dumps({
        'parameters': {}, 'total_loss': 1.,
        'run_config': {'model': {'version': '0.3'},
                       'chosen': {'sample': '1351', 'validation_replica': '4', 'fit_mode': 'split'}},
        'unit_conversion': {'replica': {'sample': '1351', 'replica_number': '5'}},
        'converted_checkpoint': {'replay_model_version': '0.4.3'},
    }))
    filters = selection.Filters(samples=['1351'], replicas=['5'], model_versions=['0.4.3'])
    assert [cp.id for cp in filters.select_checkpoints(tmp_path)] == ['cp-DCBA-HGFE']
