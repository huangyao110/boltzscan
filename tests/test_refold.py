import io
import sys
from types import SimpleNamespace

import pandas as pd
import pytest
import yaml

from boltzscan import cli, refold
from boltzscan.predict import runners


def _score_table():
    return pd.DataFrame([
        {'model_id': 'a', 'tf_name': 'TF1', 'tf_seq': 'MPEPT',
         'canonical_dsdna': 'AACG', 'ipsae': 0.8, 'boltz_iptm': 0.7,
         'TF': 'TF1', 'TG': None},
        {'model_id': 'b', 'tf_name': 'TF1', 'tf_seq': 'MPEPT',
         'canonical_dsdna': 'ACGT', 'ipsae': 0.8, 'boltz_iptm': 0.7,
         'TF': 'TF1', 'TG': None},
        {'model_id': 'c', 'tf_name': 'TF1', 'tf_seq': 'MPEPT',
         'canonical_dsdna': 'ATGC', 'ipsae': 0.1, 'boltz_iptm': 0.2,
         'TF': 'TF1', 'TG': None},
        {'model_id': 'd', 'tf_name': 'TF2', 'tf_seq': 'MKFG',
         'canonical_dsdna': 'ACGT', 'ipsae': 0.9, 'boltz_iptm': 0.9,
         'TF': 'TF2', 'TG': None},
        {'model_id': 'e', 'tf_name': 'TF2', 'tf_seq': 'MKFG',
         'canonical_dsdna': 'ATGC', 'ipsae': None, 'boltz_iptm': None,
         'TF': 'TF2', 'TG': None},
    ])


@pytest.mark.parametrize('model', ['esmfold2', 'esmfold2_cuda'])
def test_refold_topk_selects_each_tf_and_prefixes_scores(tmp_path, monkeypatch, model):
    source = tmp_path / 'run' / 'results' / 'full_model_input_ipsae.csv.gz'
    source.parent.mkdir(parents=True)
    table = _score_table()
    table.to_csv(source, index=False, compression='gzip')
    calls = []

    def fake_predict(input_dir, out_dir, *, model, seed, log_output):
        yamls = sorted(input_dir.glob('*.yaml'))
        calls.append((model, seed, log_output, {path.stem for path in yamls}))
        assert all(yaml.safe_load(path.read_text())['sequences'][0]['protein']['msa']
                   == 'empty' for path in yamls)
        return 0

    def fake_score(*, res_dir, score_file, output, id_col, processes):
        assert res_dir.name == 'predictions'
        assert id_col == 'model_id'
        assert processes == 2
        scores = pd.read_csv(score_file)
        scores['ipsae'] = 0.5
        scores['boltz_iptm'] = 0.6
        scores.to_csv(output, index=False, compression='gzip')
        return SimpleNamespace(warnings=[])

    monkeypatch.setattr(refold, 'run_prediction', fake_predict)
    monkeypatch.setattr(refold, 'score_ipsae_table', fake_score)
    summary = refold.refold_topk(source, top_k=2, seed=11, processes=2, model=model)

    assert calls == [(model, 11, True, {'a', 'b', 'd'})]
    assert summary.selected == summary.scored == 3
    assert summary.tf_count == 2
    assert summary.output.parent == source.parent
    suffix = '_esmfold2_cuda' if model == 'esmfold2_cuda' else ''
    assert summary.output.name == f'full_model_input_ipsae_refold_top2{suffix}.csv.gz'
    result = pd.read_csv(summary.output)
    assert result.columns.tolist() == [
        'model_id', 'tf_name', 'tf_seq', 'canonical_dsdna',
        'esmfold2_ipsae', 'esmfold2_iptm', 'TF', 'TG',
    ]
    assert result.model_id.tolist() == ['a', 'b', 'd']
    assert result.esmfold2_ipsae.tolist() == [0.5, 0.5, 0.5]
    assert result.esmfold2_iptm.tolist() == [0.6, 0.6, 0.6]
    assert pd.read_csv(source).ipsae.tolist()[:2] == [0.8, 0.8]


def test_refold_rejects_incomplete_scores_without_publishing(tmp_path, monkeypatch):
    source = tmp_path / 'results' / 'full_model_input_ipsae.csv.gz'
    source.parent.mkdir()
    _score_table().to_csv(source, index=False, compression='gzip')
    monkeypatch.setattr(refold, 'run_prediction', lambda *args, **kwargs: 0)

    def incomplete_score(*, score_file, output, **kwargs):
        scores = pd.read_csv(score_file)
        scores.loc[scores.index[0], 'ipsae'] = None
        scores.to_csv(output, index=False, compression='gzip')
        return SimpleNamespace(warnings=[])

    monkeypatch.setattr(refold, 'score_ipsae_table', incomplete_score)
    with pytest.raises(RuntimeError, match='Incomplete refold scores'):
        refold.refold_topk(source, top_k=1)
    assert not (source.parent / 'full_model_input_ipsae_refold_top1.csv.gz').exists()


def test_refold_command_uses_run_root_command_log(tmp_path, monkeypatch):
    source = tmp_path / 'run' / 'results' / 'full_model_input_ipsae.csv.gz'
    source.parent.mkdir(parents=True)
    source.write_text('unused')
    monkeypatch.setattr(refold, 'refold_topk', lambda *args, **kwargs: print('refold done'))

    cli.main(['refold-topk', '--input', str(source), '--top-k', '3'])

    log = (tmp_path / 'run' / 'refold-topk.log').read_text()
    assert 'Version:' in log
    assert 'Command: boltzscan refold-topk' in log
    assert 'refold done' in log
    assert 'Status:  OK' in log


def test_esmfold_worker_output_is_streamed_for_command_log(tmp_path, monkeypatch, capsys):
    class FakeProcess:
        stdout = io.StringIO('[esmfold] first model complete\n')

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def wait(self):
            return 0

    monkeypatch.setattr(runners.subprocess, 'Popen',
                        lambda *args, **kwargs: FakeProcess())
    result = runners.run_esmfold(
        tmp_path / 'inputs' / 'full',
        tmp_path / 'run' / 'esmfold_results_full',
        python_exe=sys.executable,
        log_output=True,
    )
    assert result == 0
    assert '[esmfold] first model complete' in capsys.readouterr().err
