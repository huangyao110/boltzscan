import json

import numpy as np
import pytest
import yaml

from boltzscan.predict import opendde
from boltzscan.predict.runners import native_prediction_dir, run_prediction
from boltzscan.predict.wash import wash_prediction_outputs
from boltzscan.utils.ipsae_score import score_ipsae_table


def _write_input(directory, name, msa='empty'):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f'{name}.yaml'
    path.write_text(yaml.safe_dump({'version': 1, 'sequences': [
        {'protein': {'id': 'TF', 'sequence': 'A', 'msa': str(msa)}},
        {'dna': {'id': ['X'], 'sequence': 'A'}},
        {'dna': {'id': 'Y', 'sequence': 'T'}},
    ]}))
    return path


def _output(job, output):
    name = job['name']
    predictions = output / name / 'seed_7/predictions'
    predictions.mkdir(parents=True)
    # OpenDDE's token order is B/C/A in this fixture, but its CIF has A/B/C.
    (predictions / f'{name}_full_data_sample_0.json').write_text(json.dumps({
        'token_asym_id': [1, 2, 0],
        'atom_to_token_idx': [2, 2, 0, 0, 1, 1],
        'atom_plddt': [0.91, 0.5, 0.81, 0.4, 0.71, 0.3],
        'token_pair_pae': [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
    }))
    (predictions / f'{name}_summary_confidence_sample_0.json').write_text(json.dumps({
        'iptm': 0.8, 'ptm': 0.6,
        'chain_pair_iptm': [[0.7, 0.52, 0.61], [0.51, 0.6, 0.55], [0.62, 0.57, 0.6]],
    }))
    fields = ('group_PDB id label_atom_id label_comp_id label_asym_id label_seq_id '
              'Cartn_x Cartn_y Cartn_z').split()
    columns = ''.join(f'_atom_site.{field}\n' for field in fields)
    (predictions / f'{name}_sample_0.cif').write_text(
        f'data_model\nloop_\n{columns}'
        'ATOM 1 CA ALA A 1 0 0 0\nATOM 2 CB ALA A 1 1 0 0\n'
        'ATOM 3 "C1\'" DA B 1 3 0 0\nATOM 4 "C3\'" DA B 1 4 0 0\n'
        'ATOM 5 "C1\'" DT C 1 0 3 0\nATOM 6 "C3\'" DT C 1 0 4 0\n#\n'
    )


def _configure_runtime(tmp_path, monkeypatch):
    data = tmp_path / 'runtime'
    checkpoint = data / 'checkpoint/opendde_v2.pt'
    checkpoint.parent.mkdir(parents=True)
    checkpoint.touch()
    monkeypatch.setenv('OPENDDE_ROOT_DIR', str(data))
    monkeypatch.delenv('BOLTZSCAN_OPENDDE_IMAGE', raising=False)
    monkeypatch.setenv('BOLTZSCAN_OPENDDE_EXECUTABLE', '/bin/true')


class _FakeProcess:
    stdout = ()
    returncode = 0

    def __enter__(self):
        return self

    def __exit__(self, *args):
        pass

    def wait(self):
        return 0


def test_opendde_batches_publish_and_feed_existing_scorer(tmp_path, monkeypatch):
    _configure_runtime(tmp_path, monkeypatch)
    run = tmp_path / 'run'
    full = run / 'inputs/full'
    msa = tmp_path / 'tf.a3m'
    msa.write_text('>query\nA\n>homolog\nA\n')
    _write_input(full, 'with_alignment', msa)
    _write_input(full, 'without_alignment')
    calls = []

    def fake_process(args, *, cwd, **kwargs):
        jobs = json.loads((cwd / args[args.index('-i') + 1]).read_text())
        assert len(jobs) == 1
        job = jobs[0]
        assert job['modelSeeds'] == [7]
        assert [next(iter(entity.values()))['id'] for entity in job['sequences']] == [['A'], ['B'], ['C']]
        has_msa = args[args.index('--use_msa') + 1] == 'true'
        calls.append(has_msa)
        protein = job['sequences'][0]['proteinChain']
        if has_msa:
            assert (cwd / protein['unpairedMsaPath']).read_bytes() == msa.read_bytes()
        else:
            assert 'unpairedMsaPath' not in protein
        _output(job, cwd / args[args.index('-o') + 1])
        return _FakeProcess()

    with monkeypatch.context() as patch:
        patch.setattr(opendde.subprocess, 'Popen', fake_process)
        assert run_prediction(full, run, 'opendde_v2', seed=7) == 0
        assert run_prediction(full, run, 'opendde_v2', seed=7) == 0
        assert calls == [True, False]
        with pytest.raises(FileExistsError, match='Different or incomplete'):
            run_prediction(full, run, 'opendde_v2', seed=8)

    native = native_prediction_dir(full, run, 'opendde_v2')
    np.testing.assert_array_equal(
        np.load(native / 'with_alignment/pae_with_alignment_model_0.npz')['pae'],
        [[9, 7, 8], [3, 1, 2], [6, 4, 5]],
    )
    assert (native.parent / 'native/with_msa/with_alignment/seed_7/predictions').is_dir()
    washed = wash_prediction_outputs(run, model='opendde_v2')
    scores = score_ipsae_table(washed.method_root / 'full')
    assert scores.scored_predictions == 2
    assert scores.warnings == []


def test_zero_exit_with_missing_open_dde_result_does_not_publish(tmp_path, monkeypatch):
    _configure_runtime(tmp_path, monkeypatch)
    full = tmp_path / 'inputs/full'
    _write_input(full, 'missing')
    monkeypatch.setattr(opendde.subprocess, 'Popen', lambda *_args, **_kwargs: _FakeProcess())

    with pytest.raises(RuntimeError, match='did not produce one prediction for missing'):
        run_prediction(full, tmp_path, 'opendde_v2')
    assert not native_prediction_dir(full, tmp_path, 'opendde_v2').parent.exists()


def test_score_cache_and_path_independence(tmp_path):
    root = tmp_path / "pae_test/predictions"
    _output({"name": "pae_case"}, tmp_path / "raw")
    folder = root / "pae_case"
    root.mkdir(parents=True)
    opendde._write_scoring_files("pae_case", tmp_path / "raw/pae_case/seed_7/predictions", folder)
    import pandas as pd

    def score():
        return pd.read_csv(score_ipsae_table(root).output).iloc[0]

    first = score()
    assert first.ipsae_iptm == pytest.approx(0.52)
    assert first.ipsae > 0
    np.savez_compressed(folder / "pae_pae_case_model_0.npz",
                        pae=np.full((3, 3), 25.0))
    assert score().ipsae == 0
    assert score().ipsae == 0


def test_native_interruption_recovers_each_completed_job(tmp_path, monkeypatch):
    _configure_runtime(tmp_path, monkeypatch)
    full = tmp_path / "inputs/full"
    for name in ("first", "second"):
        _write_input(full, name)
    attempts = []

    def launch(args, *, cwd, **kwargs):
        jobs = json.loads((cwd / args[args.index("-i") + 1]).read_text())
        attempts.append([job["name"] for job in jobs])
        _output(jobs[0], cwd / args[args.index("-o") + 1])
        if len(attempts) == 1:
            raise KeyboardInterrupt()
        return _FakeProcess()

    monkeypatch.setattr(opendde.subprocess, "Popen", launch)
    with pytest.raises(KeyboardInterrupt):
        run_prediction(full, tmp_path, "opendde_v2", seed=7)
    assert not (tmp_path / "opendde_v2_results_full").exists()
    assert run_prediction(full, tmp_path, "opendde_v2", seed=7) == 0
    assert attempts == [["first", "second"], ["second"]]
