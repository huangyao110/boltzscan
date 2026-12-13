import json
from pathlib import Path
from unittest.mock import MagicMock

from Bio.PDB import MMCIFParser
import numpy as np
import pytest
import yaml

from boltzscan.predict import colabfold_cuda
from boltzscan.predict.runners import run_prediction
from boltzscan.predict.wash import wash_prediction_outputs
from boltzscan.utils.ipsae_score import score_ipsae_table


def _input(directory, name, msa):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{name}.yaml"
    path.write_text(yaml.safe_dump({"sequences": [
        {"dna": {"id": "X", "sequence": "A"}},
        {"protein": {"id": ["P"], "sequence": "A", "msa": str(msa)}},
        {"dna": {"id": "Y", "sequence": "T"}},
    ]}))
    return path


def _native_output(stem):
    fields = ("group_PDB id label_atom_id label_comp_id label_asym_id label_seq_id "
              "Cartn_x Cartn_y Cartn_z").split()
    columns = "".join(f"_atom_site.{field}\n" for field in fields)
    stem.with_suffix(".cif").write_text(
        f"data_model\nloop_\n{columns}"
        "ATOM 1 CA ALA A 1 0 0 0\nATOM 2 CB ALA A 1 1 0 0\n"
        """ATOM 3 "C1'" DA B 1 3 0 0\nATOM 4 "C3'" DA B 1 4 0 0\n"""
        """ATOM 5 "C1'" DT C 1 0 3 0\nATOM 6 "C3'" DT C 1 0 4 0\n#\n"""
    )
    stem.with_name(stem.name + "_confidences.json").write_text(json.dumps({
        "atom_chain_ids": list("AABBCC"), "atom_plddts": [91, 50, 81, 40, 71, 30],
        "token_chain_ids": list("BCA"), "token_res_ids": [1, 1, 1],
        "pae": [[1, 2, 3], [4, 5, 6], [7, 8, 9]],
    }))
    stem.with_name(stem.name + "_summary_confidences.json").write_text(json.dumps({
        "iptm": 0.8, "ptm": 0.7, "chain_pair_iptm": [[0.7, 0.5, 0.6], [0.4, 0.7, 0.5], [0.8, 0.6, 0.7]],
    }))


def _esmfold_output(stem):
    _native_output(stem)
    stem.with_suffix(".cif").unlink()
    atoms = [
        ("CA", "ALA", "A", 0), ("CB", "ALA", "A", 1),
        ("C1'", "DA", "B", 3), ("C3'", "DA", "B", 4),
        ("C1'", "DT", "C", 5), ("C3'", "DT", "C", 6),
    ]
    with stem.with_suffix(".pdb").open("w") as pdb:
        for serial, (atom, residue, chain, x) in enumerate(atoms, 1):
            pdb.write(f"ATOM  {serial:5d} {atom:4s} {residue:>3s} {chain}{1:4d}    "
                      f"{x:8.3f}{0:8.3f}{0:8.3f}{1:6.2f}{30:6.2f}           C\n")
    full_path = stem.with_name(stem.name + "_confidences.json")
    data = json.loads(full_path.read_text())
    del data["atom_chain_ids"], data["atom_plddts"]
    data["token_plddts"] = [81, 71, 91]  # tokens are B, C, A, distinct from PDB B-factors
    full_path.write_text(json.dumps(data))


@pytest.mark.parametrize("model,env_var,flags,extension,write_native", [
    ("esmfold2_cuda", "BOLTZSCAN_CF_EF2",
     {"--model=ef2", "--passes=4", "--steps=200", "--msa-draw=native"}, ".pdb", _esmfold_output),
    ("opendde_v2_cuda", "BOLTZSCAN_CF_AF3",
     {"--model=opendde_v2", "--recycles=9", "--steps=200", "--samples=1",
      "--schedule=karras", "--update=euler"}, ".cif", _native_output),
])
def test_cuda_backends_mixed_msa_resume_and_score(tmp_path, monkeypatch, model, env_var,
                                                  flags, extension, write_native):
    full = tmp_path / "inputs/full"
    msa = tmp_path / "local.a3m"
    msa.write_text(">query\nA\n")
    _input(full, "a", "empty")
    _input(full, "b", msa)
    monkeypatch.setenv(env_var, "/bin/true")
    calls = []

    def fold(args, *, cwd, **kwargs):
        assert flags | {"--seed=42"} <= set(args)
        assert ("--samples=1" in args) == (model == "opendde_v2_cuda")
        lines = (cwd / args[-1].split("=", 1)[1]).read_text().splitlines()
        calls.append(len(lines))
        out, *input_flags = lines[0].split()
        assert Path(out).suffix == extension
        assert input_flags[:2] == ["--sequence=A:A:T", "--kinds=protein,dna,dna"]
        if len(calls) == 1:
            assert len(input_flags) == 2
        else:
            assert (cwd / input_flags[2].removeprefix("--a3m=")).read_bytes() == msa.read_bytes()
        write_native((cwd / out).with_suffix(""))
        process = MagicMock()
        process.__enter__.return_value = process
        process.wait.return_value = int(len(calls) == 1)
        return process

    with monkeypatch.context() as patch:
        patch.setattr(colabfold_cuda.subprocess, "Popen", fold)
        assert run_prediction(full, tmp_path, model, seed=42) == 1
        assert run_prediction(full, tmp_path, model, seed=42) == 0
        assert run_prediction(full, tmp_path, model, seed=42) == 0
    assert calls == [2, 1]
    native = tmp_path / f"{model}_results_full"
    manifest = json.loads((native / "inference_parameters.json").read_text())
    assert manifest["model"] == model and manifest["jobs"]["a"]["msa_sha256"] is None
    assert (native / "native" / f"job-0{extension}").is_file()
    results = wash_prediction_outputs(tmp_path, model=model).method_root / "full"
    np.testing.assert_array_equal(np.load(results / "a/pae_a_model_0.npz")["pae"],
                                  [[9, 7, 8], [3, 1, 2], [6, 4, 5]])
    np.testing.assert_allclose(np.load(results / "a/plddt_a_model_0.npz")["plddt"], [.91, .81, .71])
    if model == "esmfold2_cuda":
        structure = MMCIFParser(QUIET=True).get_structure("fold", results / "a/a_model_0.cif")
        assert [c.id for c in structure.get_chains()] == ["A", "B", "C"]
    scores = score_ipsae_table(results)
    assert scores.scored_predictions == 2 and not scores.warnings
    if model == "opendde_v2_cuda":
        monkeypatch.setenv("BOLTZSCAN_CF_OPENDDE_PRECISION", "exact")
        with pytest.raises(FileExistsError, match="Different"):
            run_prediction(full, tmp_path, model, seed=42)


@pytest.mark.parametrize("failure", ["do not fit this card", "interrupted"])
def test_batch_restart_preserves_correctly_ordered_scores(tmp_path, monkeypatch, failure):
    full = tmp_path / "inputs/full"
    msa = tmp_path / "tf.a3m"
    msa.write_text(">query\nA\n>homolog\nA\n")
    csv_msa = tmp_path / "protein msa.csv"
    csv_msa.write_text("key,sequence\n-1,A\n-1,aA\n")
    _input(full, "first", msa)
    _input(full, "second case", csv_msa)
    calls = []

    def predict(args, *, cwd, **kwargs):
        batch = (cwd / args[-1].split("=", 1)[1]).read_text().splitlines()
        assert {"--model=boltz2", "--seed=7", "--steps=200", "--samples=1"} <= set(args)
        calls.append(len(batch))
        out, seq, kinds, msa_arg = batch[0].split()
        assert seq == "--sequence=A:A:T" and kinds == "--kinds=protein,dna,dna"
        alignment = (cwd / msa_arg.split("=", 1)[1]).read_text()
        assert alignment == (msa.read_text() if len(calls) == 1 else ">row0\nA\n>row1\naA\n")
        _native_output((cwd / out).with_suffix(""))
        process = MagicMock()
        process.stdout = [failure] if len(calls) == 1 else []
        process.wait.return_value = 1 if len(calls) == 1 else 0
        process.__enter__.return_value = process
        return process

    monkeypatch.setenv("BOLTZSCAN_CF_AF3", "/bin/true")
    with monkeypatch.context() as patch:
        patch.setattr(colabfold_cuda.subprocess, "Popen", predict)
        if failure == "interrupted":
            assert run_prediction(full, tmp_path, "boltz2_cuda", seed=7) == 1
            assert not (tmp_path / "boltz2_cuda_results_full").exists()
            with pytest.raises(FileExistsError, match="Different"):
                run_prediction(full, tmp_path, "boltz2_cuda", seed=9)
        assert run_prediction(full, tmp_path, "boltz2_cuda", seed=7) == 0
        assert run_prediction(full, tmp_path, "boltz2_cuda", seed=7) == 0
        assert calls == [2, 1]
        msa.write_text(">query\nA\n")
        with pytest.raises(FileExistsError, match="Different"):
            run_prediction(full, tmp_path, "boltz2_cuda", seed=7)

    predictions = wash_prediction_outputs(tmp_path, model="boltz2_cuda").method_root / "full"
    first = predictions / "first"
    np.testing.assert_array_equal(np.load(first / "pae_first_model_0.npz")["pae"],
                                  [[9, 7, 8], [3, 1, 2], [6, 4, 5]])
    np.testing.assert_allclose(np.load(first / "plddt_first_model_0.npz")["plddt"], [.91, .81, .71])
    scores = score_ipsae_table(predictions)
    assert scores.scored_predictions == 2
    assert not scores.warnings


def test_missing_alignment_or_tokens_fails_before_publish(tmp_path):
    full = tmp_path / "inputs/full"
    _input(full, "absent", "empty")
    with pytest.raises(ValueError, match="requires a local MSA"):
        run_prediction(full, tmp_path, "boltz2_cuda")
    stem = tmp_path / "fold"
    _native_output(stem)
    with pytest.raises(ValueError, match="PAE tokens"):
        files = colabfold_cuda._native_files(stem, "boltz2_cuda")
        colabfold_cuda._convert_prediction("fold", *files, [2, 1, 1], tmp_path / "converted")
    assert not (tmp_path / "converted").exists()


def test_interrupted_parent_recovers_completed_native_files(tmp_path, monkeypatch):
    full = tmp_path / "inputs/full"
    msa = tmp_path / "query.a3m"
    msa.write_text(">query\nA\n")
    _input(full, "job", msa)
    monkeypatch.setenv("BOLTZSCAN_CF_AF3", "/bin/true")

    weights = tmp_path / "weights"
    monkeypatch.setenv("BOLTZSCAN_CF_WEIGHTS", str(weights))

    def interrupt_after_native_output(_args, *, cwd, **_kwargs):
        checkpoint = weights / "af3am-boltz2/model.bin"
        checkpoint.parent.mkdir(parents=True)
        checkpoint.write_bytes(b"first download")
        _native_output(cwd / "native/job-0")
        raise KeyboardInterrupt()

    monkeypatch.setattr(colabfold_cuda.subprocess, "Popen", interrupt_after_native_output)
    with pytest.raises(KeyboardInterrupt):
        run_prediction(full, tmp_path, "boltz2_cuda")
    assert not (tmp_path / "boltz2_cuda_results_full").exists()
    assert run_prediction(full, tmp_path, "boltz2_cuda") == 0


def test_memory_pressure_shrinks_subsequent_windows(tmp_path, monkeypatch):
    full = tmp_path / "inputs/full"
    for i in range(5):
        _input(full, f"case{i}", "empty")
    windows = []

    def launch(args, *, cwd, **kwargs):
        batch = (cwd / args[-1].split("=", 1)[1]).read_text().splitlines()
        windows.append(len(batch))
        for line in batch[:2]:
            _native_output((cwd / line.split()[0]).with_suffix(""))
        process = MagicMock()
        process.stdout = ["out of memory"] if len(batch) > 2 else []
        process.wait.return_value = int(len(batch) > 2)
        process.__enter__.return_value = process
        return process

    monkeypatch.setenv("BOLTZSCAN_CF_AF3", "/bin/true")
    monkeypatch.setattr(colabfold_cuda.subprocess, "Popen", launch)
    assert run_prediction(full, tmp_path, "opendde_v2_cuda", seed=9) == 0
    assert windows == [5, 2, 1]
    assert len(list((tmp_path / "opendde_v2_cuda_results_full/predictions").glob("*/*.cif"))) == 5


def test_deep_alignments_limit_prefetch():
    jobs = {n: {"lengths": [1024, 32, 32], "msa_depth": 8192} for n in range(40)}
    assert colabfold_cuda._window_end(list(jobs), jobs, 0, 32) == 7
    jobs[0]["msa_depth"] = 999999
    assert colabfold_cuda._window_end(list(jobs), jobs, 0, 32) == 1


@pytest.mark.parametrize("field", ["pae", "plddt"])
def test_nonfinite_prediction_arrays_never_become_zero_scores(tmp_path, field):
    stem = tmp_path / "fold"
    _native_output(stem)
    directory = tmp_path / "predictions/fold"
    directory.parent.mkdir()
    files = colabfold_cuda._native_files(stem, "boltz2_cuda")
    colabfold_cuda._convert_prediction("fold", *files, [1, 1, 1], directory)
    score_ipsae_table(directory.parent)
    array = directory / f"{field}_fold_model_0.npz"
    with np.load(array) as data:
        values = data[field]
    values.flat[0] = np.nan
    np.savez(array, **{field: values})
    with pytest.raises(ValueError, match="Non-finite"):
        score_ipsae_table(directory.parent)


@pytest.mark.parametrize(("message", "windows"), [
    ("out of memory", [4, 2, 1]), ("cannot put a model.bin", [4]), ("invalid input", [4]),
])
def test_zero_progress_retry_is_bounded(tmp_path, monkeypatch, message, windows):
    full = tmp_path / "inputs/full"
    for n in range(4):
        _input(full, f"case{n}", "empty")

    def launch(args, *, cwd, **kwargs):
        process = MagicMock()
        process.stdout = [message]
        process.wait.return_value = 1
        process.__enter__.return_value = process
        return process

    monkeypatch.setenv("BOLTZSCAN_CF_AF3", "/bin/true")
    monkeypatch.setattr(colabfold_cuda.subprocess, "Popen", launch)
    assert run_prediction(full, tmp_path, "opendde_v2_cuda") == 1
    log = tmp_path / ".opendde_v2_cuda_results_full.pending/batches.jsonl"
    events = [json.loads(line) for line in log.read_text().splitlines()]
    assert [event["requested"] for event in events] == windows
    assert sum(event["retry"] for event in events) == len(windows) - 1
    assert all(event["completed"] == 0 for event in events)
