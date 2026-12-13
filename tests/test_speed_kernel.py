import json
from types import SimpleNamespace

import pytest

from boltzscan import cli, interface, refold, tfdna
from boltzscan.predict import readiness, runners
from boltzscan.predict.wash import wash_prediction_outputs


@pytest.mark.parametrize("flag", ["--speed_kernel", "-sk"])
def test_global_switch_before_or_after_any_subcommand(flag):
    parser = cli._build_parser()
    for args in (["doctor"], ["predict", "-i", "inputs", "-o", "run"]):
        assert not parser.parse_args(args).speed_kernel
        assert parser.parse_args([flag, *args]).speed_kernel
        assert parser.parse_args([*args, flag]).speed_kernel


@pytest.mark.parametrize("model", ["esmfold2", "opendde_v2", "boltz2"])
def test_predict_selects_same_backend_as_legacy_name(tmp_path, monkeypatch, model):
    seen = []
    monkeypatch.setattr(readiness, "check_backend", lambda model: model)
    monkeypatch.setattr(runners, "run_prediction", lambda **kw: seen.append(kw["model"]) or 0)
    args = ["predict", "-i", "inputs", "-o", str(tmp_path), "-m"]
    for options in ([model], [model, "-sk"], [model + "_cuda"], [model + "_cuda", "-sk"]):
        cli.main([*args, *options])
    assert seen == [model, model + "_cuda", model + "_cuda", model + "_cuda"]
    with pytest.raises(SystemExit, match="--speed_kernel is unavailable for boltz2_ode"):
        cli.main([*args, "boltz2_ode", "-sk"])
    assert len(seen) == 4


@pytest.mark.parametrize("enable_during_prepare", [True, False])
def test_staged_run_restores_acceleration(tmp_path, monkeypatch, enable_during_prepare):
    observed = []
    monkeypatch.setattr(readiness, "check_backend", lambda model: model)
    for stage in ("prepare", "predict", "score"):
        monkeypatch.setattr(tfdna, f"_run_{stage}_stage", lambda **kw: observed.append(kw["model"]))
    fasta = tmp_path / "input.fa"
    fasta.write_text(">test\nATGC\n")
    args = ["run", "-r", str(tmp_path), "--stage"]
    prepare = [*args, "prepare", "-m", "opendde_v2", "--tf", str(fasta), "--promoters", str(fasta)]
    cli.main([*prepare, "-sk"] if enable_during_prepare else prepare)
    cli.main([*args, "predict"] if enable_during_prepare else [*args, "predict", "-sk"])
    cli.main([*args, "score", "-m", "opendde_v2"])
    assert observed == [
        "opendde_v2_cuda" if enable_during_prepare else "opendde_v2",
        "opendde_v2_cuda", "opendde_v2_cuda",
    ]
    assert json.loads((tmp_path / "run_config.json").read_text())["model"] == "opendde_v2_cuda"
    with pytest.raises(SystemExit, match="conflicts"):
        cli.main([*args, "score", "-m", "boltz2", "-sk"])


def test_refold_and_configured_interface_use_accelerator(tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(refold, "refold_topk", lambda *args, **kw: seen.append(kw["model"]))
    cli.main(["-sk", "refold-topk", "-i", str(tmp_path / "scores.csv")])
    assert seen == ["esmfold2_cuda"]
    (tmp_path / "run_config.json").write_text(json.dumps({"model": "boltz2", "crop": 20}))
    inputs = tmp_path / "inputs/interface"
    inputs.mkdir(parents=True)
    (inputs / "test.yaml").touch()
    (tmp_path / "scan").mkdir()
    (tmp_path / "scan/filtered_model_scan_level_res.csv").write_text(
        "model_id,tf_name,tf_seq,canonical_dsdna\ntest,TF,MA,AT\n"
    )
    monkeypatch.setattr(interface, "run_prediction", lambda **kw: seen.append(kw["model"]) or 0)

    def crop(*args, model, **kwargs):
        seen.append(model)
        return SimpleNamespace(n_tfs=1, n_model_inputs=1, crop_input_dir=inputs, boundaries=inputs)

    monkeypatch.setattr(interface, "find_interface_crop", crop)
    cli.main(["find-interface", "--run", str(tmp_path), "-sk"])
    assert seen[1:] == ["boltz2_cuda", "boltz2_cuda"]
    (tmp_path / "run_config.json").write_text(json.dumps({"model": "boltz1_ode"}))
    with pytest.raises(SystemExit, match="--speed_kernel is unavailable for boltz1_ode"):
        cli.main(["find-interface", "--run", str(tmp_path), "-sk"])


def test_wash_and_ipsae_discover_only_accelerated_results(tmp_path, monkeypatch):
    for backend in ("esmfold", "boltz2_cuda"):
        (tmp_path / f"{backend}_results_full/predictions").mkdir(parents=True)
    native = tmp_path / "esmfold2_prediction/full"
    native.mkdir(parents=True)
    cli.main(["wash", "--run", str(tmp_path), "-sk"])
    assert (tmp_path / "boltz2_cuda_prediction/full").is_dir()
    observed = []
    monkeypatch.setattr(tfdna, "_run_score_stage_impl", lambda **kw: observed.append(kw["model"]))
    cli.main(["-sk", "ipsae", "--run", str(tmp_path)])
    assert observed == ["boltz2_cuda"]
    (tmp_path / "opendde_v2_cuda_results_full/predictions").mkdir(parents=True)
    with pytest.raises(ValueError, match="Pass --model"):
        wash_prediction_outputs(tmp_path, speed_kernel=True)
    cli.main(["wash", "--run", str(tmp_path), "-m", "opendde_v2", "-sk"])
    with pytest.raises(SystemExit, match="(?i)pass --model"):
        cli.main(["ipsae", "-sk", "--run", str(tmp_path)])
    cli.main(["ipsae", "--run", str(tmp_path), "-m", "opendde_v2", "-sk"])
    assert observed[-1] == "opendde_v2_cuda"


def test_saved_model_selects_the_same_backend_across_commands(tmp_path, monkeypatch):
    (tmp_path / "run_config.json").write_text(json.dumps({"model": "opendde_v2_cuda"}))
    for prefix in ("esmfold", "opendde_v2_cuda"):
        (tmp_path / f"{prefix}_results_full/predictions").mkdir(parents=True)
    models = []
    monkeypatch.setattr(readiness, "check_backend", lambda model: model)
    monkeypatch.setattr(runners, "run_prediction", lambda **kw: models.append(kw["model"]) or 0)
    monkeypatch.setattr(tfdna, "_run_score_stage_impl", lambda **kw: models.append(kw["model"]))
    cli.main(["predict", "-i", "full", "-o", str(tmp_path)])
    published = wash_prediction_outputs(tmp_path, model="opendde_v2")
    assert published.method_root.name == "opendde_v2_cuda_prediction"
    cli.main(["ipsae", "-r", str(tmp_path)])
    assert models == ["opendde_v2_cuda", "opendde_v2_cuda"]


def test_backend_commit_only_on_success_and_explicit_native(tmp_path, monkeypatch):
    config = tmp_path / "run_config.json"
    config.write_text(json.dumps({"model": "boltz2"}))
    monkeypatch.setattr(readiness, "check_backend", lambda model: model)
    with pytest.raises(SystemExit, match="No prepared YAML"):
        cli.main(["run", "-r", str(tmp_path), "--stage", "predict", "-sk"])
    assert json.loads(config.read_text())["model"] == "boltz2"
    config.write_text(json.dumps({"model": "boltz2_cuda"}))
    observed = []
    monkeypatch.setattr(tfdna, "_run_predict_stage", lambda **kw: observed.append(kw["model"]))
    cli.main(["run", "-r", str(tmp_path), "--stage", "predict", "--no-speed-kernel"])
    assert observed == ["boltz2"]
    assert json.loads(config.read_text())["model"] == "boltz2"
