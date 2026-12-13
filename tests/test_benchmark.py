import json
from contextlib import nullcontext

import pandas as pd
import pytest

from boltzscan import benchmark, cli
from boltzscan.predict import readiness


def test_benchmark_csv_pairs_by_id_and_tf(tmp_path):
    original = tmp_path / "original.csv"
    test = tmp_path / "test.csv"
    original.write_text("model_id,tf_name,ipsae\n01,NA,0.9\n02,NA,0.2\n03,B,0.1\n")
    test.write_text("model_id,tf_name,ipsae\n03,B,0.1\n02,NA,0.9\n01,NA,0.2\n")
    cli.main(["benchmark", "--reference", str(original), "--candidate", str(test),
              "--top-k", "1", "-o", str(tmp_path)])
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert summary["overall"]["n"] == 3
    assert summary["by_tf"]["NA"]["spearman"] == pytest.approx(-1)
    assert summary["by_tf"]["NA"]["top_k_matches"] == 0
    assert summary["by_tf"]["B"]["spearman"] is None
    test.write_text("model_id,tf_name,ipsae\n01,NA,0.2\n")
    with pytest.raises(ValueError, match="Different sets"):
        benchmark.benchmark(tmp_path, reference=original, candidate=test)


def test_timing_uses_distinct_directories_and_identical_seed(tmp_path, monkeypatch):
    inputs = tmp_path / "full"
    inputs.mkdir()
    calls = []
    monkeypatch.setattr(readiness, "check_backend", lambda m: m)
    monkeypatch.setattr(benchmark, "_memory_samples", lambda samples: nullcontext({}))

    def predict(input_dir, output_dir, *, model, seed, log_output):
        calls.append((model, seed, input_dir, output_dir))
        return 0

    def score(*args, output, **kwargs):
        pd.DataFrame({"model_id": ["a", "b"], "ipsae": [0.5, 0.9]}).to_csv(output, index=False)
        return type("Scores", (), {"scored_predictions": 2})()

    monkeypatch.setattr(benchmark, "run_prediction", predict)
    monkeypatch.setattr(benchmark, "score_ipsae_table", score)
    args = ["benchmark", "-i", str(inputs), "-o", str(tmp_path), "-m", "boltz2", "-sk", "--seed", "7"]
    cli.main(args)
    assert calls == [("boltz2", 7, inputs, tmp_path / "reference"),
                     ("boltz2_cuda", 7, inputs, tmp_path / "candidate")]
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert summary["speedup"] > 0
    assert summary["overall"]["mae"] == 0
    with pytest.raises(SystemExit, match="fresh"):
        cli.main(args)


def test_cuda_batch_breakdown_matches_process_lifetimes(tmp_path):
    from collections import deque

    log = tmp_path / "batches.jsonl"
    log.write_text('{"started":2.0,"seconds":1.5,"status":1,"retry":true}\n'
                   '{"started":4.0,"seconds":3.0,"status":0,"retry":false}\n')
    samples = deque([(0, "0", 999), (2.1, "0", 20), (2.9, "0", 12),
                     (3.6, "0", 888), (4.2, "0", 17), (5.0, "1", 10)])
    stats = benchmark._batch_stats(log, samples, 1.0)
    assert stats["launches"] == 2 and stats["retries"] == 1
    assert stats["failed_batch_seconds"] == 1.5
    assert stats["batches"][0]["start_seconds"] == 1.0
    assert [b["device_peak_mib"] for b in stats["batches"]] == [{"0": 20}, {"0": 17, "1": 10}]
