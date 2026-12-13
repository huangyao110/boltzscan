"""Paired prediction timings and within-TF ranking checks."""

from collections import deque
from contextlib import contextmanager
import json
from pathlib import Path
import subprocess
from threading import Event, Thread
import time

import numpy as np
import pandas as pd

from boltzscan.artifacts import atomic_path, read_table, write_manifest
from boltzscan.predict.runners import native_prediction_dir, run_prediction
from boltzscan.utils.ipsae_score import score_ipsae_table


@contextmanager
def _memory_samples(samples):
    """Sample device-wide usage. nvidia-smi also sees unrelated processes."""
    stats = {}
    stop = Event()

    def monitor():
        while not stop.is_set():
            try:
                result = subprocess.run(
                    ["nvidia-smi", "--query-gpu=index,memory.used", "--format=csv,noheader,nounits"],
                    capture_output=True, text=True, check=True, timeout=3,
                )
                for line in result.stdout.splitlines():
                    index, used = (int(item) for item in line.split(","))
                    samples.append((time.monotonic(), str(index), used))
                    card = stats.setdefault(str(index), {"initial_mib": used, "peak_mib": 0})
                    card["peak_mib"] = max(card["peak_mib"], used)
            except (OSError, ValueError, subprocess.SubprocessError):
                return
            stop.wait(0.5)

    thread = Thread(target=monitor, daemon=True)
    thread.start()
    try:
        yield stats
    finally:
        stop.set()
        thread.join()


def _batch_stats(log, samples, started):
    """Assign each device sample to its process lifetime, in chronological order."""
    batches = []
    for line in log.read_text().splitlines():
        batch = json.loads(line)
        begin = batch.pop("started")
        batch["start_seconds"] = begin - started
        peaks = {}
        while samples and samples[0][0] <= begin + batch["seconds"]:
            at, device, used = samples.popleft()
            if at >= begin:
                peaks[device] = max(peaks.get(device, 0), used)
        batch["device_peak_mib"] = peaks
        batches.append(batch)
    return {
        "launches": len(batches),
        "retries": sum(b["retry"] for b in batches),
        "failed_batch_seconds": sum(b["seconds"] for b in batches if b["status"]),
        "batches": batches,
    }


def _run(inputs, output, model, seed, processes):
    if output.exists():
        raise FileExistsError(f"Benchmark requires fresh outputs: {output}")
    output.mkdir()
    samples = deque()
    with _memory_samples(samples) as devices:
        started = time.monotonic()
        result = run_prediction(inputs, output, model=model, seed=seed, log_output=True)
        elapsed = time.monotonic() - started
    if result:
        raise RuntimeError(f"{model} prediction failed with status {result}")
    scores = output / "scores.csv"
    manifest = inputs.parent.parent / "scan/filtered_model_scan_level_res.csv"
    start = time.perf_counter()
    predictions = native_prediction_dir(inputs, output, model)
    summary = score_ipsae_table(
        predictions,
        score_file=manifest if manifest.exists() and inputs.parent.name == "inputs" else None,
        output=scores, processes=processes,
    )
    stats = {"model": model, "seed": seed, "count": summary.scored_predictions,
             "predict_seconds": elapsed, "score_seconds": time.perf_counter() - start,
             "predictions_per_hour": summary.scored_predictions * 3600 / elapsed,
             "device_memory": devices}
    batch_log = predictions.parent / "batches.jsonl"
    if batch_log.is_file():
        stats["cuda"] = _batch_stats(batch_log, samples, started)
    write_manifest(output / "timing.json", stats)
    return scores, stats


def _scores(path):
    table = read_table(path)
    if not {"model_id", "ipsae"}.issubset(table):
        raise ValueError(f"Missing model_id or ipsae in {path}")
    if table.empty or table.model_id.isna().any() or table.model_id.duplicated().any():
        raise ValueError(f"Expected one row per model_id in {path}")
    table["ipsae"] = pd.to_numeric(table.ipsae, errors="raise")
    if not np.isfinite(table.ipsae).all():
        raise ValueError(f"Non-finite score in {path}")
    return table.set_index("model_id").sort_index()


def _metrics(rows, top_k):
    a, b = rows.reference, rows.candidate
    k = min(top_k, len(rows))
    overlap = len(a.nlargest(k).index.intersection(b.nlargest(k).index))
    rho = a.rank().corr(b.rank()) if min(a.nunique(), b.nunique()) > 1 else None
    return {"n": len(rows), "mae": float(rows.absolute_error.mean()),
            "max_error": float(rows.absolute_error.max()), "spearman": rho,
            "k": k, "top_k_matches": overlap, "top_k_fraction": overlap / k}


def benchmark(output, *, inputs=None, reference=None, candidate=None, model="esmfold2",
              compare_model=None, seed=42, top_k=20, processes=1):
    """Measure fresh predictions or compare existing per-model ipSAE tables."""
    if top_k < 1 or processes < 1:
        raise ValueError("top-k and processes must be positive")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    results = {}
    if inputs is not None:
        if reference or candidate:
            raise ValueError("Choose either YAML inputs or two score tables")
        from boltzscan.predict.readiness import check_backend
        compare_model = compare_model or model
        for backend in dict.fromkeys((model, compare_model)):
            check_backend(backend)
        if any((output / sub).exists() for sub in ("reference", "candidate")):
            raise FileExistsError("Use a fresh benchmark directory to avoid measuring cached predictions")
        reference, a = _run(Path(inputs), output / "reference", model, seed, processes)
        candidate, b = _run(Path(inputs), output / "candidate", compare_model, seed, processes)
        results.update(reference=a, candidate=b, speedup=a["predict_seconds"] / b["predict_seconds"])
    elif not (reference and candidate):
        raise ValueError("Supply -i INPUT_DIR or both --reference and --candidate")
    left, right = _scores(reference), _scores(candidate)
    if not left.index.equals(right.index):
        raise ValueError("Different sets of model IDs")
    for field in ("tf_name", "tf_seq", "canonical_dsdna"):
        if field in left and field in right and not left[field].equals(right[field]):
            raise ValueError(f"Different {field} for paired candidates")
    paired = pd.DataFrame({"reference": left.ipsae, "candidate": right.ipsae})
    paired["absolute_error"] = (paired.reference - paired.candidate).abs()
    results["overall"] = _metrics(paired, top_k)
    if "tf_name" in left or "tf_name" in right:
        paired["tf_name"] = left.tf_name if "tf_name" in left else right.tf_name
        results["by_tf"] = {str(name): _metrics(rows, top_k)
                            for name, rows in paired.groupby("tf_name", dropna=False)}
    with atomic_path(output / "paired.csv") as staged:
        paired.to_csv(staged)
    write_manifest(output / "summary.json", results)
    return results
