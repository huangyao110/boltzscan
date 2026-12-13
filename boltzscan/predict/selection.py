"""Select a prediction backend consistently across run-directory commands."""

import json
from pathlib import Path

from boltzscan.predict.runners import (
    CUDA_MODELS, PREDICTION_MODELS, native_prediction_prefix, prediction_root_name,
    inference_parameters, resolve_speed_kernel,
)


def read_run_config(run_dir, *, required=False):
    path = Path(run_dir) / "run_config.json"
    if not path.is_file():
        if required:
            raise FileNotFoundError(f"Run configuration not found: {path}. Run prepare first.")
        return {}
    try:
        config = json.loads(path.read_text())
    except json.JSONDecodeError as exc:
        raise ValueError(f"Invalid run configuration: {path}") from exc
    if not isinstance(config, dict) or config.get("schema_version", 1) != 1:
        raise ValueError(f"Unsupported run configuration schema: {path}")
    if (required or "model" in config) and config.get("model") not in PREDICTION_MODELS:
        raise ValueError(f"Invalid or missing prediction model in {path}")
    return config


def _published_models_for_source(run_dir, source, candidates, arm):
    """Attribute older, unlabelled Boltz results using their published views."""
    matches = set()
    for model in candidates:
        published = run_dir / prediction_root_name(model)
        if (published / arm).resolve() == source.resolve():
            matches.add(model)
            continue
        manifest = published / "wash_manifest.json"
        if (published / arm).is_dir() and manifest.is_file():
            try:
                snapshot = json.loads(manifest.read_text())
                recorded_source = snapshot.get("arms", {}).get(arm, {}).get("source")
            except (json.JSONDecodeError, AttributeError) as exc:
                raise ValueError(f"Invalid wash manifest: {manifest}") from exc
            if recorded_source == str(source.resolve()):
                matches.add(model)
    return matches


def _available_models(run_dir):
    models = set()
    prefixes = {}
    for name in PREDICTION_MODELS:
        if (run_dir / prediction_root_name(name)).is_dir():
            models.add(name)
        prefixes.setdefault(native_prediction_prefix(name), set()).add(name)
    for source in run_dir.glob("*_results_*/predictions"):
        if not source.is_dir():
            continue
        prefix = source.parent.name.partition("_results_")[0] + "_results_"
        candidates = prefixes.get(prefix)
        if candidates:
            _, params = inference_parameters(source)
            recorded = params.get("model")
            if recorded is not None and recorded not in candidates:
                raise ValueError(f"Unexpected model {recorded!r} in {source.parent}")
            # Historical Boltz directories share a prefix across model variants.
            if recorded:
                models.add(recorded)
            elif len(candidates) == 1:
                models.update(candidates)
            else:
                arm = source.parent.name[len(prefix):]
                models.update(_published_models_for_source(run_dir, source, candidates, arm) or candidates)
    return models


def select_model(model=None, speed_kernel=False, *, run_dir=None, config=None, strict=False):
    if config is None:
        config = read_run_config(run_dir) if run_dir is not None else {}
    saved = config.get("model")
    if model is not None and model not in PREDICTION_MODELS:
        raise ValueError(f"Unknown prediction model: {model}")
    # None explicitly disables a saved acceleration preference. False inherits it.
    if speed_kernel is None:
        model = (model or saved or "").removesuffix("_cuda") or None
    if saved and model:
        if model.removesuffix("_cuda") == saved.removesuffix("_cuda"):
            if speed_kernel is not None:
                speed_kernel = speed_kernel or saved in CUDA_MODELS
        elif strict:
            raise ValueError(f"--model={model} conflicts with run_config.json: {saved}")
    selected = model or saved
    if selected is None and run_dir is not None:
        candidates = _available_models(Path(run_dir))
        if speed_kernel and candidates:
            accelerated = candidates.intersection(CUDA_MODELS)
            candidates = accelerated or candidates
        elif speed_kernel is None:
            candidates.difference_update(CUDA_MODELS)
        if len(candidates) > 1:
            raise ValueError(f"Multiple prediction models in {run_dir}: "
                             f"{', '.join(sorted(candidates))}. Pass --model to select one.")
        selected = next(iter(candidates), None)
    return resolve_speed_kernel(selected or "esmfold2", speed_kernel)
