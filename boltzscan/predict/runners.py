"""Run protein-DNA structure prediction by selecting one public model.

Inference uses this repository's ``boltz/`` and ``esm/`` source trees. By
default they run with the active BoltzScan Python; environment-variable
overrides remain available when dependency isolation is needed.

Each engine keeps its native output layout. The separate ``wash`` command can
publish a method-named soft or hard view without altering these source trees.
``inference_parameters.json`` is written beside the native prediction folder.
Env paths are overridable via the BOLTZSCAN_* environment variables.
"""
import csv
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

from boltzscan.artifacts import fingerprint, read_manifest, sha256, write_manifest
from boltzscan.predict.scoring_files import complete
from boltzscan.predict.provenance import boltz_weights, record_downloaded_weights, weight_version

_PKG = Path(__file__).resolve().parents[1]          # boltzscan/
_BOLTZ_SRC = _PKG / "boltz" / "src"
_ESM_SRC = _PKG / "esm"
_BOLTZ_WORKER = Path(__file__).resolve().parent / "_boltz_worker.py"
_ESMFOLD_WORKER = Path(__file__).resolve().parent / "_esmfold_worker.py"


_BOLTZ_MODELS = ("boltz1", "boltz2", "boltz1_ode", "boltz2_ode")
_OPENDDE_MODELS = ("opendde_v1", "opendde_v2")
CUDA_MODELS = ("boltz2_cuda", "esmfold2_cuda", "opendde_v2_cuda")
PREDICTION_MODELS = ("esmfold2", *_BOLTZ_MODELS, *CUDA_MODELS, *_OPENDDE_MODELS)
_ODE_DEFAULT_SAMPLING_STEPS = 2
_ODE_DEFAULT_STEP_SCALE = 1.0
_BOLTZ_NUM_WORKERS = 2
_SEQUENCE_ALPHABETS = {
    "protein": frozenset("ARNDCEQGHILKMFPSTWYVXJBZOU"),
    "dna": frozenset("ACGTN"),
}
_RUNTIME_MODULES = {
    "boltz": ("torch", "pytorch_lightning", "rdkit"),
    "esmfold2": ("torch", "transformers", "biotite"),
}


def _runtime_python(explicit, env_var, runtime):
    """Use an explicit interpreter, otherwise the active Python with its extra."""
    configured = explicit or os.environ.get(env_var)
    if configured:
        return configured
    missing = [name for name in _RUNTIME_MODULES[runtime]
               if importlib.util.find_spec(name) is None]
    if missing:
        raise ModuleNotFoundError(
            f"{runtime} inference dependencies are missing from {sys.executable}: "
            f"{', '.join(missing)}. Install the `{runtime}` extra in this environment "
            f"with `python -m pip install '.[{runtime}]'` from the checkout "
            f"or set {env_var} to another Python interpreter."
        )
    return sys.executable


def resolve_speed_kernel(model, enabled):
    """Return the existing backend name used by inference, manifests and result paths."""
    if not enabled or model in CUDA_MODELS:
        return model
    accelerated = f"{model}_cuda"
    if accelerated not in CUDA_MODELS:
        supported = ", ".join(name.removesuffix("_cuda") for name in CUDA_MODELS)
        raise ValueError(f"--speed_kernel is unavailable for {model}. Supported models: {supported}")
    return accelerated


def engine_for_model(model):
    """Resolve the implementation engine from the single public model name."""
    if model == "esmfold2":
        return "esmfold"
    if model in _BOLTZ_MODELS:
        return "boltz"
    if model in CUDA_MODELS:
        return "colabfold_cuda"
    if model in _OPENDDE_MODELS:
        return "opendde"
    raise ValueError(f"Unsupported prediction model: {model}")


def model_requires_msa(model):
    return engine_for_model(model) == "boltz" or model == "boltz2_cuda"


def prediction_root_name(model):
    engine_for_model(model)
    return f"{model}_prediction"


def available_cpu_count():
    """Return CPUs available to this process, respecting Linux CPU affinity."""
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return max(1, os.cpu_count() or 1)


def native_prediction_prefix(model):
    engine = engine_for_model(model)
    backend = model if engine in {"opendde", "colabfold_cuda"} else engine
    return f"{backend}_results_"


def native_prediction_dir(input_dir, out_dir, model):
    """Return the engine-native prediction directory for one input arm."""
    arm = Path(input_dir).stem
    prefix = native_prediction_prefix(model)
    return Path(out_dir) / f"{prefix}{arm}" / "predictions"


def inference_parameters(source):
    for root in (source.parent, source, source.parent.parent):
        path = root / "inference_parameters.json"
        if path.is_file():
            try:
                params = json.loads(path.read_text())
            except json.JSONDecodeError as exc:
                raise ValueError(f"Invalid inference metadata: {path}") from exc
            if not isinstance(params, dict):
                raise ValueError(f"Invalid inference metadata: {path}")
            return str(path.resolve()), params
    return None, {}


def checked_parameters(source, model):
    path, params = inference_parameters(source)
    recorded = params.get("model")
    if recorded is not None and recorded != model:
        raise ValueError(f"Native metadata at {path} records model={recorded}, "
                         f"not requested model={model}. Choose the matching model or a separate run directory.")
    return path, params


def _msa_query_sequence(path):
    """Return the first MSA sequence, stripped as Boltz interprets A3M rows."""
    path = Path(path)
    try:
        if path.suffix == ".a3m":
            with path.open() as handle:
                sequences = (
                    line.strip() for line in handle
                    if line.strip() and not line.startswith((">", "#"))
                )
                rows = list(sequences)
        elif path.suffix == ".csv":
            with path.open(newline="") as handle:
                reader = csv.DictReader(handle)
                if set(reader.fieldnames or ()) != {"key", "sequence"}:
                    raise ValueError(f"Invalid MSA CSV columns in {path}; expected key,sequence")
                rows = [str(row["sequence"]).strip() for row in reader if row["sequence"]]
        else:
            raise ValueError(f"Unsupported MSA file {path}; expected .a3m or .csv")
    except (OSError, UnicodeError, csv.Error) as exc:
        raise ValueError(f"Cannot read MSA {path}: {exc}") from None
    if not rows:
        raise ValueError(f"MSA contains no sequences: {path}")
    for row in rows:
        invalid = sorted({c for c in row if c != "-" and c.upper() not in _SEQUENCE_ALPHABETS["protein"]})
        if invalid:
            raise ValueError(f"Illegal MSA character(s) {invalid} in {path}")
    return "".join(c for c in rows[0] if c != "-" and not c.islower()).upper()


def preflight_prediction_inputs(input_dir, model, *, jobs=None):
    """Validate TF-DNA YAMLs and report their MSA mode before inference."""
    requires_msa = model_requires_msa(model)
    input_engine = engine_for_model(model.removesuffix("_cuda"))
    input_dir = Path(input_dir)
    yamls = sorted(input_dir.glob("*.yaml")) if input_dir.is_dir() else []
    if not yamls:
        raise ValueError(f"No .yaml prediction inputs found under {input_dir}")

    proteins = proteins_with_msa = 0
    msa_queries = {}
    hashes = {}
    for yaml_path in yamls:
        try:
            source = yaml_path.read_text()
            spec = yaml.safe_load(source)
        except (OSError, UnicodeError, yaml.YAMLError) as exc:
            raise ValueError(f"Cannot read prediction YAML {yaml_path}: {exc}") from None
        if not isinstance(spec, dict) or spec.get("version", 1) != 1:
            raise ValueError(f"Invalid version/schema in prediction YAML: {yaml_path}")
        entries = spec.get("sequences")
        if not isinstance(entries, list) or not entries:
            raise ValueError(f"Missing non-empty sequences list in {yaml_path}")

        seen_ids = set()
        chain_order = []
        alignment = None
        entity_counts = {"protein": 0, "dna": 0}
        dna_sequences = []
        for entry in entries:
            if not isinstance(entry, dict) or len(entry) != 1:
                raise ValueError(f"Each sequence entry must contain one entity in {yaml_path}")
            entity = next(iter(entry))
            if entity not in _SEQUENCE_ALPHABETS or not isinstance(entry[entity], dict):
                raise ValueError(f"BoltzScan predict supports only protein and DNA in {yaml_path}")
            payload = entry[entity]
            ids = payload.get("id")
            ids = [ids] if isinstance(ids, str) else ids
            if not isinstance(ids, list) or not ids or not all(isinstance(i, str) and i for i in ids):
                raise ValueError(f"Invalid {entity} chain id in {yaml_path}")
            if len(set(ids)) != len(ids) or seen_ids.intersection(ids):
                raise ValueError(f"Duplicate chain id in {yaml_path}: {ids}")
            seen_ids.update(ids)
            chain_order.extend((entity, name) for name in ids)

            sequence = payload.get("sequence")
            if not isinstance(sequence, str) or not sequence:
                raise ValueError(f"Missing {entity} sequence for chain {ids} in {yaml_path}")
            invalid = sorted(set(sequence).difference(_SEQUENCE_ALPHABETS[entity]))
            if invalid:
                raise ValueError(
                    f"Illegal {entity} character(s) {invalid} for chain {ids} in {yaml_path}"
                )
            entity_counts[entity] += len(ids)

            if entity != "protein":
                dna_sequences.extend([sequence] * len(ids))
                continue
            proteins += len(ids)
            if input_engine == "opendde" and set(sequence).intersection("JBZOU"):
                raise ValueError(f"{model} accepts only standard protein letters and X in {yaml_path}")
            msa = payload.get("msa")
            has_msa = isinstance(msa, str) and msa not in {"", "empty"}
            if not has_msa:
                if requires_msa:
                    raise ValueError(
                        f"{model} requires a local MSA for protein chain {ids} in {yaml_path}"
                    )
                continue
            msa_path = Path(msa)
            if not msa_path.is_file():
                raise ValueError(f"MSA file not found for protein chain {ids}: {msa_path}")
            if input_engine == "esmfold" and msa_path.suffix != ".a3m":
                raise ValueError(f"ESMFold2 MSA must be .a3m: {msa_path}")
            if input_engine == "opendde" and msa_path.suffix != ".a3m":
                raise ValueError(f"OpenDDE MSA must be .a3m: {msa_path}")
            if msa_path not in msa_queries:
                msa_queries[msa_path] = _msa_query_sequence(msa_path)
            if jobs is not None:
                if msa_path not in hashes:
                    hashes[msa_path] = sha256(msa_path)
                alignment = hashes[msa_path]
            query = msa_queries[msa_path]
            if query != sequence:
                raise ValueError(
                    f"Protein/MSA query mismatch in {yaml_path} chain {ids}: "
                    f"protein length {len(sequence)}, MSA query length {len(query)} ({msa_path})"
                )
            proteins_with_msa += len(ids)

        if entity_counts != {"protein": 1, "dna": 2}:
            raise ValueError(
                f"Prediction YAML must contain 1 protein and 2 DNA chains: {yaml_path}"
            )
        if engine_for_model(model) in {"boltz", "esmfold"} and chain_order != [
                ("protein", "A"), ("dna", "B"), ("dna", "C")]:
            raise ValueError(f"{model} scoring requires protein A followed by DNA B and C: {yaml_path}")
        if jobs is not None:
            jobs[yaml_path.stem] = fingerprint([source, alignment])
        reverse_complement = dna_sequences[0].translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
        if dna_sequences[1] != reverse_complement:
            raise ValueError(f"DNA chains are not reverse complements in {yaml_path}")

    msa_mode = (
        "MSA" if proteins_with_msa == proteins
        else "no-MSA" if proteins_with_msa == 0
        else "mixed"
    )
    print(
        f"Prediction preflight: model={model}; inputs={len(yamls)}; "
        f"proteins={proteins}; MSA mode={msa_mode} ({proteins_with_msa}/{proteins}); "
        "sequences valid"
    )
    return msa_mode


def _write_inference_parameters(metadata_dir, *, engine, model, input_dir,
                                output_dir, parameters, jobs):
    metadata_dir = Path(metadata_dir)
    metadata_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "engine": engine,
        "model": model,
        "input_dir": str(input_dir),
        "output_dir": str(output_dir),
        "msa_source": "input_yaml",
        "parameters": parameters,
    }
    manifest = metadata_dir / "inference_parameters.json"
    if jobs is not None:
        payload["input_sha256"] = jobs
        previous = read_manifest(manifest)
        if (metadata_dir / "processed").exists() or (output_dir.exists() and any(output_dir.iterdir())):
            if (previous.get("model") != model or previous.get("input_sha256") != jobs
                    or _model_parameters(previous.get("parameters", {})) != _model_parameters(parameters)):
                raise FileExistsError(f"Prediction inputs, weights or settings differ at {metadata_dir}. "
                                      "Use a new run directory.")
            if all(complete(output_dir / name, name) for name in jobs):
                print(f"Reusing {len(jobs)} completed {model} prediction(s)")
                return True
    write_manifest(manifest, payload)
    return False


def _model_parameters(parameters):
    return {k: v for k, v in parameters.items() if k not in {"num_workers", "preprocessing_threads"}}


def _runtime_environment(python_exe, source_dir, source_package, model):
    """Validate an inference runtime and put its local source first."""
    python_path = Path(python_exe)
    if not python_path.is_file():
        raise FileNotFoundError(
            f"{model} Python interpreter not found: {python_path}. "
            f"Set BOLTZSCAN_{'BOLTZ' if model.startswith('boltz') else 'ESMFOLD'}_PYTHON."
        )
    if not (source_dir / source_package).is_dir():
        raise FileNotFoundError(f"Local {model} source tree not found: {source_dir}")
    env = dict(os.environ)
    existing = env.get("PYTHONPATH")
    env["PYTHONPATH"] = (
        str(source_dir) if not existing else str(source_dir) + os.pathsep + existing
    )
    return env


def _python_module_available(python_exe, module, env):
    """Return whether an optional module imports in the selected runtime."""
    python_path = Path(python_exe).absolute()
    probe = subprocess.call(
        [str(python_path), "-c", f"import {module}"],
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return probe == 0


def run_boltz(input_dir, out_dir, model="boltz1_ode", seed=None, python_exe=None, *, jobs=None):
    if model not in _BOLTZ_MODELS:
        raise ValueError(f"Unsupported Boltz model: {model}")

    if model in {"boltz1_ode", "boltz2_ode"}:
        command_sampling_steps = _ODE_DEFAULT_SAMPLING_STEPS
        command_step_scale = _ODE_DEFAULT_STEP_SCALE
        configuration_source = f"boltzscan_{model}"
    else:
        command_sampling_steps = None
        command_step_scale = None
        configuration_source = "boltz_native_default"

    preprocessing_threads = available_cpu_count()
    py = _runtime_python(
        python_exe, "BOLTZSCAN_BOLTZ_PYTHON", "boltz"
    )
    env = _runtime_environment(py, _BOLTZ_SRC, "boltz", model)
    use_kernels = _python_module_available(py, "cuequivariance_ops_torch", env)
    kernel_source = (
        "cuequivariance_ops_torch"
        if use_kernels
        else "upstream_no_kernels_fallback"
    )
    if not use_kernels:
        print(
            "[predict:boltz] cuequivariance_ops_torch is unavailable; "
            "using the upstream --no_kernels fallback",
            file=sys.stderr,
        )
    native_result_dir = native_prediction_dir(input_dir, out_dir, model).parent
    checked_parameters(native_result_dir / "predictions", model)
    if _write_inference_parameters(
        native_result_dir, jobs=jobs,
        engine="boltz",
        model=model,
        input_dir=input_dir,
        output_dir=native_result_dir / "predictions",
        parameters={
            "configuration_source": configuration_source,
            "weights": boltz_weights(model),
            "sampling_steps": command_sampling_steps,
            "sampling_steps_source": configuration_source,
            "seed": seed,
            "seed_source": "explicit" if seed is not None else "native_default",
            "step_scale": command_step_scale,
            "step_scale_source": configuration_source,
            "write_full_pae": True,
            "preprocessing_threads": preprocessing_threads,
            "preprocessing_threads_source": "available_cpu_affinity",
            "num_workers": _BOLTZ_NUM_WORKERS,
            "num_workers_source": "boltzscan_internal_default",
            "use_kernels": use_kernels,
            "kernel_source": kernel_source,
            "override": False,
        },
    ):
        return 0
    input_dir = Path(input_dir)
    with tempfile.TemporaryDirectory(prefix="boltzscan-inputs-") as tmp:
        boltz_input = input_dir
        if input_dir.is_dir() and any(
            child.suffix.lower() not in {".yml", ".yaml"}
            for child in input_dir.iterdir()
        ):
            boltz_input = Path(tmp) / input_dir.name
            boltz_input.mkdir()
            for yaml_path in sorted(input_dir.glob("*.yaml")):
                (boltz_input / yaml_path.name).symlink_to(yaml_path.resolve())

        cmd = [py, str(_BOLTZ_WORKER), "predict", str(boltz_input),
               "--out_dir", str(out_dir), "--model", model,
               "--write_full_pae",
               "--preprocessing-threads", str(preprocessing_threads),
               "--num_workers", str(_BOLTZ_NUM_WORKERS)]
        if not use_kernels:
            cmd.append("--no_kernels")
        if seed is not None:
            cmd.extend(["--seed", str(seed)])
        if command_sampling_steps is not None:
            cmd.extend(["--sampling_steps", str(command_sampling_steps)])
        if command_step_scale is not None:
            cmd.extend(["--step_scale", str(command_step_scale)])
        print("[predict:boltz] " + " ".join(cmd), file=sys.stderr)
        return subprocess.run(cmd, env=env).returncode


def run_esmfold(input_dir, out_dir, seed=None, python_exe=None, log_output=False, *, jobs=None):
    py = _runtime_python(
        python_exe, "BOLTZSCAN_ESMFOLD_PYTHON", "esmfold2"
    )
    env = _runtime_environment(py, _ESM_SRC, "esm", "esmfold2")
    esmfold2_weights = env.get("BOLTZSCAN_ESMFOLD2_WEIGHTS", "biohub/ESMFold2")
    esmc_weights = env.get("BOLTZSCAN_ESMC_WEIGHTS", "biohub/ESMC-6B")
    ccd_path = env.get("ESMCFOLD_CCD_PATH")
    if ccd_path is None:
        local_ccd = Path(esmfold2_weights).expanduser() / "ccd.pkl"
        if local_ccd.is_file():
            ccd_path = str(local_ccd)
            env["ESMCFOLD_CCD_PATH"] = ccd_path
    if _write_inference_parameters(
        out_dir, jobs=jobs,
        engine="esmfold",
        model="esmfold2",
        input_dir=input_dir,
        output_dir=Path(out_dir) / "predictions",
        parameters={
            "configuration_source": "esmfold2_native_default",
            "seed": seed,
            "seed_source": "explicit" if seed is not None else "native_default",
            "deterministic": seed is not None,
            "deterministic_source": (
                "explicit_seed" if seed is not None else "native_default"
            ),
            "esmfold2_weights": esmfold2_weights,
            "esmc_weights": esmc_weights,
            "weight_versions": [weight_version(esmfold2_weights), weight_version(esmc_weights)],
            "ccd_path": ccd_path or "biohub/ESMFold2:ccd.pkl",
        },
    ):
        return 0
    cmd = [py, str(_ESMFOLD_WORKER), "--input-dir", str(input_dir),
           "--out-dir", str(out_dir),
           "--weights", esmfold2_weights,
           "--esmc-weights", esmc_weights]
    if seed is not None:
        cmd.extend(["--seed", str(seed)])
    print("[predict:esmfold] " + " ".join(cmd), file=sys.stderr)
    if log_output:
        # CommandLog tees Python streams to the invocation log. Stream the
        # worker's output through stderr as well so long refolds remain visible
        # in both the terminal and the same PLINK-style log.
        with subprocess.Popen(
            cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, errors="replace", bufsize=1,
        ) as process:
            for line in process.stdout:
                print(line, end="", file=sys.stderr, flush=True)
            return process.wait()
    return subprocess.run(cmd, env=env).returncode


def run_prediction(input_dir, out_dir, model="esmfold2", seed=None,
                   log_output=False):
    """Run one input directory through the selected public model."""
    engine = engine_for_model(model)
    jobs = {} if engine in {"esmfold", "boltz"} else None
    preflight_prediction_inputs(input_dir, model, jobs=jobs)
    if engine == "colabfold_cuda":
        from boltzscan.predict.colabfold_cuda import run_colabfold_cuda

        native_root = native_prediction_dir(input_dir, out_dir, model).parent
        return run_colabfold_cuda(input_dir, native_root, model=model, seed=seed)
    if engine == "esmfold":
        native_root = native_prediction_dir(input_dir, out_dir, model).parent
        status = run_esmfold(input_dir=input_dir, out_dir=native_root, seed=seed,
                             log_output=log_output, jobs=jobs)
    elif engine == "opendde":
        from boltzscan.predict.opendde import run_opendde

        native_root = native_prediction_dir(input_dir, out_dir, model).parent
        return run_opendde(input_dir, native_root, model=model, seed=seed)
    else:
        status = run_boltz(input_dir=input_dir, out_dir=out_dir, model=model, seed=seed, jobs=jobs)
    directory = native_prediction_dir(input_dir, out_dir, model)
    record_downloaded_weights(directory.parent)
    if not status:
        missing = [name for name in jobs if not complete(directory / name, name)]
        if missing:
            raise RuntimeError(f"{model} missing {len(missing)}/{len(jobs)} predictions: {missing[:5]}")
    return status
