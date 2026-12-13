"""Record the installed model revision without reading gigabytes of weights per run."""

import os
from pathlib import Path

from boltzscan.artifacts import fingerprint, read_manifest, sha256, write_manifest


def weight_version(source):
    """Use immutable hub revision IDs or local checkpoint file metadata."""
    path = Path(source).expanduser()
    if path.is_file():
        stat = path.stat()
        return [str(path.resolve()), stat.st_size, stat.st_mtime_ns]
    if path.is_dir():
        files = {}
        for item in path.iterdir():
            if item.is_file() and (item.name == ".source" or item.suffix in {
                    ".pt", ".bin", ".ckpt", ".zst", ".safetensors", ".npz", ".pkl", ".json"}):
                stat = item.stat()
                files[item.name] = [stat.st_size, stat.st_mtime_ns]
                if item.name == ".source" or item.name == "config.json":
                    files[item.name].append(sha256(item))
        return [str(path.resolve()), fingerprint(files)] if files else None
    if not path.is_absolute():
        home = Path(os.getenv("HF_HOME", "~/.cache/huggingface")).expanduser()
        hub = Path(os.getenv("HF_HUB_CACHE", home / "hub"))
        revision = hub / ("models--" + str(source).replace("/", "--")) / "refs/main"
        if revision.is_file():
            return [str(source), revision.read_text().strip()]
    return None


def boltz_weights(model):
    directory = Path(os.environ.get("BOLTZ_CACHE", "~/.boltz")).expanduser()
    return weight_version(directory / f"{model.removesuffix('_ode')}_conf.ckpt")


def cuda_weights(model, directory):
    names = {
        "boltz2_cuda": ("boltz2",),
        "esmfold2_cuda": ("esmfold2", "esmc"),
        "opendde_v2_cuda": ("opendde_v2",),
    }
    return {name: weight_version(directory / ("af3am-" + name)) for name in names[model]}


def record_downloaded_weights(directory, *, cuda_dir=None):
    """Fill missing revisions after first-run downloads, including partial runs."""
    manifest = directory / "inference_parameters.json"
    metadata = read_manifest(manifest)
    params = metadata.get("parameters", {})
    model = metadata.get("model")
    engine = metadata.get("engine")
    if engine == "colabfold_cuda" and cuda_dir is not None:
        versions = params["weights"]
        if all(versions.values()):
            return
        current = cuda_weights(model, cuda_dir)
        params["weights"] = {k: v or current[k] for k, v in versions.items()}
    elif engine == "boltz" and params.get("weights") is None:
        params["weights"] = boltz_weights(model)
    elif engine == "esmfold" and None in params.get("weight_versions", []):
        params["weight_versions"] = [
            v or weight_version(params[key])
            for v, key in zip(params["weight_versions"], ("esmfold2_weights", "esmc_weights"))
        ]
    else:
        return
    write_manifest(manifest, metadata)
