"""Probe the selected inference runtime without loading model weights."""

import ctypes
from pathlib import Path
import subprocess
import tempfile

from boltzscan.predict.runners import (
    _BOLTZ_SRC, _ESM_SRC, _runtime_environment, _runtime_python, engine_for_model,
)


def _probe(command, hint, *, env=None, timeout=90):
    try:
        result = subprocess.run(command, env=env, capture_output=True, text=True,
                                errors="replace", timeout=timeout)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"Backend check timed out: {command[0]}. {hint}") from exc
    except OSError as exc:
        raise RuntimeError(f"Cannot start {command[0]}: {exc}. {hint}") from exc
    if result.returncode:
        output = (result.stderr.strip() or result.stdout.strip()).splitlines()
        detail = output[-1] if output else f"exit code {result.returncode}"
        raise RuntimeError(f"{command[0]}: {detail}. {hint}")


def _check_cuda_device():
    try:
        driver = ctypes.CDLL("libcuda.so.1")
        count = ctypes.c_int()
        if driver.cuInit(0) == 0 and driver.cuDeviceGetCount(ctypes.byref(count)) == 0 and count.value:
            return
    except OSError:
        pass
    raise RuntimeError("No visible NVIDIA CUDA device. Check the NVIDIA driver and CUDA_VISIBLE_DEVICES.")


def _memory_summary():
    try:
        probe = subprocess.run(
            ["nvidia-smi", "--query-gpu=index,memory.free,memory.total", "--format=csv,noheader,nounits"],
            capture_output=True, text=True, timeout=4, check=True,
        )
        cards = []
        for line in probe.stdout.splitlines():
            index, free, total = (int(n) for n in line.split(","))
            cards.append(f"GPU {index} free {free}/{total} MiB")
        return ", ".join(cards) or "memory unknown"
    except (OSError, ValueError, subprocess.SubprocessError):
        return "memory unknown"


def check_backend(model, *, read_only=False):
    engine = engine_for_model(model)
    if engine == "colabfold_cuda":
        from boltzscan.predict.colabfold_cuda import cuda_runtime

        executable, flags = cuda_runtime(model)
        _probe([str(executable), "--help"], "Check the colabfold-cuda build and shared libraries.")
        _check_cuda_device()
        from boltzscan.predict.provenance import cuda_weights

        folder = Path(next(f.split("=", 1)[1] for f in flags if f.startswith("--weights-dir=")))
        weights = cuda_weights(model, folder)
        local = ", ".join(name for name, info in weights.items() if info) or "none detected"
        return f"{executable}, local weight files: {local}, {_memory_summary()}"
    if engine == "opendde":
        from boltzscan.predict.opendde import _runtime_command, opendde_settings

        data, checkpoint, device = opendde_settings(model)
        with tempfile.TemporaryDirectory() as stage:
            command, runtime = _runtime_command(Path(stage), data, device)
            if "docker_image" in runtime:
                image = runtime["docker_image"]
                if read_only:
                    command.insert(2, "--pull=never")
                hint = f"Check Docker and GPU access and pull the image with `docker pull {image}`."
                _probe([*command, "pred", "--help"], hint, timeout=90 if read_only else None)
                return f"Docker ({image}), {checkpoint}"
            _probe([*command, "pred", "--help"],
                   "Set BOLTZSCAN_OPENDDE_EXECUTABLE to the OpenDDE 2.0 CLI.")
            return f"{command[0]}, {checkpoint}"

    if engine == "boltz":
        extra, variable, source, package = "boltz", "BOLTZSCAN_BOLTZ_PYTHON", _BOLTZ_SRC, "boltz"
        imports = ("from boltz.main import predict\n"
                   "from pytorch_lightning.accelerators import CUDAAccelerator, MPSAccelerator\n"
                   "if not (CUDAAccelerator.is_available() or MPSAccelerator.is_available()):\n"
                   "    raise RuntimeError('Boltz requires a GPU visible to its Python runtime')")
    else:
        extra, variable, source, package = "esmfold2", "BOLTZSCAN_ESMFOLD_PYTHON", _ESM_SRC, "esm"
        imports = ("from transformers.models.esmfold2.modeling_esmfold2 import ESMFold2Model\n"
                   "from esm.models.esmfold2.processor import ESMFold2InputBuilder")
    python = _runtime_python(None, variable, extra)
    env = _runtime_environment(python, source, package, model)
    _probe([python, "-c", imports],
           f"Install the runtime with `python -m pip install '.[{extra}]'` from the checkout "
           f"or set {variable} to its interpreter.", env=env)
    return str(python)
