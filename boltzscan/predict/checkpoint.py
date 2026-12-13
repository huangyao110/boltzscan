"""Recover individual jobs while exposing only complete prediction directories."""

from contextlib import contextmanager
import fcntl
from pathlib import Path
import tempfile

from boltzscan.artifacts import read_manifest, write_manifest
from boltzscan.predict.scoring_files import complete


@contextmanager
def checkpoint(output, prepared, metadata, names):
    """Serialise writers, check provenance, and retain work after failures."""
    pending = output.with_name(f".{output.name}.pending")
    lock = output.with_name(f".{output.name}.lock")
    model = metadata["model"]
    with lock.open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        existing = output if output.exists() else pending
        manifest = "inference_parameters.json"
        if existing.exists():
            if read_manifest(existing / manifest) != metadata:
                raise FileExistsError(f"Different or incomplete {model} results at {existing}. "
                                      "Use a new run directory.")
            if existing == output:
                if not all(complete(output / "predictions" / name, name) for name in names):
                    raise FileExistsError(f"Incomplete {model} results at {output}")
                print(f"Reusing {len(names)} completed {model} prediction(s)")
                yield None
                return
        else:
            write_manifest(prepared / manifest, metadata)
            prepared.rename(pending)
        (pending / "predictions").mkdir(exist_ok=True)
        yield pending


def publish_arm(stage, output, names):
    missing = [name for name in names if not complete(stage / "predictions" / name, name)]
    if missing:
        raise RuntimeError(f"Incomplete predictions: {missing[:5]}")
    stage.rename(output)


@contextmanager
def job_output(stage, name):
    with tempfile.TemporaryDirectory(dir=stage) as work:
        result = Path(work) / "prediction"
        yield result
        if not complete(result, name):
            raise ValueError(f"Incomplete scoring files for {name}")
        result.rename(stage / "predictions" / name)
