"""BoltzScan additions for shared, immutable single-protein alignments."""

import fcntl
from functools import lru_cache
import hashlib
from pathlib import Path
import tempfile

from boltz.data.parse.a3m import parse_a3m
from boltz.data.parse.csv import parse_csv
from boltz.data.types import MSA


@lru_cache(maxsize=128)
def _alignment_key(path, version, max_seqs):
    # version invalidates the in-process file hash when the source changes.
    digest = hashlib.sha256(f"msa-v1:{path.suffix}:{max_seqs}:taxonomy=None".encode())
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return "msa_" + digest.hexdigest()


def processed_msa_id(path: Path, directory: Path, max_seqs: int) -> str:
    """Parse once across preprocessing workers and publish a complete NPZ."""
    if path.suffix not in {".a3m", ".csv"}:
        raise ValueError(f"Unsupported MSA format: {path}")
    stat = path.stat()
    key = _alignment_key(path, (stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns), max_seqs)
    target = directory / f"{key}.npz"
    if target.is_file():
        return key
    with (directory / f".{key}.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not target.is_file():
            if path.suffix == ".a3m":
                msa = parse_a3m(path, taxonomy=None, max_seqs=max_seqs)
            else:
                msa = parse_csv(path, max_seqs=max_seqs)
            with tempfile.TemporaryDirectory(dir=directory) as work:
                staged = Path(work) / target.name
                msa.dump(staged)
                staged.replace(target)
    return key


@lru_cache(maxsize=2)
def load_msa(path: Path) -> MSA:
    """Bound decompressed alignment reuse to two entries per data worker."""
    msa = MSA.load(path)
    for array in (msa.sequences, msa.residues, msa.deletions):
        array.setflags(write=False)
    return msa
