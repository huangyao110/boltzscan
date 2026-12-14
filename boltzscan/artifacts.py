"""Small, content-addressed run manifests and atomic file publication."""

from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
import tempfile


def archive_outputs(run, paths):
    """Move superseded generated outputs aside, never delete user files."""
    existing = [p for p in paths if p.exists() or p.is_symlink()]
    if existing:
        history = run / '.history'
        history.mkdir(exist_ok=True)
        destination = Path(tempfile.mkdtemp(dir=history, prefix='previous-'))
        print(f'Inputs changed. Preserving previous outputs in {destination}')
        for path in existing:
            path.rename(destination / path.name)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fingerprint(data):
    return hashlib.sha256(json.dumps(data, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def files_digest(root, pattern):
    root = Path(root)
    return fingerprint({str(p.relative_to(root)): sha256(p) for p in root.glob(pattern) if p.is_file()})


def read_manifest(path):
    try:
        data = Path(path).read_bytes()
        value = json.loads(data)
    except (FileNotFoundError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


@contextmanager
def atomic_path(path):
    """Keep the original suffixes for libraries that infer compression from them."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent, prefix=".writing-") as temp:
        staged = Path(temp) / path.name
        yield staged
        staged.replace(path)


def write_manifest(path, data):
    with atomic_path(path) as staged:
        staged.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def read_table(path, **kwargs):
    """Preserve FASTA identifiers and sequences such as 001, NA and NULL."""
    import pandas as pd

    fields = ("gene_id", "family", "dna_id", "sequence_name", "motif_id", "tf_name", "species_tf", "ref_id", "TF", "TG",
              "model_id", "candidate_id", "tf_seq", "canonical_dsdna", "extracted_motif_seq")
    return pd.read_csv(path, dtype=dict.fromkeys(fields, str), keep_default_na=False,
                       na_values=[""], **kwargs)
