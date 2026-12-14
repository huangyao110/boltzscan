"""Portable TF libraries. The alignment cache is separate from the immutable index."""

from dataclasses import dataclass
import json
from pathlib import Path
import shutil
import tempfile

from boltzscan.artifacts import files_digest, read_manifest, sha256, write_manifest
from boltzscan.pwmmap.pfam import resolve_runtime_pfam
from boltzscan.utils.boltz_input import _invert_tf2pwms, _read_fasta_to_str
from boltzscan.utils.find_tf import find_transcription_factors


_FILES = ("tf_proteins.fasta", "tf_annotation.tsv", "tf2pwms.json", "pwm2tfs.json",
          "map_report.tsv", "pwm_mapping.json")


@dataclass(frozen=True)
class TfDatabase:
    root: Path
    manifest: dict

    @property
    def fasta(self):
        return self.root / "tf_proteins.fasta"


def _checksums(root):
    return {**{name: sha256(root / name) for name in _FILES},
            "meme": files_digest(root / "meme", "*.meme")}


def load_tfdb(path):
    root = Path(path).expanduser().resolve()
    manifest = read_manifest(root / "manifest.json")
    if manifest.get("format") != "boltzscan-tfdb-1":
        raise ValueError(f"Invalid TF database at {root}. Create one with boltzscan build-tfdb.")
    if _checksums(root) != manifest.get("checksums"):
        raise ValueError(f"TF database changed or incomplete at {root}. Rebuild it in a new directory.")
    return TfDatabase(root, manifest)


def build_tfdb(output, *, proteins=None, tf=None, refs=None, pfam=None, cpu=8,
               exclude_species=(), clustered=True):
    """Classify the proteome once and reuse its domain hits for PWM transfer."""
    from boltzscan.tfdna import _normalise_excluded_species, _resolve_pwm_inputs

    if bool(proteins) == bool(tf):
        raise ValueError("Supply one of --proteins or --tf")
    if cpu < 1:
        raise ValueError("--cpu must be positive")
    source = Path(proteins or tf)
    output = Path(output).expanduser().absolute()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise FileExistsError(f"Choose a new or empty database directory. Already in use: {output}")
    sequences = _read_fasta_to_str(source)
    if not sequences or not all(sequences.values()):
        raise ValueError(f"Missing or empty protein records in {source}")
    output.parent.mkdir(parents=True, exist_ok=True)
    excluded = _normalise_excluded_species(exclude_species)
    pfam = resolve_runtime_pfam(refs, explicit=pfam)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".tfdb-") as tmp:
        work = Path(tmp)
        db = work / "index"
        db.mkdir()
        annotation = find_transcription_factors(source, work, pfam=pfam, cpu=cpu)
        if proteins and not annotation.n_tf:
            raise ValueError(f"No plant TFs identified in {source}. Use --tf for known TFs.")
        fasta = db / "tf_proteins.fasta"
        # Explicit panels must retain TFs without a recognized family or PWM.
        shutil.copyfile(source if tf else annotation.tf_fasta, fasta)
        shutil.copyfile(annotation.annotation_tsv, db / "tf_annotation.tsv")
        if tf:
            assigned = {line.split("\t")[0] for line in annotation.annotation_tsv.read_text().splitlines()[1:]}
            with (db / "tf_annotation.tsv").open("a") as handle:
                for name in sorted(sequences.keys() - assigned):
                    handle.write(f"{name}\tUnknown\t\t\t\t\n")

        _resolve_pwm_inputs(
            tf_fasta=fasta, out_dir=work, refs=refs, pfam=pfam, domtbl=annotation.domtbl,
            exclude_species=excluded, collapse_clusters=clustered, cpu=cpu, reuse=False,
        )
        for name in ("meme", "tf2pwms.json", "map_report.tsv", "pwm_mapping.json"):
            (work / "pwm" / name).rename(db / name)
        mapping = json.loads((db / "tf2pwms.json").read_text())
        reverse = _invert_tf2pwms(mapping)
        write_manifest(db / "pwm2tfs.json", reverse)
        (db / "msa").mkdir()
        manifest = {
            "format": "boltzscan-tfdb-1", "source_sha256": sha256(source),
            "source_type": "tf" if tf else "proteome", "n_tfs": len(sequences) if tf else annotation.n_tf,
            "n_mapped": len(mapping), "n_motifs": len(reverse), "pwm_clustered": clustered,
            "exclude_species": excluded, "pfam_sha256": sha256(pfam), "checksums": _checksums(db),
        }
        write_manifest(db / "manifest.json", manifest)
        db.rename(output)
    print(f"TF database {output} • {manifest['n_tfs']} TFs, {len(mapping)} mapped, {len(reverse)} motifs")
    if not mapping:
        print("No mapped motifs. Use --all-tfs to screen fixed DNA fragments.")
    return TfDatabase(output, manifest)
