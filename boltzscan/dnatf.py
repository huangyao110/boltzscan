"""DNA queries use the same two candidate tables as conventional promoter runs."""

from pathlib import Path
import shutil

import pandas as pd

from boltzscan.artifacts import archive_outputs, atomic_path, read_manifest, read_table, write_manifest
from boltzscan.fimocistarget.runner import (
    FimoScanSummary, MODEL_SCAN_FILENAME, NoMotifHits, PROMOTER_SCAN_FILENAME,
    RAW_FIMO_FILENAME, run_fimo_scan,
)
from boltzscan.toolchain import resolve_executable
from boltzscan.utils.boltz_input import _read_fasta_to_str, _stable_id, collapse_model_inputs


def check_fasta(path, *, dna=False):
    records = _read_fasta_to_str(path)
    if not records:
        raise ValueError(f"No FASTA records in {path}")
    alphabet = set("ACGTN" if dna else "ARNDCEQGHILKMFPSTWYVXJBZOU")
    for name, sequence in records.items():
        sequence = sequence.upper()
        invalid = sorted(set(sequence) - alphabet)
        if not name or not sequence or invalid:
            raise ValueError(f"Invalid or empty FASTA record {name!r} in {path}. Invalid letters {invalid}")
        records[name] = sequence
    return records


def database_mapping(db, run):
    """Read motifs in place. Keep a local copy of annotations needed by reports."""
    pwm = run / "pwm"
    for name in ("tf_annotation.tsv", "map_report.tsv", "manifest.json"):
        with atomic_path(pwm / name) as target:
            shutil.copyfile(db.root / name, target)
    return db.root / "meme", db.root / "tf2pwms.json", None


def _families(run, domtbl):
    annotation = run / "pwm/tf_annotation.tsv"
    if annotation.is_file():
        table = read_table(annotation, sep="\t")
        return dict(zip(table.gene_id, table.family.fillna("Unknown")))
    if domtbl is not None and domtbl.is_file():
        from boltzscan.utils.find_tf import assign_family, parse_domtbl

        domains, _ = parse_domtbl(domtbl)
        return {name: assign_family(hits)[0] or "Unknown" for name, hits in domains.items()}
    return {}


def scan_dna(*, db, all_tfs, domtbl, **options):
    """Record every DNA ID, even those with no hits in a mixed query."""
    directory = Path(options["output_dir"])
    directory.mkdir(parents=True, exist_ok=True)
    molecules = check_fasta(options["target_fasta"], dna=True)
    proteins = check_fasta(options["tf_fasta"])
    options["keep_positions"] = True
    if db:
        options["pwm2tf"] = read_manifest(db.root / "pwm2tfs.json")
        if not options["pwm2tf"] and not all_tfs:
            raise ValueError("No mapped PWMs in this TF database. Use --all-tfs for fixed fragments.")
    support_status = "screened"
    if all_tfs:
        # Only annotate fragments when a precomputed index is available.
        # No motif evidence can drop a requested TF or shorten a fragment.
        support, support_status = _fragment_support(options, molecules)
        if support is None:
            previous = directory / "motif_support"
            if previous.is_dir() and any(previous.iterdir()):
                archive_outputs(directory.parent, [previous])
            print(f"Motif evidence: {support_status}. Retaining all TFs.")
        summary = _fixed_fragments(directory, molecules, proteins, support)
    else:
        if not _valid_background(molecules):
            raise ValueError("FIMO needs both AT and GC bases across the input. "
                             "For fixed fragments use --all-tfs.")
        summary = run_fimo_scan(**options)
    metadata = {
        "lengths": {name: len(seq) for name, seq in molecules.items()},
        "families": _families(directory.parent, domtbl),
        "mode": "all-tfs" if all_tfs else "motif",
        "motif_evidence": support_status,
        "n_tfs": len(proteins),
        "n_eligible_tfs": len(proteins) if all_tfs else len(read_manifest(options["tf2pwms_path"])),
    }
    write_manifest(directory / "dna_queries.json", metadata)
    print(f"DNA records: {len(molecules)} • Eligible TFs: {metadata['n_eligible_tfs']}/{len(proteins)}")
    return summary


def _valid_background(molecules):
    # FIMO symmetrizes A/T and C/G and cannot accept a zero probability.
    bases = set()
    for seq in molecules.values():
        bases.update(seq)
        if bases.intersection("AT") and bases.intersection("CG"):
            return True
    return False


def _fragment_support(options, molecules):
    if not options.get("pwm2tf"):
        return None, "no mapped motifs supplied"
    if not _valid_background(molecules):
        return None, "undefined FIMO background"
    if not resolve_executable("fimo"):
        return None, "FIMO unavailable"
    directory = Path(options["output_dir"]) / "motif_support"
    try:
        evidence = run_fimo_scan(**{**options, "output_dir": directory})
    except NoMotifHits:
        return None, "no motif hits"
    return read_table(evidence.promoter_level), "screened"


def _fixed_fragments(directory, molecules, proteins, support):
    """Make one candidate per DNA and TF. Coordinates describe the input span."""
    rows = pd.DataFrame({
        "sequence_name": list(molecules), "extracted_motif_seq": list(molecules.values()),
    }).merge(pd.DataFrame({"tf_name": list(proteins), "tf_seq": list(proteins.values())}), how="cross")
    rows["start"] = 1
    rows["stop"] = rows["extracted_motif_seq"].str.len()
    rows["strand"] = "."
    rows["candidate_id"] = [
        _stable_id("candidate", "fragment", name, tf, molecules[name])
        for name, tf in zip(rows.sequence_name, rows.tf_name)
    ]
    if support is not None:
        keys = ["sequence_name", "tf_name"]
        evidence = support.sort_values(["pvalue", "candidate_id"]).drop_duplicates(keys)
        evidence = evidence[keys + ["motif_id", "pvalue", "start", "stop", "strand"]]
        rows = rows.merge(evidence.rename(columns={field: "motif_" + field
                          for field in ("start", "stop", "strand")}), on=keys, how="left",
                          validate="one_to_one")
    else:
        rows["motif_id"] = None
        rows["pvalue"] = None
    rows, models, _ = collapse_model_inputs(rows)
    mapping = directory / PROMOTER_SCAN_FILENAME
    jobs = directory / MODEL_SCAN_FILENAME
    for path, frame in ((mapping, rows.drop(columns="tf_seq")), (jobs, models)):
        with atomic_path(path) as staged:
            frame.to_csv(staged, index=False)
    return FimoScanSummary(directory, directory / "motif_support" / RAW_FIMO_FILENAME,
                           mapping, jobs, len(support) if support is not None else 0,
                           len(rows), len(models), False)
