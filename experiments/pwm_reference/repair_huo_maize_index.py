"""Index the published Huo maize ampDAP-seq proteins in an expanded PWM reference."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import gzip
import json
import re
import shutil

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Data.CodonTable import TranslationError
from Bio.Seq import Seq
from openpyxl import load_workbook

from boltzscan.pwmmap.archive import validate_runtime_store
from boltzscan.pwmmap.pfam import sha256_file
from experiments.pwm_reference.merge_public_pwms import (
    Motif,
    Protein,
    extend_index,
    incremental_clusters,
    parse_meme,
    read_tsv,
    write_tsv,
)


SOURCE = "huo_maize"
MODELS = "b73_v4_proteins.fa.gz"
GENE_DATA = "b73_v4_gene_data.txt.gz"
MAIZEGDB = "https://download.maizegdb.org/Zm-B73-REFERENCE-GRAMENE-4.0/"
SUPPLEMENT = "https://ars.els-cdn.com/content/image/1-s2.0-S1674205225002758"
V5_CROSS_REFERENCE = {"Zm00001eb060230": "Zm00001d034386"}


def normal(value):
    return re.sub(r"[^A-Z0-9]", "", str(value).upper())


def tf_key(symbol, family):
    alias = re.sub(r"_rep\d+$", "", str(symbol), flags=re.IGNORECASE)
    return re.sub(r"^X(?=\d)", "", normal(alias)), normal(family)


def sheet_rows(path, columns, end=None):
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        yield from workbook.worksheets[0].iter_rows(
            min_row=3, max_row=end, max_col=columns, values_only=True,
        )
    finally:
        workbook.close()


def assay_tables(raw):
    loci = defaultdict(set)
    for locus, family, symbol in sheet_rows(raw / "huo_supplementary_table5.xlsx", 3, 515):
        if locus:
            loci[tf_key(symbol, family)].add(locus)
    clones = defaultdict(set)
    for symbol, family, locus, transcript, coding_sequence in sheet_rows(
        raw / "huo_supplementary_table3.xlsx", 5,
    ):
        if transcript and isinstance(coding_sequence, str):
            cds = "".join(coding_sequence.split()).upper()
            clones[locus, tf_key(symbol, family)].add((transcript, cds))
    return loci, clones


def reference_sequences(raw, genes):
    canonical = {}
    with gzip.open(raw / GENE_DATA, "rt") as handle:
        table = csv.DictReader(handle, delimiter="\t")
        table.fieldnames = [name.strip() for name in table.fieldnames]
        for row in table:
            locus = row["gene_model"].strip()
            if locus in genes:
                canonical[locus] = row["canonical_transcript_name"].strip()
    proteins = defaultdict(dict)
    with gzip.open(raw / MODELS, "rt") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            locus = re.search(r"\bgene:(\S+)", record.description)
            if locus and locus[1] in genes:
                transcript = re.search(r"\btranscript:(\S+)", record.description)[1]
                proteins[locus[1]][transcript] = Protein(
                    record.id, str(record.seq).rstrip("*"), "MaizeGDB B73 v4",
                )
    return canonical, proteins


def reference_match(protein, cds):
    partial = Seq(cds[:len(cds) // 3 * 3]).translate()
    if not partial or not protein:
        return False
    aligner = PairwiseAligner(
        mode="global", match_score=2, mismatch_score=-1,
        open_gap_score=-10, extend_gap_score=-0.5,
    )
    counts = aligner.align(protein.sequence, str(partial).rstrip("*"))[0].counts()
    return counts.identities / max(len(partial), len(protein.sequence)) >= 0.80


def choose_protein(clones, canonical, reference):
    if len(clones) != 1:
        return None, "conflicting_clones" if clones else "no_clone", ""
    transcript, cds = next(iter(clones))
    try:
        sequence = str(Seq(cds).translate(cds=True))
    except TranslationError:
        sequence = ""
    if sequence and "X" not in sequence:
        protein = Protein(transcript, sequence, "Huo supplement Table 3 cloned transcript")
        return protein, "published_clone", transcript
    protein = reference.get(transcript) or reference.get(canonical)
    if reference_match(protein, cds):
        return protein, "B73_reference_for_incomplete_clone", transcript
    return None, "unresolved_incomplete_clone", transcript


def source_motifs(base, raw, records):
    loci, clones = assay_tables(raw)
    b73_genes = {V5_CROSS_REFERENCE.get(gene, gene) for values in loci.values() for gene in values}
    canonical, references = reference_sequences(raw, b73_genes)
    motifs, audit = [], []
    for row in records:
        motif_id = row["canonical_motif_id"]
        path = base / "motif_store/meme" / (motif_id + ".meme")
        (_, matrix, sites), = parse_meme(path.read_text())
        key = tf_key(row["tf"], row["family"])
        source_locus, = loci[key]
        locus = V5_CROSS_REFERENCE.get(source_locus, source_locus)
        candidates = clones[source_locus, key]
        protein, evidence, trial = choose_protein(
            candidates, canonical.get(locus), references[locus],
        )
        motifs.append(Motif(
            motif_id, SOURCE, row["source_id"], row["tf"], row["species"], row["family"],
            row["assay"], row["source_url"], row["evidence"], row["upstream_source"],
            row["upstream_id"], matrix, sites, (protein,) if protein else (),
        ))
        audit.append(dict(
            motif_id=motif_id, tf=row["tf"], family=row["family"], source_locus=source_locus,
            b73_v4_locus=locus,
            reported_transcripts=trial or ";".join(sorted({tx for tx, _ in candidates})),
            protein=protein.accession if protein else "", protein_evidence=evidence,
        ))
    return motifs, audit


def repair(base, raw, stage, cpu, tomtom):
    records = read_tsv(base / "public_pwm_catalog.tsv")
    source_records = [row for row in records if row["source"] == SOURCE and row["status"] == "added"]
    motifs, audit = source_motifs(base, raw, source_records)
    if len({r["motif_id"] for r in audit}) != len(audit) or len(audit) != 271:
        raise ValueError("Huo matrix count differs from the expanded reference")

    for name in ("ref_index.tsv", "ref_dbd.fasta", "ref_proteins.fasta", "motif_clusters.tsv"):
        shutil.copy2(base / name, stage / name)
    for dirname in ("motif_store", "pfam"):
        shutil.copytree(base / dirname, stage / dirname)
    aliases = {
        m.motif_id: ("existing_source_motif", m.motif_id, m.motif_id) for m in motifs
    }
    linked, dbd_rows, n_proteins = extend_index(base, stage, motifs, {}, aliases, cpu, "public_huo")

    stages = defaultdict(set)
    for row in read_tsv(stage / "ref_index.tsv"):
        if row["ref_id"].startswith("public_huo:"):
            for motif in row["motif_ids"].split(";"):
                stages[motif].add(row["pfam_acc"])
    for row in audit:
        motif_id = row["motif_id"]
        row["pfam"] = ";".join(sorted(stages[motif_id]))
        row["dbd_indexed"] = motif_id in linked
    write_tsv(stage / "huo_maize_dbd_audit.tsv", audit[0].keys(), audit)
    print(f"Huo Pfam scan indexed {len(linked)}/{len(audit)} matrices ({dbd_rows} domain rows).", flush=True)

    incremental_clusters(base, stage, linked, cpu, tomtom)
    details = {row["motif_id"]: row for row in audit}
    for row in source_records:
        entry = details[row["canonical_motif_id"]]
        row["linked_proteins"] = entry["protein"]
        row["canonical_has_new_dbd"] = entry["dbd_indexed"]
    write_tsv(stage / "public_pwm_catalog.tsv", records[0].keys(), records)

    manifest = json.loads((base / "build_manifest.json").read_text())
    source_summary = next(x for x in manifest["by_source"] if x["source"] == SOURCE)
    source_summary["new_matrices_with_dbd"] += len(linked)
    write_tsv(stage / "public_import_summary.tsv", source_summary.keys(), manifest["by_source"])
    manifest.update(
        parent_reference=str(base.resolve()),
        parent_index_sha256=sha256_file(base / "ref_index.tsv"),
        n_with_seq=manifest["n_with_seq"] + n_proteins,
        n_dbd=manifest["n_dbd"] + dbd_rows,
        added_matrices_with_dbd=manifest["added_matrices_with_dbd"] + len(linked),
        huo_repair=dict(
            reviewed=len(audit), indexed=len(linked), added_domain_rows=dbd_rows,
            protein_evidence=dict(Counter(r["protein_evidence"] for r in audit)),
            clone_source=f"{SUPPLEMENT}-mmc4.xlsx", motif_source=f"{SUPPLEMENT}-mmc6.xlsx",
            reference_source=MAIZEGDB,
            inputs={path.name: sha256_file(path) for path in sorted(raw.iterdir()) if path.is_file()},
        ),
    )
    (stage / "build_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    runtime = validate_runtime_store(stage)
    if runtime["n_meme_motifs"] != manifest["scan_ready_motifs"]:
        raise ValueError("PWM matrix count changed during an index-only repair")
    print(json.dumps(manifest["huo_repair"], indent=2), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cpu", type=int, default=8)
    parser.add_argument("--tomtom")
    args = parser.parse_args()
    if args.output.exists():
        parser.error(f"Refusing to overwrite {args.output}")
    with TemporaryDirectory(dir=args.output.parent, prefix=".huo-dbd-") as directory:
        stage = Path(directory) / "refs"
        stage.mkdir()
        repair(args.base, args.raw, stage, args.cpu, args.tomtom)
        stage.rename(args.output)


if __name__ == "__main__":
    main()
