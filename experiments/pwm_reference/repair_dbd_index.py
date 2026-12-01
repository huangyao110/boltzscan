"""Build an extended PWM reference from archived, accession-level domain evidence."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
import re
import shutil
from tempfile import TemporaryDirectory

from Bio import SeqIO

from boltzscan.pwmmap.cluster import cluster_reference_motifs
from boltzscan.pwmmap.dbd import extract_dbds
from boltzscan.pwmmap.pfam import extract_runtime_pfam, sha256_file

# Exact Pfam accessions for recognizable sequence-specific DNA-binding domains.
# Broad DNA-binding GO annotations are used for review, not as the transfer list.
EXTENDED_DBD_FAMILIES = {
    "PF00105": "Nuclear receptor",
    "PF00178": "ETS",
    "PF00250": "Forkhead",
    "PF00292": "Paired box",
    "PF00505": "HMG-box",
    "PF00554": "Rel homology",
    "PF00605": "IRF",
    "PF00751": "DM",
    "PF00853": "Runt",
    "PF01342": "SAND",
    "PF02257": "RFX",
    "PF02864": "STAT",
    "PF03131": "Maf bZIP",
    "PF03299": "TFAP2",
    "PF04082": "Fungal Zn(II)2Cys6 transcription factor",
    "PF09011": "HMG-box",
}


def index_rows(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def names_key(value):
    return re.sub(r"[^a-z0-9]", "", value.casefold())


def taxon_key(value):
    return " ".join(value.casefold().replace("_", " ").split())


def read_reference_metadata(source):
    metadata = {}
    cisbp_jaspar_links = set()
    path = source / "cisbp/tf_information/TF_Information.txt"
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        status, motif, species, name, family, assay = map(header.index, (
            "TF_Status", "Motif_ID", "TF_Species", "TF_Name", "Family_Name", "MSource_Type",
        ))
        dbid, upstream = [i for i, field in enumerate(header) if field == "DBID"]
        for row in reader:
            if row[status] != "D" or row[motif] in {"", "."}:
                continue
            ref_id = f"cisbp:{row[dbid]}"
            ref = metadata.setdefault(ref_id, {
                "source": "cisbp", "species": row[species], "family": row[family],
                "motifs": set(), "names": set(),
            })
            ref["motifs"].add(row[motif])
            ref["names"].add(names_key(row[name]))
            if row[assay] == "JASPAR" and re.fullmatch(r"MA\d+\.\d+", row[upstream]):
                cisbp_jaspar_links.add((ref_id, f"jaspar:{row[upstream]}"))

    for path in sorted((source / "jaspar").glob("*.json")):
        ref = json.loads(path.read_text())
        motif_id = ref["matrix_id"]
        metadata[f"jaspar:{motif_id}"] = {
            "source": "jaspar", "species": "; ".join(x["name"] for x in ref.get("species", [])),
            "family": (ref.get("family") or [""])[0], "motifs": {motif_id},
            "names": {names_key(ref["name"])},
            "uniprot": set(ref.get("uniprot_ids") or []),
        }
    return metadata, cisbp_jaspar_links


def resolved_sequence_candidates(metadata, links, proteins):
    """Collect identity-checked local sequence evidence for unresolved references."""
    by_accession = defaultdict(set)
    for ref_id, ref in metadata.items():
        accessions = ref.get("uniprot", set())
        if len(accessions) == 1 and ref_id in proteins:
            by_accession[next(iter(accessions))].add(ref_id)

    candidates = defaultdict(set)
    for ref_id, ref in metadata.items():
        accessions = ref.get("uniprot", set())
        if ref_id not in proteins and len(accessions) == 1:
            accession = next(iter(accessions))
            for donor in by_accession[accession]:
                candidates[ref_id].add((donor, f"exact UniProt accession {accession}"))

    for cis, jas in links:
        if jas not in metadata or (cis in proteins) == (jas in proteins):
            continue
        cis_ref, jas_ref = metadata[cis], metadata[jas]
        taxa = {taxon_key(x) for x in jas_ref["species"].split(";") if x.strip()}
        if taxa != {taxon_key(cis_ref["species"])} or not (
            (cis_ref["names"] & jas_ref["names"]) - {""}
        ):
            continue
        missing, donor = (jas, cis) if cis in proteins else (cis, jas)
        candidates[missing].add((donor, "exact JASPAR motif, species and TF name"))

    evidence = []
    for missing, candidates_for_ref in sorted(candidates.items()):
        sequences = {proteins[donor] for donor, _ in candidates_for_ref}
        if len(sequences) != 1:
            evidence.append((missing, "", "", "conflicting donors"))
            continue
        donors = ";".join(sorted({donor for donor, _ in candidates_for_ref}))
        methods = ";".join(sorted({reason for _, reason in candidates_for_ref}))
        evidence.append((missing, donors, methods, "resolved"))
        yield missing, next(iter(sequences)), evidence[-1]
    for row in evidence:
        if row[-1] != "resolved":
            yield row[0], None, row


def write_rows(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def fasta_sequences(path):
    return {rec.id: str(rec.seq) for rec in SeqIO.parse(path, "fasta")}


def motifs_in_index(rows):
    return {motif for row in rows for motif in row["motif_ids"].split(";") if motif}


def domain_coordinates(records):
    return {(r.tf_id, r.pfam_acc, r.start, r.end): r for r in records}


def build(args, stage):
    source = args.source
    metadata, links = read_reference_metadata(source)
    proteins = fasta_sequences(source / "ref_proteins.fasta")
    extended = dict(proteins)
    rescue_evidence = []
    for ref, sequence, evidence in resolved_sequence_candidates(metadata, links, proteins):
        rescue_evidence.append(evidence)
        if sequence:
            extended[ref] = sequence

    pfam = extract_runtime_pfam(args.pfam, stage / "pfam", dbd_extensions=tuple(EXTENDED_DBD_FAMILIES))
    original_domtbl = source / "pfam.domtbl"
    baseline = domain_coordinates(extract_dbds(source / "ref_proteins.fasta", domtbl=original_domtbl))
    candidates = domain_coordinates(extract_dbds(
        source / "ref_proteins.fasta", domtbl=original_domtbl, dbd_extensions=tuple(EXTENDED_DBD_FAMILIES),
    ))
    recovered_fasta = stage / "recovered_proteins.fasta"
    recovered = sorted(extended.keys() - proteins.keys())
    with recovered_fasta.open("w") as handle:
        for ref in recovered:
            handle.write(f">{ref}\n{extended[ref]}\n")
    if recovered:
        candidates.update(domain_coordinates(extract_dbds(
            recovered_fasta, pfam=pfam.hmm, cpu=args.cpu, work_dir=stage / "sequence_rescue_search",
            dbd_extensions=tuple(EXTENDED_DBD_FAMILIES),
        )))

    fields, original_rows = index_rows(source / "ref_index.tsv")
    original_dbd = fasta_sequences(source / "ref_dbd.fasta")
    assert set(original_dbd) == {row["dbd_seq_id"] for row in original_rows}
    scan_ready = {p.stem for p in (source / "motif_store/meme").glob("*.meme")}
    original_motifs = motifs_in_index(original_rows)
    existing_ids = set(original_dbd)
    new_rows, new_dbd, coordinates = [], {}, []
    for key in sorted(candidates.keys() - baseline.keys()):
        record = candidates[key]
        tf_id, accession, start, stop = key
        ref = metadata[tf_id]
        # Preserve the original mappings. Add only domains with a usable PWM
        # attached to their source reference, retaining the source association.
        if not ref["motifs"] & scan_ready:
            continue
        seq_id = f"{tf_id}__{accession}__repair_{start}_{stop}"
        if seq_id in existing_ids or seq_id in new_dbd:
            raise ValueError(f"Duplicate repaired DBD ID {seq_id}")
        if not (1 <= start <= stop <= len(extended[tf_id])) or not record.seq:
            raise ValueError(f"Invalid DBD coordinates for {seq_id}")
        new_dbd[seq_id] = record.seq
        family = ref["family"] or EXTENDED_DBD_FAMILIES.get(accession) or record.family or "?"
        new_rows.append(dict(
            ref_id=tf_id, source=ref["source"], species=ref["species"], family=family,
            pfam_acc=accession, dbd_seq_id=seq_id, motif_ids=";".join(sorted(ref["motifs"])),
        ))
        coordinates.append((seq_id, tf_id, accession, start, stop,
                            "recovered sequence search" if tf_id in recovered else "archived full Pfam search"))

    rows = original_rows + new_rows
    with (stage / "ref_index.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (stage / "ref_dbd.fasta").open("w") as handle:
        for seq_id, sequence in (original_dbd | new_dbd).items():
            handle.write(f">{seq_id}\n{sequence}\n")
    with (stage / "ref_proteins.fasta").open("w") as handle:
        for ref_id, sequence in extended.items():
            handle.write(f">{ref_id}\n{sequence}\n")
    shutil.copytree(source / "motif_store", stage / "motif_store")
    write_rows(stage / "sequence_rescue.tsv", ("ref_id", "donors", "evidence", "status"), rescue_evidence)
    write_rows(stage / "new_dbd_coordinates.tsv", (
        "dbd_seq_id", "ref_id", "pfam_acc", "start_1based", "stop_1based_inclusive", "evidence",
    ), coordinates)
    write_rows(stage / "dbd_extension_families.tsv", ("pfam_acc", "domain"),
               sorted(EXTENDED_DBD_FAMILIES.items()))

    final_motifs = motifs_in_index(rows)
    seq_motifs = {motif for ref in extended for motif in metadata[ref]["motifs"]}
    status_groups = {
        "retained": scan_ready & original_motifs,
        "newly_indexed": scan_ready & (final_motifs - original_motifs),
        "sequence_without_indexed_dbd": (scan_ready - final_motifs) & seq_motifs,
        "no_resolved_sequence": scan_ready - final_motifs - seq_motifs,
    }
    assert sum(map(len, status_groups.values())) == len(scan_ready)
    write_rows(stage / "pwm_index_audit.tsv", ("motif_id", "source", "status"), (
        (motif, "jaspar" if motif.startswith("MA") else "cisbp", status)
        for status, motifs in status_groups.items() for motif in sorted(motifs)
    ))
    clusters = cluster_reference_motifs(stage, tomtom=args.tomtom, cpu=args.cpu)
    report = {
        "n_refs": len(metadata),
        "n_with_seq": len(extended),
        "n_dbd": len(rows),
        "original_dbd_rows": len(original_rows),
        "added_dbd_rows": len(new_rows),
        "recovered_reference_sequences": len(recovered),
        "baseline_scan_ready_indexed_pwms": len(status_groups["retained"]),
        "scan_ready_motifs": len(scan_ready),
        "newly_indexed_by_source": dict(Counter(
            "jaspar" if motif.startswith("MA") else "cisbp" for motif in status_groups["newly_indexed"]
        )),
        "pwm_status_counts": {status: len(motifs) for status, motifs in status_groups.items()},
        "n_cluster_motifs_with_meme": clusters.n_clustered,
        "n_clusters_including_missing_matrices": clusters.n_clusters,
        "runtime_pfam_profiles": pfam.n_profiles,
        "runtime_pfam_sha256": pfam.sha256,
        "parent_index_sha256": sha256_file(source / "ref_index.tsv"),
        "parent_domtbl_sha256": sha256_file(original_domtbl),
    }
    assert len(final_motifs & scan_ready) == clusters.n_clustered
    (stage / "build_manifest.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("data/pwms/_refs"))
    parser.add_argument("--pfam", type=Path, default=Path("data/pfam/Pfam-A.hmm"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--tomtom")
    parser.add_argument("--cpu", type=int, default=4)
    args = parser.parse_args()
    if args.out.exists():
        parser.error(f"Output already exists: {args.out}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.out.parent, prefix=".dbd-repair-") as temp:
        stage = Path(temp) / "refs"
        stage.mkdir()
        build(args, stage)
        stage.rename(args.out)


if __name__ == "__main__":
    main()
