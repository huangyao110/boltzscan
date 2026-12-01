"""Build an extended BoltzScan PWM store from the public motif staging exports."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from Bio import SeqIO
import numpy as np
from scipy.spatial import cKDTree

from boltzscan.pwmmap.archive import validate_runtime_store
from boltzscan.pwmmap.cluster import (
    _combined_meme, build_motif_meta, greedy_cluster, parse_tomtom_edges, resolve_tomtom,
)
from boltzscan.pwmmap.dbd import extract_dbds
from boltzscan.pwmmap.pfam import reference_dbd_extensions, resolve_runtime_pfam, sha256_file

CODEBOOK_DOI = "https://doi.org/10.1038/s41586-026-10798-9"
SOYTF_MATRICES = "https://cbi.njau.edu.cn/SoyTFtarget/download/merge_all_motif.meme"
HEADER = (
    "MEME version 5\n\nALPHABET= ACGT\n\nstrands: + -\n\n"
    "Background letter frequencies\nA 0.25 C 0.25 G 0.25 T 0.25\n\n"
)
INDEX_FIELDS = ("ref_id", "source", "species", "family", "pfam_acc", "dbd_seq_id", "motif_ids")
ATOL = 2e-6


@dataclass(frozen=True)
class Protein:
    accession: str
    sequence: str
    method: str


@dataclass(frozen=True)
class Motif:
    motif_id: str
    source: str
    source_id: str
    tf: str
    species: str
    family: str
    assay: str
    source_url: str
    evidence: str
    upstream_source: str
    upstream_id: str
    matrix: np.ndarray
    nsites: int | None
    proteins: tuple[Protein, ...]


def read_tsv(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, columns, rows):
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def normalize(values):
    values = np.asarray(values, dtype=float)
    if (values.ndim != 2 or not len(values) or values.shape[1] != 4
            or not np.isfinite(values).all() or (values < 0).any()
            or (values.sum(axis=1) <= 0).any()):
        raise ValueError("Invalid nucleotide matrix")
    return values / values.sum(axis=1, keepdims=True)


def parse_meme(content):
    name = None
    lines = iter(content.splitlines())
    for line in lines:
        if line.startswith("MOTIF "):
            name = line.split(maxsplit=2)[1]
        if line.startswith("letter-probability matrix:"):
            width = int(re.search(r"\bw\s*=\s*(\d+)", line)[1])
            sites = re.search(r"\bnsites\s*=\s*(\S+)", line)
            matrix = normalize([next(lines).split() for _ in range(width)])
            yield name, matrix, int(float(sites[1])) if sites else None


def protein_records(path):
    with path.open() as handle:
        return list(SeqIO.parse(handle, "fasta"))


def vertebrate_proteins(raw):
    by_accession = {}
    by_gene = defaultdict(set)
    taxa = {"9606": "Homo sapiens", "10090": "Mus musculus"}
    with gzip.open(raw / "reviewed_human_mouse.fasta.gz", "rt") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            accession = record.id.split("|")[1]
            tax_id = re.search(r"\bOX=(\d+)", record.description)[1]
            gene = re.search(r"\bGN=(\S+)", record.description)
            species = taxa[tax_id]
            by_accession[species, accession] = str(record.seq)
            if gene:
                by_gene[species, gene[1]].add(accession)
    return by_accession, by_gene


def only(values):
    return next(iter(values)) if len(values) == 1 else None


def codebook_proteins(row, by_accession, by_gene, hgnc):
    species = "Homo sapiens"
    locus = row["TF (Ensembl ID)"]
    gene = row["TF (HGNC)"]
    hgnc_entry = hgnc.get(locus)
    if hgnc_entry:
        accessions = {a for a in hgnc_entry["uniprot_ids"].split("|") if (species, a) in by_accession}
        accession = only(accessions)
        if accession:
            return (Protein(accession, by_accession[species, accession], "Ensembl → HGNC → reviewed UniProt"),)
        gene = hgnc_entry["symbol"]
    accession = only(by_gene[species, gene])
    if accession:
        return (Protein(accession, by_accession[species, accession], "unique reviewed human HGNC symbol"),)
    return ()


def codebook_motifs(raw, by_accession, by_gene):
    hgnc_path = raw / "hgnc_complete_set.tsv"
    hgnc = {}
    if hgnc_path.is_file():
        by_locus = defaultdict(list)
        for row in read_tsv(hgnc_path):
            if row["ensembl_gene_id"] and row["status"] == "Approved":
                by_locus[row["ensembl_gene_id"]].append(row)
        hgnc = {locus: entries[0] for locus, entries in by_locus.items() if len(entries) == 1}

    rows = read_tsv(raw / "codebook_table10.tsv")
    selected = [row for row in rows if row["New motif assigned in Jolma2026"] == "True"
                and row["Motif evidence"] == "Direct"]
    audit = []
    with ZipFile(raw / "41586_2026_10798_MOESM4_ESM.zip") as archive:
        files = {Path(name).name: name for name in archive.namelist()
                 if name.endswith(".txt") and not Path(name).name.startswith("._")}
        if set(files) != {row["Representative motif filename"] for row in rows}:
            raise ValueError("Codebook Data 1 files and Table 10 are inconsistent")
        for row in selected:
            name = row["Representative motif filename"]
            lines = [line.split() for line in archive.read(files[name]).decode("utf-8-sig").splitlines()
                     if line.strip()]
            if lines[2] != ["Pos", "A", "C", "G", "T"]:
                raise ValueError(f"Unexpected Codebook format: {name}")
            try:
                matrix = normalize([line[1:] for line in lines[3:]])
            except ValueError as error:
                audit.append({"source_id": row["Motif ID"], "reason": str(error)})
                continue
            yield Motif(
                "codebook2026_" + row["Motif ID"], "codebook2026", row["Motif ID"],
                row["TF (HGNC)"], "Homo sapiens", "", row["Motif experiment source"], CODEBOOK_DOI,
                row["Motif evidence"], row["Motif source (publication or database)"],
                row["Motif source identifier"], matrix, None,
                codebook_proteins(row, by_accession, by_gene, hgnc),
            )
    if audit:
        raise ValueError(f"Codebook matrices requiring manual review: {audit}")


def staged_motifs(survey, by_accession):
    stage_rows = {row["motif_id"]: row for row in read_tsv(survey / "matrix_manifest.tsv")
                  if row["shortlist"] == "include"}
    plant_ids = set(stage_rows)
    observed_ids = set()
    tair = defaultdict(list)
    for record in protein_records(survey / "transat_tair10_proteins.faa"):
        tair[record.id.split(".")[0]].append(
            Protein(record.id, str(record.seq), "TAIR10 locus")
        )
    footprints = {}
    for record in protein_records(survey / "footprintdb_linked_proteins.faa"):
        match = re.search(r"\[([^\]]+)\]", record.description)
        if match:
            footprints[record.id] = (match[1], str(record.seq))
    for file in ("shortlist_plant_matrices.meme", "candidate_vertebrate_matrices.meme"):
        for name, matrix, nsites in parse_meme((survey / file).read_text()):
            row = stage_rows[name]
            observed_ids.add(name)
            source = row["source"]
            reference = row["linked_reference_id"]
            species = row["species"]
            proteins = []
            if source == "transat":
                proteins = tair[reference]
            elif source in {"galli_maize", "eeadannot"}:
                for accession in reference.split(";"):
                    if accession in footprints:
                        taxon, sequence = footprints[accession]
                        if taxon == species:
                            proteins.append(Protein(
                                accession, sequence,
                                "footprintDB protein link" if source == "eeadannot"
                                else "footprintDB exact publication and motif label",
                            ))
            elif source == "hocomoco":
                sequence = by_accession.get((species, reference))
                if sequence:
                    proteins.append(Protein(reference, sequence, "HOCOMOCO accession → reviewed UniProt"))
            yield Motif(
                name, source, row["source_id"], row["tf"], species, row["family"],
                row["assay"], row["source_url"], "source matrix", source, row["experiment"],
                matrix, nsites, tuple(proteins),
            )
    if observed_ids != plant_ids:
        raise ValueError("Exported source matrices differ from staging manifest")


def soybean_motifs(raw):
    matrices = list(parse_meme((raw / "soy_tf_target_dapseq.meme").read_text()))
    loci = {locus for locus, _, _ in matrices}
    if len(matrices) != 103 or len(loci) != len(matrices):
        raise ValueError("Expected 103 distinct SoyTFtarget DAP-seq loci")

    proteins = defaultdict(list)
    with gzip.open(raw / "soybase_wm82_a2_v1_primary.faa.gz", "rt") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            transcript = re.search(r"\bGlyma\.[A-Z0-9]+\.\d+", record.id)
            if not transcript:
                continue
            accession = transcript[0]
            locus = accession.rsplit(".", 1)[0]
            if locus in loci:
                proteins[locus].append(Protein(
                    accession, str(record.seq).rstrip("*"), "SoyBase Wm82.a2.v1 primary transcript",
                ))
    if not proteins or any(len(entries) != 1 for entries in proteins.values()):
        raise ValueError("SoyBase primary transcripts lack an unambiguous locus match")

    for locus, matrix, nsites in matrices:
        yield Motif(
            "soytftarget_" + locus, "soytftarget", locus, locus, "Glycine max", "",
            "DAP-seq", SOYTF_MATRICES, "source matrix", "SoyTFtarget", locus,
            matrix, nsites, tuple(proteins[locus]),
        )


def published_codebook_accessions(path, base):
    links = defaultdict(set)
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        _, upstream = [i for i, name in enumerate(header) if name == "DBID"]
        study, status, species, symbol, motif_id = map(header.index, (
            "MSource_Identifier", "TF_Status", "TF_Species", "TF_Name", "Motif_ID",
        ))
        for row in reader:
            if (row[study], row[status], row[species]) == ("Jolma2026a", "D", "Homo_sapiens"):
                if (base / "motif_store/meme" / f"{row[motif_id]}.meme").is_file():
                    links[row[upstream], row[symbol].upper()].add(row[motif_id])
    return {key: next(iter(ids)) for key, ids in links.items() if len(ids) == 1}


def deduplicate(base, motifs, published):
    existing = defaultdict(list)
    for path in sorted((base / "motif_store/meme").glob("*.meme")):
        (_, matrix, _), = parse_meme(path.read_text())
        existing[len(matrix)].append((path.stem, matrix))
    additions = defaultdict(list)
    for motif in motifs:
        additions[len(motif.matrix)].append(motif)
    aliases = {}
    kept = {}
    for width, group in additions.items():
        prior = existing[width]
        vectors = [matrix.ravel() for _, matrix in prior]
        vectors += [motif.matrix.ravel() for motif in group]
        tree = cKDTree(vectors)
        forward = tree.query_ball_point([m.matrix.ravel() for m in group], ATOL, p=np.inf)
        reverse = tree.query_ball_point([m.matrix[::-1, ::-1].ravel() for m in group], ATOL, p=np.inf)
        for i, motif in enumerate(group):
            publication_match = published.get((motif.upstream_id, motif.tf.upper()))
            if motif.upstream_source == "Jolma2026" and publication_match:
                aliases[motif.motif_id] = ("existing_published_accession", publication_match, publication_match)
                continue
            matches = set(forward[i]) | set(reverse[i])
            previous = sorted(prior[k][0] for k in matches if k < len(prior))
            earlier = sorted(k - len(prior) for k in matches if 0 <= k - len(prior) < i)
            published_aliases = [
                aliases[group[k].motif_id][1] for k in earlier
                if aliases[group[k].motif_id][0] == "existing_published_accession"
                and group[k].tf.upper() == motif.tf.upper() and group[k].species == motif.species
            ]
            other = [k for k in earlier if group[k].motif_id in kept]
            if previous:
                aliases[motif.motif_id] = ("existing_matrix", previous[0], ";".join(previous))
            elif published_aliases:
                aliases[motif.motif_id] = (
                    "existing_matrix", published_aliases[0], ";".join(sorted(set(published_aliases)))
                )
            elif other:
                aliases[motif.motif_id] = ("same_matrix_as_new", group[other[0]].motif_id, "")
            else:
                kept[motif.motif_id] = motif
                aliases[motif.motif_id] = ("added", motif.motif_id, "")
    return kept, aliases


def export_matrices(kept, stage):
    for name, motif in sorted(kept.items()):
        nsites = f" nsites= {motif.nsites}" if motif.nsites else ""
        meme_text = [
            HEADER + f"MOTIF {name}\n",
            f"letter-probability matrix: alength= 4 w= {len(motif.matrix)}{nsites}\n",
        ]
        txt_text = ["Pos\tA\tC\tG\tT\n"]
        for pos, row in enumerate(motif.matrix, 1):
            probabilities = [f"{value:.9f}" for value in row]
            meme_text.append(" ".join(probabilities) + "\n")
            txt_text.append(f"{pos}\t" + "\t".join(probabilities) + "\n")
        (stage / "motif_store/meme" / f"{name}.meme").write_text("".join(meme_text))
        (stage / "motif_store/txt" / f"{name}.txt").write_text("".join(txt_text))


def family_for_reference(motif, record):
    from boltzscan.pwmmap.thresholds import family_for_pfam
    if record.pfam_acc in {"PF00096", "PF13894", "PF13912", "PF13465"} and motif.source == "codebook2026":
        return "C2H2 ZF"
    return motif.family or family_for_pfam(record.pfam_acc) or record.pfam_acc


def extend_index(base, stage, motifs, kept, aliases, cpu, ref_prefix):
    associations = defaultdict(dict)
    already_indexed = {motif for row in read_tsv(base / "ref_index.tsv")
                       for motif in row["motif_ids"].split(";")}
    for motif in motifs:
        status, canonical, _ = aliases[motif.motif_id]
        if status == "existing_matrix":
            continue
        if status in {"existing_published_accession", "existing_source_motif"}:
            if canonical in already_indexed:
                continue
        elif motif.species != kept[canonical].species:
            continue
        for protein in motif.proteins:
            ref = (motif.species, protein.accession, protein.sequence)
            associations[ref].setdefault(canonical, (motif, protein.method))

    grouped_sequence = defaultdict(list)
    for ref in sorted(associations):
        grouped_sequence[ref[2]].append(ref)
    sequence_ids = {f"public_protein_{i}": sequence
                    for i, sequence in enumerate(grouped_sequence, 1)}
    fasta = stage / "public_protein_queries.fasta"
    with fasta.open("w") as handle:
        for name, sequence in sequence_ids.items():
            handle.write(f">{name}\n{sequence}\n")

    same_species = defaultdict(list)
    for ref in sorted(associations):
        same_species[ref[:2]].append(ref[2])
    if any(len(sequences) != 1 for sequences in same_species.values()):
        raise ValueError("Conflicting reference protein sequences for the same accession and species")

    genes = defaultdict(set)
    sources = defaultdict(set)
    for motif in motifs:
        for protein in motif.proteins:
            genes[motif.species, protein.accession].add(motif.tf)
            sources[motif.species, protein.accession].add(protein.method)
    domains = extract_dbds(
        fasta, pfam=resolve_runtime_pfam(stage), cpu=cpu, work_dir=stage / "public_pfam",
        dbd_extensions=reference_dbd_extensions(stage),
    )
    rows = []
    linked_motifs = set()
    coordinates = []
    with ((stage / "ref_proteins.fasta").open("a") as proteins_fasta,
          (stage / "ref_dbd.fasta").open("a") as dbd_fasta):
        ids = {}
        for i, (species, accession, sequence) in enumerate(sorted(associations), 1):
            rid = f"{ref_prefix}:{i}:{accession}"
            ids[species, accession, sequence] = rid
            proteins_fasta.write(f">{rid}\n{sequence}\n")
        for i, domain in enumerate(domains, 1):
            sequence = sequence_ids[domain.tf_id]
            for ref in grouped_sequence[sequence]:
                species, accession, _ = ref
                rid = ids[ref]
                buckets = defaultdict(set)
                for motif_id, (support, _) in associations[ref].items():
                    buckets[support.source, family_for_reference(support, domain)].add(motif_id)
                for count, ((source, family), members) in enumerate(sorted(buckets.items())):
                    dbd_id = f"{rid}__{domain.pfam_acc}__{i}_{count}"
                    dbd_fasta.write(f">{dbd_id}\n{domain.seq}\n")
                    rows.append(dict(
                        ref_id=rid, source=source, species=species, family=family,
                        pfam_acc=domain.pfam_acc, dbd_seq_id=dbd_id, motif_ids=";".join(sorted(members)),
                    ))
                    coordinates.append(dict(
                        dbd_seq_id=dbd_id, ref_id=rid, accession=accession, species=species,
                        domain=domain.pfam_acc, start=domain.start, end=domain.end,
                        tf_names=";".join(sorted(genes[species, accession])),
                        link_methods=";".join(sorted(sources[species, accession])),
                    ))
                    linked_motifs.update(members)
    with (stage / "ref_index.tsv").open("a", newline="") as handle:
        csv.DictWriter(handle, INDEX_FIELDS, delimiter="\t", lineterminator="\n").writerows(rows)
    if not coordinates or not rows:
        raise ValueError("No usable DBD associations found")
    old_coordinates = base / "public_dbd_coordinates.tsv"
    if old_coordinates.is_file():
        coordinates = read_tsv(old_coordinates) + coordinates
    write_tsv(stage / "public_dbd_coordinates.tsv", coordinates[0].keys(), coordinates)
    return linked_motifs, len(rows), len(associations)


def incremental_clusters(base, stage, linked, cpu, executable):
    prior = {row["motif_id"]: row for row in read_tsv(base / "motif_clusters.tsv")}
    families, support = build_motif_meta(stage / "ref_index.tsv")
    meme_dir = stage / "motif_store/meme"
    work = stage / "public_cluster_work"
    work.mkdir()
    old_reps = defaultdict(set)
    new_by_family = defaultdict(list)
    for motif, row in prior.items():
        if motif == row["representative_id"] and (meme_dir / f"{motif}.meme").is_file():
            old_reps[row["family"]].add(motif)
    linked = linked - prior.keys()
    for motif in sorted(linked):
        new_by_family[families[motif]].append(motif)
    tomtom = resolve_tomtom(executable)

    def process(item):
        number, (family, new) = item
        reps = old_reps[family]
        if len(reps) + len(new) == 1:
            return {new[0]: new[0]}
        query = work / f"{number}_query.meme"
        target = work / f"{number}_target.meme"
        _combined_meme(new, meme_dir, query)
        _combined_meme([*sorted(reps), *new], meme_dir, target)
        result = subprocess.run(
            [tomtom, "-text", "-no-ssc", "-thresh", "0.05", str(query), str(target)],
            text=True, capture_output=True,
        )
        if result.returncode:
            raise RuntimeError(f"Tomtom failed for {family!r}: {result.stderr[-1200:]}")
        neighbors = parse_tomtom_edges(result.stdout)
        assignments = {}
        for motif in new:
            hits = reps.intersection(neighbors[motif])
            if hits:
                assignments[motif] = min(hits, key=lambda rep: (-support[rep], rep))
        unmatched = [m for m in new if m not in assignments]
        assignments.update(greedy_cluster(unmatched, support, neighbors))
        return assignments

    assignment = {}
    with ThreadPoolExecutor(max_workers=cpu) as pool:
        for result in pool.map(process, enumerate(sorted(new_by_family.items()))):
            assignment.update(result)
    if assignment.keys() != linked:
        raise ValueError("Some DBD-linked added motifs lack a cluster assignment")
    rows = [
        dict(motif_id=motif, family=families[motif], representative_id=rep)
        for motif, rep in sorted(assignment.items())
    ]
    if any(not (meme_dir / f"{r['representative_id']}.meme").is_file() for r in rows):
        raise ValueError("Cluster representative lacks a MEME matrix")
    with (stage / "motif_clusters.tsv").open("a", newline="") as handle:
        csv.DictWriter(handle, ("motif_id", "family", "representative_id"), delimiter="\t",
                       lineterminator="\n").writerows(rows)


def merge(args, stage):
    original = json.loads((args.base / "build_manifest.json").read_text())
    if args.soybean_only:
        if not (args.base / "public_pwm_catalog.tsv").is_file():
            raise ValueError("--soybean-only requires an existing public reference build")
        if any(row["source"] == "soytftarget" for row in original["by_source"]):
            raise ValueError("This reference already contains SoyTFtarget")
        motifs = list(soybean_motifs(args.raw))
        published = {}
        ref_prefix = "public_soy"
    else:
        by_accession, by_gene = vertebrate_proteins(args.raw)
        motifs = list(codebook_motifs(args.raw, by_accession, by_gene))
        motifs.extend(staged_motifs(args.survey, by_accession))
        published = published_codebook_accessions(args.cisbp_metadata, args.base)
        ref_prefix = "public"
    if len({m.motif_id for m in motifs}) != len(motifs):
        raise ValueError("Non-unique imported motif identifiers")
    kept, aliases = deduplicate(args.base, motifs, published)
    for path in ("ref_index.tsv", "ref_dbd.fasta", "ref_proteins.fasta", "motif_clusters.tsv"):
        shutil.copy2(args.base / path, stage / path)
    for dirname in ("motif_store", "pfam"):
        shutil.copytree(args.base / dirname, stage / dirname)
    export_matrices(kept, stage)

    linked, dbd_rows, n_proteins = extend_index(args.base, stage, motifs, kept, aliases, args.cpu, ref_prefix)
    print(f"Added {len(kept)} scannable matrices, with DBD evidence for {len(linked)}.", flush=True)
    incremental_clusters(args.base, stage, linked, args.cpu, args.tomtom)

    catalog = []
    for motif in motifs:
        status, canonical, existing_ids = aliases[motif.motif_id]
        catalog.append(dict(
            motif_id=motif.motif_id, canonical_motif_id=canonical, status=status,
            source=motif.source, source_id=motif.source_id, tf=motif.tf, species=motif.species,
            family=motif.family, assay=motif.assay, evidence=motif.evidence,
            upstream_source=motif.upstream_source, upstream_id=motif.upstream_id,
            linked_proteins=";".join(sorted({p.accession for p in motif.proteins})),
            canonical_has_new_dbd=canonical in linked, matching_baseline_motifs=existing_ids,
            source_url=motif.source_url,
        ))
    counts = Counter((r["source"], r["status"]) for r in catalog)
    summaries = []
    for source in sorted({m.source for m in motifs}):
        summaries.append(dict(
            source=source, reviewed=sum(m.source == source for m in motifs),
            new_matrices=counts[source, "added"],
            match_baseline=counts[source, "existing_matrix"],
            match_publication_accession=counts[source, "existing_published_accession"],
            match_other_import=counts[source, "same_matrix_as_new"],
            new_matrices_with_dbd=sum(m.source == source and m.motif_id in linked for m in kept.values()),
        ))
    if args.soybean_only:
        old_catalog = read_tsv(args.base / "public_pwm_catalog.tsv")
        for row in old_catalog:
            if row["canonical_motif_id"] in linked:
                row["canonical_has_new_dbd"] = True
        catalog = old_catalog + catalog
        summaries = original["by_source"] + summaries
    write_tsv(stage / "public_pwm_catalog.tsv", catalog[0].keys(), catalog)
    write_tsv(stage / "public_import_summary.tsv", summaries[0].keys(), summaries)
    report = dict(
        parent_index_sha256=sha256_file(args.base / "ref_index.tsv"),
        parent_reference=str(args.base.resolve()), raw_catalog=str(args.raw.resolve()),
        n_with_seq=original["n_with_seq"] + n_proteins, n_dbd=original["n_dbd"] + dbd_rows,
        baseline_scan_ready=original.get("baseline_scan_ready", original["scan_ready_motifs"]),
        scan_ready_motifs=original["scan_ready_motifs"] + len(kept),
        added_matrices=len(kept), added_matrices_with_dbd=len(linked & kept.keys()),
        existing_matrices_newly_indexed=len(linked - kept.keys()),
        codebook_project_representatives_reviewed=sum(m.upstream_source == "Jolma2026" for m in motifs),
        codebook_project_representatives_new_matrices=sum(m.upstream_source == "Jolma2026" for m in kept.values()),
        by_source=summaries, cluster_policy="retain prior representatives and cluster indexed additions with Tomtom",
    )
    if args.soybean_only:
        for key in (
            "added_matrices", "added_matrices_with_dbd", "existing_matrices_newly_indexed",
            "codebook_project_representatives_reviewed", "codebook_project_representatives_new_matrices",
        ):
            report[key] += original[key]
    (stage / "build_manifest.json").write_text(json.dumps(report, indent=2) + "\n")
    validate_runtime_store(stage)
    print(json.dumps(report, indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--survey", type=Path)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--cisbp-metadata", type=Path)
    parser.add_argument("--soybean-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cpu", type=int, default=8)
    parser.add_argument("--tomtom")
    args = parser.parse_args()
    if not args.soybean_only and not (args.survey and args.cisbp_metadata):
        parser.error("--survey and --cisbp-metadata are required for the initial public build")
    if args.output.exists():
        parser.error(f"Refusing to overwrite {args.output}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent, prefix=".public-pwm-") as tmp:
        target = Path(tmp) / "refs"
        target.mkdir()
        merge(args, target)
        target.rename(args.output)


if __name__ == "__main__":
    main()
