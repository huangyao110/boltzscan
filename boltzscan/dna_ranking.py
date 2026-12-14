"""Rank TFs within each DNA record while keeping the individual site evidence."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from boltzscan.artifacts import atomic_path, read_manifest, sha256


@dataclass(frozen=True)
class DnaRankings:
    tfs: pd.DataFrame
    sites: pd.DataFrame
    families: pd.DataFrame
    summary: pd.DataFrame

    def write(self, directory, prefix=""):
        for name, frame in (("dna_tf_ranking.csv.gz", self.tfs), ("dna_site_ranking.csv.gz", self.sites),
                            ("dna_family_ranking.csv.gz", self.families), ("dna_summary.csv", self.summary)):
            with atomic_path(Path(directory) / f"{prefix}{name}") as staged:
                compression = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
                frame.to_csv(staged, index=False, compression=compression)


def query_metadata(run, *, legacy_families=True):
    """A legacy promoter table can be ranked without its original inputs."""
    run = Path(run)
    path = run / "scan/dna_queries.json"
    expected = read_manifest(run / ".preparation.json").get("queries")
    if expected and (not path.is_file() or sha256(path) != expected):
        raise ValueError("DNA query metadata changed. Rerun prepare with --resume.")
    data = read_manifest(path)
    domtbl = run / "pwm/pfam.domtbl"
    if legacy_families and not data and domtbl.is_file():
        from boltzscan.dnatf import _families

        data["families"] = _families(run, domtbl)
    return data


def rank_dna(rows, metadata=None):
    """Return one ranked TF per DNA, retaining score and motif provenance separately."""
    metadata = metadata or {}
    required = {"sequence_name", "tf_name", "ipsae", "start", "stop"}
    if not required.issubset(rows):
        raise ValueError(f"Missing DNA ranking fields {sorted(required - set(rows))}")
    sites = rows.rename(columns={"sequence_name": "dna_id"}).copy()
    if sites[["dna_id", "tf_name"]].isna().any().any():
        raise ValueError("Missing DNA or TF identifier in score table")
    if "candidate_id" in sites and (sites.candidate_id.isna().any() or sites.candidate_id.duplicated().any()):
        raise ValueError("Missing or duplicate candidate IDs in DNA ranking")
    for name in ("ipsae", "start", "stop"):
        sites[name] = pd.to_numeric(sites[name], errors="raise")
        if not np.isfinite(sites[name]).all():
            raise ValueError(f"Non-finite {name} in DNA ranking")
    if (sites.start < 1).any() or (sites.stop < sites.start).any():
        raise ValueError("Invalid DNA coordinates in score table")
    for field in ("pvalue", "motif_id", "model_id", "strand"):
        if field not in sites:
            sites[field] = None
    sites["pvalue"] = pd.to_numeric(sites.pvalue, errors="raise")
    if "family" not in sites:
        sites["family"] = sites.tf_name.map(metadata.get("families", {}))
    sites["family"] = sites.family.fillna("Unknown")
    sites["query_mode"] = metadata.get("mode", "motif")
    positions = ["dna_id", "start", "stop"]
    order = ["ipsae", "pvalue", "tf_name", "start", "stop", "motif_id", "strand"]
    if "candidate_id" in sites:
        order.append("candidate_id")
    sites = sites.sort_values(order, ascending=[False] + [True] * (len(order) - 1), kind="stable")
    # Opposite-strand motifs at the same interval represent the same duplex.
    sites = sites.drop_duplicates(positions + ["tf_name"]).copy()
    sites["site_rank"] = sites.groupby(positions, sort=False).cumcount() + 1

    pairs = ["dna_id", "tf_name"]
    stats = sites.groupby(pairs, sort=False).agg(
        n_sites=("ipsae", "size"), mean_ipsae=("ipsae", "mean"), best_pvalue=("pvalue", "min"),
    )
    selected = ["dna_id", "tf_name", "family", "ipsae", "start", "stop", "strand", "motif_id",
                "pvalue", "model_id", "query_mode"]
    selected += [name for name in ("candidate_id", "motif_start", "motif_stop", "motif_strand",
                                   "chrom", "genomic_start", "genomic_end") if name in sites]
    best = sites.drop_duplicates(pairs)[selected].join(stats, on=pairs, validate="one_to_one")
    best = best.rename(columns={"ipsae": "best_ipsae", "pvalue": "site_pvalue"})
    best.insert(1, "rank", best.groupby("dna_id", sort=False).cumcount() + 1)
    best = best.sort_values(["dna_id", "rank"])
    families = best.groupby(["dna_id", "family"], sort=False, as_index=False).agg(
        n_tfs=("tf_name", "size"), best_tf=("tf_name", "first"),
        best_ipsae=("best_ipsae", "max"), mean_best_ipsae=("best_ipsae", "mean"),
        n_tf_site_pairs=("n_sites", "sum"),
    )
    families.insert(1, "rank", families.groupby("dna_id", sort=False).cumcount() + 1)
    counts = best.groupby("dna_id", sort=False).agg(
        n_candidate_tfs=("tf_name", "size"), n_tf_site_pairs=("n_sites", "sum"),
        top_tf=("tf_name", "first"), best_ipsae=("best_ipsae", "first"),
    )
    lengths = metadata.get("lengths", {})
    if lengths:
        if not set(counts.index).issubset(lengths):
            raise ValueError("DNA identifiers differ from the prepared query")
        counts = counts.reindex(list(lengths))
        counts.insert(0, "length", counts.index.map(lengths))
        counts["n_tfs"] = metadata["n_tfs"]
        counts["n_eligible_tfs"] = metadata["n_eligible_tfs"]
    for field in ("n_candidate_tfs", "n_tf_site_pairs"):
        counts[field] = counts[field].fillna(0).astype(int)
    counts["query_mode"] = metadata.get("mode", "motif")
    sites = sites.sort_values(positions + ["site_rank"])
    sites = sites[positions + ["site_rank", "tf_name", "family", "ipsae"]
                  + [c for c in sites if c not in positions + ["site_rank", "tf_name", "family", "ipsae"]]]
    return DnaRankings(best, sites, families, counts.reset_index())
