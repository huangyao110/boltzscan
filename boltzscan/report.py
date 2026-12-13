"""Self-contained HTML reports for one TF's predicted DNA binding sites."""
from __future__ import annotations

import html
from pathlib import Path
import re

import pandas as pd

from boltzscan.artifacts import read_manifest, read_table, sha256
from boltzscan.predict.selection import select_model

_PROMOTER_HEADER = re.compile(
    r"^(?P<gene>\S+)\s+promoter_cds_anchor\s+"
    r"(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)"
    r"\((?P<strand>[+-])\)\s+anchor:(?P<anchor>\d+)"
)


def _reverse_complement(sequence: str) -> str:
    return sequence.upper().translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def _oriented_sequences(rows: pd.DataFrame) -> list[str]:
    if "extracted_motif_seq" not in rows:
        return []
    strands = rows["strand"] if "strand" in rows else pd.Series("+", index=rows.index)
    sequences = []
    for sequence, strand in zip(rows["extracted_motif_seq"], strands):
        sequence = re.sub(r"[^ACGT]", "N", str(sequence).upper())
        sequences.append(_reverse_complement(sequence) if strand == "-" else sequence)
    return sequences


def _logo_svg(sequences: list[str], width: int = 900, height: int = 210) -> str:
    """Draw a dependency-free position-frequency logo as inline SVG."""
    sequences = [sequence for sequence in sequences if sequence]
    if not sequences:
        return "<p>No motif sequences available for logo.</p>"
    length = max(map(len, sequences))
    plot_height = height - 42
    col_width = width / length
    colors = {"A": "#2e9d55", "C": "#2678c8", "G": "#ee9b26", "T": "#d84a4a"}
    elements = []
    for position in range(length):
        counts = {base: 0 for base in "ACGT"}
        for sequence in sequences:
            if position < len(sequence) and sequence[position] in counts:
                counts[sequence[position]] += 1
        total = sum(counts.values())
        y = plot_height
        for base, count in sorted(counts.items(), key=lambda item: item[1], reverse=True):
            if not count or not total:
                continue
            segment_height = plot_height * count / total
            y -= segment_height
            x = position * col_width + 1
            elements.append(
                f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(1, col_width - 2):.1f}" '
                f'height="{segment_height:.1f}" fill="{colors[base]}" rx="1"/>'
            )
            if segment_height >= 13:
                elements.append(
                    f'<text x="{x + (col_width - 2) / 2:.1f}" '
                    f'y="{y + segment_height / 2 + 4:.1f}" text-anchor="middle" '
                    f'font-size="11" font-weight="700" fill="white">{base}</text>'
                )
        elements.append(
            f'<text x="{position * col_width + col_width / 2:.1f}" y="{height - 12}" '
            f'text-anchor="middle" font-size="10">{position + 1}</text>'
        )
    return (
        f'<svg class="logo" viewBox="0 0 {width} {height}" role="img" '
        f'aria-label="Position-frequency sequence logo">{"".join(elements)}</svg>'
    )


def _score_table(results: Path, arm: str) -> tuple[Path, str]:
    if arm != "auto":
        path = results / f"{arm}_promoter_level_ipsae.csv.gz"
        if not path.is_file():
            raise FileNotFoundError(f"Promoter-level score table not found: {path}")
        return path, arm
    candidates = sorted(results.glob("*_promoter_level_ipsae.csv.gz"))
    if not candidates:
        raise FileNotFoundError(f"No promoter-level score table found under {results}")
    if len(candidates) > 1:
        raise ValueError("Multiple score tables. Select one with --arm.")
    path = candidates[0]
    return path, path.name.removesuffix("_promoter_level_ipsae.csv.gz")


def _read_promoter_metadata(path: str | Path) -> pd.DataFrame:
    records = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            match = _PROMOTER_HEADER.match(line[1:].strip())
            if match:
                record = match.groupdict()
                for key in ("start", "end", "anchor"):
                    record[key] = int(record[key])
                records.append(record)
    if not records:
        raise ValueError(f"No BoltzScan promoter metadata found in FASTA headers: {path}")
    return pd.DataFrame(records).rename(columns={
        "gene": "sequence_name", "start": "promoter_genomic_start",
        "end": "promoter_genomic_end", "strand": "gene_strand", "anchor": "cds_anchor",
    })


def _add_genomic_coordinates(rows: pd.DataFrame, promoters: str | Path) -> pd.DataFrame:
    result = rows.merge(
        _read_promoter_metadata(promoters), on="sequence_name", how="left", validate="many_to_one"
    )
    lo = result[["start", "stop"]].min(axis=1)
    hi = result[["start", "stop"]].max(axis=1)
    plus = result["gene_strand"].eq("+")
    result["genomic_start"] = (result["promoter_genomic_start"] + lo - 1).where(
        plus, result["promoter_genomic_end"] - hi + 1
    )
    result["genomic_end"] = (result["promoter_genomic_start"] + hi - 1).where(
        plus, result["promoter_genomic_end"] - lo + 1
    )
    result["genomic_strand"] = result["strand"]
    flip = result["gene_strand"].eq("-")
    result.loc[flip, "genomic_strand"] = result.loc[flip, "strand"].map({"+": "-", "-": "+"})
    anchor_position = (result["cds_anchor"] - result["promoter_genomic_start"] + 1).where(
        plus, result["promoter_genomic_end"] - result["cds_anchor"] + 1
    )
    result["distance_to_cds_anchor"] = ((lo + hi) / 2 - anchor_position).round(1)
    return result


def _add_pwm_provenance(rows: pd.DataFrame, run: Path) -> pd.DataFrame:
    path = run / "pwm" / "map_report.tsv"
    if not path.is_file() or not {"tf_name", "motif_id"}.issubset(rows.columns):
        return rows
    provenance = read_table(path, sep="\t")
    if not {"species_tf", "motif_id"}.issubset(provenance.columns):
        return rows
    provenance = provenance.rename(columns={"species_tf": "tf_name"})
    keys = ["tf_name", "motif_id"]
    columns = [column for column in [
        *keys, "pfam_acc", "ref_id", "source", "species", "pct_id"
    ] if column in provenance]
    provenance = provenance.loc[:, columns].drop_duplicates(keys)
    return rows.merge(provenance, on=keys, how="left", validate="many_to_one")


def write_tf_report(
    run_dir: str | Path,
    tf: str,
    output: str | Path | None = None,
    *,
    arm: str = "auto",
    model: str | None = None,
    speed_kernel: bool | None = False,
    promoters: str | Path | None = None,
) -> Path:
    """Write an HTML report and companion CSV for one TF in a completed run."""
    run = Path(run_dir)
    if (run / ".preparing").exists():
        raise ValueError("Preparation incomplete. Rerun prepare with --resume.")
    results = run / "results"
    expected_hashes = {}
    snapshots = {p.parent.name: p for p in (run / "scores").glob("*/current.json")}
    if snapshots:
        if model is None and speed_kernel is False and len(snapshots) > 1:
            raise ValueError("Multiple scored models. Select one with --model.")
        if model is None and len(snapshots) == 1:
            model = next(iter(snapshots))
        model = select_model(model, speed_kernel, run_dir=run, config={})
        if model not in snapshots:
            raise ValueError(f"No published scores for {model}")
        saved = read_manifest(snapshots[model])
        revision = saved.get("revision", "")
        expected_hashes = saved.get("outputs", {})
        if not re.fullmatch("[0-9a-f]{20}", revision):
            raise ValueError(f"Invalid score manifest for {model}")
        results = snapshots[model].parent / revision
    elif model or speed_kernel:
        raise ValueError("Legacy scores lack model provenance. Run ipsae again before selecting a model.")
    source, selected_arm = _score_table(results, arm)
    if expected_hashes and expected_hashes.get(source.name) != sha256(source):
        raise ValueError(f"Score table changed: {source}. Rerun scoring before generating a report.")
    table = read_table(source)
    if "tf_name" not in table.columns:
        raise ValueError(f"Score table has no tf_name column: {source}")
    rows = table[table["tf_name"].astype(str) == str(tf)].copy()
    if rows.empty:
        raise ValueError(f"TF {tf!r} was not found in {source}")
    sort_columns = [column for column in ["ipsae", "pvalue", "candidate_id"] if column in rows]
    ascending = [{"ipsae": False, "pvalue": True, "candidate_id": True}[column] for column in sort_columns]
    rows = rows.sort_values(sort_columns, ascending=ascending, na_position="last")
    rows = _add_pwm_provenance(rows, run)
    if promoters is not None:
        rows = _add_genomic_coordinates(rows, promoters)

    safe_tf = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(tf)).strip("._") or "tf"
    model_suffix = f"_{model}" if model else ""
    out = Path(output) if output else run / "reports" / f"{safe_tf}_{selected_arm}{model_suffix}.html"
    out.parent.mkdir(parents=True, exist_ok=True)
    csv_path = out.with_suffix(".csv")
    rows.to_csv(csv_path, index=False)

    columns = [column for column in [
        "sequence_name", "chrom", "genomic_start", "genomic_end", "genomic_strand",
        "distance_to_cds_anchor", "start", "stop", "strand", "extracted_motif_seq",
        "motif_id", "source", "species", "ref_id", "pct_id", "score", "pvalue", "qvalue",
        "ipsae", "boltz_iptm", "ipsae_iptm", "pDockQ",
    ] if column in rows]
    body = rows.loc[:, columns].to_html(index=False, classes="sites", escape=True, border=0)
    logo = _logo_svg(_oriented_sequences(rows))
    title = html.escape(str(tf))
    n_targets = rows["sequence_name"].nunique()
    max_ipsae = pd.to_numeric(rows["ipsae"], errors="coerce").max()
    median_ipsae = pd.to_numeric(rows["ipsae"], errors="coerce").median()
    coordinate_note = (
        "Chromosome coordinates were restored from promoter FASTA headers; distance is relative "
        "to the CDS anchor (negative values are upstream)."
        if promoters is not None else
        "Site start/stop are 1-based coordinates within the promoter FASTA record."
    )
    doc = f"""<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>BoltzScan report: {title}</title>
<style>:root{{--ink:#15202b;--muted:#68737d;--line:#dce2e7;--blue:#2463a9}}body{{font:14px system-ui,sans-serif;margin:0;color:var(--ink);background:#f5f7f8}}main{{max-width:1400px;margin:auto;background:white;padding:32px}}h1{{margin:0 0 5px}}h2{{margin-top:30px}}.note{{color:var(--muted)}}.cards{{display:flex;gap:12px;flex-wrap:wrap;margin:22px 0}}.card{{border:1px solid var(--line);border-radius:8px;padding:12px 18px;min-width:130px}}.card b{{display:block;font-size:22px;color:var(--blue)}}.logo{{width:100%;max-width:900px;border:1px solid var(--line);background:#fff}}.table-wrap{{overflow:auto;max-height:70vh;border:1px solid var(--line)}}table{{border-collapse:collapse;width:100%}}th,td{{padding:7px 9px;border-bottom:1px solid var(--line);text-align:left;white-space:nowrap}}th{{background:#eef3f6;position:sticky;top:0}}tr:nth-child(even){{background:#fafbfc}}a{{color:var(--blue)}}</style></head><body><main>
<h1>TF–DNA report: {title}</h1><p class="note">BoltzScan computational prediction · {html.escape(model or "legacy")} · structural arm: {html.escape(selected_arm)} · source: {html.escape(source.name)}</p>
<div class="cards"><div class="card"><b>{len(rows):,}</b>binding sites</div><div class="card"><b>{n_targets:,}</b>target genes</div><div class="card"><b>{max_ipsae:.3f}</b>maximum ipSAE</div><div class="card"><b>{median_ipsae:.3f}</b>median ipSAE</div></div>
<h2>Site-frequency logo</h2>{logo}<p class="note">Retained DNA windows are oriented to the motif strand before counting bases; n={len(rows):,}.</p>
<p><a download href="{html.escape(csv_path.name)}">Download the complete site table (CSV)</a></p>
<h2>Binding sites</h2><p class="note">{html.escape(coordinate_note)} Rows are ordered by ipSAE, then FIMO p-value.</p><div class="table-wrap">{body}</div>
</main></body></html>"""
    out.write_text(doc, encoding="utf-8")
    return out
