"""Self-contained TF and DNA reports from existing BoltzScan score tables."""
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
    # Older runs used uncompressed CSV. Prefer the compressed table for each arm.
    candidates = {}
    for suffix in ("_promoter_level_ipsae.csv", "_promoter_level_ipsae.csv.gz"):
        for path in results.glob("*" + suffix):
            candidates[path.name.removesuffix(suffix)] = path
    if arm != "auto":
        if arm not in candidates:
            raise FileNotFoundError(f"Promoter-level score table not found for {arm} under {results}")
        return candidates[arm], arm
    if not candidates:
        raise FileNotFoundError(f"No promoter-level score table found under {results}")
    if len(candidates) > 1:
        raise ValueError("Multiple score tables. Select one with --arm.")
    name, path = next(iter(candidates.items()))
    return path, name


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


def _report_source(run, model, speed_kernel, arm):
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
    return source, selected_arm, model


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
    source, selected_arm, model = _report_source(run, model, speed_kernel, arm)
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


def _position_plot(sites, length):
    """Show the top TF at each retained interval, with a tool tip for exact coordinates."""
    if sites.empty:
        return "<p>No retained motif sites in this DNA record.</p>"
    if sites.query_mode.iloc[0] == "all-tfs":
        return "<p>All TFs were scored against the complete fragment. The span is the input, not a localized binding site.</p>"
    end = int(length or sites.stop.max())
    ticks = []
    for row in sites[sites.site_rank == 1].itertuples():
        left = 100 * (row.start - 1) / end
        width = 100 * (row.stop - row.start + 1) / end
        description = html.escape(f"{row.start}–{row.stop} · {row.tf_name} · ipSAE {row.ipsae:.4f}")
        ticks.append(f'<span title="{description}" style="left:{left:.4f}%;width:{width:.4f}%"></span>')
    label = f"{end:,} bp" if length else f"{end:,} bp (last reported site)"
    return (f'<div class="track">{"".join(ticks)}</div><div class="axis"><span>1</span>'
            f'<span>{label}</span></div>')


def _dna_table(frame, columns, heading):
    columns = [c for c in columns if c in frame]
    formats = {key: "{:.3g}".format for key in columns if key.endswith("pvalue")}
    table = frame[columns].rename(columns=lambda k: k.replace("_", " "))
    body = table.to_html(index=False, border=0, na_rep="–", escape=True,
                         formatters={k.replace("_", " "): v for k, v in formats.items()})
    return f'<section><h2>{heading}</h2><div class="scroll">{body}</div></section>'


def write_dna_report(run_dir, dna=None, output=None, *, arm="auto", model=None,
                     speed_kernel=False, promoters=None):
    """Rank existing promoter scores, including historical runs without a TF database."""
    from boltzscan.artifacts import atomic_path
    from boltzscan.dna_ranking import query_metadata, rank_dna

    run = Path(run_dir)
    source, arm, model = _report_source(run, model, speed_kernel, arm)
    rows = read_table(source)
    meta = query_metadata(run)
    lengths = meta.get("lengths", {})
    if dna is not None:
        if "sequence_name" not in rows:
            raise ValueError(f"Missing sequence_name in {source}")
        rows = rows[rows.sequence_name == dna].copy()
        if rows.empty and dna not in lengths:
            raise ValueError(f"DNA {dna!r} was not found in {source}")
        if lengths:
            meta = {**meta, "lengths": {dna: lengths[dna]}}
    if promoters is not None:
        rows = _add_genomic_coordinates(rows, promoters)
    ranks = rank_dna(rows, meta)
    suffix = f"_{model}" if model else ""
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", dna or "").strip("._") or "overview"
    out = Path(output) if output else run / "reports" / f"dna_{name}_{arm}{suffix}.html"
    if out.suffix.lower() not in {".html", ".htm"}:
        raise ValueError("Use an .html file for the report output")
    out.parent.mkdir(parents=True, exist_ok=True)
    links = []
    if dna is None:
        title = "DNA overview"
        directory = out.with_suffix("")
        ranks.write(directory)
        for filename, label in (("dna_tf_ranking.csv.gz", "TF ranking"), ("dna_site_ranking.csv.gz", "Sites"),
                                ("dna_family_ranking.csv.gz", "Families"), ("dna_summary.csv", "Summary")):
            links.append(f'<a download href="{html.escape(directory.name)}/{filename}">{label}</a>')
        content = _dna_table(ranks.summary, ranks.summary.columns, "DNA records")
    else:
        title = html.escape(dna)
        csv = out.with_suffix(".csv")
        with atomic_path(csv) as staged:
            ranks.tfs.to_csv(staged, index=False)
        links.append(f'<a download href="{html.escape(csv.name)}">TF ranking · CSV</a>')
        content = _position_plot(ranks.sites, lengths.get(dna))
        content += _dna_table(ranks.tfs, [
            "rank", "tf_name", "family", "best_ipsae", "mean_ipsae", "n_sites",
            "start", "stop", "motif_id", "site_pvalue", "best_pvalue",
        ], "Candidate TFs")
        content += _dna_table(ranks.families, [
            "rank", "family", "n_tfs", "best_tf", "best_ipsae", "mean_best_ipsae",
        ], "TF families")
        content += _dna_table(ranks.sites, [
            "start", "stop", "site_rank", "tf_name", "family", "ipsae", "strand", "motif_id",
            "motif_start", "motif_stop", "motif_strand", "pvalue", "extracted_motif_seq",
            "chrom", "genomic_start", "genomic_end", "model_id",
        ], "Scored DNA intervals")
    coverage = (f'{meta["n_eligible_tfs"]:,} of {meta["n_tfs"]:,} TFs eligible'
                if "n_eligible_tfs" in meta else "Limited to candidates in the original run")
    if meta.get("mode") == "all-tfs":
        coverage += " · Motif evidence " + html.escape(meta.get("motif_evidence", "unknown"))
    count = len(ranks.summary)
    total = f"{count:,} DNA record{'s' if count != 1 else ''}"
    pair_count = len(ranks.tfs)
    filter_box = ""
    if pair_count > 12:
        filter_box = """<label>Filter tables <input id="filter" type="search" placeholder="Enter an ID or family"></label>
<script>
document.getElementById("filter").addEventListener("input", function () {
    const term = this.value.toLowerCase().trim()
    for (const row of document.querySelectorAll("tbody tr")) {
        row.hidden = !row.textContent.toLowerCase().includes(term)
    }
})
</script>"""
    with atomic_path(out) as staged:
        staged.write_text(f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>{title} · BoltzScan</title><style>
body{{margin:0;background:#f4f6fa;color:#15293a;font:15px/1.5 system-ui,sans-serif}}
main{{max-width:1300px;margin:auto;padding:clamp(16px,4vw,54px)}}
header,section{{border-radius:14px;background:white;border:1px solid #dde6eb;padding:22px;margin-bottom:18px}}
h1{{font-size:clamp(24px,4vw,36px);margin:6px 0;overflow-wrap:anywhere}}h2{{font-size:18px;margin:0 0 14px}}
small{{color:#146458;font-weight:bold;letter-spacing:1.5px}}p,.axis{{color:#526777}}
input{{padding:7px;border:1px solid #bbcdd3;border-radius:6px}}label{{display:block;margin:18px 0}}
nav{{display:flex;flex-wrap:wrap;gap:10px}}a{{color:#fff;background:#136558;padding:7px 13px;border-radius:8px;text-decoration:none}}
.scroll{{overflow:auto;max-height:65vh}}table{{width:100%;border-collapse:collapse;font-size:13px}}
td,th{{white-space:nowrap;padding:9px;border-bottom:1px solid #eef2f5;text-align:left;font-variant-numeric:tabular-nums}}
th{{position:sticky;top:0;background:#e9f2f3}}tr:hover{{background:#f1f8f7}}
.track{{height:26px;background:#dce7ed;position:relative;border-radius:4px}}
.track span{{position:absolute;min-width:2px;height:100%;background:#158373}}
.axis{{display:flex;justify-content:space-between;margin:4px 0 18px;font-size:12px}}
</style></head><body><main><header><small>BOLTZSCAN &nbsp; / &nbsp; DNA → TFs</small>
<h1>{title}</h1><p>{total} · {pair_count:,} DNA–TF pair{'s' if pair_count != 1 else ''} · {coverage}</p>
<p>{html.escape(model or 'legacy')} · {html.escape(arm)} · {html.escape(source.name)}</p>
<nav>{''.join(links)}</nav></header>{filter_box}{content}
<p>Each TF is ranked by its highest ipSAE, then the motif p-value at that interval.
Best p-value covers all retained sites. Coordinates are 1-based and inclusive.
Predicted interface confidence alone does not establish binding or regulation.</p>
</main></body></html>""", encoding="utf-8")
    return out
