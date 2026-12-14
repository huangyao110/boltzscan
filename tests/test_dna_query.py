"""DNA screening, library reuse and reverse views of existing prediction runs."""

import json
from types import SimpleNamespace

import pandas as pd
import pytest
import yaml

from boltzscan import cli, msa, tfdna, tfdb
from boltzscan.artifacts import read_table
from boltzscan.dna_ranking import rank_dna
from boltzscan.fimocistarget import runner
from boltzscan.utils import ipsae_score


def _fasta(folder):
    dna = folder / "query.fa"
    proteins = folder / "tf.fa"
    dna.write_text(">001\nACGTAA\n>NA\nTTACGT\n")
    proteins.write_text(">001\nMPT\n>NA\nMAG\n")
    return dna, proteins


def _db(tmp_path, monkeypatch, *, proteome=False):
    _, proteins = _fasta(tmp_path)
    db = tmp_path / "db"

    def classify(source, out, **kwargs):
        fasta = out / "tf_proteins.fasta"
        fasta.write_text(">001\nMPT\n")
        annotation = out / "tf_annotation.tsv"
        annotation.write_text("gene_id\tfamily\tdbd_pfam\tdbd_name\tdbd_score\tall_pfam_evidence\n001\tNAC\tX\t\t\t\n")
        domtbl = out / "pfam.domtbl"
        domtbl.touch()
        return SimpleNamespace(n_tf=1, tf_fasta=fasta, annotation_tsv=annotation, domtbl=domtbl)

    def mapping(*, out_dir, domtbl, **kwargs):
        assert domtbl.is_file()
        pwm = out_dir / "pwm"
        (pwm / "meme").mkdir(parents=True)
        (pwm / "meme/01.meme").write_text("fixture")
        (pwm / "tf2pwms.json").write_text('{"001":["01"]}')
        (pwm / "pwm_mapping.json").write_text('{"pwm_clustered": true}')
        (pwm / "map_report.tsv").write_text("species_tf\tmotif_id\n001\t01\n")

    monkeypatch.setattr(tfdb, "find_transcription_factors", classify)
    monkeypatch.setattr(tfdna, "_resolve_pwm_inputs", mapping)
    cli.main(["build-tfdb", "-f" if proteome else "--tf", str(proteins), "-o", str(db)])
    monkeypatch.setattr(tfdna, "_resolve_pwm_inputs", lambda **kw: pytest.fail("mapped twice"))
    return db


def test_main_help_and_deprecated_commands(tmp_path, capsys, monkeypatch):
    with pytest.raises(SystemExit):
        cli.main(["--help"])
    text = capsys.readouterr().out
    assert "build-tfdb" in text and "--help-all" in text and "hit2fasta" not in text
    assert "fimo2yaml" not in text and "map-pwm" not in text
    with pytest.raises(SystemExit):
        cli.main(["--help-all"])
    assert "map-pwm" in capsys.readouterr().out
    monkeypatch.setitem(cli._DISPATCH, "fimo2yaml", lambda args: None)
    cli.main(["fimo2yaml", "--fimo", "model.csv", "--msa-dir", "msa", "-o", str(tmp_path)])
    assert "Deprecated command fimo2yaml" in capsys.readouterr().err


@pytest.mark.parametrize("proteome", [False, True])
def test_portable_tfdb_build_modes(tmp_path, monkeypatch, proteome):
    db = _db(tmp_path, monkeypatch, proteome=proteome)
    moved = db.rename(tmp_path / "moved")
    assert tfdb.load_tfdb(moved).manifest["n_tfs"] == (1 if proteome else 2)
    assert json.loads((moved / "pwm2tfs.json").read_text()) == {"01": ["001"]}
    assert (">NA" in (moved / "tf_proteins.fasta").read_text()) != proteome
    with pytest.raises(FileExistsError):
        tfdb.build_tfdb(moved, tf=tmp_path / "tf.fa")
    (moved / "meme/01.meme").write_text("changed")
    with pytest.raises(ValueError, match="changed"):
        tfdb.load_tfdb(moved)


def test_db_scan_preserves_repeated_positions_and_zero_hit_dna(tmp_path, monkeypatch):
    db = _db(tmp_path, monkeypatch)
    dna = tmp_path / "query.fa"
    dna.write_text(">001\nACGTACGT\n>NA\nGGTTCCAA\n")
    run = tmp_path / "run"

    class Scanner:
        def __init__(self, output_dir, motif_filter, **kwargs):
            assert motif_filter == {"01"}
            self.output_dir = output_dir

        def run(self):
            hits = pd.DataFrame(
                [["001", a, a + 3, "+", 14, 1e-7, 1e-6, "01"] for a in [1, 5]],
                columns=runner._RAW_COLUMNS,
            )
            hits.to_csv(self.output_dir / runner.RAW_FIMO_FILENAME, index=False)
            return hits

    monkeypatch.setattr(runner, "_FimoScanner", Scanner)
    args = ["run", "-d", str(dna), "--tfdb", str(db), "-r", str(run), "--stage", "prepare", "--dna-flank", "0"]
    cli.main(args)
    assert len(list((run / "inputs/full").glob("*.yaml"))) == 1
    forward = tmp_path / "targets"
    cli.main(["run", "-p", str(dna), "-t", str(db), "-r", str(forward), "--stage", "prepare"])
    assert (forward / "scan/candidate_tfs.fasta").exists()
    assert not (forward / "scan/dna_queries.json").exists()
    with pytest.raises(SystemExit, match="Query mode"):
        cli.main([*args, "-r", str(forward), "--resume"])
    monkeypatch.setattr(runner, "_FimoScanner", lambda **kw: pytest.fail("scanned twice"))
    cli.main([*args, "--resume"])
    assert (run / "scan/candidate_tfs.fasta").read_text() == ">001\nMPT\n"
    _score(run, monkeypatch)
    ranked = read_table(run / "results/dna_tf_ranking.csv.gz")
    assert ranked[["dna_id", "tf_name", "family", "n_sites"]].values.tolist() == [["001", "001", "NAC", 2]]
    counts = read_table(run / "results/dna_summary.csv")
    assert counts.n_candidate_tfs.tolist() == [1, 0]
    assert counts.n_eligible_tfs.tolist() == [1, 1]
    cli.main(["report", "-r", str(run), "--dna-id", "NA"])
    assert "No retained motif sites" in next((run / "reports").glob("*.html")).read_text()


def _score(run, monkeypatch):
    jobs = [p.stem for p in sorted((run / "inputs/full").glob("*.yaml"))]
    for name in jobs:
        folder = run / "esmfold_results_full/predictions" / name
        folder.mkdir(parents=True)
        (folder / f"{name}.cif").write_text("data_fixture")
    monkeypatch.setattr(ipsae_score, "_collect_ipsae_scores",
                        lambda *a, **kw: ({name: {"ipsae": 0.8} for name in jobs}, [], set(jobs)))
    cli.main(["run", "-r", str(run), "--stage", "score"])


def test_fixed_fragments_share_models_and_score_every_tf(tmp_path, monkeypatch):
    dna, proteins = _fasta(tmp_path)
    run = tmp_path / "run"
    args = ["run", "-d", str(dna), "-t", str(proteins), "-r", str(run), "--stage", "prepare"]
    monkeypatch.setattr(tfdna, "_resolve_pwm_inputs", lambda **kw: pytest.fail("mapped PWMs"))
    cli.main([*args, "--all-tfs"])
    paths = list((run / "inputs/full").glob("*.yaml"))
    assert len(paths) == 2
    assert all(yaml.safe_load(path.read_text())["sequences"][1]["dna"]["sequence"] == "ACGTAA" for path in paths)
    with pytest.raises(SystemExit, match="Query mode"):
        cli.main([*args, "--resume"])
    _score(run, monkeypatch)
    ranks = read_table(run / "results/dna_tf_ranking.csv.gz")
    assert ranks.dna_id.tolist() == ["001", "001", "NA", "NA"]
    assert ranks["rank"].tolist() == [1, 2, 1, 2]
    assert ranks.best_pvalue.isna().all()
    cli.main(["report", "-r", str(run), "-d", "001"])
    assert "complete fragment" in next((run / "reports").glob("*.html")).read_text()
    (run / "scan/dna_queries.json").write_text("{}")
    with pytest.raises(SystemExit, match="changed"):
        cli.main(["report", "-r", str(run), "-d", "001"])


def test_ranking_tie_break_uses_winning_site_and_separate_best_pvalue():
    rows = pd.DataFrame([
        ("NA", "A", 2, 5, 0.3, 1e-10, "X"), ("NA", "A", 12, 15, 0.9, 1e-5, "X"),
        ("NA", "B", 12, 15, 0.9, 1e-6, "X"), ("NA", "C", 12, 15, 0.9, 1e-6, "Y"),
    ], columns=["sequence_name", "tf_name", "start", "stop", "ipsae", "pvalue", "family"])
    result = rank_dna(rows.sample(frac=1, random_state=1))
    assert result.tfs.tf_name.tolist() == ["B", "C", "A"]
    last = result.tfs.iloc[-1]
    assert last.n_sites == 2 and last.start == 12 and last.mean_ipsae == pytest.approx(.6)
    assert last.site_pvalue == 1e-5 and last.best_pvalue == 1e-10
    assert result.sites.site_rank.tolist() == [1, 1, 2, 3]
    assert result.families.n_tfs.tolist() == [2, 1]
    rows.loc[0, "ipsae"] = float("inf")
    with pytest.raises(ValueError, match="Non-finite"):
        rank_dna(rows)


def test_report_reverse_query_from_legacy_csv_needs_no_prediction(tmp_path):
    results = tmp_path / "results"
    results.mkdir()
    path = results / "full_promoter_level_ipsae.csv"
    path.write_text("sequence_name,tf_name,start,stop,ipsae\n001,TF1,2,8,0.5\n001,TF2,2,8,0.8\n")
    out = tmp_path / "r.html"
    cli.main(["report", "-r", str(tmp_path), "--dna", "001", "-o", str(out)])
    assert read_table(out.with_suffix(".csv")).tf_name.tolist() == ["TF2", "TF1"]
    cli.main(["report", "-r", str(tmp_path), "-o", str(tmp_path / "overview.html")])
    assert (tmp_path / "overview/dna_site_ranking.csv.gz").exists()
    with pytest.raises(SystemExit, match="not found"):
        cli.main(["report", "-r", str(tmp_path), "-d", "unknown"])


def test_msa_cache_is_shared_only_for_matching_sequences_and_service(tmp_path, monkeypatch):
    _, proteins = _fasta(tmp_path)
    calls = []

    def fetch(query, server):
        calls.append(server)
        query.output.write_text(f">query\n{query.sequence}\n")
        return query.output, False

    monkeypatch.setattr(msa, "_fetch_query", fetch)
    for i, server in enumerate(("https://a", "https://a", "https://b")):
        msa.run_msa(proteins, tmp_path / f"run{i}", record_ids={"001"},
                    server_url=server, cache_dir=tmp_path / "db/msa")
    assert calls == ["https://a", "https://b"]
    assert (tmp_path / "run1/001/0.a3m").read_text() == ">query\nMPT\n"


def test_resume_from_run_alone_restores_database_and_kernel(tmp_path, monkeypatch):
    from boltzscan.predict import readiness

    db = _db(tmp_path, monkeypatch)
    run = tmp_path / "run"
    monkeypatch.setattr("boltzscan.dnatf.resolve_executable", lambda name: None)
    cli.main(["run", "--dna", str(tmp_path / "query.fa"), "-t", str(db), "--all-tfs",
              "-r", str(run), "--stage", "prepare", "-sk", "--seed", "24"])
    seen = []
    monkeypatch.setattr(readiness, "check_backend", lambda m: m)
    monkeypatch.setattr(tfdna, "_run_predict_stage", lambda **kw: seen.append((kw["model"], kw["seed"])))
    monkeypatch.setattr(tfdna, "_run_score_stage", lambda **kw: seen.append(kw["model"]))
    db.rename(tmp_path / "offline")
    cli.main(["run", "-r", str(run), "--resume"])
    assert seen == [("esmfold2_cuda", 24), "esmfold2_cuda"]
    cli.main(["run", "-r", str(run), "--resume", "--no-speed-kernel"])
    assert seen[-2:] == [("esmfold2", 24), "esmfold2"]
    saved = json.loads((run / "run_config.json").read_text())
    assert saved["dna_query"]["mode"] == "all-tfs"


def test_db_all_tfs_preserves_motif_coordinates_without_gating(tmp_path, monkeypatch):
    db = _db(tmp_path, monkeypatch)
    run = tmp_path / "run"

    def support(**kwargs):
        assert kwargs["pwm2tf"] == {"01": ["001"]}
        path = tmp_path / "support.csv"
        path.write_text("sequence_name,tf_name,start,stop,strand,motif_id,pvalue,candidate_id\n"
                        "001,001,2,4,-,01,2e-7,hit\n")
        return SimpleNamespace(promoter_level=path)

    monkeypatch.setattr("boltzscan.dnatf.run_fimo_scan", support)
    monkeypatch.setattr("boltzscan.dnatf.resolve_executable", lambda name: "fimo")
    cli.main(["run", "-d", str(tmp_path / "query.fa"), "--tfdb", str(db), "--all-tfs",
              "-r", str(run), "--stage", "prepare"])
    _score(run, monkeypatch)
    ranks = read_table(run / "results/dna_tf_ranking.csv.gz")
    assert len(ranks) == 4
    supported = ranks[ranks.motif_id.notna()]
    assert supported[["start", "stop", "motif_start", "motif_stop"]].values.tolist() == [[1, 6, 2, 4]]
    assert ranks.family.tolist() == ["NAC", "Unknown", "NAC", "Unknown"]


def test_input_conflicts_and_duplicate_dna_ids(tmp_path):
    dna, tf = _fasta(tmp_path)
    args = ["run", "-r", str(tmp_path / "run"), "--stage", "prepare", "-t", str(tf)]
    with pytest.raises(SystemExit, match="fixed DNA"):
        cli.main([*args, "--promoters", str(dna), "--all-tfs"])
    with pytest.raises(SystemExit):
        cli.main([*args, "-d", str(dna), "--tfdb", "db"])
    with pytest.raises(SystemExit):
        cli.main([*args, "-d", str(dna), "--promoters", str(dna)])
    dna.write_text(">repeat\nATTT\n>repeat\nAAAT\n")
    with pytest.raises(SystemExit, match="Duplicate FASTA"):
        cli.main([*args, "-d", str(dna), "--all-tfs"])


def test_fixed_fragments_with_zero_gc_do_not_require_motif_support(tmp_path, monkeypatch):
    db = _db(tmp_path, monkeypatch)
    dna = tmp_path / "query.fa"
    dna.write_text(">at_only\nATATATAT\n")
    run = tmp_path / "run"
    monkeypatch.setattr("boltzscan.dnatf.run_fimo_scan", lambda **kw: pytest.fail("invalid background"))
    cli.main(["run", "-d", str(dna), "-t", str(db), "--all-tfs",
              "-r", str(run), "--stage", "prepare"])
    metadata = json.loads((run / "scan/dna_queries.json").read_text())
    assert metadata["motif_evidence"] == "undefined FIMO background"
    assert len(list((run / "inputs/full").glob("*.yaml"))) == 2


def test_no_hits_on_resume_preserves_old_motif_files_outside_scan(tmp_path, monkeypatch):
    db = _db(tmp_path, monkeypatch)
    run = tmp_path / "run"
    support = run / "scan/motif_support"
    support.mkdir(parents=True)
    (support / "old.csv").write_text("old evidence")

    def no_hits(**kwargs):
        raise runner.NoMotifHits("no hits")

    monkeypatch.setattr("boltzscan.dnatf.resolve_executable", lambda name: "fimo")
    monkeypatch.setattr("boltzscan.dnatf.run_fimo_scan", no_hits)
    cli.main(["run", "-d", str(tmp_path / "query.fa"), "-t", str(db), "--all-tfs",
              "-r", str(run), "--stage", "prepare", "--resume"])
    assert not support.exists()
    assert next((run / ".history").glob("*/motif_support/old.csv")).read_text() == "old evidence"
    assert len(read_table(run / "scan" / runner.PROMOTER_SCAN_FILENAME)) == 4
