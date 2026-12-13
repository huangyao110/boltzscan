import gzip

from boltzscan import cli


def test_report_writes_html_to_explicit_file(tmp_path):
    run = tmp_path / 'run'
    results = run / 'results'
    results.mkdir(parents=True)
    with gzip.open(results / 'full_promoter_level_ipsae.csv.gz', 'wt') as handle:
        handle.write('tf_name,sequence_name,ipsae\nTF1,gene1,0.8\n')

    output = tmp_path / 'exports' / 'tf.html'
    cli.main(['report', '--run', str(run), '--tf', 'TF1', '--output', str(output)])

    assert 'TF–DNA report: TF1' in output.read_text()
    assert 'TF1,gene1,0.8' in output.with_suffix('.csv').read_text()
    assert (output.parent / 'tf.html.log').is_file()


def test_report_requires_selection_of_multiple_models(tmp_path):
    import json
    import pytest

    for name in ["boltz2", "boltz2_cuda"]:
        root = tmp_path / "scores" / name
        version = root / ("a" * 20)
        version.mkdir(parents=True)
        (root / "current.json").write_text(json.dumps({"revision": version.name}))
        with gzip.open(version / "full_promoter_level_ipsae.csv.gz", "wt") as handle:
            handle.write(f"tf_name,sequence_name,ipsae\nTF1,{name},0.8\n")
    args = ["report", "-r", str(tmp_path), "--tf", "TF1"]
    with pytest.raises(SystemExit, match="Multiple scored models"):
        cli.main(args)
    cli.main([*args, "-m", "boltz2", "-sk"])
    assert "boltz2_cuda" in (tmp_path / "reports/TF1_full_boltz2_cuda.csv").read_text()
