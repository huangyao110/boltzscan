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
