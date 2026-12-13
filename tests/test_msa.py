import io
import tarfile

import pytest

from boltzscan import msa
from boltzscan.cli import _build_parser
from boltzscan.msa import crop_a3m_file, read_a3m


def _result_archive(a3m_text):
    return _archive_files({'0.a3m': a3m_text})


def _archive_files(files):
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as archive:
        for name, text in files.items():
            payload = text.encode()
            member = tarfile.TarInfo(name)
            member.size = len(payload)
            archive.addfile(member, io.BytesIO(payload))
    return buffer.getvalue()


def _colabfold_archive():
    return _archive_files({
        'uniref.a3m': '>101\nACDEFG\n>uniref_hit\nACdD-FG\n\x00',
        'bfd.mgnify30.metaeuk30.smag30.a3m': '>101\nACDEFG\n>env_hit\nAC-EFG\n\x00',
    })


class _Clock:
    now = 0.0

    def monotonic(self):
        return self.now

    def sleep(self, seconds):
        self.now += seconds


@pytest.fixture
def clock(monkeypatch):
    clock = _Clock()
    monkeypatch.setattr(msa.time, 'monotonic', clock.monotonic)
    monkeypatch.setattr(msa.time, 'sleep', clock.sleep)
    return clock


class _Response:
    def __init__(self, *, json_data=None, content=b""):
        self._json_data = json_data
        self._content = content

    def raise_for_status(self):
        return None

    def json(self):
        return self._json_data

    def iter_content(self, chunk_size):
        del chunk_size
        yield self._content


class _Session:
    archive = b""
    submissions = []

    def __init__(self):
        self.headers = {}

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def request(self, method, url, **kwargs):
        self.submissions.append((method, url, kwargs))
        return _Response(json_data={"id": "job-1", "status": "COMPLETE"})

    def get(self, url, **kwargs):
        return _Response(content=self.archive)


def test_run_msa_uses_server_and_keeps_only_final_a3m(tmp_path, monkeypatch):
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">TF.1 description\nACDEFG\n")
    _Session.archive = _result_archive(">query_0\nACDEFG\n>hit\nAC-EFG\n")
    _Session.submissions = []
    monkeypatch.setattr(msa.requests, "Session", _Session)

    summary = msa.run_msa(fasta, tmp_path / "msa", server_url="https://msa.test/api")

    output = tmp_path / "msa" / "TF_1" / "0.a3m"
    assert output.read_text().startswith(">query_0\nACDEFG\n")
    assert summary.requested == 1
    assert summary.completed == 1
    assert summary.skipped == 0
    assert list((tmp_path / "msa").rglob("*.tar.gz")) == []
    assert _Session.submissions[0][0:2] == (
        "POST", "https://msa.test/api/ticket/msa"
    )
    assert _Session.submissions[0][2]["data"]["q"] == ">query_0\nACDEFG\n"


def test_run_msa_reuses_matching_existing_a3m(tmp_path, monkeypatch):
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">TF-1\nACDEFG\n")
    output = tmp_path / "msa" / "TF_1" / "0.a3m"
    output.parent.mkdir(parents=True)
    output.write_text(">query_0\nACDEFG\n")

    def unexpected_session():
        raise AssertionError("server should not be called")

    monkeypatch.setattr(msa.requests, "Session", unexpected_session)
    summary = msa.run_msa(fasta, tmp_path / "msa")

    assert summary.completed == 0
    assert summary.skipped == 1


def test_run_msa_rejects_existing_msa_for_different_protein(tmp_path):
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">TF-1\nACDEFG\n")
    output = tmp_path / "msa" / "TF_1" / "0.a3m"
    output.parent.mkdir(parents=True)
    output.write_text(">query_0\nAAAAAA\n")

    with pytest.raises(RuntimeError, match="Existing MSA query does not match TF-1"):
        msa.run_msa(fasta, tmp_path / "msa")


def test_run_msa_rejects_illegal_protein_characters(tmp_path):
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">TF1\nACD*EFG\n")

    with pytest.raises(ValueError, match=r"Illegal protein character.*\*"):
        msa.run_msa(fasta, tmp_path / "msa")


def test_colabfold_merges_sources_preserving_alignment_and_query(tmp_path, monkeypatch):
    fasta = tmp_path / 'tf.fa'
    fasta.write_text('>TF1\nACDEFG\n')
    _Session.archive = _colabfold_archive()
    _Session.submissions = []
    monkeypatch.setattr(msa.requests, 'Session', _Session)

    result = msa.run_msa(fasta, tmp_path / 'msa', server_url=msa.COLABFOLD_MSA_SERVER_URL)

    assert result.completed == 1
    assert _Session.submissions[0][2]['data']['q'] == '>101\nACDEFG\n'
    records = read_a3m(result.outputs[0])
    assert [str(record.seq) for record in records] == ['ACDEFG', 'ACdD-FG', 'AC-EFG']
    assert [record.id for record in records] == ['query_0', 'uniref_hit', 'env_hit']
    assert list(result.outputs[0].parent.iterdir()) == [result.outputs[0]]


@pytest.mark.parametrize('primary_status', ['PENDING', 'RUNNING'])
def test_slow_protenix_falls_back_to_colabfold(tmp_path, monkeypatch, clock, capsys, primary_status):
    fasta = tmp_path / 'tf.fa'
    fasta.write_text('>TF1\nACDEFG\n')
    calls = []

    class Session(_Session):
        archive = _colabfold_archive()

        def request(self, method, url, **kwargs):
            calls.append((method, url))
            status = primary_status if url.startswith(msa.PROTENIX_MSA_SERVER_URL) else 'COMPLETE'
            return _Response(json_data={'id': 'job', 'status': status})

    monkeypatch.setattr(msa.requests, 'Session', Session)
    monkeypatch.setenv('BOLTZSCAN_MSA_FALLBACK_AFTER', '20')

    result = msa.run_msa(fasta, tmp_path / 'msa', server_url=msa.PROTENIX_MSA_SERVER_URL)

    assert clock.now == 20
    assert result.completed == 1
    assert [(method, url) for method, url in calls if method == 'POST'] == [
        ('POST', msa.PROTENIX_MSA_SERVER_URL + '/ticket/msa'),
        ('POST', msa.COLABFOLD_MSA_SERVER_URL + '/ticket/msa'),
    ]
    assert 'switching from' in capsys.readouterr().out
    assert len(read_a3m(result.outputs[0])) == 3


def test_protenix_finishes_before_deadline_without_fallback(tmp_path, monkeypatch, clock):
    fasta = tmp_path / 'tf.fa'
    fasta.write_text('>TF1\nACDEFG\n')
    calls = []

    class Session(_Session):
        archive = _result_archive('>query_0\nACDEFG\n>hit\nAC-EFG\n')

        def request(self, method, url, **kwargs):
            calls.append((method, url))
            status = 'PENDING' if method == 'POST' else 'COMPLETE'
            return _Response(json_data={'id': 'job', 'status': status})

    monkeypatch.setattr(msa.requests, 'Session', Session)
    monkeypatch.setenv('BOLTZSCAN_MSA_FALLBACK_AFTER', '20')
    result = msa.run_msa(fasta, tmp_path / 'msa', server_url=msa.PROTENIX_MSA_SERVER_URL)
    assert clock.now == 10
    assert result.completed == 1
    assert all(url.startswith(msa.PROTENIX_MSA_SERVER_URL) for _, url in calls)


def test_primary_network_stall_respects_budget_and_falls_back(tmp_path, monkeypatch, clock):
    fasta = tmp_path / 'tf.fa'
    fasta.write_text('>TF1\nACDEFG\n')
    primary_calls = []

    class Session(_Session):
        archive = _colabfold_archive()

        def request(self, method, url, **kwargs):
            if url.startswith(msa.PROTENIX_MSA_SERVER_URL):
                primary_calls.append(kwargs['timeout'])
                clock.sleep(sum(kwargs['timeout']))
                raise msa.requests.Timeout('no response')
            return _Response(json_data={'id': 'job', 'status': 'COMPLETE'})

    monkeypatch.setattr(msa.requests, 'Session', Session)
    monkeypatch.setenv('BOLTZSCAN_MSA_FALLBACK_AFTER', '4')
    result = msa.run_msa(fasta, tmp_path / 'msa', server_url=msa.PROTENIX_MSA_SERVER_URL)
    assert result.completed == 1
    assert primary_calls == [(2, 2)]
    assert clock.now == 4


def test_custom_server_failure_does_not_send_query_to_public_fallback(tmp_path, monkeypatch, clock):
    fasta = tmp_path / 'tf.fa'
    fasta.write_text('>TF1\nACDEFG\n')
    calls = []

    class Session(_Session):
        def request(self, method, url, **kwargs):
            calls.append(url)
            raise msa.requests.ConnectionError('unavailable')

    monkeypatch.setattr(msa.requests, 'Session', Session)
    with pytest.raises(RuntimeError, match='unavailable'):
        msa.run_msa(fasta, tmp_path / 'msa', server_url='https://private.test/api')
    assert len(calls) == 5
    assert all(url.startswith('https://private.test/api/') for url in calls)
    assert not list((tmp_path / 'msa').rglob('0.a3m'))


def test_both_servers_fail_without_publishing_an_msa(tmp_path, monkeypatch, clock):
    fasta = tmp_path / 'tf.fa'
    fasta.write_text('>TF1\nACDEFG\n')
    calls = []

    class Session(_Session):
        def request(self, method, url, **kwargs):
            calls.append(url)
            return _Response(json_data={'status': 'MAINTENANCE'})

    monkeypatch.setattr(msa.requests, 'Session', Session)
    with pytest.raises(RuntimeError, match='MSA services failed') as error:
        msa.run_msa(fasta, tmp_path / 'msa', server_url=msa.PROTENIX_MSA_SERVER_URL)
    assert len(calls) == 2
    assert msa.PROTENIX_MSA_SERVER_URL in str(error.value)
    assert msa.COLABFOLD_MSA_SERVER_URL in str(error.value)
    assert not list((tmp_path / 'msa').rglob('0.a3m'))


@pytest.mark.parametrize('files, message', [
    ({'0.a3m': '>query\nAAAAAA\n'}, 'query does not match'),
    ({'0.a3m': '>query\nACDEFG\n>bad_hit\nACDE\n'}, 'width mismatch'),
    ({'uniref.a3m': '>101\nACDEFG\n'}, 'exactly one bfd'),
    ({'uniref.a3m': '>101\nACDEFG\n\x00>102\nAAAAAA\n\x00'}, 'one query block'),
    ({'uniref.a3m': '>101\nACDEFG\n',
      'bfd.mgnify30.metaeuk30.smag30.a3m': '>101\nAAAAAA\n'}, 'different query sequences'),
])
def test_invalid_result_is_never_published(tmp_path, monkeypatch, files, message):
    fasta = tmp_path / 'tf.fa'
    fasta.write_text('>TF1\nACDEFG\n')
    _Session.archive = _archive_files(files)
    monkeypatch.setattr(msa.requests, 'Session', _Session)
    with pytest.raises(RuntimeError, match=message):
        msa.run_msa(fasta, tmp_path / 'msa', server_url=msa.COLABFOLD_MSA_SERVER_URL)
    assert not list((tmp_path / 'msa').rglob('0.a3m'))
    assert list((tmp_path / 'msa' / 'TF1').iterdir()) == []


def test_msa_cli_uses_public_flags():
    args = _build_parser().parse_args(
        ["msa", "--fasta", "proteins.fa", "--output", "msa", "--jobs", "2"]
    )
    assert args.fasta_file == "proteins.fa"
    assert args.output_dir == "msa"
    assert args.jobs == 2


def test_crop_a3m_uses_query_residues_not_lowercase_insertions(tmp_path):
    source = tmp_path / '0.a3m'
    source.write_text(
        '>query\nAB-CD-EF\n'
        '>hit\nAqB-CrD-sEtF\n'
        '>all_gap\n--------\n'
        '>last_record\nXB-YD-ZF\n'
    )

    output = crop_a3m_file(source, tmp_path / 'crop_0.a3m', interval=(1, 5))

    records = read_a3m(output)
    assert [record.id for record in records] == ['query', 'hit', 'last_record']
    assert [str(record.seq) for record in records] == ['B-CD-E', 'B-CrD-sE', 'B-YD-Z']
    assert msa.read_a3m_query(output) == 'BCDE'


def test_only_retained_distinct_proteins_query_service(tmp_path, monkeypatch):
    fasta = tmp_path / "tf.fa"
    fasta.write_text(">TF1\nACDEFG\n>TF2\nACDEFG\n>TF3\nAA\n")
    _Session.archive = _result_archive(">query_0\nACDEFG\n>hit\nAC-EFG\n")
    _Session.submissions = []
    monkeypatch.setattr(msa.requests, "Session", _Session)
    for server in ("https://a.test", "https://a.test", "https://b.test"):
        result = msa.run_msa(fasta, tmp_path / "msa", server_url=server, record_ids={"TF1", "TF2"})
        assert len(result.outputs) == result.requested == 2
        assert result.outputs[0].read_bytes() == result.outputs[1].read_bytes()
    assert len(_Session.submissions) == 2
    assert not (tmp_path / "msa/TF3").exists()
