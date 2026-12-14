"""Remote MSA client with Protenix-to-ColabFold failover.

This module intentionally implements only the HTTP workflow needed by
BoltzScan: submit one protein sequence, wait for completion, and retain the
result as ``0.a3m``. It does not import or execute either prediction package.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
import io
import math
import os
from pathlib import Path
import re
import shutil
import tarfile
import tempfile
import time
from urllib.parse import urlsplit

from Bio import SeqIO
import requests

from boltzscan import __version__
from boltzscan.artifacts import atomic_path, fingerprint, read_manifest, sha256, write_manifest


PROTENIX_MSA_SERVER_URL = "https://protenix-server.com/api/msa"
COLABFOLD_MSA_SERVER_URL = "https://api.colabfold.com"
DEFAULT_MSA_SERVER_URL = os.environ.get("BOLTZSCAN_MSA_SERVER_URL", PROTENIX_MSA_SERVER_URL)
_JOB_TIMEOUT = 2 * 60 * 60
_COLABFOLD_A3M_FILES = ("uniref.a3m", "bfd.mgnify30.metaeuk30.smag30.a3m")
_PROTEIN_ALPHABET = frozenset("ARNDCEQGHILKMFPSTWYVXJBZOU")
_PENDING_STATUSES = frozenset({"UNKNOWN", "RUNNING", "PENDING"})
_SUBMIT_AGAIN_STATUSES = frozenset({"UNKNOWN", "RATELIMIT"})


class _MsaServiceError(RuntimeError):
    """A remote service failed or exhausted its allotted time."""


@dataclass(frozen=True)
class MsaRunSummary:
    requested: int
    completed: int
    skipped: int
    outputs: tuple[Path, ...]


@dataclass(frozen=True)
class _Query:
    record_id: str
    sequence: str
    output: Path


def _safe_record_id(record_id: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9]", "_", record_id)
    if not safe:
        raise ValueError(f"FASTA record has no usable identifier: {record_id!r}")
    return safe


def _read_queries(fasta_files, output_dir: Path) -> list[_Query]:
    queries = []
    seen = {}
    for fasta_file in fasta_files:
        fasta_path = Path(fasta_file)
        if not fasta_path.is_file():
            raise FileNotFoundError(f"Protein FASTA not found: {fasta_path}")
        records = list(SeqIO.parse(str(fasta_path), "fasta"))
        if not records:
            raise ValueError(f"No FASTA records found: {fasta_path}")
        for record in records:
            record_id = str(record.id)
            safe_id = _safe_record_id(record_id)
            if safe_id in seen:
                raise ValueError(
                    f"FASTA identifiers {seen[safe_id]!r} and {record_id!r} "
                    f"both map to output directory {safe_id!r}"
                )
            seen[safe_id] = record_id
            sequence = str(record.seq).upper()
            invalid = sorted(set(sequence).difference(_PROTEIN_ALPHABET))
            if not sequence:
                raise ValueError(f"Empty protein sequence: {record_id}")
            if invalid:
                raise ValueError(
                    f"Illegal protein character(s) {invalid} in FASTA record {record_id}"
                )
            queries.append(
                _Query(record_id, sequence, output_dir / safe_id / "0.a3m")
            )
    return queries


def read_a3m_query(path: Path) -> str:
    """Return the ungapped query sequence from the first A3M record."""
    sequence = []
    in_first_record = False
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith(">"):
                if in_first_record:
                    break
                in_first_record = True
                continue
            if in_first_record:
                sequence.append(line)
    if not in_first_record or not sequence:
        raise ValueError(f"MSA contains no query sequence: {path}")
    return "".join(
        char for char in "".join(sequence) if char != "-" and not char.islower()
    ).upper()


def read_a3m(path):
    """Read A3M records while preserving lowercase insertion characters."""
    return list(SeqIO.parse(path, "fasta"))


def _a3m_groups(sequence):
    """Group each alignment character with lowercase insertions before it."""
    groups = []
    insertions = ""
    for char in sequence:
        if char.islower():
            insertions += char
        else:
            groups.append((insertions, char))
            insertions = ""
    return groups


def crop_a3m_file(a3m_file, out_path, interval=None):
    """Crop A3M rows to a 0-based, half-open query-residue interval."""
    records = read_a3m(a3m_file)
    if not records:
        raise ValueError(f"A3M contains no sequences: {a3m_file}")

    query_groups = _a3m_groups(str(records[0].seq))
    residue_columns = [
        index for index, (_, char) in enumerate(query_groups) if char != "-"
    ]
    if not residue_columns:
        raise ValueError(f"A3M query contains no residues: {a3m_file}")
    start, stop = interval if interval is not None else (0, len(residue_columns))
    if not 0 <= start < stop <= len(residue_columns):
        raise ValueError(
            f"Invalid A3M crop interval [{start}, {stop}) for query length "
            f"{len(residue_columns)}"
        )
    first_column = residue_columns[start]
    last_column = residue_columns[stop - 1]

    cropped_records = []
    for record in records:
        groups = _a3m_groups(str(record.seq))
        if len(groups) != len(query_groups):
            raise ValueError(
                f"A3M alignment width mismatch for {record.id}: "
                f"{len(groups)} != {len(query_groups)}"
            )
        selected = groups[first_column:last_column + 1]
        crop_seq = selected[0][1] + "".join(
            insertions + char for insertions, char in selected[1:]
        )
        if record is not records[0] and set(
            char for char in crop_seq if not char.islower()
        ) <= {"-"}:
            continue
        cropped_records.append((record.description, crop_seq))

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    staged_path = None
    try:
        with tempfile.NamedTemporaryFile(
            "w",
            prefix=f".{out_path.name}.",
            dir=out_path.parent,
            delete=False,
            encoding="utf-8",
        ) as staged:
            staged_path = Path(staged.name)
            for description, sequence in cropped_records:
                staged.write(f">{description}\n{sequence}\n")
        staged_path.replace(out_path)
    finally:
        if staged_path is not None:
            staged_path.unlink(missing_ok=True)
    return out_path


def _remaining(deadline):
    remaining = deadline - time.monotonic()
    if remaining <= 0:
        raise _MsaServiceError("MSA service time limit exceeded")
    return remaining


def _request_timeout(deadline, read_timeout=120):
    if deadline is None:
        return (10, read_timeout)
    remaining = _remaining(deadline)
    return (min(10, remaining / 2), min(read_timeout, remaining / 2))


def _sleep(seconds, deadline):
    time.sleep(min(seconds, _remaining(deadline)) if deadline is not None else seconds)


def _request_json(session, method, url, *, deadline=None, **kwargs):
    last_error = None
    for attempt in range(5):
        try:
            response = session.request(
                method, url, timeout=_request_timeout(deadline), **kwargs
            )
            response.raise_for_status()
            result = response.json()
            if not isinstance(result, dict):
                raise ValueError("response is not a JSON object")
            return result
        except (requests.RequestException, ValueError) as exc:
            last_error = exc
            if attempt < 4:
                _sleep(min(2 ** attempt, 10), deadline)
    raise _MsaServiceError(f"MSA server request failed: {last_error}") from None


def _submit(session, server_url: str, sequence: str, *, deadline=None) -> tuple[str, dict]:
    # ColabFold's result blocks are indexed by numeric query identifiers.
    query_id = "101" if urlsplit(server_url).hostname == "api.colabfold.com" else "query_0"
    payload = {"q": f">{query_id}\n{sequence}\n", "mode": "env", "email": ""}
    for attempt in range(6):
        result = _request_json(
            session,
            "POST",
            f"{server_url}/ticket/msa",
            data=payload,
            deadline=deadline,
        )
        status = str(result.get("status", "ERROR")).upper()
        if status not in _SUBMIT_AGAIN_STATUSES:
            if status == "MAINTENANCE":
                raise _MsaServiceError("MSA server is under maintenance")
            if status == "ERROR":
                raise _MsaServiceError(
                    "MSA server rejected the job; check the protein sequence or try later"
                )
            job_id = result.get("id")
            if not job_id:
                raise _MsaServiceError(f"MSA server returned no job id (status={status})")
            return str(job_id), result
        if attempt < 5:
            _sleep(10, deadline)
    raise _MsaServiceError(f"MSA server remained unavailable (status={status})")


def _wait_for_completion(session, server_url: str, job_id: str, result: dict,
                         *, deadline=None):
    started = time.monotonic()
    deadline = deadline if deadline is not None else started + _JOB_TIMEOUT
    status = str(result.get("status", "UNKNOWN")).upper()
    logged_status, logged_at = None, started
    while status in _PENDING_STATUSES:
        now = time.monotonic()
        if status != logged_status or now - logged_at >= 60:
            print(f"MSA {server_url}: job {job_id} {status}; waited {now - started:.0f}s", flush=True)
            logged_status, logged_at = status, now
        _sleep(10, deadline)
        result = _request_json(
            session,
            "GET",
            f"{server_url}/ticket/{job_id}",
            deadline=deadline,
        )
        status = str(result.get("status", "ERROR")).upper()
    if status == "MAINTENANCE":
        raise _MsaServiceError("MSA server is under maintenance")
    if status != "COMPLETE":
        raise _MsaServiceError(f"MSA server job failed: {job_id} (status={status})")


def _validate_a3m(path, sequence):
    if read_a3m_query(path) != sequence:
        raise _MsaServiceError("Downloaded MSA query does not match the input protein")
    with path.open() as handle:
        records = SeqIO.parse(handle, "fasta")
        first = next(records)
        width = sum(not char.islower() for char in str(first.seq))
        for record in records:
            aligned = str(record.seq)
            if sum(not char.islower() for char in aligned) != width:
                raise _MsaServiceError(f"MSA alignment width mismatch for {record.id}")


def _merge_colabfold_a3m(archive, members, destination):
    query_alignment = None
    for name in _COLABFOLD_A3M_FILES:
        matches = [member for member in members if Path(member.name).name == name]
        if len(matches) != 1:
            raise _MsaServiceError(f"ColabFold archive must contain exactly one {name}")
        with archive.extractfile(matches[0]) as source:
            blocks = [block for block in source.read().decode('utf-8').split('\x00') if block.strip()]
        if len(blocks) != 1:
            raise _MsaServiceError(f"Expected one query block in ColabFold {name}")
        records = SeqIO.parse(io.StringIO(blocks[0]), "fasta")
        first = next(records, None)
        if first is None:
            raise _MsaServiceError(f"No query sequence in ColabFold {name}")
        aligned = str(first.seq)
        if query_alignment is None:
            query_alignment = aligned
            destination.write(f">query_0\n{aligned}\n".encode())
        elif aligned != query_alignment:
            raise _MsaServiceError("ColabFold source MSAs have different query sequences")
        # Preserve lowercase insertions and gaps; emit the shared query once.
        for record in records:
            destination.write(f">{record.description}\n{record.seq}\n".encode())


def _download_a3m(session, server_url: str, job_id: str, output: Path,
                  *, sequence: str, deadline=None):
    output.parent.mkdir(parents=True, exist_ok=True)
    archive_path = None
    staged_path = None
    try:
        with tempfile.NamedTemporaryFile(
            prefix=".msa_", suffix=".tar.gz", dir=output.parent, delete=False
        ) as archive:
            archive_path = Path(archive.name)
            response = session.get(
                f"{server_url}/result/download/{job_id}",
                stream=True,
                timeout=_request_timeout(deadline, 300),
            )
            response.raise_for_status()
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if deadline is not None:
                    _remaining(deadline)
                if chunk:
                    archive.write(chunk)

        with tarfile.open(archive_path, "r:gz") as tar:
            members = [member for member in tar.getmembers() if member.isfile()]
            ready = [member for member in members if Path(member.name).name == "0.a3m"]
            with tempfile.NamedTemporaryFile(
                prefix=".0_", suffix=".a3m", dir=output.parent, delete=False
            ) as staged:
                staged_path = Path(staged.name)
                if len(ready) == 1:
                    with tar.extractfile(ready[0]) as source:
                        shutil.copyfileobj(source, staged)
                elif not ready:
                    _merge_colabfold_a3m(tar, members, staged)
                else:
                    raise _MsaServiceError("MSA archive contains multiple files named 0.a3m")
        _validate_a3m(staged_path, sequence)
        staged_path.replace(output)
    except (tarfile.TarError, UnicodeError, ValueError) as exc:
        raise _MsaServiceError(f"Invalid MSA result archive: {exc}") from exc
    finally:
        if archive_path is not None:
            archive_path.unlink(missing_ok=True)
        if staged_path is not None:
            staged_path.unlink(missing_ok=True)


def _service_plan(server_url):
    if server_url != PROTENIX_MSA_SERVER_URL:
        return [(server_url, _JOB_TIMEOUT)]
    timeout = float(os.environ.get("BOLTZSCAN_MSA_FALLBACK_AFTER", "600"))
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("BOLTZSCAN_MSA_FALLBACK_AFTER must be a positive number of seconds")
    return [(server_url, timeout), (COLABFOLD_MSA_SERVER_URL, _JOB_TIMEOUT)]


def _fetch_query(query: _Query, server_url: str) -> tuple[Path, bool]:
    if query.output.is_file():
        if read_a3m_query(query.output) != query.sequence:
            raise ValueError(
                f"Existing MSA query does not match {query.record_id}: {query.output}"
            )
        print(f"MSA {query.record_id}: reuse {query.output}")
        return query.output, True

    headers = {"User-Agent": f"boltzscan/{__version__}"}
    with requests.Session() as session:
        session.headers.update(headers)
        services = _service_plan(server_url)
        errors = []
        for index, (service, timeout) in enumerate(services):
            deadline = time.monotonic() + timeout
            try:
                job_id, result = _submit(session, service, query.sequence, deadline=deadline)
                print(f"MSA {query.record_id}: submitted job {job_id} to {service}", flush=True)
                _wait_for_completion(session, service, job_id, result, deadline=deadline)
                _download_a3m(session, service, job_id, query.output,
                              sequence=query.sequence, deadline=deadline)
            except (_MsaServiceError, requests.RequestException) as exc:
                errors.append(f"{service}: {exc}")
                if index + 1 < len(services):
                    print(f"MSA {query.record_id}: {exc}; switching from {service} "
                          f"to {services[index + 1][0]}", flush=True)
                continue
            print(f"MSA {query.record_id}: wrote {query.output} (source: {service})", flush=True)
            return query.output, False
    raise RuntimeError("MSA services failed: " + "; ".join(errors))


def _cache_path(output):
    return output.parent.parent / ".sources" / (output.parent.name + ".json")


def _fetch_group(queries, server, cache_dir=None):
    """Search once per distinct sequence, respecting user-supplied alignments."""
    key = fingerprint([queries[0].sequence, _service_plan(server), 1])
    results = []
    pending = []
    for query in queries:
        sidecar = _cache_path(query.output)
        cached = read_manifest(sidecar)
        if query.output.is_file() and not sidecar.exists():
            # A supplied alignment is authoritative for this individual ID.
            results.append(_fetch_query(query, server))
        elif (query.output.is_file() and cached.get("key") == key
              and cached.get("sha256") == sha256(query.output)):
            results.append(_fetch_query(query, server))
        else:
            pending.append(query)
    if not pending:
        return results
    # Only share managed hits. Identical sequences may have different user MSAs.
    source = next((path for path, _ in results if _cache_path(path).is_file()), None)
    shared = Path(cache_dir) / f"{key}.a3m" if cache_dir else None
    if source is None and shared is not None and shared.is_file():
        record = read_manifest(shared.with_suffix(".json"))
        if record.get("sha256") == sha256(shared) and read_a3m_query(shared) == queries[0].sequence:
            source = shared
            print(f"MSA {queries[0].record_id}: reuse TF database alignment")
    for query in pending:
        with atomic_path(query.output) as staged:
            if source is None:
                _fetch_query(_Query(query.record_id, query.sequence, staged), server)
            else:
                shutil.copyfile(source, staged)
        write_manifest(_cache_path(query.output),
                       {"key": key, "sha256": sha256(query.output)})
        results.append((query.output, source is not None))
        if source is None and shared is not None:
            try:
                with atomic_path(shared) as staged:
                    shutil.copyfile(query.output, staged)
                write_manifest(shared.with_suffix(".json"), {"sha256": sha256(query.output)})
            except OSError as exc:
                print(f"Keeping the run-local MSA. Cannot update the database cache: {exc}")
        source = query.output
    return results


def run_msa_files(fasta_files, output_dir, jobs=1, server_url=DEFAULT_MSA_SERVER_URL, *, record_ids=None, cache_dir=None):
    """Generate one ``<record_id>/0.a3m`` per FASTA record."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    jobs = int(jobs)
    if jobs < 1:
        raise ValueError("MSA jobs must be at least 1")
    server_url = str(server_url).rstrip("/")
    if not server_url.startswith(("http://", "https://")):
        raise ValueError(f"Invalid MSA server URL: {server_url}")

    queries = _read_queries(fasta_files, output_dir)
    if record_ids is not None:
        queries = [q for q in queries if q.record_id in record_ids]
        missing = set(record_ids) - {q.record_id for q in queries}
        if missing or not queries:
            raise ValueError(f"No matching FASTA records for selected TFs: {sorted(missing)[:5]}")
    groups = {}
    for query in queries:
        groups.setdefault(query.sequence, []).append(query)
    results = []
    errors = []
    with ThreadPoolExecutor(max_workers=min(jobs, len(groups))) as executor:
        futures = {
            executor.submit(_fetch_group, group, server_url, cache_dir): group[0]
            for group in groups.values()
        }
        for future in as_completed(futures):
            query = futures[future]
            try:
                results.extend(future.result())
            except Exception as exc:
                errors.append(f"{query.record_id}: {exc}")
    if errors:
        details = "; ".join(errors[:5])
        if len(errors) > 5:
            details += f"; ... {len(errors) - 5} more"
        raise RuntimeError(f"MSA failed for {len(errors)}/{len(queries)} proteins: {details}")

    outputs = tuple(sorted(path for path, _ in results))
    skipped = sum(was_skipped for _, was_skipped in results)
    return MsaRunSummary(
        requested=len(queries),
        completed=len(results) - skipped,
        skipped=skipped,
        outputs=outputs,
    )


def run_msa(fasta_file, output_dir, jobs=1, server_url=DEFAULT_MSA_SERVER_URL, *, record_ids=None, cache_dir=None):
    return run_msa_files([fasta_file], output_dir, jobs=jobs, server_url=server_url,
                         record_ids=record_ids, cache_dir=cache_dir)
