"""Batch TF–dsDNA predictions with colabfold-cuda's native executables."""

import csv
from concurrent.futures import ThreadPoolExecutor
import time
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

from Bio.PDB import MMCIFIO, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.PDBExceptions import PDBConstructionException
import numpy as np
import yaml

from boltzscan.artifacts import sha256
from boltzscan.predict.checkpoint import checkpoint, job_output, publish_arm
from boltzscan.predict.provenance import cuda_weights, record_downloaded_weights
from boltzscan.predict.scoring_files import complete, write_scoring_files


# Match each BoltzScan reference runner's sample count, trunk passes and schedule.
_AF3_SAMPLING = ("--steps=200", "--samples=1", "--schedule=karras", "--update=euler")
_FOLD_FLAGS = {
    "boltz2_cuda": ("--model=boltz2", "--recycles=3", *_AF3_SAMPLING),
    "opendde_v2_cuda": ("--model=opendde_v2", "--recycles=9", *_AF3_SAMPLING),
    # cf-ef2 folds one sample. Its default checkpoint is the experimental 600M model.
    "esmfold2_cuda": ("--model=ef2", "--passes=4", "--steps=200", "--msa-draw=native"),
}
_CHAINS = ("A", "B", "C")
# cf-af3 keeps every input's temporary features until its process exits.
_BATCH_SIZE = 32


def _alignment_bytes(source):
    if source.suffix == ".a3m":
        return source.read_bytes()
    # A single protein chain has no cross-protein MSA pairing to preserve.
    records = []
    with source.open(newline="") as handle:
        for index, row in enumerate(csv.DictReader(handle)):
            sequence = (row["sequence"] or "").strip()
            if sequence:
                records.append(f">row{index}\n{sequence}\n")
    return "".join(records).encode()


def _prepare_batch(input_dir, stage, model):
    """Snapshot shared alignments once and use shell-independent, indexed job paths."""
    (stage / "inputs").mkdir()
    (stage / "native").mkdir()
    alignments = {}
    jobs = {}
    lines = []
    for index, path in enumerate(sorted(input_dir.glob("*.yaml"))):
        name = path.stem
        if name in {".", ".."}:
            raise ValueError(f"Invalid CUDA job name in {path}")
        source = path.read_bytes()
        spec = yaml.safe_load(source)
        if spec.keys() - {"version", "sequences"}:
            raise ValueError(f"{model} accepts sequence-only YAML inputs: {path}")
        strands = []
        original_ids = []
        for entry in spec["sequences"]:
            kind, payload = next(iter(entry.items()))
            allowed = {"id", "sequence", "msa"} if kind == "protein" else {"id", "sequence"}
            if payload.keys() - allowed:
                raise ValueError(f"Unsupported {model} {kind} fields in {path}")
            if kind == "protein":
                original_ids.insert(0, payload["id"] if isinstance(payload["id"], str) else payload["id"][0])
                protein = payload["sequence"]
                msa = payload.get("msa")
                if msa is not None and not isinstance(msa, str):
                    raise ValueError(f"Protein MSA must be an alignment path or empty in {path}")
            else:
                copies = 1 if isinstance(payload["id"], str) else len(payload["id"])
                strands.extend([payload["sequence"]] * copies)
                original_ids.extend([payload["id"]] if isinstance(payload["id"], str) else payload["id"])

        chains = [protein, *strands]
        stem = f"native/job-{index}"
        structure, _, _ = _native_files(Path(stem), model)
        line = f"{structure} --sequence={':'.join(chains)} --kinds=protein,dna,dna"
        msa_hash = None
        depth = 1
        if msa and msa != "empty":
            source_msa = Path(msa).resolve()
            if source_msa not in alignments:
                data = _alignment_bytes(source_msa)
                relative = f"inputs/msa-{len(alignments)}.a3m"
                (stage / relative).write_bytes(data)
                alignments[source_msa] = relative, hashlib.sha256(data).hexdigest(), data.count(b">")
            relative, msa_hash, depth = alignments[source_msa]
            line += f" --a3m={relative}"
        lines.append(line)
        jobs[name] = {"native_stem": stem, "lengths": list(map(len, chains)), "chain_ids": original_ids,
                      "msa_depth": depth, "yaml_sha256": hashlib.sha256(source).hexdigest(), "msa_sha256": msa_hash}
    return jobs, lines


def _native_files(stem, model):
    return (stem.with_suffix(".pdb" if model == "esmfold2_cuda" else ".cif"),
            stem.with_name(stem.name + "_confidences.json"),
            stem.with_name(stem.name + "_summary_confidences.json"))


def _convert_prediction(name, structure, full_path, summary_path, lengths, destination):
    full = json.loads(full_path.read_bytes())
    summary = json.loads(summary_path.read_bytes())
    esmfold = structure.suffix == ".pdb"
    if esmfold:
        writer = MMCIFIO()
        writer.set_structure(PDBParser(PERMISSIVE=False, QUIET=True).get_structure("fold", structure))
        # Each conversion runs in its own temporary directory, beside destination.
        structure = destination.parent / "fold.cif"
        writer.save(str(structure))
    cif = MMCIF2Dict(str(structure))
    chains = cif["_atom_site.label_asym_id"]
    atoms = cif["_atom_site.label_atom_id"]
    residues = list(map(int, cif["_atom_site.label_seq_id"]))
    if esmfold and (chains != cif["_atom_site.auth_asym_id"]
                    or cif["_atom_site.label_seq_id"] != cif["_atom_site.auth_seq_id"]):
        raise ValueError(f"ESMFold2 PDB residue or chain numbering changed during CIF conversion for {name}")
    expected = {(chain, i) for chain, n in zip(_CHAINS, lengths) for i in range(1, n + 1)}
    token_ids = list(zip(full["token_chain_ids"], full["token_res_ids"], strict=True))
    token_index = {key: i for i, key in enumerate(token_ids)}
    selected = [i for i, (chain, atom) in enumerate(zip(chains, atoms, strict=True))
                if atom == ("CA" if chain == "A" else "C1'")]
    cif_ids = [(chains[i], residues[i]) for i in selected]
    pae = np.asarray(full["pae"], dtype=np.float32)
    if (set(token_index) != expected or set(cif_ids) != expected or len(cif_ids) != len(expected)
            or len(token_ids) != len(expected) or pae.shape != (len(expected),) * 2
            or not np.isfinite(pae).all()):
        raise ValueError(f"PAE tokens do not match TF–DNA residues for {name}")
    order = [token_index[key] for key in cif_ids]
    if esmfold:
        # cf-ef2 writes residue-level pLDDT in the same token order as PAE.
        values = np.asarray(full["token_plddts"], dtype=np.float32)
        if values.shape != (len(token_ids),):
            raise ValueError(f"Token confidences disagree with PAE for {name}")
        plddt_indices = order
    else:
        values = np.asarray(full["atom_plddts"], dtype=np.float32)
        atom_ids = np.asarray(cif["_atom_site.id"], dtype=int) - 1
        native_chains = np.asarray(full["atom_chain_ids"])
        if (values.shape != (len(chains),) or native_chains.shape != values.shape
                or not np.array_equal(np.sort(atom_ids), np.arange(len(chains)))
                or not np.array_equal(native_chains[atom_ids], chains)):
            raise ValueError(f"Atom confidences disagree with CIF for {name}")
        plddt_indices = atom_ids[selected]
    if not np.isfinite(values).all() or np.any((values < 0) | (values > 100)):
        raise ValueError(f"Invalid pLDDT for {name}")
    # Both ports index the chain-pair matrix by ascending asym ID (A, B, C).
    pairs = np.asarray(summary["chain_pair_iptm"], dtype=float)
    iptm, ptm = float(summary["iptm"]), float(summary["ptm"])
    if pairs.shape != (3, 3) or not np.isfinite(pairs).all() or not np.isfinite([iptm, ptm]).all():
        raise ValueError(f"Missing TF–DNA chain confidence for {name}")
    write_scoring_files(destination, name, structure, pae[np.ix_(order, order)],
                        values[plddt_indices] / 100, engine="colabfold_cuda",
                        iptm=iptm, ptm=ptm, pairs=pairs)


def _publish_job(stage, name, job, model):
    with job_output(stage, name) as destination:
        files = _native_files(stage / job["native_stem"], model)
        _convert_prediction(name, *files, job["lengths"], destination)


def _window_end(names, jobs, start, limit):
    # Bound temporary feature storage in addition to the number of prefetched jobs.
    # One window has the budget of 32 alignments of 256 tokens x 8192 rows.
    cells = 0
    for index in range(start, min(len(names), start + limit)):
        job = jobs[names[index]]
        cells += sum(job["lengths"]) * max(1, job["msa_depth"])
        if index > start and cells > _BATCH_SIZE * 256 * 8192:
            return index
    return min(len(names), start + limit)


def _convert_batch(stage, jobs, names, model):
    for name in names:
        try:
            _publish_job(stage, name, jobs[name], model)
        except (OSError, ValueError, TypeError, KeyError, IndexError, StopIteration, PDBConstructionException) as exc:
            raise ValueError(f"Could not prepare {model} scores for {name}: {exc}") from exc


def _run_batches(command, stage, jobs, lines, model):
    predictions = stage / "predictions"
    predictions.mkdir(exist_ok=True)
    names = []
    pending_lines = []
    for (name, job), line in zip(jobs.items(), lines, strict=True):
        if (predictions / name).is_dir():
            if not complete(predictions / name, name):
                raise ValueError(f"Incomplete checkpoint for {name} at {stage}")
            continue
        if all(p.is_file() for p in _native_files(stage / job["native_stem"], model)):
            # The native process may have finished this job before its parent was interrupted.
            try:
                _publish_job(stage, name, job, model)
                continue
            except (ValueError, TypeError, KeyError, IndexError, StopIteration, PDBConstructionException):
                pass  # A partial native file will be replaced by the new batch below.
        names.append(name)
        pending_lines.append(line)
    # At most one previous batch is being converted while the next one folds.
    with ThreadPoolExecutor(max_workers=1) as pool:
        return _predict_windows(command, stage, jobs, names, pending_lines, model, pool)


def _predict_windows(command, stage, jobs, names, pending_lines, model, pool):
    start = 0
    limit = _BATCH_SIZE
    conversion = None
    while start < len(names):
        stop = _window_end(names, jobs, start, limit)
        batch = f"inputs/batch-{Path(jobs[names[start]]['native_stem']).name}.txt"
        (stage / batch).write_text("\n".join(pending_lines[start:stop]) + "\n")
        # An interrupted writer can leave partial native files. A fresh attempt
        # must only consume files produced by this invocation of the executable.
        for name in names[start:stop]:
            for path in _native_files(stage / jobs[name]["native_stem"], model):
                path.unlink(missing_ok=True)
        args = [*command, f"--batch={batch}"]
        print(f"[predict:colabfold_cuda] jobs {start + 1}–{stop}: {shlex.join(args)}", file=sys.stderr)
        started = time.monotonic()
        memory_failure = False
        model_too_large = False
        with subprocess.Popen(args, cwd=stage, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, errors="replace") as process:
            for line in process.stdout:
                print(line, end="", file=sys.stderr, flush=True)
                message = line.lower()
                if "cannot put a model.bin" in message:
                    model_too_large = True
                if model_too_large or "do not fit this card" in message or "out of memory" in message:
                    memory_failure = True
            status = process.wait()
        elapsed = time.monotonic() - started
        if conversion is not None:
            conversion.result()
        batch_start = start
        for name in names[batch_start:stop]:
            if status and not all(p.is_file() for p in _native_files(stage / jobs[name]["native_stem"], model)):
                break
            start += 1
        completed = start - batch_start
        requested = stop - batch_start
        # Retry a smaller window even if the prefetch failed on its first job.
        # Never retry a single failed job or an oversized checkpoint in a loop.
        retry = bool(status and memory_failure and not model_too_large
                     and requested > 1 and completed < requested)
        event = {"started": started, "seconds": elapsed, "requested": requested,
                 "completed": completed, "status": status, "retry": retry,
                 "memory_limit": memory_failure, "batch": batch}
        with (stage / "batches.jsonl").open("a") as log:
            log.write(json.dumps(event) + "\n")
        print(f"[cuda-batch] requested={requested} completed={completed} "
              f"seconds={elapsed:.3f} memory_limit={int(memory_failure)}", file=sys.stderr)
        conversion = pool.submit(_convert_batch, stage, jobs, names[batch_start:start], model)
        if status:
            if not retry:
                if start < stop:
                    print(f"{model} stopped at {names[start]}. Rerun to resume from {stage}.", file=sys.stderr)
                    if memory_failure and model == "opendde_v2_cuda" and "--exact" not in command:
                        print("For short inputs on a shared GPU, try BOLTZSCAN_CF_OPENDDE_PRECISION=exact "
                              "with a new output directory.", file=sys.stderr)
                conversion.result()
                return status
            limit = completed or requested // 2
            print(f"Restarting {model} at {names[start]} after its GPU memory limit "
                  f"(next window <= {limit})", file=sys.stderr)
    if conversion is not None:
        conversion.result()
    return 0


def cuda_runtime(model):
    port = "ef2" if model == "esmfold2_cuda" else "af3"
    env_var = f"BOLTZSCAN_CF_{port.upper()}"
    executable = shutil.which(os.path.expanduser(os.environ.get(env_var, f"cf-{port}")))
    if not executable:
        raise FileNotFoundError(f"cf-{port} not found. Build colabfold-cuda with 'bash build.sh {port}' "
                                f"and set {env_var} to the executable or add it to PATH.")
    executable = Path(executable).resolve()
    weights = Path(os.environ.get("BOLTZSCAN_CF_WEIGHTS", "~/.cache/localfold")).expanduser().resolve()
    flags = [*_FOLD_FLAGS[model], f"--weights-dir={weights}"]
    if model == "opendde_v2_cuda":
        precision = os.environ.get("BOLTZSCAN_CF_OPENDDE_PRECISION", "fast")
        if precision not in {"fast", "exact"}:
            raise ValueError("BOLTZSCAN_CF_OPENDDE_PRECISION must be fast or exact")
        if precision == "exact":
            # The FP32 path avoids the additional resident FP16 weight copies.
            flags.append("--exact")
    return executable, flags


def run_colabfold_cuda(input_dir, output, *, model, seed):
    """Keep recoverable per-job checkpoints and publish each complete prediction arm atomically."""
    if seed is not None and not 0 <= seed < 2**64:
        raise ValueError(f"{model} requires an unsigned 64-bit seed")
    executable, flags = cuda_runtime(model)
    if seed is not None:
        flags.append(f"--seed={seed}")

    input_dir, output = Path(input_dir).resolve(), Path(output).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{output.name}-", dir=output.parent) as temporary:
        prepared = Path(temporary)
        started = time.monotonic()
        jobs, lines = _prepare_batch(input_dir, prepared, model)
        print(f"[cuda-inputs] jobs={len(jobs)} seconds={time.monotonic() - started:.3f}", file=sys.stderr)
        weights = Path(next(flag.split("=", 1)[1] for flag in flags if flag.startswith("--weights-dir=")))
        metadata = {"engine": "colabfold_cuda", "model": model, "input_dir": str(input_dir),
                    "output_dir": str(output / "predictions"), "msa_source": "input_yaml",
                    "parameters": {"executable": str(executable), "flags": flags, "seed": seed,
                                   "weights": cuda_weights(model, weights),
                                   "binary_sha256": sha256(executable)},
                    "jobs": jobs}
        with checkpoint(output, prepared, metadata, jobs) as pending:
            if pending is None:
                for job in jobs.values():
                    if not all(p.is_file() for p in _native_files(output / job["native_stem"], model)):
                        raise FileExistsError(f"Incomplete {model} native output at {output}")
                return 0
            try:
                status = _run_batches([str(executable), *flags], pending, jobs, lines, model)
            finally:
                record_downloaded_weights(pending, cuda_dir=weights)
            if not status:
                publish_arm(pending, output, jobs)
            return status
