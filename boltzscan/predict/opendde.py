"""Run an external OpenDDE 2.0 runtime and prepare TF–DNA scoring files."""

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
import yaml

from boltzscan.predict.checkpoint import checkpoint, job_output, publish_arm
from boltzscan.predict.scoring_files import complete, write_scoring_files

_CHECKPOINTS = {"opendde_v1": "opendde.pt", "opendde_v2": "opendde_v2.pt"}
_CHAINS = ("A", "B", "C")
_SAMPLING_STEPS = 200
_RECYCLING_CYCLES = 10
_DTYPE = "bf16"
_RUNTIME_ENV = ("CUDA_VISIBLE_DEVICES", "OPENDDE_KERNEL")


def _prepare_jobs(input_dir, stage, seed):
    batches = {"with_msa": [], "no_msa": []}
    staged_msas = {}
    digests = {}
    chain_ids = {}
    inputs = stage / "inputs"
    inputs.mkdir()
    for path in sorted(Path(input_dir).glob("*.yaml")):
        name = path.stem
        if not name.strip() or name in {".", ".."} or name.casefold() == "err" or "\\" in name:
            raise ValueError(f"Invalid OpenDDE job name: {name!r}")
        source = path.read_bytes()
        spec = yaml.safe_load(source)
        if spec.keys() - {"version", "sequences"}:
            raise ValueError(f"OpenDDE accepts sequence-only YAML inputs: {path}")
        for entry in spec["sequences"]:
            entity, payload = next(iter(entry.items()))
            fields = {"id", "sequence"} | ({"msa"} if entity == "protein" else set())
            if payload.keys() - fields:
                raise ValueError(f"Unsupported OpenDDE {entity} fields in {path}")
        protein = next(entry["protein"] for entry in spec["sequences"] if "protein" in entry)
        strands = []
        source_ids = [protein["id"] if isinstance(protein["id"], str) else protein["id"][0]]
        for entry in spec["sequences"]:
            if "dna" in entry:
                dna = entry["dna"]
                copies = 1 if isinstance(dna["id"], str) else len(dna["id"])
                strands.extend([dna["sequence"]] * copies)
                source_ids.extend([dna["id"]] if isinstance(dna["id"], str) else dna["id"])
        chain_ids[name] = source_ids
        protein_entry = {"sequence": protein["sequence"], "count": 1, "id": ["A"]}
        msa = protein.get("msa")
        digest = hashlib.sha256(source)
        batch = "no_msa"
        if isinstance(msa, str) and msa not in {"", "empty"}:
            msa_path = Path(msa).resolve()
            if msa_path not in staged_msas:
                alignment = msa_path.read_bytes()
                relative = f"inputs/msa-{len(staged_msas)}.a3m"
                (stage / relative).write_bytes(alignment)
                staged_msas[msa_path] = (relative, hashlib.sha256(alignment).digest())
            relative, msa_digest = staged_msas[msa_path]
            digest.update(msa_digest)
            protein_entry["unpairedMsaPath"] = relative
            batch = "with_msa"
        job = {"name": name, "sequences": [
            {"proteinChain": protein_entry},
            *({"dnaSequence": {"sequence": seq, "count": 1, "id": [chain]}}
              for chain, seq in zip(_CHAINS[1:], strands)),
        ]}
        if seed is not None:
            job["modelSeeds"] = [seed]
        batches[batch].append(job)
        digests[name] = digest.hexdigest()
    return batches, digests, chain_ids


def _runtime_command(stage, data_dir, device):
    image = os.environ.get("BOLTZSCAN_OPENDDE_IMAGE")
    if image:
        docker = shutil.which("docker")
        if docker is None:
            raise FileNotFoundError("Docker is required when BOLTZSCAN_OPENDDE_IMAGE is set")
        command = [docker, "run", "--rm", "--user", f"{os.getuid()}:{os.getgid()}",
                   "--workdir", "/boltzscan", "-e", "HOME=/tmp",
                   "-e", "OPENDDE_ROOT_DIR=/opendde-data",
                   "-v", f"{stage}:/boltzscan", "-v", f"{data_dir}:/opendde-data"]
        if device != "cpu":
            command.extend(["--gpus", "all"])
        for variable in _RUNTIME_ENV:
            if variable in os.environ:
                command.extend(["-e", variable])
        return [*command, image, "opendde"], {"docker_image": image}

    executable = os.environ.get("BOLTZSCAN_OPENDDE_EXECUTABLE", "opendde")
    resolved = shutil.which(os.path.expanduser(executable))
    if resolved is None:
        raise FileNotFoundError(
            "OpenDDE CLI not found. Set BOLTZSCAN_OPENDDE_EXECUTABLE to an OpenDDE 2.0 "
            "executable or BOLTZSCAN_OPENDDE_IMAGE to aurekaresearch/opendde:v2."
        )
    resolved = str(Path(resolved).absolute())
    return [resolved], {"executable": resolved}


def _write_scoring_files(name, source, destination):
    """Align native residue PAE and atom pLDDT to the scorer's CIF order."""
    structure = source / f"{name}_sample_0.cif"
    full = json.loads((source / f"{name}_full_data_sample_0.json").read_text())
    summary = json.loads((source / f"{name}_summary_confidence_sample_0.json").read_text())
    cif = MMCIF2Dict(str(structure))
    chain_ids = cif["_atom_site.label_asym_id"]
    atom_names = cif["_atom_site.label_atom_id"]
    atom_ids = np.asarray(cif["_atom_site.id"], dtype=int) - 1
    atom_tokens = np.asarray(full["atom_to_token_idx"], dtype=int)
    asym_ids = np.asarray(full["token_asym_id"], dtype=int)
    pae = np.asarray(full["token_pair_pae"], dtype=np.float32)
    plddt = np.asarray(full["atom_plddt"], dtype=np.float32)
    if (set(chain_ids) != set(_CHAINS) or len(atom_ids) != len(atom_tokens)
            or not np.array_equal(np.sort(atom_ids), np.arange(len(atom_tokens)))
            or plddt.shape != atom_tokens.shape or pae.shape != (len(asym_ids),) * 2
            or not np.isfinite(pae).all() or not np.isfinite(plddt).all()):
        raise ValueError(f"OpenDDE structure and confidence dimensions disagree for {name}")
    selected = [
        (atom_id, chain_id) for atom_id, chain_id, atom_name in zip(atom_ids, chain_ids, atom_names)
        if atom_name == ("CA" if chain_id == "A" else "C1'")
    ]
    representative_atoms = np.asarray([atom_id for atom_id, _ in selected], dtype=int)
    token_order = atom_tokens[representative_atoms]
    if not np.array_equal(np.sort(token_order), np.arange(len(asym_ids))):
        raise ValueError(f"OpenDDE PAE tokens do not map one-to-one to TF–DNA residues for {name}")
    native_pairs = np.asarray(summary["chain_pair_iptm"], dtype=float)
    chain_order = [
        {asym_ids[token] for token, (_, chain_id) in zip(token_order, selected) if chain_id == chain}
        for chain in _CHAINS
    ]
    iptm, ptm = float(summary["iptm"]), float(summary["ptm"])
    if (any(len(ids) != 1 for ids in chain_order) or native_pairs.shape != (3, 3)
            or not np.isfinite(native_pairs).all() or not np.isfinite([iptm, ptm]).all()):
        raise ValueError(f"OpenDDE chain confidence does not match chains A/B/C for {name}")
    order = [ids.pop() for ids in chain_order]
    if sorted(order) != [0, 1, 2]:
        raise ValueError(f"Invalid OpenDDE confidence chain indices for {name}")

    write_scoring_files(destination, name, structure, pae[np.ix_(token_order, token_order)],
                        plddt[representative_atoms], engine="opendde", iptm=iptm, ptm=ptm,
                        pairs=native_pairs[np.ix_(order, order)])


def opendde_settings(model):
    data = Path(os.environ.get("OPENDDE_ROOT_DIR", "~/.cache/opendde")).expanduser().resolve()
    checkpoint = data / "checkpoint" / _CHECKPOINTS[model]
    if not checkpoint.is_file():
        raise FileNotFoundError(f"OpenDDE checkpoint not found: {checkpoint}; set OPENDDE_ROOT_DIR")
    device = os.environ.get("BOLTZSCAN_OPENDDE_DEVICE", "auto")
    if device not in {"auto", "cuda", "cpu", "mps"}:
        raise ValueError(f"Invalid BOLTZSCAN_OPENDDE_DEVICE: {device!r}")
    return data, checkpoint, device


def run_opendde(input_dir, output, *, model, seed):
    """Publish a complete arm only once all jobs have scoreable predictions."""
    if seed is not None and not 0 <= seed < 2**32:
        raise ValueError("OpenDDE seed must be between 0 and 4294967295")
    data, weights, device = opendde_settings(model)

    output = Path(output).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{output.name}-", dir=output.parent) as temporary:
        stage = Path(temporary)
        batches, digests, chain_ids = _prepare_jobs(input_dir, stage, seed)
        command, runtime = _runtime_command(output.with_name(f".{output.name}.pending"), data, device)
        stat = weights.stat()
        parameters = {
            "engine": "opendde", "model": model, "input_dir": str(Path(input_dir).resolve()),
            "output_dir": str(output / "predictions"), "msa_source": "input_yaml",
            "parameters": {**runtime, "checkpoint": str(weights),
                           "checkpoint_size": stat.st_size, "checkpoint_mtime_ns": stat.st_mtime_ns,
                           "seed": seed, "device": device, "samples": 1,
                           "sampling_steps": _SAMPLING_STEPS, "recycling_cycles": _RECYCLING_CYCLES,
                           "dtype": _DTYPE,
                           "runtime_environment": {key: os.environ[key] for key in _RUNTIME_ENV if key in os.environ},
                           "msa_jobs": len(batches["with_msa"]),
                           "no_msa_jobs": len(batches["no_msa"])},
            "input_sha256": digests, "chain_ids": chain_ids,
        }
        with checkpoint(output, stage, parameters, digests) as pending:
            if pending is None:
                return 0
            status = _run_batches(pending, batches, command, data, device, model)
            if not status:
                publish_arm(pending, output, digests)
            return status


def _recover_job(stage, batch, name):
    sources = list((stage / "native" / batch / name).glob("seed_*/predictions"))
    if len(sources) != 1:
        raise RuntimeError(f"OpenDDE did not produce one prediction for {name}. Check the prediction log.")
    with job_output(stage, name) as destination:
        _write_scoring_files(name, sources[0], destination)


def _run_batches(stage, batches, command, data, device, model):
    env = {**os.environ, "OPENDDE_ROOT_DIR": str(data)}
    for batch, jobs in batches.items():
        remaining = []
        for job in jobs:
            name = job["name"]
            if complete(stage / "predictions" / name, name):
                continue
            source = stage / "native" / batch / name
            if source.exists():
                try:
                    _recover_job(stage, batch, name)
                    continue
                except (OSError, ValueError, RuntimeError, TypeError, KeyError, IndexError):
                    # Preserve interrupted files outside the next OpenDDE output tree.
                    source.rename(Path(tempfile.mkdtemp(dir=stage, prefix=".partial-")) / name)
            remaining.append(job)
        jobs = remaining
        if not jobs:
            continue
        job_file = f"inputs/{batch}.json"
        (stage / job_file).write_text(json.dumps(jobs, indent=2) + "\n")
        native = f"native/{batch}"
        args = [*command, "pred", "-i", job_file, "-o", native, "-n", model,
                "--use_msa", str(batch == "with_msa").lower(), "--use_template", "false",
                "--use_rna_msa", "false", "--need_atom_confidence", "true",
                "--sample", "1", "--step", str(_SAMPLING_STEPS),
                "--cycle", str(_RECYCLING_CYCLES), "--dtype", _DTYPE, "--device", device]
        print(f"[predict:opendde] {model}: {len(jobs)} job(s), {batch}", file=sys.stderr)
        with subprocess.Popen(args, cwd=stage, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, errors="replace") as process:
            for line in process.stdout:
                print(line, end="", file=sys.stderr, flush=True)
            status = process.wait()
        if status:
            # Native files already written are recovered on the next invocation.
            return status
        for job in jobs:
            _recover_job(stage, batch, job["name"])
    return 0
