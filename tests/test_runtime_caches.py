"""Optional integration checks in the same interpreters used by the CLI."""

import os
from pathlib import Path
import subprocess
import textwrap

import pytest


def _check(variable, source, program):
    python = os.environ.get(variable)
    if not python:
        pytest.skip(f"{variable} is not configured")
    repo = Path(__file__).resolve().parents[1]
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(repo), str(repo / source)]),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    subprocess.run([python, "-c", textwrap.dedent(program)], env=env, check=True, timeout=90)


def test_boltz_concurrent_msa_cache(tmp_path):
    (tmp_path / "a.a3m").write_text(">tf\nMGAL\n>hit\nMG-L\n")
    _check("BOLTZSCAN_BOLTZ_PYTHON", "boltzscan/boltz/src", f"""
        from pathlib import Path
        import multiprocessing
        from boltz.data.msa.cache import load_msa, processed_msa_id
        directory = Path({str(tmp_path)!r})
        raw = directory / "a.a3m"
        with multiprocessing.get_context("fork").Pool(3) as pool:
            keys = pool.starmap(processed_msa_id, [(raw, directory, 128)] * 12)
        assert len(set(keys)) == len(list(directory.glob("*.npz"))) == 1
        file = directory / (keys[0] + ".npz")
        data = load_msa(file)
        assert load_msa(file) is data and not data.residues.flags.writeable
        assert processed_msa_id(raw, directory, 1) != keys[0]
        raw.write_text(">tf\\nMGAW\\n")
        assert processed_msa_id(raw, directory, 128) != keys[0]
    """)


def test_esm_cache_scatter_and_eviction():
    _check("BOLTZSCAN_ESMFOLD_PYTHON", "boltzscan/esm", """
        from functools import partial
        from types import SimpleNamespace
        import torch
        from transformers.models.esmfold2.modeling_esmfold2_common import compute_lm_hidden_states
        from boltzscan.predict._esmfold_worker import _ProteinStateCache

        def encoder(input_ids, sequence_id, output_hidden_states):
            x = input_ids * 100 + sequence_id
            return SimpleNamespace(hidden_states=x.float()[None,:,:,None].expand(3,-1,-1,4))

        native = partial(compute_lm_hidden_states, encoder)
        cache = _ProteinStateCache(native, 192)
        for ids, chains, residues, types, pad in [
            ([3,4,5,2,2], [1,1,1,2,3], [1,2,3,1,1], [0,0,0,1,1], [1]*5),
            ([2,2,3,4,5,2,2,1], [2,2,1,1,1,3,3,0], [1,2,1,2,3,1,2,0],
             [1,1,0,0,0,1,1,0], [1]*7+[0]),
            ([3,5,5,2,2], [1,1,1,2,3], [1,2,3,1,1], [0,0,0,1,1], [1]*5),
            ([3,4,5,2,2], [1,1,1,2,3], [1,2,3,1,1], [0,0,0,1,1], [1]*5),
        ]:
            args = [torch.tensor([x]) for x in (ids, chains, residues, types)]
            args.append(torch.tensor([pad], dtype=torch.bool))
            with torch.inference_mode():
                assert torch.equal(native(*args), cache(*args))
        assert cache.hits == 1 and cache.misses == 3 and len(cache.entries) == 1
    """)
