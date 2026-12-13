"""Shared prediction files consumed by the BoltzScan TF–DNA scorer."""

import json
import shutil

import numpy as np


def scoring_paths(destination, name):
    stem = f"{name}_model_0"
    return (destination / f"{stem}.cif", destination / f"pae_{stem}.npz",
            destination / f"plddt_{stem}.npz", destination / f"confidence_{stem}.json")


def complete(directory, name):
    return all(path.is_file() and path.stat().st_size > 0
               for path in scoring_paths(directory, name))


def write_scoring_files(destination, name, structure, pae, plddt, *, engine, iptm, ptm, pairs):
    """Write arrays in CIF residue order, with pLDDT on the Boltz 0–1 scale."""
    destination.mkdir()
    cif_path, pae_path, plddt_path, confidence_path = scoring_paths(destination, name)
    shutil.copyfile(structure, cif_path)
    np.savez_compressed(pae_path, pae=pae)
    np.savez_compressed(plddt_path, plddt=plddt)
    confidence = {"engine": engine, "iptm": iptm, "ptm": ptm,
                  "pair_chains_iptm": {i: dict(enumerate(row.tolist())) for i, row in enumerate(pairs)}}
    confidence_path.write_text(json.dumps(confidence, allow_nan=False) + "\n")
