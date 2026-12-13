"""Rescore the strongest model inputs for each TF with ESMFold2."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from boltzscan.artifacts import read_table, sha256

from boltzscan.predict.runners import native_prediction_dir, run_prediction
from boltzscan.utils.boltz_input import (
    _build_msa_dct,
    _resolve_msa_path,
    write_full_model_inputs,
)
from boltzscan.utils.ipsae_score import print_ipsae_warnings, score_ipsae_table


_REQUIRED_COLUMNS = frozenset({
    'model_id', 'tf_name', 'tf_seq', 'canonical_dsdna', 'ipsae',
})

# The shared scorer uses historical Boltz column names for both engines.
# Give published refold metrics an explicit ESMFold2 provenance.
ESMFOLD2_SCORE_COLUMNS = {
    'ipsae': 'esmfold2_ipsae',
    'ipsae_asym_min': 'esmfold2_ipsae_asym_min',
    'boltz_iptm': 'esmfold2_iptm',
    'ipsae_iptm': 'esmfold2_ipsae_iptm',
    'iptm_diff': 'esmfold2_iptm_diff',
    'boltz_iptm_global': 'esmfold2_iptm_global',
    'boltz_iptm_asym_min': 'esmfold2_iptm_asym_min',
    'ipsae_iptm_asym_min': 'esmfold2_ipsae_iptm_asym_min',
    'pDockQ': 'esmfold2_pDockQ',
}


@dataclass(frozen=True)
class RefoldSummary:
    output: Path
    work_dir: Path
    selected: int
    tf_count: int
    scored: int


def _select_topk(table: pd.DataFrame, top_k: int) -> pd.DataFrame:
    if top_k < 1:
        raise ValueError('--top-k must be at least 1')
    missing = sorted(_REQUIRED_COLUMNS.difference(table.columns))
    if missing:
        raise ValueError('Input score table is missing: ' + ', '.join(missing))
    if table.empty:
        raise ValueError('Input score table is empty')
    for column in ('model_id', 'tf_name', 'tf_seq', 'canonical_dsdna'):
        if table[column].isna().any() or table[column].astype(str).str.strip().eq('').any():
            raise ValueError(f'Input score table has blank {column} values')
    if table['model_id'].duplicated().any():
        raise ValueError('Input score table contains duplicate model_id values')

    scores = pd.to_numeric(table['ipsae'], errors='coerce')
    if (~table['ipsae'].isna() & scores.isna()).any():
        raise ValueError('Input score table contains nonnumeric ipsae values')
    eligible = table.loc[np.isfinite(scores)].copy()
    eligible['ipsae'] = scores.loc[eligible.index]
    missing_tfs = sorted(set(table['tf_name']) - set(eligible['tf_name']))
    if missing_tfs:
        raise ValueError('No finite ipSAE score for TF(s): ' + ', '.join(missing_tfs))

    selected = eligible.sort_values(
        ['tf_name', 'ipsae', 'model_id'],
        ascending=[True, False, True],
        kind='mergesort',
    ).groupby('tf_name', sort=False).head(top_k)
    return selected.loc[:, table.columns].reset_index(drop=True)


def _input_stem(path: Path) -> str:
    name = path.name
    return name[:-7] if name.endswith('.csv.gz') else path.stem


def _msa_paths(selected: pd.DataFrame, msa_dir: str | Path | None) -> dict[str, str] | None:
    if msa_dir is None:
        return None
    msa_dir = Path(msa_dir)
    if not msa_dir.is_dir():
        raise FileNotFoundError(f'MSA directory not found: {msa_dir}')
    available = _build_msa_dct(msa_dir)
    paths = {}
    for tf_name in selected['tf_name'].unique():
        path = _resolve_msa_path(tf_name, available)
        if path is None:
            raise FileNotFoundError(f'No 0.a3m MSA found for TF {tf_name} under {msa_dir}')
        paths[tf_name] = str(Path(path).resolve())
    return paths


def _work_dir(source: Path, selected: pd.DataFrame, top_k: int, seed: int | None,
              msa_paths: dict[str, str] | None) -> Path:
    identity = {
        'source': str(source.resolve()),
        'selected': selected[['model_id', 'tf_seq', 'canonical_dsdna']].to_dict('records'),
        'seed': seed,
        'msa': {tf: sha256(path) for tf, path in (msa_paths or {}).items()},
    }
    digest = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()[:12]
    root = source.parent.parent if source.parent.name == 'results' else source.parent
    return root / 'refold_topk' / f'{_input_stem(source)}_top{top_k}_{digest}'


def refold_topk(
    score_file: str | Path,
    *,
    top_k: int = 20,
    model: str = 'esmfold2',
    seed: int | None = None,
    processes: int = 1,
    msa_dir: str | Path | None = None,
) -> RefoldSummary:
    """Fold each TF's top-k inputs and publish explicitly named ESMFold2 scores.

    The source CSV supplies every protein and DNA sequence. By default the
    ESMFold2 inputs use no MSA, as in the normal ESMFold2 run workflow.
    ``msa_dir`` can provide existing per-TF A3M files explicitly.
    """
    source = Path(score_file)
    if model not in ('esmfold2', 'esmfold2_cuda'):
        raise ValueError(f'Unsupported ESMFold2 refold model: {model}')
    if not source.is_file():
        raise FileNotFoundError(f'Input score table not found: {source}')
    if processes < 1:
        raise ValueError('--processes must be at least 1')
    table = read_table(source)
    selected = _select_topk(table, top_k)
    msa_paths = _msa_paths(selected, msa_dir)
    work_dir = _work_dir(source, selected, top_k, seed, msa_paths)
    suffix = '' if model == 'esmfold2' else f'_{model}'
    work_dir = work_dir.with_name(work_dir.name + suffix)
    input_dir = work_dir / 'inputs' / 'full'
    output = source.parent / f'{_input_stem(source)}_refold_top{top_k}{suffix}.csv.gz'
    selected_file = work_dir / 'selected_model_inputs.csv.gz'
    prediction_dir = native_prediction_dir(input_dir, work_dir, model)

    existing = {path.stem for path in input_dir.glob('*.yaml')}
    expected = set(selected['model_id'])
    if existing and existing != expected:
        raise FileExistsError(
            f'Existing refold inputs differ from the selected model IDs in {input_dir}'
        )

    work_dir.mkdir(parents=True, exist_ok=True)
    selected.to_csv(selected_file, index=False, compression='gzip')
    write_full_model_inputs(selected, input_dir, msa_paths=msa_paths)
    for tf_name, group in selected.groupby('tf_name', sort=False):
        print(f'Refold selection: {tf_name}: {len(group)} model inputs (top {top_k})')
    print(f'Refold input: {source}; {len(selected)} inputs across {selected.tf_name.nunique()} TF(s)')
    print(f'ESMFold2 inputs: {input_dir}; MSA={"supplied" if msa_paths else "empty"}')

    result = run_prediction(input_dir, work_dir, model=model, seed=seed,
                            log_output=True)
    if result != 0:
        raise RuntimeError(f'ESMFold2 prediction failed with exit code {result}; see {prediction_dir}')

    staged_score = work_dir / 'refold_scores.csv.gz'
    summary = score_ipsae_table(
        res_dir=prediction_dir,
        score_file=selected_file,
        output=staged_score,
        id_col='model_id',
        processes=processes,
    )
    print_ipsae_warnings(summary.warnings)
    scored = read_table(staged_score)
    if (len(scored) != len(selected) or
            set(scored['model_id']) != expected or
            scored['ipsae'].isna().any()):
        raise RuntimeError(
            f'Incomplete refold scores: expected {len(selected)} selected model inputs; '
            f'found {scored["ipsae"].notna().sum()} scored rows. See {prediction_dir}'
        )
    if not set(table.columns).issubset(scored.columns):
        raise RuntimeError('Refold score output is missing source CSV columns')
    temporary_output = output.with_name(output.name + '.tmp')
    scored.loc[:, table.columns].rename(columns=ESMFOLD2_SCORE_COLUMNS).to_csv(
        temporary_output, index=False, compression='gzip'
    )
    temporary_output.replace(output)
    print(f'Refold ipSAE: {len(scored)}/{len(selected)} model inputs scored -> {output}')
    return RefoldSummary(
        output=output,
        work_dir=work_dir,
        selected=len(selected),
        tf_count=int(selected['tf_name'].nunique()),
        scored=len(scored),
    )
