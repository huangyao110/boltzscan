"""The concise, auditable TF--DNA workflow used by ``boltzscan run``.

This module is intentionally a thin orchestration layer.  The scientific
rules live with their data transformations:

* promoter-local FIMO de-duplication and model-input collapse live in
  :mod:`boltzscan.utils.boltz_input`;
* reusable structure-interface cropping lives in :mod:`boltzscan.interface`.

Keeping those rules out of task-local notebooks/scripts makes the two output
levels reproducible across species and experiments.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import tempfile
import shutil
from types import SimpleNamespace

from boltzscan.artifacts import (
    archive_outputs, atomic_path, files_digest, fingerprint, read_manifest, read_table, sha256, write_manifest,
)

from boltzscan.predict.runners import PREDICTION_MODELS, native_prediction_prefix, prediction_root_name
from boltzscan.predict.selection import read_run_config, select_model
from boltzscan.toolchain import pwm_reference_dir


_STAGES = {'all', 'prepare', 'predict', 'score'}
_RUN_CONFIG = 'run_config.json'


@dataclass(frozen=True)
class TfDnaRunSummary:
    """Locations produced or reused by a run-level TF--DNA workflow."""

    out_dir: Path
    candidates_dir: Path
    full_input_dir: Path
    crop_input_dir: Path | None
    predictions_dir: Path
    results_dir: Path


def _selected_stages(stage):
    if stage not in _STAGES:
        raise ValueError(f"Unknown run stage: {stage}")
    return ('prepare', 'predict', 'score') if stage == 'all' else (stage,)


def _write_run_config(out_dir, *, model, crop, seed, query=None):
    path = Path(out_dir) / _RUN_CONFIG
    config = {'schema_version': 1, 'model': model, 'crop': crop, 'seed': seed}
    if query:
        config['dna_query'] = query
    write_manifest(path, config)
    return path


def _resolve_run_settings(out_dir, *, prepare, reuse, model, crop, seed, speed_kernel):
    config_path = Path(out_dir) / _RUN_CONFIG
    use_existing = not prepare or (reuse and config_path.is_file())
    config = read_run_config(out_dir, required=True) if use_existing else {}
    effective_model = select_model(model, speed_kernel, run_dir=out_dir, config=config, strict=True)
    if not use_existing:
        return effective_model, crop, seed, False

    saved_model = config['model']
    requested = {'crop': crop, 'seed': seed}
    for name, value in requested.items():
        if value is not None and value != config.get(name):
            raise ValueError(
                f"--{name}={value} conflicts with {config_path.name}: "
                f"{config.get(name)}"
            )
    return effective_model, config.get('crop'), config.get('seed'), effective_model != saved_model


def _normalise_excluded_species(values):
    result = []
    for value in values or ():
        result.extend(part.strip() for part in str(value).split(',') if part.strip())
    return tuple(dict.fromkeys(result))


def _refuse_existing(path, label, reuse):
    if path.exists() and any(path.iterdir()) and not reuse:
        raise FileExistsError(
            f"{label} already exists at {path}. Pass --resume to use its existing outputs "
            "or choose a new --run directory."
        )


def _pwm_key(refs, tf_fasta, pfam, exclusions, clustered):
    from boltzscan.pwmmap.pfam import resolve_runtime_pfam

    reference = ['ref_dbd.fasta', 'ref_index.tsv', 'build_manifest.json',
                 'release_manifest.json', 'motif_clusters.tsv']
    return fingerprint({
        'version': 1, 'tf': sha256(tf_fasta), 'clustered': clustered,
        'excluded': sorted(exclusions), 'pfam': sha256(resolve_runtime_pfam(refs, explicit=pfam)),
        'refs': {name: sha256(refs / name) for name in reference if (refs / name).is_file()},
        'motifs': files_digest(refs / 'motif_store', '**/*'),
    })


def _pwm_outputs(pwm):
    return fingerprint([sha256(pwm / 'tf2pwms.json'), files_digest(pwm / 'meme', '*.meme'),
                        sha256(pwm / 'pwm_mapping.json')])


def _refresh_inputs(run, scan, table, crop, requires_msa):
    """Retire stale inputs and predictions only when a model dependency changes."""
    manifest = run / '.preparation.json'
    previous = read_manifest(manifest)
    columns = ['model_id', 'tf_name', 'tf_seq', 'canonical_dsdna']
    if crop is not None and 'n_promoter_candidates' in table:
        columns.append('n_promoter_candidates')
    msa = files_digest(run / 'msa', '*/0.a3m') if requires_msa else None
    key = fingerprint([crop, table[columns].sort_values('model_id').to_dict('records'), msa])
    mapping = sha256(scan.promoter_level)
    query_file = run / 'scan/dna_queries.json'
    query_digest = sha256(query_file) if query_file.exists() else None
    arm = 'interface' if crop is not None else 'full'
    verified = (previous.get('model_inputs') == key and previous.get('yaml') is not None
                and previous['yaml'] == files_digest(run / 'inputs' / arm, '*.yaml'))
    if previous.get('model_inputs') != key and ((run / 'inputs').exists() or previous):
        paths = {run / 'inputs'}
        for model in PREDICTION_MODELS:
            paths.add(run / prediction_root_name(model))
            for arm in ('full', 'interface', f'crop{crop}'):
                name = native_prediction_prefix(model) + arm
                paths.update((run / name, run / f'.{name}.pending'))
        archive_outputs(run, paths)
    elif not verified and previous.get('yaml'):
        # Restore the generated inputs from the verified table on --resume.
        archive_outputs(run, [run / 'inputs' / arm])
    if (previous.get('mapping') != mapping or previous.get('model_inputs') != key
            or previous.get('queries') != query_digest):
        archive_outputs(run, [run / 'results', run / 'reports', run / 'scores'])
    return manifest, {'model_inputs': key, 'mapping': mapping, 'msa': msa, 'queries': query_digest,
                      'yaml': previous['yaml'] if verified else None}


def _resolve_pwm_inputs(
    *,
    tf_fasta,
    out_dir,
    refs,
    exclude_species,
    collapse_clusters,
    cpu,
    reuse,
    pfam=None,
    domtbl=None,
):
    """Map the run TFs and return its motif, mapping, and DBD paths."""
    from boltzscan.pwmmap.mapper import map_species

    out_dir = Path(out_dir)
    pwm_dir = out_dir / 'pwm'
    _refuse_existing(pwm_dir, 'PWM mapping directory', reuse)
    refs_for_mapping = pwm_reference_dir(refs)
    mapping_json = pwm_dir / 'tf2pwms.json'
    cache = pwm_dir / '.sources.json'
    key = _pwm_key(refs_for_mapping, tf_fasta, pfam, exclude_species, collapse_clusters)
    if reuse:
        previous = read_manifest(cache)
        if (previous.get('inputs') == key and mapping_json.is_file()
                and (pwm_dir / 'pwm_mapping.json').is_file()
                and previous.get('outputs') == _pwm_outputs(pwm_dir)):
            return pwm_dir / 'meme', mapping_json, pwm_dir / 'pfam.domtbl'
        archive_outputs(out_dir, [pwm_dir, out_dir / 'refs_loso'])
    if exclude_species:
        from boltzscan.pwmmap.leaveout import create_reference_subset

        subset_dir = out_dir / 'refs_loso'
        if subset_dir.exists():
            if not reuse:
                raise FileExistsError(
                    f"LOSO reference subset already exists at {subset_dir}. Pass --resume "
                    "to use this immutable subset or choose a new --run directory."
                )
        else:
            summary = create_reference_subset(
                refs_for_mapping,
                subset_dir,
                exclude_species=list(exclude_species),
            )
            print(
                f"LOSO reference subset: retained {summary.n_retained_dbd_rows}/"
                f"{summary.n_input_dbd_rows} DBD records after excluding "
                f"{', '.join(exclude_species)}"
            )
        refs_for_mapping = subset_dir

    # Cluster representatives are optional; when requested after a LOSO
    # subset, cluster only the filtered store so target-species motifs cannot
    # influence representative choice.
    if collapse_clusters and exclude_species:
        from boltzscan.pwmmap.cluster import cluster_reference_motifs

        cluster_reference_motifs(refs_dir=refs_for_mapping, cpu=cpu)
    summary = map_species(
        species_fasta=tf_fasta,
        out_dir=pwm_dir,
        refs_dir=refs_for_mapping,
        domtbl=domtbl,
        pfam=pfam,
        cpu=cpu,
        collapse_clusters=collapse_clusters,
    )
    write_manifest(cache, {'inputs': key, 'outputs': _pwm_outputs(pwm_dir)})
    print(
        f"PWM transfer: {summary.n_mapped}/{summary.n_species_tfs} TFs mapped; "
        f"{summary.n_motifs} scan-ready motif(s)"
    )
    return pwm_dir / 'meme', mapping_json, pwm_dir / 'pfam.domtbl'


def _run_prepare_stage(
    *,
    tf_fasta,
    promoters,
    out_dir,
    refs,
    exclude_species,
    collapse_clusters,
    pvalue,
    overlap_thresh,
    dna_flank,
    crop,
    model,
    reuse,
    pfam=None,
    reverse=False,
    db=None,
    all_tfs=False,
):
    """Map PWMs, scan promoters, and materialize model inputs."""
    from boltzscan.fimocistarget.runner import run_fimo_scan
    from boltzscan.utils.boltz_input import (
        write_fimo_model_yamls,
        write_full_model_inputs,
    )

    out_dir = Path(out_dir)
    from boltzscan.predict.runners import available_cpu_count
    from boltzscan.runlog import CommandLog

    cpu = available_cpu_count()

    with CommandLog(
        out_dir / 'map-pwm.log',
        ['boltzscan', 'run', 'step=pwm-map'],
        SimpleNamespace(
            refs=refs,
            pfam=pfam,
            exclude_species=list(exclude_species),
            pwm_clustered=collapse_clusters,
            cpu=cpu,
            reuse=reuse,
        ),
    ):
        if db:
            from boltzscan.dnatf import database_mapping

            motif_dir, tf2pwms_path, _resolved_domtbl = database_mapping(db, out_dir)
        elif all_tfs:
            motif_dir = tf2pwms_path = _resolved_domtbl = None
        else:
            motif_dir, tf2pwms_path, _resolved_domtbl = _resolve_pwm_inputs(
                tf_fasta=tf_fasta,
                out_dir=out_dir,
                refs=refs,
                exclude_species=exclude_species,
                collapse_clusters=collapse_clusters,
                cpu=cpu,
                reuse=reuse,
                pfam=pfam,
            )

    scan_dir = out_dir / 'scan'
    if not reuse:
        _refuse_existing(scan_dir, 'FIMO scan directory', reuse)
    with CommandLog(
        out_dir / 'fimo-scan.log',
        ['boltzscan', 'run', 'step=fimo-scan'],
        SimpleNamespace(
            promoters=promoters,
            motif_dir=motif_dir,
            tf2pwms=tf2pwms_path,
            tf_fasta=tf_fasta,
            pvalue=pvalue,
            overlap_thresh=overlap_thresh,
            dna_flank=dna_flank,
            pwm_clustered=collapse_clusters,
            reuse=reuse,
        ),
    ):
        options = dict(
            target_fasta=promoters,
            motif_dir=motif_dir,
            tf2pwms_path=tf2pwms_path,
            tf_fasta=tf_fasta,
            output_dir=scan_dir,
            pvalue_thresh=pvalue,
            overlap_thresh=overlap_thresh,
            dna_flank=dna_flank,
            no_pwm_cluster=not collapse_clusters,
            reuse=reuse,
        )

        if reverse:
            from boltzscan.dnatf import scan_dna

            scan_summary = scan_dna(db=db, all_tfs=all_tfs, domtbl=_resolved_domtbl, **options)
        else:
            scan_summary = run_fimo_scan(**options)

    from boltzscan.predict.runners import model_requires_msa

    model_inputs = read_table(scan_summary.model_level)
    selected = model_inputs.drop_duplicates('tf_name')
    with atomic_path(scan_dir / 'candidate_tfs.fasta') as path:
        with path.open('w') as handle:
            for tf in selected.itertuples(index=False):
                handle.write(f'>{tf.tf_name}\n{tf.tf_seq}\n')
    msa_dir = out_dir / 'msa'
    requires_msa = model_requires_msa(model)
    if requires_msa:
        from boltzscan.msa import DEFAULT_MSA_SERVER_URL, run_msa

        with CommandLog(
            out_dir / 'msa.log',
            ['boltzscan', 'run', 'step=msa'],
            SimpleNamespace(
                fasta=tf_fasta,
                output=msa_dir,
                model=model,
                server_url=DEFAULT_MSA_SERVER_URL,
            ),
        ):
            msa_summary = run_msa(
                tf_fasta,
                msa_dir,
                server_url=DEFAULT_MSA_SERVER_URL,
                record_ids=set(model_inputs['tf_name']),
                **({'cache_dir': db.root / 'msa'} if db else {}),
            )
            print(
                f"MSA: requested={msa_summary.requested}, "
                f"generated={msa_summary.completed}, reused={msa_summary.skipped}"
            )

    manifest, prepared = _refresh_inputs(out_dir, scan_summary, model_inputs, crop, requires_msa)
    input_arm = 'interface' if crop is not None else 'full'
    full_input_dir = out_dir / 'inputs' / input_arm
    with CommandLog(
        out_dir / 'fimo2yaml.log',
        ['boltzscan', 'run', 'step=model-inputs'],
        SimpleNamespace(
            model_table=scan_summary.model_level,
            crop=crop,
            msa='required' if requires_msa else 'empty',
        ),
    ):
        if prepared['yaml']:
            print(f"Reusing verified model inputs in {full_input_dir}")
        elif crop is not None:
            from boltzscan.interface import write_interface_localizer_inputs

            write_interface_localizer_inputs(
                model_inputs,
                full_input_dir,
                msa_dir=msa_dir if requires_msa else None,
            )
        elif requires_msa:
            write_fimo_model_yamls(
                scan_summary.model_level,
                msa_dir,
                None,
                out_dir / 'inputs',
                crop=None,
            )
        else:
            write_full_model_inputs(model_inputs, full_input_dir)
        if reverse:
            message = (f"Candidate TFs: {len(selected)} • TF–DNA intervals: "
                       f"{scan_summary.n_promoter_candidates} • Structures: {scan_summary.n_model_inputs}")
        else:
            message = (
                f"Model inputs: {scan_summary.n_promoter_candidates} promoter candidates -> "
                f"{scan_summary.n_model_inputs} reusable TF+dsDNA predictions"
            )
        if crop is not None:
            message += f"; {len(list(full_input_dir.glob('*.yaml')))} full interface localizer(s)"
        print(message)
        prepared['yaml'] = prepared['yaml'] or files_digest(full_input_dir, '*.yaml')
        prepared['model_table'] = sha256(scan_summary.model_level)
        write_manifest(manifest, prepared)


def _predict_arm(*, input_dir, run_dir, model, seed):
    from boltzscan.predict.runners import run_prediction

    if not input_dir.is_dir() or not any(input_dir.glob('*.yaml')):
        raise FileNotFoundError(f"No prepared YAML inputs found for prediction: {input_dir}")
    return run_prediction(
        input_dir=input_dir,
        out_dir=run_dir,
        model=model,
        seed=seed,
    )


def _run_predict_stage(*, out_dir, crop, model, seed):
    from boltzscan.predict.wash import wash_prediction_outputs
    from boltzscan.predict.runners import native_prediction_dir
    from boltzscan.runlog import CommandLog

    out_dir = Path(out_dir)
    wash_mode = 'soft'
    if crop is None:
        arms = prediction_arms = ['full']
    else:
        from boltzscan.interface import run_interface_stage

        with CommandLog(
            out_dir / 'find-interface.log',
            ['boltzscan', 'run', 'step=find-interface'],
            SimpleNamespace(model=model, flank=crop, cutoff=5.0, seed=seed),
        ):
            interface = run_interface_stage(
                out_dir,
                flank=crop,
                speed_kernel=True if model.endswith("_cuda") else None,
                cutoff=5.0,
                model=model,
                seed=seed,
            )
            print(
                f"Interfaces: {interface.n_tfs} TF(s) -> "
                f"{interface.n_model_inputs} crop inputs; {interface.boundaries}"
            )
        arms = ['interface', f'crop{crop}']
        prediction_arms = [f'crop{crop}']
    for arm in prediction_arms:
        input_dir = out_dir / 'inputs' / arm
        with CommandLog(
            out_dir / f'predict-{arm}.log',
            ['boltzscan', 'run', f'step=predict-{arm}'],
            SimpleNamespace(
                model=model,
                input_dir=input_dir,
                configuration=(
                    f'boltzscan_{model}' if model.endswith(('_ode', '_cuda'))
                    else 'native_default'
                ),
            ),
        ):
            result = _predict_arm(
                input_dir=input_dir,
                run_dir=out_dir,
                model=model,
                seed=seed,
            )
            if result != 0:
                raise RuntimeError(f"{model} prediction failed for {arm} with exit code {result}")
            native_output = native_prediction_dir(input_dir, out_dir, model)
            print(f"{model} native prediction complete: {arm} -> {native_output}")

    with CommandLog(
        out_dir / 'wash.log',
        ['boltzscan', 'run', 'step=prediction-wash'],
        SimpleNamespace(model=model, mode=wash_mode),
    ):
        washed = wash_prediction_outputs(
            out_dir,
            model=model,
            mode=wash_mode,
            speed_kernel=True if model.endswith("_cuda") else None,
            arms=arms,
        )
        print(f"Prediction wash ({wash_mode}) -> {washed.method_root}")


def score_tf_dna_run(*, out_dir, model=None, processes=1, speed_kernel=False, require_mapping=False):
    """Score every available structural arm and project scores to promoter rows."""
    from boltzscan.predict.wash import discover_native_predictions

    out_dir = Path(out_dir)
    if not out_dir.is_dir():
        raise FileNotFoundError(f'Run directory not found: {out_dir}')
    if (out_dir / '.preparing').exists():
        raise ValueError('Preparation incomplete. Rerun prepare with --resume.')
    if not (require_mapping and model):
        model = select_model(model, speed_kernel, run_dir=out_dir)
    directories = discover_native_predictions(out_dir, model)
    published = out_dir / prediction_root_name(model)
    if published.is_dir():
        for path in published.iterdir():
            if path.is_dir():
                directories.setdefault(path.name, path)
    # The interface localizer serves cropping only. Standalone YAML input folders
    # may have any other name, including names outside the production full/crop layout.
    directories.pop('interface', None)
    arms = sorted(directories, key=lambda name: (
        name != 'full', int(name[4:]) if name.startswith('crop') and name[4:].isdigit() else 0, name
    ))
    if not arms:
        raise FileNotFoundError(f'No scoreable {model} predictions found in {out_dir}. Run predict first.')
    print(
        f'ipSAE protocol: model={model}, arms={"/".join(arms)}, '
        f'PAE cutoff=10, distance cutoff=10 A, CPU workers={processes}'
    )
    _run_score_stage_impl(
        out_dir=out_dir,
        processes=processes,
        model=model,
        directories={arm: directories[arm] for arm in arms},
        require_mapping=require_mapping,
    )
    return model, tuple(arms)


def _run_score_stage_impl(*, out_dir, processes, model, directories, require_mapping):
    out_dir = Path(out_dir)
    scan_dir = out_dir / 'scan'
    model_inputs_path = scan_dir / 'filtered_model_scan_level_res.csv'
    mapping_path = scan_dir / 'filtered_promoter_scan_level_res.csv'
    if require_mapping:
        for path in (model_inputs_path, mapping_path):
            if not path.is_file():
                raise FileNotFoundError(f"Missing run mapping: {path}. Restore the scan tables or "
                                        "use `boltzscan ipsae --run RUN` for standalone scoring.")
    from boltzscan.predict.runners import inference_parameters

    # Prepare every table before publishing any of them. Keep previous model
    # versions accessible when the backwards-compatible results view changes.
    root = out_dir / 'scores' / model
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root) as work:
        staged = Path(work) / 'tables'
        staged.mkdir()
        _score_tables(staged, directories, model_inputs_path, mapping_path, processes)
        identity = {
            'model': model,
            'mapping': sha256(mapping_path) if mapping_path.exists() else None,
            'inference': {arm: fingerprint(inference_parameters(d.resolve())[1])
                          for arm, d in directories.items()},
            'outputs': {path.name: sha256(path) for path in staged.iterdir()},
        }
        revision = fingerprint(identity)[:20]
        snapshot = root / revision
        crop_arms = [
            arm for arm in directories
            if arm.startswith('crop') and arm[4:].isdigit()
        ]
        if mapping_path.is_file() and model_inputs_path.is_file() and 'full' in directories and len(crop_arms) == 1:
            from boltzscan.ranking import write_three_arm_score_tables

            ranking = write_three_arm_score_tables(
                out_dir,
                crop=int(crop_arms[0][4:]),
                model=model,
                results_dir=staged,
                published_dir=snapshot,
            )
            print(
                f"Three-arm rankings: {ranking.n_candidates} promoter candidates, "
                f"{ranking.n_model_inputs} model inputs -> {snapshot / ranking.comparison.name}"
            )
        names = {p.name for p in staged.iterdir()}
        if not snapshot.exists():
            staged.rename(snapshot)
        else:
            # A matching revision can still contain a damaged or missing file.
            for path in staged.iterdir():
                target = snapshot / path.name
                if not target.is_file() or sha256(target) != sha256(path):
                    path.replace(target)
        write_manifest(root / 'current.json', {**identity, 'revision': revision})
        view = out_dir / 'results'
        index = root.parent / 'latest.json'
        previous = read_manifest(index).get('files', {})
        for name, digest in previous.items():
            if Path(name).name != name or name in names:
                continue
            path = view / name
            if path.is_file() and sha256(path) == digest:
                # Only remove an obsolete copy. The versioned original remains.
                path.unlink()
        files = {}
        for name in sorted(names):
            with atomic_path(view / name) as published:
                shutil.copyfile(snapshot / name, published)
                files[name] = identity['outputs'].get(name) or sha256(published)
        write_manifest(index, {'model': model, 'revision': revision, 'files': files})
        print(f"Published {model} scores in {snapshot}")


def _score_tables(results_dir, directories, model_inputs_path, mapping_path, processes):
    from boltzscan.utils.ipsae_score import print_ipsae_warnings, score_ipsae_table

    from boltzscan.dna_ranking import query_metadata, rank_dna

    mapping = read_table(mapping_path) if mapping_path.is_file() else None
    queries = query_metadata(mapping_path.parent.parent, legacy_families=False)
    for arm, prediction_dir in directories.items():
        model_score_path = results_dir / f'{arm}_model_input_ipsae.csv.gz'
        summary = score_ipsae_table(
            res_dir=prediction_dir,
            score_file=model_inputs_path if model_inputs_path.is_file() else None,
            output=model_score_path,
            id_col='model_id',
            processes=processes,
        )
        print_ipsae_warnings(summary.warnings)
        print(f"ipSAE: {summary.scored_predictions}/{summary.total_predictions} "
              f"model inputs scored -> {model_score_path.name}")
        if mapping is None:
            continue
        model_scores = read_table(model_score_path)
        if set(mapping['model_id']) != set(model_scores['model_id']):
            raise ValueError("Promoter and model tables have different model IDs")
        score_columns = [
            'model_id', 'ipsae', 'ipsae_asym_min', 'boltz_iptm', 'ipsae_iptm',
            'iptm_diff', 'boltz_iptm_global', 'boltz_iptm_asym_min',
            'ipsae_iptm_asym_min', 'pDockQ',
        ]
        score_columns = [column for column in score_columns if column in model_scores.columns]
        promoter_scores = mapping.merge(
            model_scores.loc[:, score_columns],
            on='model_id',
            how='left',
            validate='many_to_one',
        )
        promoter_scores['TF'] = promoter_scores['tf_name']
        promoter_scores['TG'] = promoter_scores['sequence_name']
        promoter_scores = promoter_scores.sort_values(
            ['ipsae', 'pvalue', 'candidate_id'],
            ascending=[False, True, True],
            na_position='last',
            kind='mergesort',
        )
        if queries:
            promoter_scores['family'] = promoter_scores.tf_name.map(queries['families']).fillna('Unknown')
            tables = rank_dna(promoter_scores, queries)
            tables.write(results_dir, prefix='' if len(directories) == 1 else f'{arm}_')
            print(f"Ranked {len(tables.tfs)} DNA–TF pairs across {len(tables.summary)} DNA records")
        promoter_score_path = results_dir / f'{arm}_promoter_level_ipsae.csv.gz'
        promoter_scores.to_csv(promoter_score_path, index=False, compression={"method": "gzip", "mtime": 0})
        print(f"{len(promoter_scores)} promoter candidates written -> {promoter_score_path.name}")


def _run_score_stage(*, out_dir, crop, processes, model='esmfold2'):
    from boltzscan.runlog import CommandLog

    out_dir = Path(out_dir)
    with CommandLog(
        out_dir / 'ipsae.log',
        ['boltzscan', 'run', 'step=score'],
        SimpleNamespace(model=model, crop=crop, processes=processes),
    ):
        return score_tf_dna_run(
            out_dir=out_dir,
            processes=processes,
            model=model,
            require_mapping=True,
        )


def run_tf_dna_workflow(
    *,
    tf_fasta=None,
    promoters=None,
    out_dir,
    dna=None,
    tfdb=None,
    all_tfs=False,
    refs=None,
    pfam=None,
    exclude_species=(),
    collapse_clusters=True,
    pvalue=1e-5,
    overlap_thresh=0.0,
    dna_flank=5,
    crop=None,
    model=None,
    seed=None,
    stage='all',
    reuse=False,
    speed_kernel=False,
):
    """Run requested parts of the concise TF--DNA workflow.

    Preparation selects motif sites or fixed DNA fragments. Later stages consume
    existing inputs/results when requested alone, making it safe to inspect
    the candidate tables before submitting GPU work.
    """
    out_dir = Path(out_dir)
    stages = _selected_stages(stage)
    if stage == 'all' and reuse and not any((tf_fasta, promoters, dna, tfdb)):
        stages = ('predict', 'score')
    out_dir.mkdir(parents=True, exist_ok=True)
    model, crop, seed, backend_changed = _resolve_run_settings(
        out_dir,
        prepare='prepare' in stages,
        reuse=reuse,
        model=model,
        crop=crop,
        seed=seed,
        speed_kernel=speed_kernel,
    )
    saved_query = read_run_config(out_dir).get('dna_query') if (reuse or 'prepare' not in stages) else None
    query = saved_query
    db = None
    if 'prepare' in stages:
        if bool(tf_fasta) == bool(tfdb):
            raise ValueError('Supply either --tf TF.fa or --tfdb DATABASE.')
        if tf_fasta and Path(tf_fasta).expanduser().is_dir():
            tfdb, tf_fasta = tf_fasta, None
        if bool(promoters) == bool(dna):
            raise ValueError('Supply --dna QUERY.fa or --promoters PROMOTERS.fa.')
        if all_tfs and not dna:
            raise ValueError('Use --all-tfs with --dna and fixed DNA fragments.')
        query = None
        if dna or tfdb:
            mode = 'all-tfs' if all_tfs else 'motif' if dna else 'promoters'
            query = {'mode': mode, 'tfdb': str(Path(tfdb).expanduser().resolve()) if tfdb else None}
        if reuse and (out_dir / _RUN_CONFIG).exists() and saved_query != query:
            raise ValueError('Query mode or TF database changed. Use a new run directory.')
        if tfdb:
            from boltzscan.tfdb import load_tfdb

            if refs or pfam or exclude_species or not collapse_clusters:
                raise ValueError('Set PWM mapping options when building the TF database.')
            db = load_tfdb(tfdb)
            tf_fasta = db.fasta
            collapse_clusters = db.manifest['pwm_clustered']
        elif all_tfs and (refs or pfam or exclude_species or not collapse_clusters):
            raise ValueError('Direct --all-tfs screens use the supplied TFs without PWM mapping.')
        promoters = dna or promoters
        tf_fasta = Path(tf_fasta).expanduser()
        promoters = Path(promoters).expanduser()
        if not tf_fasta.is_file():
            raise FileNotFoundError(f"TF FASTA not found: {tf_fasta}")
        if not promoters.is_file():
            raise FileNotFoundError(f"DNA FASTA not found: {promoters}")
    elif dna or tfdb or all_tfs:
        raise ValueError('Only supply DNA inputs for preparation. Later stages restore them from --run.')
    if crop is not None and crop < 0:
        raise ValueError('--crop must be a non-negative amino-acid flank')
    if dna_flank < 0:
        raise ValueError('--dna-flank must be non-negative')
    if 'predict' in stages:
        from boltzscan.predict.readiness import check_backend

        print(f"Prediction backend ready: {model} ({check_backend(model)})")
    exclude_species = _normalise_excluded_species(exclude_species)

    pending = out_dir / '.preparing'
    if 'prepare' in stages:
        _refuse_existing(out_dir / 'pwm', 'PWM mapping directory', reuse)
        _refuse_existing(out_dir / 'scan', 'FIMO scan directory', reuse)
        for name in ('inputs', 'scores', 'results', 'reports'):
            _refuse_existing(out_dir / name, name, reuse)
        pending.touch()
        _run_prepare_stage(
            tf_fasta=tf_fasta,
            promoters=promoters,
            out_dir=out_dir,
            refs=refs,
            pfam=pfam,
            exclude_species=exclude_species,
            collapse_clusters=collapse_clusters,
            pvalue=pvalue,
            overlap_thresh=overlap_thresh,
            dna_flank=dna_flank,
            crop=crop,
            model=model,
            reuse=reuse,
            reverse=bool(dna),
            db=db,
            all_tfs=all_tfs,
        )
        pending.unlink(missing_ok=True)
        if not backend_changed or 'predict' not in stages:
            config_path = _write_run_config(out_dir, model=model, crop=crop, seed=seed, query=query)
            print(f"Run configuration: {config_path}")
    elif pending.exists():
        raise ValueError("Preparation incomplete. Rerun prepare with --resume.")
    else:
        prepared = read_manifest(out_dir / '.preparation.json')
        if prepared:
            arm = 'interface' if crop is not None else 'full'
            queries = out_dir / 'scan/dna_queries.json'
            if (prepared.get('queries') != (sha256(queries) if queries.is_file() else None)
                    or prepared['yaml'] != files_digest(out_dir / 'inputs' / arm, '*.yaml')
                    or (prepared.get('msa') and prepared['msa'] != files_digest(out_dir / 'msa', '*/0.a3m'))
                    or prepared['model_table'] != sha256(out_dir / 'scan/filtered_model_scan_level_res.csv')
                    or prepared['mapping'] != sha256(out_dir / 'scan/filtered_promoter_scan_level_res.csv')):
                raise ValueError('Prepared inputs changed. Rerun prepare with --resume.')
    if 'predict' in stages:
        _run_predict_stage(
            out_dir=out_dir,
            crop=crop,
            model=model,
            seed=seed,
        )
    if 'predict' in stages and backend_changed:
        config_path = _write_run_config(
            out_dir, model=model, crop=crop, seed=seed, query=query
        )
        print(f"Run configuration: {config_path}")
    if 'score' in stages:
        from boltzscan.predict.runners import available_cpu_count

        _run_score_stage(
            out_dir=out_dir,
            crop=crop,
            processes=available_cpu_count(),
            model=model,
        )

    return TfDnaRunSummary(
        out_dir=out_dir,
        candidates_dir=out_dir / 'scan',
        full_input_dir=out_dir / 'inputs' / ('interface' if crop is not None else 'full'),
        crop_input_dir=(out_dir / 'inputs' / f'crop{crop}') if crop is not None else None,
        predictions_dir=out_dir / prediction_root_name(model),
        results_dir=out_dir / 'results',
    )
