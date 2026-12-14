# Repository Guidelines

## Project Structure & Module Organization

BoltzScan is an installable Python package for GRN inference workflows. Core source lives in `boltzscan/`: `cli.py` defines the console entry point, `tfdna.py` orchestrates the production workflow, `fimocistarget/` handles promoter extraction and FIMO scanning, `msa.py` handles remote MSA generation and A3M cropping, and `utils/` contains shared IPSAE and FIMO-to-YAML helpers. `boltzscan/__main__.py` enables the standard `python -m boltzscan` entry point. `png/` stores README assets. Large local inputs and run outputs belong under ignored paths such as `data/`, `tasks/`, and `boltz_results_*/`.

## Build, Test, and Development Commands

- `pip install -e .`: install the package and expose the `boltzscan` CLI; external FIMO is managed by `boltzscan doctor --fix`.
- `boltzscan doctor`: inspect the selected prediction runtime, Python, external tools, PWM references, and Pfam.
- `boltzscan --help` or `python -m boltzscan --help`: inspect available subcommands.
- `boltzscan promoter -gff <genes.gff3> -g <genome.fa> -o promoters --format fasta`: extract promoter FASTA.
- `boltzscan fimo-scan -f <promoters.fa> -m <meme_dir> -t <tf2pwms.json> --tf-fasta <tf.fa> -o <out>`: build motif scan outputs.
- `python -m build`: build distributions when the `build` package is installed.

Use Python 3.11 for local work; `pyproject.toml` allows Python `>=3.10,<3.13`.

## Coding Style & Naming Conventions

Follow the existing Python style: 4-space indentation, `snake_case` functions and variables, concise module-level helpers, and `Path` for filesystem paths where practical. Keep CLI wiring in `boltzscan/cli.py`; place substantive workflow logic in the relevant package module. Do not normalize existing mixed English/Chinese comments or messages unless touching the surrounding logic for a reason.

## Testing Guidelines

The pytest suite lives under `tests/`. Before submitting changes, run the specific CLI path you changed with small fixture inputs when possible, and at minimum run `python -m compileall boltzscan` to catch syntax/import issues. If adding tests, use `tests/` with `test_<module>.py` naming and document any new `pytest` command in this file or the PR.

- `python -m pytest -q tests` runs the CLI, inference adapter, scoring, and PWM reference regressions.
- `python -m pytest -q tests/test_dna_query.py` checks database construction, both DNA query modes, ranking, resume, shared alignments and legacy reports without downloading weights.
- `python -m pytest -q tests/test_refold.py`: verify per-TF top-k selection, CSV schema, incomplete-score handling, and command logging without loading model weights.
- `python -m pytest -q tests/test_msa.py`: verify MSA reuse, Protenix timeouts and ColabFold failover, archive conversion, and query/alignment validation without network access.
- `python -m pytest -q tests/test_report.py`: verify HTML, CSV, and log creation for an explicit report output path.
- `python -m pytest -q tests/test_opendde.py`: verify OpenDDE batching, resume, output conversion and ipSAE scoring without model weights.
- `python -m pytest -q tests/test_colabfold_cuda.py` checks Boltz-2, ESMFold2 and OpenDDE-v2 CUDA batch recovery, MSA handling, structure conversion and ipSAE scoring without model weights.
- `python -m pytest -q tests/test_speed_kernel.py` checks the global acceleration switch, staged runs and selection of CUDA outputs.
- `python -m pytest -q tests/test_benchmark.py tests/test_runtime_caches.py` checks paired scoring and optional runtime integrations. Set `BOLTZSCAN_BOLTZ_PYTHON` and `BOLTZSCAN_ESMFOLD_PYTHON` to the corresponding environment interpreters to enable both cache tests without loading weights.

## Commit & Pull Request Guidelines

Recent history uses short imperative or summary-style subjects, for example `Refactor into installable Python package`. Keep commit subjects concise and focused. PRs should describe the workflow affected, list commands or notebooks used for validation, link related issues when available, and include screenshots only for documentation or visual-output changes.

## Security & Configuration Tips

Do not commit large datasets, generated Boltz runs, archives, logs, or machine-specific outputs. The inference-only source trees under `boltzscan/boltz/` and `boltzscan/esm/` are vendored release content; keep their upstream licenses, avoid adding their tests/development assets, and run them only through their dedicated environments.
