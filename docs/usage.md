# BoltzScan usage guide

For installation and your first run, see the [quick start](../README.md).

## Installation options

`doctor --fix` installs BLAST+, HMMER, and MEME Suite in a private toolchain,
then checks the default prediction runtime. Use `boltzscan doctor --model MODEL`
to check another backend, or add `-sk` to check its CUDA executable and device.
A full `run` checks its selected backend before starting PWM transfer or FIMO.

The PWM store is shared across projects. On Linux the default is
`~/.local/share/boltzscan/pwms/_refs` and respects `XDG_DATA_HOME`.
Set `BOLTZSCAN_HOME` to choose a different BoltzScan data root, or use
`--refs /path/to/_refs` to select a particular store. Existing projects with
`data/pwms/_refs` are recognized when the per-user store is absent. The store
includes the compact plant-TF Pfam library.

Override the managed location with `BOLTZSCAN_TOOL_DIR` or `doctor --tool-dir`.
BoltzScan resolves an explicitly supplied executable first, then its managed
toolchain, then `PATH`.

### Install the structure-model runtimes

For PWM/FIMO, standalone scoring, or the native CUDA executables, the base
installation is sufficient on the Python side. Install the appropriate extra
when running a Python prediction backend. Run one of these from the checkout.

```bash
python -m pip install -e .                  # base CLI
python -m pip install -e '.[boltz]'         # Boltz or Boltz ODE
python -m pip install -e '.[boltz,esmfold2]' # both Python backends
```

If the machine requires a particular CUDA build, install the matching PyTorch
wheel in the environment before installing the extra; pip will retain it
when it satisfies the declared version. The ESMFold2 extra installs Biohub's
Transformers fork because the standard Transformers package does not contain
the required ESMFold2 implementation. Git must therefore be available during
that installation.

Dependency isolation remains available when the two model stacks need different
Python/CUDA environments. Install the corresponding extra in each environment,
then explicitly tell BoltzScan which Python to launch:

```bash
export BOLTZSCAN_BOLTZ_PYTHON=/path/to/boltz-env/bin/python
export BOLTZSCAN_ESMFOLD_PYTHON=/path/to/esmfold2-env/bin/python
```

The extras install code dependencies, not model checkpoints. On first use the
model runtimes can resolve their checkpoints from the upstream cache. For
offline or shared-storage deployments, configure the local weight directories
as described below.

#### OpenDDE

BoltzScan calls the OpenDDE 2.0 CLI in a separate environment. Use the
[official OpenDDE image](https://github.com/aurekaresearch/OpenDDE/blob/main/docs/docker_installation.md)
or put an independently installed `opendde` executable on `PATH`. Set
`BOLTZSCAN_OPENDDE_EXECUTABLE` if the CLI lives outside `PATH`.

```bash
docker pull aurekaresearch/opendde:v2
export BOLTZSCAN_OPENDDE_IMAGE=aurekaresearch/opendde:v2
export OPENDDE_ROOT_DIR=/path/to/opendde_data
```

Prepare `common/` and the general-purpose checkpoint under that data directory
using the [OpenDDE inference instructions](https://github.com/aurekaresearch/OpenDDE/blob/main/docs/inference_instructions.md).
`opendde_v2` loads `checkpoint/opendde_v2.pt`, and `opendde_v1` loads
`checkpoint/opendde.pt`. The default data directory is `~/.cache/opendde`.
Set `BOLTZSCAN_OPENDDE_DEVICE=cpu` to use the image without GPU passthrough.
The v2 checkpoint is subject to the [OpenDDE-v2 Community License](https://github.com/aurekaresearch/OpenDDE/blob/main/LICENSE-OpenDDE-v2.md).

```bash
boltzscan predict -i RUN/inputs/full -o RUN --model opendde_v2 --seed 42
boltzscan ipsae --run RUN
```

You can also select OpenDDE directly in `boltzscan run`, with or without
`--crop`. The main workflow creates no-MSA inputs. Standalone `predict` uses
local `.a3m` files when they are specified in the YAML and accepts no-MSA
inputs in the same directory. The adapter emits one sample per input, with
200 diffusion steps, 10 recycles, and BF16 precision. The original OpenDDE CIF and confidence
JSONs are kept under `opendde_v2_results_<arm>/native/`; `wash` exposes the
converted files via `opendde_v2_prediction/<arm>/`. Existing `boltz_iptm*`
score columns contain the selected backend's native ipTM values. Use separate
run roots to retain model-specific score tables for comparisons.

### Native CUDA prediction

`--speed_kernel` (short form `-sk`) selects colabfold-cuda on an NVIDIA GPU.
Place it before or after any subcommand. It affects structure prediction and
the selection of prediction outputs. Commands such as `promoter` and `msa`
perform their usual processing. A new run uses the original model backend by
default. Each CUDA backend predicts one sample with 200 scheduled
diffusion steps using the port's quantized weights.

| CLI selection | Executable and checkpoint | Trunk passes | Protein MSA in the input YAML |
|---|---|---:|---|
| `--model boltz2 -sk` | `cf-af3 --model=boltz2` | 4 | Required, A3M or Boltz CSV |
| `--model esmfold2 -sk` | `cf-ef2 --model=ef2` (released ESMFold2 with ESM-C 6B) | 4 | Optional local A3M |
| `--model opendde_v2 -sk` | `cf-af3 --model=opendde_v2` | 10 | Optional local A3M |

Build the executables with `bash build.sh af3 ef2` in a recursive upstream
checkout. Add them to `PATH` or set `BOLTZSCAN_CF_AF3` and `BOLTZSCAN_CF_EF2`
to their respective paths. On first use, each executable downloads its own
weights into `~/.cache/localfold`. Set `BOLTZSCAN_CF_WEIGHTS` to select a
different cache directory. [Upstream source revision](https://github.com/sokrypton/colabfold-cuda/tree/11f29c46747a7c20627436b85bf5c46a70245545).

OpenDDE-v2 uses the port's fast precision by default. On a shared GPU with
limited free memory, `BOLTZSCAN_CF_OPENDDE_PRECISION=exact` selects the FP32
CUDA path, which can fit short complexes by avoiding extra FP16 weight copies.
Use a separate output directory when comparing the two precision settings.

```bash
boltzscan predict -i RUN/inputs/full -o RUN --model esmfold2 -sk --seed 42
boltzscan ipsae --run RUN
```

`boltzscan run` saves the selected backend for later stages. To enable it on
inputs already prepared with the same model, use
`boltzscan run --run RUN --stage predict -sk`. The existing model names
`boltz2_cuda`, `esmfold2_cuda` and `opendde_v2_cuda` remain valid aliases
and identify the same result directories. Prediction and result commands use
the explicit model, the saved run model, or the sole detected result, in that
order. Selecting the saved model family retains its saved acceleration setting.
`-sk` requests the CUDA backend and prefers CUDA results during discovery.
With multiple matching models and no saved choice, pass `--model`.
Use `--no-speed-kernel` to return to the native backend. A failed prediction
leaves the previous backend selection intact. A CUDA run may change scores
and candidate order. See [Benchmarking](#benchmarking) for paired checks.

The adapter accepts sequence-only TF–dsDNA YAMLs. For the two optional-MSA
backends, omit the protein MSA field or set it to `empty` to fold from the
query alone. Native structures and confidence JSONs are under
`<model>_results_<arm>/native/`. ESMFold2 produces PDB and per-residue pLDDT.
The AF3 executable produces CIF and per-atom pLDDT. BoltzScan publishes CIF,
residue-aligned PAE and pLDDT, and chain-pair ipTM for all three. Chain A is
the TF and B/C are the DNA strands. The inference manifest maps model IDs to
native files. Rerun the same command after an interruption to reuse completed
predictions. After a partial GPU memory failure the next batch uses the
observed completion count as its upper bound. CPU output conversion can
overlap the next batch. Native OpenDDE also recovers completed jobs from a
hidden pending directory. Keep it in place until the run finishes.

### Install the PWM reference

`boltzscan install-pwm-refs` calls the system `wget` downloader from Python,
downloads the built-in GitHub Release asset, verifies its fixed SHA256, and
installs it in the per-user PWM store. If
that directory already contains a reference store, add `--replace`; the old
store is moved to a timestamped backup. Developers can override both `--url`
and `--sha256` to test another release. The 2026-12-01 release contains 19,442
scan-ready PWMs, including 15,757 with a DBD index, and 86 Pfam profiles. It
includes the runtime HMM needed by `find-tf`, `map-pwm`, and `run` after
`doctor --fix` has installed HMMER. See the [PWM source and reuse notes](../experiments/pwm_reference/SOURCES.md).

For proxied networks, the downloader first uses `BOLTZSCAN_HTTPS_PROXY`, then
the shell proxy variables, and finally the GNOME desktop manual proxy setting.
For example, an explicit override is
`BOLTZSCAN_HTTPS_PROXY=http://127.0.0.1:7897 boltzscan install-pwm-refs`.

The [GitHub release](https://github.com/huangyao110/boltzscan/releases/tag/v1.2.0)
provides the PWM archive, its SHA256 file, and the BoltzScan Python packages.
To install a previously downloaded copy of the PWM archive, use this command.

```bash
boltzscan install-pwm-refs \
  --url /path/to/boltzscan_pwm_refs_20261201.tar.gz \
  --sha256 0288469374e8ac70977e535814f5679f0aeb6ec9a0ae0d17b17da1beea9f17b6 \
  --refs /path/to/_refs
```

Representative PWMs are the default everywhere. If `motif_clusters.tsv` is
missing, mapping/scanning stops with a command that fixes the problem. Use
`--no-pwm-cluster` only when an unclustered experiment is intentional.

Structure inference loads the vendored source trees at `boltzscan/boltz/src`
and `boltzscan/esm`; both are included in the wheel. Inference uses the current
BoltzScan Python by default, so installing the selected extra in that environment
is sufficient. Standard Boltz1/2 enter the pinned upstream CLI with native
defaults. `boltz1_ode` and `boltz2_ode` are BoltzScan-owned adapters that inject
ODE diffusion parameters into the corresponding base family because the
upstream CLI does not provide these modes. Set `BOLTZSCAN_BOLTZ_PYTHON` or
`BOLTZSCAN_ESMFOLD_PYTHON` only when using an isolated model environment.

ESMFold2 and ESMC-6B weights may also live outside the Hugging Face cache. Set
their directories before prediction; when the ESMFold2 directory contains
`ccd.pkl`, BoltzScan selects it automatically and records all three resolved
locations in `inference_parameters.json`:

```bash
export BOLTZSCAN_ESMFOLD2_WEIGHTS=/path/to/esm_weights/ESMFold2
export BOLTZSCAN_ESMC_WEIGHTS=/path/to/esm_weights/ESMC-6B
boltzscan predict -i RUN/inputs/full -o RUN -m esmfold2 --seed 42
```

Reference maintainers rebuild from the official CIS-BP, JASPAR, and UniProt
web sources. One command builds the DBD store, creates representative PWM
clusters, and packages the runtime-only release plus its SHA256 file:

```bash
boltzscan build-pwm-refs \
  --refs data/pwms/_refs \
  --pfam /path/to/Pfam-A.hmm \
  --archive dist/boltzscan_pwm_refs.tar.gz \
  --refresh
```

Only reference maintainers supply the complete `Pfam-A.hmm`. The build selects
exactly the profiles used by BoltzScan's TF-family, DBD, and transposon-exclusion
rules, records the source and subset SHA256 values, and packages the resulting
compact HMM with the PWM release.

The runtime archive contains `ref_dbd.fasta`, `ref_index.tsv`,
`ref_proteins.fasta`, `motif_clusters.tsv`, `motif_store/{txt,meme}`, and build
and release manifests, plus `pfam/plant_tf_pfam.hmm` and its manifest. The
expanded release also includes the source attribution, import catalog, source
counts, DBD coordinate table, and maize DBD audit. Upload the archive and
checksum separately, then update the built-in release URL and SHA256 constants in
`boltzscan/pwmmap/archive.py`.

The [PWM source and reuse notes](../experiments/pwm_reference/SOURCES.md) record
upstream citations and reuse terms for the expanded release. The footprintDB
contribution is covered by CC BY-NC-SA 4.0.

## Rank TFs for a DNA sequence

The same `run` command accepts a DNA FASTA with one or more named records.
Use `-d` to rank TFs for each DNA record or `-p` (`--promoters`) to rank
promoters for each TF. Both accept `-t` with a TF FASTA or a TF database directory.
For example, to rank the candidate TFs for each sequence and inspect one ID:

```bash
boltzscan run -d DNA.fa -t TFs.fa -r screen
boltzscan report -r screen -d GeneA
```

For repeated searches, build a portable database once. Use `-f proteins.fa`
to identify TFs in a proteome, or `-t TFs.fa` to retain every supplied TF.
The database contains protein sequences, TF families, motif files and both
directions of the TF–PWM index. Apply `--refs`, `--pfam`, `--exclude-species`
or `--no-pwm-cluster` at build time. Use a new directory to rebuild.

```bash
boltzscan build-tfdb -f proteins.fa -o rose
boltzscan run -d DNA.fa -t rose -r screen --stage prepare
boltzscan run -r screen --resume
```

`--dna DNA.fa --tfdb rose` is the explicit form of `-d DNA.fa -t rose`.
Preparation reports how many TFs are eligible, how many have hits, and
how many structures will be predicted. Resume with the directory alone
to predict and score, or repeat the inputs with `--resume` to recheck
preparation. The selected backend, seed and crop settings are restored.
Boltz queries cache downloaded alignments under `rose/msa/` by protein
sequence and service configuration. Each run keeps its own copy.

### Motif sites and complete fragments

Default screening scans the mapped motifs once per input FASTA. A hit
keeps all linked TFs. Identical windows at distinct positions remain
distinct sites and can share one structure per TF. DNA records without
hits are retained in the summary of a mixed query. When the entire scan
has no hits, preparation stops before prediction.

For a **short, fixed DNA fragment**, explicitly request every TF, including
those without mapped PWMs. This can require one structure per TF per
fragment. Review the count with `--stage prepare` before large runs.

```bash
boltzscan run -d fragments.fa -t rose --all-tfs -r fragments
```

With a database and FIMO installed, an available motif match is included
as supporting evidence. If the query contains only A/T or only C/G,
FIMO has no valid background. Fixed-fragment mode records that condition
and keeps the full panel. The modeled span is the entire input, even for a
TF with no motif match. With a TF FASTA, `--all-tfs` bypasses PWM mapping
and FIMO. TF families without an annotation are labeled `Unknown`.

### Read the results

The main outputs under `RUN/results/` are:

| File | Contents |
| --- | --- |
| `dna_tf_ranking.csv.gz` | One row per DNA and TF, with the best and mean ipSAE and the number of scored intervals |
| `dna_site_ranking.csv.gz` | TFs ranked at each 1-based inclusive DNA interval |
| `dna_family_ranking.csv.gz` | Families ranked by the best member, with TF counts and mean member scores |
| `dna_summary.csv` | Query length, coverage, candidate counts and the leading TF per record |

A higher best ipSAE ranks first. Ties use the p-value from that same
interval and the TF ID. `best_pvalue` is the minimum across all retained
intervals. More sites give a TF more chances to achieve a high maximum.
Interface confidence alone cannot establish biological binding or regulation.

To reuse an older run, `boltzscan report -r RUN` reads existing promoter
scores and exports an HTML overview and all four tables under `RUN/reports/`.
Use `-d GeneA` (also `--dna-id GeneA`) for a single DNA report or `-t TF1`
for a TF report. In reports, these values are FASTA **IDs**. Select `--arm`
or `--model` if several result sets are present. Earlier runs can only
rank the TFs and sites retained in their original tables.

## Primary TF–DNA workflow

### Required inputs

```bash
boltzscan run -t TF.fa -p promoters.fa -r targets
boltzscan report -r targets -t TF1
```

Use `-t` (`--tf`) for a TF protein FASTA or a TF database and `-p` (`--promoters`)
for a promoter FASTA whose record IDs identify the target genes. When using
a protein FASTA, `--refs` selects the PWM reference store.

For a cross-species evaluation, pass the target species through
`--exclude-species`. BoltzScan removes that species from the reference store
*before* DBD-based PWM transfer and FIMO scanning. Thus a tomato or rose TF is
not scanned using a PWM directly annotated to that same species; the sequence
readout is transferred from the remaining reference species.

Use `--stage prepare` with the same arguments when only the PWM, FIMO,
candidate tables, and model inputs are needed. This is useful before committing
GPU time or ordering a Y1H panel. Prepare records `model`, `crop`, and `seed` in
`RUN/run_config.json`; later stages restore them automatically:

```bash
boltzscan run --run RUN --stage predict
boltzscan run --run RUN --stage score
```

### Full-length and interface-cropped modes

The two production modes are mutually exclusive:

- without `--crop`, every model-level candidate is predicted with the full TF;
- with `--crop 20`, BoltzScan selects one representative dsDNA per TF, performs
  one auxiliary full-length prediction per TF, finds protein residues within
  5 Å of either DNA strand, and predicts every candidate using the contact span
  plus 20 amino acids on each side.

The auxiliary prediction is only an interface localizer; it is not projected to
promoters or included in the final score table. HMMER DBD hits remain part of
PWM transfer but no longer determine the structural crop. Interface and crop
coordinates are 1-based and inclusive, and are recorded in
`inputs/interface_boundaries.csv` and `inputs/crop20/crop_manifest.csv`.
Boltz inputs receive a synchronously cropped A3M owned by the crop input
directory. If an interface cannot be found, the command fails explicitly
instead of silently falling back to the HMMER interval or the full protein.

Select the predictor with `--model`. The choices are `esmfold2`, `esmfold2_cuda`,
`boltz1`, `boltz2`, `boltz2_cuda`, `boltz1_ode`, `boltz2_ode`, `opendde_v1`,
`opendde_v2`, and `opendde_v2_cuda`.
The main workflow uses `msa: empty` for ESMFold2 and OpenDDE. ESMFold2, Boltz1, and Boltz2 retain their
native scientific inference defaults. `boltz1_ode` and `boltz2_ode` apply the
same BoltzScan ODE protocol—two sampling steps and step scale 1.0—to the
Boltz1 and Boltz2 model families respectively. The only public inference
override is `--seed`, which is accepted by every model; omitting it preserves
the model's native seed behavior. With an explicit seed, ESMFold2 also enables
deterministic PyTorch/CUDA execution so repeated runs through either the
vendored source API or BoltzScan produce identical coordinates and confidence
arrays on the same hardware/software stack. Cross-version or cross-GPU
bitwise identity is not promised.

The ODE adapter is part of BoltzScan rather than a hand-edited external Boltz
checkout. It maps `boltz1_ode` to the Boltz1 family and `boltz2_ode` to the
Boltz2 family, then replaces only that family's diffusion parameters. The base
checkpoint, feature pipeline, Pairformer, DataModule, writer, and precision
therefore remain model-family correct.

Before loading a model, `predict` validates every YAML as one protein plus a
reverse-complementary DNA duplex, rejects illegal polymer characters and
missing files, and checks that the first MSA sequence equals the YAML protein
sequence after A3M gap/insertion removal. It prints `MSA`, `no-MSA`, or `mixed`
for the input directory. Every Boltz model requires a matching local `.a3m` or
`.csv` MSA for each protein. ESMFold2 and OpenDDE accept no-MSA input.

For any Boltz model, the primary `run` command generates or reuses these A3M
files automatically under `RUN/msa/`. The lower-level `msa` developer command
can also call the remote service directly; no Protenix installation is needed:

```bash
boltzscan msa --fasta tf_proteins.fasta --output msa
```

During `run` only proteins with retained candidates are submitted. Identical
sequences share one search per service configuration. Boltz shares parsed
alignments across complexes and keeps up to two decompressed alignments per
data worker. Native ESMFold2 caches protein-only ESM-C states in host memory
within each prediction process. Set `BOLTZSCAN_ESMC_CACHE_MB=0` to disable
this cache or choose a size in MiB (default 512).

For each FASTA record the standalone command writes `msa/<protein_id>/0.a3m`. Existing matching
A3M files are reused. Protenix is tried first; if it has not completed within
10 minutes, or its requests/job fail, BoltzScan switches once to
`https://api.colabfold.com`. ColabFold's UniRef and environmental alignments are
merged into the same `0.a3m` format, retaining insertions and one query row.
The query sequence and alignment widths are checked before publishing the file.
Status changes, minute-by-minute progress, and the selected server are logged.

Set `BOLTZSCAN_MSA_FALLBACK_AFTER` to change the Protenix time allowance in
seconds (default: `600`). ColabFold has a two-hour time limit. To use ColabFold
directly, pass `--server-url https://api.colabfold.com` to `msa`, or set
`BOLTZSCAN_MSA_SERVER_URL=https://api.colabfold.com` before `boltzscan run`.
Automatic failover applies only to the public Protenix endpoint; custom servers
are not redirected to another provider. Use `--jobs` only when concurrent
server requests are appropriate.

Interface cropping is a run-aware GPU stage because it must perform one
full-length inference per TF. The primary `run --crop` workflow invokes it
automatically. To inspect or resume it separately:

```bash
boltzscan run --run RUN --tf TF.fa --promoters promoters.fa \
  --model boltz2 --crop 20 --stage prepare
boltzscan find-interface --run RUN
boltzscan run --run RUN --stage predict
```

The last command detects the completed interface stage, reuses it, and predicts
only the generated `crop20` candidate inputs.

Boltz execution resources are internal. Preprocessing uses the CPU cores
available to the current process (Linux CPU affinity is respected). The
DataLoader uses two CPU worker processes to feed inference; this is not a GPU
count and does not increase GPU compute capacity. Keeping it at two avoids the
CUDA stalls and excess host-memory use often caused by large worker counts.

### Candidate rules and mapping tables

BoltzScan intentionally distinguishes the biological candidate table from the
structural-computation table.

At the **promoter level**, FIMO hits are de-duplicated only within the same
promoter and TF (including overlapping representations of the same site). If
identical dsDNA occurs in two different promoters, both promoter–TF edges are
retained. They remain distinct candidates for downstream Y1H validation.

At the **model-input level**, an exact dsDNA duplex and its reverse complement
are canonicalized only to reuse a structural calculation for the same TF. One
model input is predicted, then its result is projected back to every retained
promoter-level edge. This reduces redundant GPU work without silently removing
gene-level regulatory hypotheses.

The run directory contains the audit trail needed to recover either view:

```text
RUN/
├── pwm/                         representative PWM mapping and provenance
├── refs_loso/                   species-excluded PWM reference snapshot
├── scan/
│   ├── raw_fimo_scan_res.csv
│   ├── filtered_promoter_scan_level_res.csv
│   └── filtered_model_scan_level_res.csv
├── inputs/
│   ├── full/                    present only in full-length mode
│   ├── interface/               crop mode: one localizer YAML per TF
│   ├── interface_boundaries.csv crop mode: predicted contact intervals
│   └── crop20/                  crop mode: candidate YAMLs, A3Ms, manifest
├── run.log                      latest top-level invocation (overwritten)
├── map-pwm.log                  latest PWM mapping step
├── fimo-scan.log                latest promoter scan step
├── msa.log                      latest MSA step (Boltz models)
├── fimo2yaml.log                latest YAML preparation step
├── find-interface.log           crop mode: localizer inference and contacts
├── predict-full.log             full-length mode only
├── predict-crop20.log           crop mode only
├── wash.log                     latest output publication step
├── ipsae.log                    latest scoring step
├── <engine-native-results>/     untouched model output, including processed/
├── <method>_prediction/         wash-published prediction view
│   ├── full/                    full-length mode only
│   ├── interface/               crop mode auxiliary predictions
│   ├── crop20/                  crop mode candidate predictions
│   └── wash_manifest.json
└── results/                     model scores and promoter-level rankings
```

Logs are deliberately stored directly in `RUN/`, PLINK-style. Re-running a
command replaces its previous log instead of appending another session. Output
data are not silently deleted; use `--resume` when resuming a prepared run.

Inference always retains the model-native tree: Boltz writes
`boltz_results_<arm>/` (including `processed/`), while ESMFold2 writes
`esmfold_results_<arm>/predictions/`. A low-level prediction needs only the
prepared YAML directory, run directory, and model; a seed is optional:

```bash
boltzscan predict -i RUN/inputs/full -o RUN -m esmfold2
boltzscan predict -i RUN/inputs/full -o RUN -m boltz2 --seed 42
```

Publish the shared layout afterwards:

```bash
boltzscan wash --run RUN --model boltz2
boltzscan wash --run RUN --model boltz2 --mode hard
```

`soft` is the default and creates live relative directory symlinks. `hard`
creates real directories with hard-linked files, falling back to copies only
when the filesystem cannot hard-link; rerun it to refresh the snapshot. Both
modes preserve the native source tree. `wash_manifest.json` records every
source, destination, mode, file count, and available inference parameters.
The published root uses the selected model name, such as `esmfold2_prediction`,
`boltz2_ode_prediction`, or `opendde_v2_prediction`.

`model_id` identifies a unique structural job. Do not use
`filtered_model_scan_level_res.csv` as a gene-regulatory edge list. Use
`filtered_promoter_scan_level_res.csv` or a final promoter-level ranking for
biological interpretation and Y1H selection; the promoter table already carries
the `model_id` needed to project one structural calculation back to every edge.

### Resuming runs

Repeat the preparation command with `--resume` to reuse matching PWM, FIMO
and input files. Changing a scan threshold or promoter triggers a fresh scan.
Changing only the DNA flank or overlap filter reuses verified raw hits.
BoltzScan moves superseded generated directories into `RUN/.history/`.
Runs created before these checks lack input fingerprints and may require
repreparation. After an interrupted preparation, resume it before scoring.

Native Boltz and ESMFold2 YAMLs must list protein A, DNA B and DNA C in
that order. OpenDDE and CUDA normalize input IDs and record the mapping.
Prediction resumes require matching inputs, model settings and weight
metadata. Use a fresh directory for a different seed or checkpoint.

### Interpreting scores

For each predicted complex, the TF is chain `A` and the two DNA strands are
chains `B` and `C`. BoltzScan ranks the TF–DNA interface using the weaker of
the two symmetrized strand scores:

```text
ipsae = min(max(A→B, B→A), max(A→C, C→A))
```

The DNA–DNA interface is excluded. Scores are first calculated once per model
input and then joined through the `model_id` column in
`filtered_promoter_scan_level_res.csv`, preserving all promoter-level candidates
in every available structural-arm ranking.

The standard workflow writes one structural result pair for its active mode:
`full_model_input_ipsae.csv.gz` and `full_promoter_level_ipsae.csv.gz`, or the
corresponding `crop20_*` files. The interface-localizer predictions are never
treated as promoter candidates. Exact dsDNA on different promoters remains as
separate rows in the promoter-level table.

Scoring requires a finite ipSAE for every expected model input. Changes to
a structure, PAE, confidence, pLDDT or scoring code invalidate cached scores.
Each successful run keeps a snapshot under `RUN/scores/MODEL/REVISION/` and
updates `RUN/results/`. When several models or arms are available, select
the report source explicitly with `--model` and `--arm`.

To independently refold the strongest model inputs with ESMFold2, use the
model-input score CSV directly:

```bash
boltzscan refold-topk \
  --input RUN/results/full_model_input_ipsae.csv.gz \
  --top-k 20
```

The command selects the top `k` finite ipSAE scores **within each TF**, with
`model_id` breaking ties. It generates full-length TF–dsDNA YAMLs from the CSV,
uses ESMFold2 without MSA by default, and writes the result to
`RUN/results/full_model_input_ipsae_refold_top20.csv.gz`. Use `--msa-dir RUN/msa`
to supply existing per-TF `0.a3m` alignments. All nine score columns use the
`esmfold2_` prefix (for example, `ipsae` becomes `esmfold2_ipsae` and
`boltz_iptm` becomes `esmfold2_iptm`); input metadata columns retain their names.
With `refold-topk -sk`, the output filename includes
`_esmfold2_cuda` before `.csv.gz`, so both backends' tables can be retained.
Native predictions and selected
inputs remain under `RUN/refold_topk/`; `RUN/refold-topk.log` uses the same
command-log format as other BoltzScan commands. Failed or incomplete refolds
do not replace the published CSV. Repeating the same selection resumes
completed ESMFold2 predictions. As with `predict`, set
`BOLTZSCAN_ESMFOLD_PYTHON`, `BOLTZSCAN_ESMFOLD2_WEIGHTS`, and
`BOLTZSCAN_ESMC_WEIGHTS` when using a separate inference environment or local
weights.

## Benchmarking

Time two runs on the same prepared inputs with a shared seed. Use a fresh
output directory. This example compares native Boltz-2 with its CUDA backend.

```bash
boltzscan benchmark -i RUN/inputs/full -o BENCH -m boltz2 -sk --seed 42
```

Omit `-sk` for a repeatability check or select the second backend with
`--compare-model`. To compare existing model tables without running inference,
use the following command.

```bash
boltzscan benchmark --reference full.csv.gz --candidate crop.csv.gz -o CHECK --top-k 20
```

`paired.csv` aligns scores by model ID. `summary.json` reports absolute
errors, Spearman correlation and top-k overlap, including per-TF metrics
when TF names are available. Ties are resolved by model ID. A constant
ranking has no defined correlation. Timed runs include prediction and
scoring times, throughput and sampled device-wide memory usage when
`nvidia-smi` is available. Other processes contribute to that memory usage.
CUDA runs also log each process in `batches.jsonl`. Timed runs record
launches, retries and sampled device peaks for each batch. Failed-batch
time includes any successful jobs within that batch. A short batch can
finish between samples. Repeat measurements with comparable GPU load
before inferring a speedup.

## Lower-level commands

`boltzscan run` is the recommended path for a new TF–DNA experiment. The
lower-level commands remain available when a stage must be inspected or reused:

```bash
boltzscan promoter --help          # extract promoter FASTA from genome + GFF
boltzscan find-tf --help           # identify plant TFs and DBDs
boltzscan build-pwm-refs --help    # build the reusable reference store
boltzscan install-pwm-refs --help  # install a verified prebuilt reference release
boltzscan map-pwm --help           # transfer reference PWMs to a TF FASTA
boltzscan fimo-scan --help         # write the three FIMO scan tables
boltzscan find-interface --help    # infer one interface per TF and crop all candidates
boltzscan predict --help           # predict a directory of prepared YAMLs
boltzscan refold-topk --help       # refold each TF's top-k model inputs
boltzscan wash --help              # publish native predictions as soft/hard views
boltzscan ipsae --help             # score existing prediction outputs
```

To score your own TF–dsDNA YAMLs, put them in a directory (here `full/`) and run

```bash
boltzscan predict -i full -o RUN
boltzscan ipsae --run RUN
```

Open `RUN/results/full_model_input_ipsae.csv.gz` for one row per predicted
model. The input directory name determines the output prefix. The scorer
reads native results directly and also accepts views published by `wash`.
If `RUN/scan/filtered_promoter_scan_level_res.csv` is present, it joins each
model's scores to its promoter hits and writes the promoter-level CSV as well.
The auxiliary `interface` arm is reserved for crop localization.

### Command migration

`boltzscan --help` lists the main commands. Use `boltzscan --help-all`
to discover the advanced tools. The deprecated `hit2fasta` and `fimo2yaml`
entry points still run existing scripts with a warning. For new runs,
`--stage prepare` writes `scan/candidate_tfs.fasta` and the required YAML
files under `inputs/` automatically.
