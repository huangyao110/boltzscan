# BoltzScan

BoltzScan ranks candidate plant transcription factor–promoter interactions using FIMO motif hits and ipSAE scores from predicted protein–DNA structures.

## Install

Set up the default ESMFold2 workflow once.

```bash
git clone https://github.com/huangyao110/boltzscan.git
cd boltzscan
conda create -n boltzscan python=3.11 -y
conda activate boltzscan
python -m pip install -e '.[esmfold2]'
boltzscan install-pwm-refs
boltzscan doctor --fix
```

## Run

Use a protein FASTA for the transcription factors and a DNA FASTA for the promoters. Each promoter's FASTA ID should identify its target gene.

```bash
boltzscan run --tf TF.fa --promoters promoters.fa --run RUN
```

The ranked promoter hits are in **`RUN/results/full_promoter_level_ipsae.csv.gz`**.

For NVIDIA GPUs with colabfold-cuda installed, add `-sk` (`--speed_kernel`). It supports `esmfold2`, `boltz2`, and `opendde_v2`. [CUDA setup](docs/usage.md#native-cuda-prediction)

Use `boltzscan run --help` for all run options. [Usage guide](docs/usage.md) · [PWM sources and licenses](experiments/pwm_reference/SOURCES.md)
