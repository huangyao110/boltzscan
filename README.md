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

Rank promoters for a TF, or TFs for a DNA sequence.

```bash
boltzscan run -t TF.fa -p promoters.fa -r targets
boltzscan run -d DNA.fa -t TFs.fa -r regulators
boltzscan report -r regulators -d GeneA
```

To reuse a species TF database, build it once from a proteome.

```bash
boltzscan build-tfdb -f proteins.fa -o rose
boltzscan run -d DNA.fa -t rose -r screen
```

Rankings are in `RUN/results/`. DNA queries produce `dna_tf_ranking.csv.gz`.
Add `-sk` for [CUDA acceleration](docs/usage.md#native-cuda-prediction).

[Usage guide](docs/usage.md) · [PWM sources and licenses](experiments/pwm_reference/SOURCES.md)
