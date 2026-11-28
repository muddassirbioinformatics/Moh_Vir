# Setup

## 1. Hardware

- RAM: 64GB minimum (the hg38 SNAP index alone needs ~33GB to load)
- Storage: ~200GB free for databases + working space
- CPU: 14+ cores recommended

## 2. Install conda environments

```bash
conda env create -f environment.yml
conda create -n mohvir_spades_env -c bioconda python=3.8 spades
```

## 3. Configure

```bash
cp config.example.env config.env
```

Edit `config.env`:
- `MOHVIR_ENV` — the `bin/` directory of the `mohvir_env` conda environment
- `MOHVIR_SPADES_ENV` — the `bin/` directory of `mohvir_spades_env`
- `MOHVIR_DATA_DIR` — a drive with ~200GB free, for reference databases
- `MOHVIR_RAWDATA_DIR` / `MOHVIR_RESULTS_DIR` — input/output folders
- `ENTREZ_EMAIL` — a real email address you control (required by NCBI for
  programmatic access; used only for API rate-limiting/contact)

`config.env` is gitignored — never commit it.

## 4. Build reference databases

```bash
bash scripts/setup_databases.sh
```

This downloads and builds, in order (safe to re-run — each stage skips if
already done):

1. hg38 human genome SNAP index (~2h, needs 64GB RAM)
2. UniVec SNAP index
3. NCBI RefSeq viral genomes SNAP index
4. CD-HIT clustering of the viral genomes (99% identity) + auto-generated
   genome metadata/color tables (`scripts/build_genome_metadata.py`)

None of this is committed to the repo — these are large binary databases
that belong on disk, not in git (see `.gitignore`).

## 5. Add input data

```bash
mkdir -p "$MOHVIR_RAWDATA_DIR"
# copy SAMPLENAME_R1.fastq.gz / SAMPLENAME_R2.fastq.gz there
```

## 6. Run

```bash
bash scripts/run_mohvir.sh
```

Results land in `$MOHVIR_RESULTS_DIR/run_01/` (auto-incrementing per run).
See the main [README](../README.md) for how to interpret the output.
