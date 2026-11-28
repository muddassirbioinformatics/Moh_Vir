# Moh_Vir

A human-virus-detection pipeline for paired-end NGS data: host depletion,
low-complexity/adapter filtering, reference-based viral mapping, de novo
assembly, and strain-level typing via NCBI.

Moh_Vir is a renamed, Ubuntu-22.04-local port of **ezVIR2** (Zdobnov lab,
University of Geneva) — see [NOTICE.md](NOTICE.md) for upstream credit and
exactly what changed. If you use this in published work, please cite:

> Cordey S. *et al.* "Comprehensive human virus screening using
> high-throughput sequencing with a user-friendly representation of
> bioinformatics analysis." *J Clin Microbiol*, 2015.
> DOI: [10.1128/JCM.01389-14](https://dx.doi.org/10.1128%2FJCM.01389-14)

## Pipeline

| Step | Tool | Purpose |
|---|---|---|
| 1 | fastp | Quality trimming (Q20 window, min length 70bp, adapter detection) |
| 2 | SNAP vs hg38 | Human host-genome depletion (keeps unmapped reads) |
| 3 | SNAP vs Gencode *(optional)* | Transcriptome depletion, if that index is built |
| 4 | tagdust2 | Low-complexity sequence filtering |
| 5 | SNAP vs UniVec | Vector/adapter contamination removal |
| 6 | SNAP vs viral RefSeq | Phase-1 viral read mapping → per-genome coverage |
| 7 | R report | Coverage %, depth, PDF scatter plot + summary table |
| 8 | MEGAHIT | De novo assembly (novel/divergent viruses) |
| 9 | metaSPAdes | Second de novo assembler, better at low coverage |
| 10 | Phase-2 (NCBI Entrez) | Strain-level typing against the best phase-1 hit's cluster |

Full setup instructions: [docs/SETUP.md](docs/SETUP.md).
Bug-fix history from the original port: [docs/BUGFIXES.md](docs/BUGFIXES.md).

## Quick start

```bash
conda env create -f environment.yml
conda create -n mohvir_spades_env -c bioconda python=3.8 spades
cp config.example.env config.env   # then edit it
bash scripts/setup_databases.sh
# copy SAMPLENAME_R1.fastq.gz / SAMPLENAME_R2.fastq.gz into $MOHVIR_RAWDATA_DIR
bash scripts/run_mohvir.sh
```

`scripts/setup_databases.sh` downloads/builds the large reference databases
(hg38, UniVec, viral RefSeq) and uses the original ezVIR2 genome metadata
bundled in `data/` for the virus-grouping/color tables and strain cluster
file — see [NOTICE.md](NOTICE.md) for what that means if you build the
viral index from a different/fresher FASTA than the original.

## Output

Results land in `$MOHVIR_RESULTS_DIR/run_NN/`:

```
phase-1/reports/SAMPLE_ALL-RESULTS.mohvir    all viruses above threshold
phase-1/reports/SAMPLE_BEST-GENOMES.mohvir   one row per virus family
phase-1/reports/SAMPLE.p1-plot.pdf           scatter plot + summary table
assembly/megahit/SAMPLE/final.contigs.fa
assembly/metaspades/SAMPLE/scaffolds.fasta
phase-2/reports/SAMPLE_ALL-RESULTS.mohvir    per-strain coverage stats
phase-2/reports/SAMPLE.p1-plot.pdf           strain comparison table
phase-2/histograms/ACCESSION.pdf             per-base coverage, one per strain
```

### Column reference (`*.mohvir` result files, CSV)

**`*_ALL-RESULTS.mohvir`** — all viruses above the coverage threshold:

| Column | Meaning |
|---|---|
| `ID` | Accession (e.g. `NC_003977.2`) |
| `GN` | Full genome name |
| `LN` | Short group label |
| `GL` | Genome length (bp) |
| `PC` | % genome coverage |
| `TNT` | Total covered bases |
| `DC` | Average depth |
| `DCN` | Internal plot dot color (hex) — not meaningful for analysis |

**`*_BEST-GENOMES.mohvir`** — one row per virus family/strain:

| Column | Meaning |
|---|---|
| `ID` | Accession |
| `GN` | Full genome name |
| `LN` | Short group label |
| `DC` | Average depth |
| `DCN` | Internal plot dot color (hex) |

Note: the summary table in `SAMPLE.pdf` additionally shows `TMR` (total
mapped reads), which is computed for the plot but not written to either
CSV file.

### Interpreting phase-2 strain results

1. The strain with the highest `PC` is the best match.
2. If multiple strains have near-identical `PC`, the sample can't be
   differentiated at strain level — report at species level only.
3. Rule of thumb for high-confidence strain calls: `PC > 50%` and `DC > 100x`.

Example (public SRA data, accession `SRR33223221`): phase-1 found 16 viruses,
top hit `NC_003977.2` (Hepatitis B virus) at 70.46% coverage / 5306x depth.
Phase-2 strain typing resolved this further to `AJ131956.1` (HBV serotype
ayw3) at 70.96% coverage / 5111x depth — a high-confidence strain call.

## License

GNU GPL v3.0 or later — see [LICENSE](LICENSE). See [NOTICE.md](NOTICE.md)
for upstream attribution and why GPL (not the upstream mirror's MIT file)
applies here.
