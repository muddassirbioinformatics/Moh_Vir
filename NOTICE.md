# Notice

Moh_Vir is adapted from **ezVIR2**, the human-virus-screening pipeline
originally written by Tom J. Petty & Francisco Brito (Zdobnov lab, CEGG,
University of Geneva).

- Upstream mirror: https://gitlab.com/ezlab/ezvir2
- Associated publication: Cordey S. *et al.*, "Comprehensive human virus
  screening using high-throughput sequencing with a user-friendly
  representation of bioinformatics analysis", *J Clin Microbiol*, 2015.
  DOI: [10.1128/JCM.01389-14](https://dx.doi.org/10.1128%2FJCM.01389-14)

If you use Moh_Vir in published work, please cite the paper above in addition
to this repository, since the core detection method and original pipeline
design originate there.

## License

Moh_Vir is licensed under the **GNU GPL v3.0 or later** — see
[LICENSE](LICENSE).

**Why GPL and not MIT:** the upstream GitLab mirror's repo-root
`LICENSE.txt` states MIT (copyright Evgeny Zdobnov, Francisco Brito, Tom J.
Petty, 2015-2020). However, the actual report-generation script this
project depends on (`scripts/mohvir_phase1_report.r`, derived from
`EZVIR2_reports_phase-1.v150232.r`) carries its own explicit, repeated
copyright/license declaration from its real authors — printed at every run:

```
ezVIR.2  Copyright (C) 2017  Tom J. Petty & Francisco Brito
GNU General Public License
<http://www.gnu.org/licenses/>
```

This isn't a one-off leftover comment — the same GPL declaration (with an
earlier copyright year/author line) appears in an older shipped version of
the same script too. Since that's the more specific and directly-stated
license from the file's actual authors, Moh_Vir treats this code as GPL and
licenses the whole project under GPL-3.0-or-later to stay compliant, rather
than assuming the newer repo-root MIT file supersedes it. This is an
engineering judgment call, not legal advice — if you need a definitive
answer, confirm directly with the Zdobnov lab.

## What changed from upstream ezVIR2

Moh_Vir is a renamed, re-parameterized port adapted for a local Ubuntu 22.04
workstation instead of an LSF cluster. See [docs/BUGFIXES.md](docs/BUGFIXES.md)
for the full list of fixes applied on top of the original logic.

### Genuinely different (Moh_Vir's own contribution)

**Infrastructure port:**
- `bsub`/LSF cluster job submission replaced with local bash execution —
  the original required an HPC scheduler; this runs on one workstation
- Trimmomatic replaced with `fastp` for trimming
- All hardcoded machine paths and a hardcoded personal email moved into a
  single `config.env` (previously required hand-editing paths inside
  multiple scripts)

**Real bugs fixed (full detail in [docs/BUGFIXES.md](docs/BUGFIXES.md)):**
- `samtools sort` syntax that crashes on samtools >=1.9
- `ggplot2`/`gridExtra` calls using APIs removed in current versions
  (`grid.table()` no longer exists; replaced with `tableGrob()` +
  `grid.draw()`)
- A missing `library('grid')` that silently broke plotting
- `optparse` crashing on an invalid multi-character short flag (`-num`)
- The BEDGraph-to-per-base expansion was a naive per-base while-loop
  (hours on large genomes); vectorized to run in seconds
- Accession-version mismatches (e.g. `NC_003977.2` vs `.1` in the
  metadata) silently failing to match; fixed via version-stripping
- Phase-2 crashing on empty inputs instead of skipping gracefully
- Phase-2 using the wrong (pre-filtered) FASTQ file as input
- Multiple detected strains collapsing into a single report row instead
  of being reported separately

**New tooling that didn't exist in ezVIR2 at all:**
- `scripts/setup_databases.sh` — fully automated download + SNAP-index
  build for hg38, UniVec, and NCBI RefSeq viral genomes (previously
  100% manual)
- `scripts/build_genome_metadata.py` — fallback generator for the
  metadata/color tables if someone doesn't have the original curated
  database files
- `config.env` / `config.example.env` — centralized configuration
- The documentation itself (README, this file, SETUP, BUGFIXES) — the
  original shipped as bare scripts with placeholder paths and no setup
  guide

**Cosmetic:** output file extension renamed `.ezv` -> `.mohvir`; scripts
and directories reorganized into `scripts/`, `docs/`, `data/`.

### Unchanged — this is ezVIR2's, not Moh_Vir's

The actual detection *method* is untouched: quality-trim -> deplete
human reads -> filter low-complexity/vector -> map to viral reference ->
compute coverage/depth -> report -> assemble -> strain-type via NCBI
cluster lookup. The core R statistics/plotting logic, the report column
format, and the phase-2 CD-HIT strain-matching approach are the original
design — this is the part tied to the Cordey et al. citation above, and
is **not** a Moh_Vir contribution.

`data/genome_metadata.mohvir`, `data/colors.mohvir`, and
`data/viral_clusters.clstr` are the **original ezVIR2 metadata files**,
carried over unchanged (renamed only) for faithful reproduction of
historical results. `scripts/build_genome_metadata.py` is a fallback
that regenerates equivalent files from a fresh viral FASTA if you don't
have the originals.

**In short:** Moh_Vir didn't invent virus detection from NGS reads — it
takes a cluster-only, partly-broken-on-modern-tools research pipeline
and makes it runnable, fast, and reproducible on a single workstation.
That's a real contribution on its own; it is not the same thing as
inventing the underlying method.
