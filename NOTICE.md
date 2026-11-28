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
for the full list of fixes applied on top of the original logic. In summary:

- `bsub`/LSF job submission replaced with local bash execution
- Trimmomatic replaced with `fastp`
- All hardcoded machine paths and a hardcoded personal email moved into
  `config.env` / CLI arguments
- `samtools`, `ggplot2`, `gridExtra`, and `optparse` calls updated for
  current tool/library versions (the originals predate several breaking
  API changes)
- Several correctness fixes (strain-level reporting, accession-version
  matching, empty-input handling — see docs/BUGFIXES.md)
- Output file extension renamed `.ezv` -> `.mohvir` (cosmetic only, no
  functional change)
- Added `scripts/setup_databases.sh` to auto-download/build the large
  reference databases (hg38, UniVec, viral RefSeq) instead of requiring
  manual setup
- `data/genome_metadata.mohvir`, `data/colors.mohvir`, and
  `data/viral_clusters.clstr` are the **original ezVIR2 metadata files**,
  carried over unchanged (renamed only) for faithful reproduction of
  historical results. `scripts/build_genome_metadata.py` is a fallback that
  regenerates equivalent files from a fresh viral FASTA if you don't have
  the originals.
