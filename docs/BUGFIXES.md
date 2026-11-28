# Bug-fix history

This documents every bug found and fixed while porting ezVIR2 to a local
Ubuntu 22.04 workstation and afterward, kept for reference and because the
reasoning is useful if you hit something similar on a new system. Filenames
below refer to Moh_Vir's renamed scripts. Items 1-18 date from the original
port; later items were found during subsequent review.

### 1. `python3` used system Python (no Biopython)
`phase2_module.py` needs Biopython for NCBI Entrez queries. Running it with
the bare `python3` picks up the system interpreter, not the conda env's.
**Fix:** always invoke with the full `$MOHVIR_ENV/python3` path — never a
bare tool name.

### 2. `samtools sort` old syntax
`samtools sort input.bam prefix` was removed in samtools >= 1.9.
**Fix:** `samtools sort -o output.bam input.bam`.

### 3. Phase-2 submitted via `bsub` (LSF not available locally)
The original pipeline targeted an LSF cluster. **Fix:** phase-2 writes its
commands to a shell script and runs it locally with `bash`/`subprocess.run`
instead of submitting to a job scheduler.

### 4. Phase-2 histograms were empty
Three compounding causes:
- BGA (BEDGraph, region-interval) output was never expanded into the
  per-base format the histogram script expects.
  **Fix:** `awk 'BEGIN{OFS="\t"} {for(i=$2+1;i<=$3;i++) print $1,i,$4}'`
- The histogram R script was never actually invoked from phase-2.
  **Fix:** added the call explicitly.
- The histogram output directory wasn't created ahead of time.
  **Fix:** `os.makedirs(histogram_dir, exist_ok=True)`.

### 5. Multiple strains collapsed into one row in the PDF report
The genome metadata groups several strains under one `shortname` (e.g. all
HBV strains as "Hepatitis_B"), and the report script grouped rows by that
shortname — merging 3 detected strains into 1 table row.
**Fix:** added a `-p`/`--phase2_mode` flag to the report script. In that
mode, each accession is its own row (labelled by full genome name, not the
shared short name).

### 6. `ggplot2` `geom_ribbon` deprecated syntax
Old code passed dataframe columns positionally into `aes()`, which newer
ggplot2 rejects. **Fix:** `ggplot(data, aes(x=pos, ymin=0, ymax=coverage)) + geom_ribbon(...)`.

### 7. `grid.table()` removed in gridExtra >= 2.3
**Fix:** use `tableGrob()` + `grid.draw()` instead.

### 8. Missing `library('grid')`
`grid.newpage()`/`grid.draw()` need the `grid` package loaded explicitly
alongside `gridExtra`.

### 9. Per-base while-loop too slow
Expanding BEDGraph intervals one base at a time in an R while-loop took
hours on large genomes. **Fix:** vectorized fill —
`mat_cov[s:e] <- rec$coverage[i]` for each interval, letting R fill ranges
in C instead of interpreted per-base iteration.

### 10. `optparse` rejected a multi-character short flag
`-num` is not a valid short flag (must be one character). **Fix:** renamed
to `-n` / `--read_number`.

### 11. Accession version mismatch against genome metadata
An accession like `NC_003977.2` from a BGA file didn't match
`NC_003977.1` in the genome metadata table, since RefSeq accession versions
drift over time. **Fix:** strip the version suffix before matching:
`sub("\\.[0-9]+$", "", gid)` on both sides.

### 12. List-column values broke `tableGrob()`
`tableGrob()` crashes if a column contains list objects instead of atomic
values. **Fix:** explicit numeric coercion before rounding, e.g.
`as.numeric(as.character(pv.sub$PC))`.

### 13. Phase-2 ran even with zero phase-1 hits
**Fix:** count data rows (excluding the header) in the phase-1 results file
and only invoke phase-2 if that count is > 0.

### 14. Empty accession/cluster lists crashed Entrez
Calling `Entrez.efetch` with an empty ID list produces a cryptic error.
**Fix:** check for empty hit lists / empty cluster matches and skip phase-2
with a clear message instead.

### 15. Phase-2 used the wrong FASTQ input
Phase-2 was remapping against post-tagdust, *pre*-UniVec-filtered reads
instead of the final post-UniVec reads. **Fix:** pass the correct
(post-UniVec) FASTQ pair into phase-2.

### 16. Inconsistent output directory structure between runs
Some runs were missing `blast/`, `idba/`, `search/` output directories
(legacy placeholders from the original tool, unused here but kept for
consistency). **Fix:** always create them up front.

### 17. Hardcoded placeholder tool paths
The original phase-2 module shipped with literal `/your/path/to/...`
placeholders. **Fix (Moh_Vir):** every path is now a required CLI argument
or comes from `config.env` — nothing is hardcoded in the scripts themselves.

### 18. Hardcoded personal email for NCBI Entrez
NCBI requires a contact email for API rate limiting. **Fix (Moh_Vir):** this
is now a required `-entrez-email` / `ENTREZ_EMAIL` config value, not a
literal string in the source.

### 19. Phase-2 report crashed on missing output directory
`phase2_module.py` wrote its R report into `<outName>/reports/<sample>`,
but only `<outName>/histograms/` was ever created
(`os.makedirs(histogram_dir, ...)`) — the `reports/` directory never was,
and `run_mohvir.sh`'s `mkdir -p` list for phase-2 only covers
`phase-2/`, `phase-2/log/`, and `phase-2/histograms/`. Any sample where
phase-2 actually found a matching strain cluster would crash in
`mohvir_phase1_report.r`'s `pdf()`/`write.table()` calls with "No such
file or directory". **Fix:** added `os.makedirs(report_dir, exist_ok=True)`
in `phase2_module.py`, mirroring the existing `histogram_dir` call.

### 20. Report PDF filename always carried a spurious `.ymax.0` suffix
`mohvir_phase1_report.r`'s `-y`/`--ymax` option defaults to `0`, not
`NULL`, but the filename-suffix logic checked `!is.null(opt$ymax)` —
which is always true since the default is `0`, not `NULL` — so every
run appended `.ymax.0` to the output PDF name regardless of whether `-y`
was passed (neither caller ever passes it). The actual y-axis-override
logic a few lines later correctly uses a truthy check (`if (opt$ymax)`)
instead. **Fix:** changed the filename condition to match
(`if (opt$ymax)`), so the suffix is only added when `-y` is actually
supplied with a non-zero value.
