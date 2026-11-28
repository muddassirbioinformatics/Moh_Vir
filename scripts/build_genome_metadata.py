#!/usr/bin/env python3
"""
Moh_Vir — generate genome metadata and color tables from a viral FASTA file.

Copyright (C) 2026 Mohammed Muddassir — GNU GPL v3.0 or later.
See LICENSE and NOTICE.md.

The original ezVIR2 pipeline shipped two hand-curated files
(GENOMES_NO-ANIMAL-140540.ezv and COLORS.ezv) whose provenance/build process
was never documented, and whose accession versions were already out of sync
with current NCBI RefSeq. This script regenerates equivalent files directly
from the viral reference FASTA, so the pipeline has no dependency on an
undocumented, hand-maintained data file.

This is a fallback for a fresh viral reference FASTA with no curated metadata
of its own. If you have the original ezVIR2 GENOMES_NO-ANIMAL*.ezv/COLORS.ezv
files, use those instead (copy to data/genome_metadata.mohvir and
data/colors.mohvir) for faithful reproduction of historical results, since
this script has no notion of real virus taxonomy and simply treats each
genome as its own group.

Output files (consumed by mohvir_phase1_report.r):
  genome_metadata.mohvir  - CSV: gid,gname,vgroup,shortname
  colors.mohvir           - CSV: v_grp,colorname
"""

import argparse
import csv
import re

PALETTE = [
    "#CC7A00", "#1F77B4", "#2CA02C", "#D62728", "#9467BD",
    "#8C564B", "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF",
]

STRAIN_NOISE = re.compile(
    r"\b(strain|isolate|clone|genotype|serotype|segment|complete genome|"
    r"complete sequence|partial genome|partial sequence|genomic RNA|DNA)\b.*$",
    re.IGNORECASE,
)


def shortname_for(description: str) -> str:
    """Collapse a full FASTA description into a species-level group label."""
    name = description.split(",")[0]
    name = STRAIN_NOISE.sub("", name).strip(" ,")
    name = re.sub(r"\s+", "_", name.strip())
    return name or "Unknown"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True, help="viral reference FASTA")
    parser.add_argument("--genome-db", required=True, help="output genome_metadata.mohvir path")
    parser.add_argument("--colors", required=True, help="output colors.mohvir path")
    args = parser.parse_args()

    rows = []
    with open(args.fasta) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            gid, _, description = header.partition(" ")
            shortname = shortname_for(description)
            # No real taxonomy available from a FASTA header alone, so each
            # group is its own "vgroup" — see the module docstring.
            rows.append((gid, description, shortname, shortname))

    with open(args.genome_db, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["gid", "gname", "vgroup", "shortname"])
        writer.writerows(rows)

    shortnames = sorted({r[2] for r in rows})
    with open(args.colors, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["v_grp", "colorname"])
        for i, sname in enumerate(shortnames):
            writer.writerow([sname, PALETTE[i % len(PALETTE)]])

    print(f"Wrote {len(rows)} genome records to {args.genome_db}")
    print(f"Wrote {len(shortnames)} color entries to {args.colors}")


if __name__ == "__main__":
    main()
