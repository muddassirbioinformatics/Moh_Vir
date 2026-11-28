"""
Moh_Vir phase-2 strain typing module.

Copyright (C) 2026 Mohammed Muddassir
Adapted from ezVIR2 (https://gitlab.com/ezlab/ezvir2), originally
Copyright (C) 2015 Tom J. Petty & Francisco Brito (Zdobnov lab).
Licensed under the GNU General Public License v3.0 or later.
See LICENSE and NOTICE.md for details of what changed.

This program is free software: you can redistribute it and/or modify it
under the terms of the GNU GPL v3 (or, at your option, any later version).
It is distributed WITHOUT ANY WARRANTY; see the GNU GPL for details.

Given phase-1 results, finds the CD-HIT cluster of related strains for the
best viral hit, downloads those strain sequences from NCBI, remaps the
sample's reads against each strain individually, and produces a per-strain
coverage report and histogram PDFs.
"""

import argparse
import os
import os.path
import shlex
import subprocess
from Bio import Entrez


def get_args():
    parser = argparse.ArgumentParser(description="Moh_Vir phase-2 strain typing.")
    parser.add_argument("-in", dest="ezIn", type=str, required=True,
                         help="phase-1 *_ALL-RESULTS.mohvir file")
    parser.add_argument("-cluster", dest="cdhit", type=str, required=True,
                         help="CD-HIT .clstr file for the viral reference database")
    parser.add_argument("-fq1", dest="f1", type=str, required=True)
    parser.add_argument("-fq2", dest="f2", type=str, required=True)
    parser.add_argument("-dir", dest="output_dir", type=str, required=True)
    parser.add_argument("-o", dest="outName", type=str, required=True)
    parser.add_argument("-c", dest="cpu", type=restricted_cpu, required=True)
    parser.add_argument("-mem", dest="mem", type=str, required=True)
    parser.add_argument("-name", dest="name", type=str, required=True)
    parser.add_argument("-log", dest="log", type=str, required=True)
    parser.add_argument("-rs", dest="rsum", type=str, required=True)
    parser.add_argument("-rn", dest="rnum", type=str, required=True)
    parser.add_argument("-env", dest="env", type=str, required=True,
                         help="bin/ directory of the mohvir_env conda environment")
    parser.add_argument("-report-script", dest="report_script", type=str, required=True,
                         help="path to mohvir_phase1_report.r")
    parser.add_argument("-colors", dest="colors", type=str, required=True)
    parser.add_argument("-genome-db", dest="genome_db", type=str, required=True)
    parser.add_argument("-histogram-script", dest="histogram_script", type=str, required=True,
                         help="path to mohvir_histogram.r")
    parser.add_argument("-entrez-email", dest="entrez_email", type=str, required=True,
                         help="contact email for NCBI Entrez API access")
    return parser.parse_args()


def restricted_cpu(x):
    x = int(x)
    if x < 1 or x > 64:
        raise argparse.ArgumentTypeError("%r not in correct range of CPUs [1, 64]" % (x,))
    return x


def query_fasta(ids, out_file):
    print(f"Querying NCBI for {ids!r}...")
    handle = Entrez.efetch(db="nucleotide", id=ids, rettype="fasta", retmode="text")
    with open(out_file, "w") as f:
        f.write(handle.read())
    print(f"Query for {ids!r} complete.")


def split_fasta(in_fasta, env):
    mk_index_cmds = []
    index_names = []
    out_handle = None
    for line in open(in_fasta):
        line = line.rstrip("\n")
        if line.startswith(">"):
            index_name = line.lstrip(">").split(" ")[0]
            mk_index_cmds.append(
                "%s/snap-aligner index %s%s.fasta %s%s.index" % (
                    env, in_fasta, index_name, in_fasta, index_name)
            )
            index_names.append(index_name + ".index")
            if out_handle:
                out_handle.close()
            out_handle = open(in_fasta + index_name + ".fasta", "w")
            out_handle.write(line + "\n")
        elif out_handle:
            out_handle.write(line + "\n")
    if out_handle:
        out_handle.close()
    return mk_index_cmds, index_names


def main():
    args = get_args()
    Entrez.email = args.entrez_email

    ez_input = args.ezIn
    cluster_file = args.cdhit
    f1 = os.path.abspath(args.f1)
    f2 = os.path.abspath(args.f2)
    report_dir = args.outName + "/reports/"
    output_dir = args.output_dir
    mem = args.mem
    cpu = args.cpu
    sample_name = args.name
    read_sum = args.rsum
    read_num = args.rnum
    histogram_dir = args.outName + "/histograms/"

    snap = args.env + "/snap-aligner"
    samtools = args.env + "/samtools"
    bedtools = args.env + "/bedtools"
    rscript = args.env + "/Rscript"

    # Collect accessions that passed phase-1 filtering.
    hit_ids = []
    for line in open(ez_input):
        fields = line.strip().split(",")
        if "ID,GN" not in line:
            hit_ids.append(fields[0])

    if not hit_ids:
        print("Phase-2: no viral hits found in phase-1 results. Skipping.")
        return

    cluster_lines = [line.strip() for line in open(cluster_file)]

    # For the best phase-1 hit, find every accession in its CD-HIT cluster.
    target_clusters = ""
    counter1 = 1
    for i, line in enumerate(cluster_lines):
        parts = line.split()
        if len(parts) <= 2:
            continue
        accession = parts[2].strip(">").strip("...")
        if accession not in hit_ids:
            continue
        while "Cluster" not in cluster_lines[i - counter1]:
            counter1 += 1
        start = i - counter1 + 1
        while "Cluster" not in cluster_lines[start]:
            member = cluster_lines[start].split()[2].strip(">").strip("...")
            if member not in target_clusters:
                target_clusters += member + ","
            start += 1
        counter1 = 1

    if not target_clusters:
        print("Phase-2: best phase-1 hit not found in cluster file. Skipping.")
        return

    query_fasta(target_clusters, output_dir)

    mk_index_cmds, index_names = split_fasta(output_dir, args.env)
    mk_index_all = " ; ".join(mk_index_cmds)

    map_opts = "-F a --hp -H 1000000 -h 10 -d 8"

    map_cmd = ""
    sort_cmd = ""
    bga_cmd = ""
    cat_cmd = "cat "
    for idx in index_names:
        prefix = output_dir + idx
        map_cmd += "%s paired %s %s %s -t 4 %s -o %s.mv2.bam ; " % (
            snap, prefix, f1, f2, map_opts, prefix)
        sort_cmd += "%s sort -@ %s -o %s.mv2.sp.bam %s.mv2.bam ; " % (
            samtools, cpu, prefix, prefix)
        bga_cmd += "%s genomecov -ibam %s.mv2.sp.bam -bga > %s.mv2.bga ; " % (
            bedtools, prefix, prefix)
        cat_cmd += " %s.mv2.bga " % prefix

    map_cmd = map_cmd[:-2]
    sort_cmd = sort_cmd[:-2]
    bga_cmd = bga_cmd[:-2]
    cat_cmd += "> %s.mv2.bga" % output_dir

    combined_bga = "%s.mv2.bga" % output_dir

    os.makedirs(report_dir, exist_ok=True)
    report_script_q = shlex.quote(args.report_script)
    colors_q = shlex.quote(args.colors)
    genome_db_q = shlex.quote(args.genome_db)
    report_cmd = "%s %s -p -c %s -v %s -i %s -o %s -r %s -n %s" % (
        rscript, report_script_q, colors_q, genome_db_q,
        combined_bga, shlex.quote(report_dir + sample_name), read_sum, read_num)

    os.makedirs(histogram_dir, exist_ok=True)
    bga_to_csv_cmds = []
    for idx in index_names:
        accession = idx.replace(".index", "")
        bga_file = shlex.quote(output_dir + idx + ".mv2.bga")
        csv_file = shlex.quote(histogram_dir + accession + ".csv")
        bga_to_csv_cmds.append(
            "awk 'BEGIN{OFS=\"\\t\"} {for(i=$2+1;i<=$3;i++) print $1,i,$4}' %s > %s"
            % (bga_file, csv_file)
        )
    bga_to_csv_all = " ; ".join(bga_to_csv_cmds) if bga_to_csv_cmds else "true"

    histogram_script_q = shlex.quote(args.histogram_script)
    histogram_cmd = "%s %s -d %s" % (rscript, histogram_script_q, shlex.quote(histogram_dir))

    cleanup_index = "rm -rf %s*.index" % output_dir
    cleanup_fasta = "rm -rf %s*.fasta" % output_dir

    full_cmd = " ; ".join((
        mk_index_all, map_cmd, sort_cmd, bga_cmd, cat_cmd,
        report_cmd, bga_to_csv_all, histogram_cmd,
        cleanup_index, cleanup_fasta,
    ))

    script_path = "%s_p2command.sh" % output_dir
    with open(script_path, "w") as f:
        f.write("#!/bin/bash\n")
        f.write("set -e\n")
        f.write("date\n")
        f.write(full_cmd + "\n")
        f.write("date\n")
    os.chmod(script_path, 0o755)

    print("==== Running phase-2 locally for: %s ====" % output_dir)
    subprocess.run(["bash", script_path], check=True)


if __name__ == "__main__":
    main()
