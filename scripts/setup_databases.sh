#!/bin/bash
# ═══════════════════════════════════════════════════════════════
#  Moh_Vir — database setup
#  Copyright (C) 2026 Mohammed Muddassir — GNU GPL v3.0 or later.
#  See LICENSE and NOTICE.md.
#
#  Downloads and builds every reference database the pipeline needs.
#  Safe to re-run: each stage is skipped if its output already exists.
#
#  Usage:
#    bash scripts/setup_databases.sh [path/to/config.env]
#
#  Needs: curl, gunzip, snap-aligner, cd-hit-est (all in mohvir_env),
#         and scripts/build_genome_metadata.py's requirements (Biopython).
#  Needs ~200GB free space and several hours (hg38 indexing alone is ~2h
#  and needs ~64GB RAM to load later).
# ═══════════════════════════════════════════════════════════════

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"
CONFIG_FILE="${1:-$REPO_ROOT/config.env}"

if [[ ! -f "$CONFIG_FILE" ]]; then
    echo "ERROR: config file not found: $CONFIG_FILE"
    echo "       Copy config.example.env to config.env and edit it first."
    exit 1
fi
# shellcheck disable=SC1090
source "$CONFIG_FILE"

ENV="$MOHVIR_ENV"
DB_DIR="$MOHVIR_DATA_DIR/databases"
SW_DIR="$MOHVIR_DATA_DIR/mohvir_software"
WORK_DIR="$MOHVIR_DATA_DIR/downloads"

mkdir -p "$DB_DIR" "$SW_DIR" "$WORK_DIR"

CPU="${MOHVIR_CPU:-4}"

echo "════════════════════════════════════════════════════════"
echo " Moh_Vir database setup"
echo " Data directory: $MOHVIR_DATA_DIR"
echo "════════════════════════════════════════════════════════"

# ── 1. Human genome (hg38) ────────────────────────────────────
HG38_IDX="$DB_DIR/snap_human_genome"
if [[ -d "$HG38_IDX" && -f "$HG38_IDX/GenomeIndex" ]]; then
    echo "[1/4] hg38 SNAP index already built — skipping."
else
    echo "[1/4] Downloading hg38..."
    HG38_FA="$WORK_DIR/hg38.fa"
    if [[ ! -f "$HG38_FA" ]]; then
        curl -fL "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" \
            -o "$WORK_DIR/hg38.fa.gz"
        gunzip -f "$WORK_DIR/hg38.fa.gz"
    fi
    echo "[1/4] Building hg38 SNAP index (this takes ~2h and ~64GB RAM)..."
    mkdir -p "$HG38_IDX"
    "$ENV/snap-aligner" index "$HG38_FA" "$HG38_IDX" -locationSize 5
    rm -f "$HG38_FA"
fi

# ── 2. UniVec ──────────────────────────────────────────────────
UNIVEC_IDX="$DB_DIR/snap_univec"
if [[ -d "$UNIVEC_IDX" && -f "$UNIVEC_IDX/GenomeIndex" ]]; then
    echo "[2/4] UniVec SNAP index already built — skipping."
else
    echo "[2/4] Downloading UniVec_Core..."
    curl -fL "https://ftp.ncbi.nlm.nih.gov/pub/UniVec/UniVec_Core" \
        -o "$WORK_DIR/UniVec_Core"
    echo "[2/4] Building UniVec SNAP index..."
    mkdir -p "$UNIVEC_IDX"
    "$ENV/snap-aligner" index "$WORK_DIR/UniVec_Core" "$UNIVEC_IDX"
fi

# ── 3. Viral reference genomes (NCBI RefSeq viral release) ────
VIRAL_FASTA="$WORK_DIR/viral_genomes.fna"
VIRAL_IDX="$SW_DIR/viral_genomes_index"
if [[ -d "$VIRAL_IDX" && -f "$VIRAL_IDX/GenomeIndex" ]]; then
    echo "[3/4] Viral SNAP index already built — skipping download+index."
else
    if [[ ! -s "$VIRAL_FASTA" ]]; then
        echo "[3/4] Downloading NCBI RefSeq viral genomes..."
        : > "$VIRAL_FASTA"
        i=1
        while curl -fsL "https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/viral.${i}.1.genomic.fna.gz" \
                -o "$WORK_DIR/viral.${i}.1.genomic.fna.gz"; do
            gunzip -c "$WORK_DIR/viral.${i}.1.genomic.fna.gz" >> "$VIRAL_FASTA"
            rm -f "$WORK_DIR/viral.${i}.1.genomic.fna.gz"
            echo "    fetched viral.${i}.1.genomic.fna.gz"
            i=$((i + 1))
        done
        if [[ ! -s "$VIRAL_FASTA" ]]; then
            echo "ERROR: could not download any viral.*.genomic.fna.gz file."
            echo "       Check https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/ manually."
            exit 1
        fi
        echo "    done — $(grep -c '^>' "$VIRAL_FASTA") viral sequences downloaded."
    fi

    echo "[3/4] Building viral SNAP index (locationSize 5)..."
    mkdir -p "$VIRAL_IDX"
    "$ENV/snap-aligner" index "$VIRAL_FASTA" "$VIRAL_IDX" -locationSize 5
fi

# ── 4. CD-HIT clustering + genome metadata ─────────────────────
CLUSTER_FILE="$SW_DIR/viral_clusters.clstr"
GENOME_DB="$SW_DIR/genome_metadata.mohvir"
COLORS_FILE="$SW_DIR/colors.mohvir"
REPO_DATA="$REPO_ROOT/data"

if [[ -f "$CLUSTER_FILE" && -f "$GENOME_DB" && -f "$COLORS_FILE" ]]; then
    echo "[4/4] Cluster file + genome metadata already in place — skipping."
elif [[ -f "$REPO_DATA/viral_clusters.clstr" ]]; then
    # Original ezVIR2 metadata shipped with this repo — use it as-is for
    # faithful reproduction of historical results, rather than regenerating
    # from whatever viral FASTA happens to be downloaded today.
    echo "[4/4] Using the original ezVIR2 genome metadata bundled in data/."
    echo "      NOTE: this metadata/cluster file was built from the original"
    echo "      ezVIR2 viral reference, not today's freshly-downloaded NCBI"
    echo "      RefSeq viral FASTA. Most accessions will still match (the"
    echo "      report script strips RefSeq version suffixes before"
    echo "      matching), but a handful of newer/renamed accessions may not"
    echo "      resolve to a named group and will just show as black/unnamed"
    echo "      in reports. For an exact rebuild, use your original viral"
    echo "      FASTA for step 3 instead of the auto-download."
    cp "$REPO_DATA/viral_clusters.clstr" "$CLUSTER_FILE"
    cp "$REPO_DATA/genome_metadata.mohvir" "$GENOME_DB"
    cp "$REPO_DATA/colors.mohvir" "$COLORS_FILE"
else
    if [[ ! -s "$VIRAL_FASTA" ]]; then
        echo "ERROR: $VIRAL_FASTA not found — re-run step 3 first (viral index already"
        echo "       existed so the FASTA was not re-downloaded; pass it in manually if needed)."
        exit 1
    fi
    echo "[4/4] No bundled metadata found — generating fresh from the"
    echo "      downloaded viral FASTA (see build_genome_metadata.py)."
    echo "[4/4] Clustering viral genomes at 99% identity (cd-hit-est)..."
    "$ENV/cd-hit-est" -i "$VIRAL_FASTA" -o "$WORK_DIR/viral_genomes_99.fasta" \
        -c 0.99 -T "$CPU" -M 32000
    mv "$WORK_DIR/viral_genomes_99.fasta.clstr" "$CLUSTER_FILE"

    echo "[4/4] Building genome metadata and color tables..."
    "$ENV/python3" "$SCRIPT_DIR/build_genome_metadata.py" \
        --fasta "$VIRAL_FASTA" \
        --genome-db "$GENOME_DB" \
        --colors "$COLORS_FILE"
fi

echo ""
echo "════════════════════════════════════════════════════════"
echo " Database setup complete."
echo " hg38 index:    $HG38_IDX"
echo " UniVec index:  $UNIVEC_IDX"
echo " Viral index:   $VIRAL_IDX"
echo " Cluster file:  $CLUSTER_FILE"
echo " Genome db:     $SW_DIR/genome_metadata.mohvir"
echo " Colors file:   $SW_DIR/colors.mohvir"
echo "════════════════════════════════════════════════════════"
