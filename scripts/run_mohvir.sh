#!/bin/bash
# ═══════════════════════════════════════════════════════════════
#  Moh_Vir Pipeline — Bash runner
#  Human-virus detection from paired-end NGS reads.
#  Runs each step individually with screen output and timing.
#
#  Copyright (C) 2026 Mohammed Muddassir
#  Adapted from ezVIR2 (https://gitlab.com/ezlab/ezvir2), originally
#  Copyright (C) 2015 Tom J. Petty & Francisco Brito (Zdobnov lab).
#  Licensed under the GNU General Public License v3.0 or later.
#  See LICENSE and NOTICE.md for details of what changed.
#
#  Usage:
#    bash scripts/run_mohvir.sh [path/to/config.env]
#    (defaults to config.env in the repo root if no path is given)
#
#  To start from a later step, edit START_FROM below:
#    all   = start from the beginning (fastp)
#    hmap  = start from SNAP hg38 host depletion
#    dust  = start from tagdust
#    vmap  = start from viral SNAP mapping
#    rprt  = start from phase-1 R report
#    asmbl = start from assembly
#    p2    = start from phase-2 strain typing
# ═══════════════════════════════════════════════════════════════

set -uo pipefail

START_FROM="all"   # change this to resume from a specific step

# ─── CONFIG ───────────────────────────────────────────────────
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

for v in MOHVIR_ENV MOHVIR_SPADES_ENV MOHVIR_DATA_DIR MOHVIR_RAWDATA_DIR MOHVIR_RESULTS_DIR MOHVIR_CPU MOHVIR_MEM ENTREZ_EMAIL; do
    if [[ -z "${!v:-}" ]]; then
        echo "ERROR: $v is not set in $CONFIG_FILE"
        exit 1
    fi
done

ENV="$MOHVIR_ENV"
MOHVIR_SW="$MOHVIR_DATA_DIR/mohvir_software"
INPUT_DIR="$MOHVIR_RAWDATA_DIR"

# Auto-increment run number — finds the next unused run_XX directory
_RUN=1
while [[ -d "$MOHVIR_RESULTS_DIR/run_$(printf '%02d' $_RUN)" ]]; do
    _RUN=$(( _RUN + 1 ))
done
OUTPUT_BASE="$MOHVIR_RESULTS_DIR/run_$(printf '%02d' $_RUN)"

# ─── TOOLS ────────────────────────────────────────────────────
FASTP="$ENV/fastp"
TAGDUST="$ENV/tagdust"
SAMTOOLS="$ENV/samtools"
SNAP="$ENV/snap-aligner"
BEDTOOLS="$ENV/bedtools"
RSCRIPT="$ENV/Rscript"
MEGAHIT="$ENV/megahit"
METASPADES="$MOHVIR_SPADES_ENV/spades.py"
PHASE2="$SCRIPT_DIR/phase2_module.py"
MOHVIR_P1_R="$SCRIPT_DIR/mohvir_phase1_report.r"

# ─── DATABASES ────────────────────────────────────────────────
HG38_IDX="$MOHVIR_DATA_DIR/databases/snap_human_genome"
HTI_IDX="$MOHVIR_DATA_DIR/databases/snap_human_transcriptome"
UNIVEC_IDX="$MOHVIR_DATA_DIR/databases/snap_univec"
VIRAL_IDX="$MOHVIR_SW/viral_genomes_index"
COLORS_FILE="$MOHVIR_SW/colors.mohvir"
GENOME_DB="$MOHVIR_SW/genome_metadata.mohvir"
CLUSTER_FILE="$MOHVIR_SW/viral_clusters.clstr"

# ─── PARAMETERS ───────────────────────────────────────────────
CPU="$MOHVIR_CPU"
MEM="$MOHVIR_MEM"
VMAP_OPTS="-F a --hp -H 1000000 -h 10 -d 8"

# ─── HELPERS ──────────────────────────────────────────────────
CYAN='\033[0;36m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'; NC='\033[0m'

print_step() {
    echo ""
    echo -e "${CYAN}══════════════════════════════════════════════════════${NC}"
    echo -e "${CYAN}  $1${NC}"
    echo -e "${CYAN}  $(date '+%Y-%m-%d %H:%M:%S')${NC}"
    echo -e "${CYAN}══════════════════════════════════════════════════════${NC}"
}

print_done() {
    local elapsed=$(( $(date +%s) - $1 ))
    echo -e "${GREEN}  ✓ Done in ${elapsed}s${NC}"
}

print_skip() {
    echo -e "${YELLOW}  [SKIPPED] $1${NC}"
}

# Check if we are at or past a given step
reached() {
    local order="all hmap dust vmap rprt asmbl p2"
    local target_pos=0; local current_pos=0; local i=0
    for step in $order; do
        i=$((i+1))
        [[ "$step" == "$1" ]] && target_pos=$i
        [[ "$step" == "$START_FROM" ]] && current_pos=$i
    done
    [[ $current_pos -le $target_pos ]]
}

# ─── PRE-FLIGHT DATABASE CHECKS ───────────────────────────────
for required in "$HG38_IDX" "$UNIVEC_IDX" "$VIRAL_IDX" "$COLORS_FILE" "$GENOME_DB" "$CLUSTER_FILE"; do
    if [[ ! -e "$required" ]]; then
        echo "ERROR: required database/file not found: $required"
        echo "       Run scripts/setup_databases.sh first (see docs/SETUP.md)."
        exit 1
    fi
done

# ─── SAMPLE DETECTION ─────────────────────────────────────────
declare -A SAMPLES

for R1 in "$INPUT_DIR"/*_R1_*.fastq.gz \
           "$INPUT_DIR"/*_R1_*.fq.gz \
           "$INPUT_DIR"/*_R1.fastq.gz \
           "$INPUT_DIR"/*_R1.fq.gz \
           "$INPUT_DIR"/*_R1.fastq \
           "$INPUT_DIR"/*_R1.fq; do
    [[ -f "$R1" ]] || continue
    BN=$(basename "$R1")
    if [[ "$BN" == *"_R1_"* ]]; then
        SAMPLE="${BN%%_R1_*}"
        R2="${R1/_R1_/_R2_}"
    else
        SAMPLE="${BN%%_R1.*}"
        R2="${R1/_R1./_R2.}"
    fi
    [[ -f "$R2" ]] && SAMPLES["$SAMPLE"]="$R1|$R2"
done

if [[ ${#SAMPLES[@]} -eq 0 ]]; then
    echo "ERROR: No paired-end FASTQ samples found in: $INPUT_DIR"
    echo "       Expected filenames like: SampleName_R1.fastq.gz"
    exit 1
fi

echo ""
echo -e "${CYAN}╔══════════════════════════════════════════════════════╗${NC}"
echo -e "${CYAN}║           Moh_Vir Pipeline                           ║${NC}"
echo -e "${CYAN}║  $(date '+%Y-%m-%d %H:%M:%S')                        ║${NC}"
echo -e "${CYAN}╚══════════════════════════════════════════════════════╝${NC}"
echo "  Input:   $INPUT_DIR"
echo "  Output:  $OUTPUT_BASE"
echo "  CPUs:    $CPU"
echo "  Samples: ${#SAMPLES[@]}"
for S in "${!SAMPLES[@]}"; do echo "    • $S"; done

# ─── PROCESS EACH SAMPLE ──────────────────────────────────────
for SAMPLE in "${!SAMPLES[@]}"; do

    IFS='|' read -r R1 R2 <<< "${SAMPLES[$SAMPLE]}"

    echo ""
    echo -e "${CYAN}▶▶▶ Sample: $SAMPLE${NC}"
    echo "  R1: $R1"
    echo "  R2: $R2"

    # Output paths
    LOG_DIR="$OUTPUT_BASE/log"
    TRIM_DIR="$OUTPUT_BASE/trim"
    MAP_DIR="$OUTPUT_BASE/map"
    DUST_DIR="$OUTPUT_BASE/dust"
    UV_DIR="$OUTPUT_BASE/univec"
    P1_DIR="$OUTPUT_BASE/phase-1"
    P1_REP="$OUTPUT_BASE/phase-1/reports"
    MH_DIR="$OUTPUT_BASE/assembly/megahit"
    MS_DIR="$OUTPUT_BASE/assembly/metaspades"
    P2_DIR="$OUTPUT_BASE/phase-2"
    P2_LOG="$OUTPUT_BASE/phase-2/log"
    P2_HIST="$OUTPUT_BASE/phase-2/histograms"

    mkdir -p "$LOG_DIR" "$TRIM_DIR" "$MAP_DIR" "$DUST_DIR" \
             "$UV_DIR" "$P1_DIR" "$P1_REP" \
             "$MH_DIR" "$MS_DIR" "$P2_DIR" "$P2_LOG" "$P2_HIST" \
             "$OUTPUT_BASE/blast" "$OUTPUT_BASE/idba" "$OUTPUT_BASE/search"

    LOG="$LOG_DIR/${SAMPLE}.txt"
    echo "  Log:  $LOG"
    echo "  Started: $(date)" | tee -a "$LOG"

    # Intermediate file shortcuts
    F1_T="$TRIM_DIR/${SAMPLE}_1P.fq"
    F2_T="$TRIM_DIR/${SAMPLE}_2P.fq"
    OMAP="$MAP_DIR/$SAMPLE"
    F1_TNH="$OMAP.unmapped-hg38_R1.fastq"
    F2_TNH="$OMAP.unmapped-hg38_R2.fastq"
    ODUST="$DUST_DIR/$SAMPLE"
    F1_TFNH="$DUST_DIR/${SAMPLE}_READ1.fq"
    F2_TFNH="$DUST_DIR/${SAMPLE}_READ2.fq"
    OVC="$UV_DIR/$SAMPLE"
    F1_TFNHU="$UV_DIR/${SAMPLE}.unmapped-univec_R1.fastq"
    F2_TFNHU="$UV_DIR/${SAMPLE}.unmapped-univec_R2.fastq"
    OP1="$P1_DIR/$SAMPLE"
    OP1R="$P1_REP/$SAMPLE"

    # ── STEP 1: FASTP TRIMMING ─────────────────────────────
    if reached "all"; then
        print_step "STEP 1/10: Quality trimming (fastp)"
        T0=$(date +%s)

        "$FASTP" \
            --in1 "$R1" --in2 "$R2" \
            --out1 "$F1_T" --out2 "$F2_T" \
            --thread "$CPU" \
            --json "$TRIM_DIR/${SAMPLE}.json" \
            --html "$TRIM_DIR/${SAMPLE}.html" \
            --detect_adapter_for_pe \
            --cut_right --cut_window_size 4 --cut_mean_quality 20 \
            --length_required 70 \
            --correction \
            --overrepresentation_analysis \
            2>&1 | tee -a "$LOG"

        sed -i 's/\/1;RQ:-1.00//' "$F1_T"
        sed -i 's/\/2;RQ:-1.00//' "$F2_T"

        READS_AFTER=$(( $(wc -l < "$F1_T") / 4 ))
        echo "  Read pairs after trimming: $READS_AFTER"
        print_done $T0
    else
        print_skip "fastp (START_FROM=$START_FROM)"
    fi

    # ── STEP 2: SNAP HG38 HOST DEPLETION ──────────────────
    if reached "hmap"; then
        print_step "STEP 2/10: Human genome depletion (SNAP vs hg38)"
        T0=$(date +%s)

        echo "  Mapping to hg38 — loading large index, please wait..." | tee -a "$LOG"
        "$SNAP" paired "$HG38_IDX" "$F1_T" "$F2_T" \
            -t "$CPU" -o "$OMAP.hg38.bam" \
            2>&1 | tee -a "$LOG"

        "$SAMTOOLS" sort "$OMAP.hg38.bam" -o "$OMAP.hg38.sp.bam" \
            2>&1 | tee -a "$LOG"

        "$SAMTOOLS" view -@ "$CPU" -u -f 12 "$OMAP.hg38.sp.bam" \
            | "$SAMTOOLS" sort -@ "$CPU" -n - -o "$OMAP.unmapped-hg38.bam" \
            2>&1 | tee -a "$LOG"

        "$BEDTOOLS" bamtofastq \
            -i "$OMAP.unmapped-hg38.bam" \
            -fq "$F1_TNH" -fq2 "$F2_TNH" \
            2>&1 | tee -a "$LOG"

        sed -i '/^@/s/\/[12]$//' "$F1_TNH"
        sed -i '/^@/s/\/[12]$//' "$F2_TNH"

        rm -f "$OMAP.hg38.bam" "$OMAP.hg38.sp.bam" "$OMAP.unmapped-hg38.bam"

        NON_HUMAN=$(( $(wc -l < "$F1_TNH") / 4 ))
        echo "  Non-human read pairs: $NON_HUMAN" | tee -a "$LOG"
        print_done $T0
    else
        print_skip "SNAP hg38 mapping (START_FROM=$START_FROM)"
    fi

    # ── STEP 3: TRANSCRIPTOME DEPLETION (optional) ─────────
    if reached "hmap"; then
        if [[ -f "$HTI_IDX/GenomeIndex" ]]; then
            print_step "STEP 3/10: Transcriptome depletion (SNAP vs Gencode)"
            T0=$(date +%s)

            "$SNAP" paired "$HTI_IDX" "$F1_TNH" "$F2_TNH" \
                -t "$CPU" -o "$OMAP.hg38_gencode.bam" \
                2>&1 | tee -a "$LOG"
            "$SAMTOOLS" sort -@ "$CPU" "$OMAP.hg38_gencode.bam" \
                -o "$OMAP.hg38_gencode.sp.bam" 2>&1 | tee -a "$LOG"
            "$SAMTOOLS" view -@ "$CPU" -u -f 12 "$OMAP.hg38_gencode.sp.bam" \
                | "$SAMTOOLS" sort -@ "$CPU" -n - \
                -o "$OMAP.unmapped-hg38_gencode.bam" 2>&1 | tee -a "$LOG"
            "$BEDTOOLS" bamtofastq \
                -i "$OMAP.unmapped-hg38_gencode.bam" \
                -fq "$OMAP.unmapped-hg38_gencode_R1.fastq" \
                -fq2 "$OMAP.unmapped-hg38_gencode_R2.fastq" \
                2>&1 | tee -a "$LOG"

            F1_TNH="$OMAP.unmapped-hg38_gencode_R1.fastq"
            F2_TNH="$OMAP.unmapped-hg38_gencode_R2.fastq"
            sed -i '/^@/s/\/[12]$//' "$F1_TNH"
            sed -i '/^@/s/\/[12]$//' "$F2_TNH"
            rm -f "$OMAP.hg38_gencode.bam" "$OMAP.hg38_gencode.sp.bam"

            print_done $T0
        else
            echo ""
            print_skip "Transcriptome depletion — index not found at $HTI_IDX"
            echo "         Using genome-depleted reads directly."
        fi
    fi

    # ── STEP 4: TAGDUST COMPLEXITY FILTER ─────────────────
    if reached "dust"; then
        print_step "STEP 4/10: Low-complexity filter (tagdust2)"
        T0=$(date +%s)

        "$TAGDUST" -t "$CPU" -dust 16 -1 R:N -2 R:N \
            "$F1_TNH" "$F2_TNH" \
            -o "$ODUST" \
            2>&1 | tee -a "$LOG"

        if [[ -f "$F1_TFNH" && -s "$F1_TFNH" ]]; then
            AFTER_DUST=$(( $(wc -l < "$F1_TFNH") / 4 ))
            echo "  Reads after complexity filter: $AFTER_DUST" | tee -a "$LOG"
        else
            echo "  WARNING: tagdust produced no output — passing reads through unfiltered" | tee -a "$LOG"
            cp "$F1_TNH" "$F1_TFNH"
            cp "$F2_TNH" "$F2_TFNH"
            AFTER_DUST=$(( $(wc -l < "$F1_TFNH") / 4 ))
            echo "  Reads passed through: $AFTER_DUST" | tee -a "$LOG"
        fi

        print_done $T0
    else
        print_skip "tagdust (START_FROM=$START_FROM)"
    fi

    # ── STEP 5: UNIVEC FILTER ──────────────────────────────
    if reached "dust"; then
        print_step "STEP 5/10: UniVec vector/adapter filter (SNAP)"
        T0=$(date +%s)

        "$SNAP" paired "$UNIVEC_IDX" "$F1_TFNH" "$F2_TFNH" \
            -t "$CPU" -o "$OVC.univec.bam" \
            2>&1 | tee -a "$LOG"
        "$SAMTOOLS" sort -@ "$CPU" "$OVC.univec.bam" \
            -o "$OVC.univec.sp.bam" 2>&1 | tee -a "$LOG"
        "$SAMTOOLS" view -@ "$CPU" -u -f 12 "$OVC.univec.sp.bam" \
            | "$SAMTOOLS" sort -@ "$CPU" -n - \
            -o "$OVC.unmapped-univec.bam" 2>&1 | tee -a "$LOG"
        "$BEDTOOLS" bamtofastq \
            -i "$OVC.unmapped-univec.bam" \
            -fq "$F1_TFNHU" -fq2 "$F2_TFNHU" \
            2>&1 | tee -a "$LOG"

        rm -f "$OVC.univec.bam" "$OVC.univec.sp.bam"

        AFTER_UV=$(( $(wc -l < "$F1_TFNHU") / 4 ))
        echo "  Reads after UniVec filter: $AFTER_UV" | tee -a "$LOG"
        print_done $T0
    else
        print_skip "UniVec filter (START_FROM=$START_FROM)"
    fi

    # ── STEP 6: VIRAL GENOME MAPPING — PHASE 1 ────────────
    if reached "vmap"; then
        print_step "STEP 6/10: Viral genome mapping — Phase 1 (SNAP)"
        T0=$(date +%s)

        "$SNAP" paired "$VIRAL_IDX" "$F1_TFNHU" "$F2_TFNHU" \
            -t "$CPU" $VMAP_OPTS -o "$OP1.mv1.bam" \
            2>&1 | tee -a "$LOG"
        "$SAMTOOLS" sort -@ "$CPU" "$OP1.mv1.bam" \
            -o "$OP1.mv1.sp.bam" 2>&1 | tee -a "$LOG"
        "$BEDTOOLS" genomecov -ibam "$OP1.mv1.sp.bam" -bga \
            > "$OP1.mv1.bga" 2>&1 | tee -a "$LOG"

        "$SAMTOOLS" view -@ "$CPU" "$OP1.mv1.sp.bam" \
            | awk '{print length($10)}' | sort \
            | awk '{s+=$1} END {print s}' > "${OP1}Sum"
        "$SAMTOOLS" view -@ "$CPU" "$OP1.mv1.sp.bam" \
            | awk '{print length($10)}' | wc -l > "${OP1}Num"

        VIRAL_READS=$(cat "${OP1}Num")
        echo "  Viral reads mapped: $VIRAL_READS" | tee -a "$LOG"
        print_done $T0
    else
        print_skip "Viral mapping (START_FROM=$START_FROM)"
    fi

    # ── STEP 7: PHASE-1 REPORT ─────────────────────────────
    if reached "rprt"; then
        print_step "STEP 7/10: Phase-1 report (R script)"
        T0=$(date +%s)

        "$RSCRIPT" "$MOHVIR_P1_R" \
            -c "$COLORS_FILE" \
            -v "$GENOME_DB" \
            -i "$OP1.mv1.bga" \
            -o "$OP1R" \
            -r "${OP1}Sum" \
            -n "${OP1}Num" \
            2>&1 | tee -a "$LOG"

        print_done $T0
    else
        print_skip "Phase-1 report (START_FROM=$START_FROM)"
    fi

    # ── STEP 8: MEGAHIT ASSEMBLY ───────────────────────────
    if reached "asmbl"; then
        print_step "STEP 8/10: De novo assembly (MEGAHIT)"
        T0=$(date +%s)

        MH_OUT="$MH_DIR/$SAMPLE"
        rm -rf "$MH_OUT"
        "$MEGAHIT" \
            --min-count 1 --k-list 21,31,41,51,61,71,81,91,99 \
            -t "$CPU" \
            -1 "$F1_TFNHU" -2 "$F2_TFNHU" \
            -o "$MH_OUT" \
            2>&1 | tee -a "$LOG"

        print_done $T0
    else
        print_skip "MEGAHIT assembly (START_FROM=$START_FROM)"
    fi

    # ── STEP 9: METASPADES ASSEMBLY ────────────────────────
    if reached "asmbl"; then
        print_step "STEP 9/10: De novo assembly (metaSPAdes)"
        T0=$(date +%s)

        MS_OUT="$MS_DIR/$SAMPLE"
        mkdir -p "$MS_OUT"
        "$MOHVIR_SPADES_ENV/python3" "$METASPADES" --meta \
            -t "$CPU" -m "$MEM" \
            -k 21,31,41,51,61,71,81,91,99 \
            -1 "$F1_TFNHU" -2 "$F2_TFNHU" \
            -o "$MS_OUT" \
            2>&1 | tee -a "$LOG"

        print_done $T0
    else
        print_skip "metaSPAdes assembly (START_FROM=$START_FROM)"
    fi

    # ── STEP 10: PHASE-2 STRAIN TYPING ────────────────────
    if reached "p2"; then
        print_step "STEP 10/10: Phase-2 strain typing"
        T0=$(date +%s)

        EZ_INPUT="${OP1R}_ALL-RESULTS.mohvir"
        VIRAL_HITS=0
        [[ -f "$EZ_INPUT" ]] && VIRAL_HITS=$(( $(wc -l < "$EZ_INPUT") - 1 ))
        if [[ "$VIRAL_HITS" -gt 0 ]]; then
            "$ENV/python3" "$PHASE2" \
                -in "$EZ_INPUT" \
                -cluster "$CLUSTER_FILE" \
                -fq1 "$F1_TFNHU" -fq2 "$F2_TFNHU" \
                -dir "$P2_DIR/$SAMPLE" \
                -o "$P2_DIR" \
                -c "$CPU" -mem "$MEM" \
                -log "$P2_LOG" \
                -name "$SAMPLE" \
                -rs "${OP1}Sum" -rn "${OP1}Num" \
                -env "$ENV" \
                -report-script "$MOHVIR_P1_R" \
                -colors "$COLORS_FILE" \
                -genome-db "$GENOME_DB" \
                -histogram-script "$SCRIPT_DIR/mohvir_histogram.r" \
                -entrez-email "$ENTREZ_EMAIL" \
                2>&1 | tee -a "$LOG"
        else
            print_skip "Phase-2 — no viral hits detected in phase-1 for $SAMPLE"
        fi

        print_done $T0
    fi

    # ── CLEANUP ────────────────────────────────────────────
    echo ""
    echo "  Cleaning up intermediate BAM and FASTQ files..."
    rm -f "$TRIM_DIR/${SAMPLE}"_1P.fq "$TRIM_DIR/${SAMPLE}"_2P.fq
    rm -f "$DUST_DIR/${SAMPLE}"_READ1.fq "$DUST_DIR/${SAMPLE}"_READ2.fq
    rm -f "$MAP_DIR/${SAMPLE}".*
    rm -f "$UV_DIR/${SAMPLE}"*.univec.bam

    echo "" | tee -a "$LOG"
    echo -e "${GREEN}═══════════════════════════════════════════════════════${NC}"
    echo -e "${GREEN}  ✓ Sample $SAMPLE — COMPLETE${NC}"
    echo -e "${GREEN}  Finished: $(date)${NC}"
    echo -e "${GREEN}  Results:  $OUTPUT_BASE${NC}"
    echo -e "${GREEN}═══════════════════════════════════════════════════════${NC}"

done

echo ""
echo -e "${GREEN}╔══════════════════════════════════════════════════════╗${NC}"
echo -e "${GREEN}║  ALL SAMPLES DONE                                    ║${NC}"
echo -e "${GREEN}║  $(date '+%Y-%m-%d %H:%M:%S')                        ║${NC}"
echo -e "${GREEN}╚══════════════════════════════════════════════════════╝${NC}"
