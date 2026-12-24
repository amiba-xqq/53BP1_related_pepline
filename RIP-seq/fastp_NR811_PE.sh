#!/usr/bin/env bash
# NR811 / human RIP small RNA / paired FASTQ. Run on Linux with Bash 4.4+.
# Keep qc_NR811.py beside this script. All paths/settings can be overridden.
set -euo pipefail
trap 'printf "ERROR: line %s, sample %s\n" "$LINENO" "${sample:-preflight}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
RAW_DIR="${RAW_DIR:-/mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/raw}"
OUT_DIR="${OUT_DIR:-/mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/cleandata_fastp_NR811}"
FASTP="${FASTP:-fastp}"
PYTHON="${PYTHON:-python3}"
THREADS="${THREADS:-8}"
# 0 = entire input; positive N = first N synchronized pairs in EACH sample.
READS_TO_PROCESS="${READS_TO_PROCESS:-0}"
QC_PAIRS="${QC_PAIRS:-100000}"
MIN_LENGTH="${MIN_LENGTH:-18}"
# 0 = no upper-length filter. Does not crop reads to a fixed length.
MAX_LENGTH="${MAX_LENGTH:-0}"
ADAPTER_MODE="${ADAPTER_MODE:-explicit}"
R1_SUFFIX="${R1_SUFFIX:-_1.fq.gz}"
R2_SUFFIX="${R2_SUFFIX:-_2.fq.gz}"

# NR811 V24.1, FAQ, printed p14; confirmed by all 10 supplied fastp JSONs.
# R1 stops BEFORE the sample index. R2 is reverse complement of left flank.
ADAPTER_R1='AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC'
ADAPTER_R2='GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT'

# Pass sample stems as positional arguments to process a subset of the ten libraries.
default_samples=(
  IgG siDDX42_DSB_input siDDX42_DSB_rep1 siDDX42_DSB_rep2
  siNC_DSB_input siNC_DSB_rep1 siNC_DSB_rep2
  siNC_noDSB_input siNC_noDSB_rep1 siNC_noDSB_rep2
)
if (( $# )); then samples=("$@"); else samples=("${default_samples[@]}"); fi

command -v "$FASTP" >/dev/null || { printf 'Missing fastp: %s\n' "$FASTP" >&2; exit 1; }
command -v "$PYTHON" >/dev/null || { printf 'Missing Python 3: %s\n' "$PYTHON" >&2; exit 1; }
[[ -f "$SCRIPT_DIR/qc_NR811.py" ]] || { printf 'Keep qc_NR811.py beside this script.\n' >&2; exit 1; }
"$PYTHON" -c 'import sys; assert sys.version_info >= (3, 8), "Python >=3.8 required"'
for name in THREADS READS_TO_PROCESS QC_PAIRS MIN_LENGTH MAX_LENGTH; do
  value="${!name}"
  [[ "$value" =~ ^(0|[1-9][0-9]*)$ ]] || { printf 'Invalid %s=%s\n' "$name" "$value" >&2; exit 1; }
done
(( THREADS >= 1 && THREADS <= 64 && QC_PAIRS >= 1 && MIN_LENGTH >= 1 )) || {
  printf 'Require THREADS=1..64, QC_PAIRS>=1 and MIN_LENGTH>=1.\n' >&2; exit 1;
}
(( MAX_LENGTH == 0 || MAX_LENGTH >= MIN_LENGTH )) || { printf 'MAX_LENGTH < MIN_LENGTH.\n' >&2; exit 1; }
case "$ADAPTER_MODE" in
  explicit) adapter_args=(--adapter_sequence "$ADAPTER_R1" --adapter_sequence_r2 "$ADAPTER_R2") ;;
  auto) adapter_args=(--detect_adapter_for_pe) ;;
  *) printf 'ADAPTER_MODE must be explicit or auto.\n' >&2; exit 1 ;;
esac
extra_args=()
if (( READS_TO_PROCESS > 0 )); then extra_args+=(--reads_to_process "$READS_TO_PROCESS"); fi
if (( MAX_LENGTH > 0 )); then extra_args+=(--length_limit "$MAX_LENGTH"); fi

mkdir -p "$OUT_DIR"/{paired,unpaired,reports,length_qc,logs}
declare -A seen=()
# Validate all filenames and protect existing outputs before processing any sample.
for sample in "${samples[@]}"; do
  [[ "$sample" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || { printf 'Invalid sample: %s\n' "$sample" >&2; exit 1; }
  [[ ! ${seen[$sample]+yes} ]] || { printf 'Duplicate sample: %s\n' "$sample" >&2; exit 1; }
  seen[$sample]=1
  for input in "$RAW_DIR/${sample}${R1_SUFFIX}" "$RAW_DIR/${sample}${R2_SUFFIX}"; do
    [[ -s "$input" && -r "$input" ]] || { printf 'Missing/empty/unreadable input: %s\n' "$input" >&2; exit 1; }
  done
  targets=(
    "$OUT_DIR/paired/${sample}_1.fq.gz" "$OUT_DIR/paired/${sample}_2.fq.gz"
    "$OUT_DIR/unpaired/${sample}_1.unpaired.fq.gz" "$OUT_DIR/unpaired/${sample}_2.unpaired.fq.gz"
    "$OUT_DIR/reports/${sample}.json" "$OUT_DIR/reports/${sample}.html"
    "$OUT_DIR/logs/${sample}.fastp.log" "$OUT_DIR/logs/${sample}.command.txt"
    "$OUT_DIR/logs/${sample}.stdout.log" "$OUT_DIR/length_qc/${sample}.json"
    "$OUT_DIR/length_qc/${sample}.lengths.tsv"
  )
  for target in "${targets[@]}"; do
    [[ ! -e "$target" ]] || { printf 'Output exists; choose a new OUT_DIR: %s\n' "$target" >&2; exit 1; }
  done
done

printf 'Mode=%s; samples=%s; pairs/sample=%s (0=all)\n' "$ADAPTER_MODE" "${#samples[@]}" "$READS_TO_PROCESS"
"$FASTP" --version
for sample in "${samples[@]}"; do
  r1="$RAW_DIR/${sample}${R1_SUFFIX}"
  r2="$RAW_DIR/${sample}${R2_SUFFIX}"
  printf '[%s] Checking first 1000 raw pairs...\n' "$sample"
  "$PYTHON" "$SCRIPT_DIR/qc_NR811.py" pairs "$r1" "$r2" --limit 1000 >/dev/null
  # Write synchronized paired reads for alignment. The two singleton outputs are disabled.
  cmd=("$FASTP"
    --in1 "$r1" --in2 "$r2"
    --out1 "$OUT_DIR/paired/${sample}_1.fq.gz"
    --out2 "$OUT_DIR/paired/${sample}_2.fq.gz"
    # --unpaired1 "$OUT_DIR/unpaired/${sample}_1.unpaired.fq.gz"
    # --unpaired2 "$OUT_DIR/unpaired/${sample}_2.unpaired.fq.gz"
    --json "$OUT_DIR/reports/${sample}.json"
    --html "$OUT_DIR/reports/${sample}.html"
    "${adapter_args[@]}"
    --overlap_len_require 18
    --overlap_diff_limit 2
    --overlap_diff_percent_limit 10
    --trim_poly_g --poly_g_min_len 10
    --qualified_quality_phred 20
    --unqualified_percent_limit 30
    --n_base_limit 1
    --length_required "$MIN_LENGTH"
    --overrepresentation_analysis --overrepresentation_sampling 20
    --thread "$THREADS" --compression 4 --dont_overwrite
    "${extra_args[@]}"
  )
  # Save a shell-escaped copy of the exact command for each library.
  printf '%q ' "${cmd[@]}" > "$OUT_DIR/logs/${sample}.command.txt"
  printf '\n' >> "$OUT_DIR/logs/${sample}.command.txt"
  printf '[%s] Running fastp...\n' "$sample"
  "${cmd[@]}" > "$OUT_DIR/logs/${sample}.stdout.log" 2> "$OUT_DIR/logs/${sample}.fastp.log"
  # Check the cleaned pairs and save per-sample length distributions.
  "$PYTHON" "$SCRIPT_DIR/qc_NR811.py" pairs \
    "$OUT_DIR/paired/${sample}_1.fq.gz" "$OUT_DIR/paired/${sample}_2.fq.gz" \
    --limit "$QC_PAIRS" --out-prefix "$OUT_DIR/length_qc/$sample"
done
# The alignment helper uses this summary to identify samples.
"$PYTHON" "$SCRIPT_DIR/qc_NR811.py" summarize "$OUT_DIR/reports" \
  --out "$OUT_DIR/fastp_summary.tsv" --samples "${samples[@]}"
printf 'Finished. Paired FASTQs: %s/paired; QC: %s/length_qc\n' "$OUT_DIR" "$OUT_DIR"
