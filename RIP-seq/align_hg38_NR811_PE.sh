#!/usr/bin/env bash
# Use Bash 4.4+ on Linux. Place alignment_qc_NR811.py beside this script.
# Set FASTP_SUMMARY to the fastp_summary.tsv produced by fastp_NR811_PE.sh.
set -euo pipefail
trap 'printf "ERROR at line %s, sample=%s; see logs. Partial outputs are kept.\n" "$LINENO" "${sample:-setup}" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PROJECT="${PROJECT:-/mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610}"
CLEAN_DIR="${CLEAN_DIR:-$PROJECT/cleandata_fastp_NR811/paired}"
OUT_DIR="${OUT_DIR:-$PROJECT/bam_bowtie2_NR811}"
FASTP_SUMMARY="${FASTP_SUMMARY:-$SCRIPT_DIR/cleandata_fastp_NR811/fastp_summary.tsv}"
# Existing index: hg38.fa.1.bt2 ... hg38.fa.rev.2.bt2.
# Bowtie2 needs the shared prefix, including '.fa', not just the directory.
BT2_INDEX="${BT2_INDEX:-/home/DDR/genome/bowtie2_hg38/hg38.fa}"
# Required only if a complete Bowtie2 index does not exist. Use an uncompressed genomic FASTA.
HG38_FASTA="${HG38_FASTA:-}"
BOWTIE2="${BOWTIE2:-bowtie2}"
BOWTIE2_BUILD="${BOWTIE2_BUILD:-bowtie2-build}"
BOWTIE2_INSPECT="${BOWTIE2_INSPECT:-bowtie2-inspect}"
SAMTOOLS="${SAMTOOLS:-samtools}"
PYTHON="${PYTHON:-python3}"
ALIGN_THREADS="${ALIGN_THREADS:-18}"
SORT_THREADS="${SORT_THREADS:-2}"
SORT_MEM="${SORT_MEM:-1G}"
# 0 = all input; positive N = first N pairs in each selected sample.
LIMIT_PAIRS="${LIMIT_PAIRS:-0}"
MAX_HITS="${MAX_HITS:-20}"
MIN_INSERT="${MIN_INSERT:-18}"
MAX_INSERT="${MAX_INSERT:-500}"
R1_SUFFIX="${R1_SUFFIX:-_1.fq.gz}"
R2_SUFFIX="${R2_SUFFIX:-_2.fq.gz}"
QC_TOOL="$SCRIPT_DIR/alignment_qc_NR811.py"

for tool in "$BOWTIE2" "$BOWTIE2_INSPECT" "$SAMTOOLS" "$PYTHON"; do
  command -v "$tool" >/dev/null || { printf 'Missing executable: %s\n' "$tool" >&2; exit 1; }
done
[[ -s "$QC_TOOL" && -s "$FASTP_SUMMARY" ]] || { printf 'Missing QC helper / fastp summary.\n' >&2; exit 1; }
for name in ALIGN_THREADS SORT_THREADS LIMIT_PAIRS MAX_HITS MIN_INSERT MAX_INSERT; do
  value="${!name}"
  [[ "$value" =~ ^(0|[1-9][0-9]*)$ ]] || { printf 'Invalid %s=%s\n' "$name" "$value" >&2; exit 1; }
done
(( ALIGN_THREADS > 0 && SORT_THREADS > 0 && MAX_HITS >= 2 && MIN_INSERT >= 0 && MAX_INSERT >= MIN_INSERT )) || {
  printf 'Invalid threads, MAX_HITS (>=2), or insert limits.\n' >&2; exit 1;
}
[[ "$SORT_MEM" =~ ^[1-9][0-9]*[MG]$ ]] || { printf 'SORT_MEM example: 1G or 768M.\n' >&2; exit 1; }
# Select libraries from the trimming summary before checking input and output paths.
sample_text="$("$PYTHON" "$QC_TOOL" samples "$FASTP_SUMMARY" "$@")"
mapfile -t samples <<< "$sample_text"
[[ ! -e "$OUT_DIR/run_config.json" ]] || { printf 'Run already started here; choose a new OUT_DIR.\n' >&2; exit 1; }
for sample in "${samples[@]}"; do
  for input in "$CLEAN_DIR/${sample}${R1_SUFFIX}" "$CLEAN_DIR/${sample}${R2_SUFFIX}"; do
    [[ -s "$input" && -r "$input" ]] || { printf 'Missing/empty/unreadable FASTQ: %s\n' "$input" >&2; exit 1; }
  done
  for target in "$OUT_DIR/bam/$sample.all.sorted.bam" "$OUT_DIR/bam/$sample.primary_proper.sorted.bam" \
                "$OUT_DIR/logs/$sample.bowtie2.log" "$OUT_DIR/qc/$sample.alignment.json"; do
    [[ ! -e "$target" ]] || { printf 'Output exists: %s\n' "$target" >&2; exit 1; }
  done
done

# Accept an index only if all six parts use the same Bowtie2 index format.
complete_index() {
  local ext part complete
  for ext in bt2 bt2l; do
    complete=1
    for part in 1 2 3 4 rev.1 rev.2; do
      [[ -s "$BT2_INDEX.$part.$ext" ]] || complete=0
    done
    if (( complete )); then return 0; fi
  done
  return 1
}
# Reject missing reference settings before creating a run marker.
if ! complete_index; then
  [[ -n "$HG38_FASTA" && -s "$HG38_FASTA" ]] || {
    printf 'No complete Bowtie2 index. Set HG38_FASTA to an existing hg38 genomic FASTA, or BT2_INDEX to a complete index prefix. HISAT2 .ht2 files cannot be used.\n' >&2; exit 1;
  }
fi

# Record tool versions and alignment settings before processing any reads.
mkdir -p "$OUT_DIR"/{bam,qc,logs,tmp}
"$BOWTIE2" --version > "$OUT_DIR/bowtie2.version.txt"
"$SAMTOOLS" --version > "$OUT_DIR/samtools.version.txt"
"$PYTHON" "$QC_TOOL" versions "$OUT_DIR/bowtie2.version.txt" "$OUT_DIR/samtools.version.txt"
"$PYTHON" - "$OUT_DIR/run_config.json" "$BT2_INDEX" "$CLEAN_DIR" "$FASTP_SUMMARY" \
  "$LIMIT_PAIRS" "$MAX_HITS" "$MIN_INSERT" "$MAX_INSERT" "${samples[@]}" <<'PY'
import json, sys
path, index, clean, summary, limit, hits, low, high, *samples = sys.argv[1:]
with open(path, 'x', encoding='utf-8') as out:
    json.dump(dict(index=index, clean_dir=clean, fastp_summary=summary,
                   limit_pairs=int(limit), max_hits=int(hits), min_insert=int(low),
                   max_insert=int(high), samples=samples,
                   scoring='end-to-end; mismatch=6; minimum=-6; gap_open/extend=100/100'), out, indent=2)
    out.write('\n')
PY

if ! complete_index; then
  # A partial index may be from a failed build. Never overwrite it silently.
  for ext in bt2 bt2l; do
    for part in 1 2 3 4 rev.1 rev.2; do
      [[ ! -e "$BT2_INDEX.$part.$ext" ]] || { printf 'Partial index; choose a new BT2_INDEX: %s\n' "$BT2_INDEX" >&2; exit 1; }
    done
  done
  [[ -n "$HG38_FASTA" && -s "$HG38_FASTA" ]] || {
    printf 'No complete Bowtie2 index. Set HG38_FASTA to an existing hg38 genomic FASTA, or BT2_INDEX to a complete index prefix. HISAT2 .ht2 files cannot be used.\n' >&2; exit 1;
  }
  [[ "$HG38_FASTA" != *.gz ]] || { printf 'Please decompress HG38_FASTA first.\n' >&2; exit 1; }
  command -v "$BOWTIE2_BUILD" >/dev/null || { printf 'Missing bowtie2-build.\n' >&2; exit 1; }
  mkdir -p "$(dirname -- "$BT2_INDEX")"
  "$PYTHON" "$QC_TOOL" fasta "$HG38_FASTA" > "$OUT_DIR/reference_fasta.json"
  printf 'Building Bowtie2 index from %s\n' "$HG38_FASTA"
  "$BOWTIE2_BUILD" --threads "$ALIGN_THREADS" "$HG38_FASTA" "$BT2_INDEX" \
    > "$OUT_DIR/logs/index_build.stdout.log" 2> "$OUT_DIR/logs/index_build.stderr.log"
  complete_index || { printf 'Index build incomplete.\n' >&2; exit 1; }
fi
"$BOWTIE2_INSPECT" --summary "$BT2_INDEX" > "$OUT_DIR/index.summary.txt"
"$PYTHON" "$QC_TOOL" reference "$OUT_DIR/index.summary.txt" > "$OUT_DIR/reference_check.json"

limit_args=()
if (( LIMIT_PAIRS > 0 )); then limit_args=(-u "$LIMIT_PAIRS"); fi
for sample in "${samples[@]}"; do
  r1="$CLEAN_DIR/${sample}${R1_SUFFIX}"
  r2="$CLEAN_DIR/${sample}${R2_SUFFIX}"
  all_bam="$OUT_DIR/bam/$sample.all.sorted.bam"
  proper_bam="$OUT_DIR/bam/$sample.primary_proper.sorted.bam"
  printf '[%s] Checking first 1000 input pairs...\n' "$sample"
  "$PYTHON" "$QC_TOOL" fastq "$r1" "$r2" > "$OUT_DIR/qc/$sample.input_check.json"
  # Use end-to-end alignment with a fixed score threshold and high gap penalties.
  # Allow dovetailing mates and report up to MAX_HITS alignments.
  cmd=("$BOWTIE2"
    --very-sensitive --end-to-end
    -N 1 -L 15 -i S,1,0.50
    --mp 6,6 --np 6 --score-min L,-6,0
    --rdg 100,100 --rfg 100,100
    --fr --dovetail -I "$MIN_INSERT" -X "$MAX_INSERT"
    --no-discordant
    -k "$MAX_HITS" --seed 42
    -p "$ALIGN_THREADS" -x "$BT2_INDEX"
    --rg-id "$sample" --rg "SM:$sample" --rg LB:NR811 --rg PL:ILLUMINA
    "${limit_args[@]}" -1 "$r1" -2 "$r2"
  )
  # Mixed/single-mate rescue and unmapped SAM records are retained for diagnosis.
  # No --local, --no-mixed, --no-unal, strand exclusion, duplicate removal or MAPQ filter.
  # The downstream replicate merges use the all.sorted.bam files from this step.
  printf '%q ' "${cmd[@]}" > "$OUT_DIR/logs/$sample.command.txt"
  printf '\n' >> "$OUT_DIR/logs/$sample.command.txt"
  printf '[%s] Aligning and sorting...\n' "$sample"
  "${cmd[@]}" 2> "$OUT_DIR/logs/$sample.bowtie2.log" | \
    "$SAMTOOLS" sort -@ "$SORT_THREADS" -m "$SORT_MEM" \
      -T "$OUT_DIR/tmp/$sample" -o "$all_bam" - \
      2> "$OUT_DIR/logs/$sample.sort.log"
  "$SAMTOOLS" quickcheck -v "$all_bam"
  "$SAMTOOLS" index -@ "$SORT_THREADS" "$all_bam"
  "$SAMTOOLS" flagstat -@ "$SORT_THREADS" -O json "$all_bam" > "$OUT_DIR/qc/$sample.flagstat.json"
  # Primary proper pairs only; keep MAPQ=0 ties. Both mates are preserved.
  # Require the proper-pair flag and exclude unmapped, secondary and supplementary records.
  "$SAMTOOLS" view -@ "$SORT_THREADS" -b -f 2 -F 2308 -o "$proper_bam" "$all_bam"
  "$SAMTOOLS" quickcheck -v "$proper_bam"
  "$SAMTOOLS" index -@ "$SORT_THREADS" "$proper_bam"
  "$SAMTOOLS" idxstats "$proper_bam" > "$OUT_DIR/qc/$sample.primary_proper.idxstats.tsv"
  "$PYTHON" "$QC_TOOL" sample "$FASTP_SUMMARY" "$sample" "$LIMIT_PAIRS" \
    "$OUT_DIR/qc/$sample.flagstat.json" "$OUT_DIR/logs/$sample.bowtie2.log" \
    "$OUT_DIR/qc/$sample.alignment.json"
done
# Combine the per-sample QC results into a single tab-separated report.
"$PYTHON" "$QC_TOOL" aggregate "$OUT_DIR/qc" "$OUT_DIR/alignment_summary.tsv" "${samples[@]}"
printf 'Finished. Main summary: %s/alignment_summary.tsv\n' "$OUT_DIR"
