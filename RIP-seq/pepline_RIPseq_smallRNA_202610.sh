#!/usr/bin/env bash
# Keep the driver, trimming and alignment scripts and QC modules together.
SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)" || exit 1
cd -- "$SCRIPT_DIR" || exit 1
mkdir -p bw_NR811 || exit 1

# Collect raw-read QC reports before trimming.
cd raw || exit 1
mkdir -p fastq_results
ls *.gz | xargs fastqc -t 12 -o ./fastq_results/
multiqc ./fastq_results/ -n multiqc_raw -o ./multiqcresults/

# Scope each output directory to its own stage.
cd -- "$SCRIPT_DIR" || exit 1
PROJECT=. RAW_DIR=./raw OUT_DIR=./cleandata_fastp_NR811 THREADS=8 \
    nohup bash ./fastp_NR811_PE.sh || exit 1

# Align all pairs and read the summary from the same folder as the cleaned reads.
PROJECT=. CLEAN_DIR=./cleandata_fastp_NR811/paired \
    FASTP_SUMMARY=./cleandata_fastp_NR811/fastp_summary.tsv \
    OUT_DIR=./bam_bowtie2_NR811 LIMIT_PAIRS=0 \
    nohup bash ./align_hg38_NR811_PE.sh || exit 1

# Keep the primary proper pair tracks separate from the full-library tracks.
cd bam_bowtie2_NR811/bam || exit 1
ls *.bam | xargs  -i  samtools index {};
file_bamsort3=*bam
ls $file_bamsort3 | while read id
do
    samtools flagstat $id > $(basename -s .bam $id).stat
    track="${id%.bam}"
    track="${track%.all.sorted}"
    bamCoverage -p 15 --normalizeUsing CPM -b "$id" -o "../../bw_NR811/$track.bw"
done

# Pool the two IP replicates for each DSB condition using all.sorted.bam.
# The no-DSB pool used by deeptools.sh is a separate input.
samtools merge -o siDDX42_DSB.merged.bam siDDX42_DSB_rep1.all.sorted.bam siDDX42_DSB_rep2.all.sorted.bam
samtools merge -o siNC_DSB.merged.bam siNC_DSB_rep1.all.sorted.bam siNC_DSB_rep2.all.sorted.bam
# Use the same .merged.bw suffix as both plotting workflows.
ls *.merged.bam | xargs  -i  samtools index {};
file_bamsort3=*.merged.bam
ls $file_bamsort3 | while read id
do
    samtools flagstat $id > $(basename -s .bam $id).stat
    bamCoverage -p 15 --normalizeUsing CPM -b "$id" -o "../../bw_NR811/${id%.bam}.bw"
done
