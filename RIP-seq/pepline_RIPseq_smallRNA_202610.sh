#!/usr/bin/env bash
# Process 53BP1 small-RNA RIP-seq libraries. Run from a project with both helper
# scripts and their Python QC modules. Create bw_NR811/ before exporting coverage.
dir=/mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610
# This legacy HISAT2 variable is unused. The alignment script reads BT2_INDEX.
genome=/home/DDR/genome/hisat2_GRCh38/hisat2_GRCh38
cd ${dir}/
mkdir cleandata bam bam_sort bw peaks

# Collect raw-read QC reports before trimming.
cd  ${dir}/raw/
mkdir fastq_results;
ls *.gz | xargs fastqc -t 12 -o  ./fastq_results/;
multiqc ./fastq_results/ -n multiqc_raw -o ./multiqcresults/;

# Trim the paired reads. Export any custom settings before invoking the child scripts.
# Standalone shell assignments below do not automatically export new variables.
cd /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/
RAW_DIR=/mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/raw \
OUT_DIR=/mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/cleandata_fastp_NR811 \
THREADS=8
nohup bash fastp_NR811_PE.sh

# Align the cleaned libraries to hg38 with Bowtie2. Zero uses all pairs.
LIMIT_PAIRS=0
nohup bash align_hg38_NR811_PE.sh

# Index the BAM files and report alignment statistics. This loop covers both BAM types.
# Only the .all.sorted.bam suffix is stripped when deriving bigWig names.
cd /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/bam_bowtie2_NR811/bam/
dir=/mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610
ls *.bam | xargs  -i  samtools index {};
file_bamsort3=*bam
ls $file_bamsort3 | while read id
do
	samtools flagstat $id > $(basename -s .bam $id).stat
	bamCoverage -p 15 --normalizeUsing CPM -b $id -o ${dir}/bw_NR811/$(basename -s .all.sorted.bam $id).bw
done

# Pool the two IP replicates for each DSB condition using all.sorted.bam.
# The no-DSB pool used by deeptools.sh is a separate input.
cd /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/bam_bowtie2_NR811/bam/
samtools merge -o siDDX42_DSB.merged.bam siDDX42_DSB_rep1.all.sorted.bam siDDX42_DSB_rep2.all.sorted.bam
samtools merge -o siNC_DSB.merged.bam siNC_DSB_rep1.all.sorted.bam siNC_DSB_rep2.all.sorted.bam
# The output suffix here is .merged.bam.bw. Match the .merged.bw names in the plots.
ls *.merged.bam | xargs  -i  samtools index {};
file_bamsort3=*.merged.bam
ls $file_bamsort3 | while read id
do
	samtools flagstat $id > $(basename -s .bam $id).stat
	bamCoverage -p 15 --normalizeUsing CPM -b $id -o /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/bw_NR811/$(basename -s .all.sorted.bam $id).bw
done
