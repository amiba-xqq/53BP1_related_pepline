#!/usr/bin/env bash
# Process paired-end R-loop CUT&Tag libraries and generate CPM bigWig tracks.
SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)" || exit 1
dir="$SCRIPT_DIR"
genome="$dir/../reference/hisat2_GRCh38/hisat2_GRCh38"

# Create separate directories for intermediate files and coverage tracks.
cd -- "$dir" || exit 1
mkdir -p cleandata bam bam_sort bw bam_rmdup peaks

# Assess raw read quality with FastQC and collect the reports with MultiQC.
cd -- "$dir/raw" || exit 1
mkdir -p fastq_results
ls *.gz | xargs fastqc -t 12 -o  ./fastq_results/
multiqc ./fastq_results/ -n multiqc_raw -o ./multiqcresults/

# Pair reads by filename order. Check that each row of config contains matching
# _1.fq.gz and _2.fq.gz files before running fastp. Avoid spaces in filenames.
cd -- "$dir/raw" || exit 1
ls *_1*  >1
ls *_2*  >2
paste 1 2 >config
cat config | while read id
do
   arr=($id)
    fq1=${arr[0]}
    fq2=${arr[1]}
    # Trim low-quality ends and poly-G/poly-X tails, then apply complexity and length filters.
    time fastp \
    --in1 $fq1 \
    --in2 $fq2 \
    --out1 ../cleandata/$(basename -s .fq.gz $fq1).fq.gz \
    --out2 ../cleandata/$(basename -s .fq.gz $fq2).fq.gz \
    --json ../cleandata/$(basename -s _1.fq.gz $fq1).json \
    --html ../cleandata/$(basename -s _1.fq.gz $fq1).html \
    --trim_poly_g --poly_g_min_len 6 \
    --trim_poly_x --poly_x_min_len 6 \
    --cut_front --cut_tail --cut_window_size 4 \
    --qualified_quality_phred 20 \
    --low_complexity_filter \
    --complexity_threshold 30 \
    --length_required 4 \
    --thread 4
done

# Inspect the cleaned reads and collect the trimming and quality reports.
cd -- "$dir/cleandata" || exit 1
mkdir -p trimmed
ls *.gz | xargs fastqc -t 18 -o ./trimmed
multiqc ./trimmed -n multi -o ./multiqcresults/
mv *.txt ./multiqcresults/
mv *.json ./multiqcresults/
mv *.html ./multiqcresults/

# Align each cleaned pair to GRCh38 with HISAT2 and stream SAM output into BAM.
# Give each sample its own pair of files for reads that fail concordant alignment.
ls *_1*  >1
ls *_2*  >2
paste 1 2 >config
cat config | while read id
do
    arr=($id)
    fq1=${arr[0]}
    fq2=${arr[1]}
    sample="${fq1%_1.fq.gz}"
    hisat2 -p 18 --dta-cufflinks --un-conc "../bam/$sample.unaligned.%.fq" \
        -x "$genome" -1 "$fq1" -2 "$fq2" | samtools view -Sb > "../bam/$sample.bam"
done

# Remove duplicate reads with Sambamba. Check the required input sort order first.
cd -- "$dir/bam" || exit 1
files_bam=*.bam
ls $files_bam | while read id
do
echo $id
sambamba markdup -r -t 18 $id "$dir"/bam_rmdup/$(basename -s .bam $id).rmdup.bam
done

# Sort the deduplicated BAM files by genomic coordinate.
cd -- "$dir/bam_rmdup" || exit 1
files=*.bam
ls $files | while read id
do
 samtools sort -@ 18 -O bam -o "$dir"/bam_sort/$(basename -s .bam $id)sorted.bam  ${id}
done

# Build an index for each sorted BAM to support regional access.
cd -- "$dir/bam_sort" || exit 1
ls *.bam | xargs  -i  samtools index {}
# Record mapping and pairing statistics for each library.
cd -- "$dir/bam_sort" || exit 1
file_bamsort=*bam
ls $file_bamsort | while read id
do
samtools flagstat $id > $(basename -s .bam $id).stat
done

# Generate counts-per-million (CPM) coverage for individual samples.
cd -- "$dir/bam_sort" || exit 1
sample=*.bam
ls $sample | while read id
do
echo $id
bamCoverage -p 18 --normalizeUsing CPM -b $id -o "$dir"/bw/$(basename -s .bam $id).bw
done


# Pool three replicates per condition at the BAM level and recompute CPM after merging.
cd -- "$dir/bam_sort" || exit 1
samtools merge -o DSB.merged.bam DSB_rep1.rmdupsorted.bam DSB_rep2.rmdupsorted.bam DSB_rep3.rmdupsorted.bam
samtools merge -o DSB_siDDX42.merged.bam DSB_siDDX42_rep1.rmdupsorted.bam DSB_siDDX42_rep2.rmdupsorted.bam DSB_siDDX42_rep3.rmdupsorted.bam
ls *.bam | xargs  -i  samtools index {}
file_bamsort=*merged.bam
ls $file_bamsort | while read id
do
samtools index $id
samtools flagstat $id > $(basename -s .bam $id).stat
bamCoverage -p 18 --normalizeUsing CPM -b $id -o ../bw/$(basename -s .bam $id).bw
done

# The RNase H condition has two replicates. Keep its merged track separate.
samtools merge -o DSB_siDDX42_RNaseH.merged.bam DSB_siDDX42_RNaseH_rep1.rmdupsorted.bam DSB_siDDX42_RNaseH_rep2.rmdupsorted.bam
samtools index DSB_siDDX42_RNaseH.merged.bam
samtools flagstat DSB_siDDX42_RNaseH.merged.bam > DSB_siDDX42_RNaseH.merged.stat
bamCoverage -p 18 --normalizeUsing CPM -b DSB_siDDX42_RNaseH.merged.bam -o ../bw/DSB_siDDX42_RNaseH.merged.bw
