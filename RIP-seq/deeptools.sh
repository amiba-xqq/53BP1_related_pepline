#!/usr/bin/env bash
# Profile 53BP1 RIP-seq at R-loop-enriched DSBs and other DSBs separately.
# Center each 10 kb window on a DSB and cluster the three pooled IP tracks.
# Save the first matrix, sorted BED and plots before the second pass reuses their paths.
cd /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/bw_NR811/
computeMatrix reference-point -S siNC_noDSB.merged.bw siNC_DSB.merged.bw siDDX42_DSB.merged.bw \
-R /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/counts_in_DSB/R_analysis/Rloop_enriched.DSB.bed \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.gz \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.bed
plotProfile -m ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.gz \
-out ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel siNC_noDSB siNC_DSB siDDX42_DSB \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.gz  \
-out ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel siNC_noDSB siNC_DSB siDDX42_DSB \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB \
--kmeans 9 \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.2.bed

# Read the cluster label from column 13 of the clustered BED. Verify the labels
# for this run before reusing the original selection of cluster_9 from nine clusters.
cd ../deeptools/
awk '($1 !~ /^#/ ) && (($13 == "cluster_9")) {print}' merged_RIPseq_in_Rloop_enriched_DSB.2.bed > merged_RIPseq_in_Rloop_enriched_DSB.3.bed
# Compare two input controls and their corresponding IP tracks at the selected sites.
cd /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/bw_NR811/
computeMatrix reference-point -S siNC_DSB_input.bw siDDX42_DSB_input.bw siNC_DSB.merged.bw siDDX42_DSB.merged.bw \
-R ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.3.bed \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.gz \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.bed
plotProfile -m ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.gz \
-out ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel siNC_DSB_input siDDX42_DSB_input siNC_DSB_IP siDDX42_DSB_IP \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.gz  \
-out ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel siNC_DSB_input siDDX42_DSB_input siNC_DSB_IP siDDX42_DSB_IP \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB --yMin 0 --yMax 0.06 --zMax 0.06


# Cluster the other DSBs into two groups using the same three IP tracks.
# The second pass again reuses the main matrix, BED and PDF filenames.
cd /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/bw_NR811/
computeMatrix reference-point -S siNC_noDSB.merged.bw siNC_DSB.merged.bw siDDX42_DSB.merged.bw \
-R /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/counts_in_DSB/R_analysis/Other.DSB.bed \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/merged_RIPseq_in_other_DSB.gz \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_other_DSB.bed
plotProfile -m ../deeptools/merged_RIPseq_in_other_DSB.gz \
-out ../deeptools/merged_RIPseq_in_other_DSB.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel siNC_noDSB siNC_DSB siDDX42_DSB \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/merged_RIPseq_in_other_DSB.gz  \
-out ../deeptools/merged_RIPseq_in_other_DSB.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel siNC_noDSB siNC_DSB siDDX42_DSB \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB \
--kmeans 2 \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_other_DSB.2.bed

# Select cluster_2 from the clustered BED for the other DSBs.
cd ../deeptools/
awk '($1 !~ /^#/ ) && (($13 == "cluster_2")) {print}' merged_RIPseq_in_other_DSB.2.bed > merged_RIPseq_in_other_DSB.3.bed
# Keep the input and IP order and the signal limits consistent across both subsets.
cd /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/bw_NR811/
computeMatrix reference-point -S siNC_DSB_input.bw siDDX42_DSB_input.bw siNC_DSB.merged.bw siDDX42_DSB.merged.bw \
-R ../deeptools/merged_RIPseq_in_other_DSB.3.bed \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/merged_RIPseq_in_other_DSB.gz \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_other_DSB.bed
plotProfile -m ../deeptools/merged_RIPseq_in_other_DSB.gz \
-out ../deeptools/merged_RIPseq_in_other_DSB.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel siNC_DSB_input siDDX42_DSB_input siNC_DSB_IP siDDX42_DSB_IP \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/merged_RIPseq_in_other_DSB.gz  \
-out ../deeptools/merged_RIPseq_in_other_DSB.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel siNC_DSB_input siDDX42_DSB_input siNC_DSB_IP siDDX42_DSB_IP \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB --yMin 0 --yMax 0.06 --zMax 0.06
