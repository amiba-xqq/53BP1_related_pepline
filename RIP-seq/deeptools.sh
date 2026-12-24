#!/usr/bin/env bash
# Profile 53BP1 RIP-seq at R-loop-enriched DSBs and other DSBs separately.
SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)" || exit 1
cd -- "$SCRIPT_DIR/bw_NR811" || exit 1
mkdir -p ../deeptools || exit 1

# Center each 10 kb window on a DSB and cluster the three pooled IP tracks.
# Use separate filenames for IP clustering and the subsequent input/IP comparison.
computeMatrix reference-point -S siNC_noDSB.merged.bw siNC_DSB.merged.bw siDDX42_DSB.merged.bw \
-R "../../CUT&Tag/Rloop_enriched.DSB.bed" \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.ip.gz \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.ip.bed
plotProfile -m ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.ip.gz \
-out ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.ip.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel siNC_noDSB siNC_DSB siDDX42_DSB \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.ip.gz  \
-out ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.ip.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel siNC_noDSB siNC_DSB siDDX42_DSB \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB \
--kmeans 9 \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.ip.clusters.bed

# Read the cluster label from column 13 of the clustered BED. Verify the labels
# for this run before reusing the original selection of cluster_9 from nine clusters.
awk '($1 !~ /^#/ ) && (($13 == "cluster_9")) {print}' ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.ip.clusters.bed > ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.selected.bed
# Compare two input controls and their corresponding IP tracks at the selected sites.
computeMatrix reference-point -S siNC_DSB_input.bw siDDX42_DSB_input.bw siNC_DSB.merged.bw siDDX42_DSB.merged.bw \
-R ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.selected.bed \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.input_vs_ip.gz \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.input_vs_ip.bed
plotProfile -m ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.input_vs_ip.gz \
-out ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.input_vs_ip.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel siNC_DSB_input siDDX42_DSB_input siNC_DSB_IP siDDX42_DSB_IP \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.input_vs_ip.gz  \
-out ../deeptools/merged_RIPseq_in_Rloop_enriched_DSB.input_vs_ip.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel siNC_DSB_input siDDX42_DSB_input siNC_DSB_IP siDDX42_DSB_IP \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB --yMin 0 --yMax 0.06 --zMax 0.06


# Cluster the other DSBs into two groups using the same three IP tracks.
computeMatrix reference-point -S siNC_noDSB.merged.bw siNC_DSB.merged.bw siDDX42_DSB.merged.bw \
-R "../../CUT&Tag/Other.DSB.bed" \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/merged_RIPseq_in_other_DSB.ip.gz \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_other_DSB.ip.bed
plotProfile -m ../deeptools/merged_RIPseq_in_other_DSB.ip.gz \
-out ../deeptools/merged_RIPseq_in_other_DSB.ip.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel siNC_noDSB siNC_DSB siDDX42_DSB \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/merged_RIPseq_in_other_DSB.ip.gz  \
-out ../deeptools/merged_RIPseq_in_other_DSB.ip.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel siNC_noDSB siNC_DSB siDDX42_DSB \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB \
--kmeans 2 \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_other_DSB.ip.clusters.bed

# Select cluster_2 from the clustered BED for the other DSBs.
awk '($1 !~ /^#/ ) && (($13 == "cluster_2")) {print}' ../deeptools/merged_RIPseq_in_other_DSB.ip.clusters.bed > ../deeptools/merged_RIPseq_in_other_DSB.selected.bed
# Keep the input and IP order and the signal limits consistent across both subsets.
computeMatrix reference-point -S siNC_DSB_input.bw siDDX42_DSB_input.bw siNC_DSB.merged.bw siDDX42_DSB.merged.bw \
-R ../deeptools/merged_RIPseq_in_other_DSB.selected.bed \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/merged_RIPseq_in_other_DSB.input_vs_ip.gz \
--outFileSortedRegions ../deeptools/merged_RIPseq_in_other_DSB.input_vs_ip.bed
plotProfile -m ../deeptools/merged_RIPseq_in_other_DSB.input_vs_ip.gz \
-out ../deeptools/merged_RIPseq_in_other_DSB.input_vs_ip.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel siNC_DSB_input siDDX42_DSB_input siNC_DSB_IP siDDX42_DSB_IP \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/merged_RIPseq_in_other_DSB.input_vs_ip.gz  \
-out ../deeptools/merged_RIPseq_in_other_DSB.input_vs_ip.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel siNC_DSB_input siDDX42_DSB_input siNC_DSB_IP siDDX42_DSB_IP \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB --yMin 0 --yMax 0.06 --zMax 0.06
