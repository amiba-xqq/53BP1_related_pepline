#!/usr/bin/env bash
# Compare R-loop CUT&Tag signal at R-loop-enriched DSBs and other DSBs.
# Use the IgG track and three pooled conditions in the same order in each plot.
# Measure 5 kb on each side of the BED midpoint. Treat missing values as zero
# and omit regions with zero signal across the matrix.
cd /mnt/NC/CYL/Rloop_CUTTag_202611/bw/
computeMatrix reference-point -S IgG.rmdupsorted.bw DSB.merged.bw DSB_siDDX42.merged.bw DSB_siDDX42_RNaseH.merged.bw \
-R /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/counts_in_DSB/R_analysis/Rloop_enriched.DSB.bed \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/Rloop_CUTTag_in_Rloop_enriched_DSB.gz \
--outFileSortedRegions ../deeptools/Rloop_CUTTag_in_Rloop_enriched_DSB.bed
# The profile summarizes each track. The heatmap shows individual regions.
plotProfile -m ../deeptools/Rloop_CUTTag_in_Rloop_enriched_DSB.gz \
-out ../deeptools/Rloop_CUTTag_in_Rloop_enriched_DSB.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel IgG DSB DSB_siDDX42 RNaseH \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/Rloop_CUTTag_in_Rloop_enriched_DSB.gz  \
-out ../deeptools/Rloop_CUTTag_in_Rloop_enriched_DSB.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel IgG DSB DSB_siDDX42 RNaseH \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB --yMin 0 --yMax 1.5 --zMax 1.5

# Repeat with the other DSBs, keeping the sample order and color scale fixed.
cd /mnt/NC/CYL/Rloop_CUTTag_202611/bw/
computeMatrix reference-point -S IgG.rmdupsorted.bw DSB.merged.bw DSB_siDDX42.merged.bw DSB_siDDX42_RNaseH.merged.bw \
-R /mnt/NC/CYL/RIPseq_53BP1_smallRNA_202610/counts_in_DSB/R_analysis/Other.DSB.bed \
-p 16 -a 5000 -b 5000 --referencePoint center --skipZeros --missingDataAsZero --averageTypeBins mean \
-o ../deeptools/Rloop_CUTTag_in_other_DSB.gz \
--outFileSortedRegions ../deeptools/Rloop_CUTTag_in_other_DSB.bed
plotProfile -m ../deeptools/Rloop_CUTTag_in_other_DSB.gz \
-out ../deeptools/Rloop_CUTTag_in_other_DSB.Profile.pdf \
--plotFileFormat pdf --perGroup --dpi 720  --samplesLabel IgG DSB DSB_siDDX42 RNaseH \
--plotHeight 6 --plotWidth 8  --refPointLabel DSB --yAxisLabel CPM
plotHeatmap -m ../deeptools/Rloop_CUTTag_in_other_DSB.gz  \
-out ../deeptools/Rloop_CUTTag_in_other_DSB.Heatmap.pdf \
--plotFileFormat pdf  --dpi 720 --colorMap RdBu_r --samplesLabel IgG DSB DSB_siDDX42 RNaseH \
--heatmapHeight 15 --heatmapWidth 4 --refPointLabel DSB  --yMin 0 --yMax 1.5 --zMax 1.5
