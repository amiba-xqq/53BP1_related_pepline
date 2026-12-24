# R-loop CUT&Tag and 53BP1 RIP-seq

Analysis code for *An RNA metabolic switch controls DNA repair pathway choice via R-loop–to–ssRNA conversion*.

This repository contains the scripts, hg38 double-strand break (DSB) coordinates and track configurations used to compare R-loop CUT&Tag and 53BP1 RIP-seq signal around DSBs. The two assays share the same sets of sites. Each workflow produces coverage tracks in counts per million (CPM), followed by profiles and heatmaps. Two locus plots show both assays alongside DSBs and genes.

**Where to start** — With paired-end FASTQs, start with the processing scripts for each assay. With existing bigWig tracks, go directly to [DSB profiles or locus plots](#dsb-profiles-and-locus-plots). Paths are relative to the scripts, so the repository can be moved as a unit. Review the [setup](#setup) before running them.

## File guide

### R-loop CUT&Tag and shared genomic intervals

| File | Purpose |
| --- | --- |
| [pepline_Rloop_CUTTag.sh](CUT%26Tag/pepline_Rloop_CUTTag.sh) | Runs raw and trimmed read QC, fastp filtering, HISAT2 alignment, duplicate removal, sorting and indexing. Generates per-library and pooled CPM bigWigs. |
| [DSB_DIvA_pOHT_hg38.bed](CUT%26Tag/DSB_DIvA_pOHT_hg38.bed) | Lists the 80 six-base DSB intervals used to mark break positions in the locus plots. |
| [Rloop_enriched.DSB.bed](CUT%26Tag/Rloop_enriched.DSB.bed) | Defines the 60 R-loop-enriched sites for both deepTools workflows. |
| [Other.DSB.bed](CUT%26Tag/Other.DSB.bed) | Defines the remaining 20 sites for comparison in both assays. |
| [deeptools.sh](CUT%26Tag/deeptools.sh) | Compares IgG, DSB, DSB with siDDX42, and DSB with siDDX42 and RNase H. Writes a matrix, sorted regions, profile and heatmap for each site set. |
| [analysis_Rloop_CUTTag.sh](CUT%26Tag/analysis_Rloop_CUTTag.sh) | Calls `hicPlotTADs` to create `sample1.pdf` on chromosome 17 and `sample3.pdf` on chromosome 2. |
| [tracks.ini.table](CUT%26Tag/tracks.ini.table) | Configures the chromosome 17 panel. The CUT&Tag and RIP-seq display ranges are 0–3 and 0–2, respectively. |
| [tracks.ini3.table](CUT%26Tag/tracks.ini3.table) | Configures the chromosome 2 panel. The corresponding ranges are 0–2 and 0–0.35. |

All three BED files have three columns (chromosome, start, end). The two sets of 2,006 bp intervals extend the original sites by 1,000 bp on each side. Their midpoints partition the 80 sites without overlap between groups. The group assignments are supplied as inputs. This repository does not derive them from the reads.

### 53BP1 RIP-seq

| File | Purpose |
| --- | --- |
| [pepline_RIPseq_smallRNA_202610.sh](RIP-seq/pepline_RIPseq_smallRNA_202610.sh) | Runs raw read QC, calls the trimming and alignment scripts, computes mapping statistics and CPM coverage, and pools two IP replicates for each of the siNC and siDDX42 DSB conditions. |
| [fastp_NR811_PE.sh](RIP-seq/fastp_NR811_PE.sh) | Trims paired NR811 libraries using explicit adapters and an 18 nt minimum length by default. Writes paired FASTQs, reports, logs and `fastp_summary.tsv`. |
| [qc_NR811.py](RIP-seq/qc_NR811.py) | Checks mate identifiers, measures sampled read lengths, screens for residual adapter prefixes and combines fastp JSON reports into the sample table. |
| [align_hg38_NR811_PE.sh](RIP-seq/align_hg38_NR811_PE.sh) | Aligns cleaned pairs to hg38 with Bowtie2. Writes sorted and indexed BAMs for all records and for primary proper pairs, together with logs and QC reports. |
| [alignment_qc_NR811.py](RIP-seq/alignment_qc_NR811.py) | Checks sample counts, tool versions, reference contig lengths and the first 1,000 cleaned pairs. Compares Bowtie2 summaries with SAMtools primary record counts and writes `alignment_summary.tsv`. |
| [deeptools.sh](RIP-seq/deeptools.sh) | Clusters the pooled IP tracks for each DSB set, selects regions by cluster label and compares input and IP signal at those regions. |

## Setup

Use Linux with Bash 4.4+ and standard GNU command-line utilities. Quote paths containing the ampersand in `'CUT&Tag'`.

| Stage | Software and inputs |
| --- | --- |
| Read processing | FastQC, MultiQC, fastp and paired reads named `<sample>_1.fq.gz` and `<sample>_2.fq.gz` in each project's `raw/` directory |
| CUT&Tag alignment | HISAT2 with a GRCh38 index, SAMtools and Sambamba |
| RIP-seq alignment and QC | Python 3.8+ (standard library), Bowtie2 2.5.4+ including `bowtie2-inspect`, SAMtools 1.15+ and an hg38 Bowtie2 index. Building an index also requires `bowtie2-build` and an uncompressed genomic FASTA. |
| Coverage and plots | deepTools (`bamCoverage`, `computeMatrix`, `plotProfile`, `plotHeatmap`), `hicPlotTADs` and a matching gene annotation. The track files use `Homo_sapiens.GRCh38.112.gtf`. |

Raw reads, reference files, indexes and generated results are external inputs or outputs. Use consistent chromosome names across the BED, bigWig and annotation files. The supplied BED files use the `chr` prefix.

### Directory layout

Place the inputs below in the checkout or link them there. The scripts locate their own directories at startup. Run the examples from the repository root. From another directory, adjust only the path to each script.

```text
53BP1_related_pepline/
├── reference/
│   ├── hisat2_GRCh38/hisat2_GRCh38.*   # HISAT2 index components
│   ├── bowtie2_hg38/hg38.fa.*          # Bowtie2 index components
│   └── Homo_sapiens.GRCh38.112.gtf     # Gene track for the locus plots
├── CUT&Tag/
│   ├── raw/                            # Paired CUT&Tag FASTQs
│   ├── bw/                             # CUT&Tag bigWigs
│   └── *.bed                           # Three supplied files shared by the assays
└── RIP-seq/
    ├── raw/                            # Paired RIP-seq FASTQs
    └── bw_NR811/                       # RIP-seq bigWigs, including the no-DSB IP pool
```

The drivers create their output directories. Use fresh directories for a new analysis. If you already have bigWigs, place them in the two coverage directories and skip the read processing steps.

## From paired reads to coverage

```bash
bash 'CUT&Tag/pepline_Rloop_CUTTag.sh'
bash RIP-seq/pepline_RIPseq_smallRNA_202610.sh
```

**CUT&Tag.** Check that the sorted mate lists match and that sample names contain no spaces. The HISAT2 index prefix is `reference/hisat2_GRCh38/hisat2_GRCh38`. The existing `--un-conc` option writes separate mate files under `CUT&Tag/bam/` using `<sample>.unaligned.%.fq`. Check the input sort order required by your version of Sambamba. The study workflow removes duplicates before its explicit sorting step. It pools three DSB replicates, three siDDX42 DSB replicates and two RNase H replicates, then calculates coverage from the merged BAMs.

**RIP-seq.** Keep the two Python helpers beside the shell scripts. The driver runs trimming and alignment in sequence. To run just those stages independently, use the commands below in a fresh project. Both stages default to `RIP-seq/`. They share `cleandata_fastp_NR811/paired/` and `cleandata_fastp_NR811/fastp_summary.tsv`.

```bash
bash RIP-seq/fastp_NR811_PE.sh
bash RIP-seq/align_hg38_NR811_PE.sh
```

Both scripts accept sample names as positional arguments. The trimming script lists ten default libraries. Set `READS_TO_PROCESS` for a trimming subset or `LIMIT_PAIRS` for an alignment subset. Zero processes all pairs. When running these two stages independently, set `PROJECT` on both commands for an alternate data directory and `BT2_INDEX` on the second for a different index prefix. Relative overrides use the caller's working directory.

The driver pools `*.all.sorted.bam` files. The following names are relative to `RIP-seq/bw_NR811/`.

| Source BAM | Coverage file |
| --- | --- |
| `<sample>.all.sorted.bam` | `<sample>.bw` |
| `<sample>.primary_proper.sorted.bam` | `<sample>.primary_proper.sorted.bw` |
| `<condition>.merged.bam` | `<condition>.merged.bw` |

**Additional input for RIP-seq clustering.** Supply `RIP-seq/bw_NR811/siNC_noDSB.merged.bw` separately. The study driver pools only the siNC and siDDX42 DSB conditions. If reusing older tracks, rename the pooled files to `siNC_DSB.merged.bw` and `siDDX42_DSB.merged.bw` before plotting.

## DSB profiles and locus plots

```bash
bash 'CUT&Tag/deeptools.sh'
bash RIP-seq/deeptools.sh
bash 'CUT&Tag/analysis_Rloop_CUTTag.sh'
```

Both deepTools scripts read the group BED files from `CUT&Tag/` and write to `deeptools/` under their respective assay directories. They measure 5 kb on each side of each interval midpoint, treat missing values as zero and skip all-zero regions. Fewer sites may appear in a plot than in its input BED.

For RIP-seq, the first pass clusters the `siNC_noDSB`, `siNC_DSB` and `siDDX42_DSB` IP tracks. The study scripts select `cluster_9` of nine clusters for R-loop-enriched DSBs and `cluster_2` of two clusters for the other DSBs. Check column 13 of each `*.ip.clusters.bed` file when interpreting the assignments. The selected rows form the `*.selected.bed` inputs for the second pass, which compares siNC and siDDX42 input and IP tracks. The two passes use distinct `.ip` and `.input_vs_ip` stems for their matrices, sorted regions, profiles and heatmaps.

The locus plotting script reads the two track configurations directly from `CUT&Tag/` and writes `figure/sample1.pdf` and `figure/sample3.pdf` under that directory. The panels span `chr17:82,289,639-82,294,639` and `chr2:74,504,983-74,509,983`. Each shows three CUT&Tag tracks, two RIP-seq IP tracks, two input tracks, DSB positions and genes. Compare the axis ranges before interpreting signal heights across panels.
