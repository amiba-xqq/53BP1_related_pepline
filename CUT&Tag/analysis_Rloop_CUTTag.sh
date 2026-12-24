#!/usr/bin/env bash
# Plot two hg38 loci using CUT&Tag and RIP-seq coverage, DSB sites and genes.
SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)" || exit 1
# Resolve both the track files and their entries from the CUT&Tag directory.
cd -- "$SCRIPT_DIR" || exit 1
mkdir -p figure || exit 1

# Chromosome 17 uses the signal limits in tracks.ini.table.
hicPlotTADs --tracks tracks.ini.table --width 10 --height 8 --region chr17:82,289,639-82,294,639 -o figure/sample1.pdf
# Chromosome 2 uses a lower display range for both assays.
hicPlotTADs --tracks tracks.ini3.table --width 10 --height 8 --region chr2:74,504,983-74,509,983 -o figure/sample3.pdf
