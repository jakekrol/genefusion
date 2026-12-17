#!/usr/bin/env bash

# expensive
./downsample.sh

# conda activate star_fusion
# expensive
./starfusion.py

# conda activate salmon_pcawg
# expensive
./expression.py

./verify_genes_in_bed.py

./get_starfusion_recall.py

./plot_starfusion_perf.py

# conda activate polymerization
./chimeric2bedpe.py
