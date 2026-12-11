#!/usr/bin/env bash

./downsample.sh

# conda activate star_fusion
./starfusion.py

./verify_genes_in_bed.py

./get_starfusion_recall.py

./plot_starfusion_perf.py

# conda activate polymerization
./chimeric2bedpe.py
