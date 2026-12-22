#!/usr/bin/env bash
CPUS=30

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

mkdir -p chimeric_beds_sort && ./sort_bed chimeric_beds_cln chimeric_beds_sort $CPUS

./alloc_shards.py

# conda activate polymerization
bed_dirs=(bt474-breast-tumor-rna-bed kpl4-breast-tumor-rna-bed mcf7-breast-tumor-rna-bed skbr3-breast-tumor-rna-bed)
for d in ${bed_dirs[@]}; do
    d_out="${d%bed}index"
    echo $d_out
    giggle index -f -s -i "${d}/*.bed.gz" -o $d_out
done

# conda activate polymerization
./run_g2f.py

# conda activate polymerization
./get_sample_fusions.py

./get_poly_recall.py

./compare_recall-starfusion_poly.py
