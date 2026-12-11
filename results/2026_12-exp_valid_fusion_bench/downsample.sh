#!/usr/bin/env bash

SEEDS=(1 2 3 4 5 6 7 8 9 10)
PROCESSES=4
DIR_DATA="../../data/2026_06-cancer_cell_line-fastq"
# GENOME_LIB_DIR="/data/jake/FusionAnnotator/genome_lib_dir"

cell_lines=(bt474 kpl4 mcf7 skbr3)
fractions=(0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9)

for cell_line in ${cell_lines[@]}; do
    mkdir -p $cell_line
    fq1="${DIR_DATA}/${cell_line}_1.fastq.gz"
    fq2="${DIR_DATA}/${cell_line}_2.fastq.gz"
    # all reads
    cp $fq1 "${cell_line}/f_1.0-seed_0-r_1.fastq.gz"
    cp $fq2 "${cell_line}/f_1.0-seed_0-r_2.fastq.gz"
    # downsampled reads
    for fraction in ${fractions[@]}; do
        for seed in ${SEEDS[@]}; do
            down_fq1="${cell_line}/f_${fraction}-seed_${seed}-r_1.fastq.gz"
            down_fq2="${cell_line}/f_${fraction}-seed_${seed}-r_2.fastq.gz"
            seqtk sample -s${seed} $fq1 ${fraction} | pigz -p ${PROCESSES} > $down_fq1
            seqtk sample -s${seed} $fq2 ${fraction} | pigz -p ${PROCESSES} > $down_fq2
        done
    done
done







# echo "# gathering and decompressing fastq files..."
# fastq1='../../data/2026_05-k562-ccle/SRR521460_1.fastq.gz'
# fastq2='../../data/2026_05-k562-ccle/SRR521460_2.fastq.gz'
# gunzip -k -c "${fastq1}" > k562_1.fastq
# gunzip -k -c "${fastq2}" > k562_2.fastq

# fractions=(0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9)
# echo "downsampling fastq files to fractions: ${fractions[@]}"
# for fraction in "${fractions[@]}"; do
#       echo "# downsampling fastq files to fraction ${fraction}..."
#       seqtk sample -s${SEED} k562_1.fastq ${fraction} > k562_1-${fraction}.fastq
#       seqtk sample -s${SEED} k562_2.fastq ${fraction} > k562_2-${fraction}.fastq
# done

# echo "# running STAR-Fusion on downsampled fastq files..."
# fractions=(0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9)
# for fraction in "${fractions[@]}"; do
#       echo "# running STAR-Fusion on downsampled fastq files at fraction ${fraction}..."
#       STAR-Fusion --genome_lib_dir $GENOME_LIB_DIR \
#                        --left_fq k562_1-${fraction}.fastq \
#                        --right_fq k562_2-${fraction}.fastq \
#                        --output_dir star_fusion_outdir-${fraction} \
#                        --CPU ${CPU}
# done
# echo "# run on full fastq files..."
# STAR-Fusion --genome_lib_dir $GENOME_LIB_DIR \
#                        --left_fq k562_1.fastq \
#                        --right_fq k562_2.fastq \
#                        --output_dir star_fusion_outdir-1.0 \
#                        --CPU ${CPU}