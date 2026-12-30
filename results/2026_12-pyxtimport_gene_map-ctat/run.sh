#!/usr/bin/env bash

gtf=$GENOME_LIB_DIR/ref_annot.gtf
out=tx2gene.ctat.csv

pytximport create-map -i $gtf -o $out -ow