#!/usr/bin/env python3
import argparse
import os
import pandas as pd
# $GENOME_LIB_DIR/ref_annot.gtf.gene_spans
parser=argparse.ArgumentParser()
parser.add_argument("--genome_lib_dir", default="/data/jake/FusionAnnotator/genome_lib_dir")
parser.add_argument("--output", default="ctat-grch37-genes.bed")
args = parser.parse_args()

FILE_GENE_REGIONS="ref_annot.gtf.gene_spans"

def main():
	df = pd.read_csv(os.path.join(args.genome_lib_dir,FILE_GENE_REGIONS),sep="\t", header=None)
	df.columns = ['gene_id', 'chromosome', 'start', 'end', 'strand', 'gene_name', 'molecule']
	df['chromosome'] = df['chromosome'].str.replace('chr', '')
	order = ['chromosome', 'start', 'end', 'strand', 'gene_name', 'gene_id', 'molecule']
	df = df[order]
	# lexicographic chromosome, numeric start and end
	df = df.sort_values(['chromosome', 'start', 'end']).reset_index(drop=True)
	df.to_csv(args.output,sep="\t")

if __name__=="__main__":
    main()