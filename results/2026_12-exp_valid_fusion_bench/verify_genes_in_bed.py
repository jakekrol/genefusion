#!/usr/bin/env python3

import argparse
import pandas as pd

parser=argparse.ArgumentParser()
parser.add_argument("--bed", default="../2026_09-living_bed/grch37.genes.sort.bed")
parser.add_argument("--validation_fusions",default="fusions.tsv")
parser.add_argument("--genes_ignore", default="genes_ignore.txt")
parser.add_argument("--fusions_ignore", default="fusions_ignore.txt")
args = parser.parse_args()

def main():
    df_bed = pd.read_csv(args.bed,sep="\t",header=None)
    df_bed.columns=['chromosome', 'start', 'end', 'gene', 'strand']
    genes_bed = set(df_bed['gene'])
    df_val = pd.read_csv(args.validation_fusions,sep="\t")
    genes_val = set()
    for i,row in df_val.iterrows():
        fusion = row['fusion']
        gene_a, gene_b = fusion.split('--')
        genes_val.add(gene_a)
        genes_val.add(gene_b)
    inter = genes_bed.intersection(genes_val)
    diff = genes_val.difference(genes_bed)
    with open(args.genes_ignore, 'w') as f:
        for gene in diff:
            f.write(f"{gene}\n")
    fusions_ignore = set()
    for i,row in df_val.iterrows():
        fusion = row['fusion']
        gene_a, gene_b = fusion.split('--')
        if (gene_a in diff) or (gene_b in diff):
            fusions_ignore.add(fusion)
            fusions_ignore.add(fusion)
    with open(args.fusions_ignore, 'w') as f:
        for fusion in fusions_ignore:
            f.write(f"{fusion}\n")

if __name__ == "__main__":
    main()