#!/usr/bin/env python3

import argparse
import glob
import matplotlib.pyplot as plt
import numpy as np
import os
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--dir_in", default="pipeline_out")
parser.add_argument("--output", default="thousg_mage.gene_expression.tsv.gz")
parser.add_argument("--file_sample_expression", default="gene_expression.csv")
parser.add_argument("--output_stats", default="thousg_mage.expression_stats.scatter.png")
parser.add_argument("--decimal_precision", default=3)
args = parser.parse_args()
args.decimal_precision = int(args.decimal_precision)

def main():
    ### aggregate
    files = glob.glob(f"{args.dir_in}/*/{args.file_sample_expression}")
    expressions = []
    samples = []
    for i,f in enumerate(files):
        sample = os.path.basename(os.path.dirname(f))
        df = pd.read_csv(f)
        df.columns = ['gene', 'length_scaled_tpm']
        if i == 0:
            genes = df['gene'].tolist()
        samples.append(sample)
        expressions.append(df.length_scaled_tpm.values)
    mat = np.column_stack(expressions)
    df = pd.DataFrame(mat)
    df.columns = samples
    # reduce storage space for github tracking
    df = df.round(args.decimal_precision)
    df['gene'] = genes
    # order
    df = df[['gene'] + samples]
    df.to_csv(args.output,sep="\t")

    ### stats
    num_genes_expressed = df[samples].apply(lambda x: x> 0).sum(axis=0)
    total_len_scaled_tpm = df[samples].sum(axis=0)
    fig,ax = plt.subplots(figsize=(6,4))
    ax.scatter(num_genes_expressed, total_len_scaled_tpm, s = 1, color = 'black')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_yscale('log')
    ax.set_xlabel('Num. genes expressed')
    ax.set_ylabel("Total length scaled TPM")
    ax.set_title("1KG MAGE RNA",loc="left")
    plt.tight_layout()
    plt.savefig(args.output_stats)
    plt.close()
    


if __name__=="__main__":
    main()