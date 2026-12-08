#!/usr/bin/env python3

import argparse
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--input",default="Homo_sapiens.GRCh37.87.gtf.gz")
parser.add_argument("--output", default="geneid2name.tsv")
args = parser.parse_args()

def parse_gene_info(attributes: str):
    fields = attributes.split(';')
    gene_id = None
    gene_name = None
    for field in fields:
        field = field.strip()
        if 'gene_id' in field:
            gene_id = field.split(' ')[1].replace("\"", "")
        if 'gene_name' in field:
            gene_name = field.split(' ')[1].replace("\"", "")
    return gene_id, gene_name
    

def main():
    df = pd.read_csv(args.input,sep="\t", comment="#", header=None)
    mask = df[2] == 'gene'
    df = df[mask]
    data = []
    for i, row in df.iterrows():
        gene_id, gene_name = parse_gene_info(row[8])
        if gene_id and gene_name:
            data.append((gene_id, gene_name))
    df = pd.DataFrame(data)
    df.columns=['gene_id', 'gene_name']
    df.to_csv(args.output,sep="\t",index=False)

if __name__=="__main__":
    main()
