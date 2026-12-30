#!/usr/bin/env python3

import argparse
import glob
import os
import pandas as pd

parser=argparse.ArgumentParser()
parser.add_argument("--salmon_prefix", default="salmon-")
parser.add_argument("--expression_filename", default="quant.sf")
parser.add_argument("--output", default="replicate_expression_matrix.tsv.gz")
args = parser.parse_args()

CELL_LINES=['bt474', 'kpl4', 'mcf7', 'skbr3']
FRACTIONS = [x / 10 for x in range(1,10)]
SEEDS=list(range(1,11))

def main():
    data = {}
    for cell_line in CELL_LINES:
        files = glob.glob(
            f"{cell_line}/{args.salmon_prefix}*/{args.expression_filename}"
        )
        for f in files:
            x = os.path.basename(os.path.dirname(f))
            # <cell_line>-f_<fraction>-seed_<seed>
            name = cell_line + '-' + x.replace(args.salmon_prefix, '')

            df = pd.read_csv(f, sep='\t')
            data[name] = df.set_index('Name')['TPM']
            break
        break

    df_result = pd.DataFrame(data)
    df_result = df_result.T
    df_result.to_csv(args.output, sep='\t', index_label='Name')

# def main():
#     for cell_line in CELL_LINES:
#         files = glob.glob(f"{cell_line}/{args.salmon_prefix}*/{args.expression_filename}")
#         for i,f in enumerate(files):
#             x = os.path.basename(os.path.dirname(f))
#             x = x.replace(args.salmon_prefix, '')
#             name = cell_line + '-' + x
#             df = pd.read_csv(f,sep='\t')
#             if i == 0:
#                 transcripts=df['Name'].values
#             tpm = df['TPM']
#             breakpoint()
#     # make a final name by transcript matrix. entries are tpm

if __name__=="__main__":
    main()