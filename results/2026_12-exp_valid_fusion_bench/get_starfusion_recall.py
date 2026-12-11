#!/usr/bin/env python3

import argparse
import glob
import os
import pandas as pd

parser=argparse.ArgumentParser()
parser.add_argument("--star_fusion_outfile", default="star-fusion.fusion_predictions.tsv")
parser.add_argument("--star_fusion_outdir_prefix",default="star_fusion-")
parser.add_argument("--output", default="starfusion_recall.tsv")
parser.add_argument("--validation_set", default="fusions.tsv")
parser.add_argument("--fusions_ignore", default="fusions_ignore.txt")
args=parser.parse_args()

CELL_LINES=['bt474', 'kpl4', 'mcf7', 'skbr3']
FRACTIONS = [x / 10 for x in range(1,10)]
SEEDS=list(range(1,11))
COL_FUSION_CALL="#FusionName"
FILL_VALUE='.'

def main():
    df_val=pd.read_csv(args.validation_set,sep="\t")
    df_val['cell_line'] = df_val['cell_line'].apply(lambda x: x.lower())
    fusions_ignore=set()
    with open(args.fusions_ignore, 'r') as f:
        for line in f.readlines():
            fusions_ignore.add(line.strip())
    mask = ~df_val['fusion'].isin(fusions_ignore)
    df_val = df_val[mask].reset_index(drop=True)
    recalls = []
    for cell_line in CELL_LINES:
        mask = df_val['cell_line'] == cell_line
        fusions_val = set(df_val[mask]['fusion'].unique())

        # full reads
        fraction=1.0
        seed=0
        fusion_calls = os.path.join(
            cell_line,
            f"{args.star_fusion_outdir_prefix}f_{fraction}-seed_{seed}",
            args.star_fusion_outfile
        )
        df = pd.read_csv(fusion_calls,sep="\t")
        fusions_call = set(df[COL_FUSION_CALL].unique())
        fusions_recalled = fusions_val.intersection(fusions_call)
        fusions_other = fusions_call.difference(fusions_val)
        recall = len(fusions_recalled) / len(fusions_val)
        n_other = len(fusions_other)
        recalls.append(
            (
                cell_line,
                fraction,
                seed,
                recall,
                n_other,
                ','.join(list(fusions_recalled)) if fusions_recalled else FILL_VALUE,
                ','.join(list(fusions_other)) if fusions_other else FILL_VALUE
            )
        )
        
        # downsampled reads
        for fraction in FRACTIONS:
            for seed in SEEDS:
                fusion_calls = os.path.join(
                    cell_line,
                    f"{args.star_fusion_outdir_prefix}f_{fraction}-seed_{seed}",
                    args.star_fusion_outfile
                )
                df = pd.read_csv(fusion_calls,sep="\t")
                fusions_call = set(df[COL_FUSION_CALL].unique())
                fusions_recalled = fusions_val.intersection(fusions_call)
                fusions_other = fusions_call.difference(fusions_val)
                recall = len(fusions_recalled) / len(fusions_val)
                n_other = len(fusions_other)
                recalls.append(
                    (
                        cell_line,
                        fraction,
                        seed,
                        recall,
                        n_other,
                        ','.join(list(fusions_recalled)) if fusions_recalled else FILL_VALUE,
                        ','.join(list(fusions_other)) if fusions_other else FILL_VALUE
                    )
                )
    df_recall = pd.DataFrame(recalls, columns=['cell_line', 'downsample_fraction', 'seed', 'recall', 'n_other_fusions', 'recalled_fusions', 'other_fusions'])
    df_recall.fillna(FILL_VALUE,inplace=True)
    df_recall.to_csv(args.output,sep="\t",index=False)

if __name__=="__main__":
    main()
